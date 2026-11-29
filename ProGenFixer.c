#include <stdio.h>
#include <stdint.h>
#include <zlib.h>
#include <stdlib.h>
#include <inttypes.h>
#include <time.h> 
#include <math.h>
#include <unistd.h>
#include <limits.h>
#include <string.h>

#include "ketopt.h" // command-line argument parser
#include "kthread.h" // multi-threading models: pipeline and multi-threaded for loop


#include "kseq.h" // FASTA/Q parser
KSEQ_INIT(gzFile, gzread)

#define PROGENFIXER_VERSION "v1.1.0"

// Forward declaration to avoid implicit declaration warning for usage()
void usage(int k, int n_thread, int min_cov, int assem_min_cov, int insert_size, float error_rate, int max_assem_cov);
#include "khashl.h" // hash table
#define KC_BITS 12
#define KC_MAX ((1<<KC_BITS) - 1)
#define kc_c4_eq(a, b) ((a)>>KC_BITS == (b)>>KC_BITS) // lower 10 bits for counts; higher bits for k-mer
#define kc_c4_hash(a) ((a)>>KC_BITS)

#define Max_Path_Num 1000
//#define Max_Path_Len 1000
#define Max_Cov_Ratio 3
#define MAX_REP_KM_NUM 100
#define MAX_COV_RATIO 100
#define MAX_ALL_NODES (Max_Path_Num * 2000)
#define LOW_COV_INIT 10000
#define MAX_EXTENT_RECURSION 5
#define MAX_EXTENT_DISTANCE 1000

#define DEBUG 0

// Define a macro for debug output that is only enabled when the DEBUG flag is set
#if DEBUG
#define debug_print(fmt, ...) \
    fprintf(stdout, "%s:%d:%s(): " fmt, __FILE__, __LINE__, __func__, ##__VA_ARGS__)
#else
#define debug_print(fmt, ...) \
    do {} while (0)
#endif

KHASHL_SET_INIT(, kc_c4_t, kc_c4, uint64_t, kc_c4_hash, kc_c4_eq)

// Simple uint64 hash set for tracking NGS k-mers already consumed by variant
// paths or back-fill paths. Canonical k-mers (min of forward/reverse) are
// stored. Uses a multiplicative hash over the full 64-bit key.
#define u64_hashfn(x) ((khint_t)(((x) ^ ((x) >> 32)) * 2654435769u))
#define u64_equalfn(a, b) ((a) == (b))
KHASHL_SET_INIT(, u64set_t, u64set, uint64_t, u64_hashfn, u64_equalfn)

static inline int u64set_contains(u64set_t *s, uint64_t key) {
    if (s == NULL) return 0;
    khint_t it = u64set_get(s, key);
    return it != kh_end(s);
}

static inline void u64set_add(u64set_t *s, uint64_t key) {
    if (s == NULL) return;
    int absent;
    u64set_put(s, key, &absent);
}

// ---------------------------------------------------------------------------
// u64 -> u64 hash map used by the back-fill phase to resolve reference
// positions for anchor k-mers, so that novel back-fill sequences can be
// emitted as proper VCF records.
//
// Packed value layout for a reference-kmer position (64 bits):
//   bit 63       : ambiguity flag. Set when the same canonical k-mer was
//                  inserted more than once during indexing (repeat / palindrome).
//                  Consumers must treat such entries as unresolved.
//   bits 62..33  : contig index (30-bit unsigned).
//   bit 32       : strand flag of the *first* insertion: 0 = forward k-mer
//                  at that position equals the canonical form;
//                  1 = reverse complement of k-mer at that position equals
//                  the canonical form.
//   bits 31..0   : 1-based position of the k-mer's leftmost base on the
//                  forward strand of the contig.
// ---------------------------------------------------------------------------
#define u64map_hashfn(x) u64_hashfn(x)
#define u64map_equalfn(a, b) u64_equalfn(a, b)
KHASHL_MAP_INIT(, u64map_t, u64map, uint64_t, uint64_t, u64map_hashfn, u64map_equalfn)

#define REFPOS_AMBIG_BIT   (1ULL << 63)
#define REFPOS_STRAND_BIT  (1ULL << 32)
#define REFPOS_POS_MASK    ((1ULL << 32) - 1ULL)
#define REFPOS_CIDX_SHIFT  33
#define REFPOS_CIDX_MASK   ((1ULL << 30) - 1ULL)

static inline uint64_t refpos_encode(int contig_idx, uint32_t pos, int strand) {
    return (((uint64_t)((uint32_t)contig_idx & REFPOS_CIDX_MASK)) << REFPOS_CIDX_SHIFT)
         | (strand ? REFPOS_STRAND_BIT : 0ULL)
         | ((uint64_t)pos & REFPOS_POS_MASK);
}

static inline void refpos_decode(uint64_t v, int *contig_idx, uint32_t *pos, int *strand) {
    if (contig_idx) *contig_idx = (int)((v >> REFPOS_CIDX_SHIFT) & REFPOS_CIDX_MASK);
    if (strand)     *strand     = (v & REFPOS_STRAND_BIT) ? 1 : 0;
    if (pos)        *pos        = (uint32_t)(v & REFPOS_POS_MASK);
}

// Insert the first occurrence of a canonical k-mer, or mark an existing
// entry as ambiguous if the canonical k-mer is encountered again.
static inline void u64map_refpos_upsert(u64map_t *m, uint64_t can, uint64_t packed) {
    if (m == NULL) return;
    int absent;
    khint_t it = u64map_put(m, can, &absent);
    if (absent) {
        kh_val(m, it) = packed;
    } else {
        kh_val(m, it) = kh_val(m, it) | REFPOS_AMBIG_BIT;
    }
}

// Returns: 1 if unique (outputs populated), 0 if not present, -1 if ambiguous.
static inline int u64map_refpos_lookup(u64map_t *m, uint64_t can,
                                       int *contig_idx, uint32_t *pos, int *strand) {
    if (m == NULL) return 0;
    khint_t it = u64map_get(m, can);
    if (it == kh_end(m)) return 0;
    uint64_t v = kh_val(m, it);
    if (v & REFPOS_AMBIG_BIT) return -1;
    refpos_decode(v, contig_idx, pos, strand);
    return 1;
}

#define CALLOC(ptr, len) do { \
    (ptr) = (__typeof__(ptr))calloc((len), sizeof(*(ptr))); \
    if ((ptr) == NULL) { fprintf(stderr, "Error: calloc failed at %s:%d\n", __FILE__, __LINE__); exit(1); } \
} while (0)
#define MALLOC(ptr, len) do { \
    (ptr) = (__typeof__(ptr))malloc((len) * sizeof(*(ptr))); \
    if ((ptr) == NULL) { fprintf(stderr, "Error: malloc failed at %s:%d\n", __FILE__, __LINE__); exit(1); } \
} while (0)
#define REALLOC(ptr, len) do { \
    (ptr) = (__typeof__(ptr))realloc((ptr), (len) * sizeof(*(ptr))); \
    if ((ptr) == NULL) { fprintf(stderr, "Error: realloc failed at %s:%d\n", __FILE__, __LINE__); exit(1); } \
} while (0)

const unsigned char seq_nt4_table[256] = { // translate ACGT to 0123
        0, 1, 2, 3,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
        4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

const unsigned char nt4_seq_table[4] = { // translate 0123 to ACGT
        'A', 'C', 'G', 'T'};


static inline uint64_t hash64(uint64_t key, uint64_t mask) // invertible integer hash function
{
    key = (~key + (key << 21)) & mask; // key = (key << 21) - key - 1;
    key = key ^ key >> 24;
    key = ((key + (key << 3)) + (key << 8)) & mask; // key * 265
    key = key ^ key >> 14;
    key = ((key + (key << 2)) + (key << 4)) & mask; // key * 21
    key = key ^ key >> 28;
    key = (key + (key << 31)) & mask;
    return key;
}

// The inversion of hash64(). Modified from <https://naml.us/blog/tag/invertible>
static inline uint64_t __attribute__((unused)) hash64i(uint64_t key, uint64_t mask) //
{
    uint64_t tmp;
    // Invert key = key + (key << 31)
    tmp = (key - (key << 31)); 	key = (key - (tmp << 31)) & mask;
    // Invert key = key ^ (key >> 28)
    tmp = key ^ key >> 28; 	key = key ^ tmp >> 28; 	tmp = key ^ tmp >> 28; 	key = key ^ tmp >> 28;
    // Invert key *= 21
    key = (key * 14933078535860113213ull) & mask;
    // Invert key = key ^ (key >> 14)
    tmp = key ^ key >> 14; 	tmp = key ^ tmp >> 14; 	tmp = key ^ tmp >> 14; 	key = key ^ tmp >> 14;
    // Invert key *= 265
    key = (key * 15244667743933553977ull) & mask;
    // Invert key = key ^ (key >> 24)
    tmp = key ^ key >> 24; 	key = key ^ tmp >> 24;
    // Invert key = (~key) + (key << 21)
    tmp = ~key; 	tmp = ~(key - (tmp << 21)); tmp = ~(key - (tmp << 21)); key = ~(key - (tmp << 21)) & mask;
    return key;
}


unsigned char* uint64_acgt(uint64_t key, unsigned char* seq, unsigned char km_len){ //decode uint_64_t kmer  to actg
    int p = km_len-1;
    //MALLOC(seq, km_len+1);
    //seq[km_len+1] = '\0';
    while (p >= 0){
        int n = key % 4;
        key = key >> 2;
        *(seq + p) = nt4_seq_table[n];
        p = p - 1;
    }
    return seq;
}

// Removed unused: uint64_int8, comp_rev2, actgkmer_uint64, actgkmer_hashkey,
// uint8_actg, actg_uint8, actg_intseq, intseq_actg
// Note: hash64i is the inverse of hash64, kept for potential future use

uint64_t comp_rev(uint64_t x, unsigned char km_len){
    uint64_t y=0;
    int i, c;
    for(i=0;i<km_len;i++){
        y = y << 2;
        c = x & 3ULL;
        y = y | (3-c);
        x = x >> 2;
    }
    return y;
}


uint64_t min_hash_key(uint64_t x, unsigned char km_len){
    uint64_t y = comp_rev(x, km_len);
    return (x < y) ? x:y;
}

typedef struct {
    int p; // suffix length; at least 8
    kc_c4_t **h; // 1<<p hash tables
} kc_c4x_t;

static kc_c4x_t *c4x_init(int p)
{
    int i;
    kc_c4x_t *h;
    CALLOC(h, 1);
    MALLOC(h->h, 1<<p);
    h->p = p;
    for (i = 0; i < 1<<p; ++i)
        h->h[i] = kc_c4_init();
    return h;
}

typedef struct {
    int n, m;
    uint64_t *a;
} buf_c4_t;


static inline void c4x_insert_buf(buf_c4_t *buf, int p, uint64_t y) // insert a k-mer $y to a linear buffer
{
    int pre = y & ((1<<p) - 1);
    buf_c4_t *b = &buf[pre];
    if (b->n == b->m) {
        b->m = b->m < 8? 8 : b->m + (b->m>>1);
        REALLOC(b->a, b->m);
    }
    b->a[b->n++] = y;
}

static void count_seq_buf(buf_c4_t *buf, int k, int p, int len, const char *seq) // insert k-mers in $seq to linear buffer $buf
{
    int i, l;
    uint64_t x[2], mask = (1ULL<<k*2) - 1, shift = (k - 1) * 2;
    for (i = l = 0, x[0] = x[1] = 0; i < len; ++i) {
        int c = seq_nt4_table[(uint8_t)seq[i]];
        if (c < 4) { // not an "N" base
            x[0] = (x[0] << 2 | c) & mask;                  // forward strand
            x[1] = x[1] >> 2 | (uint64_t)(3 - c) << shift;  // reverse strand
            if (++l >= k) { // we find a k-mer
                uint64_t y = x[0] < x[1]? x[0] : x[1];
                c4x_insert_buf(buf, p, hash64(y, mask));
            }
        } else l = 0, x[0] = x[1] = 0; // if there is an "N", restart
    }
}

typedef struct { // global data structure for kt_pipeline()
    int k, block_len, n_thread;
    kseq_t *ks;
    kc_c4x_t *h;
} pldat_t;

typedef struct { // data structure for each step in kt_pipeline()
    pldat_t *p;
    int n, m, sum_len, nk;
    int *len;
    char **seq;
    buf_c4_t *buf;
} stepdat_t;

static void worker_for(void *data, long i, int tid) // callback for kt_for()
{
    stepdat_t *s = (stepdat_t*)data;
    buf_c4_t *b = &s->buf[i];
    kc_c4_t *h = s->p->h->h[i];

    int j, p = s->p->h->p;
    for (j = 0; j < b->n; ++j) {
        khint_t k;
        int absent;
        k = kc_c4_put(h, b->a[j]>>p<<KC_BITS, &absent);
        if ((kh_key(h, k)&KC_MAX) < KC_MAX) ++kh_key(h, k);
    }
}

static void *worker_pipeline(void *data, int step, void *in) // callback for kt_pipeline()
{
    pldat_t *p = (pldat_t*)data;
    if (step == 0) { // step 1: read a block of sequences
        int ret;
        stepdat_t *s;
        CALLOC(s, 1);
        s->p = p;
        while ((ret = kseq_read(p->ks)) >= 0) {
            int l = p->ks->seq.l;
            if (l < p->k) continue;
            if (s->n == s->m) {
                s->m = s->m < 16? 16 : s->m + (s->n>>1);
                REALLOC(s->len, s->m);
                REALLOC(s->seq, s->m);
            }
            MALLOC(s->seq[s->n], l);
            memcpy(s->seq[s->n], p->ks->seq.s, l);
            s->len[s->n++] = l;
            s->sum_len += l;
            s->nk += l - p->k + 1;
            if (s->sum_len >= p->block_len)
                break;
        }
        if (s->sum_len == 0) free(s);
        else return s;
    } else if (step == 1) { // step 2: extract k-mers
        stepdat_t *s = (stepdat_t*)in;
        int i, n = 1<<p->h->p, m;
        CALLOC(s->buf, n);
        m = (int)(s->nk * 1.2 / n) + 1;
        for (i = 0; i < n; ++i) {
            s->buf[i].m = m;
            MALLOC(s->buf[i].a, m);
        }
        for (i = 0; i < s->n; ++i) {
            count_seq_buf(s->buf, p->k, p->h->p, s->len[i], s->seq[i]);
            free(s->seq[i]);
        }
        free(s->seq); free(s->len);
        return s;
    } else if (step == 2) { // step 3: insert k-mers to hash table
        stepdat_t *s = (stepdat_t*)in;
        int i, n = 1<<p->h->p;
        kt_for(p->n_thread, worker_for, s, n);
        for (i = 0; i < n; ++i) free(s->buf[i].a);
        free(s->buf); free(s);
    }
    return 0;
}



static kc_c4x_t *count_file(const char *fn, int k, int p, int block_size, int n_thread)
{
    pldat_t pl;
    gzFile fp;
    if ((fp = gzopen(fn, "r")) == 0) return 0;
    pl.ks = kseq_init(fp);
    pl.k = k;
    pl.n_thread = n_thread;
    pl.h = c4x_init(p);
    pl.block_len = block_size;
    kt_pipeline(3, worker_pipeline, &pl, 3);
    kseq_destroy(pl.ks);
    gzclose(fp);
    return pl.h;
}

static kc_c4x_t *count_file2(const char *fn, kc_c4x_t *hh, int k, int p, int block_size, int n_thread)
{
    pldat_t pl;
    gzFile fp;
    if ((fp = gzopen(fn, "r")) == 0) return 0;
    pl.ks = kseq_init(fp);
    pl.k = k;
    pl.n_thread = n_thread;
    //pl.h = (kc_c4x_t *)hh;
    pl.h = hh;
    pl.block_len = block_size;
    kt_pipeline(3, worker_pipeline, &pl, 3);
    kseq_destroy(pl.ks);
    gzclose(fp);
    return pl.h;
}

int kmer_cov(uint64_t kmer, uint64_t mask, kc_c4x_t *h){

    int j, cov=0;
    khint_t x;
    uint64_t a_key;
    uint64_t hash_key = hash64(kmer, mask);
    j = hash_key & ((1<<KC_BITS) - 1);
    if(kh_size(h->h[j]) < 1){return 0;}

    hash_key = hash_key >> KC_BITS<< KC_BITS;
    x = kc_c4_get(h->h[j], hash_key);
    if (x == kh_end(h->h[j])) {
        return 0;
    }

    if(kh_exist(h->h[j], x)){
        a_key = kh_key(h->h[j], x); 
        cov = a_key & KC_MAX;
    }else{
        return 0;
    }
   
    return cov;
}


static inline void __attribute__((unused)) add_kmer(uint64_t y, uint64_t mask, kc_c4x_t *h)
{
    int p = h->p;
    uint64_t y_hash = hash64(y, mask);
    int pre = y_hash & ((1<<p) - 1);
    khint_t k;
    int absent;
    k = kc_c4_put(h->h[pre], y_hash>>p<<KC_BITS, &absent);
    if ((kh_key(h->h[pre], k) & KC_MAX) < KC_MAX) ++kh_key(h->h[pre], k);

}

int insert_kms(uint64_t *kms, uint64_t y, int km_num) // insert a k-mer $y to a %kms array, Lifu Song
{
    int i;
    for(i=0; i< km_num; i++){
       if(y == *(kms + i)){
            return km_num;
       }
    }
    *(kms + km_num) = y;
    return km_num + 1;
}



// Combined k-mer statistics (single-pass replacement for formerly separate functions)
typedef struct {
    int max_cov;
    int min_cov;
    int ext_num;  // number of k-mers with coverage > 0
    int avg_cov;
} kms_stats_t;

static kms_stats_t __attribute__((unused)) kms_stats(uint64_t *kms, int km_num, uint64_t mask, kc_c4x_t *h){
    kms_stats_t s;
    s.max_cov = 0;
    s.min_cov = LOW_COV_INIT;
    s.ext_num = 0;
    int sum_cov = 0;
    for(int i = 0; i < km_num; i++){
        int cov = kmer_cov(kms[i], mask, h);
        if(cov > s.max_cov) s.max_cov = cov;
        if(cov < s.min_cov) s.min_cov = cov;
        if(cov > 0){ sum_cov += cov; s.ext_num++; }
    }
    s.avg_cov = (s.ext_num > 0) ? (sum_cov / s.ext_num) : 0;
    return s;
}


int seq_kmers(uint64_t *kms, int k, int len, const char *seq) // insert k-mers in $seq to $kms
{
    int i, l, km_num=0;
    uint64_t x[2], mask = (1ULL<<k*2) - 1;
    for (i = l = 0, x[0] = x[1] = 0; i < len; ++i) {
        int c = seq_nt4_table[(uint8_t)seq[i]];
        if (c < 4) { // not an "N" base
            x[0] = (x[0] << 2 | c) & mask;                  // forward strand
            if (++l >= k) { // we find a k-mer
				*(kms + km_num) = x[0];
				km_num = km_num + 1;
            }
        } else l = 0, x[0] = x[1] = 0; // if there is an "N", restart
    }
    return km_num;
}

typedef struct {
    uint64_t kmer_s;
    uint64_t kmer_t;
    int pos_s;
    int pos_t;
    char name[100];  // Change from pointer array to character array
} var_location;

// Add new struct for variations
typedef struct {
    char *chrom;
    int pos;
    char *ref;
    char *alt;
    char type[10];
} variation_t;

typedef struct path_node {
    struct path_node* pre_node;
    uint64_t kmer;
    unsigned int cov;
    int pos;
} path_node;

// Add to evaluation_t struct
typedef struct { // data structure for file evaluation
    kc_c4x_t *h;
    kc_c4x_t *hr;
    kc_c4x_t *hr_pos;
    float error_rate;
    int fix_enabled;  // New flag for fix option
    variation_t *variations;
    int var_count;
    int var_capacity;
    int max_assem_cov; // Added max assembly coverage

    uint64_t *kms;
    int kms_count;
    int k;
    int p;
    var_location *var_locs;
    FILE *vcf_out;
    int iteration;
    char *output_base;  // Add this field to store the output base name

    // Path search arrays (moved from globals for thread safety and bounds checking)
    path_node *all_nodes;
    int all_nodes_capacity;
    path_node **term_nodes;
    path_node **good_term_nodes;
    FILE *low_quality_fp;  // Moved from static for proper lifecycle management
    int extent_recursion_depth;  // Moved from static for thread safety

    // Back-fill (unique NGS k-mer analysis) state
    u64set_t *used_kmers;    // canonical NGS k-mers that are "anchor-eligible":
                             //   * consumed by an accepted variant-calling path, or
                             //   * lying on an accepted back-fill novel path.
                             // These are the only non-reference k-mers that may
                             // serve as anchors for a back-fill greedy walk.
    u64set_t *contam_kmers;  // canonical NGS k-mers flagged as contamination by a
                             // previous back-fill attempt. Kept separate so they
                             // are NOT treated as anchors, but still skipped to
                             // avoid redundant re-analysis within an iteration.
    int backfill_max_ext;    // maximum extension length (in k-mer steps) per side
    int backfill_min_cov;    // minimal NGS coverage during greedy walk
    int n_backfill_novel;    // stats: novel paths found this iteration
    int n_backfill_contam;   // stats: contamination k-mers this iteration
    int n_backfill_unique;   // stats: total NGS-unique k-mers considered
    int n_backfill_vcf;      // stats: novel paths successfully emitted as VCF records
} evaluation_t;

static char *pgf_strndup(const char *src, size_t len)
{
    char *dst = malloc(len + 1);
    if (dst == NULL) {
        fprintf(stderr, "Error: malloc failed at %s:%d\n", __FILE__, __LINE__);
        exit(1);
    }
    if (len > 0) memcpy(dst, src, len);
    dst[len] = '\0';
    return dst;
}

static void free_variations(evaluation_t *eva)
{
    if (eva == NULL || eva->variations == NULL) return;
    for (int i = 0; i < eva->var_count; i++) {
        free(eva->variations[i].chrom);
        free(eva->variations[i].ref);
        free(eva->variations[i].alt);
    }
    free(eva->variations);
    eva->variations = NULL;
    eva->var_count = 0;
    eva->var_capacity = 0;
}

static int record_variation(evaluation_t *eva, const char *chrom, int pos,
                            const char *ref, size_t ref_len,
                            const char *alt, size_t alt_len,
                            const char *type)
{
    if (eva == NULL || chrom == NULL || ref == NULL || alt == NULL || type == NULL) return 0;
    if (pos <= 0) return 0;
    size_t span_len = ref_len > 0 ? ref_len : 1;
    if ((size_t)pos > (size_t)INT_MAX - span_len + 1) return 0;
    int end = pos + (int)span_len - 1;

    for (int i = 0; i < eva->var_count; i++) {
        variation_t *old = &eva->variations[i];
        if (old->chrom == NULL || old->ref == NULL || old->alt == NULL) continue;
        if (strcmp(old->chrom, chrom) != 0) continue;
        if (old->pos == pos &&
            strcmp(old->type, type) == 0 &&
            strlen(old->ref) == ref_len &&
            strlen(old->alt) == alt_len &&
            memcmp(old->ref, ref, ref_len) == 0 &&
            memcmp(old->alt, alt, alt_len) == 0) {
            return 0;
        }
        size_t old_span_len = strlen(old->ref);
        if (old_span_len == 0) old_span_len = 1;
        int old_end = old->pos + (int)old_span_len - 1;
        if (pos <= old_end && old->pos <= end) {
            return 0;
        }
    }

    if (eva->var_count >= eva->var_capacity) {
        eva->var_capacity = eva->var_capacity ? eva->var_capacity * 2 : 10;
        REALLOC(eva->variations, eva->var_capacity);
    }

    variation_t *var = &eva->variations[eva->var_count++];
    memset(var, 0, sizeof(*var));
    var->chrom = pgf_strndup(chrom, strlen(chrom));
    var->pos = pos;
    var->ref = pgf_strndup(ref, ref_len);
    var->alt = pgf_strndup(alt, alt_len);
    strncpy(var->type, type, sizeof(var->type) - 1);
    var->type[sizeof(var->type) - 1] = '\0';
    return 1;
}

static int varcall_vcf_pos(const var_location *ref_var, int k, const char *var_type)
{
    if (ref_var == NULL || var_type == NULL) return 0;
    (void)var_type;
    return ref_var->pos_s + k + 1;
}

// Forward declarations to avoid implicit declaration warnings for functions used before definition
int extent_var_loc(evaluation_t *eva, uint64_t *kms, var_location *var_loc, int assem_min_cov, int dis);
int best_term_node(evaluation_t *eva, int ref_node_num, int good_term_node_num);

// Back-fill: analyze NGS-unique k-mers that variant calling did not consume.
static void backfill_unique_kmers(evaluation_t *eva, const char *ref_path);




typedef struct {
	uint64_t *c; // Changed from fixed array to pointer
} buf_cnt_t;

typedef struct {
	const kc_c4x_t *h;
	buf_cnt_t *cnt;
} hist_aux_t;

static void worker_hist(void *data, long i, int tid) // callback for kt_for()
{
	hist_aux_t *a = (hist_aux_t*)data;
	uint64_t *cnt = a->cnt[tid].c; // Access pointer
	kc_c4_t *g = a->h->h[i];
	khint_t k;
	for (k = 0; k < kh_end(g); ++k)
		if (kh_exist(g, k)) {
			int c = kh_key(g, k) & KC_MAX;
			// Use c directly as the index, capped by KC_MAX
			if (c <= KC_MAX) { // Check added just in case, though c should always be <= KC_MAX
				++cnt[c];
			}
		}
}

static void print_hist(const kc_c4x_t *h, int n_thread, const char *output_base)
{
	hist_aux_t a;
	uint64_t *cnt; // Changed from fixed array to pointer
	int i, j;
	size_t hist_size = (size_t)KC_MAX + 1; // Calculate histogram size based on KC_MAX

	a.h = h;
	CALLOC(a.cnt, n_thread); // Allocate array of structs

	// Allocate count arrays within each struct
	for (j = 0; j < n_thread; ++j) {
		CALLOC(a.cnt[j].c, hist_size); // Allocate based on hist_size
		if (a.cnt[j].c == NULL) {
			fprintf(stderr, "Error: Memory allocation failed for histogram counts (thread %d)\n", j);
			// Cleanup partially allocated memory
			while (--j >= 0) free(a.cnt[j].c);
			free(a.cnt);
			return; // Exit if allocation fails
		}
	}

	kt_for(n_thread, worker_hist, &a, 1<<h->p);

	// Allocate the final aggregated count array
	CALLOC(cnt, hist_size);
	if (cnt == NULL) {
		fprintf(stderr, "Error: Memory allocation failed for aggregated histogram counts\n");
		// Cleanup worker thread allocations
		for (j = 0; j < n_thread; ++j) free(a.cnt[j].c);
		free(a.cnt);
		return; // Exit if allocation fails
	}

	// Aggregate counts from threads
	for (j = 0; j < n_thread; ++j) {
		for (i = 0; i < hist_size; ++i) { // Iterate up to hist_size
			cnt[i] += a.cnt[j].c[i];
		}
		free(a.cnt[j].c); // Free individual thread count arrays after aggregation
	}
	free(a.cnt); // Free the array of structs

	// Create output filename using the output_base
	char histo_fn[256];
	snprintf(histo_fn, sizeof(histo_fn), "%s.histo", output_base);
	
	// Open the output file
	FILE *fp = fopen(histo_fn, "w");
	if (!fp) {
		fprintf(stderr, "Error: Could not open histogram file %s\n", histo_fn);
		return;
	}
	
	// Write histogram data to file
	for (i = 1; i < hist_size; ++i) // Iterate up to hist_size
		fprintf(fp, "%d\t%ld\n", i, (long)cnt[i]);
	
	fclose(fp);
	fprintf(stderr, "K-mer histogram written to %s\n", histo_fn);

	// Free the aggregated count array
	free(cnt);
}


// Add comparison function
int compare_variations(const void *a, const void *b) {
    const variation_t *va = (const variation_t *)a;
    const variation_t *vb = (const variation_t *)b;
    const char *ca = va->chrom ? va->chrom : "";
    const char *cb = vb->chrom ? vb->chrom : "";
    int chrom_cmp = strcmp(ca, cb);
    if (chrom_cmp != 0) return chrom_cmp;
    if (vb->pos > va->pos) return 1;
    if (vb->pos < va->pos) return -1;
    return 0;
}

int path_node_num(path_node *term_node){
    path_node *p_node;
    int node_num=1;
    p_node = term_node;

    while(p_node->pre_node){
        node_num++;
        p_node = p_node->pre_node;
    }
    return node_num;
}


int nodes_path(path_node *term_node, unsigned char *path_seq, int k){
    path_node *p_node = term_node;
    int path_len = path_node_num(p_node);

    int passed_nodes = 0;   
    while(p_node->pre_node && passed_nodes < k - 1){
        p_node = p_node->pre_node;
        passed_nodes++;
    }


    int path_seq_p = path_len-passed_nodes-2;   
    while(p_node->pre_node && path_seq_p >= 0){
        p_node = p_node->pre_node;
        *(path_seq + path_seq_p - 1) = (unsigned char)nt4_seq_table[p_node->kmer & 3ULL]; 
        path_seq_p--;
    }
    return path_len;
}

uint64_t* nodes_to_kms(path_node *term_node, int k){
    path_node *p_node = term_node;
    uint64_t *kms;

    int path_len = path_node_num(p_node);

    MALLOC(kms, path_len);

    int passed_nodes = 0;   
    *(kms + path_len -1) = p_node->kmer; 
    while(p_node->pre_node ){
        p_node = p_node->pre_node;
        passed_nodes++;
        *(kms + path_len - passed_nodes -1) = p_node->kmer; 
        
    }
    return kms;
}


int nodes_path_cov( evaluation_t *eva, path_node *term_node){
    kc_c4x_t *h = eva->h;
    path_node *p_node = term_node;
    int k = eva->k;
    uint64_t mask = (1ULL<<k*2) - 1; //


    int path_cov = kmer_cov(min_hash_key(p_node->kmer, k),mask,h);
    int passed_nodes = 0, p_node_cov = 0;   
    while(p_node->pre_node && passed_nodes < k - 1){
        p_node = p_node->pre_node;
        p_node_cov = kmer_cov(min_hash_key(p_node->kmer, k),mask,h);
        if(p_node_cov < path_cov){
            path_cov = p_node_cov;
        }
        passed_nodes++;
    }
    return path_cov;
}


float nodes_path_p_value( evaluation_t *eva, path_node *term_node){
    kc_c4x_t *h = eva->h;
    path_node *p_node = term_node;
    int k = eva->k;
    float error_rate = eva->error_rate;
    uint64_t mask = (1ULL<<k*2) - 1; //
    int path_len = path_node_num(p_node);
    int path_cov = kmer_cov(min_hash_key(p_node->kmer, k),mask,h);
    int passed_nodes = 0, p_node_cov = 0;

    while(p_node->pre_node && passed_nodes < k - 1){
        p_node = p_node->pre_node;
        p_node_cov = kmer_cov(min_hash_key(p_node->kmer, k),mask,h);
        if(p_node_cov < path_cov){
            path_cov = p_node_cov;
        }
        passed_nodes++;
    }

    float p_kmer = pow(1-error_rate,2*k) * pow(error_rate/3.0, path_len-k-1);
    float p_value = pow(p_kmer,path_cov);
    return p_value;
}




unsigned char* kms_to_seq(unsigned char *aseq, uint64_t *kms, int start, int term){
    int i=0, l = term-start+1;
    while(i<l){
        int n = kms[start + i] % 4;
        *(aseq + i)  = nt4_seq_table[n];
        i = i + 1;
    }
    aseq[l] = '\0';
    return aseq;
}


int slim_path(evaluation_t *eva, var_location *a_var, var_location *new_var, uint64_t *path_kms, int path_nodes_num){
    new_var->pos_s = 0;
    new_var->pos_t = path_nodes_num - 1;
 
    int pad_l = 0, pad_r = 0;

    // Slim right
    while(eva->kms[a_var->pos_t - pad_r] == path_kms[path_nodes_num - 1 - pad_r] &&  path_nodes_num - pad_l - pad_r > eva->k && a_var->pos_t - a_var->pos_s - pad_l - pad_r > eva->k){
        pad_r++;
    }
    
    // Slim left
    while(eva->kms[a_var->pos_s + pad_l] == path_kms[pad_l]                      && path_nodes_num - pad_l - pad_r > eva->k && a_var->pos_t - a_var->pos_s - pad_l - pad_r > eva->k ){
        pad_l++;
    }
    
    if(pad_r > 0){pad_r--;}
    if(pad_l > 0){pad_l--;}

    
    new_var->pos_s = new_var->pos_s + pad_l;
    new_var->pos_t = new_var->pos_t - pad_r;

    a_var->pos_s = a_var->pos_s + pad_l;
    a_var->pos_t = a_var->pos_t - pad_r;

    if(pad_r > 0 || pad_l > 0){
        return 1;
    }else{
        return 0;
    } 
}


// 
int output_path(evaluation_t *eva, int var_loc_p, int path_index){ 
    // fprintf(stdout, "\n\n\n##### output_path() \n");
    int k = eva->k;
    //Sliming path
    var_location ref_var;
    ref_var.pos_s = eva->var_locs[var_loc_p].pos_s;
    ref_var.pos_t = eva->var_locs[var_loc_p].pos_t;

    path_node *p_node = eva->good_term_nodes[path_index];
    int path_nodes_num = path_node_num(eva->good_term_nodes[path_index]);
    
    uint64_t *path_kms = nodes_to_kms(p_node, k);

    var_location seq_var;
    slim_path(eva, &ref_var, &seq_var, path_kms, path_nodes_num);

    int path_cov = nodes_path_cov(eva, eva->good_term_nodes[path_index]);

    // Record every canonical k-mer along the chosen variant path as "used"
    // so the back-fill phase will not re-analyze them.
    if (eva->used_kmers != NULL) {
        for (int pi = 0; pi < path_nodes_num; pi++) {
            u64set_add(eva->used_kmers, min_hash_key(path_kms[pi], k));
        }
    }

    unsigned char *ref_seq;
    int ref_seq_len = ref_var.pos_t - ref_var.pos_s - k + 2;
    CALLOC(ref_seq, ref_seq_len + 10);

    unsigned char *path_seq;
    int slim_path_len = seq_var.pos_t - seq_var.pos_s - k + 2; 
    CALLOC(path_seq, slim_path_len + 500);

    char info_field[200];
    char var_type[4];

    if(slim_path_len >= ref_seq_len){
        kms_to_seq(ref_seq, eva->kms, ref_var.pos_s+1, ref_var.pos_t - k  );
        kms_to_seq(path_seq, path_kms, seq_var.pos_s+1, seq_var.pos_t - k  );
        if(slim_path_len > ref_seq_len){strcpy(var_type, "INS"); }else{strcpy(var_type, "SUB"); }
    }
    if(slim_path_len < ref_seq_len){ // Deletion
        if(slim_path_len < 0){
            fprintf(stderr, "Slim Path less than 0 detected\n");
            kms_to_seq(ref_seq, eva->kms, ref_var.pos_s + slim_path_len + 1, ref_var.pos_t - k + 1 );
        }else{
            kms_to_seq(ref_seq, eva->kms, ref_var.pos_s+1, ref_var.pos_t - k  );
            kms_to_seq(path_seq, path_kms, seq_var.pos_s+1, seq_var.pos_t - k  );
        }
        strcpy(var_type, "DEL");
    }
    int vcf_pos = varcall_vcf_pos(&ref_var, k, var_type);
    int is_new_variant = record_variation(eva, eva->var_locs[var_loc_p].name, vcf_pos,
                                          (const char *)ref_seq, strlen((const char *)ref_seq),
                                          (const char *)path_seq, strlen((const char *)path_seq),
                                          var_type);
    if (is_new_variant) {
        fprintf(eva->vcf_out, "%s\t", eva->var_locs[var_loc_p].name);
        fprintf(eva->vcf_out, "%d\t", vcf_pos);
        fprintf(eva->vcf_out, ".\t"); // ID
        fprintf(eva->vcf_out, "%s\t", ref_seq);
        fprintf(eva->vcf_out, "%s\t", path_seq);
        fprintf(eva->vcf_out, ".\t"); // QUAL
        fprintf(eva->vcf_out, "PASS\t"); // FILTER
        snprintf(info_field, sizeof(info_field), "KMER_COV=%d;VARTYPE=%s;SOURCE=VARCALL", path_cov, var_type);
        fprintf(eva->vcf_out, "%s\n", info_field);
    }
    
    // fprintf(stdout, "##### ref_var.pos_s: %d \t", ref_var.pos_s);
    // fprintf(stdout, " ref_var.pos_t: %d \t", ref_var.pos_t);
    // fprintf(stdout, " new_var start_pos: %d \t", seq_var.pos_s);
    // fprintf(stdout, " new_var term_pos: %d \n\n\n\n\n", seq_var.pos_t);

    free(path_kms);
    free(ref_seq);
    free(path_seq);
    return 0;
}

// Greedy path search function
int var_path_search_ref(evaluation_t *eva, int var_loc_p, int max_path_len, int assem_min_cov){ 
    debug_print("##### var_path_search_ref() \n");
    
    // Validate input parameters
    if (!eva || !eva->var_locs || var_loc_p < 0) {
        fprintf(stderr, "Error: Invalid parameters in var_path_search_ref\n");
        return 0;
    }
    
    kc_c4x_t *h = eva->h;
    int k = eva->k;
    int max_assem_cov = eva->max_assem_cov; // Get max coverage from eva struct
    uint64_t mask = (1ULL<<k*2) - 1;
    
    // Safely access var_locs
    var_location a_var = eva->var_locs[var_loc_p];
    uint64_t kmer_s = a_var.kmer_s;
    uint64_t kmer_t = a_var.kmer_t;
    int start_pos = a_var.pos_s;
    int term_pos = a_var.pos_t;
    
    // Validate positions
    if (start_pos < 0 || term_pos < 0 || start_pos >= term_pos) {
        fprintf(stderr, "Error: Invalid position values in var_path_search_ref: %d-%d\n", 
                start_pos, term_pos);
        return 0;
    }
    
    // Initialize the first node
    eva->all_nodes[0].kmer = kmer_s;
    eva->all_nodes[0].cov = kmer_cov(min_hash_key(kmer_s, k), mask, h);
    eva->all_nodes[0].pre_node = NULL; // Ensure pre_node is initialized
    
    int a_cov = 1;
    if (a_cov < assem_min_cov) {
        a_cov = assem_min_cov;
    }
    
    eva->term_nodes[0] = &eva->all_nodes[0];
    
    int fresh_terms = 1, all_node_num = 1, p = 0;
    int good_term_node_num = 0;
    
    // Limit max_path_len to prevent buffer overflows
    if (max_path_len > 1000) {
        max_path_len = 1000;
        fprintf(stderr, "Warning: Limiting max_path_len to 1000\n");
    }
    
    path_node *p_node;
    path_node next_nodes[4];
    next_nodes[0].cov = 0; next_nodes[1].cov = 0; next_nodes[2].cov = 0; next_nodes[3].cov = 0;

    path_node *pre_term_nodes[Max_Path_Num+1]; 

    while(p <= max_path_len && fresh_terms > 0 && fresh_terms <= Max_Path_Num){
        int i;
        //Copying old term nodes pointer
        for(i=0; i < fresh_terms; i++){pre_term_nodes[i] = eva->term_nodes[i]; }
        int new_fresh_terms = 0;
        int n_p = 0;
        while(n_p < fresh_terms && new_fresh_terms <=Max_Path_Num ){
            p_node = pre_term_nodes[n_p]; //Obtain term node one by one
            uint64_t kp = (*p_node).kmer<<2;

            next_nodes[0].kmer = kp & mask;
            next_nodes[1].kmer = (kp + 1) & mask;
            next_nodes[2].kmer = (kp + 2) & mask;
            next_nodes[3].kmer = (kp + 3) & mask;
            next_nodes[0].cov = kmer_cov(min_hash_key(next_nodes[0].kmer, k),mask,h);
            next_nodes[1].cov = kmer_cov(min_hash_key(next_nodes[1].kmer, k),mask,h);
            next_nodes[2].cov = kmer_cov(min_hash_key(next_nodes[2].kmer, k),mask,h);
            next_nodes[3].cov = kmer_cov(min_hash_key(next_nodes[3].kmer, k),mask,h);

            int i;
            for(i=0;i<4;i++){
                if(next_nodes[i].cov >=a_cov && (max_assem_cov <= 0 || next_nodes[i].cov <= max_assem_cov)){
                    // Bounds check to prevent buffer overflow
                    if(all_node_num >= eva->all_nodes_capacity) {
                        fprintf(stderr, "Warning: Path search exceeded all_nodes capacity (%d)\n", eva->all_nodes_capacity);
                        goto done;
                    }
                    if( next_nodes[i].kmer == kmer_t){ // if the k-mer is equal to kmer_t, then  
                        eva->all_nodes[all_node_num].pre_node = p_node;
                        eva->all_nodes[all_node_num].kmer = next_nodes[i].kmer;
                        eva->all_nodes[all_node_num].cov = next_nodes[i].cov;
                        eva->good_term_nodes[good_term_node_num] = &eva->all_nodes[all_node_num];
                        good_term_node_num++; 
                    }else{
                        eva->all_nodes[all_node_num].pre_node = p_node;
                        eva->all_nodes[all_node_num].kmer = next_nodes[i].kmer;
                        eva->all_nodes[all_node_num].cov = next_nodes[i].cov;
                        eva->term_nodes[new_fresh_terms] = &eva->all_nodes[all_node_num];
                        new_fresh_terms++; 
                    }
                    all_node_num++;
                }  
            }
            n_p++;
        }
        fresh_terms = new_fresh_terms;
        p++;
    }
done:
    if(good_term_node_num == 1){
        if(path_node_num(eva->good_term_nodes[good_term_node_num-1]) < k ){
            good_term_node_num = 0;
        }
    }
    // try to search from term node
    return good_term_node_num; 
}

// Assembly-based variation analysis of sepecific location. The greedy path searching is performed by var_path_search_ref() function.
int var_analysis_ref(evaluation_t *eva, int var_loc_p, int max_path_len, int min_cov, int assem_min_cov){ 
    debug_print("##### var_analysis_ref() \n");
    // debuging scripts
    // uint64_t mask = (1ULL<<eva->k*2) - 1;
    
    // Check for NULL pointers or invalid indices
    if (!eva || !eva->var_locs || !eva->kms || var_loc_p < 0) {
        fprintf(stderr, "Error: Invalid parameters in var_analysis_ref\n");
        return 0;
    }
    
    debug_print("\n\n\n\n\n#####\nVaration location: %d\n", var_loc_p);
    debug_print("\n%d\t", eva->var_locs[var_loc_p].pos_s);
    debug_print("%d\n", eva->var_locs[var_loc_p].pos_t);

    // Validate positions before proceeding
    if (eva->var_locs[var_loc_p].pos_s < 0 || eva->var_locs[var_loc_p].pos_t < 0) {
        fprintf(stderr, "Error: Invalid position values in var_locs[%d]\n", var_loc_p);
        return 0;
    }

    // greedy path search
    var_location ori_var;
    ori_var.kmer_s = eva->var_locs[var_loc_p].kmer_s;
    ori_var.kmer_t = eva->var_locs[var_loc_p].kmer_t;
    ori_var.pos_s = eva->var_locs[var_loc_p].pos_s;
    ori_var.pos_t = eva->var_locs[var_loc_p].pos_t;
    strncpy(ori_var.name, eva->var_locs[var_loc_p].name, sizeof(ori_var.name));
    
    // Add bounds checking
    if (ori_var.pos_s >= ori_var.pos_t) {
        fprintf(stderr, "Error: Invalid position range in var_locs[%d]: %d-%d\n", 
                var_loc_p, ori_var.pos_s, ori_var.pos_t);
        return 0;
    }
    
    int good_term_node_num = var_path_search_ref(eva, var_loc_p, max_path_len, assem_min_cov);
    
    int ext_times = 0;
    while (good_term_node_num < 1 && ext_times < 5 && eva->var_locs[var_loc_p].pos_s > eva->k) {
        // Add safety check before extending
        if (eva->var_locs[var_loc_p].pos_s <= 0 || eva->var_locs[var_loc_p].pos_t <= 0) {
            fprintf(stderr, "Error: Invalid positions before extent_ var_loc\n");
            break;
        }
        
        // Use min_cov for extending variation locations
        extent_var_loc(eva, eva->kms, &eva->var_locs[var_loc_p], assem_min_cov, eva->k);
        
        // Verify positions after extension
        if (eva->var_locs[var_loc_p].pos_s < 0 || eva->var_locs[var_loc_p].pos_t < 0) {
            fprintf(stderr, "Error: Invalid positions after extent_ var_loc\n");
            break;
        }
        
        good_term_node_num = var_path_search_ref(eva, var_loc_p, max_path_len, assem_min_cov);
        ext_times = ext_times + 1;
    }
    
    if (good_term_node_num > 0) {
        // Validate good_term_node_num before using it
        if (good_term_node_num > Max_Path_Num) {
            fprintf(stderr, "Error: good_term_node_num (%d) exceeds Max_Path_Num (%d)\n", 
                    good_term_node_num, Max_Path_Num);
            return 0;
        }
        
        int best_termnode_index = best_term_node(eva, eva->var_locs[var_loc_p].pos_t - eva->var_locs[var_loc_p].pos_s, good_term_node_num);
        
        // Validate best_termnode_index
        if (best_termnode_index < 0 || best_termnode_index >= good_term_node_num) {
            fprintf(stderr, "Error: Invalid best_termnode_index: %d (max: %d)\n", 
                    best_termnode_index, good_term_node_num-1);
            return 0;
        }
        
        output_path(eva, var_loc_p, best_termnode_index);
    }else{
        // Output the location failed assembly to low quality file
        // (low_quality_fp is now in eva struct for proper lifecycle management)
        
        // Open the low quality zones file if it's not already open
        if (eva->low_quality_fp == NULL && eva->output_base != NULL) {
            char low_quality_fn[256];
            snprintf(low_quality_fn, sizeof(low_quality_fn), "%s.low_quality_zones", eva->output_base);
            eva->low_quality_fp = fopen(low_quality_fn, "w");
            if (!eva->low_quality_fp) {
                fprintf(stderr, "Error: Could not open low quality zones file %s\n", low_quality_fn);
                return 0;
            }
            // Write header
            fprintf(eva->low_quality_fp, "#CHROM\tSTART\tEND\tLENGTH\tITERATION\n");
        }
        
        if (eva->low_quality_fp) {
            // Write location information using original positions
            fprintf(eva->low_quality_fp, "%s\t%d\t%d\t%d\t%d\n", 
                    ori_var.name,
                    ori_var.pos_s + eva->k + 1,  // Convert to 1-based genomic position
                    ori_var.pos_t + eva->k,      // End position
                    ori_var.pos_t - ori_var.pos_s,  // Length
                    eva->iteration);  // Current iteration
            
            // Flush the file to ensure data is written
            fflush(eva->low_quality_fp);
        }
    }

    // Restore original var_locs state after extension may have modified it
    eva->var_locs[var_loc_p] = ori_var;

    return good_term_node_num;
}

int best_term_node(evaluation_t *eva, int ref_node_num, int good_term_node_num){
    debug_print("\n ###best_term_node() \n");
    int i = 0, best_path=0, short_path_var_len = LOW_COV_INIT, short_path_cov = 1;
    int p_path_node_num, var_len=0, p_path_cov;

    for(i=0; i < good_term_node_num; i++){
        p_path_node_num = path_node_num(eva->good_term_nodes[i]);
        var_len = abs(p_path_node_num -ref_node_num) ;
        p_path_cov = nodes_path_cov(eva, eva->good_term_nodes[i]);
        if(var_len < short_path_var_len || (var_len == short_path_var_len && p_path_cov > short_path_cov)){
            best_path = i;
            short_path_var_len = var_len;
            short_path_cov = p_path_cov;
        }
    }
    return best_path;
}

int extent_var_loc(evaluation_t *eva, uint64_t *kms, var_location *var_loc, int assem_min_cov, int dis){ 
    // Validate input parameters
    if (!eva || !kms || !var_loc) {
        fprintf(stderr, "Error: Invalid parameters\n");
        return 0;
    }
    if (eva->kms_count <= 0) {
        fprintf(stderr, "Error: Invalid k-mer array size\n");
        return 0;
    }
    
    int k = eva->k;
    uint64_t mask = (1ULL<<k*2) - 1;
    
    // Validate positions before extending
    if (var_loc->pos_s < 0 || var_loc->pos_t < 0) {
        fprintf(stderr, "Error: Invalid positions: %d-%d\n", 
                var_loc->pos_s, var_loc->pos_t);
        return 0;
    }
    
    // Add bounds checking to prevent going out of array bounds
    
    var_loc->pos_s = var_loc->pos_s - dis;
    if (var_loc->pos_s < 0) {
        var_loc->pos_s = 0;
    }
    
    var_loc->pos_t = var_loc->pos_t + dis;
    if (var_loc->pos_t >= eva->kms_count) {
        var_loc->pos_t = eva->kms_count - 1;
    }
    
    int cov_s = kmer_cov(min_hash_key(kms[var_loc->pos_s], k), mask, eva->h);
    int cov_t = kmer_cov(min_hash_key(kms[var_loc->pos_t], k), mask, eva->h);
    
    int itt = 0;
    while (cov_s <= assem_min_cov && itt < dis && var_loc->pos_s > k) {
        var_loc->pos_s = var_loc->pos_s - 1;
        if (var_loc->pos_s < 0) {
            var_loc->pos_s = 0;
            break;
        }
        cov_s = kmer_cov(min_hash_key(kms[var_loc->pos_s], k), mask, eva->h);
        itt = itt + 1;
    }
    
    itt = 0;
    // We need to limit how far we can extend to avoid going out of bounds
    int max_extension = MAX_EXTENT_DISTANCE;
    while (cov_t <= assem_min_cov && itt < dis && itt < max_extension && var_loc->pos_t < eva->kms_count - 1) {
        var_loc->pos_t = var_loc->pos_t + 1;
        cov_t = kmer_cov(min_hash_key(kms[var_loc->pos_t], k), mask, eva->h);
        itt = itt + 1;
    }
    
    var_loc->kmer_s = kms[var_loc->pos_s];
    var_loc->kmer_t = kms[var_loc->pos_t];
    
    // Check if we need to recursively extend
    int cov_rr = kmer_cov(min_hash_key(var_loc->kmer_s, k), mask, eva->hr);
    int cov_tt = kmer_cov(min_hash_key(var_loc->kmer_t, k), mask, eva->hr);
    
    // Limit recursion depth to prevent stack overflow
    if ((cov_rr > 1 || cov_tt > 1) && eva->extent_recursion_depth < MAX_EXTENT_RECURSION) {
        eva->extent_recursion_depth++;
        extent_var_loc(eva, kms, var_loc, assem_min_cov, dis);
        eva->extent_recursion_depth--;
    }
    
    return 1;
} 


int optimize_var_loc(evaluation_t *eva, uint64_t *kms, var_location *var_loc, int assem_min_cov){ 
    //fprintf(stdout, "#############optimize_var_loc() function \n");
    int k = eva->k;
    //int p = eva->p;
    uint64_t mask = (1ULL<<k*2) - 1;
    int cov_s = kmer_cov(min_hash_key(kms[var_loc->pos_s],k), mask, eva->h);
    int cov_t = kmer_cov(min_hash_key(kms[var_loc->pos_t],k), mask, eva->h);
    int rep_km_num = kmer_cov(min_hash_key(kms[var_loc->pos_s],k), mask, eva->hr); 

    // fprintf(stdout, "Optimizing start posA: %d \n", var_loc->pos_s);
    // fprintf(stdout, "Cov_s %d \n", cov_s);
    // fprintf(stdout, "Cov_t: %d \n", cov_t);

    int shift_time = 0;
    while(cov_s > assem_min_cov && (cov_t/cov_s > 2.8 || (rep_km_num > 2 && shift_time <= k))){
        cov_s = kmer_cov(min_hash_key(kms[var_loc->pos_s - 1],k), mask, eva->h);
        if(cov_s >= assem_min_cov && cov_s > 0){
            var_loc->pos_s = var_loc->pos_s -1;
            var_loc->kmer_s = kms[var_loc->pos_s];
            
            rep_km_num = kmer_cov(min_hash_key(kms[var_loc->pos_s],k), mask, eva->hr); 
            // fprintf(stdout, "Optimizing start posB: %d \n", var_loc->pos_s);
            // fprintf(stdout, "Cov_s %d \n", cov_s);
            // fprintf(stdout, "Cov_t: %d \n", cov_t);
            shift_time = shift_time + 1;

        }else{cov_s = 0;}
        
    }
    return 1;
} 

static int append_var_location(evaluation_t *eva, var_location *var_locs, int *var_loc_num,
                               int var_loc_capacity, uint64_t *kms, int pos_s, int pos_t,
                               int term_cov, uint64_t mask, const char *seq_name)
{
    int k = eva->k;

    if (pos_s < 0 || pos_t <= pos_s || pos_t >= eva->kms_count) return 0;
    if (pos_t - pos_s <= k) return 0;

    if (*var_loc_num >= var_loc_capacity) {
        fprintf(stderr, "Warning: variation-location buffer is full; skipping remaining locations\n");
        return -1;
    }

    int rep_km_num = kmer_cov(min_hash_key(kms[pos_t], k), mask, eva->hr);
    int s_km_cov = kmer_cov(min_hash_key(kms[pos_s], k), mask, eva->h);

    if (rep_km_num >= MAX_REP_KM_NUM) return 0;
    if (term_cov <= 0 || (long long)s_km_cov > (long long)term_cov * MAX_COV_RATIO) return 0;

    var_location *loc = &var_locs[*var_loc_num];
    loc->kmer_s = kms[pos_s];
    loc->pos_s = pos_s;
    loc->kmer_t = kms[pos_t];
    loc->pos_t = pos_t;

    strncpy(loc->name, seq_name, sizeof(loc->name) - 1);
    loc->name[sizeof(loc->name) - 1] = '\0';

    (*var_loc_num)++;
    return 1;
}

// Search for locations with variations
static evaluation_t *analysis_ref_seq(evaluation_t *eva, const char *fn, int max_len, int min_cov, int assem_min_cov)
{
    pldat_t pl;
    gzFile fp;
    int k = eva->k;

    if ((fp = gzopen(fn, "r")) == 0) return 0;
    pl.ks = kseq_init(fp);
    pl.k = eva->k;

    fprintf(stderr, "Analyzing the locations with variations ...... \n"); 
    uint64_t mask = (1ULL<<k*2) - 1;
    int ret;
    int i = 0;
    
    while ((ret = kseq_read(pl.ks)) >= 0) {// Reading one seq for each loop
        i = i + 1;
        fprintf(stderr, "Processing sequence %d: %s (length: %d)\n", i, pl.ks->name.s, pl.ks->seq.l);
        
        uint64_t *kms;  // all k-mers in array, all forward direction
        var_location *var_locs;
        
        int l = pl.ks->seq.l, km_num = 0; 
        if (l < k) {
            fprintf(stderr, "Skipping sequence shorter than k-mer size: %s\n", pl.ks->name.s);
            continue;
        }

        // Allocate memory for this sequence
        MALLOC(kms, l); 
        km_num = seq_kmers(kms, k, l, pl.ks->seq.s);
        eva->kms = kms;
        eva->kms_count = km_num;
        
        MALLOC(var_locs, (l-k + 1));
        
        // Reset variation locations counter for this sequence
        int var_loc_num = 0;
        int last_anchor_pos = -1;
        int open_var_pos_s = -1;
        int in_low_cov_run = 0;
        int low_cov_kmers = 0;
        // -c opens low-coverage candidates; -a closes them with assembly-usable anchors.
        int anchor_min_cov = assem_min_cov > 0 ? assem_min_cov : min_cov;
        
        // Find variation locations for this sequence
        int j = 0;
        while(j < km_num) {
            int cov = kmer_cov(min_hash_key(kms[j],k), mask, eva->h);
            int is_low_cov = cov < min_cov;
            int is_anchor = cov >= anchor_min_cov;
            int starts_low_cov_run = is_low_cov && !in_low_cov_run;

            if (is_low_cov) low_cov_kmers++;

            if (open_var_pos_s >= 0 && is_anchor) {
                int added = append_var_location(eva, var_locs, &var_loc_num, km_num, kms,
                                                open_var_pos_s, j, cov, mask, pl.ks->name.s);
                if (added < 0) break;
                if (added > 0) {
                    open_var_pos_s = -1;
                    last_anchor_pos = j;
                }
            }

            if (open_var_pos_s < 0) {
                if (starts_low_cov_run && last_anchor_pos >= 0 && last_anchor_pos < j && j > k) {
                    open_var_pos_s = last_anchor_pos;
                } else if (is_anchor) {
                    last_anchor_pos = j;
                }
            }
            in_low_cov_run = is_low_cov;
            j++;
        }
        
        // Store the data for this sequence in the evaluation structure
        eva->var_locs = var_locs;
        eva->kms = kms;
        
        fprintf(stderr,
                "Found %d variation locations in sequence: %s (low-coverage k-mers: %d, region min: %d, anchor min: %d)\n",
                var_loc_num, pl.ks->name.s, low_cov_kmers, min_cov, anchor_min_cov);
        


        // Process variations for this sequence
        fprintf(stderr, "Analyzing the variation details for sequence: %s\n", pl.ks->name.s);
        int var_loc_p = 0;
        while(var_loc_p < var_loc_num) { 
            // Pass both min_cov and assem_min_cov
            var_analysis_ref(eva, var_loc_p, max_len, min_cov, assem_min_cov); 
            var_loc_p++;
        }
        
        // Free memory for this sequence before moving to the next one
        free(kms);
        free(var_locs);
        eva->kms = NULL;
        eva->kms_count = 0;
        eva->var_locs = NULL;
    }

    kseq_destroy(pl.ks);
    gzclose(fp);
    
    return eva;
}

static int apply_variation_to_sequence(char **sequence, int *len,
                                       const char *seqname, const variation_t *var)
{
    if (sequence == NULL || *sequence == NULL || len == NULL || var == NULL ||
        var->ref == NULL || var->alt == NULL) {
        return 0;
    }

    size_t ref_len = strlen(var->ref);
    size_t alt_len = strlen(var->alt);
    int pos = var->pos - 1; // Convert to 0-based.

    if (pos < 0 || pos > *len) {
        fprintf(stderr, "  Skip: Position %d out of bounds for sequence %s (length: %d)\n",
                var->pos, seqname, *len);
        return 0;
    }
    if ((size_t)pos + ref_len > (size_t)*len) {
        fprintf(stderr, "  Skip: Reference length exceeds sequence bounds at %s:%d\n",
                seqname, var->pos);
        return 0;
    }
    if (ref_len > 0 && strncmp(*sequence + pos, var->ref, ref_len) != 0) {
        fprintf(stderr, "  REF mismatch at %s:%d\n", seqname, var->pos);
        fprintf(stderr, "    Expected: '%s'\n", var->ref);
        fprintf(stderr, "    Found: '%.10s'\n", *sequence + pos);
        return 0;
    }

    size_t new_len = (size_t)*len - ref_len + alt_len;
    if (new_len > (size_t)INT_MAX) {
        fprintf(stderr, "  Skip: Edited sequence would exceed supported length at %s:%d\n",
                seqname, var->pos);
        return 0;
    }

    if (ref_len == alt_len) {
        if (alt_len > 0) memcpy(*sequence + pos, var->alt, alt_len);
        return 1;
    }

    char *new_seq = malloc(new_len + 1);
    if (!new_seq) {
        fprintf(stderr, "  Error: Memory allocation failed while applying %s:%d\n",
                seqname, var->pos);
        return 0;
    }

    memcpy(new_seq, *sequence, (size_t)pos);
    if (alt_len > 0) memcpy(new_seq + pos, var->alt, alt_len);
    memcpy(new_seq + pos + alt_len, *sequence + pos + ref_len,
           (size_t)*len - (size_t)pos - ref_len);
    new_seq[new_len] = '\0';

    free(*sequence);
    *sequence = new_seq;
    *len = (int)new_len;
    return 1;
}

// Complete the apply_variations function to include INS and DEL handling
void apply_variations(evaluation_t *eva, const char *ref_file, const char *output_base) {
    if (eva == NULL || ref_file == NULL || output_base == NULL) return;

    gzFile fp = gzopen(ref_file, "r");
    if (!fp) {
        fprintf(stderr, "Failed to open reference file %s\n", ref_file);
        return;
    }

    kseq_t *seq = kseq_init(fp);
    FILE *out_fp = fopen(output_base, "w");
    if (!out_fp) {
        fprintf(stderr, "Failed to open output file %s\n", output_base);
        kseq_destroy(seq);
        gzclose(fp);
        return;
    }

    // Sort variations by chromosome (sequence name) and position
    qsort(eva->variations, eva->var_count, sizeof(variation_t), compare_variations);
  
    // No longer tracking curr_var_idx; removed unused variable
    
    while (kseq_read(seq) >= 0) {
        char *seqname = seq->name.s;
        char *sequence = strdup(seq->seq.s);
        int len = seq->seq.l;
        if (sequence == NULL) {
            fprintf(stderr, "Failed to allocate sequence buffer for %s\n", seqname);
            continue;
        }
        
        fprintf(stderr, "Processing sequence: %s (length: %d)\n", seqname, len);
        
        // Find variations that apply to this sequence
        int seq_var_count = 0;
        variation_t *seq_variations = NULL;
        
        for (int i = 0; i < eva->var_count; i++) {
            if (eva->variations[i].chrom != NULL &&
                strcmp(eva->variations[i].chrom, seqname) == 0) {
                seq_var_count++;
            }
        }
        
        if (seq_var_count > 0) {
            // Allocate memory for sequence-specific variations
            MALLOC(seq_variations, seq_var_count);
            int j = 0;
            
            for (int i = 0; i < eva->var_count; i++) {
                if (eva->variations[i].chrom != NULL &&
                    strcmp(eva->variations[i].chrom, seqname) == 0) {
                    seq_variations[j++] = eva->variations[i];
                }
            }
            
            // Sort sequence-specific variations by position (descending)
            qsort(seq_variations, seq_var_count, sizeof(variation_t), compare_variations);
            
            // Apply variations to this sequence
            for (int i = 0; i < seq_var_count; i++) {
                variation_t *var = &seq_variations[i];
                apply_variation_to_sequence(&sequence, &len, seqname, var);
            }
            
            // Free sequence-specific variations
            free(seq_variations);
        }

        // Write modified sequence to output
        fprintf(out_fp, ">%s\n%s\n", seq->name.s, sequence);
        free(sequence);
    }

    kseq_destroy(seq);
    gzclose(fp);
    fclose(out_fp);
    fprintf(stderr, "Successfully wrote corrected genome to %s\n", output_base);
}





// ===================================================================
// Reference-position index used to translate back-fill anchor k-mers into
// VCF CHROM/POS/REF. Built once at the start of each back-fill invocation
// by re-reading the current reference FASTA.
// ===================================================================
typedef struct {
    u64map_t *kpos;              // canonical k-mer -> encoded (contig,pos,strand) or ambiguous
    char **contig_names;         // contig display names (NUL-terminated)
    unsigned char **contig_seqs; // contig sequences, uppercase ACGT/N, 0-based
    uint32_t *contig_lens;       // sequence lengths
    int n_contigs;
    int k;
} ref_pos_ctx_t;

static void ref_pos_ctx_free(ref_pos_ctx_t *ctx) {
    if (ctx == NULL) return;
    if (ctx->kpos) u64map_destroy(ctx->kpos);
    if (ctx->contig_names) {
        for (int i = 0; i < ctx->n_contigs; i++) free(ctx->contig_names[i]);
        free(ctx->contig_names);
    }
    if (ctx->contig_seqs) {
        for (int i = 0; i < ctx->n_contigs; i++) free(ctx->contig_seqs[i]);
        free(ctx->contig_seqs);
    }
    if (ctx->contig_lens) free(ctx->contig_lens);
    memset(ctx, 0, sizeof(*ctx));
}

// Re-read the reference FASTA and build a canonical-kmer -> position map
// plus per-contig sequence copies. Returns 0 on success, -1 on failure.
static int ref_pos_ctx_build(const char *path, int k, ref_pos_ctx_t *ctx) {
    memset(ctx, 0, sizeof(*ctx));
    ctx->k = k;
    gzFile fp = gzopen(path, "r");
    if (fp == NULL) return -1;
    kseq_t *seq = kseq_init(fp);
    ctx->kpos = u64map_init();
    if (ctx->kpos == NULL) { kseq_destroy(seq); gzclose(fp); return -1; }

    int cap = 0;
    int l;
    uint64_t mask = (1ULL << (k * 2)) - 1;
    while ((l = kseq_read(seq)) >= 0) {
        if (l < k) continue;
        if (ctx->n_contigs >= cap) {
            cap = cap ? cap * 2 : 16;
            char **nn = realloc(ctx->contig_names, (size_t)cap * sizeof(char *));
            unsigned char **ns = realloc(ctx->contig_seqs, (size_t)cap * sizeof(unsigned char *));
            uint32_t *nl = realloc(ctx->contig_lens, (size_t)cap * sizeof(uint32_t));
            if (!nn || !ns || !nl) {
                free(nn); free(ns); free(nl);
                kseq_destroy(seq); gzclose(fp);
                ref_pos_ctx_free(ctx);
                return -1;
            }
            ctx->contig_names = nn;
            ctx->contig_seqs  = ns;
            ctx->contig_lens  = nl;
        }
        int cidx = ctx->n_contigs++;
        ctx->contig_names[cidx] = strdup(seq->name.s ? seq->name.s : "");
        ctx->contig_lens[cidx]  = (uint32_t)l;
        unsigned char *s = malloc((size_t)l + 1);
        if (s == NULL) { kseq_destroy(seq); gzclose(fp); ref_pos_ctx_free(ctx); return -1; }
        for (int i = 0; i < l; i++) {
            unsigned char c = (unsigned char)seq->seq.s[i];
            if (c >= 'a' && c <= 'z') c = (unsigned char)(c - 32);
            s[i] = c;
        }
        s[l] = '\0';
        ctx->contig_seqs[cidx] = s;

        // Slide a k-mer window across the contig and index canonical forms.
        uint64_t y = 0;
        int len = 0;
        for (int i = 0; i < l; i++) {
            int c = seq_nt4_table[s[i]];
            if (c >= 4) { y = 0; len = 0; continue; }
            y = ((y << 2) | (uint64_t)c) & mask;
            if (++len >= k) {
                uint32_t pos = (uint32_t)(i - k + 2); // 1-based leftmost base
                uint64_t can = min_hash_key(y, k);
                int strand = (y == can) ? 0 : 1;
                u64map_refpos_upsert(ctx->kpos, can, refpos_encode(cidx, pos, strand));
            }
        }
    }
    kseq_destroy(seq);
    gzclose(fp);
    return 0;
}

// Reverse-complement an ACGT string in place.
static inline void acgt_revcomp_inplace(unsigned char *s, int n) {
    static const unsigned char cmp[128] = {
        ['A']='T', ['C']='G', ['G']='C', ['T']='A', ['N']='N',
        ['a']='t', ['c']='g', ['g']='c', ['t']='a', ['n']='n'
    };
    for (int i = 0, j = n - 1; i < j; i++, j--) {
        unsigned char a = s[i], b = s[j];
        s[i] = cmp[b] ? cmp[b] : 'N';
        s[j] = cmp[a] ? cmp[a] : 'N';
    }
    if ((n & 1) == 1) {
        int m = n / 2;
        s[m] = cmp[s[m]] ? cmp[s[m]] : 'N';
    }
}

// Emit one back-fill novel sequence as a VCF record (SOURCE=BACKFILL) when
// both anchors resolve uniquely onto the same contig with consistent strand.
// Returns 1 if a record was written, 0 otherwise.
//   left_anchor_can / right_anchor_can : canonical forms of the two anchors.
//   left_walk_fwd / right_walk_fwd     : fwd encodings (walk orientation) of
//                                        left_path[lpl-1] and right_path[rpl-1].
//   assembled_seq  : NUL-terminated ACGT string, length == seq_len == k+lpl+rpl.
static int emit_backfill_vcf(evaluation_t *eva, ref_pos_ctx_t *ctx,
                             uint64_t left_anchor_can, uint64_t left_walk_fwd,
                             uint64_t right_anchor_can, uint64_t right_walk_fwd,
                             const unsigned char *assembled_seq, int seq_len,
                             int path_cov)
{
    if (eva == NULL || eva->vcf_out == NULL || ctx == NULL || ctx->kpos == NULL) return 0;
    int k = eva->k;

    int l_cidx = 0, r_cidx = 0, l_strand = 0, r_strand = 0;
    uint32_t l_pos = 0, r_pos = 0;
    int l_ok = u64map_refpos_lookup(ctx->kpos, left_anchor_can, &l_cidx, &l_pos, &l_strand);
    int r_ok = u64map_refpos_lookup(ctx->kpos, right_anchor_can, &r_cidx, &r_pos, &r_strand);
    if (l_ok != 1 || r_ok != 1) return 0;           // unknown or ambiguous
    if (l_cidx != r_cidx) return 0;                  // anchors on different contigs
    if (left_anchor_can == right_anchor_can) return 0; // self-loop / palindrome

    // Determine whether the walk orientation matches the reference forward strand.
    // For the left anchor: walk_matches_ref_fwd <=> (left_walk_fwd == left_anchor_can) XOR (l_strand == 1) == 0.
    int left_walk_is_can  = (left_walk_fwd  == left_anchor_can);
    int right_walk_is_can = (right_walk_fwd == right_anchor_can);
    int l_walk_on_fwd = (left_walk_is_can  ? (l_strand == 0) : (l_strand == 1));
    int r_walk_on_fwd = (right_walk_is_can ? (r_strand == 0) : (r_strand == 1));
    if (l_walk_on_fwd != r_walk_on_fwd) return 0;   // inconsistent strand

    int on_fwd = l_walk_on_fwd;
    uint32_t L_pos, R_pos;
    if (on_fwd) { L_pos = l_pos; R_pos = r_pos; }
    else        { L_pos = r_pos; R_pos = l_pos; }
    if (R_pos <= L_pos) return 0;                   // inconsistent ordering

    // Reference span [L_pos .. R_pos + k - 1] (1-based inclusive).
    uint32_t contig_len = ctx->contig_lens[l_cidx];
    if (R_pos + (uint32_t)k - 1 > contig_len) return 0;
    int ref_span = (int)(R_pos - L_pos) + k;
    if (ref_span < k || seq_len < k) return 0;

    // Build REF and ALT strings.
    unsigned char *REF = malloc((size_t)ref_span + 1);
    unsigned char *ALT = malloc((size_t)seq_len + 1);
    if (REF == NULL || ALT == NULL) { free(REF); free(ALT); return 0; }
    memcpy(REF, ctx->contig_seqs[l_cidx] + (L_pos - 1), (size_t)ref_span);
    REF[ref_span] = '\0';
    memcpy(ALT, assembled_seq, (size_t)seq_len);
    ALT[seq_len] = '\0';
    if (!on_fwd) acgt_revcomp_inplace(ALT, seq_len);

    // Sanity: first k chars of ALT must equal ref[L_pos..L_pos+k-1], and
    // last k chars of ALT must equal ref[R_pos..R_pos+k-1]. Skip on mismatch.
    if (memcmp(REF, ALT, (size_t)k) != 0 ||
        memcmp(REF + ref_span - k, ALT + seq_len - k, (size_t)k) != 0) {
        free(REF); free(ALT); return 0;
    }

    // Normalize: trim common suffix then common prefix, retaining >=1 base in both.
    int r_len = ref_span;
    int a_len = seq_len;
    int head  = 0;
    while (r_len > 1 && a_len > 1 && REF[r_len - 1] == ALT[a_len - 1]) { r_len--; a_len--; }
    while (r_len > 1 && a_len > 1 && REF[head] == ALT[head])          { r_len--; a_len--; head++; }

    if (r_len == a_len && memcmp(REF + head, ALT + head, (size_t)r_len) == 0) {
        free(REF); free(ALT); return 0;
    }
    uint32_t vcf_pos = L_pos + (uint32_t)head;

    const char *var_type = "SUB";
    if (a_len > r_len)      var_type = "INS";
    else if (a_len < r_len) var_type = "DEL";

    if (vcf_pos > (uint32_t)INT_MAX ||
        !record_variation(eva, ctx->contig_names[l_cidx], (int)vcf_pos,
                          (const char *)REF + head, (size_t)r_len,
                          (const char *)ALT + head, (size_t)a_len,
                          var_type)) {
        free(REF);
        free(ALT);
        return 0;
    }

    // Emit VCF record.
    fprintf(eva->vcf_out, "%s\t%u\t.\t", ctx->contig_names[l_cidx], vcf_pos);
    fwrite(REF + head, 1, (size_t)r_len, eva->vcf_out);
    fprintf(eva->vcf_out, "\t");
    fwrite(ALT + head, 1, (size_t)a_len, eva->vcf_out);
    fprintf(eva->vcf_out, "\t.\tPASS\tKMER_COV=%d;VARTYPE=%s;SOURCE=BACKFILL\n",
            path_cov, var_type);

    free(REF);
    free(ALT);
    return 1;
}

// ===================================================================
// Back-fill process: recover variation signals that the reference-anchored
// variant caller did not consume. The set of candidate starting k-mers is
// the intersection of three conditions:
//   (1) canonical k-mer is present in NGS with coverage >= backfill_min_cov;
//   (2) canonical k-mer is NOT present in the current reference;
//   (3) canonical k-mer has NOT already been consumed by a previously
//       accepted variant path or accepted back-fill path, and has NOT
//       already been flagged as contamination earlier in this iteration.
// Note: condition (3) is essential. Variant-calling path assembly does
// consume non-reference k-mers (the alt-allele portion of a variant path),
// so "present in NGS but missing from the reference" alone is NOT the
// correct candidate set.
//
// For each candidate starting k-mer, search all coverage-qualified paths in
// both directions on the NGS De Bruijn graph. An anchor is reached when the
// walk meets (a) a reference k-mer, or (b) a k-mer already on an accepted
// variant/back-fill path (i.e. an element of eva->used_kmers). A walk that
// runs into a contamination-flagged k-mer (eva->contam_kmers) is NOT
// considered anchored, because such a k-mer has already been shown to fail
// the anchoring test. Paths that reach an anchor on both sides are reported
// as novel sequences, and every k-mer along the accepted path is added to
// used_kmers. Paths that fail to anchor on at least one side mark ONLY the
// starting k-mer as contamination; intermediate k-mers on the failed walk
// are left untouched so they can still be analyzed on their own merit.
// ===================================================================

typedef struct {
    uint64_t kmer;
    int parent;
    int depth;
    int terminal;
} backfill_path_state_t;

static int backfill_state_seen(backfill_path_state_t *states, int n, uint64_t kmer)
{
    for (int i = 0; i < n; i++) {
        if (states[i].kmer == kmer) return 1;
    }
    return 0;
}

static void backfill_copy_path(backfill_path_state_t *states, int idx,
                               uint64_t *path_out, int *path_len_out)
{
    int n = states[idx].depth;
    *path_len_out = n;
    for (int i = n - 1; i >= 0; i--) {
        path_out[i] = states[idx].kmer;
        idx = states[idx].parent;
    }
}

// Bounded multi-path search on the NGS De Bruijn graph.
//   direction = +1 : extend forward  (append base to 3' end of y)
//   direction = -1 : extend backward (prepend base to 5' end of y)
// Returns 1 when a reference k-mer anchor is reached (anchor_out set to
// the canonical form of that anchor), 0 when max_len is hit without
// anchor, -1 when a dead-end is reached.
static int backfill_extend(evaluation_t *eva, uint64_t start_fwd, int direction,
                           int min_cov, int max_len,
                           uint64_t *path_out, int *path_len_out,
                           uint64_t *anchor_out)
{
    int k = eva->k;
    uint64_t mask = (1ULL << (k * 2)) - 1;
    uint64_t shift = (uint64_t)(k - 1) * 2;
    backfill_path_state_t states[Max_Path_Num];
    int head = 0;
    int n_states = 1;
    int saw_edge = 0;
    int truncated = 0;
    int fallback_idx = -1;
    uint64_t fallback_anchor = 0;
    int prefer_canonical_anchor = (start_fwd == min_hash_key(start_fwd, k));

    *path_len_out = 0;
    states[0].kmer = start_fwd;
    states[0].parent = -1;
    states[0].depth = 0;
    states[0].terminal = 0;

    while (head < n_states) {
        backfill_path_state_t *cur = &states[head];
        if (cur->terminal) {
            head++;
            continue;
        }
        if (cur->depth >= max_len) {
            truncated = 1;
            head++;
            continue;
        }
        for (int b = 0; b < 4; b++) {
            uint64_t nxt;
            if (direction > 0) {
                nxt = ((cur->kmer << 2) | (uint64_t)b) & mask;
            } else {
                nxt = (cur->kmer >> 2) | ((uint64_t)b << shift);
            }
            if (nxt == cur->kmer) continue; // homopolymer self-loop guard
            uint64_t can = min_hash_key(nxt, k);
            int cov = kmer_cov(can, mask, eva->h);
            if (cov < min_cov) continue;
            saw_edge = 1;
            if (backfill_state_seen(states, n_states, nxt)) continue;
            if (n_states >= Max_Path_Num) {
                truncated = 1;
                continue;
            }

            int next_idx = n_states++;
            states[next_idx].kmer = nxt;
            states[next_idx].parent = head;
            states[next_idx].depth = cur->depth + 1;
            states[next_idx].terminal = 0;

            int is_anchor = 0;

            // If this canonical k-mer is already on an accepted variant path or
            // accepted back-fill novel path, treat it as a valid anchor so the
            // novel region joins cleanly with known paths. Note: contamination
            // k-mers are stored in eva->contam_kmers (NOT used_kmers) and must
            // NOT satisfy this anchor condition.
            if (u64set_contains(eva->used_kmers, can)) {
                *anchor_out = can;
                backfill_copy_path(states, next_idx, path_out, path_len_out);
                return 1;
            }

            int rcov = kmer_cov(can, mask, eva->hr);
            if (rcov > 0) {
                uint64_t can_rc = comp_rev(can, k);
                int palindrome = (can == can_rc);
                int preferred = palindrome || ((nxt == can) == prefer_canonical_anchor);
                is_anchor = 1;
                if (preferred) {
                    *anchor_out = can;
                    backfill_copy_path(states, next_idx, path_out, path_len_out);
                    return 1;
                }
                if (fallback_idx < 0) {
                    fallback_idx = next_idx;
                    fallback_anchor = can;
                }
            }
            states[next_idx].terminal = is_anchor;
        }
        head++;
    }
    if (fallback_idx >= 0) {
        *anchor_out = fallback_anchor;
        backfill_copy_path(states, fallback_idx, path_out, path_len_out);
        return 1;
    }
    return saw_edge || truncated ? 0 : -1;
}

static void backfill_unique_kmers(evaluation_t *eva, const char *ref_path)
{
    if (eva == NULL || eva->h == NULL || eva->hr == NULL || eva->output_base == NULL) {
        return;
    }
    if (eva->used_kmers == NULL) return;

    int k = eva->k;
    int p = eva->h->p;
    uint64_t mask = (1ULL << (k * 2)) - 1;
    int min_cov = eva->backfill_min_cov > 0 ? eva->backfill_min_cov : 2;
    int max_ext = eva->backfill_max_ext > 0 ? eva->backfill_max_ext : 1000;

    // Build a reference canonical-kmer -> position index so that novel
    // back-fill sequences can be emitted as VCF records tagged SOURCE=BACKFILL.
    // If the build fails, back-fill still proceeds but VCF emission is skipped.
    ref_pos_ctx_t rpctx;
    int rp_ok = 0;
    if (ref_path != NULL && eva->vcf_out != NULL) {
        if (ref_pos_ctx_build(ref_path, k, &rpctx) == 0) {
            rp_ok = 1;
        } else {
            fprintf(stderr,
                    "Warning: back-fill could not build reference position index from %s; "
                    "VCF records for BACKFILL variants will be suppressed this iteration.\n",
                    ref_path);
        }
    }

    char novel_fn[512], contam_fn[512];
    snprintf(novel_fn, sizeof(novel_fn), "%s.iter%d.novel.tsv",
             eva->output_base, eva->iteration);
    snprintf(contam_fn, sizeof(contam_fn), "%s.iter%d.contamination.tsv",
             eva->output_base, eva->iteration);

    FILE *novel_fp = fopen(novel_fn, "w");
    FILE *contam_fp = fopen(contam_fn, "w");
    if (novel_fp == NULL || contam_fp == NULL) {
        fprintf(stderr, "Error: Could not open back-fill output files\n");
        if (novel_fp) fclose(novel_fp);
        if (contam_fp) fclose(contam_fp);
        return;
    }
    fprintf(novel_fp, "#LEFT_ANCHOR\tRIGHT_ANCHOR\tSEQ_LEN\tSTART_KMER_COV\tSEQUENCE\n");
    fprintf(contam_fp, "#KMER\tKMER_COV\tREASON\n");

    uint64_t *left_path = NULL, *right_path = NULL;
    MALLOC(left_path, max_ext + 2);
    MALLOC(right_path, max_ext + 2);

    eva->n_backfill_novel = 0;
    eva->n_backfill_contam = 0;
    eva->n_backfill_unique = 0;
    eva->n_backfill_vcf = 0;

    // Iterate every NGS k-mer bucket.
    for (int bi = 0; bi < (1 << p); bi++) {
        kc_c4_t *bucket = eva->h->h[bi];
        if (bucket == NULL) continue;
        for (khint_t it = 0; it != kh_end(bucket); it++) {
            if (!kh_exist(bucket, it)) continue;
            uint64_t stored = kh_key(bucket, it);
            int cov = (int)(stored & KC_MAX);
            if (cov < min_cov) continue;

            // Reconstruct canonical k-mer: stored = (hash64(can) >> p) << KC_BITS
            uint64_t hash_val = ((stored >> KC_BITS) << p) | (uint64_t)bi;
            uint64_t y_can = hash64i(hash_val, mask);

            // Skip k-mers that appear in the reference.
            if (kmer_cov(y_can, mask, eva->hr) > 0) continue;

            eva->n_backfill_unique++;

            // Skip k-mers already consumed by a variant or previous accepted
            // back-fill path (anchor-eligible), as well as k-mers already
            // flagged as contamination within this iteration. The two sets
            // are tracked separately because only used_kmers may act as
            // anchors in backfill_extend; contam_kmers is merely a memo to
            // avoid redundant re-analysis.
            if (u64set_contains(eva->used_kmers, y_can)) continue;
            if (eva->contam_kmers != NULL &&
                u64set_contains(eva->contam_kmers, y_can)) continue;

            // Try both strand orientations; keep the first that anchors on both sides.
            uint64_t orientations[2];
            orientations[0] = y_can;
            orientations[1] = comp_rev(y_can, k);

            int anchored = 0;
            int lpl = 0, rpl = 0;
            uint64_t left_anchor = 0, right_anchor = 0;
            int r_left_last = -1, r_right_last = -1;
            uint64_t used_y_fwd = y_can;

            for (int o = 0; o < 2; o++) {
                int tmp_lpl = 0, tmp_rpl = 0;
                uint64_t tmp_la = 0, tmp_ra = 0;
                int r_right = backfill_extend(eva, orientations[o], +1,
                                              min_cov, max_ext,
                                              right_path, &tmp_rpl, &tmp_ra);
                int r_left = backfill_extend(eva, orientations[o], -1,
                                             min_cov, max_ext,
                                             left_path, &tmp_lpl, &tmp_la);
                r_left_last = r_left;
                r_right_last = r_right;
                if (r_left == 1 && r_right == 1) {
                    anchored = 1;
                    lpl = tmp_lpl;
                    rpl = tmp_rpl;
                    left_anchor = tmp_la;
                    right_anchor = tmp_ra;
                    used_y_fwd = orientations[o];
                    break;
                }
            }

            if (anchored) {
                // Assemble novel sequence: left_path is in extension order
                // (closest to start at index 0, leftmost at index lpl-1).
                int seq_len = k + lpl + rpl;
                unsigned char *seq_buf = NULL;
                CALLOC(seq_buf, seq_len + 1);

                uint64_t leftmost = (lpl > 0) ? left_path[lpl - 1] : used_y_fwd;
                uint64_acgt(leftmost, seq_buf, k);
                int sp = k;
                for (int ii = lpl - 2; ii >= 0; ii--) {
                    seq_buf[sp++] = nt4_seq_table[left_path[ii] & 3ULL];
                }
                if (lpl > 0) {
                    seq_buf[sp++] = nt4_seq_table[used_y_fwd & 3ULL];
                }
                for (int ii = 0; ii < rpl; ii++) {
                    seq_buf[sp++] = nt4_seq_table[right_path[ii] & 3ULL];
                }
                seq_buf[sp] = '\0';

                unsigned char la_seq[128], ra_seq[128];
                uint64_acgt(left_anchor, la_seq, k); la_seq[k] = '\0';
                uint64_acgt(right_anchor, ra_seq, k); ra_seq[k] = '\0';

                fprintf(novel_fp, "%s\t%s\t%d\t%d\t%s\n",
                        la_seq, ra_seq, seq_len, cov, seq_buf);

                // Also emit a VCF record tagged SOURCE=BACKFILL when both
                // anchors resolve uniquely on the same reference contig.
                if (rp_ok && lpl > 0 && rpl > 0) {
                    uint64_t left_walk_fwd  = left_path[lpl - 1];
                    uint64_t right_walk_fwd = right_path[rpl - 1];
                    int emitted = emit_backfill_vcf(
                        eva, &rpctx,
                        left_anchor, left_walk_fwd,
                        right_anchor, right_walk_fwd,
                        seq_buf, seq_len, cov);
                    if (emitted) eva->n_backfill_vcf++;
                }

                // Mark every canonical k-mer along the accepted path as used.
                u64set_add(eva->used_kmers, y_can);
                for (int ii = 0; ii < lpl; ii++) {
                    u64set_add(eva->used_kmers, min_hash_key(left_path[ii], k));
                }
                for (int ii = 0; ii < rpl; ii++) {
                    u64set_add(eva->used_kmers, min_hash_key(right_path[ii], k));
                }
                eva->n_backfill_novel++;
                free(seq_buf);
            } else {
                // Contamination: cannot reach reference anchors on both sides.
                // IMPORTANT: only the starting k-mer is flagged; the k-mers
                // traversed by the failed walk are NOT marked, so they remain
                // candidates in subsequent iterations of this loop. The flag
                // is stored in contam_kmers (NOT used_kmers) so that a later
                // walk which happens to step onto this k-mer is treated as a
                // dead-end/continuation target rather than a valid anchor.
                unsigned char kseq[128];
                uint64_acgt(y_can, kseq, k); kseq[k] = '\0';
                const char *reason;
                if (r_left_last != 1 && r_right_last != 1) reason = "BOTH_SIDES_FAIL";
                else if (r_right_last != 1)               reason = "RIGHT_FAIL";
                else                                       reason = "LEFT_FAIL";
                fprintf(contam_fp, "%s\t%d\t%s\n", kseq, cov, reason);
                if (eva->contam_kmers != NULL) {
                    u64set_add(eva->contam_kmers, y_can);
                }
                eva->n_backfill_contam++;
            }
        }
    }

    free(left_path);
    free(right_path);
    fclose(novel_fp);
    fclose(contam_fp);
    if (rp_ok) ref_pos_ctx_free(&rpctx);
    fprintf(stderr,
            "Back-fill (iter %d): unique-NGS=%d, novel=%d, contamination=%d, vcf-emitted=%d\n",
            eva->iteration, eva->n_backfill_unique,
            eva->n_backfill_novel, eva->n_backfill_contam,
            eva->n_backfill_vcf);
}

// Fix memory management in main iteration loop
int main(int argc, char *argv[])
{
    int c, k = 31, p = KC_BITS, block_size = 10000000, n_thread = 3, min_cov = 3, assem_min_cov = 8, insert_size = 1000;
    float error_rate = 0.025f;
    int num_iters = 3;  // Default number of iterations
    int max_assem_cov = 0; // Default: no max coverage limit
    int backfill_enabled = 1; // Back-fill of unique NGS k-mers enabled by default
    int backfill_max_ext = 0; // 0 => use insert_size
    int backfill_min_cov_override = 0; // 0 => use -a value
    char *output_base = NULL;

    ketopt_t o = KETOPT_INIT;
    int fix_enabled = 0;
    static ko_longopt_t long_options[] = {
        { "fix", ko_optional_argument, 128 },
        { "no-backfill", ko_no_argument, 129 },
        { "backfill-len", ko_required_argument, 130 },
        { "backfill-min-cov", ko_required_argument, 131 },
        { "help", ko_no_argument, 132 },
        { 0, 0, 0 }
    };
    
    while ((c = ketopt(&o, argc, argv, 1, "hk:t:c:a:l:e:o:n:m:", long_options)) >= 0) {
        if (c == 'h' || c == 132) {
            usage(k, n_thread, min_cov, assem_min_cov, insert_size, error_rate, max_assem_cov);
            return 0;
        }
        else if (c == '?' || c == ':') {
            fprintf(stderr, "Error: invalid or incomplete option\n");
            usage(k, n_thread, min_cov, assem_min_cov, insert_size, error_rate, max_assem_cov);
            return 1;
        }
        if (c == 'k') k = atoi(o.arg);
        else if (c == 't') n_thread = atoi(o.arg);
        else if (c == 'c') min_cov = atoi(o.arg);
        else if (c == 'a') assem_min_cov = atoi(o.arg);
        else if (c == 'm') max_assem_cov = atoi(o.arg);
        else if (c == 'l') insert_size = atoi(o.arg); 
        else if (c == 'e') error_rate = atof(o.arg);
        else if (c == 'n') num_iters = atoi(o.arg);
        else if (c == 128) {
            fix_enabled = 1;
        }
        else if (c == 129) {
            backfill_enabled = 0;
        }
        else if (c == 130) {
            backfill_max_ext = atoi(o.arg);
        }
        else if (c == 131) {
            backfill_min_cov_override = atoi(o.arg);
        }
        else if (c == 'o') output_base = o.arg;
    }

    if (argc - o.ind < 2) {
        usage(k, n_thread, min_cov, assem_min_cov, insert_size, error_rate, max_assem_cov); // Pass max_assem_cov
        return 1;
    }

    if (!output_base) {
        fprintf(stderr, "Error: Output base name (-o) is required\n");
        return 1;
    }

    fprintf(stderr, "k-mer size: %d\n", k);
    
    // Calculate the number of files
    int f_num = argc - o.ind;
    
    // Check if reference file exists
    if (access(argv[o.ind], F_OK) != 0) {
        fprintf(stderr, "Error: Reference file '%s' does not exist or is not accessible\n", argv[o.ind]);
        return 1;
    }

    // Check if all NGS files exist before starting
    for (int i = 1; i < f_num; i++) {
        if (access(argv[o.ind + i], F_OK) != 0) {
            fprintf(stderr, "Error: NGS file '%s' does not exist or is not accessible\n", argv[o.ind + i]);
            return 1;
        }
    }
    
    fprintf(stderr, "Counting k-mers of NGS file 1  ......\n");
    
    kc_c4x_t *h, *hr;
    h = count_file(argv[o.ind + 1], k, p, block_size, n_thread);
    
    int c_f_n = 2;
    while(c_f_n < f_num ) {
        fprintf(stderr, "Counting k-mers of NGS file %d ......\n", c_f_n );
        h = count_file2(argv[o.ind + c_f_n ], h, k, p, block_size, n_thread);  
        c_f_n = c_f_n + 1;
    }

    // Update the print_hist call to include the output_base parameter
    print_hist(h, n_thread, output_base);

    //fprintf(stderr, "Analyzing k-mers of reference sequence ......\n");
    //hr = count_file(argv[o.ind + 1], k, p, block_size, n_thread);

    fprintf(stderr, "Analyzing k-mers of reference sequence ......\n");
    hr = count_file(argv[o.ind], k, p, block_size, n_thread);

    evaluation_t eva;
    memset(&eva, 0, sizeof(eva));  // Zero-initialize all fields
    eva.h = h;
    eva.hr = hr;
    eva.k = k;
    eva.p = p;
    eva.error_rate = error_rate;
    eva.fix_enabled = fix_enabled;
    eva.max_assem_cov = max_assem_cov; // Set max coverage in eva struct
    eva.var_count = 0;
    eva.var_capacity = 0;
    eva.variations = NULL;
    eva.output_base = output_base;  // Set the output_base in the eva struct

    // Allocate path search arrays (moved from globals)
    eva.all_nodes_capacity = MAX_ALL_NODES;
    MALLOC(eva.all_nodes, eva.all_nodes_capacity);
    MALLOC(eva.term_nodes, Max_Path_Num + 1);
    MALLOC(eva.good_term_nodes, Max_Path_Num + 1);
    eva.low_quality_fp = NULL;
    eva.extent_recursion_depth = 0;

    // Back-fill state
    eva.used_kmers = u64set_init();
    eva.contam_kmers = u64set_init();
    eva.backfill_min_cov = backfill_min_cov_override > 0 ? backfill_min_cov_override : assem_min_cov;
    eva.backfill_max_ext = backfill_max_ext > 0 ? backfill_max_ext : insert_size;

    char *current_ref = argv[o.ind];
    for (int iter = 1; iter <= num_iters; iter++) {
        // Open VCF output for this iteration
        char vcf_fn[256];
        snprintf(vcf_fn, sizeof(vcf_fn), "%s.iter%d.vcf", output_base, iter);
        FILE *vcf_fp = fopen(vcf_fn, "w");
        if (!vcf_fp) {
            fprintf(stderr, "Error: Could not open VCF file %s\n", vcf_fn);
            continue;
        }
        
        fprintf(vcf_fp, "##fileformat=VCFv4.5\n");
        fprintf(vcf_fp, "##ProGenFixerVersion=%s\n", PROGENFIXER_VERSION);
        fprintf(vcf_fp, "##ProGenFixerCommand=");
        for (int i = 0; i < argc; i++) {
            fprintf(vcf_fp, "%s%s", argv[i], (i == argc - 1) ? "" : " ");
        }
        fprintf(vcf_fp, "\n");

        fprintf(vcf_fp, "##INFO=<ID=KMER_COV,Number=1,Type=Integer,Description=\"K-mer coverage of the variant path\">\n");
        fprintf(vcf_fp, "##INFO=<ID=VARTYPE,Number=1,Type=String,Description=\"Variant type (INS, DEL, SUB)\">\n");
        fprintf(vcf_fp, "##INFO=<ID=SOURCE,Number=1,Type=String,Description=\"Origin of the variant call: VARCALL (reference-anchored variant calling with path assembly) or BACKFILL (recovered from NGS-unique k-mers via greedy De Bruijn graph walk with two-sided reference anchoring)\">\n");
        fprintf(vcf_fp, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");

        // Count current reference k-mers
        fprintf(stderr, "Counting k-mers in reference for iteration %d...\n", iter);
        kc_c4x_t *hr = count_file(current_ref, k, p, block_size, n_thread);
        if (!hr) {
            fprintf(stderr, "Error: Failed to count k-mers in reference %s\n", current_ref);
            fclose(vcf_fp);
            continue;
        }

        // Initialize evaluation struct
        eva.hr = hr;
        eva.vcf_out = vcf_fp;
        eva.iteration = iter;
        
        // Free previous variations if any
        free_variations(&eva);
        
        // Reset pointers to prevent dangling pointers
        eva.var_locs = NULL;
        eva.kms = NULL;

        // Reset used-k-mer set at the start of each iteration: the
        // reference changes between iterations so "unique NGS k-mers"
        // are recomputed fresh.
        if (eva.used_kmers != NULL) {
            u64set_destroy(eva.used_kmers);
        }
        eva.used_kmers = u64set_init();
        if (eva.contam_kmers != NULL) {
            u64set_destroy(eva.contam_kmers);
        }
        eva.contam_kmers = u64set_init();

        // Run analysis
        fprintf(stderr, "Running analysis for iteration %d...\n", iter);
        analysis_ref_seq(&eva, current_ref, insert_size, min_cov, assem_min_cov);

        // Back-fill: analyze NGS-unique k-mers that variant calling did not consume.
        // Must run BEFORE closing vcf_fp because back-fill emits its own VCF
        // records (tagged SOURCE=BACKFILL) into the same file.
        if (backfill_enabled) {
            fprintf(stderr, "Running back-fill for iteration %d...\n", iter);
            backfill_unique_kmers(&eva, current_ref);
        }
        fclose(vcf_fp);

        // Apply corrections if requested and we found any unique variations.
        if (fix_enabled && eva.var_count > 0) {
            char new_ref[256];
            snprintf(new_ref, sizeof(new_ref), "%s.iter%d.fasta", output_base, iter);
            fprintf(stderr, "Applying %d variations to create %s\n", eva.var_count, new_ref);
            apply_variations(&eva, current_ref, new_ref);
            
            // Update current_ref for next iteration
            if (iter > 1) {
                free(current_ref);
            }
            current_ref = strdup(new_ref);
            fprintf(stderr, "Next reference: %s\n", current_ref);
        } else if (fix_enabled) {
            fprintf(stderr, "No variations found in iteration %d, using same reference for next iteration\n", iter);
        }
        
        // Cleanup from this iteration
        free_variations(&eva);
        
        // Free the reference hash for this iteration
        for (int i = 0; i < (1<<p); i++) {
            kc_c4_destroy(hr->h[i]);
        }
        free(hr->h);
        free(hr);
    }

    // Final cleanup
    if (eva.low_quality_fp) {
        fclose(eva.low_quality_fp);
        eva.low_quality_fp = NULL;
    }
    free(eva.all_nodes);
    free(eva.term_nodes);
    free(eva.good_term_nodes);
    free_variations(&eva);
    if (eva.used_kmers != NULL) {
        u64set_destroy(eva.used_kmers);
        eva.used_kmers = NULL;
    }
    if (eva.contam_kmers != NULL) {
        u64set_destroy(eva.contam_kmers);
        eva.contam_kmers = NULL;
    }
    // Free NGS k-mer hash
    for (int i = 0; i < (1<<p); i++) {
        kc_c4_destroy(h->h[i]);
    }
    free(h->h);
    free(h);
    // Note: initial hr is freed inside the loop on first iteration (eva.hr = hr)
    // Free current_ref if it was allocated
    if (current_ref != argv[o.ind]) {
        free(current_ref);
    }

    return 0;
}

void usage(int k, int n_thread, int min_cov, int assem_min_cov, int insert_size, float error_rate, int max_assem_cov) { // Added max_assem_cov parameter
    fprintf(stderr, "\n");
    fprintf(stderr, "ProGenFixer: an ultra-fast and accurate tool for correcting prokaryotic genome sequences using a mapping-free algorithm\n");
    fprintf(stderr, "Version %s  Author: Lifu Song songlf@tib.cas.cn\n", PROGENFIXER_VERSION);
    fprintf(stderr, "\n");
    fprintf(stderr, "Usage: ProGenFixer [options] Reference NGS_files -o output_prefix\n");
    fprintf(stderr, "       [Supporting formats: fq, fa, fq.gz, fa.gz]\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "  -k INT     k-mer size [%d]\n", k);
    fprintf(stderr, "  -c INT     minimal k-mer coverage for identifying variation regions [%d]\n", min_cov);
    fprintf(stderr, "  -a INT     minimal k-mer coverage for assemble-based variant calling [%d]\n", assem_min_cov);
    fprintf(stderr, "  -m INT     maximal k-mer coverage for assemble-based variant calling [%d, 0=no limit]\n", max_assem_cov);
    fprintf(stderr, "  -l INT     maximal assembly length [%d]\n", insert_size);
    fprintf(stderr, "  -t INT     number of threads [%d]\n", n_thread);
    // fprintf(stderr, "  -e FLOAT   sequencing error rate for p-value calculation [%g]\n", error_rate);
    fprintf(stderr, "  -n INT     number of correction iterations [3]\n");
    fprintf(stderr, "  -o STR     base name for output files [required]\n");
    fprintf(stderr, "  -h, --help  show this help message\n");
    fprintf(stderr, "  --fix      enable reference correction \n");
    fprintf(stderr, "  --no-backfill       disable back-fill of NGS-unique k-mers\n");
    fprintf(stderr, "  --backfill-len INT  max extension length per side for back-fill [uses -l]\n");
    fprintf(stderr, "  --backfill-min-cov INT  min NGS k-mer coverage for back-fill [uses -a]\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "Examples:\n");
    fprintf(stderr, "  ProGenFixer ref_genome.fa reads.fq -o results --fix\n");
    fprintf(stderr, "  ProGenFixer ref_genome.fa reads1.fq reads2.fq -o results -a 5 --fix\n");
    fprintf(stderr, "  ProGenFixer ref_genome.fa reads1.fq reads2.fq -o results -c 4 -a 6 -m 100 -n 3 --fix\n"); // Added example with -m
    fprintf(stderr, "\n");
}
