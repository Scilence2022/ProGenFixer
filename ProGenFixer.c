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

// ---------------------------------------------------------------------------
// K-mer integer type. A k-mer is packed 2 bits per base, so a 64-bit integer
// holds k <= 31 and a 128-bit one k <= 63. The Makefile compiles this file
// twice: PGF_KMER_BITS=64 (the real main) and PGF_KMER_BITS=128 (entry point
// pgf_main_k128). main() hands any 31 < k <= 63 run to the 128-bit copy, so
// the default k keeps 64-bit speed and memory.
// ---------------------------------------------------------------------------
#ifndef PGF_KMER_BITS
#define PGF_KMER_BITS 64
#endif
#ifndef PGF_ENTRY
#define PGF_ENTRY main
#endif
#if PGF_KMER_BITS == 128
#ifndef __SIZEOF_INT128__
#error "PGF_KMER_BITS=128 needs a compiler with unsigned __int128"
#endif
typedef unsigned __int128 km_t;
#define MAX_KMER_SIZE 63
#elif PGF_KMER_BITS == 64
typedef uint64_t km_t;
#define MAX_KMER_SIZE 31
#else
#error "PGF_KMER_BITS must be 64 or 128"
#endif
// Largest -k this binary accepts (k > MAX_KMER_SIZE is handed over to the
// 128-bit copy when it is linked in).
#if defined(PGF_DISPATCH) && PGF_KMER_BITS == 64
#define PGF_MAX_K 63
int pgf_main_k128(int argc, char *argv[]);
#else
#define PGF_MAX_K MAX_KMER_SIZE
#endif

static inline km_t km_mask(int k) { return ((km_t)1 << (2 * k)) - 1; }

// 64 bits summarising a k-mer, for hash functions that take 64-bit input.
static inline uint64_t km_fold64(km_t x)
{
#if PGF_KMER_BITS == 128
    return (uint64_t)x ^ (uint64_t)(x >> 64);
#else
    return x;
#endif
}

#define PROGENFIXER_VERSION "v1.3.0"

// Forward declaration to avoid implicit declaration warning for usage()
static void usage(int k, int n_thread, int min_cov, int assem_min_cov, int insert_size, float error_rate, int max_assem_cov);
#include "khashl.h" // hash table
#define KC_BITS 12
#define KC_MAX ((1<<KC_BITS) - 1)
#define kc_c4_eq(a, b) ((a)>>KC_BITS == (b)>>KC_BITS) // lower 10 bits for counts; higher bits for k-mer
#define kc_c4_hash(a) ((khint_t)((a)>>KC_BITS))

#include "bbf.h" // blocked Bloom filter (optional singleton pre-filter, --bloom)
#define BLOOM_N_HASH     4   // probes per k-mer
#define BLOOM_BITS_MIN   (KC_BITS + BBF_BLK_SHIFT) // one 512-bit block per partition
#define BLOOM_BITS_MAX   40  // 128 GiB
#define BLOOM_AUTO_MAX   36  // 8 GiB: cap for the size chosen from the input

#define Max_Path_Num 1000
//#define Max_Path_Len 1000
#define Max_Cov_Ratio 3
#define MAX_REP_KM_NUM 100
#define MAX_COV_RATIO 100
#define MAX_ALL_NODES (Max_Path_Num * 2000)
#define LOW_COV_INIT 10000
#define MAX_EXTENT_RECURSION 5
#define MAX_EXTENT_DISTANCE 1000

#define AUTO_ASSEM_FRAC 0.35   // automatic -a: fraction of single-copy k-mer depth
#define AUTO_ASSEM_MIN 3
#define AUTO_ASSEM_MAX 8

#define DEBUG 0

// Define a macro for debug output that is only enabled when the DEBUG flag is set
#if DEBUG
#define debug_print(fmt, ...) \
    fprintf(stdout, "%s:%d:%s(): " fmt, __FILE__, __LINE__, __func__, ##__VA_ARGS__)
#else
#define debug_print(fmt, ...) \
    do {} while (0)
#endif

KHASHL_SET_INIT(KH_LOCAL, kc_c4_t, kc_c4, km_t, kc_c4_hash, kc_c4_eq)

// Simple uint64 hash set for tracking NGS k-mers already consumed by variant
// paths or back-fill paths. Canonical k-mers (min of forward/reverse) are
// stored. Uses a multiplicative hash over the full 64-bit key.
static inline khint_t km_khash(km_t key)
{
    uint64_t x = km_fold64(key);
    return (khint_t)((x ^ (x >> 32)) * 2654435769u);
}
#define u64_hashfn(x) km_khash(x)
#define u64_equalfn(a, b) ((a) == (b))
KHASHL_SET_INIT(KH_LOCAL, u64set_t, u64set, km_t, u64_hashfn, u64_equalfn)

static inline int u64set_contains(u64set_t *s, km_t key) {
    if (s == NULL) return 0;
    khint_t it = u64set_get(s, key);
    return it != kh_end(s);
}

static inline void u64set_add(u64set_t *s, km_t key) {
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
//                  After indexing, the remaining bits of such an entry hold
//                  the index of its first occurrence in ref_pos_ctx_t.occ_*;
//                  use refpos_occurrences() to read them.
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
KHASHL_MAP_INIT(KH_LOCAL, u64map_t, u64map, km_t, uint64_t, u64map_hashfn, u64map_equalfn)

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
static inline void u64map_refpos_upsert(u64map_t *m, km_t can, uint64_t packed) {
    if (m == NULL) return;
    int absent;
    khint_t it = u64map_put(m, can, &absent);
    if (absent) {
        kh_val(m, it) = packed;
    } else {
        kh_val(m, it) = kh_val(m, it) | REFPOS_AMBIG_BIT;
    }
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

static const unsigned char seq_nt4_table[256] = { // translate ACGT to 0123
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

static const unsigned char nt4_seq_table[4] = { // translate 0123 to ACGT
        'A', 'C', 'G', 'T'};


static inline uint64_t __attribute__((unused)) hash64(uint64_t key, uint64_t mask) // invertible integer hash function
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
    // Invert key = key ^ (key >> 28). For keys of at most 64 bits two terms
    // suffice: x = y ^ (y >> 28) ^ (y >> 56). (An earlier version applied two
    // extra steps, which broke the inversion for every k >= 15.)
    tmp = key ^ key >> 28; 	key = key ^ tmp >> 28;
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


// Invertible hash of a k-mer within its 2k bits; the table stores it and
// back-fill inverts it to recover NGS k-mers.
#if PGF_KMER_BITS == 128
// hash64()'s shifts are tuned for 64 bits: on 2k <= 126 bits its low bits,
// which pick the partition and bucket, would ignore the first ~30 bases.
// Use xorshift-by-half / odd-multiply rounds instead (murmur3 fmix style).
// x ^= x >> s with 2s >= 2k is its own inverse, and the multipliers are
// inverted mod 2^128.
#define KM_C1     (((km_t)0x9e3779b97f4a7c15ULL << 64) | 0xf39cc0605cedc835ULL)
#define KM_C2     (((km_t)0xc2b2ae3d27d4eb4fULL << 64) | 0x165667b19e3779f9ULL)
#define KM_C1_INV (((km_t)0x28969101c2282353ULL << 64) | 0x2f07eb1a988d4a1dULL)
#define KM_C2_INV (((km_t)0xad6cb8b6e8b0354aULL << 64) | 0xe9e9f4c41d6df849ULL)
static inline int km_half_bits(km_t mask) // k, for mask = 2^(2k) - 1
{
    uint64_t hi = (uint64_t)(mask >> 64), lo = (uint64_t)mask;
    int n = hi ? 128 - __builtin_clzll(hi) : (lo ? 64 - __builtin_clzll(lo) : 0);
    return (n + 1) / 2;
}
static inline km_t km_hash(km_t key, km_t mask)
{
    int s = km_half_bits(mask);
    key &= mask;
    key ^= key >> s; key = (key * KM_C1) & mask;
    key ^= key >> s; key = (key * KM_C2) & mask;
    key ^= key >> s;
    return key;
}
static inline km_t km_hash_inv(km_t key, km_t mask)
{
    int s = km_half_bits(mask);
    key ^= key >> s; key = (key * KM_C2_INV) & mask;
    key ^= key >> s; key = (key * KM_C1_INV) & mask;
    key ^= key >> s;
    return key;
}
#else
static inline km_t km_hash(km_t key, km_t mask) { return hash64(key, mask); }
static inline km_t km_hash_inv(km_t key, km_t mask) { return hash64i(key, mask); }
#endif

static unsigned char* uint64_acgt(km_t key, unsigned char* seq, unsigned char km_len){ //decode uint_64_t kmer  to actg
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

static km_t comp_rev(km_t x, unsigned char km_len){
    km_t y=0;
    int i, c;
    for(i=0;i<km_len;i++){
        y = y << 2;
        c = x & 3ULL;
        y = y | (3-c);
        x = x >> 2;
    }
    return y;
}


static km_t min_hash_key(km_t x, unsigned char km_len){
    km_t y = comp_rev(x, km_len);
    return (x < y) ? x:y;
}

typedef struct {
    int p; // suffix length; at least 8
    kc_c4_t **h; // 1<<p hash tables
    // Optional Bloom filter pre-pass (--bloom). Each partition h[i] gets its
    // own filter bf[i], so kt_for() workers stay lock-free.
    bbf_t **bf;        // NULL: no filter; otherwise 1<<p filters
    int recount;       // 1: only count k-mers already in the table (pass 2)
    int no_singletons; // 1: k-mers seen once were dropped from the table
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
    km_t *a;
} buf_c4_t;


static inline void c4x_insert_buf(buf_c4_t *buf, int p, km_t y) // insert a k-mer $y to a linear buffer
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
    km_t x[2], mask = km_mask(k), shift = (k - 1) * 2;
    for (i = l = 0, x[0] = x[1] = 0; i < len; ++i) {
        int c = seq_nt4_table[(uint8_t)seq[i]];
        if (c < 4) { // not an "N" base
            x[0] = (x[0] << 2 | c) & mask;                  // forward strand
            x[1] = x[1] >> 2 | (km_t)(3 - c) << shift;  // reverse strand
            if (++l >= k) { // we find a k-mer
                km_t y = x[0] < x[1]? x[0] : x[1];
                c4x_insert_buf(buf, p, km_hash(y, mask));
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

// Bloom filter probe hash. km_hash() is a bijection on 2k bits, so for small k
// the partition-stripped key has too few bits to address the filter; remix it
// to 64 bits (splitmix64 finalizer, also a bijection).
static inline uint64_t bloom_mix64(uint64_t x)
{
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static void worker_for(void *data, long i, int tid) // callback for kt_for()
{
    stepdat_t *s = (stepdat_t*)data;
    buf_c4_t *b = &s->buf[i];
    kc_c4x_t *hx = s->p->h;
    kc_c4_t *h = hx->h[i];
    bbf_t *bf = hx->bf ? hx->bf[i] : NULL;

    int j, p = hx->p;
    for (j = 0; j < b->n; ++j) {
        khint_t k;
        int absent;
        km_t key = b->a[j]>>p<<KC_BITS;
        if (hx->recount) { // pass 2 of --bloom: never add new k-mers
            k = kc_c4_get(h, key);
            if (k == kh_end(h)) continue;
        } else {
            // With a filter, the first sighting of a k-mer only sets its bits;
            // it enters the table from the second sighting (or a false positive).
            if (bf && bbf_insert(bf, bloom_mix64(km_fold64(b->a[j]>>p))) < bf->n_hashes) continue;
            k = kc_c4_put(h, key, &absent);
        }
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

// ---------------------------------------------------------------------------
// Optional Bloom filter pre-pass for NGS k-mer counting (--bloom), after
// yak count -b (https://github.com/lh3/yak).
//
// Most distinct k-mers in a read set are sequencing errors seen exactly once,
// and they dominate the hash table's memory. Pass 1 streams the reads through
// per-partition blocked Bloom filters and adds a k-mer to the table only from
// its second sighting. Pass 2 zeroes the counts and re-reads the input,
// counting only k-mers already in the table; entries created by Bloom false
// positives end at count 1 and are dropped. Every k-mer seen at least twice
// keeps its exact count, and k-mers seen once read as coverage 0. The filter's
// false-positive rate affects only memory, never the counts.
// ---------------------------------------------------------------------------
static void c4x_bloom_init(kc_c4x_t *h, int total_shift)
{
    int i, n = 1 << h->p;
    CALLOC(h->bf, n);
    for (i = 0; i < n; ++i) h->bf[i] = bbf_init(total_shift - h->p, BLOOM_N_HASH);
}

typedef struct {
    kc_c4x_t *h;
    uint64_t *n_set; // per partition
} bloom_bits_aux_t;

static void worker_bloom_bits(void *data, long i, int tid)
{
    bloom_bits_aux_t *a = (bloom_bits_aux_t*)data;
    a->n_set[i] = bbf_count_set_bits(a->h->bf[i]);
}

// Reports the filter's fill and estimated false-positive rate, then frees it.
static void c4x_bloom_finish(kc_c4x_t *h, int n_thread, int total_shift)
{
    int i, n = 1 << h->p;
    bloom_bits_aux_t a;
    uint64_t n_set = 0;
    a.h = h;
    CALLOC(a.n_set, n);
    kt_for(n_thread, worker_bloom_bits, &a, n);
    for (i = 0; i < n; ++i) {
        n_set += a.n_set[i];
        bbf_destroy(h->bf[i]);
    }
    free(a.n_set);
    free(h->bf);
    h->bf = NULL;
    double fill = (double)n_set / (double)(1ULL << total_shift);
    double fpr = pow(fill, BLOOM_N_HASH);
    fprintf(stderr, "Bloom filter: 2^%d bits (%.1f MiB), %.1f%% bits set, "
            "est. false-positive rate %.2f%%%s\n",
            total_shift, (double)(1ULL << (total_shift - 3)) / (1 << 20), 100.0 * fill, 100.0 * fpr,
            fpr > 0.05 ? " (consider a larger --bloom-bits to save more memory)" : "");
}

static void worker_reset_counts(void *data, long i, int tid)
{
    kc_c4_t *g = ((kc_c4x_t*)data)->h[i];
    khint_t k;
    for (k = 0; k < kh_end(g); ++k)
        if (kh_exist(g, k)) kh_key(g, k) &= ~(km_t)KC_MAX;
}

static void worker_drop_singletons(void *data, long i, int tid)
{
    kc_c4x_t *hx = (kc_c4x_t*)data;
    kc_c4_t *g = hx->h[i], *ng;
    khint_t k, n_keep = 0;
    for (k = 0; k < kh_end(g); ++k)
        if (kh_exist(g, k) && (kh_key(g, k) & KC_MAX) >= 2) ++n_keep;
    if (n_keep == kh_size(g)) return;
    // Rebuild rather than delete in place: khashl's backward-shift deletion
    // moves entries under a running iterator.
    ng = kc_c4_init();
    if (n_keep > 0) kc_c4_resize(ng, n_keep + n_keep / 3 + 1); // stay under the 0.75 load limit
    for (k = 0; k < kh_end(g); ++k) {
        int absent;
        if (kh_exist(g, k) && (kh_key(g, k) & KC_MAX) >= 2)
            kc_c4_put(ng, kh_key(g, k), &absent);
    }
    kc_c4_destroy(g);
    hx->h[i] = ng;
}

static uint64_t c4x_size(const kc_c4x_t *h)
{
    uint64_t n = 0;
    for (int i = 0; i < 1 << h->p; ++i) n += kh_size(h->h[i]);
    return n;
}

// Bloom filter size (log2 bits) from the input size: ~2 bits per sequenced
// base, which keeps the false-positive rate near 1% for typical Illumina data
// (yak recommends 2^37 bits for ~90 Gb of human reads).
static int bloom_auto_bits(char **fns, int n_fns)
{
    double bases = 0;
    for (int i = 0; i < n_fns; i++) {
        FILE *fp = fopen(fns[i], "rb");
        if (!fp) continue;
        unsigned char magic[2] = {0, 0};
        size_t got = fread(magic, 1, 2, fp);
        fseek(fp, 0, SEEK_END);
        long size = ftell(fp);
        fclose(fp);
        if (size <= 0) continue;
        int gz = got == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
        bases += (double)size * (gz ? 3.0 : 0.5); // FASTQ: ~half the bytes are bases; gzip ~4-6x
    }
    int s = BLOOM_BITS_MIN;
    while (s < BLOOM_AUTO_MAX && (double)(1ULL << s) < 2.0 * bases) s++;
    return s;
}

// Counts the k-mers of all NGS files into one table; with bloom_shift > 0
// uses the two-pass Bloom filter scheme above.
static kc_c4x_t *count_ngs_files(char **fns, int n_fns, int k, int p, int block_size,
                                 int n_thread, int bloom_shift)
{
    kc_c4x_t *h = c4x_init(p);
    int n_pass = bloom_shift > 0 ? 2 : 1;
    if (bloom_shift > 0) c4x_bloom_init(h, bloom_shift);
    for (int pass = 1; pass <= n_pass; pass++) {
        if (pass == 2) {
            c4x_bloom_finish(h, n_thread, bloom_shift);
            fprintf(stderr, "Distinct k-mers after Bloom pass 1: %" PRIu64 "\n", c4x_size(h));
            kt_for(n_thread, worker_reset_counts, h, 1 << p);
            h->recount = 1;
        }
        for (int i = 0; i < n_fns; i++) {
            fprintf(stderr, "Counting k-mers of NGS file %d%s ......\n", i + 1,
                    n_pass == 1 ? "" : pass == 1 ? " (Bloom pass 1/2)" : " (Bloom pass 2/2)");
            if (!count_file2(fns[i], h, k, p, block_size, n_thread)) {
                fprintf(stderr, "Error: cannot read NGS file '%s'\n", fns[i]);
                exit(1);
            }
        }
    }
    if (bloom_shift > 0) {
        h->recount = 0;
        kt_for(n_thread, worker_drop_singletons, h, 1 << p);
        h->no_singletons = 1;
        fprintf(stderr, "Distinct k-mers seen at least twice: %" PRIu64 "\n", c4x_size(h));
    }
    return h;
}

static int kmer_cov(km_t kmer, km_t mask, kc_c4x_t *h){

    int j, cov=0;
    khint_t x;
    km_t a_key;
    km_t hash_key = km_hash(kmer, mask);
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


static inline void __attribute__((unused)) add_kmer(km_t y, km_t mask, kc_c4x_t *h)
{
    int p = h->p;
    km_t y_hash = km_hash(y, mask);
    int pre = y_hash & ((1<<p) - 1);
    khint_t k;
    int absent;
    k = kc_c4_put(h->h[pre], y_hash>>p<<KC_BITS, &absent);
    if ((kh_key(h->h[pre], k) & KC_MAX) < KC_MAX) ++kh_key(h->h[pre], k);

}

static int __attribute__((unused)) insert_kms(km_t *kms, km_t y, int km_num) // insert a k-mer $y to a %kms array, Lifu Song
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

static kms_stats_t __attribute__((unused)) kms_stats(km_t *kms, int km_num, km_t mask, kc_c4x_t *h){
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


static int seq_kmers(km_t *kms, int k, int len, const char *seq) // insert k-mers in $seq to $kms
{
    int i, l, km_num=0;
    km_t x[2], mask = km_mask(k);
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
    km_t kmer_s;
    km_t kmer_t;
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
    km_t kmer;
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

    km_t *kms;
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
    int backfill_enabled;    // run the NGS-unique k-mer walk (--no-backfill clears it)
    int n_backfill_refsupported; // stats: single-copy alleles not applied because
                                 // the reference allele is also in the reads
    int contig_depth;        // median NGS coverage of single-copy k-mers of the
                             // contig being analysed (fallback for local depth)

    // Repeat resolution: placement of variants inside multi-copy repeats and
    // genotyping of tandem arrays from a read-level pass over the NGS files.
    int repeat_resolve;      // enabled unless --no-repeat-resolve
    int repeat_window;       // bp searched on each side of a candidate locus
                             // for copy-specific (unique) reference k-mers
    char **ngs_files;        // NGS input files, in command-line order
    int n_ngs_files;
    int n_rep_events;        // stats: alt paths with >1 candidate repeat copy
    int n_rep_pass;          // stats: repeat-copy records emitted as PASS
    int n_rep_flagged;       // stats: repeat-copy records flagged RepeatAmbiguous
    int n_tr_loci;           // stats: tandem arrays examined
    int n_tr_calls;          // stats: tandem-array length changes emitted

    // VARCALL records held back until back-fill has run (borrowed paths whose
    // coverage fits one copy; see borrowed_path_acceptable).
    variation_t *deferred;
    int *deferred_cov;
    int n_deferred, cap_deferred;
    // Records written but not applied (RepeatAmbiguous / RefSupported); a
    // deferred call near one of them is superseded as well.
    variation_t *noapply;
    int n_noapply, cap_noapply;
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

static void variation_list_push(variation_t **list, int *n, int *cap, const char *chrom, int pos,
                                const char *ref, size_t ref_len, const char *alt, size_t alt_len,
                                const char *type)
{
    if (*n == *cap) {
        *cap = *cap ? *cap * 2 : 16;
        REALLOC(*list, *cap);
    }
    variation_t *v = &(*list)[(*n)++];
    memset(v, 0, sizeof(*v));
    v->chrom = pgf_strndup(chrom, strlen(chrom));
    v->pos = pos;
    v->ref = pgf_strndup(ref, ref_len);
    v->alt = pgf_strndup(alt, alt_len);
    strncpy(v->type, type, sizeof(v->type) - 1);
}

static void variation_list_free(variation_t **list, int *n, int *cap)
{
    for (int i = 0; i < *n; i++) {
        free((*list)[i].chrom);
        free((*list)[i].ref);
        free((*list)[i].alt);
    }
    free(*list);
    *list = NULL;
    *n = *cap = 0;
}

static void defer_varcall(evaluation_t *eva, const char *chrom, int pos, const char *ref,
                          const char *alt, const char *type, int cov)
{
    int cap = eva->cap_deferred;
    variation_list_push(&eva->deferred, &eva->n_deferred, &eva->cap_deferred, chrom, pos,
                        ref, strlen(ref), alt, strlen(alt), type);
    if (eva->cap_deferred != cap) REALLOC(eva->deferred_cov, eva->cap_deferred);
    eva->deferred_cov[eva->n_deferred - 1] = cov;
}

// Forward declarations to avoid implicit declaration warnings for functions used before definition
static int extent_var_loc(evaluation_t *eva, km_t *kms, var_location *var_loc, int assem_min_cov, int dis);
static int best_term_node(evaluation_t *eva, int pos_s, int pos_t, int good_term_node_num,
                   int anchor_min_cov, int *suspect_out);
static int median_int(int *v, int n);
static int local_single_copy_depth(evaluation_t *eva, int pos_s, int pos_t);
static int varcall_path_check(evaluation_t *eva, int pos_s, int pos_t, int path_index,
                              int n_paths, int anchor_min_cov);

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

// Main coverage peak of a k-mer histogram: the most frequent coverage after
// the first trough that follows the error k-mers at coverage 1-2. Returns 0
// when no trough is found (e.g. tiny inputs). $first is the lowest coverage
// the histogram can hold: 2 when --bloom dropped the singletons.
static int histogram_depth_peak(const uint64_t *cnt, int n, int first)
{
    int c = first;
    while (c + 1 < n && cnt[c + 1] <= cnt[c]) c++;   // walk down the error slope
    if (c + 1 >= n || c < 2) return 0;
    int peak = c;
    for (int i = c; i < n; i++) if (cnt[i] > cnt[peak]) peak = i;
    return cnt[peak] > cnt[c] ? peak : 0;
}

// Writes <output_base>.histo and returns the estimated single-copy k-mer
// depth (0 if unknown).
static int print_hist(const kc_c4x_t *h, int n_thread, const char *output_base)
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
			return 0; // Exit if allocation fails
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
		return 0; // Exit if allocation fails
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
		int depth = histogram_depth_peak(cnt, (int)hist_size, h->no_singletons ? 2 : 1);
		free(cnt);
		return depth;
	}
	
	// Write histogram data to file
	for (i = 1; i < hist_size; ++i) // Iterate up to hist_size
		fprintf(fp, "%d\t%ld\n", i, (long)cnt[i]);
	
	fclose(fp);
	fprintf(stderr, "K-mer histogram written to %s\n", histo_fn);

	int depth = histogram_depth_peak(cnt, (int)hist_size, h->no_singletons ? 2 : 1);
	free(cnt);
	return depth;
}


// Add comparison function
static int compare_variations(const void *a, const void *b) {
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

static int path_node_num(path_node *term_node){
    path_node *p_node;
    int node_num=1;
    p_node = term_node;

    while(p_node->pre_node){
        node_num++;
        p_node = p_node->pre_node;
    }
    return node_num;
}


static int __attribute__((unused)) nodes_path(path_node *term_node, unsigned char *path_seq, int k){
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

static km_t* nodes_to_kms(path_node *term_node, int k){
    path_node *p_node = term_node;
    km_t *kms;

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


static int nodes_path_cov( evaluation_t *eva, path_node *term_node){
    kc_c4x_t *h = eva->h;
    path_node *p_node = term_node;
    int k = eva->k;
    km_t mask = km_mask(k); //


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


static float __attribute__((unused)) nodes_path_p_value( evaluation_t *eva, path_node *term_node){
    kc_c4x_t *h = eva->h;
    path_node *p_node = term_node;
    int k = eva->k;
    float error_rate = eva->error_rate;
    km_t mask = km_mask(k); //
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




static unsigned char* kms_to_seq(unsigned char *aseq, km_t *kms, int start, int term){
    int i=0, l = term-start+1;
    while(i<l){
        int n = kms[start + i] % 4;
        *(aseq + i)  = nt4_seq_table[n];
        i = i + 1;
    }
    aseq[l] = '\0';
    return aseq;
}


static int slim_path(evaluation_t *eva, var_location *a_var, var_location *new_var, km_t *path_kms, int path_nodes_num){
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
// With defer != 0 the call is held back (see borrowed_path_acceptable) and
// its k-mers are not marked as used, so back-fill can still assemble a
// competing allele from the same reads.
static int output_path(evaluation_t *eva, int var_loc_p, int path_index, int defer){ 
    // fprintf(stdout, "\n\n\n##### output_path() \n");
    int k = eva->k;
    //Sliming path
    var_location ref_var;
    ref_var.pos_s = eva->var_locs[var_loc_p].pos_s;
    ref_var.pos_t = eva->var_locs[var_loc_p].pos_t;

    path_node *p_node = eva->good_term_nodes[path_index];
    int path_nodes_num = path_node_num(eva->good_term_nodes[path_index]);
    
    km_t *path_kms = nodes_to_kms(p_node, k);

    var_location seq_var;
    slim_path(eva, &ref_var, &seq_var, path_kms, path_nodes_num);

    int path_cov = nodes_path_cov(eva, eva->good_term_nodes[path_index]);

    // Record every canonical k-mer along the chosen variant path as "used"
    // so the back-fill phase will not re-analyze them.
    if (eva->used_kmers != NULL && !defer) {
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
    if (defer) {
        defer_varcall(eva, eva->var_locs[var_loc_p].name, vcf_pos,
                      (const char *)ref_seq, (const char *)path_seq, var_type, path_cov);
        free(path_kms);
        free(ref_seq);
        free(path_seq);
        return 0;
    }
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
static int var_path_search_ref(evaluation_t *eva, int var_loc_p, int max_path_len, int assem_min_cov){ 
    debug_print("##### var_path_search_ref() \n");
    
    // Validate input parameters
    if (!eva || !eva->var_locs || var_loc_p < 0) {
        fprintf(stderr, "Error: Invalid parameters in var_path_search_ref\n");
        return 0;
    }
    
    kc_c4x_t *h = eva->h;
    int k = eva->k;
    int max_assem_cov = eva->max_assem_cov; // Get max coverage from eva struct
    km_t mask = km_mask(k);
    
    // Safely access var_locs
    var_location a_var = eva->var_locs[var_loc_p];
    km_t kmer_s = a_var.kmer_s;
    km_t kmer_t = a_var.kmer_t;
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
            km_t kp = (*p_node).kmer<<2;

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

// Median NGS coverage of single-copy reference k-mers (reference count 1)
// within LOCAL_DEPTH_WINDOW k-mers of the region [pos_s, pos_t]. Falls back to
// the contig-wide value when fewer than LOCAL_DEPTH_MIN such k-mers are found
// (e.g. deep inside a long repeat).
#define LOCAL_DEPTH_WINDOW 1000
#define LOCAL_DEPTH_MIN 50
static int local_single_copy_depth(evaluation_t *eva, int pos_s, int pos_t)
{
    int k = eva->k;
    km_t mask = km_mask(k);
    int lo = pos_s - LOCAL_DEPTH_WINDOW, hi = pos_t + LOCAL_DEPTH_WINDOW;
    if (lo < 0) lo = 0;
    if (hi > eva->kms_count - 1) hi = eva->kms_count - 1;
    int *covs = NULL, n = 0;
    MALLOC(covs, hi - lo + 1 > 0 ? hi - lo + 1 : 1);
    for (int i = lo; i <= hi; i++) {
        if (i >= pos_s && i <= pos_t) continue;
        km_t can = min_hash_key(eva->kms[i], k);
        if (kmer_cov(can, mask, eva->hr) != 1) continue;
        int c = kmer_cov(can, mask, eva->h);
        if (c > 0) covs[n++] = c;
    }
    int d = n >= LOCAL_DEPTH_MIN ? median_int(covs, n) : eva->contig_depth;
    free(covs);
    return d;
}

// Assembly-based variation analysis of sepecific location. The greedy path searching is performed by var_path_search_ref() function.
static int var_analysis_ref(evaluation_t *eva, int var_loc_p, int max_path_len, int min_cov, int assem_min_cov){ 
    debug_print("##### var_analysis_ref() \n");
    // debuging scripts
    // km_t mask = (1ULL<<eva->k*2) - 1;
    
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
        
        int suspect = 0;
        int best_termnode_index = best_term_node(eva, eva->var_locs[var_loc_p].pos_s,
                                                 eva->var_locs[var_loc_p].pos_t,
                                                 good_term_node_num,
                                                 assem_min_cov > 0 ? assem_min_cov : min_cov,
                                                 &suspect);
        if (best_termnode_index >= 0) {
            int check = varcall_path_check(eva, eva->var_locs[var_loc_p].pos_s,
                                           eva->var_locs[var_loc_p].pos_t, best_termnode_index,
                                           good_term_node_num,
                                           assem_min_cov > 0 ? assem_min_cov : min_cov);
            if (check == 0) best_termnode_index = -1;
            else if (check == 2) suspect = 1;
        }
        if (best_termnode_index < 0) {
            // Every path reproduces another repeat copy while the reads still
            // carry the reference allele, or the chosen path failed
            // varcall_path_check(); leave the region to back-fill.
            good_term_node_num = 0;
        } else {
            output_path(eva, var_loc_p, best_termnode_index, suspect);
        }
    }
    if (good_term_node_num <= 0) {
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

// Choose among the assembled paths that join the two anchors of a region.
// Only the span where a path differs from the reference segment is compared
// (common leading/trailing k-mers are excluded). Criteria, in order:
//   1. fewest "borrowed" k-mers in that span, i.e. k-mers that occur
//      elsewhere in the reference;
//   2. parsimony: shortest differing span;
//   3. smallest length difference to the reference segment;
//   4. highest minimum k-mer coverage.
// In diverged paralogs a path can detour through another copy's k-mers and
// pick up that copy's alleles. The detour is as long and as well covered as
// the true path, so the old length/coverage rule chose between them by
// chance; its differing k-mers, however, all exist at the other copy, while
// a genuine new allele creates k-mers absent from the reference.
//
// A path whose differing k-mers ALL occur elsewhere in the reference
// ("fully borrowed") may simply reproduce another repeat copy. Such a path is
// accepted only if
//   (a) the reference allele it replaces is essentially absent from the
//       reads (median coverage of the replaced reference k-mers below
//       max(2, 15% of the single-copy depth)). An error in one repeat copy
//       leaves k-mers that no read carries; a genuine copy-specific allele
//       whose k-mers merely dipped below -c still has a few reads; and
//   (b) for k-mers borrowed from exactly one other copy (paralog pairs), the
//       coverage matches two copies rather than one: if the path were true
//       each k-mer would now occur at this copy and at the paralog. The
//       median of coverage / (2 x local single-copy depth) must reach
//       BORROWED_MIN_RATIO (the Poisson likelihood break-even for 2 vs 1
//       copies). With more copies the two hypotheses are too close to tell
//       apart, so the test is skipped.
// Returns 0 (reject) when (a) fails, 2 (suspect) when only (b) fails, and 1
// otherwise. A suspect path is not necessarily wrong - the other copy may be
// absent or different in the sample - so it is deferred: it is emitted after
// back-fill unless back-fill or repeat resolution places a competing allele
// within k bp (the detour case, where the true allele is a novel one that
// sits inside the region's anchor). Paths with a novel k-mer are accepted.
#define BORROWED_MIN_RATIO 0.7
static int local_single_copy_depth(evaluation_t *eva, int pos_s, int pos_t);

// *depth is the local single-copy depth for region [pos_s, pos_t]; it is
// computed on first use (pass a value < 0 to request that).
static int borrowed_path_acceptable(evaluation_t *eva, const km_t *path_kms, int from, int to,
                                    const km_t *ref_kms, int ref_from, int ref_to,
                                    int pos_s, int pos_t, int *depth_cache, int anchor_min_cov)
{
    if (to <= from) return 1;
    int k = eva->k;
    km_t mask = km_mask(k);
    for (int j = from; j < to; j++) {
        if (kmer_cov(min_hash_key(path_kms[j], k), mask, eva->hr) == 0) return 1;  // novel k-mer
    }
    if (*depth_cache < 0) *depth_cache = local_single_copy_depth(eva, pos_s, pos_t);
    int depth = *depth_cache;
    int n = to - from, m = 0;
    int *ratio_x100 = NULL, *copies = NULL;
    MALLOC(ratio_x100, n);
    MALLOC(copies, n);
    for (int j = from; j < to; j++) {
        km_t can = min_hash_key(path_kms[j], k);
        int c = kmer_cov(can, mask, eva->hr);
        int cov = kmer_cov(can, mask, eva->h);
        copies[m] = c;
        ratio_x100[m] = depth > 0 ? (int)(100.0 * cov / ((double)(c + 1) * depth)) : 0;
        m++;
    }
    int med_copies = median_int(copies, m);
    int med_ratio = median_int(ratio_x100, m);
    free(ratio_x100);
    free(copies);

    if (ref_to > ref_from) {
        int *rc = NULL, nr = 0;
        MALLOC(rc, ref_to - ref_from);
        for (int j = ref_from; j < ref_to; j++)
            rc[nr++] = kmer_cov(min_hash_key(ref_kms[j], k), mask, eva->h);
        int ref_support = median_int(rc, nr);
        free(rc);
        int supported = ref_support >= 2 &&
                        (depth > 0 ? ref_support >= 0.15 * depth : ref_support >= anchor_min_cov);
        if (supported) return 0;
    }
    if (med_copies == 1 && depth > 0 && med_ratio < (int)(100 * BORROWED_MIN_RATIO)) return 2;
    return 1;
}

static int best_term_node(evaluation_t *eva, int pos_s, int pos_t, int good_term_node_num,
                   int anchor_min_cov, int *suspect_out){
    debug_print("\n ###best_term_node() \n");
    int k = eva->k;
    int ref_n = pos_t - pos_s + 1;
    const km_t *ref_kms = eva->kms + pos_s;
    km_t mask = km_mask(k);
    int depth = -1;  // local single-copy depth, computed only if needed
    // Best accepted path [0] and best suspect path [1], ranked identically.
    int best_path[2] = { -1, -1 }, best_borrowed[2] = { INT_MAX, INT_MAX };
    int best_span[2] = { INT_MAX, INT_MAX }, best_len_diff[2] = { INT_MAX, INT_MAX };
    int best_cov[2] = { -1, -1 };

    for (int i = 0; i < good_term_node_num; i++) {
        int path_n = path_node_num(eva->good_term_nodes[i]);
        km_t *path_kms = nodes_to_kms(eva->good_term_nodes[i], k);
        int pre = 0;
        while (pre < path_n && pre < ref_n && path_kms[pre] == ref_kms[pre]) pre++;
        int suf = 0;
        while (suf < path_n - pre && suf < ref_n - pre &&
               path_kms[path_n - 1 - suf] == ref_kms[ref_n - 1 - suf]) suf++;
        int borrowed = 0;
        for (int j = pre; j < path_n - suf; j++) {
            if (kmer_cov(min_hash_key(path_kms[j], k), mask, eva->hr) > 0) borrowed++;
        }
        int consistent = borrowed_path_acceptable(eva, path_kms, pre, path_n - suf,
                                                  ref_kms, pre, ref_n - suf,
                                                  pos_s, pos_t, &depth, anchor_min_cov);
        free(path_kms);
        if (!consistent) continue;
        int g = consistent == 2;
        int span = (path_n > ref_n ? path_n : ref_n) - pre - suf;
        int len_diff = abs(path_n - ref_n);
        int cov = nodes_path_cov(eva, eva->good_term_nodes[i]);
        int better = borrowed != best_borrowed[g] ? borrowed < best_borrowed[g]
                   : span != best_span[g]         ? span < best_span[g]
                   : len_diff != best_len_diff[g] ? len_diff < best_len_diff[g]
                   : cov > best_cov[g];
        if (better) {
            best_path[g] = i;
            best_borrowed[g] = borrowed;
            best_span[g] = span;
            best_len_diff[g] = len_diff;
            best_cov[g] = cov;
        }
    }
    if (suspect_out) *suspect_out = best_path[0] < 0 && best_path[1] >= 0;
    return best_path[0] >= 0 ? best_path[0] : best_path[1];
}

// True when REF/ALT (trimmed of their common prefix and suffix, so they
// differ at both ends) consist of two edits separated by at least k-1
// unchanged bases: the longest run of equal bases with REF and ALT aligned at
// their starts or at their ends. Two repeat copies that share k-1 bases
// between their own differences let a de Bruijn walk switch from one copy to
// the other there, so such an allele can join the edit of one copy to the
// edit of another, and no read needs to carry both.
static int edits_copy_switch(const char *ref, int r_len, const char *alt, int a_len, int k)
{
    int n = r_len < a_len ? r_len : a_len;
    for (int side = 0; side < 2; side++) {
        int run = 0;
        for (int i = 0; i < n; i++) {
            char r = side == 0 ? ref[i] : ref[r_len - 1 - i];
            char a = side == 0 ? alt[i] : alt[a_len - 1 - i];
            run = r == a ? run + 1 : 0;
            if (run >= k - 1) return 1;
        }
    }
    return 0;
}

// Bases spelled by kms[from..to) (consecutive k-mers), into a malloc'ed string.
static char *kmers_spell(const km_t *kms, int from, int to, int k, int *len)
{
    static const char ACGT[4] = { 'A', 'C', 'G', 'T' };
    int n = to > from ? k + (to - from) - 1 : 0;
    char *s = NULL;
    MALLOC(s, n + 1);
    for (int i = 0; i < n && i < k; i++) s[i] = ACGT[(int)((kms[from] >> (2 * (k - 1 - i))) & 3)];
    for (int j = from + 1; j < to; j++) s[k + (j - from) - 1] = ACGT[(int)(kms[j] & 3)];
    s[n] = '\0';
    *len = n;
    return s;
}

static int cmp_km(const void *a, const void *b)
{
    km_t x = *(const km_t *)a, y = *(const km_t *)b;
    return x < y ? -1 : x > y;
}

// True when another assembled path of the region carries a k-mer that is
// absent from the reference and from the chosen path, i.e. a second allele.
static int varcall_competing_allele(evaluation_t *eva, int chosen, int n_paths)
{
    int k = eva->k;
    km_t mask = km_mask(k);
    int cn = path_node_num(eva->good_term_nodes[chosen]);
    km_t *ck = nodes_to_kms(eva->good_term_nodes[chosen], k);
    int m = 0;
    for (int j = 0; j < cn; j++) {
        km_t can = min_hash_key(ck[j], k);
        if (kmer_cov(can, mask, eva->hr) == 0) ck[m++] = can;
    }
    qsort(ck, m, sizeof(km_t), cmp_km);
    int found = 0;
    for (int i = 0; i < n_paths && !found; i++) {
        if (i == chosen) continue;
        int pn = path_node_num(eva->good_term_nodes[i]);
        km_t *pk = nodes_to_kms(eva->good_term_nodes[i], k);
        for (int j = 0; j < pn && !found; j++) {
            km_t can = min_hash_key(pk[j], k);
            if (kmer_cov(can, mask, eva->hr) == 0 &&
                bsearch(&can, ck, m, sizeof(km_t), cmp_km) == NULL) found = 1;
        }
        free(pk);
    }
    free(ck);
    return found;
}

// Checks on the path best_term_node() chose for region [pos_s, pos_t]. They
// never change which path is chosen; they only drop the call (returns 0) or
// hold it back like a suspect path (returns 2); 1 keeps it.
//
// The three situations are rare at k = 31 but common at longer k: reference
// k-mers near repeat boundaries become single-copy and k-mer depth falls, so
// coverage-drop regions open next to repeats while their anchors and the
// assembled paths still run through repeat copies. (On variants simulated in
// the repeats of the E. coli K-12 chromosome they caused all 14 false VARCALL
// records at k = 41-63; the checks change no call at k = 31 there.)
//
//  1. Copy-ambiguous region: the reference k-mers the path replaces occur at
//     two or more loci (median reference count >= 2). Every copy then holds
//     the same region and candidate paths, so the walk cannot tell which copy
//     an allele belongs to - e.g. two paralogous variants less than k bp
//     apart make both copies drop together, and the allele of one copy would
//     be written at both. The call is dropped if another path of the region
//     carries a different novel allele (the region holds the alleles of
//     several copies) or if the allele is two edits at least k-1 bp apart
//     (edits_copy_switch(): the walk may have joined two copies). Otherwise
//     it is held back, so back-fill and repeat resolution, which link alleles
//     to copy-specific k-mers in the reads, can place it - unless a replaced
//     k-mer is single-copy (its lost reads place the change here) or the
//     allele's coverage shows that all copies carry it (median novel k-mer
//     coverage >= BORROWED_MIN_RATIO x copies x single-copy depth).
//  2. Repeat-jump deletion: the path has no k-mer of its own (it joins two
//     copies of a direct or tandem repeat), so borrowed_path_acceptable()
//     had nothing to test, and the deleted single-copy reference k-mers are
//     still in the reads: a coverage dip, not a deletion. Dropped, as a fully
//     borrowed path whose reference allele is supported is.
//  3. Copied insertion: the path is at least k bp longer than the reference
//     segment and part of it is borrowed from elsewhere in the reference,
//     typically one more unit of a tandem repeat, walked from a multi-copy
//     anchor that already contains the true allele. Held back like (1).
static int varcall_path_check(evaluation_t *eva, int pos_s, int pos_t, int path_index,
                              int n_paths, int anchor_min_cov)
{
    int k = eva->k;
    km_t mask = km_mask(k);
    int ref_n = pos_t - pos_s + 1;
    const km_t *ref_kms = eva->kms + pos_s;
    int path_n = path_node_num(eva->good_term_nodes[path_index]);
    km_t *path_kms = nodes_to_kms(eva->good_term_nodes[path_index], k);
    int pre = 0;
    while (pre < path_n && pre < ref_n && path_kms[pre] == ref_kms[pre]) pre++;
    int suf = 0;
    while (suf < path_n - pre && suf < ref_n - pre &&
           path_kms[path_n - 1 - suf] == ref_kms[ref_n - 1 - suf]) suf++;
    int borrowed = 0, n_novel = 0;
    int *novel_cov = NULL;
    MALLOC(novel_cov, path_n > 0 ? path_n : 1);
    for (int j = pre; j < path_n - suf; j++) {
        km_t can = min_hash_key(path_kms[j], k);
        if (kmer_cov(can, mask, eva->hr) > 0) borrowed++;
        else novel_cov[n_novel++] = kmer_cov(can, mask, eva->h);
    }

    int verdict = 1, nr = ref_n - suf - pre;
    if (nr > 0) {
        int *copies = NULL, *covs = NULL, n1 = 0;
        MALLOC(copies, nr);
        MALLOC(covs, nr);
        for (int j = 0; j < nr; j++) {
            km_t can = min_hash_key(ref_kms[pre + j], k);
            copies[j] = kmer_cov(can, mask, eva->hr);
            if (copies[j] == 1) covs[n1++] = kmer_cov(can, mask, eva->h);
        }
        int med_copies = median_int(copies, nr);
        if (med_copies >= 2) {                                       // (1)
            // REF/ALT between the last shared and first shared k-mer
            int rl = 0, al = 0;
            char *rs = kmers_spell(ref_kms, pre > 0 ? pre - 1 : 0, ref_n - suf + (suf > 0), k, &rl);
            char *as = kmers_spell(path_kms, pre > 0 ? pre - 1 : 0, path_n - suf + (suf > 0), k, &al);
            int h = 0;
            while (rl > 1 && al > 1 && rs[rl - 1] == as[al - 1]) { rl--; al--; }
            while (rl - h > 1 && al - h > 1 && rs[h] == as[h]) h++;
            int copy_switch = edits_copy_switch(rs + h, rl - h, as + h, al - h, k);
            free(rs);
            free(as);
            if (copy_switch || varcall_competing_allele(eva, path_index, n_paths)) {
                verdict = 0;
            } else if (n1 == 0) {
                int c = copies[0];
                for (int j = 1; j < nr; j++) if (copies[j] < c) c = copies[j];
                int depth = eva->contig_depth;
                int all_copies = n_novel > 0 && depth > 0 &&
                                 median_int(novel_cov, n_novel) >= BORROWED_MIN_RATIO * c * depth;
                if (!all_copies) verdict = 2;
            }
        } else if (path_n - suf - pre <= 0 && med_copies == 1) {     // (2)
            int depth = local_single_copy_depth(eva, pos_s, pos_t);
            int support = median_int(covs, n1);
            if (support >= 2 && (depth > 0 ? support >= 0.15 * depth : support >= anchor_min_cov))
                verdict = 0;
        }
        free(copies);
        free(covs);
    }
    if (verdict == 1 && path_n - ref_n >= k && borrowed > 0) verdict = 2; // (3)
    free(path_kms);
    free(novel_cov);
    return verdict;
}

static int extent_var_loc(evaluation_t *eva, km_t *kms, var_location *var_loc, int assem_min_cov, int dis){ 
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
    km_t mask = km_mask(k);
    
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


static int __attribute__((unused)) optimize_var_loc(evaluation_t *eva, km_t *kms, var_location *var_loc, int assem_min_cov){ 
    //fprintf(stdout, "#############optimize_var_loc() function \n");
    int k = eva->k;
    //int p = eva->p;
    km_t mask = km_mask(k);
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
                               int var_loc_capacity, km_t *kms, int pos_s, int pos_t,
                               int term_cov, km_t mask, const char *seq_name)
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
    km_t mask = km_mask(k);
    int ret;
    int i = 0;
    
    while ((ret = kseq_read(pl.ks)) >= 0) {// Reading one seq for each loop
        i = i + 1;
        fprintf(stderr, "Processing sequence %d: %s (length: %d)\n", i, pl.ks->name.s, pl.ks->seq.l);
        
        km_t *kms;  // all k-mers in array, all forward direction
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
        
        // Contig-wide single-copy depth: median coverage of k-mers that occur
        // once in the reference (sampled every 7th k-mer to bound the cost).
        {
            uint64_t *hist = NULL;
            long n_hist = 0;
            CALLOC(hist, KC_MAX + 1);
            for (int jj = 0; jj < km_num; jj += 7) {
                km_t can = min_hash_key(kms[jj], k);
                if (kmer_cov(can, mask, eva->hr) != 1) continue;
                int c = kmer_cov(can, mask, eva->h);
                if (c <= 0) continue;
                hist[c]++;
                n_hist++;
            }
            long acc = 0;
            eva->contig_depth = 0;
            for (int c = 1; c <= KC_MAX && n_hist > 0; c++) {
                acc += (long)hist[c];
                if (acc * 2 >= n_hist) { eva->contig_depth = c; break; }
            }
            free(hist);
        }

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
static void apply_variations(evaluation_t *eva, const char *ref_file, const char *output_base) {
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
    u64map_t *kpos;              // canonical k-mer -> encoded (contig,pos,strand), or
                                 // REFPOS_AMBIG_BIT | index into occ_* for multi-copy k-mers
    char **contig_names;         // contig display names (NUL-terminated)
    unsigned char **contig_seqs; // contig sequences, uppercase ACGT/N, 0-based
    uint32_t *contig_lens;       // sequence lengths
    int n_contigs;
    int k;
    // Every occurrence of every multi-copy canonical k-mer, sorted by k-mer.
    // occ_can[i] is the canonical k-mer, occ_pos[i] its packed position.
    km_t *occ_can;
    uint64_t *occ_pos;
    size_t n_occ;
} ref_pos_ctx_t;

static void ref_pos_ctx_free(ref_pos_ctx_t *ctx) {
    if (ctx == NULL) return;
    if (ctx->kpos) u64map_destroy(ctx->kpos);
    free(ctx->occ_can);
    free(ctx->occ_pos);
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

typedef struct { km_t can; uint64_t pos; } refpos_occ_t;

static int refpos_occ_cmp(const void *a, const void *b)
{
    const refpos_occ_t *x = (const refpos_occ_t *)a, *y = (const refpos_occ_t *)b;
    if (x->can != y->can) return x->can < y->can ? -1 : 1;
    if (x->pos != y->pos) return x->pos < y->pos ? -1 : 1;
    return 0;
}

// Second indexing pass: record every occurrence of the k-mers that the first
// pass marked ambiguous, so multi-copy anchors can be resolved to all of
// their candidate loci. The map value of such a k-mer becomes
// REFPOS_AMBIG_BIT | (index of its first entry in occ_can/occ_pos).
static int ref_pos_ctx_index_repeats(ref_pos_ctx_t *ctx)
{
    int k = ctx->k;
    km_t mask = km_mask(k);
    size_t n = 0, cap = 0;
    refpos_occ_t *occ = NULL;
    for (int cidx = 0; cidx < ctx->n_contigs; cidx++) {
        const unsigned char *s = ctx->contig_seqs[cidx];
        int l = (int)ctx->contig_lens[cidx];
        km_t y = 0;
        int len = 0;
        for (int i = 0; i < l; i++) {
            int c = seq_nt4_table[s[i]];
            if (c >= 4) { y = 0; len = 0; continue; }
            y = ((y << 2) | (km_t)c) & mask;
            if (++len < k) continue;
            km_t can = min_hash_key(y, k);
            khint_t it = u64map_get(ctx->kpos, can);
            if (it == kh_end(ctx->kpos) || !(kh_val(ctx->kpos, it) & REFPOS_AMBIG_BIT)) continue;
            if (n == cap) {
                cap = cap ? cap * 2 : 1024;
                refpos_occ_t *tmp = realloc(occ, cap * sizeof(*occ));
                if (tmp == NULL) { free(occ); return -1; }
                occ = tmp;
            }
            occ[n].can = can;
            occ[n].pos = refpos_encode(cidx, (uint32_t)(i - k + 2), (y == can) ? 0 : 1);
            n++;
        }
    }
    if (n == 0) { free(occ); return 0; }
    qsort(occ, n, sizeof(*occ), refpos_occ_cmp);
    ctx->occ_can = malloc(n * sizeof(km_t));
    ctx->occ_pos = malloc(n * sizeof(uint64_t));
    if (ctx->occ_can == NULL || ctx->occ_pos == NULL) { free(occ); return -1; }
    for (size_t i = 0; i < n; i++) {
        ctx->occ_can[i] = occ[i].can;
        ctx->occ_pos[i] = occ[i].pos;
        if (i == 0 || occ[i].can != occ[i - 1].can) {
            khint_t it = u64map_get(ctx->kpos, occ[i].can);
            kh_val(ctx->kpos, it) = REFPOS_AMBIG_BIT | (uint64_t)i;
        }
    }
    ctx->n_occ = n;
    free(occ);
    return 0;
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
    km_t mask = km_mask(k);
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
        km_t y = 0;
        int len = 0;
        for (int i = 0; i < l; i++) {
            int c = seq_nt4_table[s[i]];
            if (c >= 4) { y = 0; len = 0; continue; }
            y = ((y << 2) | (km_t)c) & mask;
            if (++len >= k) {
                uint32_t pos = (uint32_t)(i - k + 2); // 1-based leftmost base
                km_t can = min_hash_key(y, k);
                int strand = (y == can) ? 0 : 1;
                u64map_refpos_upsert(ctx->kpos, can, refpos_encode(cidx, pos, strand));
            }
        }
    }
    kseq_destroy(seq);
    gzclose(fp);
    if (ref_pos_ctx_index_repeats(ctx) != 0) {
        ref_pos_ctx_free(ctx);
        return -1;
    }
    return 0;
}

// Return every reference occurrence of canonical k-mer `can`.
// Up to max_out packed positions are written to out. Returns the total
// number of occurrences (0 when absent).
static int refpos_occurrences(ref_pos_ctx_t *ctx, km_t can, uint64_t *out, int max_out)
{
    if (ctx == NULL || ctx->kpos == NULL) return 0;
    khint_t it = u64map_get(ctx->kpos, can);
    if (it == kh_end(ctx->kpos)) return 0;
    uint64_t v = kh_val(ctx->kpos, it);
    if (!(v & REFPOS_AMBIG_BIT)) {
        if (max_out > 0) out[0] = v;
        return 1;
    }
    if (ctx->occ_can == NULL) return 0;
    size_t i = (size_t)(v & ~REFPOS_AMBIG_BIT);
    int n = 0;
    while (i + (size_t)n < ctx->n_occ && ctx->occ_can[i + n] == can) {
        if (n < max_out) out[n] = ctx->occ_pos[i + n];
        n++;
    }
    return n;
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

// One placement of an assembled alt path onto the reference: the two anchor
// k-mers resolved to a specific locus, with normalised VCF alleles.
typedef struct {
    int cidx;
    uint32_t L_pos, R_pos;  // 1-based leftmost base of left/right anchor (fwd strand)
    uint32_t vcf_pos;
    char *ref, *alt;        // normalised alleles (owned)
    int r_len, a_len;
    const char *var_type;
    int event;              // owning repeat event (repeat resolution only)
    int link_alt, link_ref; // read-linkage evidence (repeat resolution only)
} bf_locus_t;

static void bf_locus_free(bf_locus_t *loc)
{
    if (loc == NULL) return;
    free(loc->ref);
    free(loc->alt);
    loc->ref = loc->alt = NULL;
}

// Place an assembled walk onto the reference using one specific occurrence
// of each anchor (packed positions from the reference index).
//   left_walk_is_can / right_walk_is_can : whether the anchor k-mer in walk
//       orientation equals its canonical form.
//   assembled_seq : walk-orientation ACGT string of length seq_len, whose
//       first and last k-mers are the anchors.
//   max_span_diff : when > 0, reject placements whose reference span differs
//       from seq_len by more than this (pairs anchors from different copies).
// Returns 1 and fills *out on success, 0 when the placement is inconsistent
// or yields no change.
static int backfill_build_locus(ref_pos_ctx_t *ctx, int k,
                                uint64_t l_packed, int left_walk_is_can,
                                uint64_t r_packed, int right_walk_is_can,
                                const unsigned char *assembled_seq, int seq_len,
                                int max_span_diff, bf_locus_t *out)
{
    int l_cidx = 0, r_cidx = 0, l_strand = 0, r_strand = 0;
    uint32_t l_pos = 0, r_pos = 0;
    refpos_decode(l_packed, &l_cidx, &l_pos, &l_strand);
    refpos_decode(r_packed, &r_cidx, &r_pos, &r_strand);
    if (l_cidx != r_cidx || l_cidx < 0 || l_cidx >= ctx->n_contigs) return 0;

    // Walk orientation relative to the reference forward strand, per anchor.
    int l_walk_on_fwd = left_walk_is_can  ? (l_strand == 0) : (l_strand == 1);
    int r_walk_on_fwd = right_walk_is_can ? (r_strand == 0) : (r_strand == 1);
    if (l_walk_on_fwd != r_walk_on_fwd) return 0;   // inconsistent strand

    int on_fwd = l_walk_on_fwd;
    uint32_t L_pos = on_fwd ? l_pos : r_pos;
    uint32_t R_pos = on_fwd ? r_pos : l_pos;
    if (R_pos <= L_pos) return 0;                   // inconsistent ordering

    // Reference span [L_pos .. R_pos + k - 1] (1-based inclusive).
    uint32_t contig_len = ctx->contig_lens[l_cidx];
    if ((uint64_t)R_pos + (uint64_t)k - 1 > contig_len) return 0;
    int64_t span64 = (int64_t)(R_pos - L_pos) + k;
    if (span64 > INT_MAX || seq_len < k) return 0;
    int ref_span = (int)span64;
    if (max_span_diff > 0 && llabs((long long)ref_span - seq_len) > max_span_diff) return 0;

    unsigned char *REF = malloc((size_t)ref_span + 1);
    unsigned char *ALT = malloc((size_t)seq_len + 1);
    if (REF == NULL || ALT == NULL) { free(REF); free(ALT); return 0; }
    memcpy(REF, ctx->contig_seqs[l_cidx] + (L_pos - 1), (size_t)ref_span);
    REF[ref_span] = '\0';
    memcpy(ALT, assembled_seq, (size_t)seq_len);
    ALT[seq_len] = '\0';
    if (!on_fwd) acgt_revcomp_inplace(ALT, seq_len);

    // Sanity: ALT must start and end with the reference anchor sequences.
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

    memset(out, 0, sizeof(*out));
    out->cidx = l_cidx;
    out->L_pos = L_pos;
    out->R_pos = R_pos;
    out->vcf_pos = L_pos + (uint32_t)head;
    out->ref = pgf_strndup((const char *)REF + head, (size_t)r_len);
    out->alt = pgf_strndup((const char *)ALT + head, (size_t)a_len);
    out->r_len = r_len;
    out->a_len = a_len;
    out->var_type = a_len > r_len ? "INS" : (a_len < r_len ? "DEL" : "SUB");
    out->event = -1;
    free(REF);
    free(ALT);
    return 1;
}

// True when [pos, pos+span) overlaps a variation already recorded for chrom.
static int variation_overlaps(const evaluation_t *eva, const char *chrom, int pos, int span)
{
    if (span < 1) span = 1;
    int end = pos + span - 1;
    for (int i = 0; i < eva->var_count; i++) {
        const variation_t *v = &eva->variations[i];
        if (v->chrom == NULL || v->ref == NULL || strcmp(v->chrom, chrom) != 0) continue;
        int vspan = (int)strlen(v->ref);
        if (vspan < 1) vspan = 1;
        if (pos <= v->pos + vspan - 1 && v->pos <= end) return 1;
    }
    return 0;
}

// Write one VCF data line. With apply != 0 the variant is first recorded for
// --fix; the line is written only when recording succeeds (no duplicate or
// overlapping variant). Returns 1 if a line was written.
static int write_vcf_record(evaluation_t *eva, const char *chrom, uint32_t pos,
                            const char *ref, int r_len, const char *alt, int a_len,
                            const char *var_type, const char *filter,
                            const char *info, int apply)
{
    if (eva == NULL || eva->vcf_out == NULL || pos > (uint32_t)INT_MAX) return 0;
    if (apply) {
        if (!record_variation(eva, chrom, (int)pos, ref, (size_t)r_len, alt, (size_t)a_len, var_type))
            return 0;
    } else if (variation_overlaps(eva, chrom, (int)pos, r_len)) {
        return 0;
    } else {
        variation_list_push(&eva->noapply, &eva->n_noapply, &eva->cap_noapply, chrom, (int)pos,
                            ref, (size_t)r_len, alt, (size_t)a_len, var_type);
    }
    fprintf(eva->vcf_out, "%s\t%u\t.\t", chrom, pos);
    fwrite(ref, 1, (size_t)r_len, eva->vcf_out);
    fputc('\t', eva->vcf_out);
    fwrite(alt, 1, (size_t)a_len, eva->vcf_out);
    fprintf(eva->vcf_out, "\t.\t%s\t%s\n", filter, info);
    return 1;
}

// Emit the VARCALL records that were held back during variant analysis,
// unless a back-fill / repeat record (applied or not) lies within k bp: then
// the held-back path was most likely a detour through another repeat copy
// around the true, novel allele. Frees the per-iteration lists.
static void flush_deferred_varcalls(evaluation_t *eva)
{
    int k = eva->k, emitted = 0, superseded = 0;
    for (int i = 0; i < eva->n_deferred; i++) {
        const variation_t *v = &eva->deferred[i];
        int span = (int)strlen(v->ref);
        if (span < 1) span = 1;
        int near = variation_overlaps(eva, v->chrom, v->pos - k, span + 2 * k);
        for (int j = 0; j < eva->n_noapply && !near; j++) {
            const variation_t *w = &eva->noapply[j];
            int wspan = (int)strlen(w->ref);
            if (wspan < 1) wspan = 1;
            near = strcmp(w->chrom, v->chrom) == 0 &&
                   v->pos - k <= w->pos + wspan - 1 && w->pos <= v->pos + span - 1 + k;
        }
        if (near) { superseded++; continue; }
        if (eva->vcf_out != NULL &&
            record_variation(eva, v->chrom, v->pos, v->ref, strlen(v->ref), v->alt, strlen(v->alt), v->type)) {
            fprintf(eva->vcf_out, "%s\t%d\t.\t%s\t%s\t.\tPASS\tKMER_COV=%d;VARTYPE=%s;SOURCE=VARCALL\n",
                    v->chrom, v->pos, v->ref, v->alt, eva->deferred_cov[i], v->type);
            emitted++;
        }
    }
    if (eva->n_deferred > 0) {
        fprintf(stderr, "Held-back repeat-copy VARCALL records (iter %d): emitted=%d, superseded=%d\n",
                eva->iteration, emitted, superseded);
    }
    variation_list_free(&eva->deferred, &eva->n_deferred, &eva->cap_deferred);
    free(eva->deferred_cov);
    eva->deferred_cov = NULL;
    variation_list_free(&eva->noapply, &eva->n_noapply, &eva->cap_noapply);
}

static int write_backfill_locus(evaluation_t *eva, ref_pos_ctx_t *ctx,
                                const bf_locus_t *loc, int path_cov)
{
    char info[128];
    snprintf(info, sizeof(info), "KMER_COV=%d;VARTYPE=%s;SOURCE=BACKFILL", path_cov, loc->var_type);
    return write_vcf_record(eva, ctx->contig_names[loc->cidx], loc->vcf_pos,
                            loc->ref, loc->r_len, loc->alt, loc->a_len,
                            loc->var_type, "PASS", info, 1);
}

// Emit one back-fill novel sequence as a VCF record (SOURCE=BACKFILL) when
// both anchors resolve uniquely onto the same contig with consistent strand.
// Returns 1 if a record was written, 0 otherwise.
//   left_anchor_can / right_anchor_can : canonical forms of the two anchors.
//   left_walk_fwd / right_walk_fwd     : fwd encodings (walk orientation) of
//                                        left_path[lpl-1] and right_path[rpl-1].
//   assembled_seq  : NUL-terminated ACGT string, length == seq_len == k+lpl+rpl.
static int __attribute__((unused)) emit_backfill_vcf(evaluation_t *eva, ref_pos_ctx_t *ctx,
                             km_t left_anchor_can, km_t left_walk_fwd,
                             km_t right_anchor_can, km_t right_walk_fwd,
                             const unsigned char *assembled_seq, int seq_len,
                             int path_cov)
{
    if (eva == NULL || eva->vcf_out == NULL || ctx == NULL || ctx->kpos == NULL) return 0;
    if (left_anchor_can == right_anchor_can) return 0; // self-loop / palindrome
    uint64_t l_packed = 0, r_packed = 0;
    if (refpos_occurrences(ctx, left_anchor_can, &l_packed, 1) != 1 ||
        refpos_occurrences(ctx, right_anchor_can, &r_packed, 1) != 1) {
        return 0;                                    // unknown or multi-copy
    }
    bf_locus_t loc;
    if (!backfill_build_locus(ctx, eva->k,
                              l_packed, left_walk_fwd == left_anchor_can,
                              r_packed, right_walk_fwd == right_anchor_can,
                              assembled_seq, seq_len,
                              (eva->backfill_max_ext > 0 ? eva->backfill_max_ext : 1000) + eva->k,
                              &loc)) {
        return 0;
    }
    int ok = write_backfill_locus(eva, ctx, &loc, path_cov);
    bf_locus_free(&loc);
    return ok;
}

// ===================================================================
// Repeat resolution
//
// Two classes of variation are invisible to the coverage-drop detector and
// to plain back-fill:
//
//  1. Variants carried by only some copies of a multi-copy repeat (rRNA
//     operons, IS elements, paralogs). The reference k-mers keep the
//     coverage of the unchanged copies, so no low-coverage region opens.
//     Back-fill assembles the alt allele, but its anchors are multi-copy
//     k-mers, so the allele has several candidate loci.
//  2. Length changes of tandem arrays at least one unit longer than k.
//     Such arrays contain repeated internal k-mers; adding or removing a
//     unit creates no novel k-mer at all.
//
// Both are resolved from one read-level pass over the NGS files:
//
//  * Every placement of a multi-copy back-fill path is a candidate locus.
//    Reference k-mers within repeat_window bp of a locus that are unique in
//    the reference act as copy-specific markers. A read (or read pair) that
//    contains an alt-allele k-mer and a marker of locus L links the alt
//    allele to L; one with a ref-allele k-mer and the marker links the ref
//    allele to L. Loci are called from those links; the coverage ratio of
//    alt to ref k-mers estimates how many copies carry the alt, which lets
//    a single unlinked copy be inferred by elimination. Loci that remain
//    undecidable are written with FILTER=RepeatAmbiguous and are not
//    applied by --fix, instead of being silently dropped or guessed.
//
//  * Each tandem array is bracketed by the nearest reference-unique k-mers.
//    Reads containing both flank k-mers report the sample's sequence
//    between them; when the consensus differs from the reference, the
//    difference is emitted (SOURCE=TANDEM).
// ===================================================================

#define REPEAT_MAX_COPIES     32    // anchors with more occurrences are not placed
#define REPEAT_MAX_ALLELE_KMERS 256 // cap on alt/ref allele k-mers per event
#define REPEAT_MIN_LINK       2     // linking fragments needed to decide a copy
#define REPEAT_LINK_FRAC      0.8   // fraction of links that must agree
#define REPEAT_COPY_TOL       0.3   // max distance of the coverage-ratio copy
                                    // estimate from an integer to be used
#define BACKFILL_REF_SUPPORT_FRAC 0.25 // single-copy back-fill alleles are not
                                    // applied when the replaced reference
                                    // allele has at least this fraction of the
                                    // alt allele's coverage
#define TR_MAX_PERIOD         60    // longest tandem unit examined
#define TR_MAX_SEGMENT        400   // longest reference segment between flanks
#define TR_FLANK_SEARCH       20    // bp searched outward for a unique flank k-mer
#define TR_MIN_SUPPORT        3     // spanning reads supporting the new allele
#define TR_MIN_FRAC           0.7   // fraction of spanning reads that must agree
#define TR_MAX_ALLELES        200   // spanning reads stored per array
#define TR_FLANK_KMERS        8     // anchoring k-mers per flank (shifts 0..TR_FLANK_STEP*7)
#define TR_FLANK_STEP         4
#define TR_PARTIAL_FLANK      12    // bases of the second flank required when
                                    // only one full flank k-mer is in the read
#define TAG_BLOOM_BITS        26

enum { TAG_ALT = 0, TAG_REF = 1, TAG_MARKER = 2, TAG_TR_LEFT = 3, TAG_TR_RIGHT = 4 };

typedef struct {
    int first_locus, n_loci; // candidate loci in repeat_ctx_t.loci
    int path_cov;            // NGS coverage of the back-fill start k-mer
    int alt_cov, ref_cov;    // median NGS coverage of alt / ref allele k-mers
    int alt_copies;          // estimated number of copies carrying the alt
    int copies_certain;      // alt_copies is close enough to an integer to use
} rep_event_t;

typedef struct {
    int cidx;
    uint32_t a, b;           // 0-based reference segment [a, b) between flanks
    int period;
    // Unique flank k-mers on each side. Index 0 is the k-mer adjacent to the
    // segment; the others are shifted outward by *_shift[j] bases so that a
    // read with a sequencing error in the adjacent k-mer can still anchor.
    int n_lf, n_rf;
    km_t lf_can[TR_FLANK_KMERS], rf_can[TR_FLANK_KMERS];
    int lf_fwd_is_can[TR_FLANK_KMERS], rf_fwd_is_can[TR_FLANK_KMERS];
    int lf_shift[TR_FLANK_KMERS], rf_shift[TR_FLANK_KMERS];
    char lf_seq[MAX_KMER_SIZE + 1], rf_seq[MAX_KMER_SIZE + 1]; // adjacent flank k-mers, reference strand
    char **alleles;          // segments observed in spanning reads (ref strand)
    int n_alleles, cap_alleles;
} tr_locus_t;

typedef struct {
    bf_locus_t *loci;        int n_loci, cap_loci;
    rep_event_t *events;     int n_events, cap_events;
    km_t *ev_kmers;      // alt-allele k-mers (canonical) of all events
    int *ev_kmer_event;      int n_ev_kmers, cap_ev_kmers;
    tr_locus_t *trs;         int n_trs, cap_trs;
} repeat_ctx_t;

static void repeat_ctx_free(repeat_ctx_t *rc)
{
    if (rc == NULL) return;
    for (int i = 0; i < rc->n_loci; i++) bf_locus_free(&rc->loci[i]);
    free(rc->loci);
    free(rc->events);
    free(rc->ev_kmers);
    free(rc->ev_kmer_event);
    for (int i = 0; i < rc->n_trs; i++) {
        for (int j = 0; j < rc->trs[i].n_alleles; j++) free(rc->trs[i].alleles[j]);
        free(rc->trs[i].alleles);
    }
    free(rc->trs);
    memset(rc, 0, sizeof(*rc));
}

static int cmp_int(const void *a, const void *b)
{
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

static int median_int(int *v, int n)
{
    if (n <= 0) return 0;
    qsort(v, (size_t)n, sizeof(int), cmp_int);
    return v[n / 2];
}

// Canonical k-mers of s[0..len), in order; positions spanning a non-ACGT
// base are skipped. Returns the number written (at most max_out).
static int seq_canonical_kmers(const unsigned char *s, int len, int k,
                               km_t *out, int max_out)
{
    km_t x0 = 0, x1 = 0, mask = km_mask(k), shift = (km_t)(k - 1) * 2;
    int l = 0, n = 0;
    for (int i = 0; i < len && n < max_out; i++) {
        int c = seq_nt4_table[s[i]];
        if (c >= 4) { l = 0; x0 = x1 = 0; continue; }
        x0 = (x0 << 2 | (km_t)c) & mask;
        x1 = x1 >> 2 | (km_t)(3 - c) << shift;
        if (++l >= k) out[n++] = x0 < x1 ? x0 : x1;
    }
    return n;
}

// Canonical k-mer starting at 0-based position pos of a contig. Returns 0
// when the window holds a non-ACGT base. *fwd_is_can tells whether the
// forward-strand k-mer is the canonical one.
static int contig_kmer_at(const ref_pos_ctx_t *ctx, int cidx, int64_t pos, int k,
                          km_t *can, int *fwd_is_can)
{
    if (pos < 0 || pos + k > (int64_t)ctx->contig_lens[cidx]) return 0;
    const unsigned char *s = ctx->contig_seqs[cidx] + pos;
    km_t y = 0;
    for (int i = 0; i < k; i++) {
        int c = seq_nt4_table[s[i]];
        if (c >= 4) return 0;
        y = (y << 2) | (km_t)c;
    }
    *can = min_hash_key(y, k);
    if (fwd_is_can) *fwd_is_can = (*can == y);
    return 1;
}

// Reverse complement of an ACGT string into a new buffer.
static char *revcomp_dup(const char *s)
{
    int n = (int)strlen(s);
    char *r = pgf_strndup(s, (size_t)n);
    acgt_revcomp_inplace((unsigned char *)r, n);
    return r;
}

// Changed sequence of a normalised allele pair: for a substitution the alt
// allele; for an indel the bases after the shared anchor base of the longer
// allele.
static const char *allele_core(const bf_locus_t *l, int *len)
{
    if (l->r_len == l->a_len) { *len = l->a_len; return l->alt; }
    const char *longer = l->a_len > l->r_len ? l->alt : l->ref;
    int n = l->a_len > l->r_len ? l->a_len : l->r_len;
    int m = l->a_len > l->r_len ? l->r_len : l->a_len;
    *len = n - m;
    return longer + m;
}

// True when two placements describe the same allele. A repeat copy on the
// reverse strand carries the allele reverse-complemented in reference
// coordinates, and left-normalisation can rotate an indel's sequence within
// a repeat, so substitutions are compared directly or reverse-complemented
// and indels by type, length and the (rotated) reverse complement of the
// changed sequence.
static int same_allele_any_strand(const bf_locus_t *a, const bf_locus_t *b)
{
    if (strcmp(a->ref, b->ref) == 0 && strcmp(a->alt, b->alt) == 0) return 1;
    if (a->r_len != b->r_len || a->a_len != b->a_len) return 0;
    if (a->r_len == a->a_len) {
        char *rr = revcomp_dup(b->ref), *ra = revcomp_dup(b->alt);
        int same = strcmp(a->ref, rr) == 0 && strcmp(a->alt, ra) == 0;
        free(rr); free(ra);
        return same;
    }
    if ((a->a_len > a->r_len) != (b->a_len > b->r_len)) return 0;
    int la = 0, lb = 0;
    const char *ca = allele_core(a, &la), *cb = allele_core(b, &lb);
    if (la != lb || la <= 0) return 0;
    char *rc = pgf_strndup(cb, (size_t)lb);
    acgt_revcomp_inplace((unsigned char *)rc, lb);
    char *dbl = NULL;
    MALLOC(dbl, 2 * la + 1);
    memcpy(dbl, ca, (size_t)la); memcpy(dbl + la, ca, (size_t)la); dbl[2 * la] = '\0';
    int same = strstr(dbl, rc) != NULL;   // rotation of the reverse complement
    free(rc); free(dbl);
    return same;
}

static int locus_same(const bf_locus_t *a, const bf_locus_t *b)
{
    return a->cidx == b->cidx && a->vcf_pos == b->vcf_pos &&
           a->r_len == b->r_len && a->a_len == b->a_len &&
           strcmp(a->ref, b->ref) == 0 && strcmp(a->alt, b->alt) == 0;
}

// Register a back-fill path with several candidate loci as a repeat event.
// Ownership of cand[] strings moves into rc.
static void repeat_register_event(evaluation_t *eva, ref_pos_ctx_t *ctx, repeat_ctx_t *rc,
                                  bf_locus_t *cand, int nc,
                                  const unsigned char *seq, int seq_len, int path_cov)
{
    int k = eva->k;
    km_t mask = km_mask(k);
    int ev = rc->n_events;
    if (rc->n_events == rc->cap_events) {
        rc->cap_events = rc->cap_events ? rc->cap_events * 2 : 16;
        REALLOC(rc->events, rc->cap_events);
    }
    rep_event_t *e = &rc->events[rc->n_events++];
    memset(e, 0, sizeof(*e));
    e->first_locus = rc->n_loci;
    e->n_loci = nc;
    e->path_cov = path_cov;
    for (int i = 0; i < nc; i++) {
        if (rc->n_loci == rc->cap_loci) {
            rc->cap_loci = rc->cap_loci ? rc->cap_loci * 2 : 32;
            REALLOC(rc->loci, rc->cap_loci);
        }
        cand[i].event = ev;
        rc->loci[rc->n_loci++] = cand[i];
    }

    int nk = seq_len - k + 1;
    km_t *kms = NULL;
    int *covs = NULL;
    MALLOC(kms, nk > 0 ? nk : 1);
    MALLOC(covs, nk > 0 ? nk : 1);

    // Alt-allele k-mers: interior k-mers of the walk that are absent from
    // the reference (the first and last k-mers are the anchors).
    int got = seq_canonical_kmers(seq, seq_len, k, kms, nk);
    int nc_alt = 0;
    for (int i = 1; i + 1 < got && nc_alt < REPEAT_MAX_ALLELE_KMERS; i++) {
        if (kmer_cov(kms[i], mask, eva->hr) > 0) continue;
        if (rc->n_ev_kmers == rc->cap_ev_kmers) {
            rc->cap_ev_kmers = rc->cap_ev_kmers ? rc->cap_ev_kmers * 2 : 256;
            REALLOC(rc->ev_kmers, rc->cap_ev_kmers);
            REALLOC(rc->ev_kmer_event, rc->cap_ev_kmers);
        }
        rc->ev_kmers[rc->n_ev_kmers] = kms[i];
        rc->ev_kmer_event[rc->n_ev_kmers] = ev;
        rc->n_ev_kmers++;
        covs[nc_alt++] = kmer_cov(kms[i], mask, eva->h);
    }
    e->alt_cov = median_int(covs, nc_alt);
    free(kms);
    free(covs);

    // Ref-allele k-mers at the first locus (identical copies share them).
    const bf_locus_t *l0 = &rc->loci[e->first_locus];
    int n_ref = (int)(l0->R_pos - l0->L_pos) - 1;
    if (n_ref > REPEAT_MAX_ALLELE_KMERS) n_ref = REPEAT_MAX_ALLELE_KMERS;
    int nc_ref = 0;
    if (n_ref > 0) {
        MALLOC(covs, n_ref);
        for (int i = 0; i < n_ref; i++) {
            km_t can;
            if (!contig_kmer_at(ctx, l0->cidx, (int64_t)l0->L_pos + i, k, &can, NULL)) continue;
            covs[nc_ref++] = kmer_cov(can, mask, eva->h);
        }
        e->ref_cov = median_int(covs, nc_ref);
        free(covs);
    }

    double f = (e->alt_cov + e->ref_cov) > 0
             ? (double)e->alt_cov / (double)(e->alt_cov + e->ref_cov) : 0.0;
    double x = nc * f;
    e->alt_copies = (int)(x + 0.5);
    if (e->alt_copies < 1) e->alt_copies = 1;
    if (e->alt_copies > nc) e->alt_copies = nc;
    // The copy count is only trusted when the ratio lands near an integer.
    e->copies_certain = fabs(x - e->alt_copies) <= REPEAT_COPY_TOL;
    eva->n_rep_events++;
}

static int unique_kmer_at(ref_pos_ctx_t *ctx, int cidx, int64_t pos, int k,
                          km_t *can, int *fwd_is_can);

// Median NGS coverage of the interior k-mers of a walk that are absent from
// the reference (the alt-allele k-mers).
static int walk_alt_cov(evaluation_t *eva, const unsigned char *seq, int seq_len)
{
    int k = eva->k, nk = seq_len - k + 1, n = 0;
    km_t mask = km_mask(k);
    if (nk < 3) return 0;
    km_t *kms = NULL;
    int *covs = NULL;
    MALLOC(kms, nk);
    MALLOC(covs, nk);
    int got = seq_canonical_kmers(seq, seq_len, k, kms, nk);
    for (int i = 1; i + 1 < got; i++) {
        if (kmer_cov(kms[i], mask, eva->hr) > 0) continue;
        covs[n++] = kmer_cov(kms[i], mask, eva->h);
    }
    int med = median_int(covs, n);
    free(kms);
    free(covs);
    return med;
}

// Median NGS coverage of the reference k-mers an allele replaces at a locus,
// counting only k-mers that are unique in the reference (shared ones are
// legitimately covered by other copies). Returns -1 when there are none.
static int locus_ref_unique_support(evaluation_t *eva, ref_pos_ctx_t *ctx, const bf_locus_t *loc)
{
    int k = eva->k;
    km_t mask = km_mask(k);
    int64_t n_int = (int64_t)loc->R_pos - (int64_t)loc->L_pos - 1;
    if (n_int <= 0) return -1;
    if (n_int > REPEAT_MAX_ALLELE_KMERS) n_int = REPEAT_MAX_ALLELE_KMERS;
    int *covs = NULL, n = 0;
    MALLOC(covs, n_int);
    for (int64_t p = loc->L_pos; p < (int64_t)loc->L_pos + n_int; p++) {
        km_t can;
        if (!unique_kmer_at(ctx, loc->cidx, p, k, &can, NULL)) continue;
        covs[n++] = kmer_cov(can, mask, eva->h);
    }
    int med = n > 0 ? median_int(covs, n) : -1;
    free(covs);
    return med;
}

// Walk-orientation 2-bit encoding of s[0..k).
static km_t encode_kmer(const unsigned char *s, int k)
{
    km_t y = 0;
    for (int i = 0; i < k; i++) y = (y << 2) | (km_t)(seq_nt4_table[s[i]] & 3);
    return y;
}

// Place a back-fill path that is anchored on both sides.
//
// The walk stops at the first reference k-mer on each side. When repeat
// copies diverge exactly at that anchor's outermost base, the reads cannot
// tell which copy the allele belongs to (the linking k-mer would be k+1 long)
// and the walk's anchor is an arbitrary pick. Every "sibling" anchor - the
// same k-mer with another outermost base that is a reference k-mer covered by
// the reads - is therefore treated as an alternative anchor. A placement
// through a sibling is kept only if it yields the same REF/ALT alleles as a
// placement through the walk's own anchors (the same allele on another copy).
//
// All anchor occurrences are paired into consistent placements. A single
// placement is emitted directly (SOURCE=BACKFILL); several placements become
// a repeat event for read-level resolution. Returns 1 if a PASS record was
// written now.
static int backfill_place_path(evaluation_t *eva, ref_pos_ctx_t *ctx, repeat_ctx_t *rc,
                               km_t left_anchor, km_t left_walk_fwd,
                               km_t right_anchor, km_t right_walk_fwd,
                               const unsigned char *seq, int seq_len, int path_cov)
{
    if (left_anchor == right_anchor) return 0;
    int k = eva->k;
    km_t mask = km_mask(k);
    int min_cov = eva->backfill_min_cov > 0 ? eva->backfill_min_cov : 2;
    static const char ACGT[4] = { 'A', 'C', 'G', 'T' };

    // Outermost-base alternatives for each side; index 0 is the walk's own base.
    char lbase[4], rbase[4];
    int n_lb = 1, n_rb = 1;
    lbase[0] = (char)seq[0];
    rbase[0] = (char)seq[seq_len - 1];
    km_t ly = encode_kmer(seq, k), ry = encode_kmer(seq + seq_len - k, k);
    for (int b = 0; b < 4; b++) {
        if (ACGT[b] != lbase[0]) {
            km_t y = (ly & ~((km_t)3 << (2 * (k - 1)))) | ((km_t)b << (2 * (k - 1)));
            km_t can = min_hash_key(y, k);
            if (kmer_cov(can, mask, eva->hr) > 0 && kmer_cov(can, mask, eva->h) >= min_cov)
                lbase[n_lb++] = ACGT[b];
        }
        if (ACGT[b] != rbase[0]) {
            km_t y = (ry & ~(km_t)3) | (km_t)b;
            km_t can = min_hash_key(y, k);
            if (kmer_cov(can, mask, eva->hr) > 0 && kmer_cov(can, mask, eva->h) >= min_cov)
                rbase[n_rb++] = ACGT[b];
        }
    }

    uint64_t locc[REPEAT_MAX_COPIES], rocc[REPEAT_MAX_COPIES];
    (void)left_walk_fwd;
    (void)right_walk_fwd;

    int max_diff = (eva->backfill_max_ext > 0 ? eva->backfill_max_ext : 1000) + k;
    bf_locus_t cand[REPEAT_MAX_COPIES];
    int nc = 0, n_primary = 0, overflow = 0;
    unsigned char *vseq = NULL;
    MALLOC(vseq, seq_len + 1);
    for (int li = 0; li < n_lb && !overflow; li++) {
        for (int ri = 0; ri < n_rb && !overflow; ri++) {
            memcpy(vseq, seq, (size_t)seq_len);
            vseq[seq_len] = '\0';
            vseq[0] = (unsigned char)lbase[li];
            vseq[seq_len - 1] = (unsigned char)rbase[ri];
            km_t lw = encode_kmer(vseq, k), rw = encode_kmer(vseq + seq_len - k, k);
            km_t lc = min_hash_key(lw, k), rcn = min_hash_key(rw, k);
            if (lc == rcn) continue;
            int nl = refpos_occurrences(ctx, lc, locc, REPEAT_MAX_COPIES);
            int nr = refpos_occurrences(ctx, rcn, rocc, REPEAT_MAX_COPIES);
            if (nl < 1 || nr < 1) continue;
            if (nl > REPEAT_MAX_COPIES || nr > REPEAT_MAX_COPIES) { overflow = 1; break; }
            for (int i = 0; i < nl && !overflow; i++) {
                for (int j = 0; j < nr; j++) {
                    bf_locus_t loc;
                    if (!backfill_build_locus(ctx, k, locc[i], lw == lc, rocc[j], rw == rcn,
                                              vseq, seq_len, max_diff, &loc)) continue;
                    if (li > 0 || ri > 0) {
                        int same_allele = 0;
                        for (int c = 0; c < n_primary && !same_allele; c++)
                            same_allele = same_allele_any_strand(&cand[c], &loc);
                        if (!same_allele) { bf_locus_free(&loc); continue; }
                    }
                    int dup = 0;
                    for (int c = 0; c < nc && !dup; c++) dup = locus_same(&cand[c], &loc);
                    if (dup) { bf_locus_free(&loc); continue; }
                    if (nc == REPEAT_MAX_COPIES) { bf_locus_free(&loc); overflow = 1; break; }
                    cand[nc++] = loc;
                }
            }
            if (li == 0 && ri == 0) {
                n_primary = nc;
                if (n_primary == 0) { li = n_lb; break; }  // no placement at all
            }
        }
    }
    free(vseq);
    if (overflow || nc == 0 || (nc > 1 && !eva->repeat_resolve)) {
        for (int c = 0; c < nc; c++) bf_locus_free(&cand[c]);
        return 0;
    }
    if (nc == 1) {
        int ok = 0;
        int alt_cov = walk_alt_cov(eva, seq, seq_len);
        int ref_sup = locus_ref_unique_support(eva, ctx, &cand[0]);
        if (ref_sup >= 2 && ref_sup >= BACKFILL_REF_SUPPORT_FRAC * alt_cov) {
            // Both alleles are in the reads at a single-copy locus: a sequence
            // duplicated in the sample but not in the reference, or a mixed
            // sample. Applying it would only swap one allele for the other
            // (and swap it back in the next iteration), so report it unapplied.
            char info[160];
            snprintf(info, sizeof(info), "KMER_COV=%d;VARTYPE=%s;SOURCE=BACKFILL;REF_COV=%d",
                     path_cov, cand[0].var_type, ref_sup);
            if (write_vcf_record(eva, ctx->contig_names[cand[0].cidx], cand[0].vcf_pos,
                                 cand[0].ref, cand[0].r_len, cand[0].alt, cand[0].a_len,
                                 cand[0].var_type, "RefSupported", info, 0))
                eva->n_backfill_refsupported++;
        } else {
            ok = write_backfill_locus(eva, ctx, &cand[0], path_cov);
        }
        bf_locus_free(&cand[0]);
        return ok;
    }
    repeat_register_event(eva, ctx, rc, cand, nc, seq, seq_len, path_cov);
    return 0;
}

// ---------------------------------------------------------------------------
// Tandem arrays: maximal p-periodic stretches (p <= TR_MAX_PERIOD) at least
// k + p long, i.e. arrays whose internal k-mers repeat. Smaller periods claim
// a stretch first, so an array is reported once with its primitive period.
// ---------------------------------------------------------------------------
static int unique_kmer_at(ref_pos_ctx_t *ctx, int cidx, int64_t pos, int k,
                          km_t *can, int *fwd_is_can)
{
    uint64_t occ;
    if (!contig_kmer_at(ctx, cidx, pos, k, can, fwd_is_can)) return 0;
    return refpos_occurrences(ctx, *can, &occ, 1) == 1;
}

static void tr_consider(ref_pos_ctx_t *ctx, repeat_ctx_t *rc, int k, int cidx,
                        int start, int alen, int period, unsigned char *claimed)
{
    for (int j = start; j < start + alen; j++) if (claimed[j]) return;
    memset(claimed + start, 1, (size_t)alen);

    km_t lcan = 0, rcan = 0;
    int lfwd = 0, rfwd = 0, lf = -1, rf = -1;
    for (int d = 0; d <= TR_FLANK_SEARCH; d++) {
        int ls = start - k - d;
        if (ls < 0) break;
        if (unique_kmer_at(ctx, cidx, ls, k, &lcan, &lfwd)) { lf = ls; break; }
    }
    int n = (int)ctx->contig_lens[cidx];
    for (int d = 0; d <= TR_FLANK_SEARCH; d++) {
        int rs = start + alen + d;
        if (rs + k > n) break;
        if (unique_kmer_at(ctx, cidx, rs, k, &rcan, &rfwd)) { rf = rs; break; }
    }
    if (lf < 0 || rf < 0) return;
    uint32_t a = (uint32_t)(lf + k), b = (uint32_t)rf;
    if (b < a || b - a > TR_MAX_SEGMENT || a < 1) return;

    if (rc->n_trs == rc->cap_trs) {
        rc->cap_trs = rc->cap_trs ? rc->cap_trs * 2 : 64;
        REALLOC(rc->trs, rc->cap_trs);
    }
    tr_locus_t *t = &rc->trs[rc->n_trs++];
    memset(t, 0, sizeof(*t));
    t->cidx = cidx;
    t->a = a;
    t->b = b;
    t->period = period;
    t->n_lf = t->n_rf = 0;
    for (int j = 0; j < TR_FLANK_KMERS; j++) {
        int sh = j * TR_FLANK_STEP;
        km_t can;
        int fwd;
        if (j == 0) { can = lcan; fwd = lfwd; }
        else if (!unique_kmer_at(ctx, cidx, (int64_t)lf - sh, k, &can, &fwd)) continue;
        t->lf_can[t->n_lf] = can;
        t->lf_fwd_is_can[t->n_lf] = fwd;
        t->lf_shift[t->n_lf] = sh;
        t->n_lf++;
    }
    for (int j = 0; j < TR_FLANK_KMERS; j++) {
        int sh = j * TR_FLANK_STEP;
        km_t can;
        int fwd;
        if (j == 0) { can = rcan; fwd = rfwd; }
        else if (!unique_kmer_at(ctx, cidx, (int64_t)rf + sh, k, &can, &fwd)) continue;
        t->rf_can[t->n_rf] = can;
        t->rf_fwd_is_can[t->n_rf] = fwd;
        t->rf_shift[t->n_rf] = sh;
        t->n_rf++;
    }
    memcpy(t->lf_seq, ctx->contig_seqs[cidx] + lf, (size_t)k);
    t->lf_seq[k] = '\0';
    memcpy(t->rf_seq, ctx->contig_seqs[cidx] + rf, (size_t)k);
    t->rf_seq[k] = '\0';
}

static void tr_detect_loci(ref_pos_ctx_t *ctx, repeat_ctx_t *rc, int k)
{
    for (int cidx = 0; cidx < ctx->n_contigs; cidx++) {
        const unsigned char *s = ctx->contig_seqs[cidx];
        int n = (int)ctx->contig_lens[cidx];
        if (n < 2 * k) continue;
        unsigned char *claimed = NULL;
        CALLOC(claimed, n);
        for (int p = 1; p <= TR_MAX_PERIOD && p < n; p++) {
            int run = 0;
            for (int i = 0; i <= n - p; i++) {
                int eq = (i < n - p) && s[i] == s[i + p] && seq_nt4_table[s[i]] < 4;
                if (eq) { run++; continue; }
                if (run >= k) tr_consider(ctx, rc, k, cidx, i - run, run + p, p, claimed);
                run = 0;
            }
        }
        free(claimed);
    }
}

// ---------------------------------------------------------------------------
// K-mer tag index: canonical k-mer -> chain of (kind, id) tags, with a bloom
// bitmap so that the read pass rejects almost every k-mer with one probe.
// ---------------------------------------------------------------------------
typedef struct { int32_t id; int32_t next; uint8_t kind; uint8_t fwd_is_can; } kmer_tag_t;

typedef struct {
    u64map_t *head;
    kmer_tag_t *tags;
    int n_tags, cap_tags;
    uint64_t *bloom;
} tag_index_t;

static inline uint64_t tag_bloom_slot(km_t can)
{
    return (km_fold64(can) * 0x9E3779B97F4A7C15ULL) >> (64 - TAG_BLOOM_BITS);
}

static void tag_index_init(tag_index_t *ti)
{
    memset(ti, 0, sizeof(*ti));
    ti->head = u64map_init();
    CALLOC(ti->bloom, (1ULL << TAG_BLOOM_BITS) / 64);
}

static void tag_index_free(tag_index_t *ti)
{
    if (ti->head) u64map_destroy(ti->head);
    free(ti->tags);
    free(ti->bloom);
    memset(ti, 0, sizeof(*ti));
}

static void tag_index_add(tag_index_t *ti, km_t can, int kind, int id, int fwd_is_can)
{
    int absent;
    khint_t it = u64map_put(ti->head, can, &absent);
    int32_t head = absent ? -1 : (int32_t)kh_val(ti->head, it);
    for (int32_t t = head; t >= 0; t = ti->tags[t].next) {
        if (ti->tags[t].kind == kind && ti->tags[t].id == id) return;
    }
    if (ti->n_tags == ti->cap_tags) {
        ti->cap_tags = ti->cap_tags ? ti->cap_tags * 2 : 1024;
        REALLOC(ti->tags, ti->cap_tags);
    }
    kmer_tag_t *tg = &ti->tags[ti->n_tags];
    tg->id = id;
    tg->next = head;
    tg->kind = (uint8_t)kind;
    tg->fwd_is_can = (uint8_t)(fwd_is_can ? 1 : 0);
    kh_val(ti->head, it) = (uint64_t)ti->n_tags;
    ti->n_tags++;
    uint64_t slot = tag_bloom_slot(can);
    ti->bloom[slot >> 6] |= 1ULL << (slot & 63);
}

static inline int32_t tag_index_get(const tag_index_t *ti, km_t can)
{
    uint64_t slot = tag_bloom_slot(can);
    if (!((ti->bloom[slot >> 6] >> (slot & 63)) & 1ULL)) return -1;
    khint_t it = u64map_get(ti->head, can);
    if (it == kh_end(ti->head)) return -1;
    return (int32_t)kh_val(ti->head, it);
}

static void repeat_build_tags(evaluation_t *eva, ref_pos_ctx_t *ctx, repeat_ctx_t *rc,
                              tag_index_t *ti)
{
    int k = eva->k;
    int W = eva->repeat_window > 0 ? eva->repeat_window : 1000;
    tag_index_init(ti);
    for (int i = 0; i < rc->n_ev_kmers; i++)
        tag_index_add(ti, rc->ev_kmers[i], TAG_ALT, rc->ev_kmer_event[i], 0);
    for (int L = 0; L < rc->n_loci; L++) {
        const bf_locus_t *loc = &rc->loci[L];
        int64_t clen = ctx->contig_lens[loc->cidx];
        // Ref-allele k-mers: strictly between the two anchors (0-based starts
        // L_pos .. R_pos-2 correspond to 1-based L_pos+1 .. R_pos-1).
        int n_ref = 0;
        for (int64_t p = loc->L_pos; p <= (int64_t)loc->R_pos - 2 && n_ref < REPEAT_MAX_ALLELE_KMERS; p++) {
            km_t can;
            if (!contig_kmer_at(ctx, loc->cidx, p, k, &can, NULL)) continue;
            tag_index_add(ti, can, TAG_REF, loc->event, 0);
            n_ref++;
        }
        // Copy-specific markers: reference-unique k-mers near the locus.
        int64_t lo = (int64_t)loc->L_pos - 1 - W;
        int64_t hi = (int64_t)loc->R_pos - 1 + W;
        if (lo < 0) lo = 0;
        if (hi > clen - k) hi = clen - k;
        for (int64_t p = lo; p <= hi; p++) {
            if (p >= (int64_t)loc->L_pos - 1 && p <= (int64_t)loc->R_pos - 1) continue;
            km_t can;
            if (!unique_kmer_at(ctx, loc->cidx, p, k, &can, NULL)) continue;
            tag_index_add(ti, can, TAG_MARKER, L, 0);
        }
    }
    for (int t = 0; t < rc->n_trs; t++) {
        for (int j = 0; j < rc->trs[t].n_lf; j++)
            tag_index_add(ti, rc->trs[t].lf_can[j], TAG_TR_LEFT, t * TR_FLANK_KMERS + j,
                          rc->trs[t].lf_fwd_is_can[j]);
        for (int j = 0; j < rc->trs[t].n_rf; j++)
            tag_index_add(ti, rc->trs[t].rf_can[j], TAG_TR_RIGHT, t * TR_FLANK_KMERS + j,
                          rc->trs[t].rf_fwd_is_can[j]);
    }
}

// ---------------------------------------------------------------------------
// Read pass
// ---------------------------------------------------------------------------
typedef struct {
    uint8_t kind, mate, read_is_can, fwd_is_can;
    int32_t id, off;
} frag_hit_t;

typedef struct {
    frag_hit_t *h; int n, cap;
    int32_t *seen; int n_seen, cap_seen;
} frag_buf_t;

static void frag_seen_reset(frag_buf_t *fb) { fb->n_seen = 0; }

static int frag_seen_add(frag_buf_t *fb, int32_t v)
{
    for (int i = 0; i < fb->n_seen; i++) if (fb->seen[i] == v) return 0;
    if (fb->n_seen == fb->cap_seen) {
        fb->cap_seen = fb->cap_seen ? fb->cap_seen * 2 : 32;
        REALLOC(fb->seen, fb->cap_seen);
    }
    fb->seen[fb->n_seen++] = v;
    return 1;
}

static void collect_read_hits(const tag_index_t *ti, int k, const char *seq, int len,
                              int mate, frag_buf_t *fb)
{
    km_t x0 = 0, x1 = 0, mask = km_mask(k), shift = (km_t)(k - 1) * 2;
    int l = 0;
    for (int i = 0; i < len; i++) {
        int c = seq_nt4_table[(uint8_t)seq[i]];
        if (c >= 4) { l = 0; x0 = x1 = 0; continue; }
        x0 = (x0 << 2 | (km_t)c) & mask;
        x1 = x1 >> 2 | (km_t)(3 - c) << shift;
        if (++l < k) continue;
        km_t can = x0 < x1 ? x0 : x1;
        int32_t t = tag_index_get(ti, can);
        for (; t >= 0; t = ti->tags[t].next) {
            if (fb->n == fb->cap) {
                fb->cap = fb->cap ? fb->cap * 2 : 64;
                REALLOC(fb->h, fb->cap);
            }
            frag_hit_t *hh = &fb->h[fb->n++];
            hh->kind = ti->tags[t].kind;
            hh->mate = (uint8_t)mate;
            hh->read_is_can = (uint8_t)(x0 == can);
            hh->fwd_is_can = ti->tags[t].fwd_is_can;
            hh->id = ti->tags[t].id;
            hh->off = i - k + 1;
        }
    }
}

static void tr_add_allele(tr_locus_t *t, const char *read, int from, int to, int reverse)
{
    if (t->n_alleles >= TR_MAX_ALLELES) return;
    int n = to - from;
    if (n < 0 || n > 4 * TR_MAX_SEGMENT) return;
    unsigned char *s = malloc((size_t)n + 1);
    if (s == NULL) return;
    for (int i = 0; i < n; i++) {
        unsigned char c = (unsigned char)read[from + i];
        if (c >= 'a' && c <= 'z') c = (unsigned char)(c - 32);
        s[i] = c;
    }
    s[n] = '\0';
    if (reverse) acgt_revcomp_inplace(s, n);
    if (t->n_alleles == t->cap_alleles) {
        t->cap_alleles = t->cap_alleles ? t->cap_alleles * 2 : 8;
        REALLOC(t->alleles, t->cap_alleles);
    }
    t->alleles[t->n_alleles++] = (char *)s;
}

// Recover the sample sequence between the two flanks of tandem locus t from
// one read. Exact when both flank k-mers are in the read; otherwise one full
// flank k-mer plus a unique TR_PARTIAL_FLANK-base match of the other flank
// is accepted, which extends the longest genotypable array by k - 12 bp.
// Returns 1 if an allele was recorded.
static int tr_extract_from_read(tr_locus_t *t, int k, const char *read, int len,
                                const frag_hit_t *hl, const frag_hit_t *hr)
{
    int l_fwd = hl ? (hl->read_is_can == hl->fwd_is_can) : -1;
    int r_fwd = hr ? (hr->read_is_can == hr->fwd_is_can) : -1;
    if (hl && hr && l_fwd != r_fwd) return 0;
    int fwd = hl ? l_fwd : r_fwd;

    // Reference-oriented, upper-case copy of the read.
    unsigned char *R = malloc((size_t)len + 1);
    if (R == NULL) return 0;
    for (int i = 0; i < len; i++) {
        unsigned char c = (unsigned char)read[i];
        R[i] = (c >= 'a' && c <= 'z') ? (unsigned char)(c - 32) : c;
    }
    R[len] = '\0';
    if (!fwd) acgt_revcomp_inplace(R, len);
    // Where the segment starts / ends in R, from whichever flank k-mer hit.
    int lo = hl ? (fwd ? hl->off : len - hl->off - k) + t->lf_shift[hl->id % TR_FLANK_KMERS] : -1;
    int ro = hr ? (fwd ? hr->off : len - hr->off - k) - t->rf_shift[hr->id % TR_FLANK_KMERS] : -1;

    int from = -1, to = -1;
    const int M = TR_PARTIAL_FLANK;
    if (hl && hr) {
        if (ro >= lo + k) { from = lo + k; to = ro; }
    } else if (hl) {
        int e = lo + k, found = -1, n_found = 0;
        for (int l = 0; e + l + M <= len; l++) {
            if (memcmp(R + e + l, t->rf_seq, (size_t)M) == 0) { found = l; n_found++; }
        }
        if (n_found == 1) { from = e; to = e + found; }
    } else {
        int s0 = ro, found = -1, n_found = 0;
        for (int l = 0; s0 - l - M >= 0; l++) {
            if (memcmp(R + s0 - l - M, t->lf_seq + k - M, (size_t)M) == 0) { found = l; n_found++; }
        }
        if (n_found == 1) { from = s0 - found; to = s0; }
    }
    int ok = 0;
    if (from >= 0 && to >= from) {
        tr_add_allele(t, (const char *)R, from, to, 0);
        ok = 1;
    }
    free(R);
    return ok;
}

// Interpret the hits of one fragment (a read, or both mates of a pair).
// Returns 1 if the fragment linked an allele to a candidate repeat copy.
static int process_fragment(repeat_ctx_t *rc, frag_buf_t *fb, int k,
                            const char *seqs[2], const int lens[2])
{
    int linked = 0;
    int32_t alt_ev[16], ref_ev[16];
    int n_alt = 0, n_ref = 0, any_marker = 0, any_tr = 0;
    for (int i = 0; i < fb->n; i++) {
        const frag_hit_t *h = &fb->h[i];
        if (h->kind == TAG_ALT || h->kind == TAG_REF) {
            int32_t *arr = h->kind == TAG_ALT ? alt_ev : ref_ev;
            int *cnt = h->kind == TAG_ALT ? &n_alt : &n_ref;
            int dup = 0;
            for (int j = 0; j < *cnt; j++) if (arr[j] == h->id) { dup = 1; break; }
            if (!dup && *cnt < 16) arr[(*cnt)++] = h->id;
        } else if (h->kind == TAG_MARKER) {
            any_marker = 1;
        } else {
            any_tr = 1;
        }
    }

    if ((n_alt > 0 || n_ref > 0) && any_marker) {
        frag_seen_reset(fb);
        for (int i = 0; i < fb->n; i++) {
            const frag_hit_t *h = &fb->h[i];
            if (h->kind != TAG_MARKER || !frag_seen_add(fb, h->id)) continue;
            bf_locus_t *loc = &rc->loci[h->id];
            int a = 0, r = 0;
            for (int j = 0; j < n_alt; j++) if (alt_ev[j] == loc->event) a = 1;
            for (int j = 0; j < n_ref; j++) if (ref_ev[j] == loc->event) r = 1;
            if (a && !r) { loc->link_alt++; linked = 1; }
            else if (r && !a) { loc->link_ref++; linked = 1; }
        }
    }

    if (any_tr) {
        frag_seen_reset(fb);
        for (int i = 0; i < fb->n; i++) {
            const frag_hit_t *h0 = &fb->h[i];
            if (h0->kind != TAG_TR_LEFT && h0->kind != TAG_TR_RIGHT) continue;
            int tid = h0->id / TR_FLANK_KMERS;
            if (!frag_seen_add(fb, tid)) continue;   // one allele per fragment
            for (int mate = 0; mate < 2; mate++) {
                if (seqs[mate] == NULL) continue;
                const frag_hit_t *hl = NULL, *hr = NULL;
                for (int j = 0; j < fb->n; j++) {
                    const frag_hit_t *h = &fb->h[j];
                    if (h->id / TR_FLANK_KMERS != tid || h->mate != mate) continue;
                    if (h->kind == TAG_TR_LEFT && hl == NULL) hl = h;
                    if (h->kind == TAG_TR_RIGHT && hr == NULL) hr = h;
                }
                if (hl == NULL && hr == NULL) continue;
                if (tr_extract_from_read(&rc->trs[tid], k, seqs[mate], lens[mate], hl, hr))
                    break;
            }
        }
    }
    return linked;
}

static int same_fragment_name(const char *a, const char *b)
{
    size_t la = strlen(a), lb = strlen(b);
    if (la >= 2 && a[la - 2] == '/' && (a[la - 1] == '1' || a[la - 1] == '2')) la -= 2;
    if (lb >= 2 && b[lb - 2] == '/' && (b[lb - 1] == '1' || b[lb - 1] == '2')) lb -= 2;
    return la == lb && memcmp(a, b, la) == 0;
}

// One pass over the NGS files. With an even number of files, files are
// read two at a time and records whose names match are treated as mates
// of one fragment; everything else is processed read by read.
static long repeat_scan_reads(evaluation_t *eva, repeat_ctx_t *rc, const tag_index_t *ti,
                              long *n_pairs_out)
{
    int k = eva->k;
    long linked = 0, n_pairs = 0;
    int nf = eva->n_ngs_files;
    int paired = (nf >= 2 && nf % 2 == 0);
    frag_buf_t fb;
    memset(&fb, 0, sizeof(fb));
    for (int fi = 0; fi < nf; fi += paired ? 2 : 1) {
        gzFile f1 = gzopen(eva->ngs_files[fi], "r");
        gzFile f2 = paired ? gzopen(eva->ngs_files[fi + 1], "r") : NULL;
        if (f1 == NULL || (paired && f2 == NULL)) {
            fprintf(stderr, "Warning: repeat resolution could not reopen NGS file(s); skipping\n");
            if (f1) gzclose(f1);
            if (f2) gzclose(f2);
            continue;
        }
        kseq_t *s1 = kseq_init(f1);
        kseq_t *s2 = f2 ? kseq_init(f2) : NULL;
        for (;;) {
            int r1 = kseq_read(s1);
            int r2 = s2 ? kseq_read(s2) : -1;
            if (r1 < 0 && r2 < 0) break;
            if (r1 >= 0 && r2 >= 0 && same_fragment_name(s1->name.s, s2->name.s)) {
                const char *seqs[2] = { s1->seq.s, s2->seq.s };
                int lens[2] = { (int)s1->seq.l, (int)s2->seq.l };
                fb.n = 0;
                collect_read_hits(ti, k, seqs[0], lens[0], 0, &fb);
                collect_read_hits(ti, k, seqs[1], lens[1], 1, &fb);
                if (fb.n) linked += process_fragment(rc, &fb, k, seqs, lens);
                n_pairs++;
                continue;
            }
            kseq_t *each[2] = { r1 >= 0 ? s1 : NULL, r2 >= 0 ? s2 : NULL };
            for (int m = 0; m < 2; m++) {
                if (each[m] == NULL) continue;
                const char *seqs[2] = { each[m]->seq.s, NULL };
                int lens[2] = { (int)each[m]->seq.l, 0 };
                fb.n = 0;
                collect_read_hits(ti, k, seqs[0], lens[0], 0, &fb);
                if (fb.n) linked += process_fragment(rc, &fb, k, seqs, lens);
            }
        }
        kseq_destroy(s1);
        gzclose(f1);
        if (s2) { kseq_destroy(s2); gzclose(f2); }
    }
    free(fb.h);
    free(fb.seen);
    if (n_pairs_out) *n_pairs_out = n_pairs;
    return linked;
}

// ---------------------------------------------------------------------------
// Decisions
// ---------------------------------------------------------------------------
enum { LOC_NONE = 0, LOC_PASS = 1, LOC_FLAG = 2 };

static int edits_copy_switch(const char *ref, int r_len, const char *alt, int a_len, int k);

// True when the allele consists of two edits separated by at least k-1
// unchanged bases; see edits_copy_switch(). Repeat resolution never passes
// such an allele: its alt k-mers still link to the copy that has one of the
// edits, so the copies are flagged.
static int allele_copy_switch(const bf_locus_t *l, int k)
{
    return edits_copy_switch(l->ref, l->r_len, l->alt, l->a_len, k);
}

static void repeat_decide_events(evaluation_t *eva, ref_pos_ctx_t *ctx, repeat_ctx_t *rc,
                                 FILE *rep_fp)
{
    for (int ev = 0; ev < rc->n_events; ev++) {
        rep_event_t *e = &rc->events[ev];
        int n = e->n_loci, m = e->alt_copies;
        int state[REPEAT_MAX_COPIES], action[REPEAT_MAX_COPIES];
        const char *why[REPEAT_MAX_COPIES];
        // state: 1 = linked to alt, -1 = linked to ref, 0 = no linkage,
        // 2 = mixed (both alleles linked to this copy: the sample likely has
        // an extra copy of this sequence, so the copy is never inferred).
        int C = 0, U = 0, X = 0;
        for (int i = 0; i < n; i++) {
            const bf_locus_t *loc = &rc->loci[e->first_locus + i];
            int tot = loc->link_alt + loc->link_ref;
            state[i] = 0;
            if (loc->link_alt >= REPEAT_MIN_LINK && loc->link_alt >= REPEAT_LINK_FRAC * tot) state[i] = 1;
            else if (loc->link_ref >= REPEAT_MIN_LINK && loc->link_ref >= REPEAT_LINK_FRAC * tot) state[i] = -1;
            else if (loc->link_alt >= REPEAT_MIN_LINK && loc->link_ref >= REPEAT_MIN_LINK) state[i] = 2;
            if (state[i] == 1) C++;
            else if (state[i] == 0) U++;
            else if (state[i] == 2) X++;
            action[i] = LOC_NONE;
            why[i] = state[i] == -1 ? "LINKED_REF" : "NONE";
        }
        for (int i = 0; i < n; i++) {
            if (state[i] == 1) { action[i] = LOC_PASS; why[i] = "LINKED"; }
        }
        int copy_switch = allele_copy_switch(&rc->loci[e->first_locus], eva->k);
        // Unlinked copies: the coverage-based copy count decides only when it
        // is trustworthy; otherwise the copies are flagged, never guessed.
        int need = m - C;
        int sure = e->copies_certain;
        for (int i = 0; i < n; i++) {
            if (state[i] == 2) { action[i] = LOC_FLAG; why[i] = "MIXED"; continue; }
            if (state[i] != 0) continue;
            if (sure && X == 0 && C == 0 && m == n && U == n) { action[i] = LOC_PASS; why[i] = "ALL_COPIES"; }
            else if (sure && X == 0 && need > 0 && U == need) { action[i] = LOC_PASS; why[i] = "ELIMINATION"; }
            else if (sure && need <= 0)                       { why[i] = "UNLINKED"; }
            else                                              { action[i] = LOC_FLAG; why[i] = "AMBIGUOUS"; }
        }
        for (int i = 0; i < n && copy_switch; i++) {
            if (action[i] == LOC_PASS) { action[i] = LOC_FLAG; why[i] = "COPY_SWITCH"; }
        }
        for (int i = 0; i < n; i++) {
            const bf_locus_t *loc = &rc->loci[e->first_locus + i];
            const char *chrom = ctx->contig_names[loc->cidx];
            int written = 0;
            if (action[i] != LOC_NONE) {
                char info[320];
                snprintf(info, sizeof(info),
                         "KMER_COV=%d;VARTYPE=%s;SOURCE=REPEAT;REP_COPIES=%d;ALT_COPIES=%d;"
                         "LINK_ALT=%d;LINK_REF=%d;RESOLVE=%s",
                         e->path_cov, loc->var_type, n, m, loc->link_alt, loc->link_ref, why[i]);
                written = write_vcf_record(eva, chrom, loc->vcf_pos, loc->ref, loc->r_len,
                                           loc->alt, loc->a_len, loc->var_type,
                                           action[i] == LOC_PASS ? "PASS" : "RepeatAmbiguous",
                                           info, action[i] == LOC_PASS);
                if (written && action[i] == LOC_PASS) eva->n_rep_pass++;
                if (written && action[i] == LOC_FLAG) eva->n_rep_flagged++;
            }
            if (rep_fp) {
                fprintf(rep_fp, "REPEAT\t%d\t%s\t%u\t%s\t%s\t"
                        "copies=%d;alt_copies=%d;alt_cov=%d;ref_cov=%d;link_alt=%d;link_ref=%d\t%s%s\n",
                        ev, chrom, loc->vcf_pos, loc->ref, loc->alt,
                        n, m, e->alt_cov, e->ref_cov, loc->link_alt, loc->link_ref, why[i],
                        (action[i] != LOC_NONE && !written) ? "(overlap)" : "");
            }
        }
    }
}

// Consensus allele of a tandem locus. Spanning reads are grouped by the length
// of the segment they report (a length change is what a tandem variant is,
// and substitution errors do not alter it); the most common length must hold
// at least TR_MIN_SUPPORT reads and TR_MIN_FRAC of all spanning reads. The
// allele is the per-position majority of the reads with that length.
// Returns a malloc'ed string, or NULL when there is no confident allele.
static char *tr_consensus(const tr_locus_t *t, int *support)
{
    int n = t->n_alleles, best_len = -1, best_cnt = 0;
    for (int i = 0; i < n; i++) {
        int li = (int)strlen(t->alleles[i]), c = 0;
        for (int j = 0; j < n; j++) if ((int)strlen(t->alleles[j]) == li) c++;
        if (c > best_cnt || (c == best_cnt && li < best_len)) { best_cnt = c; best_len = li; }
    }
    *support = best_cnt;
    if (best_cnt < TR_MIN_SUPPORT || best_cnt < TR_MIN_FRAC * n) return NULL;
    char *cons = NULL;
    MALLOC(cons, best_len + 1);
    for (int p = 0; p < best_len; p++) {
        int cnt[4] = { 0, 0, 0, 0 };
        for (int i = 0; i < n; i++) {
            if ((int)strlen(t->alleles[i]) != best_len) continue;
            int c = seq_nt4_table[(uint8_t)t->alleles[i][p]];
            if (c < 4) cnt[c]++;
        }
        int b = 0;
        for (int c = 1; c < 4; c++) if (cnt[c] > cnt[b]) b = c;
        if (cnt[b] * 2 <= best_cnt) { free(cons); return NULL; }  // no clear majority
        cons[p] = (char)nt4_seq_table[b];
    }
    cons[best_len] = '\0';
    return cons;
}

static void tr_decide(evaluation_t *eva, ref_pos_ctx_t *ctx, repeat_ctx_t *rc, FILE *rep_fp)
{
    for (int ti = 0; ti < rc->n_trs; ti++) {
        tr_locus_t *t = &rc->trs[ti];
        if (t->n_alleles < TR_MIN_SUPPORT) continue;
        int best_cnt = 0;
        char *mode = tr_consensus(t, &best_cnt);
        if (mode == NULL) continue;
        const unsigned char *s = ctx->contig_seqs[t->cidx];
        int seg_len = (int)(t->b - t->a);
        int mode_len = (int)strlen(mode);
        if (mode_len == seg_len && memcmp(mode, s + t->a, (size_t)seg_len) == 0) { free(mode); continue; }

        // REF = s[a-1 .. b), ALT = s[a-1] + mode; then trim to minimal form.
        int r_len = seg_len + 1, a_len = mode_len + 1;
        char *REF = NULL, *ALT = NULL;
        MALLOC(REF, r_len + 1);
        MALLOC(ALT, a_len + 1);
        memcpy(REF, s + t->a - 1, (size_t)r_len);
        REF[r_len] = '\0';
        ALT[0] = (char)s[t->a - 1];
        memcpy(ALT + 1, mode, (size_t)mode_len);
        ALT[a_len] = '\0';
        int head = 0;
        while (r_len > 1 && a_len > 1 && REF[head + r_len - 1] == ALT[head + a_len - 1]) { r_len--; a_len--; }
        while (r_len > 1 && a_len > 1 && REF[head] == ALT[head]) { r_len--; a_len--; head++; }
        const char *var_type = a_len > r_len ? "INS" : (a_len < r_len ? "DEL" : "SUB");
        uint32_t pos = t->a + (uint32_t)head;   // 1-based: s[a-1] is position a
        char info[200];
        snprintf(info, sizeof(info), "VARTYPE=%s;SOURCE=TANDEM;PERIOD=%d;SPAN_READS=%d;SPAN_SUPPORT=%d",
                 var_type, t->period, t->n_alleles, best_cnt);
        const char *chrom = ctx->contig_names[t->cidx];
        int written = write_vcf_record(eva, chrom, pos, REF + head, r_len, ALT + head, a_len,
                                       var_type, "PASS", info, 1);
        if (written) eva->n_tr_calls++;
        if (rep_fp) {
            fprintf(rep_fp, "TANDEM\t%d\t%s\t%u\t%.*s\t%.*s\tperiod=%d;ref_len=%d;sample_len=%d;"
                    "span_reads=%d;support=%d\t%s\n",
                    ti, chrom, pos, r_len, REF + head, a_len, ALT + head, t->period,
                    seg_len, mode_len, t->n_alleles, best_cnt, written ? "CALLED" : "OVERLAP");
        }
        free(REF);
        free(ALT);
        free(mode);
    }
}

static void repeat_resolution_run(evaluation_t *eva, ref_pos_ctx_t *ctx, repeat_ctx_t *rc)
{
    tr_detect_loci(ctx, rc, eva->k);
    eva->n_tr_loci = rc->n_trs;
    long linked = 0, n_pairs = 0;
    if ((rc->n_events > 0 || rc->n_trs > 0) && eva->ngs_files != NULL && eva->n_ngs_files > 0) {
        tag_index_t ti;
        repeat_build_tags(eva, ctx, rc, &ti);
        linked = repeat_scan_reads(eva, rc, &ti, &n_pairs);
        tag_index_free(&ti);
    }

    FILE *rep_fp = NULL;
    if (eva->output_base != NULL) {
        char fn[512];
        snprintf(fn, sizeof(fn), "%s.iter%d.repeats.tsv", eva->output_base, eva->iteration);
        rep_fp = fopen(fn, "w");
        if (rep_fp) fprintf(rep_fp, "#KIND\tID\tCHROM\tPOS\tREF\tALT\tEVIDENCE\tDECISION\n");
    }
    repeat_decide_events(eva, ctx, rc, rep_fp);
    tr_decide(eva, ctx, rc, rep_fp);
    if (rep_fp) fclose(rep_fp);

    fprintf(stderr,
            "Repeat resolution (iter %d): repeat-events=%d, pass=%d, ambiguous=%d, "
            "tandem-arrays=%d, tandem-calls=%d, linking-fragments=%ld, read-pairs=%ld\n",
            eva->iteration, eva->n_rep_events, eva->n_rep_pass, eva->n_rep_flagged,
            eva->n_tr_loci, eva->n_tr_calls, linked, n_pairs);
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
// used_kmers. When a walk fails, the starting k-mer and every k-mer that the
// failed search proves unable to anchor (all visited k-mers of an exhaustive
// search, or those within max_len/2 steps of a truncated one) are added to
// contam_kmers; they are skipped as start points and listed in
// contamination.tsv with reason SHARED_FAIL. They never act as anchors.
// ===================================================================

typedef struct {
    km_t kmer;
    int parent;
    int depth;
    int terminal;
} backfill_path_state_t;

static void backfill_copy_path(backfill_path_state_t *states, int idx,
                               km_t *path_out, int *path_len_out)
{
    int n = states[idx].depth;
    *path_len_out = n;
    for (int i = n - 1; i >= 0; i--) {
        path_out[i] = states[idx].kmer;
        idx = states[idx].parent;
    }
}

// Open-addressing set of the k-mers already queued by one walk (state index
// + 1 per slot, 0 = empty). Sized for Max_Path_Num states at load <= 1/4;
// slots are cleared from the state list when the walk ends.
#define BF_SEEN_BITS 12
static int32_t bf_seen_slots[1 << BF_SEEN_BITS];

static inline uint32_t bf_seen_slot(km_t kmer)
{
    return (uint32_t)((km_fold64(kmer) * 0x9E3779B97F4A7C15ULL) >> (64 - BF_SEEN_BITS));
}

static inline int bf_seen_find(const backfill_path_state_t *states, km_t kmer, uint32_t *slot)
{
    uint32_t i = bf_seen_slot(kmer), m = (1u << BF_SEEN_BITS) - 1;
    while (bf_seen_slots[i] != 0) {
        if (states[bf_seen_slots[i] - 1].kmer == kmer) { *slot = i; return 1; }
        i = (i + 1) & m;
    }
    *slot = i;
    return 0;
}

// Bounded multi-path search on the NGS De Bruijn graph.
//   direction = +1 : extend forward  (append base to 3' end of y)
//   direction = -1 : extend backward (prepend base to 5' end of y)
// Returns 1 when a reference k-mer anchor is reached (anchor_out set to
// the canonical form of that anchor), 0 when max_len is hit without
// anchor, -1 when a dead-end is reached.
//
// On failure, when dead_out is given, the canonical k-mers that provably
// cannot anchor in this direction are written to it (at most max_dead):
// every visited k-mer when the search was exhaustive (its reachable set is a
// subset of the one just searched), otherwise those within max_len/2 steps,
// which had at least half of a full search budget explored for them.
static int backfill_extend_ex(evaluation_t *eva, km_t start_fwd, int direction,
                              int min_cov, int max_len,
                              km_t *path_out, int *path_len_out,
                              km_t *anchor_out,
                              km_t *dead_out, int *n_dead_out, int max_dead)
{
    int k = eva->k;
    km_t mask = km_mask(k);
    km_t shift = (km_t)(k - 1) * 2;
    backfill_path_state_t states[Max_Path_Num];
    uint32_t state_slot[Max_Path_Num];  // seen-set slot of each state, for cleanup
    int head = 0;
    int n_states = 1;
    int saw_edge = 0;
    int truncated = 0;
    int fallback_idx = -1;
    km_t fallback_anchor = 0;
    int prefer_canonical_anchor = (start_fwd == min_hash_key(start_fwd, k));
    int result = 0;
    uint32_t slot;

    *path_len_out = 0;
    if (n_dead_out) *n_dead_out = 0;
    states[0].kmer = start_fwd;
    states[0].parent = -1;
    states[0].depth = 0;
    states[0].terminal = 0;
    bf_seen_find(states, start_fwd, &slot);
    bf_seen_slots[slot] = 1;
    state_slot[0] = slot;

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
            km_t nxt;
            if (direction > 0) {
                nxt = ((cur->kmer << 2) | (km_t)b) & mask;
            } else {
                nxt = (cur->kmer >> 2) | ((km_t)b << shift);
            }
            if (nxt == cur->kmer) continue; // homopolymer self-loop guard
            km_t can = min_hash_key(nxt, k);
            int cov = kmer_cov(can, mask, eva->h);
            if (cov < min_cov) continue;
            saw_edge = 1;
            if (bf_seen_find(states, nxt, &slot)) continue;
            if (n_states >= Max_Path_Num) {
                truncated = 1;
                continue;
            }

            int next_idx = n_states++;
            states[next_idx].kmer = nxt;
            states[next_idx].parent = head;
            states[next_idx].depth = cur->depth + 1;
            states[next_idx].terminal = 0;
            bf_seen_slots[slot] = next_idx + 1;
            state_slot[next_idx] = slot;

            int is_anchor = 0;

            // If this canonical k-mer is already on an accepted variant path or
            // accepted back-fill novel path, treat it as a valid anchor so the
            // novel region joins cleanly with known paths. Note: contamination
            // k-mers are stored in eva->contam_kmers (NOT used_kmers) and must
            // NOT satisfy this anchor condition.
            if (u64set_contains(eva->used_kmers, can)) {
                *anchor_out = can;
                backfill_copy_path(states, next_idx, path_out, path_len_out);
                result = 1;
                goto done;
            }

            int rcov = kmer_cov(can, mask, eva->hr);
            if (rcov > 0) {
                km_t can_rc = comp_rev(can, k);
                int palindrome = (can == can_rc);
                int preferred = palindrome || ((nxt == can) == prefer_canonical_anchor);
                is_anchor = 1;
                if (preferred) {
                    *anchor_out = can;
                    backfill_copy_path(states, next_idx, path_out, path_len_out);
                    result = 1;
                    goto done;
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
        result = 1;
    } else {
        result = saw_edge || truncated ? 0 : -1;
        if (dead_out != NULL && n_dead_out != NULL) {
            int limit = truncated ? max_len / 2 : INT_MAX;
            for (int i = 0; i < n_states && *n_dead_out < max_dead; i++) {
                if (states[i].depth <= limit)
                    dead_out[(*n_dead_out)++] = min_hash_key(states[i].kmer, k);
            }
        }
    }
done:
    for (int i = 0; i < n_states; i++) bf_seen_slots[state_slot[i]] = 0;
    return result;
}

static int __attribute__((unused)) backfill_extend(evaluation_t *eva, km_t start_fwd,
                                                   int direction, int min_cov, int max_len,
                                                   km_t *path_out, int *path_len_out,
                                                   km_t *anchor_out)
{
    return backfill_extend_ex(eva, start_fwd, direction, min_cov, max_len,
                              path_out, path_len_out, anchor_out, NULL, NULL, 0);
}

static void backfill_unique_kmers(evaluation_t *eva, const char *ref_path)
{
    if (eva == NULL || eva->h == NULL || eva->hr == NULL || eva->output_base == NULL) {
        return;
    }
    if (eva->used_kmers == NULL) return;
    if (!eva->backfill_enabled && !eva->repeat_resolve) return;

    int k = eva->k;
    int p = eva->h->p;
    km_t mask = km_mask(k);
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

    repeat_ctx_t rc;
    memset(&rc, 0, sizeof(rc));
    eva->n_rep_events = eva->n_rep_pass = eva->n_rep_flagged = 0;
    eva->n_tr_loci = eva->n_tr_calls = 0;

    FILE *novel_fp = NULL, *contam_fp = NULL;
    if (eva->backfill_enabled) {
        char novel_fn[512], contam_fn[512];
        snprintf(novel_fn, sizeof(novel_fn), "%s.iter%d.novel.tsv",
                 eva->output_base, eva->iteration);
        snprintf(contam_fn, sizeof(contam_fn), "%s.iter%d.contamination.tsv",
                 eva->output_base, eva->iteration);
        novel_fp = fopen(novel_fn, "w");
        contam_fp = fopen(contam_fn, "w");
        if (novel_fp == NULL || contam_fp == NULL) {
            fprintf(stderr, "Error: Could not open back-fill output files\n");
            if (novel_fp) fclose(novel_fp);
            if (contam_fp) fclose(contam_fp);
            if (rp_ok) ref_pos_ctx_free(&rpctx);
            return;
        }
        fprintf(novel_fp, "#LEFT_ANCHOR\tRIGHT_ANCHOR\tSEQ_LEN\tSTART_KMER_COV\tSEQUENCE\n");
        fprintf(contam_fp, "#KMER\tKMER_COV\tREASON\n");
    }

    km_t *left_path = NULL, *right_path = NULL, *dead_kmers = NULL;
    MALLOC(left_path, max_ext + 2);
    MALLOC(right_path, max_ext + 2);
    MALLOC(dead_kmers, Max_Path_Num);

    eva->n_backfill_novel = 0;
    eva->n_backfill_contam = 0;
    eva->n_backfill_unique = 0;
    eva->n_backfill_vcf = 0;
    eva->n_backfill_refsupported = 0;

    // Iterate every NGS k-mer bucket (only when back-fill is enabled).
    for (int bi = 0; eva->backfill_enabled && bi < (1 << p); bi++) {
        kc_c4_t *bucket = eva->h->h[bi];
        if (bucket == NULL) continue;
        for (khint_t it = 0; it != kh_end(bucket); it++) {
            if (!kh_exist(bucket, it)) continue;
            km_t stored = kh_key(bucket, it);
            int cov = (int)(stored & KC_MAX);
            if (cov < min_cov) continue;

            // Reconstruct canonical k-mer: stored = (km_hash(can) >> p) << KC_BITS
            km_t hash_val = ((stored >> KC_BITS) << p) | (km_t)bi;
            km_t y_can = km_hash_inv(hash_val, mask);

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
                u64set_contains(eva->contam_kmers, y_can)) {
                // Lies on an earlier walk that could not anchor; see below.
                unsigned char kseq[128];
                uint64_acgt(y_can, kseq, k); kseq[k] = '\0';
                fprintf(contam_fp, "%s\t%d\tSHARED_FAIL\n", kseq, cov);
                eva->n_backfill_contam++;
                continue;
            }

            // A single orientation suffices: walking right from the reverse
            // complement is the mirror image of walking left from the k-mer,
            // so the second orientation only repeated both searches. The left
            // walk is skipped once the right walk has failed. Every k-mer a
            // failed walk proves unanchorable (see backfill_extend_ex) goes
            // into contam_kmers, so a contaminant contig costs a few walks
            // instead of one walk per k-mer.
            int anchored = 0;
            int lpl = 0, rpl = 0, n_dead = 0;
            km_t left_anchor = 0, right_anchor = 0;
            km_t used_y_fwd = y_can;
            int r_right_last = backfill_extend_ex(eva, y_can, +1, min_cov, max_ext,
                                                  right_path, &rpl, &right_anchor,
                                                  dead_kmers, &n_dead, Max_Path_Num);
            int r_left_last = -2;  // not attempted
            if (r_right_last == 1) {
                r_left_last = backfill_extend_ex(eva, y_can, -1, min_cov, max_ext,
                                                 left_path, &lpl, &left_anchor,
                                                 dead_kmers, &n_dead, Max_Path_Num);
            }
            if (r_left_last == 1 && r_right_last == 1) {
                anchored = 1;
            } else if (eva->contam_kmers != NULL) {
                for (int di = 0; di < n_dead; di++) u64set_add(eva->contam_kmers, dead_kmers[di]);
            }

            if (anchored) {
                // Assemble novel sequence: left_path is in extension order
                // (closest to start at index 0, leftmost at index lpl-1).
                int seq_len = k + lpl + rpl;
                unsigned char *seq_buf = NULL;
                CALLOC(seq_buf, seq_len + 1);

                km_t leftmost = (lpl > 0) ? left_path[lpl - 1] : used_y_fwd;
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

                // Place the path on the reference. A unique placement is
                // emitted now (SOURCE=BACKFILL); a path whose anchors are
                // multi-copy k-mers becomes a repeat event that is resolved
                // after the walk loop from read-level linkage.
                if (rp_ok && lpl > 0 && rpl > 0) {
                    km_t left_walk_fwd  = left_path[lpl - 1];
                    km_t right_walk_fwd = right_path[rpl - 1];
                    int emitted = backfill_place_path(
                        eva, &rpctx, &rc,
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
                const char *reason = r_right_last != 1 ? "RIGHT_FAIL" : "LEFT_FAIL";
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
    free(dead_kmers);
    if (novel_fp) fclose(novel_fp);
    if (contam_fp) fclose(contam_fp);
    if (eva->backfill_enabled) {
        fprintf(stderr,
                "Back-fill (iter %d): unique-NGS=%d, novel=%d, contamination=%d, vcf-emitted=%d, "
                "ref-supported=%d\n",
                eva->iteration, eva->n_backfill_unique,
                eva->n_backfill_novel, eva->n_backfill_contam,
                eva->n_backfill_vcf, eva->n_backfill_refsupported);
    }
    if (rp_ok && eva->repeat_resolve) repeat_resolution_run(eva, &rpctx, &rc);
    repeat_ctx_free(&rc);
    if (rp_ok) ref_pos_ctx_free(&rpctx);
}

// Fix memory management in main iteration loop
int PGF_ENTRY(int argc, char *argv[])
{
    int c, k = 31, p = KC_BITS, block_size = 10000000, n_thread = 3, min_cov = 3, assem_min_cov = 8, insert_size = 1000;
    float error_rate = 0.025f;
    int num_iters = 3;  // Default number of iterations
    int max_assem_cov = 0; // Default: no max coverage limit
    int backfill_enabled = 1; // Back-fill of unique NGS k-mers enabled by default
    int backfill_max_ext = 0; // 0 => use insert_size
    int backfill_min_cov_override = 0; // 0 => use -a value
    int assem_min_cov_set = 0; // -a given explicitly; otherwise derived from depth
    int repeat_resolve = 1;   // read-level placement of repeat / tandem variants
    int repeat_window = 0;    // 0 => use insert_size
    int bloom_enabled = 0;    // Bloom filter singleton pre-filter for NGS k-mers
    int bloom_bits = 0;       // log2 filter bits; 0 => size from the input
    char *output_base = NULL;

    ketopt_t o = KETOPT_INIT;
    int fix_enabled = 0;
    static ko_longopt_t long_options[] = {
        { "fix", ko_optional_argument, 128 },
        { "no-backfill", ko_no_argument, 129 },
        { "backfill-len", ko_required_argument, 130 },
        { "backfill-min-cov", ko_required_argument, 131 },
        { "help", ko_no_argument, 132 },
        { "no-repeat-resolve", ko_no_argument, 133 },
        { "repeat-window", ko_required_argument, 134 },
        { "bloom", ko_no_argument, 135 },
        { "bloom-bits", ko_required_argument, 136 },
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
        else if (c == 'a') { assem_min_cov = atoi(o.arg); assem_min_cov_set = 1; }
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
        else if (c == 133) {
            repeat_resolve = 0;
        }
        else if (c == 134) {
            repeat_window = atoi(o.arg);
        }
        else if (c == 135) {
            bloom_enabled = 1;
        }
        else if (c == 136) {
            bloom_enabled = 1;
            bloom_bits = atoi(o.arg);
            if (bloom_bits < BLOOM_BITS_MIN || bloom_bits > BLOOM_BITS_MAX) {
                fprintf(stderr, "Error: --bloom-bits must be between %d and %d\n",
                        BLOOM_BITS_MIN, BLOOM_BITS_MAX);
                return 1;
            }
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

#if defined(PGF_DISPATCH) && PGF_KMER_BITS == 64
    if (k > MAX_KMER_SIZE && k <= PGF_MAX_K)   // needs 128-bit k-mers
        return pgf_main_k128(argc, argv);
#endif
    if (k < 1 || k > PGF_MAX_K) {
        fprintf(stderr, "Error: -k must be between 1 and %d\n", PGF_MAX_K);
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
    
    if (bloom_enabled) {
        if (bloom_bits == 0) bloom_bits = bloom_auto_bits(&argv[o.ind + 1], f_num - 1);
        if (min_cov < 2 || (assem_min_cov_set && assem_min_cov < 2) || backfill_min_cov_override == 1)
            fprintf(stderr, "Warning: with --bloom, k-mers seen once in the reads have coverage 0, "
                    "so coverage thresholds below 2 act as 2\n");
    }

    kc_c4x_t *h, *hr;
    h = count_ngs_files(&argv[o.ind + 1], f_num - 1, k, p, block_size, n_thread,
                        bloom_enabled ? bloom_bits : 0);

    int kmer_depth = print_hist(h, n_thread, output_base);

    // Without -a, scale the assembly / anchor threshold to the read depth: 35%
    // of the single-copy k-mer depth, clamped to [3, 8]. At >= ~23x k-mer depth
    // this is the former fixed default of 8; at low depth a fixed 8 rejects
    // genuine single-copy paths whose k-mer counts dip below it.
    if (!assem_min_cov_set) {
        if (kmer_depth > 0) {
            int a = (int)(AUTO_ASSEM_FRAC * kmer_depth + 0.5);
            if (a < AUTO_ASSEM_MIN) a = AUTO_ASSEM_MIN;
            if (a > AUTO_ASSEM_MAX) a = AUTO_ASSEM_MAX;
            assem_min_cov = a;
        }
        fprintf(stderr, "K-mer depth estimate: %d; using -a %d%s\n", kmer_depth, assem_min_cov,
                kmer_depth > 0 ? "" : " (depth unknown, default)");
    }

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
    eva.backfill_enabled = backfill_enabled;

    // Repeat resolution state
    eva.repeat_resolve = repeat_resolve;
    eva.repeat_window = repeat_window > 0 ? repeat_window : insert_size;
    eva.ngs_files = &argv[o.ind + 1];
    eva.n_ngs_files = f_num - 1;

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
        fprintf(vcf_fp, "##INFO=<ID=SOURCE,Number=1,Type=String,Description=\"Origin of the variant call: VARCALL (reference-anchored variant calling with path assembly), BACKFILL (recovered from NGS-unique k-mers via greedy De Bruijn graph walk with two-sided reference anchoring), REPEAT (back-fill allele with several candidate repeat copies, placed by read-level linkage to copy-specific k-mers) or TANDEM (tandem-array length change genotyped from reads spanning the array)\">\n");
        fprintf(vcf_fp, "##INFO=<ID=REP_COPIES,Number=1,Type=Integer,Description=\"Number of candidate repeat copies the allele could be placed at\">\n");
        fprintf(vcf_fp, "##INFO=<ID=ALT_COPIES,Number=1,Type=Integer,Description=\"Estimated number of copies carrying the allele, from the alt/ref k-mer coverage ratio\">\n");
        fprintf(vcf_fp, "##INFO=<ID=LINK_ALT,Number=1,Type=Integer,Description=\"Reads or read pairs linking the alt allele to k-mers unique to this copy\">\n");
        fprintf(vcf_fp, "##INFO=<ID=LINK_REF,Number=1,Type=Integer,Description=\"Reads or read pairs linking the reference allele to k-mers unique to this copy\">\n");
        fprintf(vcf_fp, "##INFO=<ID=RESOLVE,Number=1,Type=String,Description=\"How the copy was chosen: LINKED, ELIMINATION (remaining copies linked to the reference allele), ALL_COPIES; or why it was not: AMBIGUOUS (no copy-specific reads), MIXED (both alleles linked to this copy), COPY_SWITCH (two edits at least k-1 bp apart that the assembly may have joined across repeat copies)\">\n");
        fprintf(vcf_fp, "##INFO=<ID=PERIOD,Number=1,Type=Integer,Description=\"Unit length of the tandem array\">\n");
        fprintf(vcf_fp, "##INFO=<ID=SPAN_READS,Number=1,Type=Integer,Description=\"Reads spanning the tandem array between its unique flanks\">\n");
        fprintf(vcf_fp, "##INFO=<ID=SPAN_SUPPORT,Number=1,Type=Integer,Description=\"Spanning reads supporting the called allele\">\n");
        fprintf(vcf_fp, "##INFO=<ID=REF_COV,Number=1,Type=Integer,Description=\"Median read coverage of the reference allele's single-copy k-mers at the locus\">\n");
        fprintf(vcf_fp, "##FILTER=<ID=RefSupported,Description=\"Alternative allele assembled from reads at a single-copy locus whose reference allele is also supported by the reads (sequence duplicated in the sample, or a mixed sample); not applied by --fix\">\n");
        fprintf(vcf_fp, "##FILTER=<ID=RepeatAmbiguous,Description=\"Allele present in the reads but its repeat copy could not be determined; not applied by --fix\">\n");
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
        if (backfill_enabled || repeat_resolve) {
            fprintf(stderr, "Running back-fill%s for iteration %d...\n",
                    repeat_resolve ? " and repeat resolution" : "", iter);
            backfill_unique_kmers(&eva, current_ref);
        }
        flush_deferred_varcalls(&eva);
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

static void usage(int k, int n_thread, int min_cov, int assem_min_cov, int insert_size, float error_rate, int max_assem_cov) { // Added max_assem_cov parameter
    fprintf(stderr, "\n");
    fprintf(stderr, "ProGenFixer: an ultra-fast and accurate tool for correcting prokaryotic genome sequences using a mapping-free algorithm\n");
    fprintf(stderr, "Version %s  Author: Lifu Song songlf@tib.cas.cn\n", PROGENFIXER_VERSION);
    fprintf(stderr, "\n");
    fprintf(stderr, "Usage: ProGenFixer [options] Reference NGS_files -o output_prefix\n");
    fprintf(stderr, "       [Supporting formats: fq, fa, fq.gz, fa.gz]\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "  -k INT     k-mer size, at most %d [%d]\n", PGF_MAX_K, k);
    fprintf(stderr, "  -c INT     minimal k-mer coverage for identifying variation regions [%d]\n", min_cov);
    fprintf(stderr, "  -a INT     minimal k-mer coverage for assemble-based variant calling\n");
    fprintf(stderr, "             [auto: 35%% of k-mer depth, within 3-%d; %d if depth unknown]\n",
            AUTO_ASSEM_MAX, assem_min_cov);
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
    fprintf(stderr, "  --no-repeat-resolve     do not place variants in multi-copy repeats or\n");
    fprintf(stderr, "                          genotype tandem arrays (skips the extra read pass)\n");
    fprintf(stderr, "  --repeat-window INT     bp around a repeat copy searched for copy-specific\n");
    fprintf(stderr, "                          k-mers [uses -l]\n");
    fprintf(stderr, "  --bloom                 drop k-mers seen once in the reads with a Bloom filter\n");
    fprintf(stderr, "                          before counting; less memory, one extra read pass\n");
    fprintf(stderr, "  --bloom-bits INT        Bloom filter size 2^INT bits, %d-%d; implies --bloom\n",
            BLOOM_BITS_MIN, BLOOM_BITS_MAX);
    fprintf(stderr, "                          [~2 bits per input base]\n");
    fprintf(stderr, "\n");
    fprintf(stderr, "Examples:\n");
    fprintf(stderr, "  ProGenFixer ref_genome.fa reads.fq -o results --fix\n");
    fprintf(stderr, "  ProGenFixer ref_genome.fa reads1.fq reads2.fq -o results -a 5 --fix\n");
    fprintf(stderr, "  ProGenFixer ref_genome.fa reads1.fq reads2.fq -o results -c 4 -a 6 -m 100 -n 3 --fix\n"); // Added example with -m
    fprintf(stderr, "\n");
}
