/*
 * bbf.h -- cache-line blocked Bloom filter.
 *
 * Adapted from bbf.c of yak (https://github.com/lh3/yak), MIT License,
 * Copyright (c) 2019- Dana-Farber Cancer Institute.
 * yak shares ProGenFixer's khashl/kthread/kseq lineage and partitioned k-mer
 * table layout, which is why this filter was chosen: one small filter per
 * hash-table partition needs no locking under kt_for().
 *
 * All n_hashes probes of a key fall inside one 512-bit (64-byte) block, so a
 * lookup touches a single cache line. Changes from upstream: header-only,
 * allocation failure is fatal, and bbf_count_set_bits() for FPR reporting.
 */
#ifndef PGF_BBF_H
#define PGF_BBF_H

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BBF_BLK_SHIFT 9 // 512 bits = 64 bytes, the size of a cache line
#define BBF_BLK_MASK  ((1 << (BBF_BLK_SHIFT)) - 1)

typedef struct {
	int n_shift;  // the filter holds 2**n_shift bits
	int n_hashes; // probes per key
	uint8_t *b;
} bbf_t;

static inline bbf_t *bbf_init(int n_shift, int n_hashes)
{
	bbf_t *b;
	void *ptr = 0;
	if (n_shift + BBF_BLK_SHIFT > 64 || n_shift < BBF_BLK_SHIFT || n_hashes < 1) return 0;
	b = (bbf_t*)calloc(1, sizeof(bbf_t));
	if (b == 0 || posix_memalign(&ptr, 1 << (BBF_BLK_SHIFT - 3), 1ULL << (n_shift - 3)) != 0) {
		fprintf(stderr, "Error: cannot allocate a Bloom filter of 2^%d bits\n", n_shift);
		exit(1);
	}
	b->n_shift = n_shift;
	b->n_hashes = n_hashes;
	b->b = (uint8_t*)ptr;
	memset(b->b, 0, 1ULL << (n_shift - 3));
	return b;
}

static inline void bbf_destroy(bbf_t *b)
{
	if (b == 0) return;
	free(b->b); free(b);
}

// Sets the key's bits and returns how many of them were already set; a return
// value of n_hashes means the key was (probably) inserted before.
// $hash must be well mixed over its low n_shift + BBF_BLK_SHIFT bits.
static inline int bbf_insert(bbf_t *b, uint64_t hash)
{
	int x = b->n_shift - BBF_BLK_SHIFT;
	uint64_t y = hash & ((1ULL << x) - 1);
	int h1 = hash >> x & BBF_BLK_MASK;
	int h2 = hash >> b->n_shift & BBF_BLK_MASK;
	uint8_t *p = &b->b[y << (BBF_BLK_SHIFT - 3)];
	int i, z = h1, cnt = 0;
	if ((h2 & 31) == 0) h2 = (h2 + 1) & BBF_BLK_MASK; // otherwise we may repeatedly use a few bits
	for (i = 0; i < b->n_hashes; z = (z + h2) & BBF_BLK_MASK) {
		uint8_t *q = &p[z >> 3], u;
		u = 1 << (z & 7);
		cnt += !!(*q & u);
		*q |= u;
		++i;
	}
	return cnt;
}

static inline uint64_t bbf_count_set_bits(const bbf_t *b)
{
	uint64_t i, n = 0, n_words = 1ULL << (b->n_shift - 6);
	const uint64_t *w = (const uint64_t*)b->b;
	for (i = 0; i < n_words; ++i) n += (uint64_t)__builtin_popcountll(w[i]);
	return n;
}

#endif
