/*
 * qec_witness.c
 * Fast randomized meet-in-the-middle witness finder for weight-d vector in C^perp \ C.
 * Reads: n r k d, then r lines of HX, r lines of HZ, then 1 logical row (LX LZ) or k pairs.
 * Actually we pass r lines of HX, r lines of HZ, and check membership in C via GF(2) RREF!
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define MAX_N 164
#define MAX_R 48
#define TAB_BITS 20
#define TAB_SIZE (1 << TAB_BITS)
#define TAB_MASK (TAB_SIZE - 1)

static uint64_t xorshift64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    *s = x; return x;
}

static inline uint32_t hash64(uint64_t k) {
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33;
    return (uint32_t)k;
}

typedef struct {
    uint64_t syn;
    uint8_t qs[5];
    uint8_t ps[5];
    uint8_t used;
} Entry;

static Entry TAB[TAB_SIZE];
static uint8_t HX[MAX_R][MAX_N], HZ[MAX_R][MAX_N];
static uint64_t SYN[MAX_N][3];

/* Check if Pauli vector (qs[0..d-1], ps[0..d-1]) is in rowspace of [HX|HZ] */
static int in_stabilizer(int n, int r, const uint8_t *qs, const uint8_t *ps, int d) {
    // Build [HX|HZ] plus target row and check if rank increases
    // Pack 2n <= 328 bits into 6 uint64_t words
    uint64_t mat[MAX_R + 1][6];
    memset(mat, 0, sizeof(mat));
    for (int i = 0; i < r; i++) {
        for (int q = 0; q < n; q++) {
            if (HX[i][q]) mat[i][q >> 6] |= (1ULL << (q & 63));
            if (HZ[i][q]) mat[i][(n + q) >> 6] |= (1ULL << ((n + q) & 63));
        }
    }
    for (int t = 0; t < d; t++) {
        int q = qs[t], p = ps[t]; // p in {1:X, 2:Z, 3:Y}
        if (p & 1) mat[r][q >> 6] |= (1ULL << (q & 63));
        if (p & 2) mat[r][(n + q) >> 6] |= (1ULL << ((n + q) & 63));
    }
    int row = 0;
    for (int col = 0; col < 2 * n && row < r; col++) {
        int w = col >> 6, b = col & 63;
        int piv = -1;
        for (int i = row; i < r; i++) if ((mat[i][w] >> b) & 1) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != row) {
            for (int j = 0; j < 6; j++) { uint64_t tmp = mat[row][j]; mat[row][j] = mat[piv][j]; mat[piv][j] = tmp; }
        }
        for (int i = row + 1; i <= r; i++) {
            if ((mat[i][w] >> b) & 1) {
                for (int j = 0; j < 6; j++) mat[i][j] ^= mat[row][j];
            }
        }
        row++;
    }
    for (int j = 0; j < 6; j++) if (mat[r][j] != 0) return 0; // NOT in C!
    return 1; // in C
}

static void pick_distinct(int lo, int hi, int cnt, uint8_t *out, uint64_t *rng) {
    int span = hi - lo;
    for (int i = 0; i < cnt; i++) {
        for (;;) {
            uint8_t v = (uint8_t)(lo + (int)(xorshift64(rng) % (uint64_t)span));
            int dup = 0;
            for (int j = 0; j < i; j++) if (out[j] == v) { dup = 1; break; }
            if (!dup) { out[i] = v; break; }
        }
    }
}

int main(void) {
    int n, r, d;
    if (scanf("%d %d %d", &n, &r, &d) != 3) return 1;
    for (int i = 0; i < r; i++)
        for (int q = 0; q < n; q++) { int v; if (scanf("%d", &v) != 1) return 1; HX[i][q] = (uint8_t)v; }
    for (int i = 0; i < r; i++)
        for (int q = 0; q < n; q++) { int v; if (scanf("%d", &v) != 1) return 1; HZ[i][q] = (uint8_t)v; }

    for (int q = 0; q < n; q++) {
        uint64_t sx = 0, sz = 0;
        for (int i = 0; i < r; i++) {
            if (HZ[i][q]) sx |= (1ULL << i);
            if (HX[i][q]) sz |= (1ULL << i);
        }
        SYN[q][0] = sx; SYN[q][1] = sz; SYN[q][2] = sx ^ sz;
    }

    int a = d / 2;
    int b = d - a;
    int mid = n / 2;
    uint64_t rng = 0x123456789abcdef1ULL ^ ((uint64_t)n << 16) ^ ((uint64_t)r << 8) ^ (uint64_t)d;

    for (int round = 0; round < 30; round++) {
        memset(TAB, 0, sizeof(TAB));
        int inserted = 0;
        int target_ins = (TAB_SIZE / 2);
        for (int t = 0; t < target_ins; t++) {
            uint8_t qs[5], ps[5];
            pick_distinct(0, mid, a, qs, &rng);
            uint64_t s = 0;
            for (int j = 0; j < a; j++) {
                uint8_t p = (uint8_t)(xorshift64(&rng) % 3);
                ps[j] = p + 1;
                s ^= SYN[qs[j]][p];
            }
            uint32_t idx = hash64(s) & TAB_MASK;
            while (TAB[idx].used) {
                if (TAB[idx].syn == s) goto next_ins;
                idx = (idx + 1) & TAB_MASK;
            }
            TAB[idx].used = 1;
            TAB[idx].syn = s;
            memcpy(TAB[idx].qs, qs, a);
            memcpy(TAB[idx].ps, ps, a);
            inserted++;
            next_ins:;
        }

        // Probe weight-b on [mid .. n-1]
        for (int t = 0; t < 5000000; t++) {
            uint8_t qs[5], ps[5];
            pick_distinct(mid, n, b, qs, &rng);
            uint64_t s = 0;
            for (int j = 0; j < b; j++) {
                uint8_t p = (uint8_t)(xorshift64(&rng) % 3);
                ps[j] = p + 1;
                s ^= SYN[qs[j]][p];
            }
            uint32_t idx = hash64(s) & TAB_MASK;
            while (TAB[idx].used) {
                if (TAB[idx].syn == s) {
                    uint8_t all_q[10], all_p[10];
                    for (int j = 0; j < a; j++) { all_q[j] = TAB[idx].qs[j]; all_p[j] = TAB[idx].ps[j]; }
                    for (int j = 0; j < b; j++) { all_q[a + j] = qs[j]; all_p[a + j] = ps[j]; }
                    if (!in_stabilizer(n, r, all_q, all_p, d)) {
                        printf("WITNESS");
                        for (int j = 0; j < d; j++) printf(" %d:%d", all_q[j], all_p[j]);
                        printf("\n");
                        return 0;
                    }
                    break;
                }
                idx = (idx + 1) & TAB_MASK;
            }
        }
    }
    fprintf(stderr, "NO_WITNESS_FOUND for n=%d r=%d d=%d\n", n, r, d);
    return 1;
}
