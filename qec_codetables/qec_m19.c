/*
 * qec_m19.c
 * Zero-lookup-table multithreaded exact Hermitian self-orthogonal sampler
 * for prime m=19 (x^19 - 1 = (x+1)*f1(x)*f2(x), deg 1, 9, 9) with b-bordering
 * (ell in {3, 4}, b in {0..4}, r0 in {b..(ell+b)/2}, r1=r2=1 -> s = 18 + r0).
 *
 * Uses closed-form GF(4^9) Hermitian norm solver:
 *   c in GF(2^9) => a0 = c^{2^8}, u = z^{511} (z != 0) => a = a0*u has a*conj(a) = c.
 *
 * Compile:
 *   clang -O3 -march=native -pthread qec_m19.c -o qec_m19
 *
 * Usage:
 *   ./qec_m19 <ell> <b> <r0> <target_d> <max_trials> <seed> <nthreads>
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>

#define M 19
#define DEG 9
#define MAX_N 90
#define MAX_S 26

static const uint8_t GF4_MUL[4][4] = {
    {0, 0, 0, 0},
    {0, 1, 2, 3},
    {0, 2, 3, 1},
    {0, 3, 1, 2}
};
static const uint8_t GF4_CONJ[4] = {0, 1, 3, 2};
static const uint8_t GF4_INV[4]  = {0, 1, 3, 2};

// Irreducible factors of x^19 - 1 over GF(4)
static const uint8_t F1[10] = {1, 2, 0, 2, 2, 3, 3, 0, 3, 1};
static const uint8_t F2[10] = {1, 3, 0, 3, 3, 2, 2, 0, 2, 1};
static const uint8_t E1[19] = {1, 2, 3, 3, 2, 2, 2, 2, 3, 2, 3, 2, 3, 3, 3, 3, 2, 2, 3};
static const uint8_t E2[19] = {1, 3, 2, 2, 3, 3, 3, 3, 2, 3, 2, 3, 2, 2, 2, 2, 3, 3, 2};

static int G_ELL, G_B, G_R0, G_N, G_S, G_TARGET_D;
static atomic_int G_FOUND = 0;
static atomic_uint_fast64_t G_TRIALS = 0;
static uint64_t G_MAX_TRIALS = 0;
static pthread_mutex_t G_PRINT_MTX = PTHREAD_MUTEX_INITIALIZER;

static inline uint64_t xorshift64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

typedef struct { uint8_t c[DEG]; } Poly9;

static inline void p9_zero(Poly9 *a) { memset(a->c, 0, DEG); }
static inline int p9_is_zero(const Poly9 *a) {
    for (int i = 0; i < DEG; i++) if (a->c[i]) return 0;
    return 1;
}
static inline void p9_add(Poly9 *out, const Poly9 *a, const Poly9 *b) {
    for (int i = 0; i < DEG; i++) out->c[i] = a->c[i] ^ b->c[i];
}
static void p9_mul(Poly9 *out, const Poly9 *a, const Poly9 *b, const uint8_t F[10]) {
    uint8_t t[2 * DEG];
    memset(t, 0, sizeof(t));
    for (int i = 0; i < DEG; i++) {
        uint8_t ai = a->c[i];
        if (!ai) continue;
        for (int j = 0; j < DEG; j++) {
            uint8_t bj = b->c[j];
            if (bj) t[i + j] ^= GF4_MUL[ai][bj];
        }
    }
    for (int k = 2 * DEG - 2; k >= DEG; k--) {
        uint8_t tk = t[k];
        if (!tk) continue;
        for (int j = 0; j < DEG; j++) {
            if (F[j]) t[k - DEG + j] ^= GF4_MUL[tk][F[j]];
        }
        t[k] = 0;
    }
    memcpy(out->c, t, DEG);
}

static void p9_pow(Poly9 *out, const Poly9 *a, uint32_t e, const uint8_t F[10]) {
    Poly9 r, base;
    p9_zero(&r); r.c[0] = 1;
    base = *a;
    while (e > 0) {
        if (e & 1) p9_mul(&r, &r, &base, F);
        p9_mul(&base, &base, &base, F);
        e >>= 1;
    }
    *out = r;
}

static void p9_rand(Poly9 *a, uint64_t *rng) {
    uint64_t r = xorshift64(rng);
    for (int i = 0; i < DEG; i++) {
        a->c[i] = (r >> (2 * i)) & 3;
    }
}

static void p9_lift(uint8_t out[M], const Poly9 *a, const uint8_t E[M]) {
    memset(out, 0, M);
    for (int i = 0; i < DEG; i++) {
        uint8_t ai = a->c[i];
        if (!ai) continue;
        for (int j = 0; j < M; j++) {
            int pos = i + j;
            if (pos >= M) pos -= M;
            out[pos] ^= GF4_MUL[ai][E[j]];
        }
    }
}

// Sample ell elements g[0..ell-1] in GF(4)[x]/(F) with sum g_j * conj(g_j) == 0
static void sample_deg9_unit(uint8_t lifted[8][M], const uint8_t F[10], const uint8_t E[M], uint64_t *rng) {
    Poly9 g[8], S, tmp, conj_g, a0, z, u;
    p9_zero(&S);
    for (int j = 0; j < G_ELL - 1; j++) {
        p9_rand(&g[j], rng);
        p9_pow(&conj_g, &g[j], 512, F);
        p9_mul(&tmp, &g[j], &conj_g, F);
        p9_add(&S, &S, &tmp);
    }
    // Solve g[ell-1] * conj(g[ell-1]) = S
    if (p9_is_zero(&S)) {
        p9_zero(&g[G_ELL - 1]);
    } else {
        p9_pow(&a0, &S, 256, F);
        do { p9_rand(&z, rng); } while (p9_is_zero(&z));
        p9_pow(&u, &z, 511, F);
        p9_mul(&g[G_ELL - 1], &a0, &u, F);
    }
    for (int j = 0; j < G_ELL; j++) {
        p9_lift(lifted[j], &g[j], E);
    }
}

// Sample r0 Hermitian self-orthogonal linearly independent rows in GF(4)^{ell+b}
static int sample_x1_unit(uint8_t vecs[8][12], uint64_t *rng) {
    int L = G_ELL + G_B;
    int r = G_R0;
    if (r == 0) return 1;
    for (int tries = 0; tries < 200; tries++) {
        int ok = 1;
        for (int row = 0; row < r; row++) {
            // Random vector orthogonal to previous rows and self-orthogonal
            int found_row = 0;
            for (int rt = 0; rt < 64; rt++) {
                uint8_t v[12];
                uint64_t rv = xorshift64(rng);
                for (int j = 0; j < L; j++) v[j] = (rv >> (2 * j)) & 3;
                // Check self-orthogonal: sum v_j * conj(v_j) = sum (v_j != 0) mod 2 == 0
                int wt = 0;
                for (int j = 0; j < L; j++) if (v[j]) wt++;
                if (wt == 0 || (wt & 1)) continue;
                // Check orthogonal to previous rows
                int orth = 1;
                for (int p = 0; p < row; p++) {
                    uint8_t ip = 0;
                    for (int j = 0; j < L; j++) ip ^= GF4_MUL[v[j]][GF4_CONJ[vecs[p][j]]];
                    if (ip != 0) { orth = 0; break; }
                }
                if (!orth) continue;
                // Check linear independence via GF(4) Gaussian elimination
                uint8_t mat[8][12];
                for (int p = 0; p < row; p++) memcpy(mat[p], vecs[p], L);
                memcpy(mat[row], v, L);
                int rank = 0;
                for (int col = 0; col < L && rank <= row; col++) {
                    int piv = -1;
                    for (int rr = rank; rr <= row; rr++) if (mat[rr][col]) { piv = rr; break; }
                    if (piv < 0) continue;
                    if (piv != rank) {
                        for (int c = col; c < L; c++) { uint8_t t = mat[piv][c]; mat[piv][c] = mat[rank][c]; mat[rank][c] = t; }
                    }
                    uint8_t inv = GF4_INV[mat[rank][col]];
                    for (int c = col; c < L; c++) mat[rank][c] = GF4_MUL[mat[rank][c]][inv];
                    for (int rr = rank + 1; rr <= row; rr++) {
                        uint8_t f = mat[rr][col];
                        if (!f) continue;
                        for (int c = col; c < L; c++) mat[rr][c] ^= GF4_MUL[f][mat[rank][c]];
                    }
                    rank++;
                }
                if (rank == row + 1) {
                    memcpy(vecs[row], v, L);
                    found_row = 1;
                    break;
                }
            }
            if (!found_row) { ok = 0; break; }
        }
        if (ok) return 1;
    }
    return 0;
}

static int build_rows(uint8_t rows[MAX_S][MAX_N], uint64_t *rng) {
    uint8_t x1[8][12];
    if (!sample_x1_unit(x1, rng)) return 0;
    uint8_t l1[8][M], l2[8][M];
    sample_deg9_unit(l1, F1, E1, rng);
    sample_deg9_unit(l2, F2, E2, rng);

    int row = 0;
    // x-1 rows (constant on each block of length 19, arbitrary on b border coords)
    for (int i = 0; i < G_R0; i++) {
        for (int b = 0; b < G_ELL; b++) {
            for (int t = 0; t < M; t++) rows[row][b * M + t] = x1[i][b];
        }
        for (int c = 0; c < G_B; c++) rows[row][G_ELL * M + c] = x1[i][G_ELL + c];
        row++;
    }
    // f1 rows (9 cyclic shifts of l1, 0 on border)
    for (int sh = 0; sh < DEG; sh++) {
        for (int b = 0; b < G_ELL; b++) {
            for (int t = 0; t < M; t++) rows[row][b * M + t] = l1[b][(t - sh + M) % M];
        }
        for (int c = 0; c < G_B; c++) rows[row][G_ELL * M + c] = 0;
        row++;
    }
    // f2 rows (9 cyclic shifts of l2, 0 on border)
    for (int sh = 0; sh < DEG; sh++) {
        for (int b = 0; b < G_ELL; b++) {
            for (int t = 0; t < M; t++) rows[row][b * M + t] = l2[b][(t - sh + M) % M];
        }
        for (int c = 0; c < G_B; c++) rows[row][G_ELL * M + c] = 0;
        row++;
    }
    return row;
}

static void sanity_check(uint8_t rows[MAX_S][MAX_N]) {
    for (int i = 0; i < G_S; i++) {
        for (int j = i; j < G_S; j++) {
            uint8_t ip = 0;
            for (int c = 0; c < G_N; c++) ip ^= GF4_MUL[rows[i][c]][GF4_CONJ[rows[j][c]]];
            if (ip != 0) {
                fprintf(stderr, "FATAL: Hermitian non-orthogonality at (%d,%d)!\n", i, j);
                exit(2);
            }
        }
    }
}

typedef struct {
    uint64_t *keys;
    uint32_t *ver;
    uint32_t cur_ver;
    uint64_t mask;
} HashSet;

static void hs_init(HashSet *h, int log2_sz) {
    uint64_t sz = 1ULL << log2_sz;
    h->keys = (uint64_t *)malloc(sz * sizeof(uint64_t));
    h->ver  = (uint32_t *)calloc(sz, sizeof(uint32_t));
    h->cur_ver = 1;
    h->mask = sz - 1;
}
static void hs_free(HashSet *h) { free(h->keys); free(h->ver); }
static inline void hs_clear(HashSet *h) {
    h->cur_ver++;
    if (h->cur_ver == 0) { memset(h->ver, 0, (h->mask + 1) * sizeof(uint32_t)); h->cur_ver = 1; }
}
static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x;
}
static inline int hs_insert(HashSet *h, uint64_t k) {
    if (k == 0) return 0;
    uint64_t idx = mix64(k) & h->mask;
    uint32_t cv = h->cur_ver;
    while (h->ver[idx] == cv) {
        if (h->keys[idx] == k) return 0;
        idx = (idx + 1) & h->mask;
    }
    h->ver[idx] = cv;
    h->keys[idx] = k;
    return 1;
}
static inline int hs_contains(const HashSet *h, uint64_t k) {
    if (k == 0) return 1;
    uint64_t idx = mix64(k) & h->mask;
    uint32_t cv = h->cur_ver;
    while (h->ver[idx] == cv) {
        if (h->keys[idx] == k) return 1;
        idx = (idx + 1) & h->mask;
    }
    return 0;
}

static void build_syndromes(uint8_t rows[MAX_S][MAX_N], uint64_t syn[MAX_N][3]) {
    static const uint8_t PVAL[3] = {1, 2, 3};
    for (int q = 0; q < G_N; q++) {
        for (int p = 0; p < 3; p++) {
            uint64_t s = 0;
            uint8_t pv = PVAL[p];
            for (int r = 0; r < G_S; r++) {
                uint8_t hv = rows[r][q];
                if (!hv) continue;
                // Symplectic inner product of (hv) and (pv) with scales 1 and 2
                uint8_t prod1 = GF4_MUL[hv][GF4_CONJ[pv]]; // trace = bit1 (prod1 >> 1)
                uint8_t prod2 = GF4_MUL[GF4_MUL[2][hv]][GF4_CONJ[pv]];
                if (prod1 & 2) s |= (1ULL << (2 * r));
                if (prod2 & 2) s |= (1ULL << (2 * r + 1));
            }
            syn[q][p] = s;
        }
    }
}

static int check_distance(const uint64_t syn[MAX_N][3], HashSet *hs_small, HashSet *hs_big) {
    int n = G_N, td = G_TARGET_D;
    hs_clear(hs_small);
    for (int i = 0; i < n; i++)
        for (int pi = 0; pi < 3; pi++)
            if (!hs_insert(hs_small, syn[i][pi])) return 0;
    for (int i = 0; i < n; i++)
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++)
                for (int pj = 0; pj < 3; pj++)
                    if (!hs_insert(hs_small, s1 ^ syn[j][pj])) return 0;
        }
    for (int i = 0; i < n; i++)
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++)
                for (int pj = 0; pj < 3; pj++) {
                    uint64_t s2 = s1 ^ syn[j][pj];
                    for (int k = j + 1; k < n; k++)
                        for (int pk = 0; pk < 3; pk++)
                            if (!hs_insert(hs_small, s2 ^ syn[k][pk])) return 0;
                }
        }
    if (td == 7) return 1;

    // Weight 4 probe against hs_small (checks d >= 8!) using 3*M symmetry
    for (int i = 0; i < n; i++) {
        if (i < G_ELL * M && (i % M) != 0) continue;
        uint64_t s1 = syn[i][0];
        for (int j = i + 1; j < n; j++)
            for (int pj = 0; pj < 3; pj++) {
                uint64_t s2 = s1 ^ syn[j][pj];
                for (int k = j + 1; k < n; k++)
                    for (int pk = 0; pk < 3; pk++) {
                        uint64_t s3 = s2 ^ syn[k][pk];
                        for (int l = k + 1; l < n; l++) {
                            if (hs_contains(hs_small, s3 ^ syn[l][0])) return 0;
                            if (hs_contains(hs_small, s3 ^ syn[l][1])) return 0;
                            if (hs_contains(hs_small, s3 ^ syn[l][2])) return 0;
                        }
                    }
            }
    }
    if (td == 8) return 1;

    // td >= 9: insert ALL w <= 4 into hs_big
    hs_clear(hs_big);
    for (int i = 0; i < n; i++)
        for (int pi = 0; pi < 3; pi++)
            if (!hs_insert(hs_big, syn[i][pi])) return 0;
    for (int i = 0; i < n; i++)
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++)
                for (int pj = 0; pj < 3; pj++)
                    if (!hs_insert(hs_big, s1 ^ syn[j][pj])) return 0;
        }
    for (int i = 0; i < n; i++)
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++)
                for (int pj = 0; pj < 3; pj++) {
                    uint64_t s2 = s1 ^ syn[j][pj];
                    for (int k = j + 1; k < n; k++)
                        for (int pk = 0; pk < 3; pk++)
                            if (!hs_insert(hs_big, s2 ^ syn[k][pk])) return 0;
                }
        }
    for (int i = 0; i < n; i++)
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++)
                for (int pj = 0; pj < 3; pj++) {
                    uint64_t s2 = s1 ^ syn[j][pj];
                    for (int k = j + 1; k < n; k++)
                        for (int pk = 0; pk < 3; pk++) {
                            uint64_t s3 = s2 ^ syn[k][pk];
                            for (int l = k + 1; l < n; l++) {
                                if (!hs_insert(hs_big, s3 ^ syn[l][0])) return 0;
                                if (!hs_insert(hs_big, s3 ^ syn[l][1])) return 0;
                                if (!hs_insert(hs_big, s3 ^ syn[l][2])) return 0;
                            }
                        }
                }
        }
    if (td == 9) return 1;

    // td == 10: probe w=5 with 3*M = 57x symmetry!
    for (int i = 0; i < n; i++) {
        if (i < G_ELL * M && (i % M) != 0) continue;
        uint64_t s1 = syn[i][0];
        for (int j = i + 1; j < n; j++)
            for (int pj = 0; pj < 3; pj++) {
                uint64_t s2 = s1 ^ syn[j][pj];
                for (int k = j + 1; k < n; k++)
                    for (int pk = 0; pk < 3; pk++) {
                        uint64_t s3 = s2 ^ syn[k][pk];
                        for (int l = k + 1; l < n; l++)
                            for (int pl = 0; pl < 3; pl++) {
                                uint64_t s4 = s3 ^ syn[l][pl];
                                for (int q5 = l + 1; q5 < n; q5++) {
                                    if (hs_contains(hs_big, s4 ^ syn[q5][0])) return 0;
                                    if (hs_contains(hs_big, s4 ^ syn[q5][1])) return 0;
                                    if (hs_contains(hs_big, s4 ^ syn[q5][2])) return 0;
                                }
                            }
                    }
            }
    }
    return 1;
}

typedef struct { int tid; uint64_t seed; } TArg;

static void *worker(void *arg) {
    TArg *ta = (TArg *)arg;
    uint64_t rng = ta->seed ? ta->seed : (0x9e3779b97f4a7c15ULL ^ (ta->tid + 1));

    int log2_small = 20;
    double est3 = (double)G_N * (G_N - 1) * (G_N - 2) * 4.5;
    while ((1ULL << log2_small) < (uint64_t)(est3 * 2.2) && log2_small < 25) log2_small++;
    HashSet hs_small; hs_init(&hs_small, log2_small);

    HashSet hs_big = {0};
    if (G_TARGET_D >= 9) {
        int log2_big = 23;
        double est4 = (double)G_N * (G_N - 1) * (G_N - 2) * (G_N - 3) * (81.0 / 24.0);
        while ((1ULL << log2_big) < (uint64_t)(est4 * 1.8) && log2_big < 27) log2_big++;
        hs_init(&hs_big, log2_big);
    }

    uint8_t rows[MAX_S][MAX_N];
    uint64_t syn[MAX_N][3];

    while (!atomic_load_explicit(&G_FOUND, memory_order_relaxed)) {
        uint64_t tr = atomic_fetch_add_explicit(&G_TRIALS, 1, memory_order_relaxed);
        if (tr >= G_MAX_TRIALS) break;
        if (build_rows(rows, &rng) != G_S) continue;
        build_syndromes(rows, syn);
        if (check_distance(syn, &hs_small, &hs_big)) {
            if (atomic_exchange(&G_FOUND, 1) == 0) {
                sanity_check(rows);
                pthread_mutex_lock(&G_PRINT_MTX);
                printf("FOUND [[%d, %d, >=%d]]_2 trials=%llu m=19 ell=%d b=%d lam=1 s=%d\n",
                       G_N, G_N - 2 * G_S, G_TARGET_D, (unsigned long long)(tr + 1), G_ELL, G_B, G_S);
                for (int r = 0; r < G_S; r++) {
                    printf("ROW %d:", r);
                    for (int c = 0; c < G_N; c++) printf(" %d", rows[r][c]);
                    printf("\n");
                }
                fflush(stdout);
                pthread_mutex_unlock(&G_PRINT_MTX);
            }
            break;
        }
    }
    hs_free(&hs_small);
    if (G_TARGET_D >= 9) hs_free(&hs_big);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s <ell> <b> <r0> <target_d> <max_trials> <seed> <nthreads>\n", argv[0]);
        return 1;
    }
    G_ELL = atoi(argv[1]);
    G_B = atoi(argv[2]);
    G_R0 = atoi(argv[3]);
    G_TARGET_D = atoi(argv[4]);
    G_MAX_TRIALS = strtoull(argv[5], NULL, 10);
    uint64_t seed = strtoull(argv[6], NULL, 10);
    int nt = atoi(argv[7]);
    G_N = G_ELL * M + G_B;
    G_S = 18 + G_R0;

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    pthread_t th[16]; TArg args[16];
    for (int i = 0; i < nt; i++) {
        args[i].tid = i;
        args[i].seed = seed ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(i + 1));
        pthread_create(&th[i], NULL, worker, &args[i]);
    }
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    if (!atomic_load(&G_FOUND)) {
        printf("NOT_FOUND [[%d, %d, >=%d]]_2 trials=%llu sec=%.3f\n",
               G_N, G_N - 2 * G_S, G_TARGET_D, (unsigned long long)atomic_load(&G_TRIALS), dt);
    } else {
        printf("DONE_SEC %.3f\n", dt);
    }
    return 0;
}
