/*
 * qec_2gen.c - Multithreaded C99 searcher + exact 9-pass MITM verifier for
 * 1-generator and 2-generator l-QT GF(4)-linear Hermitian self-orthogonal codes
 * [[ell*m, ell*m - 2*(m + s2), d]]_2.
 * Supports n <= 104, m <= 24, ell <= 12, r = 2*(m + s2) <= 64.
 *
 * Compile: clang -O3 -march=native -pthread -o qec_2gen qec_2gen.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>

#define MAX_N 104
#define MAX_M 24
#define MAX_ELL 12

static const uint8_t GF4_MUL[4][4] = {
    {0, 0, 0, 0},
    {0, 1, 2, 3},
    {0, 2, 3, 1},
    {0, 3, 1, 2}
};
static const uint8_t GF4_CONJ[4] = {0, 1, 3, 2};
static const uint8_t GF4_INV[4]  = {0, 1, 3, 2};

static inline uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}

typedef struct {
    uint64_t *keys;
    uint8_t  *vals;
    uint32_t  mask;
    uint32_t  size;
} SynTable;

static void st_init(SynTable *t, uint32_t cap_pow2) {
    t->size = cap_pow2;
    t->mask = cap_pow2 - 1;
    t->keys = (uint64_t *)malloc(cap_pow2 * sizeof(uint64_t));
    t->vals = (uint8_t *)calloc(cap_pow2, sizeof(uint8_t));
}
static void st_free(SynTable *t) { free(t->keys); free(t->vals); }
static inline void st_clear(SynTable *t) { memset(t->vals, 0, t->size); }

static inline uint32_t hash64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return (uint32_t)x;
}

static inline void st_insert(SynTable *t, uint64_t key, uint8_t wt) {
    uint32_t idx = hash64(key) & t->mask;
    uint8_t v = wt + 1;
    while (t->vals[idx]) {
        if (t->keys[idx] == key) {
            if (v < t->vals[idx]) t->vals[idx] = v;
            return;
        }
        idx = (idx + 1) & t->mask;
    }
    t->keys[idx] = key;
    t->vals[idx] = v;
}

static inline uint8_t st_lookup(const SynTable *t, uint64_t key) {
    uint32_t idx = hash64(key) & t->mask;
    while (t->vals[idx]) {
        if (t->keys[idx] == key) return t->vals[idx] - 1;
        idx = (idx + 1) & t->mask;
    }
    return 255;
}

static void fill_table(SynTable *t, const uint64_t syn[MAX_N][3],
                       const int *qs, int nq, int max_w) {
    st_clear(t);
    st_insert(t, 0ULL, 0);
    if (max_w < 1) return;
    for (int i = 0; i < nq; i++) {
        int qi = qs[i];
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[qi][pi];
            st_insert(t, s1, 1);
            if (max_w < 2) continue;
            for (int j = i + 1; j < nq; j++) {
                int qj = qs[j];
                for (int pj = 0; pj < 3; pj++) {
                    uint64_t s2 = s1 ^ syn[qj][pj];
                    st_insert(t, s2, 2);
                    if (max_w < 3) continue;
                    for (int k = j + 1; k < nq; k++) {
                        int qk = qs[k];
                        for (int pk = 0; pk < 3; pk++) {
                            st_insert(t, s2 ^ syn[qk][pk], 3);
                        }
                    }
                }
            }
        }
    }
}

static int probe_table(const SynTable *t, const uint64_t syn[MAX_N][3],
                       const int *qs, int nq, int min_w, int max_w, int target_t) {
    if (max_w < 1) return 255;
    for (int i = 0; i < nq; i++) {
        int qi = qs[i];
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[qi][pi];
            if (min_w <= 1) {
                uint8_t lw = st_lookup(t, s1);
                if (lw != 255 && lw + 1 <= target_t) return lw + 1;
            }
            if (max_w < 2) continue;
            for (int j = i + 1; j < nq; j++) {
                int qj = qs[j];
                for (int pj = 0; pj < 3; pj++) {
                    uint64_t s2 = s1 ^ syn[qj][pj];
                    if (min_w <= 2) {
                        uint8_t lw = st_lookup(t, s2);
                        if (lw != 255 && lw + 2 <= target_t) return lw + 2;
                    }
                    if (max_w < 3) continue;
                    for (int k = j + 1; k < nq; k++) {
                        int qk = qs[k];
                        for (int pk = 0; pk < 3; pk++) {
                            uint64_t s3 = s2 ^ syn[qk][pk];
                            if (min_w <= 3) {
                                uint8_t lw = st_lookup(t, s3);
                                if (lw != 255 && lw + 3 <= target_t) return lw + 3;
                            }
                            if (max_w < 4) continue;
                            for (int l = k + 1; l < nq; l++) {
                                int ql = qs[l];
                                for (int pl = 0; pl < 3; pl++) {
                                    uint64_t s4 = s3 ^ syn[ql][pl];
                                    if (min_w <= 4) {
                                        uint8_t lw = st_lookup(t, s4);
                                        if (lw != 255 && lw + 4 <= target_t) return lw + 4;
                                    }
                                    if (max_w < 5) continue;
                                    for (int m = l + 1; m < nq; m++) {
                                        int qm = qs[m];
                                        for (int pm = 0; pm < 3; pm++) {
                                            uint64_t s5 = s4 ^ syn[qm][pm];
                                            if (min_w <= 5) {
                                                uint8_t lw = st_lookup(t, s5);
                                                if (lw != 255 && lw + 5 <= target_t) return lw + 5;
                                            }
                                            if (max_w < 6) continue;
                                            for (int u = m + 1; u < nq; u++) {
                                                int qu = qs[u];
                                                for (int pu = 0; pu < 3; pu++) {
                                                    uint8_t lw = st_lookup(t, s5 ^ syn[qu][pu]);
                                                    if (lw != 255 && lw + 6 <= target_t) return lw + 6;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return 255;
}

static int check_zero_on_set(const uint64_t syn[MAX_N][3], const int *qs, int nq, int max_w) {
    for (int i = 0; i < nq; i++) {
        int qi = qs[i];
        for (int pi = 0; pi < 3; pi++) {
            uint64_t s1 = syn[qi][pi];
            if (s1 == 0) return 1;
            if (max_w < 2) continue;
            for (int j = i + 1; j < nq; j++) {
                int qj = qs[j];
                for (int pj = 0; pj < 3; pj++) {
                    uint64_t s2 = s1 ^ syn[qj][pj];
                    if (s2 == 0) return 2;
                    if (max_w < 3) continue;
                    for (int k = j + 1; k < nq; k++) {
                        int qk = qs[k];
                        for (int pk = 0; pk < 3; pk++) {
                            if ((s2 ^ syn[qk][pk]) == 0) return 3;
                        }
                    }
                }
            }
        }
    }
    return 255;
}

static int probe_pair_sets(const SynTable *t, const uint64_t syn[MAX_N][3],
                           const int *qa, int na, int wA,
                           const int *qb, int nb, int wB, int target_t) {
    int wAB = wA + wB;
    if (wA == 3 && wB == 1) {
        for (int i = 0; i < na; i++) {
            int qi = qa[i];
            for (int pi = 0; pi < 3; pi++) {
                uint64_t s1 = syn[qi][pi];
                for (int j = i + 1; j < na; j++) {
                    int qj = qa[j];
                    for (int pj = 0; pj < 3; pj++) {
                        uint64_t s2 = s1 ^ syn[qj][pj];
                        for (int k = j + 1; k < na; k++) {
                            int qk = qa[k];
                            for (int pk = 0; pk < 3; pk++) {
                                uint64_t s3 = s2 ^ syn[qk][pk];
                                for (int l = 0; l < nb; l++) {
                                    int ql = qb[l];
                                    for (int pl = 0; pl < 3; pl++) {
                                        uint8_t lw = st_lookup(t, s3 ^ syn[ql][pl]);
                                        if (lw != 255 && lw + wAB <= target_t) return lw + wAB;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    } else if (wA == 2 && wB == 2) {
        for (int i = 0; i < na; i++) {
            int qi = qa[i];
            for (int pi = 0; pi < 3; pi++) {
                uint64_t s1 = syn[qi][pi];
                for (int j = i + 1; j < na; j++) {
                    int qj = qa[j];
                    for (int pj = 0; pj < 3; pj++) {
                        uint64_t s2 = s1 ^ syn[qj][pj];
                        for (int k = 0; k < nb; k++) {
                            int qk = qb[k];
                            for (int pk = 0; pk < 3; pk++) {
                                uint64_t s3 = s2 ^ syn[qk][pk];
                                for (int l = k + 1; l < nb; l++) {
                                    int ql = qb[l];
                                    for (int pl = 0; pl < 3; pl++) {
                                        uint8_t lw = st_lookup(t, s3 ^ syn[ql][pl]);
                                        if (lw != 255 && lw + wAB <= target_t) return lw + wAB;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return 255;
}

static int verify_pure_distance_exact(const uint64_t syn[MAX_N][3], int n, int target_d, SynTable *t) {
    int target_t = target_d - 1;
    int q[4][28], qn[4] = {0, 0, 0, 0};
    for (int i = 0; i < n; i++) {
        int b = (i * 4) / n;
        q[b][qn[b]++] = i;
    }
    int left[MAX_N], right[MAX_N], nl, nr;

    if (target_t == 6) {
        int pairs[3][4] = {{0,1,2,3}, {0,2,1,3}, {0,3,1,2}};
        for (int p = 0; p < 3; p++) {
            nl = 0; nr = 0;
            for (int i = 0; i < qn[pairs[p][0]]; i++) left[nl++] = q[pairs[p][0]][i];
            for (int i = 0; i < qn[pairs[p][1]]; i++) left[nl++] = q[pairs[p][1]][i];
            for (int i = 0; i < qn[pairs[p][2]]; i++) right[nr++] = q[pairs[p][2]][i];
            for (int i = 0; i < qn[pairs[p][3]]; i++) right[nr++] = q[pairs[p][3]][i];
            if (check_zero_on_set(syn, left, nl, 3) != 255) return 0;
            fill_table(t, syn, left, nl, 3);
            if (probe_table(t, syn, right, nr, 1, 3, 6) != 255) return 0;
        }
        for (int b = 0; b < 4; b++) {
            nl = 0;
            for (int o = 0; o < 4; o++) {
                if (o == b) continue;
                for (int i = 0; i < qn[o]; i++) left[nl++] = q[o][i];
            }
            fill_table(t, syn, left, nl, 2);
            if (probe_table(t, syn, q[b], qn[b], 4, 6, 6) != 255) return 0;
        }
        nr = 0;
        for (int i = 0; i < qn[2]; i++) right[nr++] = q[2][i];
        for (int i = 0; i < qn[3]; i++) right[nr++] = q[3][i];
        fill_table(t, syn, right, nr, 2);
        if (probe_pair_sets(t, syn, q[0], qn[0], 3, q[1], qn[1], 1, 6) != 255) return 0;
        if (probe_pair_sets(t, syn, q[1], qn[1], 3, q[0], qn[0], 1, 6) != 255) return 0;
        if (probe_pair_sets(t, syn, q[0], qn[0], 2, q[1], qn[1], 2, 6) != 255) return 0;

        nl = 0;
        for (int i = 0; i < qn[0]; i++) left[nl++] = q[0][i];
        for (int i = 0; i < qn[1]; i++) left[nl++] = q[1][i];
        fill_table(t, syn, left, nl, 2);
        if (probe_pair_sets(t, syn, q[2], qn[2], 3, q[3], qn[3], 1, 6) != 255) return 0;
        if (probe_pair_sets(t, syn, q[3], qn[3], 3, q[2], qn[2], 1, 6) != 255) return 0;
        if (probe_pair_sets(t, syn, q[2], qn[2], 2, q[3], qn[3], 2, 6) != 255) return 0;
        return 1;
    } else if (target_t == 5) {
        int pairs[3][4] = {{0,1,2,3}, {0,2,1,3}, {0,3,1,2}};
        for (int p = 0; p < 3; p++) {
            nl = 0; nr = 0;
            for (int i = 0; i < qn[pairs[p][0]]; i++) left[nl++] = q[pairs[p][0]][i];
            for (int i = 0; i < qn[pairs[p][1]]; i++) left[nl++] = q[pairs[p][1]][i];
            for (int i = 0; i < qn[pairs[p][2]]; i++) right[nr++] = q[pairs[p][2]][i];
            for (int i = 0; i < qn[pairs[p][3]]; i++) right[nr++] = q[pairs[p][3]][i];
            if (check_zero_on_set(syn, left, nl, 3) != 255) return 0;
            fill_table(t, syn, left, nl, 3);
            if (probe_table(t, syn, right, nr, 1, 2, 5) != 255) return 0;
            if (check_zero_on_set(syn, right, nr, 3) != 255) return 0;
            fill_table(t, syn, right, nr, 3);
            if (probe_table(t, syn, left, nl, 1, 2, 5) != 255) return 0;
        }
        for (int b = 0; b < 4; b++) {
            nl = 0;
            for (int o = 0; o < 4; o++) {
                if (o == b) continue;
                for (int i = 0; i < qn[o]; i++) left[nl++] = q[o][i];
            }
            fill_table(t, syn, left, nl, 1);
            if (probe_table(t, syn, q[b], qn[b], 4, 5, 5) != 255) return 0;
        }
        return 1;
    } else {
        int pairs[3][4] = {{0,1,2,3}, {0,2,1,3}, {0,3,1,2}};
        for (int p = 0; p < 3; p++) {
            nl = 0; nr = 0;
            for (int i = 0; i < qn[pairs[p][0]]; i++) left[nl++] = q[pairs[p][0]][i];
            for (int i = 0; i < qn[pairs[p][1]]; i++) left[nl++] = q[pairs[p][1]][i];
            for (int i = 0; i < qn[pairs[p][2]]; i++) right[nr++] = q[pairs[p][2]][i];
            for (int i = 0; i < qn[pairs[p][3]]; i++) right[nr++] = q[pairs[p][3]][i];
            if (check_zero_on_set(syn, left, nl, 2) != 255) return 0;
            fill_table(t, syn, left, nl, 2);
            if (probe_table(t, syn, right, nr, 1, 2, 4) != 255) return 0;
        }
        for (int b = 0; b < 4; b++) {
            nl = 0;
            for (int o = 0; o < 4; o++) {
                if (o == b) continue;
                for (int i = 0; i < qn[o]; i++) left[nl++] = q[o][i];
            }
            fill_table(t, syn, left, nl, 1);
            if (probe_table(t, syn, q[b], qn[b], 3, 4, 4) != 255) return 0;
        }
        return 1;
    }
}

typedef struct {
    int kind;     /* 0 = self-conjugate, 1 = conjugate pair */
    int has_gen2; /* 0 = only gen1, 1 = also gen2 on this factor */
    int deg, qsize;
    /* kind == 0: */
    int n_norms, one_norm;
    int *norms;
    int *log_tab; /* for F arithmetic when has_gen2==1 */
    int *exp_tab;
    int *conj_tab; /* x -> x^\dagger in F */
    uint8_t (*lifted)[MAX_M];
    int norm_xor[64][64];
    int bucket_len[64];
    int bucket[64][64];
    /* kind == 1: */
    int one_elem;
    int *conj_to_i;
    uint8_t (*lifted_i)[MAX_M];
    uint8_t (*lifted_j)[MAX_M];
} FactorTab;

static int N_Q, M_Q, S2_Q, ELL_Q, LAM_Q, TARGET_D, N_FACT;
static FactorTab FT[16];

static volatile int FOUND = 0;
static pthread_mutex_t OUT_MTX = PTHREAD_MUTEX_INITIALIZER;
static uint8_t WIN_GEN1[MAX_ELL][MAX_M];
static uint8_t WIN_GEN2[MAX_ELL][MAX_M];
static long long MAX_TRIALS = 50000;

static inline int f_mul(const FactorTab *ft, int a, int b) {
    if (a == 0 || b == 0) return 0;
    return ft->exp_tab[ft->log_tab[a] + ft->log_tab[b]];
}

static void add_gen_to_syndromes(const uint8_t gen[MAX_ELL][MAX_M], int nshifts, int bit_offset, uint64_t syn[MAX_N][3]) {
    int m = M_Q, ell = ELL_Q, lam = LAM_Q;
    uint8_t cur[MAX_ELL][MAX_M];
    memcpy(cur, gen, sizeof(cur));
    for (int r = 0; r < nshifts; r++) {
        uint64_t bit0 = 1ULL << (bit_offset + 2 * r);
        uint64_t bit1 = 1ULL << (bit_offset + 2 * r + 1);
        for (int b = 0; b < ell; b++) {
            for (int j = 0; j < m; j++) {
                int q = b * m + j;
                uint8_t v0 = cur[b][j];
                if (v0) {
                    if (v0 & 2) syn[q][0] |= bit0;
                    if (v0 & 1) syn[q][1] |= bit0;
                }
                uint8_t v1 = GF4_MUL[2][v0];
                if (v1) {
                    if (v1 & 2) syn[q][0] |= bit1;
                    if (v1 & 1) syn[q][1] |= bit1;
                }
            }
        }
        for (int b = 0; b < ell; b++) {
            uint8_t last = cur[b][m - 1];
            for (int j = m - 1; j > 0; j--) cur[b][j] = cur[b][j - 1];
            cur[b][0] = GF4_MUL[lam][last];
        }
    }
}

static int check_hermitian_pair(const uint8_t g1[MAX_ELL][MAX_M], const uint8_t g2[MAX_ELL][MAX_M]) {
    int m = M_Q, ell = ELL_Q, lam = LAM_Q;
    int inv_lam = GF4_INV[lam];
    uint8_t acc[MAX_M];
    memset(acc, 0, sizeof(acc));
    for (int b = 0; b < ell; b++) {
        uint8_t adj[MAX_M];
        memset(adj, 0, sizeof(adj));
        adj[0] = GF4_CONJ[g2[b][0]];
        for (int i = 1; i < m; i++) {
            if (g2[b][i]) adj[m - i] = GF4_MUL[GF4_CONJ[g2[b][i]]][inv_lam];
        }
        for (int i = 0; i < m; i++) {
            if (!g1[b][i]) continue;
            for (int j = 0; j < m; j++) {
                if (!adj[j]) continue;
                uint8_t p = GF4_MUL[g1[b][i]][adj[j]];
                int idx = i + j;
                if (idx >= m) { idx -= m; p = GF4_MUL[p][lam]; }
                acc[idx] ^= p;
            }
        }
    }
    for (int i = 0; i < m; i++) if (acc[i] != 0) return 0;
    return 1;
}

typedef struct {
    int tid;
    uint64_t seed;
    long long my_trials;
} ThreadArg;

static void *worker(void *arg) {
    ThreadArg *ta = (ThreadArg *)arg;
    uint64_t rng = ta->seed;
    SynTable tab;
    st_init(&tab, 1U << 21);

    uint8_t gen1[MAX_ELL][MAX_M];
    uint8_t gen2[MAX_ELL][MAX_M];
    uint64_t syn[MAX_N][3];
    int m = M_Q, ell = ELL_Q;
    long long per_thread = MAX_TRIALS / 8 + 1;

    for (long long tr = 0; tr < per_thread && !FOUND; tr++) {
        memset(gen1, 0, sizeof(gen1));
        memset(gen2, 0, sizeof(gen2));
        gen1[0][0] = 1;

        int sample_ok = 1;
        for (int f = 0; f < N_FACT; f++) {
            FactorTab *ft = &FT[f];
            if (ft->kind == 0) {
                int u[MAX_ELL];
                u[0] = 1;
                int acc_norm = ft->one_norm;
                for (int b = 1; b < ell - 1; b++) {
                    int elem = (int)(rng_next(&rng) % (uint64_t)ft->qsize);
                    u[b] = elem;
                    acc_norm = ft->norm_xor[acc_norm][ft->norms[elem]];
                    for (int j = 0; j < m; j++) gen1[b][j] ^= ft->lifted[elem][j];
                }
                int blen = ft->bucket_len[acc_norm];
                int ulast = ft->bucket[acc_norm][rng_next(&rng) % (uint64_t)blen];
                u[ell - 1] = ulast;
                for (int j = 0; j < m; j++) gen1[ell - 1][j] ^= ft->lifted[ulast][j];

                if (ft->has_gen2) {
                    /* Sample v in F^ell linearly independent of u with u.v^dag = 0 and v.v^dag = 0.
                     * Since u[0]=1, v[0] = sum_{b=1..ell-1} u[b]^dag * v[b]. */
                    int v[MAX_ELL];
                    int found_v = 0;
                    for (int tries = 0; tries < 256; tries++) {
                        int v0 = 0;
                        int vnorm = 0;
                        int any_nz = 0;
                        for (int b = 1; b < ell; b++) {
                            int vb = (int)(rng_next(&rng) % (uint64_t)ft->qsize);
                            v[b] = vb;
                            if (vb) any_nz = 1;
                            v0 ^= f_mul(ft, ft->conj_tab[u[b]], vb);
                            vnorm = ft->norm_xor[vnorm][ft->norms[vb]];
                        }
                        if (!any_nz) continue;
                        v[0] = v0;
                        if (ft->norm_xor[vnorm][ft->norms[v0]] == 0) {
                            /* Check v not scalar multiple of u */
                            int mult = 1;
                            for (int b = 1; b < ell; b++) {
                                if (v[b] != f_mul(ft, v[0], u[b])) { mult = 0; break; }
                            }
                            if (!mult) {
                                found_v = 1;
                                break;
                            }
                        }
                    }
                    if (!found_v) { sample_ok = 0; break; }
                    for (int b = 0; b < ell; b++) {
                        for (int j = 0; j < m; j++) gen2[b][j] ^= ft->lifted[v[b]][j];
                    }
                }
            } else {
                int qm1 = ft->qsize - 1;
                int acc = ft->one_elem;
                for (int b = 1; b < ell - 1; b++) {
                    int ei = (int)(rng_next(&rng) % (uint64_t)ft->qsize);
                    int ej = (int)(rng_next(&rng) % (uint64_t)ft->qsize);
                    for (int j = 0; j < m; j++) {
                        gen1[b][j] ^= ft->lifted_i[ei][j] ^ ft->lifted_j[ej][j];
                    }
                    int cj = ft->conj_to_i[ej];
                    if (ei != 0 && cj != 0) {
                        acc ^= ft->exp_tab[ft->log_tab[ei] + ft->log_tab[cj]];
                    }
                }
                int ej_last = 1 + (int)(rng_next(&rng) % (uint64_t)qm1);
                int cj_last = ft->conj_to_i[ej_last];
                int ei_last = 0;
                if (acc != 0) {
                    int diff = ft->log_tab[acc] - ft->log_tab[cj_last];
                    if (diff < 0) diff += qm1;
                    ei_last = ft->exp_tab[diff];
                }
                for (int j = 0; j < m; j++) {
                    gen1[ell - 1][j] ^= ft->lifted_i[ei_last][j] ^ ft->lifted_j[ej_last][j];
                }
            }
        }
        if (!sample_ok) continue;

        memset(syn, 0, sizeof(uint64_t) * MAX_N * 3);
        add_gen_to_syndromes(gen1, m, 0, syn);
        if (S2_Q > 0) {
            add_gen_to_syndromes(gen2, S2_Q, 2 * m, syn);
        }
        for (int q = 0; q < N_Q; q++) syn[q][2] = syn[q][0] ^ syn[q][1];

        if (verify_pure_distance_exact(syn, N_Q, TARGET_D, &tab)) {
            int ok_h = check_hermitian_pair(gen1, gen1);
            if (S2_Q > 0) {
                ok_h = ok_h && check_hermitian_pair(gen2, gen2) && check_hermitian_pair(gen1, gen2);
            }
            if (ok_h) {
                pthread_mutex_lock(&OUT_MTX);
                if (!FOUND) {
                    FOUND = 1;
                    memcpy(WIN_GEN1, gen1, sizeof(gen1));
                    memcpy(WIN_GEN2, gen2, sizeof(gen2));
                }
                pthread_mutex_unlock(&OUT_MTX);
                ta->my_trials = tr + 1;
                break;
            }
        }
        ta->my_trials = tr + 1;
    }

    st_free(&tab);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    FILE *fp = fopen(argv[1], "r");
    if (!fp) { perror("fopen"); return 1; }
    if (fscanf(fp, "%d %d %d %d %d %d %d", &N_Q, &M_Q, &S2_Q, &ELL_Q, &LAM_Q, &TARGET_D, &N_FACT) != 7) return 1;
    for (int f = 0; f < N_FACT; f++) {
        FactorTab *ft = &FT[f];
        if (fscanf(fp, "%d %d %d %d", &ft->kind, &ft->has_gen2, &ft->deg, &ft->qsize) != 4) return 1;
        int qsize = ft->qsize;
        int qm1 = qsize - 1;
        if (ft->kind == 0) {
            if (fscanf(fp, "%d %d", &ft->n_norms, &ft->one_norm) != 2) return 1;
            ft->norms = (int *)malloc((size_t)qsize * sizeof(int));
            ft->lifted = (uint8_t (*)[MAX_M])malloc((size_t)qsize * MAX_M);
            for (int e = 0; e < qsize; e++) {
                if (fscanf(fp, "%d", &ft->norms[e]) != 1) return 1;
                for (int j = 0; j < M_Q; j++) {
                    int v; if (fscanf(fp, "%d", &v) != 1) return 1;
                    ft->lifted[e][j] = (uint8_t)v;
                }
            }
            for (int a = 0; a < ft->n_norms; a++)
                for (int b = 0; b < ft->n_norms; b++)
                    if (fscanf(fp, "%d", &ft->norm_xor[a][b]) != 1) return 1;
            for (int a = 0; a < ft->n_norms; a++) {
                if (fscanf(fp, "%d", &ft->bucket_len[a]) != 1) return 1;
                for (int k = 0; k < ft->bucket_len[a]; k++)
                    if (fscanf(fp, "%d", &ft->bucket[a][k]) != 1) return 1;
            }
            if (ft->has_gen2) {
                ft->log_tab = (int *)malloc((size_t)qsize * sizeof(int));
                ft->exp_tab = (int *)malloc((size_t)(2 * qm1) * sizeof(int));
                ft->conj_tab = (int *)malloc((size_t)qsize * sizeof(int));
                for (int e = 0; e < qsize; e++) if (fscanf(fp, "%d", &ft->log_tab[e]) != 1) return 1;
                for (int e = 0; e < 2 * qm1; e++) if (fscanf(fp, "%d", &ft->exp_tab[e]) != 1) return 1;
                for (int e = 0; e < qsize; e++) if (fscanf(fp, "%d", &ft->conj_tab[e]) != 1) return 1;
            }
        } else {
            if (fscanf(fp, "%d", &ft->one_elem) != 1) return 1;
            ft->log_tab = (int *)malloc((size_t)qsize * sizeof(int));
            ft->exp_tab = (int *)malloc((size_t)(2 * qm1) * sizeof(int));
            ft->conj_to_i = (int *)malloc((size_t)qsize * sizeof(int));
            ft->lifted_i = (uint8_t (*)[MAX_M])malloc((size_t)qsize * MAX_M);
            ft->lifted_j = (uint8_t (*)[MAX_M])malloc((size_t)qsize * MAX_M);
            for (int e = 0; e < qsize; e++) if (fscanf(fp, "%d", &ft->log_tab[e]) != 1) return 1;
            for (int e = 0; e < 2 * qm1; e++) if (fscanf(fp, "%d", &ft->exp_tab[e]) != 1) return 1;
            for (int e = 0; e < qsize; e++) if (fscanf(fp, "%d", &ft->conj_to_i[e]) != 1) return 1;
            for (int e = 0; e < qsize; e++)
                for (int j = 0; j < M_Q; j++) {
                    int v; if (fscanf(fp, "%d", &v) != 1) return 1;
                    ft->lifted_i[e][j] = (uint8_t)v;
                }
            for (int e = 0; e < qsize; e++)
                for (int j = 0; j < M_Q; j++) {
                    int v; if (fscanf(fp, "%d", &v) != 1) return 1;
                    ft->lifted_j[e][j] = (uint8_t)v;
                }
        }
    }
    fclose(fp);

    if (argc >= 3) MAX_TRIALS = atoll(argv[2]);
    uint64_t base_seed = (argc >= 4) ? strtoull(argv[3], NULL, 10) : 0xdeadbeefcafebabeULL;

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    pthread_t th[8];
    ThreadArg args[8];
    for (int i = 0; i < 8; i++) {
        args[i].tid = i;
        args[i].seed = base_seed ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(i + 1));
        args[i].my_trials = 0;
        pthread_create(&th[i], NULL, worker, &args[i]);
    }
    long long tot = 0;
    for (int i = 0; i < 8; i++) { pthread_join(th[i], NULL); tot += args[i].my_trials; }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);

    int k_dim = N_Q - 2 * (M_Q + S2_Q);
    if (FOUND) {
        printf("FOUND [[%d, %d, >=%d]] in %lld trials (%.3f s)\n", N_Q, k_dim, TARGET_D, tot, elapsed);
        for (int b = 0; b < ELL_Q; b++) {
            printf("GEN1 %d:", b);
            for (int j = 0; j < M_Q; j++) printf(" %d", WIN_GEN1[b][j]);
            printf("\n");
        }
        if (S2_Q > 0) {
            for (int b = 0; b < ELL_Q; b++) {
                printf("GEN2 %d:", b);
                for (int j = 0; j < M_Q; j++) printf(" %d", WIN_GEN2[b][j]);
                printf("\n");
            }
        }
    } else {
        printf("NOT_FOUND [[%d, %d, >=%d]] after %lld trials (%.3f s)\n", N_Q, k_dim, TARGET_D, tot, elapsed);
    }
    return FOUND ? 0 : 2;
}
