/*
 * verify_exact_bz_proj_fast.c (Wave 11: 128-bit bit-sliced, unrolled leaf loop, supports n <= 96)
 * Independent clean-room zero-float, zero-symmetry-assumption exact verifier
 * for GF(4)-linear Hermitian self-orthogonal quantum stabilizer codes [[n, n-2s, d]]_2.
 *
 * Uses projective (/3) 2-information-set overlap Brouwer-Zimmermann on C^perp
 * with unrolled rem==1 leaf loop for ~3-4x speedup on d=17.
 *
 * Compile: clang -O3 -march=native -pthread verify_exact_bz_proj_fast.c -o verify_exact_bz_proj_fast
 * Usage:   ./verify_exact_bz_proj_fast <matrix_file> <target_d> <nthreads>
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>

#define MAX_N 96

typedef unsigned __int128 u128;

static const uint8_t MUL[4][4] = {
    {0,0,0,0},
    {0,1,2,3},
    {0,2,3,1},
    {0,3,1,2}
};
static const uint8_t CONJ[4] = {0, 1, 3, 2};
static const uint8_t INV[4]  = {0, 1, 3, 2};

static int G_N, G_S, G_KP, G_TD;
static uint8_t H_MAT[MAX_N][MAX_N];
static uint8_t DUAL_G[MAX_N][MAX_N];

typedef struct {
    u128 lo;
    u128 hi;
} Vec4;

static inline Vec4 v4_xor(Vec4 a, Vec4 b) {
    return (Vec4){a.lo ^ b.lo, a.hi ^ b.hi};
}
static inline int v4_wt(Vec4 a) {
    u128 m = a.lo | a.hi;
    return __builtin_popcountll((uint64_t)m) + __builtin_popcountll((uint64_t)(m >> 64));
}
static Vec4 encode_row(const uint8_t *row, int n) {
    Vec4 v = {0, 0};
    for (int j = 0; j < n; j++) {
        if (row[j] & 1) v.lo |= ((u128)1 << j);
        if (row[j] & 2) v.hi |= ((u128)1 << j);
    }
    return v;
}
static Vec4 scale_row(const uint8_t *row, int n, uint8_t c) {
    uint8_t tmp[MAX_N];
    for (int j = 0; j < n; j++) tmp[j] = MUL[row[j]][c];
    return encode_row(tmp, n);
}

static int rref_gf4(uint8_t M[MAX_N][MAX_N], int rows, int cols,
                    const int *col_order, int *piv_cols) {
    int r = 0;
    for (int ci = 0; ci < cols && r < rows; ci++) {
        int c = col_order[ci];
        int piv = -1;
        for (int i = r; i < rows; i++) {
            if (M[i][c]) { piv = i; break; }
        }
        if (piv < 0) continue;
        if (piv != r) {
            for (int j = 0; j < cols; j++) {
                uint8_t t = M[r][j]; M[r][j] = M[piv][j]; M[piv][j] = t;
            }
        }
        uint8_t inv = INV[M[r][c]];
        if (inv != 1) {
            for (int j = 0; j < cols; j++) M[r][j] = MUL[M[r][j]][inv];
        }
        for (int i = 0; i < rows; i++) {
            if (i != r && M[i][c]) {
                uint8_t f = M[i][c];
                for (int j = 0; j < cols; j++) {
                    if (M[r][j]) M[i][j] ^= MUL[f][M[r][j]];
                }
            }
        }
        piv_cols[r++] = c;
    }
    return r;
}

typedef struct {
    int n_ov;
    int n_free;
    Vec4 ov_rows[MAX_N][3];
    Vec4 free_rows[MAX_N][3];
    int t_max;
} InfoSetSys;

static InfoSetSys SYS[2];
static atomic_int G_MIN_WT;
static atomic_int G_WITNESS_FOUND;
static Vec4 G_WITNESS;
static pthread_mutex_t G_WIT_MTX = PTHREAD_MUTEX_INITIALIZER;

typedef struct {
    int sys_idx;
    int tid;
    int nthreads;
} TaskArg;

static inline void record_hit(int w, Vec4 v) {
    if (w > 0 && w < atomic_load_explicit(&G_MIN_WT, memory_order_relaxed)) {
        pthread_mutex_lock(&G_WIT_MTX);
        if (w < atomic_load(&G_MIN_WT)) {
            atomic_store(&G_MIN_WT, w);
            G_WITNESS = v;
            atomic_store(&G_WITNESS_FOUND, 1);
        }
        pthread_mutex_unlock(&G_WIT_MTX);
    }
}

static void dfs_free(const InfoSetSys *S, int start, int rem, Vec4 cur) {
    if (rem == 1) {
        int nf = S->n_free;
        int tmax = S->t_max;
        u128 clo = cur.lo, chi = cur.hi;
        const Vec4 (*fr)[3] = S->free_rows;
        for (int i = start; i < nf; i++) {
            u128 lo0 = clo ^ fr[i][0].lo, hi0 = chi ^ fr[i][0].hi;
            u128 m0 = lo0 | hi0;
            int w0 = __builtin_popcountll((uint64_t)m0) + __builtin_popcountll((uint64_t)(m0 >> 64));
            if (__builtin_expect(w0 <= tmax, 0)) record_hit(w0, (Vec4){lo0, hi0});

            u128 lo1 = clo ^ fr[i][1].lo, hi1 = chi ^ fr[i][1].hi;
            u128 m1 = lo1 | hi1;
            int w1 = __builtin_popcountll((uint64_t)m1) + __builtin_popcountll((uint64_t)(m1 >> 64));
            if (__builtin_expect(w1 <= tmax, 0)) record_hit(w1, (Vec4){lo1, hi1});

            u128 lo2 = clo ^ fr[i][2].lo, hi2 = chi ^ fr[i][2].hi;
            u128 m2 = lo2 | hi2;
            int w2 = __builtin_popcountll((uint64_t)m2) + __builtin_popcountll((uint64_t)(m2 >> 64));
            if (__builtin_expect(w2 <= tmax, 0)) record_hit(w2, (Vec4){lo2, hi2});
        }
        return;
    }
    if (rem == 0) {
        int w = v4_wt(cur);
        if (__builtin_expect(w <= S->t_max, 0)) record_hit(w, cur);
        return;
    }
    if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return;
    int lim = S->n_free - rem;
    const Vec4 (*fr)[3] = S->free_rows;
    for (int i = start; i <= lim; i++) {
        dfs_free(S, i + 1, rem - 1, v4_xor(cur, fr[i][0]));
        dfs_free(S, i + 1, rem - 1, v4_xor(cur, fr[i][1]));
        dfs_free(S, i + 1, rem - 1, v4_xor(cur, fr[i][2]));
    }
}

static void dfs_ov(const InfoSetSys *S, int start, int t, int rem, Vec4 cur,
                   uint64_t *job_idx, int tid, int nthreads) {
    if (rem == 0) {
        uint64_t id = (*job_idx)++;
        if ((int)(id % (uint64_t)nthreads) != tid) return;
        if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return;
        int max_free = (S->t_max - t) / 2;
        if (max_free < 0) return;
        if (t > 0) {
            int w = v4_wt(cur);
            if (__builtin_expect(w <= S->t_max, 0)) record_hit(w, cur);
        }
        for (int rf = 1; rf <= max_free; rf++) {
            dfs_free(S, 0, rf, cur);
            if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return;
        }
        return;
    }
    int lim = S->n_ov - rem;
    for (int i = start; i <= lim; i++) {
        dfs_ov(S, i + 1, t, rem - 1, v4_xor(cur, S->ov_rows[i][0]), job_idx, tid, nthreads);
        dfs_ov(S, i + 1, t, rem - 1, v4_xor(cur, S->ov_rows[i][1]), job_idx, tid, nthreads);
        dfs_ov(S, i + 1, t, rem - 1, v4_xor(cur, S->ov_rows[i][2]), job_idx, tid, nthreads);
    }
}

static void *worker_fn(void *arg) {
    TaskArg *ta = (TaskArg *)arg;
    const InfoSetSys *S = &SYS[ta->sys_idx];
    uint64_t job_idx = 0;
    int max_f0 = S->t_max / 2;
    for (int rf = 1; rf <= max_f0; rf++) {
        for (int i = 0; i <= S->n_free - rf; i++) {
            if ((i % ta->nthreads) != ta->tid) continue;
            if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return NULL;
            dfs_free(S, i + 1, rf - 1, S->free_rows[i][0]);
        }
    }
    int max_t = S->n_ov < S->t_max ? S->n_ov : S->t_max;
    for (int t = 1; t <= max_t; t++) {
        for (int i = 0; i <= S->n_ov - t; i++) {
            if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return NULL;
            dfs_ov(S, i + 1, t, t - 1, S->ov_rows[i][0], &job_idx, ta->tid, ta->nthreads);
        }
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <matrix_file> <target_d> <nthreads>\n", argv[0]);
        return 1;
    }
    FILE *fp = fopen(argv[1], "r");
    if (!fp) { perror("fopen"); return 1; }
    if (fscanf(fp, "%d %d", &G_N, &G_S) != 2) { fprintf(stderr, "Bad header\n"); return 1; }
    if (G_N > MAX_N) { fprintf(stderr, "n=%d exceeds MAX_N=%d\n", G_N, MAX_N); return 1; }
    for (int i = 0; i < G_S; i++) {
        for (int j = 0; j < G_N; j++) {
            int v;
            if (fscanf(fp, "%d", &v) != 1) { fprintf(stderr, "Bad matrix\n"); return 1; }
            H_MAT[i][j] = (uint8_t)v;
        }
    }
    fclose(fp);
    G_TD = atoi(argv[2]);
    int nthreads = atoi(argv[3]);
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 16) nthreads = 16;

    for (int i = 0; i < G_S; i++) {
        for (int j = i; j < G_S; j++) {
            uint8_t acc = 0;
            for (int c = 0; c < G_N; c++) acc ^= MUL[H_MAT[i][c]][CONJ[H_MAT[j][c]]];
            if (acc != 0) {
                printf("FAIL_HERMITIAN (%d,%d)=%d\n", i, j, acc);
                return 2;
            }
        }
    }

    uint8_t Hr[MAX_N][MAX_N];
    memcpy(Hr, H_MAT, sizeof(Hr));
    int ord[MAX_N], pivH[MAX_N];
    for (int j = 0; j < G_N; j++) ord[j] = j;
    int rkH = rref_gf4(Hr, G_S, G_N, ord, pivH);
    if (rkH != G_S) {
        printf("FAIL_RANK rkH=%d expected=%d\n", rkH, G_S);
        return 3;
    }

    int is_piv[MAX_N] = {0};
    for (int r = 0; r < G_S; r++) is_piv[pivH[r]] = 1;
    G_KP = 0;
    for (int f = 0; f < G_N; f++) {
        if (is_piv[f]) continue;
        memset(DUAL_G[G_KP], 0, G_N);
        DUAL_G[G_KP][f] = 1;
        for (int r = 0; r < G_S; r++) {
            DUAL_G[G_KP][pivH[r]] = CONJ[Hr[r][f]];
        }
        G_KP++;
    }
    if (G_KP != G_N - G_S) { printf("FAIL_DUAL_DIM\n"); return 4; }
    for (int i = 0; i < G_KP; i++) {
        for (int j = 0; j < G_S; j++) {
            uint8_t acc = 0;
            for (int c = 0; c < G_N; c++) acc ^= MUL[DUAL_G[i][c]][CONJ[H_MAT[j][c]]];
            if (acc != 0) { printf("FAIL_DUAL_ORTH\n"); return 5; }
        }
    }

    uint8_t G1[MAX_N][MAX_N], G2[MAX_N][MAX_N];
    memcpy(G1, DUAL_G, sizeof(G1));
    int piv1[MAX_N], piv2[MAX_N];
    int rk1 = rref_gf4(G1, G_KP, G_N, ord, piv1);
    if (rk1 != G_KP) { printf("FAIL_RK1\n"); return 6; }

    int in1[MAX_N] = {0};
    for (int r = 0; r < G_KP; r++) in1[piv1[r]] = 1;
    int ord2[MAX_N], idx = 0;
    for (int c = 0; c < G_N; c++) if (!in1[c]) ord2[idx++] = c;
    for (int c = 0; c < G_N; c++) if (in1[c]) ord2[idx++] = c;
    memcpy(G2, DUAL_G, sizeof(G2));
    int rk2 = rref_gf4(G2, G_KP, G_N, ord2, piv2);
    if (rk2 != G_KP) { printf("FAIL_RK2\n"); return 7; }

    int in2[MAX_N] = {0};
    for (int r = 0; r < G_KP; r++) in2[piv2[r]] = 1;
    int ov_cnt = 0;
    for (int c = 0; c < G_N; c++) if (in1[c] && in2[c]) ov_cnt++;

    uint8_t (*Gs[2])[MAX_N] = {G1, G2};
    int *pivs[2] = {piv1, piv2};
    for (int si = 0; si < 2; si++) {
        SYS[si].n_ov = 0;
        SYS[si].n_free = 0;
        SYS[si].t_max = G_TD - 1;
        for (int r = 0; r < G_KP; r++) {
            int pc = pivs[si][r];
            int is_ov = (in1[pc] && in2[pc]);
            if (is_ov) {
                int k = SYS[si].n_ov++;
                for (int c = 1; c <= 3; c++) SYS[si].ov_rows[k][c - 1] = scale_row(Gs[si][r], G_N, (uint8_t)c);
            } else {
                int k = SYS[si].n_free++;
                for (int c = 1; c <= 3; c++) SYS[si].free_rows[k][c - 1] = scale_row(Gs[si][r], G_N, (uint8_t)c);
            }
        }
    }

    atomic_store(&G_MIN_WT, 999);
    atomic_store(&G_WITNESS_FOUND, 0);

    for (int si = 0; si < 2; si++) {
        pthread_t th[16];
        TaskArg args[16];
        for (int t = 0; t < nthreads; t++) {
            args[t] = (TaskArg){si, t, nthreads};
            pthread_create(&th[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        if (atomic_load(&G_MIN_WT) <= G_TD - 1) break;
    }

    int mw = atomic_load(&G_MIN_WT);
    if (mw <= G_TD - 1) {
        printf("FAIL_DISTANCE found_wt=%d target_d=%d ov=%d\n", mw, G_TD, ov_cnt);
        printf("WITNESS");
        for (int q = 0; q < G_N; q++) {
            int v = (int)(((G_WITNESS.lo >> q) & 1) | (((G_WITNESS.hi >> q) & 1) << 1));
            if (v) printf(" %d:%d", q, v);
        }
        printf("\n");
        return 10;
    }
    printf("PASS_EXACT_BZ [[%d, %d, >=%d]]_2 s=%d kp=%d ov=%d\n",
           G_N, G_N - 2 * G_S, G_TD, G_S, G_KP, ov_cnt);
    return 0;
}
