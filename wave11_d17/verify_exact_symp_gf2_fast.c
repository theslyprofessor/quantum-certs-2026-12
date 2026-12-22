/*
 * verify_exact_symp_gf2_fast.c (Wave 11: 128-bit bit-sliced, unrolled leaf loop, supports n <= 96)
 * Independent clean-room zero-float exact minimum-distance verifier operating
 * strictly on the binary symplectic check matrix (H_X, H_Z) over GF(2)^{2n}
 * (NO GF(4) arithmetic, NO symmetry assumptions, NO floating point).
 *
 * Uses reverse-qubit-ordered 2-information-set qubit-pair Brouwer-Zimmermann
 * on the GF(2) symplectic dual C_symp^perp = ker([H_Z | H_X]).
 *
 * Compile: clang -O3 -march=native -pthread verify_exact_symp_gf2_fast.c -o verify_exact_symp_gf2_fast
 * Usage:   ./verify_exact_symp_gf2_fast <symp_file> <target_d> <nthreads>
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>

#define MAX_N 96
#define MAX_COLS 192

typedef unsigned __int128 u128;

typedef struct {
    u128 x;
    u128 z;
} Pauli;

static inline Pauli p_xor(Pauli a, Pauli b) {
    return (Pauli){a.x ^ b.x, a.z ^ b.z};
}
static inline int p_wt(Pauli a) {
    u128 m = a.x | a.z;
    return __builtin_popcountll((uint64_t)m) + __builtin_popcountll((uint64_t)(m >> 64));
}

static int G_N, G_R, G_K, G_DUAL_DIM, G_TD;
static uint8_t HX[MAX_COLS][MAX_N];
static uint8_t HZ[MAX_COLS][MAX_N];
static uint8_t DUAL_G[MAX_COLS][MAX_COLS];

static Pauli row_to_pauli(const uint8_t *row, int n) {
    Pauli p = {0, 0};
    for (int q = 0; q < n; q++) {
        if (row[2 * q])     p.x |= ((u128)1 << q);
        if (row[2 * q + 1]) p.z |= ((u128)1 << q);
    }
    return p;
}

static int rref_gf2(uint8_t M[MAX_COLS][MAX_COLS], int rows, int cols,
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
        for (int i = 0; i < rows; i++) {
            if (i != r && M[i][c]) {
                for (int j = 0; j < cols; j++) M[i][j] ^= M[r][j];
            }
        }
        piv_cols[r++] = c;
    }
    return r;
}

typedef struct {
    int n_ov;
    int n_free;
    Pauli ov_rows[MAX_N][3];
    Pauli free_rows[MAX_N][3];
    int t_max;
} SympSys;

static SympSys SYS[2];
static atomic_int G_MIN_WT;
static atomic_int G_WITNESS_FOUND;
static Pauli G_WITNESS;
static pthread_mutex_t G_WIT_MTX = PTHREAD_MUTEX_INITIALIZER;

typedef struct {
    int sys_idx;
    int tid;
    int nthreads;
} TaskArg;

static inline void record_hit(int w, Pauli p) {
    if (w > 0 && w < atomic_load_explicit(&G_MIN_WT, memory_order_relaxed)) {
        pthread_mutex_lock(&G_WIT_MTX);
        if (w < atomic_load(&G_MIN_WT)) {
            atomic_store(&G_MIN_WT, w);
            G_WITNESS = p;
            atomic_store(&G_WITNESS_FOUND, 1);
        }
        pthread_mutex_unlock(&G_WIT_MTX);
    }
}

static void dfs_free(const SympSys *S, int start, int rem, Pauli cur) {
    if (rem == 1) {
        int nf = S->n_free;
        int tmax = S->t_max;
        u128 cx = cur.x, cz = cur.z;
        const Pauli (*fr)[3] = S->free_rows;
        for (int i = start; i < nf; i++) {
            u128 x0 = cx ^ fr[i][0].x, z0 = cz ^ fr[i][0].z;
            u128 m0 = x0 | z0;
            int w0 = __builtin_popcountll((uint64_t)m0) + __builtin_popcountll((uint64_t)(m0 >> 64));
            if (__builtin_expect(w0 <= tmax, 0)) record_hit(w0, (Pauli){x0, z0});

            u128 x1 = cx ^ fr[i][1].x, z1 = cz ^ fr[i][1].z;
            u128 m1 = x1 | z1;
            int w1 = __builtin_popcountll((uint64_t)m1) + __builtin_popcountll((uint64_t)(m1 >> 64));
            if (__builtin_expect(w1 <= tmax, 0)) record_hit(w1, (Pauli){x1, z1});

            u128 x2 = cx ^ fr[i][2].x, z2 = cz ^ fr[i][2].z;
            u128 m2 = x2 | z2;
            int w2 = __builtin_popcountll((uint64_t)m2) + __builtin_popcountll((uint64_t)(m2 >> 64));
            if (__builtin_expect(w2 <= tmax, 0)) record_hit(w2, (Pauli){x2, z2});
        }
        return;
    }
    if (rem == 0) {
        int w = p_wt(cur);
        if (__builtin_expect(w <= S->t_max, 0)) record_hit(w, cur);
        return;
    }
    if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return;
    int lim = S->n_free - rem;
    const Pauli (*fr)[3] = S->free_rows;
    for (int i = start; i <= lim; i++) {
        dfs_free(S, i + 1, rem - 1, p_xor(cur, fr[i][0]));
        dfs_free(S, i + 1, rem - 1, p_xor(cur, fr[i][1]));
        dfs_free(S, i + 1, rem - 1, p_xor(cur, fr[i][2]));
    }
}

static void dfs_ov(const SympSys *S, int start, int t, int rem, Pauli cur,
                   uint64_t *job_idx, int tid, int nthreads) {
    if (rem == 0) {
        uint64_t id = (*job_idx)++;
        if ((int)(id % (uint64_t)nthreads) != tid) return;
        if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return;
        int max_free = (S->t_max - t) / 2;
        if (max_free < 0) return;
        if (t > 0) {
            int w = p_wt(cur);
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
        dfs_ov(S, i + 1, t, rem - 1, p_xor(cur, S->ov_rows[i][0]), job_idx, tid, nthreads);
        dfs_ov(S, i + 1, t, rem - 1, p_xor(cur, S->ov_rows[i][1]), job_idx, tid, nthreads);
        dfs_ov(S, i + 1, t, rem - 1, p_xor(cur, S->ov_rows[i][2]), job_idx, tid, nthreads);
    }
}

static void *worker_fn(void *arg) {
    TaskArg *ta = (TaskArg *)arg;
    const SympSys *S = &SYS[ta->sys_idx];
    uint64_t job_idx = 0;
    int max_f0 = S->t_max / 2;
    for (int rf = 1; rf <= max_f0; rf++) {
        for (int i = 0; i <= S->n_free - rf; i++) {
            if ((i % ta->nthreads) != ta->tid) continue;
            if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return NULL;
            for (int c = 0; c < 3; c++) {
                dfs_free(S, i + 1, rf - 1, S->free_rows[i][c]);
            }
        }
    }
    int max_t = S->n_ov < S->t_max ? S->n_ov : S->t_max;
    for (int t = 1; t <= max_t; t++) {
        if (atomic_load_explicit(&G_WITNESS_FOUND, memory_order_relaxed)) return NULL;
        Pauli zero = {0, 0};
        dfs_ov(S, 0, t, t, zero, &job_idx, ta->tid, ta->nthreads);
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <symp_file> <target_d> <nthreads>\n", argv[0]);
        return 1;
    }
    FILE *fp = fopen(argv[1], "r");
    if (!fp) { perror("fopen"); return 1; }
    if (fscanf(fp, "%d %d", &G_N, &G_R) != 2) { fprintf(stderr, "Bad header\n"); return 1; }
    if (G_N > MAX_N) { fprintf(stderr, "n=%d exceeds MAX_N=%d\n", G_N, MAX_N); return 1; }
    for (int i = 0; i < G_R; i++) {
        for (int j = 0; j < G_N; j++) {
            int v; if (fscanf(fp, "%d", &v) != 1) return 1;
            HX[i][j] = (uint8_t)(v & 1);
        }
        for (int j = 0; j < G_N; j++) {
            int v; if (fscanf(fp, "%d", &v) != 1) return 1;
            HZ[i][j] = (uint8_t)(v & 1);
        }
    }
    fclose(fp);
    G_K = G_N - G_R;
    G_TD = atoi(argv[2]);
    int nthreads = atoi(argv[3]);
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 16) nthreads = 16;

    for (int i = 0; i < G_R; i++) {
        for (int j = i; j < G_R; j++) {
            int acc = 0;
            for (int q = 0; q < G_N; q++) {
                acc ^= (HX[i][q] & HZ[j][q]) ^ (HZ[i][q] & HX[j][q]);
            }
            if (acc != 0) {
                printf("FAIL_SYMP_ORTH (%d,%d)\n", i, j);
                return 2;
            }
        }
    }

    uint8_t P[MAX_COLS][MAX_COLS];
    memset(P, 0, sizeof(P));
    for (int i = 0; i < G_R; i++) {
        for (int q = 0; q < G_N; q++) {
            P[i][2 * q]     = HZ[i][q];
            P[i][2 * q + 1] = HX[i][q];
        }
    }
    int cols = 2 * G_N;
    int ord0[MAX_COLS], pivP[MAX_COLS];
    for (int c = 0; c < cols; c++) ord0[c] = c;
    int rkP = rref_gf2(P, G_R, cols, ord0, pivP);
    if (rkP != G_R) {
        printf("FAIL_RANK rk=%d expected=%d\n", rkP, G_R);
        return 3;
    }

    int is_piv[MAX_COLS] = {0};
    for (int i = 0; i < G_R; i++) is_piv[pivP[i]] = 1;
    G_DUAL_DIM = 0;
    for (int f = 0; f < cols; f++) {
        if (is_piv[f]) continue;
        memset(DUAL_G[G_DUAL_DIM], 0, cols);
        DUAL_G[G_DUAL_DIM][f] = 1;
        for (int i = 0; i < G_R; i++) {
            DUAL_G[G_DUAL_DIM][pivP[i]] = P[i][f];
        }
        G_DUAL_DIM++;
    }
    if (G_DUAL_DIM != G_N + G_K) { printf("FAIL_DUAL_DIM\n"); return 4; }

    for (int b = 0; b < G_DUAL_DIM; b++) {
        for (int i = 0; i < G_R; i++) {
            int acc = 0;
            for (int q = 0; q < G_N; q++) {
                acc ^= (HZ[i][q] & DUAL_G[b][2 * q]) ^ (HX[i][q] & DUAL_G[b][2 * q + 1]);
            }
            if (acc != 0) { printf("FAIL_DUAL_COMM\n"); return 5; }
        }
    }

    int ord1[MAX_COLS], piv1[MAX_COLS];
    int idx = 0;
    for (int q = G_N - 1; q >= 0; q--) {
        ord1[idx++] = 2 * q;
        ord1[idx++] = 2 * q + 1;
    }
    uint8_t G1[MAX_COLS][MAX_COLS], G2[MAX_COLS][MAX_COLS];
    memcpy(G1, DUAL_G, sizeof(G1));
    int rk1 = rref_gf2(G1, G_DUAL_DIM, cols, ord1, piv1);
    if (rk1 != G_DUAL_DIM) { printf("FAIL_RK1\n"); return 6; }

    int qcnt1[MAX_N] = {0};
    int qrow1[MAX_N][2];
    for (int r = 0; r < G_DUAL_DIM; r++) {
        int q = piv1[r] / 2;
        if (qcnt1[q] < 2) qrow1[q][qcnt1[q]] = r;
        qcnt1[q]++;
    }
    for (int q = 0; q < G_N; q++) {
        if (qcnt1[q] != 0 && qcnt1[q] != 2) {
            printf("FAIL_NONPAIR_I1 q=%d cnt=%d\n", q, qcnt1[q]);
            return 7;
        }
    }

    int ord2[MAX_COLS], piv2[MAX_COLS];
    idx = 0;
    for (int q = 0; q < G_N; q++) if (qcnt1[q] == 0) { ord2[idx++] = 2 * q; ord2[idx++] = 2 * q + 1; }
    for (int q = 0; q < G_N; q++) if (qcnt1[q] == 2) { ord2[idx++] = 2 * q; ord2[idx++] = 2 * q + 1; }
    memcpy(G2, DUAL_G, sizeof(G2));
    int rk2 = rref_gf2(G2, G_DUAL_DIM, cols, ord2, piv2);
    if (rk2 != G_DUAL_DIM) { printf("FAIL_RK2\n"); return 8; }

    int qcnt2[MAX_N] = {0};
    int qrow2[MAX_N][2];
    for (int r = 0; r < G_DUAL_DIM; r++) {
        int q = piv2[r] / 2;
        if (qcnt2[q] < 2) qrow2[q][qcnt2[q]] = r;
        qcnt2[q]++;
    }
    for (int q = 0; q < G_N; q++) {
        if (qcnt2[q] != 0 && qcnt2[q] != 2) {
            printf("FAIL_NONPAIR_I2 q=%d cnt=%d\n", q, qcnt2[q]);
            return 9;
        }
    }

    int ov_cnt = 0;
    for (int q = 0; q < G_N; q++) if (qcnt1[q] == 2 && qcnt2[q] == 2) ov_cnt++;

    uint8_t (*Gs[2])[MAX_COLS] = {G1, G2};
    int (*qcnts[2]) = {qcnt1, qcnt2};
    int (*qrows[2])[2] = {qrow1, qrow2};
    for (int si = 0; si < 2; si++) {
        SYS[si].n_ov = 0;
        SYS[si].n_free = 0;
        SYS[si].t_max = G_TD - 1;
        for (int q = 0; q < G_N; q++) {
            if (qcnts[si][q] != 2) continue;
            Pauli p0 = row_to_pauli(Gs[si][qrows[si][q][0]], G_N);
            Pauli p1 = row_to_pauli(Gs[si][qrows[si][q][1]], G_N);
            Pauli p2 = p_xor(p0, p1);
            int is_ov = (qcnt1[q] == 2 && qcnt2[q] == 2);
            if (is_ov) {
                int k = SYS[si].n_ov++;
                SYS[si].ov_rows[k][0] = p0;
                SYS[si].ov_rows[k][1] = p1;
                SYS[si].ov_rows[k][2] = p2;
            } else {
                int k = SYS[si].n_free++;
                SYS[si].free_rows[k][0] = p0;
                SYS[si].free_rows[k][1] = p1;
                SYS[si].free_rows[k][2] = p2;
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
        printf("FAIL_SYMP_DISTANCE found_wt=%d target_d=%d ov=%d\n", mw, G_TD, ov_cnt);
        printf("WITNESS");
        for (int q = 0; q < G_N; q++) {
            int v = (int)(((G_WITNESS.x >> q) & 1) | (((G_WITNESS.z >> q) & 1) << 1));
            if (v) printf(" %d:%d", q, v);
        }
        printf("\n");
        return 10;
    }
    printf("PASS_EXACT_SYMP_GF2 [[%d, %d, >=%d]]_2 r=%d dual_dim=%d ov=%d\n",
           G_N, G_K, G_TD, G_R, G_DUAL_DIM, ov_cnt);
    return 0;
}
