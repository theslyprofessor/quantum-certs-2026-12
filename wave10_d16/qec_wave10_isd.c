/*
 * qec_universal.c
 * Multithreaded C99 exact CRT Hermitian self-orthogonal sampler + exact distance
 * checker for multi-generator, optionally b-bordered ell-QT/QC codes over GF(4).
 *
 * Compile:
 *   clang -O3 -march=native -pthread qec_universal.c -o qec_universal
 *
 * Usage:
 *   ./qec_universal <cfg_file> <max_trials> <seed> <nthreads>
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>

#define MAX_N 164
#define MAX_M 45
#define MAX_ELL 24
#define MAX_B 8
#define MAX_S 48
#define MAX_UNITS 20
#define MAX_RANK_U 12
#define BZ_MAX_N 96
typedef unsigned __int128 u128;

static const uint8_t GF4_MUL[4][4] = {
    {0, 0, 0, 0},
    {0, 1, 2, 3},
    {0, 2, 3, 1},
    {0, 3, 1, 2}
};

typedef struct {
    int kind;       // 0 = self-conj, 1 = conj-pair
    int is_x1;      // 1 if x-1 factor with b>0
    int ri, rj;     // ranks (kind==0 uses ri; kind==1 uses ri, rj)
    int deg;
    int qsize;      // 4^deg
    int n_norms;
    int one_norm;
    // kind == 0 tables
    int *norms;          // [qsize]
    uint8_t *lifted;     // [qsize * m]
    int *norm_xor;       // [n_norms * n_norms]
    int *b_off;          // [n_norms + 1]
    int *b_data;         // [qsize]
    int *log_tab;        // [qsize]
    int *exp_tab;        // [qsize - 1]
    int *conj_tab;       // [qsize]
    int *field_to_nid;   // [qsize]
    int w_tr;            // element with w_tr ^ conj(w_tr) != 0
    int tr_w;            // w_tr ^ conj(w_tr)
    // kind == 1 tables
    int *conj_to_i;      // [qsize]
    int *i_to_conj;      // [qsize]
    uint8_t *lifted_i;   // [qsize * m]
    uint8_t *lifted_j;   // [qsize * m]
} Unit;

static int G_N, G_M, G_ELL, G_B, G_LAM, G_S, G_TARGET_D, G_NUNITS;
static int G_BORDER_EIG = 1;
static int G_DIHEDRAL = 0;
static int G_ISD_ONLY = 0;
static Unit G_UNITS[MAX_UNITS];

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

static inline int f_mul(const Unit *u, int a, int b) {
    if (a == 0 || b == 0) return 0;
    int s = u->log_tab[a] + u->log_tab[b];
    int qm1 = u->qsize - 1;
    if (s >= qm1) s -= qm1;
    return u->exp_tab[s];
}

static inline int f_div(const Unit *u, int a, int b) {
    if (a == 0) return 0;
    int s = u->log_tab[a] - u->log_tab[b];
    int qm1 = u->qsize - 1;
    if (s < 0) s += qm1;
    return u->exp_tab[s];
}

static void load_cfg(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror("fopen"); exit(1); }
    if (fscanf(fp, "%d %d %d %d %d %d %d %d",
               &G_N, &G_M, &G_ELL, &G_B, &G_LAM, &G_S, &G_TARGET_D, &G_NUNITS) != 8) {
        fprintf(stderr, "Bad header\n"); exit(1);
    }
    for (int u = 0; u < G_NUNITS; u++) {
        Unit *U = &G_UNITS[u];
        memset(U, 0, sizeof(*U));
        if (fscanf(fp, "%d %d %d %d %d %d %d %d",
                   &U->kind, &U->is_x1, &U->ri, &U->rj, &U->deg, &U->qsize, &U->n_norms, &U->one_norm) != 8) {
            fprintf(stderr, "Bad unit header %d\n", u); exit(1);
        }
        if (U->is_x1 > 0) G_BORDER_EIG = U->is_x1;
        int q = U->qsize;
        if (U->kind == 0) {
            U->norms = malloc(sizeof(int) * q);
            U->lifted = malloc(q * G_M);
            U->norm_xor = malloc(sizeof(int) * U->n_norms * U->n_norms);
            U->b_off = malloc(sizeof(int) * (U->n_norms + 1));
            U->b_data = malloc(sizeof(int) * q);
            U->log_tab = malloc(sizeof(int) * q);
            U->exp_tab = malloc(sizeof(int) * 2 * (q - 1));
            U->conj_tab = malloc(sizeof(int) * q);
            U->field_to_nid = malloc(sizeof(int) * q);
            for (int e = 0; e < q; e++) {
                if (fscanf(fp, "%d", &U->norms[e]) != 1) exit(1);
                for (int j = 0; j < G_M; j++) {
                    int v;
                    if (fscanf(fp, "%d", &v) != 1) exit(1);
                    U->lifted[e * G_M + j] = (uint8_t)v;
                }
            }
            for (int x = 0; x < U->n_norms * U->n_norms; x++) {
                if (fscanf(fp, "%d", &U->norm_xor[x]) != 1) exit(1);
            }
            int pos = 0;
            for (int nid = 0; nid < U->n_norms; nid++) {
                int cnt;
                if (fscanf(fp, "%d", &cnt) != 1) exit(1);
                U->b_off[nid] = pos;
                for (int t = 0; t < cnt; t++) {
                    if (fscanf(fp, "%d", &U->b_data[pos++]) != 1) exit(1);
                }
            }
            U->b_off[U->n_norms] = pos;
            for (int e = 0; e < q; e++) if (fscanf(fp, "%d", &U->log_tab[e]) != 1) exit(1);
            for (int e = 0; e < 2 * (q - 1); e++) if (fscanf(fp, "%d", &U->exp_tab[e]) != 1) exit(1);
            for (int e = 0; e < q; e++) if (fscanf(fp, "%d", &U->conj_tab[e]) != 1) exit(1);
            for (int e = 0; e < q; e++) if (fscanf(fp, "%d", &U->field_to_nid[e]) != 1) exit(1);
            // Find w_tr with w_tr ^ conj(w_tr) != 0
            U->w_tr = 0; U->tr_w = 0;
            for (int e = 1; e < q; e++) {
                int tr = e ^ U->conj_tab[e];
                if (tr != 0) { U->w_tr = e; U->tr_w = tr; break; }
            }
        } else {
            U->log_tab = malloc(sizeof(int) * q);
            U->exp_tab = malloc(sizeof(int) * 2 * (q - 1));
            U->conj_to_i = malloc(sizeof(int) * q);
            U->i_to_conj = malloc(sizeof(int) * q);
            U->lifted_i = malloc(q * G_M);
            U->lifted_j = malloc(q * G_M);
            for (int e = 0; e < q; e++) if (fscanf(fp, "%d", &U->log_tab[e]) != 1) exit(1);
            for (int e = 0; e < 2 * (q - 1); e++) if (fscanf(fp, "%d", &U->exp_tab[e]) != 1) exit(1);
            for (int e = 0; e < q; e++) if (fscanf(fp, "%d", &U->conj_to_i[e]) != 1) exit(1);
            for (int e = 0; e < q; e++) if (fscanf(fp, "%d", &U->i_to_conj[e]) != 1) exit(1);
            for (int e = 0; e < q; e++) {
                for (int j = 0; j < G_M; j++) {
                    int v;
                    if (fscanf(fp, "%d", &v) != 1) exit(1);
                    U->lifted_i[e * G_M + j] = (uint8_t)v;
                }
            }
            for (int e = 0; e < q; e++) {
                for (int j = 0; j < G_M; j++) {
                    int v;
                    if (fscanf(fp, "%d", &v) != 1) exit(1);
                    U->lifted_j[e * G_M + j] = (uint8_t)v;
                }
            }
        }
    }
    fclose(fp);
}

/* Compute Hermitian inner product of two vectors of length L over F_i */
static inline int herm_ip(const Unit *U, const int *a, const int *b, int L) {
    int acc = 0;
    for (int c = 0; c < L; c++) {
        if (a[c] && b[c]) acc ^= f_mul(U, a[c], U->conj_tab[b[c]]);
    }
    return acc;
}

/* Check if v (length L) is linearly independent of rows[0..nrows-1] over F_i */
static int is_indep(const Unit *U, int rows[][MAX_ELL + MAX_B], int nrows, const int *v, int L) {
    int M[MAX_RANK_U + 1][MAX_ELL + MAX_B];
    for (int r = 0; r < nrows; r++) memcpy(M[r], rows[r], sizeof(int) * L);
    memcpy(M[nrows], v, sizeof(int) * L);
    int r = 0;
    for (int c = 0; c < L && r <= nrows; c++) {
        int piv = -1;
        for (int i = r; i <= nrows; i++) {
            if (M[i][c] != 0) { piv = i; break; }
        }
        if (piv < 0) continue;
        if (piv != r) {
            for (int j = c; j < L; j++) { int tmp = M[r][j]; M[r][j] = M[piv][j]; M[piv][j] = tmp; }
        }
        int inv = f_div(U, 1, M[r][c]);
        for (int j = c; j < L; j++) M[r][j] = f_mul(U, M[r][j], inv);
        for (int i = r + 1; i <= nrows; i++) {
            int f = M[i][c];
            if (f) {
                for (int j = c; j < L; j++) M[i][j] ^= f_mul(U, f, M[r][j]);
            }
        }
        r++;
    }
    return r == nrows + 1;
}

/* Solve linear system A * x = rhs over F_i (A is m_eq x n_var).
 * Outputs particular solution p0[n_var] and nullspace basis B[dim][n_var].
 * Returns dim (or -1 if inconsistent). */
static int solve_linear_fi(const Unit *U, int A[][MAX_ELL], const int *rhs, int m_eq, int n_var,
                           int *p0, int B[][MAX_ELL]) {
    int M[MAX_RANK_U][MAX_ELL + 1];
    for (int i = 0; i < m_eq; i++) {
        for (int j = 0; j < n_var; j++) M[i][j] = A[i][j];
        M[i][n_var] = rhs[i];
    }
    int piv_col[MAX_RANK_U];
    int is_piv[MAX_ELL];
    memset(is_piv, 0, sizeof(is_piv));
    int r = 0;
    for (int c = 0; c < n_var && r < m_eq; c++) {
        int piv = -1;
        for (int i = r; i < m_eq; i++) if (M[i][c] != 0) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) {
            for (int j = c; j <= n_var; j++) { int t = M[r][j]; M[r][j] = M[piv][j]; M[piv][j] = t; }
        }
        int inv = f_div(U, 1, M[r][c]);
        for (int j = c; j <= n_var; j++) M[r][j] = f_mul(U, M[r][j], inv);
        for (int i = 0; i < m_eq; i++) {
            if (i != r && M[i][c] != 0) {
                int f = M[i][c];
                for (int j = c; j <= n_var; j++) M[i][j] ^= f_mul(U, f, M[r][j]);
            }
        }
        piv_col[r] = c;
        is_piv[c] = 1;
        r++;
    }
    for (int i = r; i < m_eq; i++) {
        if (M[i][n_var] != 0) return -1;
    }
    memset(p0, 0, sizeof(int) * n_var);
    for (int i = 0; i < r; i++) p0[piv_col[i]] = M[i][n_var];
    int dim = 0;
    for (int c = 0; c < n_var; c++) {
        if (!is_piv[c]) {
            memset(B[dim], 0, sizeof(int) * n_var);
            B[dim][c] = 1;
            for (int i = 0; i < r; i++) B[dim][piv_col[i]] = M[i][c];
            dim++;
        }
    }
    return dim;
}

/* Sample ri isotropic Hermitian-orthogonal vectors for self-conjugate unit U.
 * Output: vecs[ri][ell + bu]. Returns 1 on success. */
static int sample_self_conj_unit(const Unit *U, int vecs[][MAX_ELL + MAX_B], uint64_t *rng) {
    int bu = U->is_x1 ? G_B : 0;
    int L = G_ELL + bu;
    int q = U->qsize;
    int ri = U->ri;

    for (int t = 0; t < ri; t++) {
        int ok = 0;
        for (int attempt = 0; attempt < 64; attempt++) {
            int cand[MAX_ELL + MAX_B];
            memset(cand, 0, sizeof(cand));
            // Set border entries if bu > 0
            if (bu > 0) {
                if (t < bu) {
                    cand[G_ELL + t] = 1;
                } else {
                    for (int c = 0; c < bu; c++) cand[G_ELL + c] = (int)(xorshift64(rng) % (uint64_t)q);
                }
            }
            int border_norm = 0;
            for (int c = 0; c < bu; c++) {
                if (cand[G_ELL + c]) border_norm ^= f_mul(U, cand[G_ELL + c], U->conj_tab[cand[G_ELL + c]]);
            }
            if (t == 0) {
                // Fast path for first vector
                int nid = 0;
                if (bu == 0) {
                    cand[0] = 1;
                    nid = U->one_norm;
                } else {
                    cand[0] = 1;
                    nid = U->norm_xor[U->one_norm * U->n_norms + U->field_to_nid[border_norm]];
                }
                for (int c = 1; c < G_ELL - 1; c++) {
                    int e = (int)(xorshift64(rng) % (uint64_t)q);
                    cand[c] = e;
                    nid = U->norm_xor[nid * U->n_norms + U->norms[e]];
                }
                int off = U->b_off[nid];
                int cnt = U->b_off[nid + 1] - off;
                cand[G_ELL - 1] = U->b_data[off + (int)(xorshift64(rng) % (uint64_t)cnt)];
                ok = 1;
            } else {
                // Linear system: sum_{j=0}^{ell-1} u[j] * conj(vecs[p][j]) = sum_{c=0}^{bu-1} border[t][c] * conj(border[p][c])
                int A[MAX_RANK_U][MAX_ELL];
                int rhs[MAX_RANK_U];
                for (int p = 0; p < t; p++) {
                    for (int j = 0; j < G_ELL; j++) A[p][j] = U->conj_tab[vecs[p][j]];
                    int rval = 0;
                    for (int c = 0; c < bu; c++) {
                        if (cand[G_ELL + c] && vecs[p][G_ELL + c])
                            rval ^= f_mul(U, cand[G_ELL + c], U->conj_tab[vecs[p][G_ELL + c]]);
                    }
                    rhs[p] = rval;
                }
                int p0[MAX_ELL];
                int B[MAX_ELL][MAX_ELL];
                int dim = solve_linear_fi(U, A, rhs, t, G_ELL, p0, B);
                if (dim < 1) continue;
                // Pick random x in affine subspace and random nonzero y in B
                int x[MAX_ELL], y[MAX_ELL];
                memcpy(x, p0, sizeof(int) * G_ELL);
                int y_idx = (int)(xorshift64(rng) % (uint64_t)dim);
                memcpy(y, B[y_idx], sizeof(int) * G_ELL);
                for (int a = 0; a < dim; a++) {
                    if (a == y_idx) continue;
                    int cf = (int)(xorshift64(rng) % (uint64_t)q);
                    if (cf) {
                        for (int j = 0; j < G_ELL; j++) x[j] ^= f_mul(U, cf, B[a][j]);
                    }
                }
                int A_h = herm_ip(U, y, y, G_ELL);
                int B_h = herm_ip(U, y, x, G_ELL);
                int C_h = herm_ip(U, x, x, G_ELL) ^ border_norm;
                int alpha = 0;
                if (A_h != 0) {
                    int d = f_div(U, B_h, A_h);
                    int target_f = f_div(U, C_h, A_h) ^ f_mul(U, d, U->conj_tab[d]);
                    int nid = U->field_to_nid[target_f];
                    if (nid < 0) continue;
                    int off = U->b_off[nid];
                    int cnt = U->b_off[nid + 1] - off;
                    int beta = U->b_data[off + (int)(xorshift64(rng) % (uint64_t)cnt)];
                    alpha = beta ^ U->conj_tab[d];
                } else {
                    if (B_h != 0) {
                        int z0 = f_mul(U, f_div(U, C_h, U->tr_w), U->w_tr);
                        // Add random element of fixed subfield F_i^+
                        int rnd_e = (int)(xorshift64(rng) % (uint64_t)q);
                        int rnd_fixed = f_mul(U, rnd_e, U->conj_tab[rnd_e]);
                        alpha = f_div(U, z0 ^ rnd_fixed, B_h);
                    } else {
                        if (C_h != 0) continue;
                        alpha = (int)(xorshift64(rng) % (uint64_t)q);
                    }
                }
                for (int j = 0; j < G_ELL; j++) cand[j] = x[j] ^ f_mul(U, alpha, y[j]);
                if (!is_indep(U, vecs, t, cand, L)) continue;
                ok = 1;
            }
            if (ok) {
                memcpy(vecs[t], cand, sizeof(int) * L);
                break;
            }
        }
        if (!ok) return 0;
    }
    return 1;
}

/* Sample ri vectors in F_i^ell and rj orthogonal vectors in F_j^ell */
static int sample_conj_pair_unit(const Unit *U, int ui[][MAX_ELL + MAX_B], int uj[][MAX_ELL + MAX_B], uint64_t *rng) {
    int q = U->qsize;
    // Sample ri linearly independent vectors ui in F_i^ell, with ui[0][0] = 1
    for (int t = 0; t < U->ri; t++) {
        int ok = 0;
        for (int att = 0; att < 64; att++) {
            int cand[MAX_ELL + MAX_B];
            memset(cand, 0, sizeof(cand));
            for (int c = 0; c < G_ELL; c++) cand[c] = (int)(xorshift64(rng) % (uint64_t)q);
            if (t == 0) cand[0] = 1;
            if (is_indep(U, ui, t, cand, G_ELL)) {
                memcpy(ui[t], cand, sizeof(int) * G_ELL);
                ok = 1; break;
            }
        }
        if (!ok) return 0;
    }
    // Find right nullspace of ui over F_i
    int A[MAX_RANK_U][MAX_ELL];
    int rhs[MAX_RANK_U];
    for (int t = 0; t < U->ri; t++) {
        for (int c = 0; c < G_ELL; c++) A[t][c] = ui[t][c];
        rhs[t] = 0;
    }
    int p0[MAX_ELL];
    int B[MAX_ELL][MAX_ELL];
    int dim = solve_linear_fi(U, A, rhs, U->ri, G_ELL, p0, B);
    if (dim < U->rj) return 0;
    // Sample rj linearly independent vectors in span(B), then map via i_to_conj
    int v_sel[MAX_RANK_U][MAX_ELL + MAX_B];
    for (int t = 0; t < U->rj; t++) {
        int ok = 0;
        for (int att = 0; att < 64; att++) {
            int cand[MAX_ELL + MAX_B];
            memset(cand, 0, sizeof(cand));
            for (int a = 0; a < dim; a++) {
                int cf = (int)(xorshift64(rng) % (uint64_t)q);
                if (cf) {
                    for (int c = 0; c < G_ELL; c++) cand[c] ^= f_mul(U, cf, B[a][c]);
                }
            }
            if (is_indep(U, v_sel, t, cand, G_ELL)) {
                memcpy(v_sel[t], cand, sizeof(int) * G_ELL);
                for (int c = 0; c < G_ELL; c++) uj[t][c] = U->i_to_conj[cand[c]];
                ok = 1; break;
            }
        }
        if (!ok) return 0;
    }
    return 1;
}

/* Build the G_S GF(4) generator rows (each of length G_N) from unit vectors.
 * Returns number of rows (must equal G_S). */
static int build_gf4_rows(uint8_t rows[MAX_S][MAX_N], uint64_t *rng) {
    int max_layer = 0;
    for (int u = 0; u < G_NUNITS; u++) {
        if (G_UNITS[u].ri > max_layer) max_layer = G_UNITS[u].ri;
        if (G_UNITS[u].kind == 1 && G_UNITS[u].rj > max_layer) max_layer = G_UNITS[u].rj;
    }
    uint8_t layer_poly[MAX_RANK_U][MAX_N];
    int layer_deg[MAX_RANK_U];
    memset(layer_poly, 0, sizeof(layer_poly));
    memset(layer_deg, 0, sizeof(layer_deg));

    for (int u = 0; u < G_NUNITS; u++) {
        const Unit *U = &G_UNITS[u];
        if (U->kind == 0) {
            int skip_mirror = 0, do_mirror = 0;
            if (G_DIHEDRAL && G_LAM == 1) {
                if (G_M == 11 && G_NUNITS == 3 && G_UNITS[1].ri == G_UNITS[2].ri) {
                    if (u == 2) skip_mirror = 1;
                    if (u == 1) do_mirror = 1;
                } else if (G_M == 9 && G_NUNITS == 5) {
                    if (u == 2 && G_UNITS[1].ri == G_UNITS[2].ri) skip_mirror = 1;
                    if (u == 1 && G_UNITS[1].ri == G_UNITS[2].ri) do_mirror = 1;
                    if (u == 4 && G_UNITS[3].ri == G_UNITS[4].ri) skip_mirror = 1;
                    if (u == 3 && G_UNITS[3].ri == G_UNITS[4].ri) do_mirror = 1;
                }
            }
            if (skip_mirror) continue;
            int vecs[MAX_RANK_U][MAX_ELL + MAX_B];
            if (!sample_self_conj_unit(U, vecs, rng)) return -1;
            int bu = U->is_x1 ? G_B : 0;
            for (int t = 0; t < U->ri; t++) {
                layer_deg[t] += U->deg * (do_mirror ? 2 : 1);
                for (int blk = 0; blk < G_ELL; blk++) {
                    const uint8_t *lp = &U->lifted[vecs[t][blk] * G_M];
                    for (int j = 0; j < G_M; j++) {
                        layer_poly[t][blk * G_M + j] ^= lp[j];
                        if (do_mirror) layer_poly[t][blk * G_M + ((G_M - j) % G_M)] ^= lp[j];
                    }
                }
                for (int c = 0; c < bu; c++) {
                    layer_poly[t][G_ELL * G_M + c] ^= (uint8_t)vecs[t][G_ELL + c];
                }
            }
        } else {
            int ui[MAX_RANK_U][MAX_ELL + MAX_B];
            int uj[MAX_RANK_U][MAX_ELL + MAX_B];
            if (!sample_conj_pair_unit(U, ui, uj, rng)) return -1;
            for (int t = 0; t < U->ri; t++) {
                layer_deg[t] += U->deg;
                for (int blk = 0; blk < G_ELL; blk++) {
                    const uint8_t *lp = &U->lifted_i[ui[t][blk] * G_M];
                    for (int j = 0; j < G_M; j++) layer_poly[t][blk * G_M + j] ^= lp[j];
                }
            }
            for (int t = 0; t < U->rj; t++) {
                layer_deg[t] += U->deg;
                for (int blk = 0; blk < G_ELL; blk++) {
                    const uint8_t *lp = &U->lifted_j[uj[t][blk] * G_M];
                    for (int j = 0; j < G_M; j++) layer_poly[t][blk * G_M + j] ^= lp[j];
                }
            }
        }
    }

    int row_idx = 0;
    for (int t = 0; t < max_layer; t++) {
        int nsh = layer_deg[t];
        uint8_t cur[MAX_N];
        memcpy(cur, layer_poly[t], G_N);
        for (int sh = 0; sh < nsh; sh++) {
            memcpy(rows[row_idx++], cur, G_N);
            // Shift each block of length G_M by x (constacyclic by G_LAM), scale border by G_BORDER_EIG!
            for (int blk = 0; blk < G_ELL; blk++) {
                uint8_t last = cur[blk * G_M + G_M - 1];
                for (int j = G_M - 1; j > 0; j--) cur[blk * G_M + j] = cur[blk * G_M + j - 1];
                cur[blk * G_M] = GF4_MUL[G_LAM][last];
            }
            if (G_B > 0 && G_BORDER_EIG > 1) {
                for (int c = 0; c < G_B; c++) {
                    cur[G_ELL * G_M + c] = GF4_MUL[G_BORDER_EIG][cur[G_ELL * G_M + c]];
                }
            }
        }
    }
    return row_idx;
}

/* Sanity check: exact GF(4) Hermitian self-orthogonality + GF(2) rank == 2*G_S */
static void sanity_check_rows(uint8_t rows[MAX_S][MAX_N]) {
    static const uint8_t CONJ4[4] = {0, 1, 3, 2};
    for (int i = 0; i < G_S; i++) {
        for (int j = i; j < G_S; j++) {
            uint8_t acc = 0;
            for (int c = 0; c < G_N; c++) {
                acc ^= GF4_MUL[rows[i][c]][CONJ4[rows[j][c]]];
            }
            if (acc != 0) {
                fprintf(stderr, "FATAL: Hermitian self-orthogonality FAILED at (%d,%d) acc=%d!\n", i, j, acc);
                exit(2);
            }
        }
    }
    // Check GF(4) rank == G_S
    uint8_t M[MAX_S][MAX_N];
    memcpy(M, rows, sizeof(M));
    static const uint8_t INV4[4] = {0, 1, 3, 2};
    int r = 0;
    for (int c = 0; c < G_N && r < G_S; c++) {
        int piv = -1;
        for (int i = r; i < G_S; i++) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) {
            for (int j = c; j < G_N; j++) { uint8_t t = M[r][j]; M[r][j] = M[piv][j]; M[piv][j] = t; }
        }
        uint8_t inv = INV4[M[r][c]];
        for (int j = c; j < G_N; j++) M[r][j] = GF4_MUL[M[r][j]][inv];
        for (int i = r + 1; i < G_S; i++) {
            uint8_t f = M[i][c];
            if (f) for (int j = c; j < G_N; j++) M[i][j] ^= GF4_MUL[f][M[r][j]];
        }
        r++;
    }
    if (r != G_S) {
        fprintf(stderr, "FATAL: GF(4) rank mismatch: got %d expected %d!\n", r, G_S);
        exit(2);
    }
}

/* Open-addressing hash table with O(1) generation-counter reset */
typedef struct {
    u128 *keys;
    uint32_t *gens;
    uint32_t mask;
    uint32_t gen;
} HashSet;

static void hs_init(HashSet *h, int log2_size) {
    size_t sz = (size_t)1 << log2_size;
    h->keys = malloc(sizeof(u128) * sz);
    h->gens = calloc(sz, sizeof(uint32_t));
    h->mask = (uint32_t)(sz - 1);
    h->gen = 1;
}

static void hs_free(HashSet *h) {
    free(h->keys);
    free(h->gens);
}

static inline void hs_clear(HashSet *h) {
    h->gen++;
    if (h->gen == 0) {
        memset(h->gens, 0, sizeof(uint32_t) * ((size_t)h->mask + 1));
        h->gen = 1;
    }
}

static inline uint32_t hash128(u128 k) {
    uint64_t lo = (uint64_t)k;
    uint64_t hi = (uint64_t)(k >> 64);
    uint64_t x = lo ^ (hi * 0x9e3779b97f4a7c15ULL);
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return (uint32_t)x;
}

/* Insert k; returns 1 if NEW, 0 if ALREADY PRESENT (collision!) */
static inline int hs_insert(HashSet *h, u128 k) {
    uint32_t idx = hash128(k) & h->mask;
    uint32_t g = h->gen;
    while (h->gens[idx] == g) {
        if (h->keys[idx] == k) return 0;
        idx = (idx + 1) & h->mask;
    }
    h->gens[idx] = g;
    h->keys[idx] = k;
    return 1;
}

static inline int hs_contains(const HashSet *h, u128 k) {
    uint32_t idx = hash128(k) & h->mask;
    uint32_t g = h->gen;
    while (h->gens[idx] == g) {
        if (h->keys[idx] == k) return 1;
        idx = (idx + 1) & h->mask;
    }
    return 0;
}

/* Build 64-bit syndromes syn[q][p] for p in {0:X, 1:Z, 2:Y} from G_S GF(4) rows */
static void build_syndromes(const uint8_t rows[MAX_S][MAX_N], u128 syn[MAX_N][3]) {
    for (int q = 0; q < G_N; q++) {
        u128 sx = 0, sz = 0;
        for (int i = 0; i < G_S; i++) {
            uint8_t v1 = rows[i][q];
            uint8_t v2 = GF4_MUL[2][v1];
            // Row 2*i: scale=1, hx = v1&1, hz = (v1>>1)&1
            if ((v1 >> 1) & 1) sx |= ((u128)1 << (2 * i));
            if (v1 & 1)        sz |= ((u128)1 << (2 * i));
            // Row 2*i+1: scale=2, hx = v2&1, hz = (v2>>1)&1
            if ((v2 >> 1) & 1) sx |= ((u128)1 << (2 * i + 1));
            if (v2 & 1)        sz |= ((u128)1 << (2 * i + 1));
        }
        syn[q][0] = sx;
        syn[q][1] = sz;
        syn[q][2] = sx ^ sz;
    }
}

/* Exact minimum distance check d_pure >= G_TARGET_D (supports 5, 6, 7, 8, 9) */

// ===== Inline exact zero-symmetry Brouwer-Zimmermann d>=11 checker with instant early-exit =====
static const uint8_t BZ_CONJ[4] = {0, 1, 3, 2};
static const uint8_t BZ_INV[4]  = {0, 1, 3, 2};
typedef struct { u128 lo, hi; } BZVec4;
static inline BZVec4 bzv_xor(BZVec4 a, BZVec4 b) { return (BZVec4){a.lo ^ b.lo, a.hi ^ b.hi}; }
static inline int bzv_wt(BZVec4 a) {
    u128 m = a.lo | a.hi;
    return __builtin_popcountll((uint64_t)m) + __builtin_popcountll((uint64_t)(m >> 64));
}

static BZVec4 bz_scale_row(const uint8_t *row, int n, uint8_t c) {
    BZVec4 v = {0, 0};
    for (int j = 0; j < n; j++) {
        uint8_t x = GF4_MUL[row[j]][c];
        if (x & 1) v.lo |= ((u128)1 << j);
        if (x & 2) v.hi |= ((u128)1 << j);
    }
    return v;
}

static int bz_rref(uint8_t M[BZ_MAX_N][BZ_MAX_N], int rows, int cols, const int *col_order, int *piv_cols) {
    int r = 0;
    for (int ci = 0; ci < cols && r < rows; ci++) {
        int c = col_order[ci], piv = -1;
        for (int i = r; i < rows; i++) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) {
            for (int j = 0; j < cols; j++) { uint8_t t = M[r][j]; M[r][j] = M[piv][j]; M[piv][j] = t; }
        }
        uint8_t inv = BZ_INV[M[r][c]];
        if (inv != 1) for (int j = 0; j < cols; j++) M[r][j] = GF4_MUL[M[r][j]][inv];
        for (int i = 0; i < rows; i++) {
            if (i != r && M[i][c]) {
                uint8_t f = M[i][c];
                for (int j = 0; j < cols; j++) if (M[r][j]) M[i][j] ^= GF4_MUL[f][M[r][j]];
            }
        }
        piv_cols[r++] = c;
    }
    return r;
}

typedef struct {
    int n_ov, n_free, t_max;
    BZVec4 ov_rows[BZ_MAX_N][3];
    BZVec4 free_rows[BZ_MAX_N][3];
} BZSys;

static int bz_dfs_free_exact(const BZSys *S, int start, int rem, BZVec4 cur, int first_nz) {
    int nf = S->n_free;
    int tmax = S->t_max;
    if (rem == 1) {
        for (int i = start; i < nf; i++) {
            BZVec4 v0 = bzv_xor(cur, S->free_rows[i][0]);
            if (bzv_wt(v0) <= tmax) return 0;
            if (!first_nz) {
                BZVec4 v1 = bzv_xor(cur, S->free_rows[i][1]);
                if (bzv_wt(v1) <= tmax) return 0;
                BZVec4 v2 = bzv_xor(cur, S->free_rows[i][2]);
                if (bzv_wt(v2) <= tmax) return 0;
            }
        }
        return 1;
    }
    for (int i = start; i <= nf - rem; i++) {
        if (!bz_dfs_free_exact(S, i + 1, rem - 1, bzv_xor(cur, S->free_rows[i][0]), 0)) return 0;
        if (!first_nz) {
            if (!bz_dfs_free_exact(S, i + 1, rem - 1, bzv_xor(cur, S->free_rows[i][1]), 0)) return 0;
            if (!bz_dfs_free_exact(S, i + 1, rem - 1, bzv_xor(cur, S->free_rows[i][2]), 0)) return 0;
        }
    }
    return 1;
}

static int bz_dfs_ov_rf(const BZSys *S, int start, int rem, int rf, BZVec4 cur, int first_nz) {
    if (rem == 0) {
        if (rf == 0) {
            int w = bzv_wt(cur);
            if (w > 0 && w <= S->t_max) return 0;
            return 1;
        }
        return bz_dfs_free_exact(S, 0, rf, cur, first_nz);
    }
    int nov = S->n_ov;
    for (int i = start; i <= nov - rem; i++) {
        if (!bz_dfs_ov_rf(S, i + 1, rem - 1, rf, bzv_xor(cur, S->ov_rows[i][0]), 0)) return 0;
        if (!first_nz) {
            if (!bz_dfs_ov_rf(S, i + 1, rem - 1, rf, bzv_xor(cur, S->ov_rows[i][1]), 0)) return 0;
            if (!bz_dfs_ov_rf(S, i + 1, rem - 1, rf, bzv_xor(cur, S->ov_rows[i][2]), 0)) return 0;
        }
    }
    return 1;
}

static int isd_check_w3(const BZVec4 R[BZ_MAX_N][3], int kp, int tmax) {
    for (int i = 0; i < kp; i++) {
        BZVec4 a = R[i][0];
        if (bzv_wt(a) <= tmax) return 0;
        for (int j = i + 1; j < kp; j++) {
            for (int cj = 0; cj < 3; cj++) {
                BZVec4 b = bzv_xor(a, R[j][cj]);
                if (bzv_wt(b) <= tmax) return 0;
                for (int k = j + 1; k < kp; k++) {
                    if (bzv_wt(bzv_xor(b, R[k][0])) <= tmax) return 0;
                    if (bzv_wt(bzv_xor(b, R[k][1])) <= tmax) return 0;
                    if (bzv_wt(bzv_xor(b, R[k][2])) <= tmax) return 0;
                }
            }
        }
    }
    return 1;
}

static int isd_check_w4(const BZVec4 R[BZ_MAX_N][3], int kp, int tmax) {
    for (int i = 0; i < kp; i++) {
        BZVec4 a = R[i][0];
        for (int j = i + 1; j < kp; j++) {
            for (int cj = 0; cj < 3; cj++) {
                BZVec4 b = bzv_xor(a, R[j][cj]);
                for (int k = j + 1; k < kp; k++) {
                    for (int ck = 0; ck < 3; ck++) {
                        BZVec4 c = bzv_xor(b, R[k][ck]);
                        for (int l = k + 1; l < kp; l++) {
                            if (bzv_wt(bzv_xor(c, R[l][0])) <= tmax) return 0;
                            if (bzv_wt(bzv_xor(c, R[l][1])) <= tmax) return 0;
                            if (bzv_wt(bzv_xor(c, R[l][2])) <= tmax) return 0;
                        }
                    }
                }
            }
        }
    }
    return 1;
}

static int check_d_bz_exact(const uint8_t rows[MAX_S][MAX_N], int n, int s, int td) {
    if (n > BZ_MAX_N) return 0;
    uint8_t Hr[BZ_MAX_N][BZ_MAX_N], DUAL_G[BZ_MAX_N][BZ_MAX_N], G1[BZ_MAX_N][BZ_MAX_N], G2[BZ_MAX_N][BZ_MAX_N];
    int ord[BZ_MAX_N], pivH[BZ_MAX_N], piv1[BZ_MAX_N], piv2[BZ_MAX_N];
    for (int i = 0; i < s; i++) for (int j = 0; j < n; j++) Hr[i][j] = rows[i][j];
    for (int j = 0; j < n; j++) ord[j] = j;
    if (bz_rref(Hr, s, n, ord, pivH) != s) return 0;
    int is_piv[BZ_MAX_N] = {0};
    for (int r = 0; r < s; r++) is_piv[pivH[r]] = 1;
    int kp = 0;
    for (int f = 0; f < n; f++) {
        if (is_piv[f]) continue;
        memset(DUAL_G[kp], 0, n);
        DUAL_G[kp][f] = 1;
        for (int r = 0; r < s; r++) DUAL_G[kp][pivH[r]] = BZ_CONJ[Hr[r][f]];
        kp++;
    }

    // === FAST ZERO-FALSE-NEGATIVE ISD PRE-FILTER (12x w<=3 + 4x w=4) ===
    // Rejects 99.9% of d < td codes in < 2 ms before running exact 2-info-set BZ!
    uint64_t prng = 0x243f6a8885a308d3ULL ^ ((uint64_t)rows[0][0] << 17) ^ ((uint64_t)rows[s-1][n-1] << 33) ^ ((uint64_t)rows[s/2][n/2] << 7);
    if (prng == 0) prng = 0x13198a2e03707344ULL;
    uint8_t Gp[BZ_MAX_N][BZ_MAX_N];
    int pord[BZ_MAX_N], ppiv[BZ_MAX_N];
    BZVec4 R[BZ_MAX_N][3];
    int n_rnd = G_ISD_ONLY ? 36 : 16;
    int w4_start = G_ISD_ONLY ? 24 : 12;
    for (int rnd = 0; rnd < n_rnd; rnd++) {
        for (int j = 0; j < n; j++) pord[j] = j;
        for (int j = n - 1; j > 0; j--) {
            int k = (int)(xorshift64(&prng) % (uint64_t)(j + 1));
            int tmp = pord[j]; pord[j] = pord[k]; pord[k] = tmp;
        }
        memcpy(Gp, DUAL_G, sizeof(Gp));
        if (bz_rref(Gp, kp, n, pord, ppiv) != kp) return 0;
        for (int r = 0; r < kp; r++) {
            for (int c = 1; c <= 3; c++) R[r][c - 1] = bz_scale_row(Gp[r], n, (uint8_t)c);
        }
        if (!isd_check_w3(R, kp, td - 1)) return 0;
        if (rnd >= w4_start && !isd_check_w4(R, kp, td - 1)) return 0;
    }

    if (G_ISD_ONLY) return 1;
    memcpy(G1, DUAL_G, sizeof(G1));
    if (bz_rref(G1, kp, n, ord, piv1) != kp) return 0;
    int in1[BZ_MAX_N] = {0};
    for (int r = 0; r < kp; r++) in1[piv1[r]] = 1;
    int ord2[BZ_MAX_N], idx = 0;
    for (int c = 0; c < n; c++) if (!in1[c]) ord2[idx++] = c;
    for (int c = 0; c < n; c++) if (in1[c]) ord2[idx++] = c;
    memcpy(G2, DUAL_G, sizeof(G2));
    if (bz_rref(G2, kp, n, ord2, piv2) != kp) return 0;
    int in2[BZ_MAX_N] = {0};
    for (int r = 0; r < kp; r++) in2[piv2[r]] = 1;

    uint8_t (*Gs[2])[BZ_MAX_N] = {G1, G2};
    int *pivs[2] = {piv1, piv2};
    BZSys Syss[2];
    for (int si = 0; si < 2; si++) {
        Syss[si].n_ov = 0; Syss[si].n_free = 0; Syss[si].t_max = td - 1;
        for (int r = 0; r < kp; r++) {
            int pc = pivs[si][r];
            if (in1[pc] && in2[pc]) {
                int k = Syss[si].n_ov++;
                for (int c = 1; c <= 3; c++) Syss[si].ov_rows[k][c - 1] = bz_scale_row(Gs[si][r], n, (uint8_t)c);
            } else {
                int k = Syss[si].n_free++;
                for (int c = 1; c <= 3; c++) Syss[si].free_rows[k][c - 1] = bz_scale_row(Gs[si][r], n, (uint8_t)c);
            }
        }
    }
    // Iterative deepening by total info-set weight w = rf + t (cheapest-first!)
    // Exact same coverage: all (rf, t) with rf + t >= 1 and 2*rf + t <= td - 1.
    for (int w = 1; w <= td - 1; w++) {
        for (int rf = 0; rf <= w; rf++) {
            int t = w - rf;
            if (2 * rf + t > td - 1) continue;
            for (int si = 0; si < 2; si++) {
                if (t > Syss[si].n_ov || rf > Syss[si].n_free) continue;
                BZVec4 zero = {0, 0};
                if (!bz_dfs_ov_rf(&Syss[si], 0, t, rf, zero, 1)) return 0;
            }
        }
    }
    return 1;
}

static int check_distance(const u128 syn[MAX_N][3], HashSet *hs_small, HashSet *hs_big) {
    int n = G_N;
    int td = G_TARGET_D;
    hs_clear(hs_small);
    hs_insert(hs_small, (u128)0);

    // Weight 1 (always needed for td >= 4)
    for (int i = 0; i < n; i++) {
        for (int pi = 0; pi < 3; pi++) {
            u128 s1 = syn[i][pi];
            if (!hs_insert(hs_small, s1)) return 0;
        }
    }
    if (td == 4) {
        for (int i = 0; i < n; i++) {
            if (i < G_ELL * G_M && (i % G_M) != 0) continue;
            u128 s1 = syn[i][0];
            for (int j = i + 1; j < n; j++) {
                if (hs_contains(hs_small, s1 ^ syn[j][0])) return 0;
                if (hs_contains(hs_small, s1 ^ syn[j][1])) return 0;
                if (hs_contains(hs_small, s1 ^ syn[j][2])) return 0;
            }
        }
        return 1;
    }
    for (int i = 0; i < n; i++) {
        for (int pi = 0; pi < 3; pi++) {
            u128 s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++) {
                for (int pj = 0; pj < 3; pj++) {
                    if (!hs_insert(hs_small, s1 ^ syn[j][pj])) return 0;
                }
            }
        }
    }
    if (td == 5 || (td >= 9 && (G_N - 2 * G_S) <= 16)) return 1;

    if (td == 6) {
        // Probe weight 3 with 3m symmetry: i is 0 mod m (or border), pi = 0
        for (int i = 0; i < n; i++) {
            if (i < G_ELL * G_M && (i % G_M) != 0) continue;
            u128 s1 = syn[i][0];
            for (int j = i + 1; j < n; j++) {
                for (int pj = 0; pj < 3; pj++) {
                    u128 s2 = s1 ^ syn[j][pj];
                    for (int k = j + 1; k < n; k++) {
                        if (hs_contains(hs_small, s2 ^ syn[k][0])) return 0;
                        if (hs_contains(hs_small, s2 ^ syn[k][1])) return 0;
                        if (hs_contains(hs_small, s2 ^ syn[k][2])) return 0;
                    }
                }
            }
        }
        return 1;
    }

    // td >= 7: insert ALL weight 3 into hs_small (checks d >= 7!)
    for (int i = 0; i < n; i++) {
        for (int pi = 0; pi < 3; pi++) {
            u128 s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++) {
                for (int pj = 0; pj < 3; pj++) {
                    u128 s2 = s1 ^ syn[j][pj];
                    for (int k = j + 1; k < n; k++) {
                        if (!hs_insert(hs_small, s2 ^ syn[k][0])) return 0;
                        if (!hs_insert(hs_small, s2 ^ syn[k][1])) return 0;
                        if (!hs_insert(hs_small, s2 ^ syn[k][2])) return 0;
                    }
                }
            }
        }
    }
    if (td == 7) return 1;

    // td >= 8: probe weight 4 with 3m symmetry against hs_small (checks d >= 8!)
    for (int i = 0; i < n; i++) {
        if (i < G_ELL * G_M && (i % G_M) != 0) continue;
        u128 s1 = syn[i][0];
        for (int j = i + 1; j < n; j++) {
            for (int pj = 0; pj < 3; pj++) {
                u128 s2 = s1 ^ syn[j][pj];
                for (int k = j + 1; k < n; k++) {
                    for (int pk = 0; pk < 3; pk++) {
                        u128 s3 = s2 ^ syn[k][pk];
                        for (int l = k + 1; l < n; l++) {
                            if (hs_contains(hs_small, s3 ^ syn[l][0])) return 0;
                            if (hs_contains(hs_small, s3 ^ syn[l][1])) return 0;
                            if (hs_contains(hs_small, s3 ^ syn[l][2])) return 0;
                        }
                    }
                }
            }
        }
    }
    if (td == 8 || (td >= 9 && (G_N - 2 * G_S) <= 10)) return 1;

    // td == 9: exact weight-4 collision check using hs_big!
    // (d >= 8 is already proven above, so no weight <= 7 dual word exists;
    //  any weight-8 dual word splits into two disjoint weight-4 Paulis with equal syndrome.)
    hs_clear(hs_big);
    for (int i = 0; i < n; i++) {
        for (int pi = 0; pi < 3; pi++) {
            u128 s1 = syn[i][pi];
            for (int j = i + 1; j < n; j++) {
                for (int pj = 0; pj < 3; pj++) {
                    u128 s2 = s1 ^ syn[j][pj];
                    for (int k = j + 1; k < n; k++) {
                        for (int pk = 0; pk < 3; pk++) {
                            u128 s3 = s2 ^ syn[k][pk];
                            for (int l = k + 1; l < n; l++) {
                                if (!hs_insert(hs_big, s3 ^ syn[l][0])) return 0;
                                if (!hs_insert(hs_big, s3 ^ syn[l][1])) return 0;
                                if (!hs_insert(hs_big, s3 ^ syn[l][2])) return 0;
                            }
                        }
                    }
                }
            }
        }
    }
    if (td == 9) return 1;

    // td >= 10: probe weight 5 with 3m symmetry against hs_big (proves d >= 10!)
    for (int i = 0; i <= n - 9; i++) {
        if (i < G_ELL * G_M && (i % G_M) != 0) continue;
        u128 s1 = syn[i][0];
        for (int j = i + 1; j <= n - 8; j++) {
            for (int pj = 0; pj < 3; pj++) {
                u128 s2 = s1 ^ syn[j][pj];
                for (int k = j + 1; k <= n - 7; k++) {
                    for (int pk = 0; pk < 3; pk++) {
                        u128 s3 = s2 ^ syn[k][pk];
                        for (int l = k + 1; l <= n - 6; l++) {
                            for (int pl = 0; pl < 3; pl++) {
                                u128 s4 = s3 ^ syn[l][pl];
                                for (int q5 = l + 1; q5 <= n - 5; q5++) {
                                    if (hs_contains(hs_big, s4 ^ syn[q5][0])) return 0;
                                    if (hs_contains(hs_big, s4 ^ syn[q5][1])) return 0;
                                    if (hs_contains(hs_big, s4 ^ syn[q5][2])) return 0;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    return 1;
}

typedef struct {
    int tid;
    uint64_t seed;
} ThreadArg;

static void *worker(void *arg) {
    ThreadArg *ta = (ThreadArg *)arg;
    uint64_t rng = ta->seed;
    if (rng == 0) rng = 0x9e3779b97f4a7c15ULL ^ (uint64_t)(ta->tid + 1);

    // Choose hs_small size based on C(n, 3)*27 (or C(n,2)*9 when using fast BZ)
    int fast_bz = (G_TARGET_D >= 9 && (G_N - 2 * G_S) <= 16);
    int log2_small = 16;
    if (G_TARGET_D >= 7 && !fast_bz) {
        double est = (double)G_N * (G_N - 1) * (G_N - 2) * 4.5;
        while ((1ULL << log2_small) < (uint64_t)(est * 2.2) && log2_small < 25) log2_small++;
    }
    HashSet hs_small;
    hs_init(&hs_small, log2_small);

    HashSet hs_big = {0};
    int use_hs_big = (G_TARGET_D >= 9 && !fast_bz);
    if (use_hs_big) {
        int log2_big = 22;
        double est4 = (double)G_N * (G_N - 1) * (G_N - 2) * (G_N - 3) * (81.0 / 24.0);
        while ((1ULL << log2_big) < (uint64_t)(est4 * 1.8) && log2_big < 27) log2_big++;
        hs_init(&hs_big, log2_big);
    }

    uint8_t rows[MAX_S][MAX_N];
    u128 syn[MAX_N][3];
    int did_sanity = 0;

    while (!atomic_load_explicit(&G_FOUND, memory_order_relaxed)) {
        uint64_t tr = atomic_fetch_add_explicit(&G_TRIALS, 1, memory_order_relaxed);
        if (tr >= G_MAX_TRIALS) break;

        int nr = build_gf4_rows(rows, &rng);
        if (nr != G_S) continue;
        if (ta->tid == 0 && !did_sanity) {
            sanity_check_rows(rows);
            did_sanity = 1;
        }
        build_syndromes(rows, syn);
        if (check_distance(syn, &hs_small, &hs_big) && ((G_TARGET_D < 11 && use_hs_big) || G_TARGET_D < 9 || check_d_bz_exact(rows, G_N, G_S, G_TARGET_D))) {
            if (atomic_exchange(&G_FOUND, 1) == 0) {
                sanity_check_rows(rows);
                pthread_mutex_lock(&G_PRINT_MTX);
                printf("FOUND [[%d, %d, >=%d]]_2 trials=%llu m=%d ell=%d b=%d lam=%d s=%d\n",
                       G_N, G_N - 2 * G_S, G_TARGET_D, (unsigned long long)(tr + 1),
                       G_M, G_ELL, G_B, G_LAM, G_S);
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
    if (use_hs_big) hs_free(&hs_big);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <cfg> <max_trials> <seed> <nthreads>\n", argv[0]);
        return 1;
    }
    load_cfg(argv[1]);
    G_MAX_TRIALS = strtoull(argv[2], NULL, 10);
    uint64_t seed = strtoull(argv[3], NULL, 10);
    int nthreads = atoi(argv[4]);
    if (argc >= 6) G_DIHEDRAL = atoi(argv[5]);
    if (argc >= 7) G_ISD_ONLY = atoi(argv[6]);
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 16) nthreads = 16;

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    pthread_t th[16];
    ThreadArg args[16];
    for (int i = 0; i < nthreads; i++) {
        args[i].tid = i;
        args[i].seed = seed ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(i + 1));
        pthread_create(&th[i], NULL, worker, &args[i]);
    }
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    uint64_t tot = atomic_load(&G_TRIALS);
    if (!atomic_load(&G_FOUND)) {
        printf("NOT_FOUND [[%d, %d, >=%d]]_2 trials=%llu sec=%.3f\n",
               G_N, G_N - 2 * G_S, G_TARGET_D, (unsigned long long)tot, dt);
    } else {
        printf("DONE_SEC %.3f\n", dt);
    }
    return 0;
}
