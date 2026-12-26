/*
 * cubature_orbit.c - Orbit-Reduced & Imbalance-Biased Full-Scan Cubature Solver
 * for Problem 9 (mu_3^k cubature: M_k c = e_0, |supp(c)| = r)
 *
 * Modes:
 *   1) Orbit-reduced mode (s >= 1 generator vectors in F_3^k):
 *      Restricts support to unions of 3^s-point H-orbits with constant weight per orbit.
 *      Surviving rows: {b in {0,1}^k : b . g_i = 0 mod 3 for all i=1..s}.
 *      Orbit columns:  3^{k-s} coset representatives of F_3^k / H.
 *      Exact O(d_surv * N_orb) incremental-projector full scan!
 *   2) Full-space mode (s = 0), with optional coordinate-imbalance / rho(T_01) bias
 *      for discovering new M_6 (r=24) families with two (6,9,9) coords or rho < 7.925.
 *
 * Usage:
 *   ./cubature_orbit <k> <r_orbits> <max_sec> <seed> <out_json> [gen1,gen2,... | none] [bias_lam] [harvest_flag]
 *
 * Examples:
 *   ./cubature_orbit 6 8 10 42 out.json 122111 0.0 1
 *   ./cubature_orbit 7 13 60 42 out.json 1111122 0.0 1
 *   ./cubature_orbit 8 7 60 42 out.json 10121210,12110210 0.0 1
 *   ./cubature_orbit 6 24 60 42 out.json none 0.002 1
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define MAX_K 10
#define MAX_R 96
#define MAX_D 1024
#define MAX_N 20000 /* max N_orb <= 19683 */

typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl64(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t res = rotl64(r->s[1] * 5, 7) * 9;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl64(r->s[3], 45);
    return res;
}
static void rng_seed(rng_t *r, uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = z ^ (z >> 31);
    }
}
static inline double rng_u01(rng_t *r) {
    return (rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static int K_DIM = 6;
static int N_GENS = 0;
static uint8_t GENS[4][MAX_K];
static int H_SIZE = 1;
static uint8_t H_ELEMS[27][MAX_K]; /* up to s=3 -> 27 elements */

static int D_SURV = 0;
static int SURV_BITS[MAX_D];
static int N_ORB = 0;
static int ORB_REP_IDX[MAX_N];     /* canonical base-3 index of each orbit rep */
static uint8_t ORB_REP_DIG[MAX_N][MAX_K];

static double *M_R = NULL, *M_I = NULL; /* [N_ORB * D_SURV] */

static int pow3_int(int e) { int p = 1; for (int i = 0; i < e; i++) p *= 3; return p; }

static int parse_generators(const char *arg, int k) {
    if (!arg || strcmp(arg, "none") == 0 || strcmp(arg, "-") == 0) {
        N_GENS = 0;
        H_SIZE = 1;
        memset(H_ELEMS[0], 0, k);
        return 1;
    }
    char buf[256];
    strncpy(buf, arg, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';
    N_GENS = 0;
    char *tok = strtok(buf, ",");
    while (tok && N_GENS < 3) {
        if ((int)strlen(tok) != k) {
            fprintf(stderr, "Generator '%s' length != k=%d\n", tok, k);
            return 0;
        }
        for (int j = 0; j < k; j++) {
            int d = tok[j] - '0';
            if (d < 0 || d > 2) return 0;
            GENS[N_GENS][j] = (uint8_t)d;
        }
        N_GENS++;
        tok = strtok(NULL, ",");
    }
    /* Enumerate all distinct elements in span(GENS) over F_3 */
    H_SIZE = 1;
    memset(H_ELEMS[0], 0, k);
    for (int g = 0; g < N_GENS; g++) {
        int cur = H_SIZE;
        for (int m = 1; m <= 2; m++) {
            for (int i = 0; i < cur; i++) {
                uint8_t cand[MAX_K];
                for (int j = 0; j < k; j++) cand[j] = (uint8_t)((H_ELEMS[i][j] + m * GENS[g][j]) % 3);
                int dup = 0;
                for (int u = 0; u < H_SIZE; u++) {
                    if (memcmp(H_ELEMS[u], cand, k) == 0) { dup = 1; break; }
                }
                if (!dup && H_SIZE < 27) {
                    memcpy(H_ELEMS[H_SIZE], cand, k);
                    H_SIZE++;
                }
            }
        }
    }
    return 1;
}

static void init_orbit_matrix(int k) {
    K_DIM = k;
    int full_d = 1 << k;
    int full_N = pow3_int(k);

    /* 1. Surviving rows b in {0,1}^k with b . g_i == 0 mod 3 for all generators */
    D_SURV = 0;
    for (int b = 0; b < full_d; b++) {
        int ok = 1;
        for (int g = 0; g < N_GENS; g++) {
            int dot = 0;
            for (int j = 0; j < k; j++) {
                if ((b >> (k - 1 - j)) & 1) dot += GENS[g][j];
            }
            if (dot % 3 != 0) { ok = 0; break; }
        }
        if (ok) SURV_BITS[D_SURV++] = b;
    }

    /* 2. Canonical coset representatives of F_3^k / H */
    uint8_t *visited = (uint8_t *)calloc((size_t)full_N, 1);
    N_ORB = 0;
    int p3[MAX_K];
    p3[k - 1] = 1;
    for (int j = k - 2; j >= 0; j--) p3[j] = p3[j + 1] * 3;

    for (int x = 0; x < full_N; x++) {
        if (visited[x]) continue;
        uint8_t dig[MAX_K];
        int v = x;
        for (int j = k - 1; j >= 0; j--) { dig[j] = (uint8_t)(v % 3); v /= 3; }
        /* Mark entire orbit */
        for (int h = 0; h < H_SIZE; h++) {
            int idx = 0;
            for (int j = 0; j < k; j++) idx += ((dig[j] + H_ELEMS[h][j]) % 3) * p3[j];
            visited[idx] = 1;
        }
        if (N_ORB >= MAX_N) {
            fprintf(stderr, "ERROR: N_ORB exceeds MAX_N=%d\n", MAX_N);
            exit(1);
        }
        ORB_REP_IDX[N_ORB] = x;
        memcpy(ORB_REP_DIG[N_ORB], dig, k);
        N_ORB++;
    }
    free(visited);

    /* 3. Build normalized surviving-row orbit matrix M_R, M_I [N_ORB x D_SURV] */
    M_R = (double *)malloc((size_t)N_ORB * D_SURV * sizeof(double));
    M_I = (double *)malloc((size_t)N_ORB * D_SURV * sizeof(double));
    double norm = 1.0 / sqrt((double)D_SURV);
    double wr[3] = {1.0, -0.5, -0.5};
    double wi[3] = {0.0,  0.86602540378443864676, -0.86602540378443864676};

    for (int y = 0; y < N_ORB; y++) {
        double *mr = M_R + (size_t)y * D_SURV;
        double *mi = M_I + (size_t)y * D_SURV;
        for (int r_i = 0; r_i < D_SURV; r_i++) {
            int b = SURV_BITS[r_i];
            int dot = 0;
            for (int j = 0; j < k; j++) {
                if ((b >> (k - 1 - j)) & 1) dot += ORB_REP_DIG[y][j];
            }
            int m = dot % 3;
            mr[r_i] = norm * wr[m];
            mi[r_i] = norm * wi[m];
        }
    }
}

static inline void cdot(int d, const double *ar, const double *ai,
                        const double *br, const double *bi,
                        double *outr, double *outi) {
    double sr = 0.0, si = 0.0;
    for (int x = 0; x < d; x++) {
        sr += ar[x]*br[x] + ai[x]*bi[x];
        si += ar[x]*bi[x] - ai[x]*br[x];
    }
    *outr = sr; *outi = si;
}

static int cinv(int r, const double *Ar, const double *Ai, double *Ir, double *Ii) {
    double Mr[MAX_R][2 * MAX_R], Mi[MAX_R][2 * MAX_R];
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++) {
            Mr[i][j] = Ar[i*r+j]; Mi[i][j] = Ai[i*r+j];
            Mr[i][r+j] = (i == j) ? 1.0 : 0.0; Mi[i][r+j] = 0.0;
        }
    for (int col = 0; col < r; col++) {
        int piv = col;
        double best = Mr[col][col]*Mr[col][col] + Mi[col][col]*Mi[col][col];
        for (int row = col + 1; row < r; row++) {
            double v = Mr[row][col]*Mr[row][col] + Mi[row][col]*Mi[row][col];
            if (v > best) { best = v; piv = row; }
        }
        if (best < 1e-18) return 0;
        if (piv != col) {
            for (int j = 0; j < 2 * r; j++) {
                double tr = Mr[col][j]; Mr[col][j] = Mr[piv][j]; Mr[piv][j] = tr;
                double ti = Mi[col][j]; Mi[col][j] = Mi[piv][j]; Mi[piv][j] = ti;
            }
        }
        double pr = Mr[col][col], pi = Mi[col][col];
        double inv_n = 1.0 / (pr*pr + pi*pi);
        double invr = pr * inv_n, invi = -pi * inv_n;
        for (int j = col; j < 2 * r; j++) {
            double xr = Mr[col][j], xi = Mi[col][j];
            Mr[col][j] = xr*invr - xi*invi;
            Mi[col][j] = xr*invi + xi*invr;
        }
        for (int row = 0; row < r; row++) {
            if (row == col) continue;
            double fr = Mr[row][col], fi = Mi[row][col];
            if (fr == 0.0 && fi == 0.0) continue;
            for (int j = col; j < 2 * r; j++) {
                Mr[row][j] -= fr*Mr[col][j] - fi*Mi[col][j];
                Mi[row][j] -= fr*Mi[col][j] + fi*Mr[col][j];
            }
        }
    }
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++) {
            Ir[i*r+j] = Mr[i][r+j]; Ii[i*r+j] = Mi[i][r+j];
        }
    return 1;
}

typedef struct {
    int d, N, r;
    int S[MAX_R];
    uint8_t in_S[MAX_N];
    double Ar[MAX_R][MAX_D], Ai[MAX_R][MAX_D];
    double Ginv_r[MAX_R * MAX_R], Ginv_i[MAX_R * MAX_R];
    double cr[MAX_R], ci[MAX_R];
    double rr[MAX_D], ri[MAX_D];
    double proj_A[MAX_N];
    int hist0[3], hist1[3]; /* coordinate 0 and 1 counts for bias mode */
    double err;
    int swaps;
} full_t;

static int refresh_full(full_t *st) {
    int r = st->r, d = st->d, N = st->N;
    double Gr[MAX_R * MAX_R], Gi[MAX_R * MAX_R];
    for (int u = 0; u < 3; u++) { st->hist0[u] = 0; st->hist1[u] = 0; }
    for (int i = 0; i < r; i++) {
        memcpy(st->Ar[i], M_R + (size_t)st->S[i] * d, d * sizeof(double));
        memcpy(st->Ai[i], M_I + (size_t)st->S[i] * d, d * sizeof(double));
        st->hist0[ORB_REP_DIG[st->S[i]][0]]++;
        st->hist1[ORB_REP_DIG[st->S[i]][1]]++;
    }
    for (int i = 0; i < r; i++) {
        Gr[i*r+i] = 1.0; Gi[i*r+i] = 0.0;
        for (int j = i + 1; j < r; j++) {
            double dr, di;
            cdot(d, st->Ar[i], st->Ai[i], st->Ar[j], st->Ai[j], &dr, &di);
            Gr[i*r+j] = dr; Gi[i*r+j] = di;
            Gr[j*r+i] = dr; Gi[j*r+i] = -di;
        }
    }
    if (!cinv(r, Gr, Gi, st->Ginv_r, st->Ginv_i)) return 0;

    double Qr[MAX_R][MAX_D], Qi[MAX_R][MAX_D];
    for (int i = 0; i < r; i++) {
        memcpy(Qr[i], st->Ar[i], d * sizeof(double));
        memcpy(Qi[i], st->Ai[i], d * sizeof(double));
        for (int j = 0; j < i; j++) {
            double dr, di;
            cdot(d, Qr[j], Qi[j], Qr[i], Qi[i], &dr, &di);
            for (int x = 0; x < d; x++) {
                Qr[i][x] -= dr*Qr[j][x] - di*Qi[j][x];
                Qi[i][x] -= dr*Qi[j][x] + di*Qr[j][x];
            }
        }
        double n2 = 0.0;
        for (int x = 0; x < d; x++) n2 += Qr[i][x]*Qr[i][x] + Qi[i][x]*Qi[i][x];
        if (n2 < 1e-12) return 0;
        double inv = 1.0 / sqrt(n2);
        for (int x = 0; x < d; x++) { Qr[i][x] *= inv; Qi[i][x] *= inv; }
    }
    for (int y = 0; y < N; y++) {
        const double *mr = M_R + (size_t)y * d, *mi = M_I + (size_t)y * d;
        double p = 0.0;
        for (int i = 0; i < r; i++) {
            double dr, di;
            cdot(d, Qr[i], Qi[i], mr, mi, &dr, &di);
            p += dr*dr + di*di;
        }
        st->proj_A[y] = p;
    }

    double inv_sd = 1.0 / sqrt((double)d);
    for (int i = 0; i < r; i++) {
        double sr = 0.0, si = 0.0;
        for (int j = 0; j < r; j++) { sr += st->Ginv_r[i*r+j]; si += st->Ginv_i[i*r+j]; }
        st->cr[i] = sr * inv_sd; st->ci[i] = si * inv_sd;
    }
    memset(st->rr, 0, d * sizeof(double));
    memset(st->ri, 0, d * sizeof(double));
    st->rr[0] = 1.0;
    for (int i = 0; i < r; i++) {
        double cr = st->cr[i], ci = st->ci[i];
        for (int x = 0; x < d; x++) {
            st->rr[x] -= cr * st->Ar[i][x] - ci * st->Ai[i][x];
            st->ri[x] -= cr * st->Ai[i][x] + ci * st->Ar[i][x];
        }
    }
    double e = 0.0;
    for (int x = 0; x < d; x++) e += st->rr[x]*st->rr[x] + st->ri[x]*st->ri[x];
    st->err = e;
    st->swaps = 0;
    return 1;
}

static void init_random(full_t *st, int r, rng_t *rng) {
    st->d = D_SURV; st->N = N_ORB; st->r = r;
    for (int attempt = 0; attempt < 500; attempt++) {
        memset(st->in_S, 0, st->N);
        for (int i = 0; i < r; i++) {
            int y;
            do { y = (int)(rng_next(rng) % st->N); } while (st->in_S[y]);
            st->S[i] = y;
            st->in_S[y] = 1;
        }
        if (refresh_full(st)) return;
    }
    fprintf(stderr, "ERROR: Failed to initialize invertible subset r=%d (d=%d, N=%d)\n", r, D_SURV, N_ORB);
    exit(1);
}

/* Imbalance bonus for M_6 biased mode: rewards coordinates 0 and 1 moving toward (6,9,9) */
static inline double imbalance_penalty(const int h0[3], const int h1[3], int old0, int old1, int new0, int new1) {
    /* For r=24, target variance sum_u (h[u]-8)^2 = (-2)^2 + 1^2 + 1^2 = 6 per coord (total 12).
     * Also penalize any count > 9 (infeasible for M6 since N(5)=15). */
    int c0[3] = {h0[0], h0[1], h0[2]};
    int c1[3] = {h1[0], h1[1], h1[2]};
    c0[old0]--; c0[new0]++;
    c1[old1]--; c1[new1]++;
    double pen = 0.0;
    int v0 = 0, v1 = 0;
    for (int u = 0; u < 3; u++) {
        int d0 = c0[u] - 8, d1 = c1[u] - 8;
        v0 += d0 * d0;
        v1 += d1 * d1;
        if (c0[u] > 9) pen += 20.0 * (c0[u] - 9);
        if (c1[u] > 9) pen += 20.0 * (c1[u] - 9);
    }
    /* Max feasible v0 + v1 = 6 + 6 = 12 */
    pen += (double)(12 - (v0 + v1));
    return pen;
}

static int full_scan_step(full_t *st, double temp, double bias_lam, rng_t *rng) {
    int r = st->r, d = st->d, N = st->N;

    /* Drop lowest-leverage column 30% of the time, else random */
    int pos;
    if (rng_u01(rng) < 0.30) {
        int best_p = 0;
        double min_lev = 1e30;
        for (int i = 0; i < r; i++) {
            double gii = st->Ginv_r[i*r+i];
            if (gii > 1e-12) {
                double lev = (st->cr[i]*st->cr[i] + st->ci[i]*st->ci[i]) / gii;
                if (lev < min_lev) { min_lev = lev; best_p = i; }
            }
        }
        pos = best_p;
    } else {
        pos = (int)(rng_next(rng) % r);
    }

    double gpp = st->Ginv_r[pos*r+pos];
    if (gpp < 1e-12) { refresh_full(st); return 0; }
    double inv_gpp = 1.0 / gpp;
    double inv_sgpp = sqrt(inv_gpp);

    double qpr[MAX_D], qpi[MAX_D];
    memset(qpr, 0, d * sizeof(double));
    memset(qpi, 0, d * sizeof(double));
    for (int i = 0; i < r; i++) {
        double wr = st->Ginv_r[i*r+pos] * inv_sgpp;
        double wi = st->Ginv_i[i*r+pos] * inv_sgpp;
        for (int x = 0; x < d; x++) {
            qpr[x] += wr * st->Ar[i][x] - wi * st->Ai[i][x];
            qpi[x] += wr * st->Ai[i][x] + wi * st->Ar[i][x];
        }
    }

    double cpr = st->cr[pos], cpi = st->ci[pos];
    double scale_r = cpr * inv_sgpp, scale_i = cpi * inv_sgpp;
    double rmr[MAX_D], rmi[MAX_D];
    for (int x = 0; x < d; x++) {
        rmr[x] = st->rr[x] + (scale_r * qpr[x] - scale_i * qpi[x]);
        rmi[x] = st->ri[x] + (scale_r * qpi[x] + scale_i * qpr[x]);
    }
    double base_err = st->err + (cpr*cpr + cpi*cpi) * inv_gpp;

    static double new_err[MAX_N];
    static double new_u2[MAX_N];
    int top_idx[8];
    double top_score[8];
    for (int t = 0; t < 8; t++) { top_idx[t] = -1; top_score[t] = 1e30; }

    int old_y = st->S[pos];
    int old0 = ORB_REP_DIG[old_y][0], old1 = ORB_REP_DIG[old_y][1];
    double cur_score = st->err;
    if (bias_lam > 0.0) cur_score += bias_lam * imbalance_penalty(st->hist0, st->hist1, old0, old1, old0, old1);

    for (int y = 0; y < N; y++) {
        if (st->in_S[y]) { new_err[y] = 1e30; new_u2[y] = 0.0; continue; }
        const double *mr = M_R + (size_t)y * d;
        const double *mi = M_I + (size_t)y * d;
        double qdr = 0.0, qdi = 0.0, rdr = 0.0, rdi = 0.0;
        for (int x = 0; x < d; x++) {
            double rx = mr[x], ix = mi[x];
            qdr += qpr[x]*rx + qpi[x]*ix;
            qdi += qpr[x]*ix - qpi[x]*rx;
            rdr += rmr[x]*rx + rmi[x]*ix;
            rdi += rmr[x]*ix - rmi[x]*rx;
        }
        double pm = st->proj_A[y] - (qdr*qdr + qdi*qdi);
        double u2 = 1.0 - pm;
        if (u2 < 1e-6) { new_err[y] = 1e30; new_u2[y] = 0.0; continue; }
        double e = base_err - (rdr*rdr + rdi*rdi) / u2;
        if (e < 0.0) e = 0.0;
        new_err[y] = e;
        new_u2[y] = u2;
        double sc = e;
        if (bias_lam > 0.0) {
            sc += bias_lam * imbalance_penalty(st->hist0, st->hist1, old0, old1, ORB_REP_DIG[y][0], ORB_REP_DIG[y][1]);
        }
        if (sc < top_score[7]) {
            int ins = 7;
            while (ins > 0 && sc < top_score[ins - 1]) {
                top_score[ins] = top_score[ins - 1];
                top_idx[ins] = top_idx[ins - 1];
                ins--;
            }
            top_score[ins] = sc;
            top_idx[ins] = y;
        }
    }

    if (top_idx[0] < 0) return 0;

    int y_star = -1;
    if (top_score[0] < cur_score - 1e-13) {
        y_star = top_idx[0];
    } else if (temp > 1e-9) {
        int n_cand = 0;
        for (int t = 0; t < 6; t++) if (top_idx[t] >= 0) n_cand++;
        if (n_cand == 0) return 0;
        int pick = top_idx[rng_next(rng) % n_cand];
        double de = top_score[0] < 1e20 ? (new_err[pick] - st->err) : 1e20;
        if (bias_lam > 0.0) {
            double sc_pick = new_err[pick] + bias_lam * imbalance_penalty(st->hist0, st->hist1, old0, old1, ORB_REP_DIG[pick][0], ORB_REP_DIG[pick][1]);
            de = sc_pick - cur_score;
        }
        if (de <= 0.0 || rng_u01(rng) < exp(-de / temp)) {
            y_star = pick;
        } else {
            return 0;
        }
    } else {
        return 0;
    }

    /* Update S, hist0, hist1, A, Ginv, proj_A, c, r */
    st->in_S[old_y] = 0;
    st->in_S[y_star] = 1;
    st->S[pos] = y_star;
    st->hist0[old0]--; st->hist0[ORB_REP_DIG[y_star][0]]++;
    st->hist1[old1]--; st->hist1[ORB_REP_DIG[y_star][1]]++;

    double bvr[MAX_R], bvi[MAX_R];
    const double *myr = M_R + (size_t)y_star * d;
    const double *myi = M_I + (size_t)y_star * d;
    for (int i = 0; i < r; i++) {
        if (i == pos) { bvr[i] = 0.0; bvi[i] = 0.0; }
        else cdot(d, st->Ar[i], st->Ai[i], myr, myi, &bvr[i], &bvi[i]);
    }
    double gpr[MAX_R], gpi[MAX_R];
    for (int i = 0; i < r; i++) { gpr[i] = st->Ginv_r[i*r+pos]; gpi[i] = st->Ginv_i[i*r+pos]; }

    double uhat_r[MAX_D], uhat_i[MAX_D];
    memcpy(uhat_r, myr, d * sizeof(double));
    memcpy(uhat_i, myi, d * sizeof(double));

    double dr[MAX_R], di[MAX_R];
    for (int i = 0; i < r; i++) {
        if (i == pos) { dr[i] = 0.0; di[i] = 0.0; continue; }
        double sr = 0.0, si = 0.0;
        for (int j = 0; j < r; j++) {
            if (j == pos) continue;
            double mij_r = st->Ginv_r[i*r+j] - (gpr[i]*gpr[j] + gpi[i]*gpi[j]) * inv_gpp;
            double mij_i = st->Ginv_i[i*r+j] - (gpi[i]*gpr[j] - gpr[i]*gpi[j]) * inv_gpp;
            sr += mij_r * bvr[j] - mij_i * bvi[j];
            si += mij_r * bvi[j] + mij_i * bvr[j];
        }
        dr[i] = sr; di[i] = si;
        for (int x = 0; x < d; x++) {
            uhat_r[x] -= sr * st->Ar[i][x] - si * st->Ai[i][x];
            uhat_i[x] -= sr * st->Ai[i][x] + si * st->Ar[i][x];
        }
    }
    double u2 = 0.0;
    for (int x = 0; x < d; x++) u2 += uhat_r[x]*uhat_r[x] + uhat_i[x]*uhat_i[x];
    if (u2 < 1e-8) { refresh_full(st); return 1; }
    double inv_u2 = 1.0 / u2;
    double inv_su2 = sqrt(inv_u2);
    for (int x = 0; x < d; x++) { uhat_r[x] *= inv_su2; uhat_i[x] *= inv_su2; }

    for (int y = 0; y < N; y++) {
        const double *mr = M_R + (size_t)y * d;
        const double *mi = M_I + (size_t)y * d;
        double qdr = 0.0, qdi = 0.0, udr = 0.0, udi = 0.0;
        for (int x = 0; x < d; x++) {
            double rx = mr[x], ix = mi[x];
            qdr += qpr[x]*rx + qpi[x]*ix;
            qdi += qpr[x]*ix - qpi[x]*rx;
            udr += uhat_r[x]*rx + uhat_i[x]*ix;
            udi += uhat_r[x]*ix - uhat_i[x]*rx;
        }
        st->proj_A[y] += (udr*udr + udi*udi) - (qdr*qdr + qdi*qdi);
    }

    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++) {
            if (i == pos && j == pos) {
                st->Ginv_r[i*r+j] = inv_u2; st->Ginv_i[i*r+j] = 0.0;
            } else if (i == pos) {
                st->Ginv_r[i*r+j] = -dr[j] * inv_u2; st->Ginv_i[i*r+j] =  di[j] * inv_u2;
            } else if (j == pos) {
                st->Ginv_r[i*r+j] = -dr[i] * inv_u2; st->Ginv_i[i*r+j] = -di[i] * inv_u2;
            } else {
                double mij_r = st->Ginv_r[i*r+j] - (gpr[i]*gpr[j] + gpi[i]*gpi[j]) * inv_gpp;
                double mij_i = st->Ginv_i[i*r+j] - (gpi[i]*gpr[j] - gpr[i]*gpi[j]) * inv_gpp;
                st->Ginv_r[i*r+j] = mij_r + (dr[i]*dr[j] + di[i]*di[j]) * inv_u2;
                st->Ginv_i[i*r+j] = mij_i + (di[i]*dr[j] - dr[i]*di[j]) * inv_u2;
            }
        }
    }
    memcpy(st->Ar[pos], myr, d * sizeof(double));
    memcpy(st->Ai[pos], myi, d * sizeof(double));

    double inv_sd = 1.0 / sqrt((double)d);
    for (int i = 0; i < r; i++) {
        double sr = 0.0, si = 0.0;
        for (int j = 0; j < r; j++) { sr += st->Ginv_r[i*r+j]; si += st->Ginv_i[i*r+j]; }
        st->cr[i] = sr * inv_sd; st->ci[i] = si * inv_sd;
    }
    memset(st->rr, 0, d * sizeof(double));
    memset(st->ri, 0, d * sizeof(double));
    st->rr[0] = 1.0;
    for (int i = 0; i < r; i++) {
        double cr = st->cr[i], ci = st->ci[i];
        for (int x = 0; x < d; x++) {
            st->rr[x] -= cr * st->Ar[i][x] - ci * st->Ai[i][x];
            st->ri[x] -= cr * st->Ai[i][x] + ci * st->Ar[i][x];
        }
    }
    double e = 0.0;
    for (int x = 0; x < d; x++) e += st->rr[x]*st->rr[x] + st->ri[x]*st->ri[x];
    st->err = e;
    st->swaps++;
    if (st->swaps >= 400) refresh_full(st);
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <k> <r_orbits> <max_sec> <seed> <out_json> [gens|none] [bias_lam] [harvest]\n", argv[0]);
        return 1;
    }
    int k = atoi(argv[1]);
    int r = atoi(argv[2]);
    double max_sec = atof(argv[3]);
    uint64_t seed = strtoull(argv[4], NULL, 10);
    const char *out_path = argv[5];
    const char *gen_arg = (argc > 6) ? argv[6] : "none";
    double bias_lam = (argc > 7) ? atof(argv[7]) : 0.0;
    int harvest = (argc > 8) ? atoi(argv[8]) : 0;

    if (!parse_generators(gen_arg, k)) {
        fprintf(stderr, "Invalid generators: %s\n", gen_arg);
        return 1;
    }
    init_orbit_matrix(k);
    fprintf(stderr, "[orbit] k=%d gens=%s |H|=%d -> D_surv=%d (of %d) N_orb=%d r_orb=%d (total pts=%d) bias=%.4f\n",
            k, gen_arg, H_SIZE, D_SURV, 1 << k, N_ORB, r, r * H_SIZE, bias_lam);

    rng_t rng; rng_seed(&rng, seed);
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    full_t st;
    double best_res = 1e30;
    int best_S[MAX_R];
    long long total_scans = 0;
    int restarts = 0, sols_found = 0;
    FILE *hf = NULL;
    if (harvest) {
        char hpath[512];
        snprintf(hpath, sizeof(hpath), "%s.harvest.jsonl", out_path);
        hf = fopen(hpath, "w");
    }

    int steps_per_restart = (N_ORB <= 800) ? 3500 : ((N_ORB <= 2500) ? 5000 : 7000);
    while (1) {
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double el = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        if (el >= max_sec) break;

        init_random(&st, r, &rng);
        restarts++;
        double T = 0.04;
        int solved = 0;
        for (int step = 0; step < steps_per_restart; step++) {
            /* In bias mode, anneal bias_lam down to 0 in last 25% of steps so exact solutions snap cleanly */
            double cur_lam = bias_lam;
            if (bias_lam > 0.0) {
                if (step > (int)(0.75 * steps_per_restart)) cur_lam = 0.0;
                else if (step > (int)(0.50 * steps_per_restart)) cur_lam = bias_lam * 0.25;
            }
            full_scan_step(&st, T, cur_lam, &rng);
            total_scans++;
            T *= 0.996;
            if (T < 1e-5) T = 0.02;
            if (st.err < 1e-18) {
                refresh_full(&st);
                if (st.err < 1e-18) { solved = 1; break; }
            }
            if ((step & 255) == 0) {
                clock_gettime(CLOCK_MONOTONIC, &t1);
                double el2 = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
                if (el2 >= max_sec) break;
            }
        }
        double res = sqrt(st.err > 0.0 ? st.err : 0.0);
        if (res < best_res) {
            best_res = res;
            memcpy(best_S, st.S, r * sizeof(int));
        }
        if (solved) {
            sols_found++;
            if (hf) {
                fprintf(hf, "{\"sol\":%d,\"gens\":\"%s\",\"H_size\":%d,\"k\":%d,\"r_orb\":%d,\"res\":%.3e,\"orb_reps\":[",
                        sols_found, gen_arg, H_SIZE, k, r, res);
                for (int i = 0; i < r; i++) fprintf(hf, "%s%d", i ? "," : "", ORB_REP_IDX[st.S[i]]);
                fprintf(hf, "]}\n");
                fflush(hf);
            }
            if (!harvest) break;
        }
    }

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    if (hf) fclose(hf);

    FILE *fp = fopen(out_path, "w");
    if (fp) {
        fprintf(fp, "{\n  \"k\": %d, \"gens\": \"%s\", \"H_size\": %d, \"D_surv\": %d, \"N_orb\": %d,\n",
                k, gen_arg, H_SIZE, D_SURV, N_ORB);
        fprintf(fp, "  \"r_orb\": %d, \"total_pts\": %d, \"bias_lam\": %.6f,\n", r, r * H_SIZE, bias_lam);
        fprintf(fp, "  \"best_res\": %.10e, \"sols_found\": %d, \"restarts\": %d,\n",
                best_res, sols_found, restarts);
        fprintf(fp, "  \"total_scans\": %lld, \"elapsed_sec\": %.2f, \"scans_per_sec\": %.1f,\n",
                total_scans, el, total_scans / (el > 1e-6 ? el : 1e-6));
        fprintf(fp, "  \"best_orb_reps\": [");
        for (int i = 0; i < r; i++) fprintf(fp, "%s%d", i ? "," : "", ORB_REP_IDX[best_S[i]]);
        fprintf(fp, "]\n}\n");
        fclose(fp);
    }
    fprintf(stderr, "[DONE] k=%d gens=%s r_orb=%d (%d pts) sols=%d best_res=%.3e restarts=%d scans=%lld (%.1f/s)\n",
            k, gen_arg, r, r * H_SIZE, sols_found, best_res, restarts, total_scans, total_scans / (el > 1e-6 ? el : 1e-6));
    return 0;
}
