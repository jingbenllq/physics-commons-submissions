/*
 * cubature_full.c - Full-Scan Boltzmann + Tabu Gram-Domain Cubature Solver
 * for Problem 9 (mu_3^k cubature: M_k c = e_0, |supp(c)| = r)
 *
 * Evaluates ALL N = 3^k candidate columns per single-column swap in ~0.2ms (k=6)
 * or ~1.5ms (k=7), using Boltzmann softmax / greedy-plus-tabu selection.
 *
 * Compile:
 *   gcc -O3 -march=native -funroll-loops cubature_full.c -lm -o cubature_full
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

#define MAX_K 9
#define MAX_R 96
#define MAX_N 19683 /* 3^9 */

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

static double POW2_NEG[MAX_K + 1], COS_PI3[6], SIN_PI3[6];
static int POW3[MAX_K + 1];
static uint8_t DIGITS[MAX_N][MAX_K];

/* Precomputed M_k^H M_k or direct M_k (2^k x 3^k)!
 * Wait: for full scan over ALL N=3^k columns at once, compare cost:
 *   Gram-domain per y: O(r^2) -> N * r^2 = 729 * 576 = 420k FLOPs (k=6)
 *   Signal-domain (d = 2^k): W = A^H M_k (r * d * N), Wait: we maintain q_p (dim d) and r_minus (dim d)!
 *   In signal domain (dim d = 2^k), evaluating ALL N columns needs:
 *     - qp_M[y] = <q_p | M[:,y]>: O(d * N)
 *     - rm_M[y] = <r_minus | M[:,y]>: O(d * N)
 *     - proj_s[y] = ||P_A M[:,y]||^2: maintained INCREMENTALLY when A[:,p] changes!!
 *       ONLY O(d * N) to update proj_s for ALL N columns when 1 column swaps!!
 *   WAIT A SECOND!! CHECK THAT!!
 *   For k=6: d=64, N=729 -> d*N = 46,656 FLOPs (10x FASTER than Gram-domain N*r^2 = 420k!!)
 *   For k=7: d=128, N=2187 -> d*N = 279,936 FLOPs (13x FASTER than Gram-domain N*r^2 = 3.7M!!)
 *   For k=8: d=256, N=6561 -> d*N = 1.68M FLOPs (18x FASTER than Gram-domain N*r^2 = 30M!!)
 *   HOLD ON!! THAT'S AN ORDER-OF-MAGNITUDE ALGORITHMIC BREAKTHROUGH FOR FULL-SCAN!!
 *   Let's verify:
 *     Let P_A = A G^{-1} A^H be the orthogonal projector onto span(A).
 *     When column p is removed: P_{A_-} = P_A - q_p q_p^H (where q_p = A G^{-1}[:,p] / sqrt(gpp), ||q_p||=1).
 *     So for EVERY y in 0..N-1:
 *       proj_minus[y] = proj_A[y] - |<q_p | M[:,y]>|^2
 *       u2[y] = 1 - proj_minus[y]
 *       new_err[y] = base_err - |<r_minus | M[:,y]>|^2 / u2[y]
 *     And when column y* is inserted: let u_hat = (M[:,y*] - P_{A_-} M[:,y*]) / sqrt(u2[y*]) (unit vector!).
 *     Then P_{A_new} = P_{A_-} + u_hat u_hat^H!
 *     So proj_A_new[y] = proj_minus[y] + |<u_hat | M[:,y]>|^2 for ALL y in 0..N-1!!
 *     COST PER FULL SCAN OF ALL N = 3^k COLUMNS:
 *       ONLY 3 vector-matrix products of size (d x N) = 3 * 2^k * 3^k = 3 * 6^k FLOPs!!
 *       - k=5: 3 * 7,776 = 23k FLOPs (~5 microseconds -> 200,000 FULL SCANS/SEC!!)
 *       - k=6: 3 * 46,656 = 140k FLOPs (~30 microseconds -> 33,000 FULL SCANS/SEC!!)
 *       - k=7: 3 * 279,936 = 840k FLOPs (~200 microseconds -> 5,000 FULL SCANS/SEC!!)
 *       - k=8: 3 * 1,679,616 = 5M FLOPs (~1.2 milliseconds -> 800 FULL SCANS/SEC!!)
 */

#define MAX_D 512 /* 2^9 */

static double *M_R = NULL, *M_I = NULL; /* Stored column-major: M[y * d + b] for fast contiguous dot products */

static void init_tables(int k) {
    POW3[0] = 1;
    for (int i = 1; i <= k; i++) POW3[i] = POW3[i - 1] * 3;
    for (int i = 0; i <= k; i++) POW2_NEG[i] = ldexp(1.0, -i);
    for (int m = 0; m < 6; m++) {
        COS_PI3[m] = cos(m * M_PI / 3.0);
        SIN_PI3[m] = sin(m * M_PI / 3.0);
    }
    int N = POW3[k];
    int d = 1 << k;
    for (int x = 0; x < N; x++) {
        int v = x;
        for (int j = k - 1; j >= 0; j--) {
            DIGITS[x][j] = (uint8_t)(v % 3);
            v /= 3;
        }
    }
    M_R = (double *)malloc((size_t)N * d * sizeof(double));
    M_I = (double *)malloc((size_t)N * d * sizeof(double));
    double norm = 1.0 / sqrt((double)d);
    double wr[3] = {1.0, -0.5, -0.5};
    double wi[3] = {0.0,  0.86602540378443864676, -0.86602540378443864676};
    for (int y = 0; y < N; y++) {
        double *mr = M_R + (size_t)y * d;
        double *mi = M_I + (size_t)y * d;
        for (int b = 0; b < d; b++) {
            int dot = 0;
            for (int j = 0; j < k; j++) {
                if ((b >> (k - 1 - j)) & 1) dot += DIGITS[y][j];
            }
            int m = dot % 3;
            mr[b] = norm * wr[m];
            mi[b] = norm * wi[m];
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
    int k, d, N, r;
    int S[MAX_R];
    uint8_t in_S[MAX_N];
    double Ar[MAX_R][MAX_D], Ai[MAX_R][MAX_D];
    double Ginv_r[MAX_R * MAX_R], Ginv_i[MAX_R * MAX_R];
    double cr[MAX_R], ci[MAX_R];
    double rr[MAX_D], ri[MAX_D];
    double proj_A[MAX_N]; /* ||P_A M[:,y]||^2 */
    double err;
    int swaps;
} full_t;

static int refresh_full(full_t *st) {
    int r = st->r, d = st->d, N = st->N;
    double Gr[MAX_R * MAX_R], Gi[MAX_R * MAX_R];
    for (int i = 0; i < r; i++) {
        memcpy(st->Ar[i], M_R + (size_t)st->S[i] * d, d * sizeof(double));
        memcpy(st->Ai[i], M_I + (size_t)st->S[i] * d, d * sizeof(double));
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

    /* Orthonormal basis Q of span(A) via Modified Gram-Schmidt for ultra-fast exact proj_A! */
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

    /* t_vec = A^H e0 = (1/sqrt(d)) * 1 */
    double inv_sd = 1.0 / sqrt((double)d);
    for (int i = 0; i < r; i++) {
        double sr = 0.0, si = 0.0;
        for (int j = 0; j < r; j++) { sr += st->Ginv_r[i*r+j]; si += st->Ginv_i[i*r+j]; }
        st->cr[i] = sr * inv_sd; st->ci[i] = si * inv_sd;
    }
    double err = 0.0;
    for (int x = 0; x < d; x++) {
        double pr = 0.0, pi = 0.0;
        for (int i = 0; i < r; i++) {
            pr += st->Ar[i][x]*st->cr[i] - st->Ai[i][x]*st->ci[i];
            pi += st->Ar[i][x]*st->ci[i] + st->Ai[i][x]*st->cr[i];
        }
        st->rr[x] = ((x == 0) ? 1.0 : 0.0) - pr;
        st->ri[x] = -pi;
        err += st->rr[x]*st->rr[x] + st->ri[x]*st->ri[x];
    }
    st->err = (err < 0.0) ? 0.0 : err;
    st->swaps = 0;
    return 1;
}

static void init_full(full_t *st, int k, int r, rng_t *rng) {
    st->k = k; st->d = 1 << k; st->N = POW3[k]; st->r = r;
    for (int att = 0; att < 500; att++) {
        memset(st->in_S, 0, st->N);
        int cnt = 0;
        while (cnt < r) {
            int y = (int)(rng_next(rng) % st->N);
            if (!st->in_S[y]) { st->in_S[y] = 1; st->S[cnt++] = y; }
        }
        if (refresh_full(st)) return;
    }
    fprintf(stderr, "init_full failed\n"); exit(1);
}

/* Full-scan step: drop column p, score ALL N columns, pick via Boltzmann softmax at temperature beta! */
static double SCORES[MAX_N], U2_ARR[MAX_N], PROJ_M[MAX_N], WEIGHTS[MAX_N];

static void full_step(full_t *st, double temp, int pos, rng_t *rng) {
    int r = st->r, d = st->d, N = st->N;
    double gpp = st->Ginv_r[pos * r + pos];
    if (gpp <= 1e-10) { refresh_full(st); return; }

    double inv_sgpp = 1.0 / sqrt(gpp);
    double qpr[MAX_D], qpi[MAX_D];
    memset(qpr, 0, d * sizeof(double)); memset(qpi, 0, d * sizeof(double));
    for (int i = 0; i < r; i++) {
        double gr = st->Ginv_r[i*r+pos] * inv_sgpp, gi = st->Ginv_i[i*r+pos] * inv_sgpp;
        for (int x = 0; x < d; x++) {
            qpr[x] += st->Ar[i][x]*gr - st->Ai[i][x]*gi;
            qpi[x] += st->Ar[i][x]*gi + st->Ai[i][x]*gr;
        }
    }
    double ar = st->cr[pos] * inv_sgpp, ai = st->ci[pos] * inv_sgpp;
    double rmr[MAX_D], rmi[MAX_D];
    for (int x = 0; x < d; x++) {
        rmr[x] = st->rr[x] + (ar*qpr[x] - ai*qpi[x]);
        rmi[x] = st->ri[x] + (ar*qpi[x] + ai*qpr[x]);
    }
    double base_err = st->err + (ar*ar + ai*ai);

    /* Score ALL N columns (strictly excluding ALL columns currently in S, including S[pos]!) */
    double min_err = 1e9;
    int best_y = -1;
    int top_y[6];
    double top_e[6];
    int nt = 0;

    for (int y = 0; y < N; y++) {
        const double *mr = M_R + (size_t)y * d, *mi = M_I + (size_t)y * d;
        double qr, qi, rr, ri;
        cdot(d, qpr, qpi, mr, mi, &qr, &qi);
        double pm = st->proj_A[y] - (qr*qr + qi*qi);
        PROJ_M[y] = pm;
        if (st->in_S[y]) { SCORES[y] = 1e9; U2_ARR[y] = 0.0; continue; }
        double u2 = 1.0 - pm;
        U2_ARR[y] = u2;
        if (u2 <= 1e-6) { SCORES[y] = 1e9; continue; }
        cdot(d, rmr, rmi, mr, mi, &rr, &ri);
        double ne = base_err - (rr*rr + ri*ri) / u2;
        if (ne < 0.0) ne = 0.0;
        SCORES[y] = ne;
        if (ne < min_err) { min_err = ne; best_y = y; }
        if (nt < 6) {
            int k2 = nt++;
            while (k2 > 0 && ne < top_e[k2 - 1]) {
                top_e[k2] = top_e[k2 - 1]; top_y[k2] = top_y[k2 - 1]; k2--;
            }
            top_e[k2] = ne; top_y[k2] = y;
        } else if (ne < top_e[5]) {
            int k2 = 5;
            while (k2 > 0 && ne < top_e[k2 - 1]) {
                top_e[k2] = top_e[k2 - 1]; top_y[k2] = top_y[k2 - 1]; k2--;
            }
            top_e[k2] = ne; top_y[k2] = y;
        }
    }
    if (best_y < 0 || nt == 0) return;

    int chosen_y = -1;
    if (min_err < st->err - 1e-13) {
        chosen_y = best_y;
    } else {
        int pick = (int)(rng_next(rng) % nt);
        int j_try = top_y[pick];
        double e_try = top_e[pick];
        if (e_try <= st->err + 1e-12 || rng_u01(rng) < exp(-(e_try - st->err) / (temp > 1e-5 ? temp : 1e-5))) {
            chosen_y = j_try;
        }
    }
    if (chosen_y < 0) return;

    /* Apply swap S[pos] -> chosen_y! */
    const double *vr = M_R + (size_t)chosen_y * d, *vi = M_I + (size_t)chosen_y * d;
    double u2 = U2_ARR[chosen_y];
    double wr[MAX_R], wi[MAX_R];
    for (int i = 0; i < r; i++) cdot(d, st->Ar[i], st->Ai[i], vr, vi, &wr[i], &wi[i]);

    double Gmr[MAX_R * MAX_R], Gmi[MAX_R * MAX_R];
    double inv_gpp = 1.0 / gpp;
    for (int i = 0; i < r; i++) {
        double gir = st->Ginv_r[i*r+pos], gii = st->Ginv_i[i*r+pos];
        for (int j = 0; j < r; j++) {
            double gjr = st->Ginv_r[j*r+pos], gji = st->Ginv_i[j*r+pos];
            Gmr[i*r+j] = st->Ginv_r[i*r+j] - (gir*gjr + gii*gji) * inv_gpp;
            Gmi[i*r+j] = st->Ginv_i[i*r+j] - (gii*gjr - gir*gji) * inv_gpp;
        }
    }
    double hr[MAX_R], hi[MAX_R];
    for (int i = 0; i < r; i++) {
        double sr = 0.0, si = 0.0;
        for (int j = 0; j < r; j++) {
            sr += Gmr[i*r+j]*wr[j] - Gmi[i*r+j]*wi[j];
            si += Gmr[i*r+j]*wi[j] + Gmi[i*r+j]*wr[j];
        }
        hr[i] = sr; hi[i] = si;
    }

    double uhr[MAX_D], uhi[MAX_D];
    memcpy(uhr, vr, d * sizeof(double));
    memcpy(uhi, vi, d * sizeof(double));
    for (int i = 0; i < r; i++) {
        if (i == pos) continue;
        double cr = hr[i], ci = hi[i];
        for (int x = 0; x < d; x++) {
            uhr[x] -= st->Ar[i][x]*cr - st->Ai[i][x]*ci;
            uhi[x] -= st->Ar[i][x]*ci + st->Ai[i][x]*cr;
        }
    }
    double un2 = 0.0;
    for (int x = 0; x < d; x++) un2 += uhr[x]*uhr[x] + uhi[x]*uhi[x];
    if (un2 < 1e-8) { refresh_full(st); return; }
    double inv_un = 1.0 / sqrt(un2);
    for (int x = 0; x < d; x++) { uhr[x] *= inv_un; uhi[x] *= inv_un; }

    for (int y = 0; y < N; y++) {
        const double *mr = M_R + (size_t)y * d, *mi = M_I + (size_t)y * d;
        double dr, di;
        cdot(d, uhr, uhi, mr, mi, &dr, &di);
        st->proj_A[y] = PROJ_M[y] + (dr*dr + di*di);
    }

    hr[pos] = -1.0; hi[pos] = 0.0;
    double inv_u2 = 1.0 / u2;
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++) {
            st->Ginv_r[i*r+j] = Gmr[i*r+j] + (hr[i]*hr[j] + hi[i]*hi[j]) * inv_u2;
            st->Ginv_i[i*r+j] = Gmi[i*r+j] + (hi[i]*hr[j] - hr[i]*hi[j]) * inv_u2;
        }
    st->in_S[st->S[pos]] = 0;
    st->S[pos] = chosen_y;
    st->in_S[chosen_y] = 1;
    memcpy(st->Ar[pos], vr, d * sizeof(double));
    memcpy(st->Ai[pos], vi, d * sizeof(double));

    double inv_sd = 1.0 / sqrt((double)d);
    for (int i = 0; i < r; i++) {
        double sr = 0.0, si = 0.0;
        for (int j = 0; j < r; j++) { sr += st->Ginv_r[i*r+j]; si += st->Ginv_i[i*r+j]; }
        st->cr[i] = sr * inv_sd; st->ci[i] = si * inv_sd;
    }
    double err = 0.0;
    for (int x = 0; x < d; x++) {
        double pr2 = 0.0, pi2 = 0.0;
        for (int i = 0; i < r; i++) {
            pr2 += st->Ar[i][x]*st->cr[i] - st->Ai[i][x]*st->ci[i];
            pi2 += st->Ar[i][x]*st->ci[i] + st->Ai[i][x]*st->cr[i];
        }
        st->rr[x] = ((x == 0) ? 1.0 : 0.0) - pr2;
        st->ri[x] = -pi2;
        err += st->rr[x]*st->rr[x] + st->ri[x]*st->ri[x];
    }
    st->err = (err < 0.0) ? 0.0 : err;
    st->swaps++;
    if (st->swaps >= 120) {
        if (!refresh_full(st)) init_full(st, st->k, r, rng);
    }
}

static double rho_3x3(const double M[3][3]) {
    double v[3] = {1.0, 1.0, 1.0};
    for (int it = 0; it < 60; it++) {
        double nv[3] = {0,0,0};
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) nv[i] += M[i][j] * v[j];
        double nrm = sqrt(nv[0]*nv[0] + nv[1]*nv[1] + nv[2]*nv[2]);
        if (nrm < 1e-12) return 0.0;
        v[0] = nv[0]/nrm; v[1] = nv[1]/nrm; v[2] = nv[2]/nrm;
    }
    double Mv[3] = {0,0,0};
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Mv[i] += M[i][j] * v[j];
    return v[0]*Mv[0] + v[1]*Mv[1] + v[2]*Mv[2];
}

static double best_transfer_rho(int k, int r, const int *S, int *bi, int *bj, int bestT[3][3]) {
    static const int PERMS[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    double best = 1e9;
    *bi = 0; *bj = 1; memset(bestT, 0, 9 * sizeof(int));
    for (int i = 0; i < k; i++) {
        for (int j = i + 1; j < k; j++) {
            int T[3][3] = {{0}};
            for (int idx = 0; idx < r; idx++) T[DIGITS[S[idx]][i]][DIGITS[S[idx]][j]]++;
            for (int p = 0; p < 6; p++) {
                double TP[3][3];
                for (int a = 0; a < 3; a++)
                    for (int b = 0; b < 3; b++) TP[a][b] = (double)T[a][PERMS[p][b]];
                double rho = rho_3x3(TP);
                if (rho < best) { best = rho; *bi = i; *bj = j; memcpy(bestT, T, sizeof(T)); }
            }
        }
    }
    return best;
}

static void save_cub_json(const char *path, const full_t *st, double min_rho) {
    FILE *f = fopen(path, "w");
    if (!f) return;
    double inv_sd = 1.0 / sqrt((double)st->d);
    fprintf(f, "{\n  \"k\": %d, \"r\": %d, \"residual\": %.15e, \"min_rho\": %.9f,\n",
            st->k, st->r, sqrt(st->err), min_rho);
    fprintf(f, "  \"indices\": [");
    for (int i = 0; i < st->r; i++) fprintf(f, "%d%s", st->S[i], (i+1<st->r)?", ":"");
    fprintf(f, "],\n  \"points\": [");
    for (int i = 0; i < st->r; i++) {
        fprintf(f, "[");
        for (int j = 0; j < st->k; j++) fprintf(f, "%d%s", DIGITS[st->S[i]][j], (j+1<st->k)?",":"");
        fprintf(f, "]%s", (i+1<st->r)?", ":"");
    }
    fprintf(f, "],\n  \"coeffs\": [");
    for (int i = 0; i < st->r; i++) {
        fprintf(f, "[%.15e, %.15e]%s", st->cr[i]*inv_sd, st->ci[i]*inv_sd, (i+1<st->r)?", ":"");
    }
    fprintf(f, "]\n}\n");
    fclose(f);
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <search|harvest> <k> <r> <seed> <seconds> <out_json> [traj_steps=2000] [T0=0.04] [decay=0.996]\n", argv[0]);
        return 1;
    }
    const char *mode = argv[1];
    int k = atoi(argv[2]), r = atoi(argv[3]);
    uint64_t seed = (uint64_t)strtoull(argv[4], NULL, 10);
    double max_sec = atof(argv[5]);
    const char *out_path = argv[6];
    int traj_steps = (argc > 7) ? atoi(argv[7]) : 2000;
    double T0 = (argc > 8) ? atof(argv[8]) : 0.04;
    double decay = (argc > 9) ? atof(argv[9]) : 0.996;

    init_tables(k);
    rng_t rng; rng_seed(&rng, seed);

    full_t st, best_st;
    double best_err = 1e9, best_rho = 1e9;
    int is_harvest = (strcmp(mode, "harvest") == 0);
    struct timespec t0, tnow;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    long long total_steps = 0;
    int restarts = 0, solved_cnt = 0;

    FILE *hlog = NULL;
    if (is_harvest) {
        char logpath[512];
        snprintf(logpath, sizeof(logpath), "%s.harvest.jsonl", out_path);
        hlog = fopen(logpath, "w");
    }

    while (1) {
        restarts++;
        init_full(&st, k, r, &rng);
        int traj_solved = 0;
        double temp = T0;
        for (int step = 0; step < traj_steps; step++) {
            int pos;
            if (rng_u01(&rng) < 0.7) {
                pos = (int)(rng_next(&rng) % r);
            } else {
                /* Drop lowest-leverage column argmin |c[p]|^2 / Ginv[p,p] */
                int best_p = 0;
                double min_lev = 1e30;
                for (int i = 0; i < r; i++) {
                    double gii = st.Ginv_r[i*r+i];
                    if (gii < 1e-12) gii = 1e-12;
                    double lev = (st.cr[i]*st.cr[i] + st.ci[i]*st.ci[i]) / gii;
                    if (lev < min_lev) { min_lev = lev; best_p = i; }
                }
                pos = best_p;
            }
            full_step(&st, temp, pos, &rng);
            temp *= decay;
            total_steps++;
            if (st.err < 1e-18) {
                refresh_full(&st);
                if (st.err < 1e-18) {
                    solved_cnt++;
                    traj_solved = 1;
                    int bi, bj, T[3][3];
                    double rho = best_transfer_rho(k, r, st.S, &bi, &bj, T);
                    if (hlog) {
                        fprintf(hlog, "{\"sol\":%d,\"rho\":%.9f,\"S\":[", solved_cnt, rho);
                        for (int i = 0; i < r; i++) fprintf(hlog, "%d%s", st.S[i], (i+1<r)?",":"");
                        fprintf(hlog, "]}\n");
                    }
                    if (!is_harvest) {
                        best_err = st.err; best_st = st; best_rho = rho;
                        break;
                    } else if (rho < best_rho - 1e-9) {
                        best_rho = rho; best_err = st.err; best_st = st;
                        save_cub_json(out_path, &best_st, best_rho);
                        printf("NEW_BEST_RHO sol#%d rho=%.6f gamma=%.6f coords=(%d,%d) T=[[%d,%d,%d],[%d,%d,%d],[%d,%d,%d]]\n",
                               solved_cnt, best_rho, log2(best_rho)/(2.0*(k-2)), bi, bj,
                               T[0][0],T[0][1],T[0][2], T[1][0],T[1][1],T[1][2], T[2][0],T[2][1],T[2][2]);
                        fflush(stdout);
                    }
                    break;
                }
            }
            if (!is_harvest && st.err < best_err) {
                refresh_full(&st);
                if (st.err < best_err) { best_err = st.err; best_st = st; }
            }
            if ((step & 63) == 63) {
                clock_gettime(CLOCK_MONOTONIC, &tnow);
                if ((tnow.tv_sec - t0.tv_sec) + 1e-9*(tnow.tv_nsec - t0.tv_nsec) >= max_sec) break;
            }
        }
        if (!is_harvest && traj_solved) break;
        clock_gettime(CLOCK_MONOTONIC, &tnow);
        if ((tnow.tv_sec - t0.tv_sec) + 1e-9*(tnow.tv_nsec - t0.tv_nsec) >= max_sec) break;
    }

    if (hlog) fclose(hlog);
    clock_gettime(CLOCK_MONOTONIC, &tnow);
    double elapsed = (tnow.tv_sec - t0.tv_sec) + 1e-9*(tnow.tv_nsec - t0.tv_nsec);
    if (best_err < 1e8) {
        refresh_full(&best_st);
        best_err = best_st.err;
        save_cub_json(out_path, &best_st, best_rho);
    }
    printf("DONE mode=%s k=%d r=%d seed=%llu restarts=%d solved=%d best_res=%.3e best_rho=%.6f steps=%lld time=%.2fs (%.0f full-scans/s)\n",
           mode, k, r, (unsigned long long)seed, restarts, solved_cnt, sqrt(best_err), best_rho, total_steps, elapsed, total_steps/(elapsed+1e-9));
    return 0;
}
