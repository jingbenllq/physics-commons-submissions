// 3D Conservative Special-Relativistic Radiation-Hydrodynamics + Exact 3D TT Tensor GW Shock-Damping Solver
// For OpenRSI Physics Commons PC-003782 (Revision-2: Direct 3D TT GW shock damping vs. stronger 1D slab limit)
//
// Solves conservative 3D special-relativistic radiation hydrodynamics (p = e/3, c_s = 1/sqrt(3)):
//   U_0 = E = (4/3) e W^2 - (1/3) e
//   U_i = S_i = (4/3) e W^2 v_i
//   F^j_0 = S_j,   F^j_i = (4/3) e W^2 v_i v_j + (1/3) e delta^j_i
// using 3D unsplit MUSCL-Hancock (MC limiter) + HLL approximate Riemann solver + TVD-RK2,
// with Strang-split monochromatic Hawking energy injection from a 3D isotropic multi-axis PBH overdensity field:
//   rho_PBH(x, y, z, t) = rho_bar * P_3D(x, y, z) * (1 - t/t_eva)^(1/3),
// paired against the EXACT 3D linear acoustic evolution of the IDENTICAL 3D PBH density field P_3D(x, y, z)!
//
// Crucially, BOTH the full 3D nonlinear relativistic radiation fluid and the 3D linear acoustic fluid source the
// EXACT 3D transverse-traceless (TT) tensor wave equation in Fourier space:
//   h_ij''(k) + k^2 h_ij(k) = 4 Lambda_{ij}^{kl}(k) [ (4/3) W^2 e v_k v_l ]_k   (normalized to mean radiation energy)
// via exact 2nd-order Duhamel integration, directly measuring:
//   - 3D nonlinear vs. linear fundamental acoustic amplitude ratio A_1^{3D,NL} / A_1^{3D,lin}
//   - 3D vorticity kinetic energy fraction (baroclinic/oblique-shock rotational cascade absent in 1D!)
//   - Actual 3D TT gravitational-wave suppression ratio Omega_GW^{3D,NL} / Omega_GW^{3D,lin}
// directly measuring 3D relativistic shock damping and oblique-shock vortical cascade alongside the stronger 1D slab limit.
//
// Compile: g++ -O3 -fopenmp -std=c++17 pc3782_radhydro_3d.cpp -o pc3782_radhydro_3d -lm

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <complex>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

using cpx = std::complex<double>;

static void fft1d(std::vector<cpx>& a, bool invert) {
    int n = (int)a.size();
    if (n <= 1) return;
    if ((n & (n - 1)) == 0) {
        for (int i = 1, j = 0; i < n; ++i) {
            int bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) std::swap(a[i], a[j]);
        }
        for (int len = 2; len <= n; len <<= 1) {
            double ang = 2.0 * M_PI / len * (invert ? 1.0 : -1.0);
            cpx wlen(std::cos(ang), std::sin(ang));
            for (int i = 0; i < n; i += len) {
                cpx w(1.0, 0.0);
                int half = len >> 1;
                for (int j = 0; j < half; ++j) {
                    cpx u = a[i + j];
                    cpx v = a[i + j + half] * w;
                    a[i + j] = u + v;
                    a[i + j + half] = u - v;
                    w *= wlen;
                }
            }
        }
        if (invert) {
            double inv_n = 1.0 / n;
            for (int i = 0; i < n; ++i) a[i] *= inv_n;
        }
        return;
    }
    if (n % 3 == 0) {
        int m = n / 3;
        std::vector<cpx> a0(m), a1(m), a2(m);
        for (int i = 0; i < m; ++i) {
            a0[i] = a[3 * i];
            a1[i] = a[3 * i + 1];
            a2[i] = a[3 * i + 2];
        }
        fft1d(a0, invert);
        fft1d(a1, invert);
        fft1d(a2, invert);
        double sgn = invert ? 1.0 : -1.0;
        cpx w3_1(std::cos(sgn * 2.0 * M_PI / 3.0), std::sin(sgn * 2.0 * M_PI / 3.0));
        cpx w3_2(std::cos(sgn * 4.0 * M_PI / 3.0), std::sin(sgn * 4.0 * M_PI / 3.0));
        double scale = invert ? (1.0 / 3.0) : 1.0;
        for (int k = 0; k < m; ++k) {
            double ang = sgn * 2.0 * M_PI * k / n;
            cpx tw1(std::cos(ang), std::sin(ang));
            cpx tw2 = tw1 * tw1;
            cpx y0 = a0[k], y1 = a1[k] * tw1, y2 = a2[k] * tw2;
            a[k]         = (y0 + y1 + y2) * scale;
            a[k + m]     = (y0 + y1 * w3_1 + y2 * w3_2) * scale;
            a[k + 2 * m] = (y0 + y1 * w3_2 + y2 * w3_1) * scale;
        }
        return;
    }
    std::fprintf(stderr, "ERROR: fft1d requires N = 2^a * 3^b (got %d)\n", n);
    std::exit(2);
}

static void fft3d(std::vector<cpx>& data, int N, bool invert) {
    #pragma omp parallel if(N >= 32)
    {
        std::vector<cpx> buf(N);
        #pragma omp for schedule(static)
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y) {
                int base = (x * N + y) * N;
                for (int z = 0; z < N; ++z) buf[z] = data[base + z];
                fft1d(buf, invert);
                for (int z = 0; z < N; ++z) data[base + z] = buf[z];
            }
        #pragma omp for schedule(static)
        for (int x = 0; x < N; ++x)
            for (int z = 0; z < N; ++z) {
                for (int y = 0; y < N; ++y) buf[y] = data[(x * N + y) * N + z];
                fft1d(buf, invert);
                for (int y = 0; y < N; ++y) data[(x * N + y) * N + z] = buf[y];
            }
        #pragma omp for schedule(static)
        for (int y = 0; y < N; ++y)
            for (int z = 0; z < N; ++z) {
                for (int x = 0; x < N; ++x) buf[x] = data[(x * N + y) * N + z];
                fft1d(buf, invert);
                for (int x = 0; x < N; ++x) data[(x * N + y) * N + z] = buf[x];
            }
    }
}

inline int id3(int x, int y, int z, int N) { return (x * N + y) * N + z; }
inline int ksgn(int i, int N) { return (i <= N / 2) ? i : (i - N); }

struct Prim3 { double e, vx, vy, vz, W2; };

// Exact analytic conservative-to-primitive inversion for 3D ultrarelativistic EOS p = e/3:
//   E = e (3 + v^2) / (3 (1 - v^2)),  |S| = 4 e |v| / (3 (1 - v^2))
//   r = |S|/E = 4 |v| / (3 + v^2)  =>  |v| = (2 - sqrt(4 - 3 r^2)) / r
static inline Prim3 cons_to_prim3(double E, double Sx, double Sy, double Sz) {
    E = std::max(E, 1e-14);
    double Smag = std::sqrt(Sx*Sx + Sy*Sy + Sz*Sz);
    double maxS = 0.99999 * E;
    double scale = (Smag > maxS) ? (maxS / Smag) : 1.0;
    Sx *= scale; Sy *= scale; Sz *= scale; Smag *= scale;
    double r = Smag / E;
    double vmag = (r > 1e-12) ? ((2.0 - std::sqrt(std::max(0.0, 4.0 - 3.0 * r * r))) / r) : (0.75 * r);
    vmag = std::min(vmag, 0.9999);
    double inv_S = (Smag > 1e-30) ? (vmag / Smag) : 0.0;
    double vx = Sx * inv_S, vy = Sy * inv_S, vz = Sz * inv_S;
    double v2 = vmag * vmag;
    double W2 = 1.0 / (1.0 - v2);
    double e = E * 3.0 * (1.0 - v2) / (3.0 + v2);
    return {std::max(e, 1e-14), vx, vy, vz, W2};
}

static inline double mc_lim(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    double s = (a > 0.0) ? 1.0 : -1.0;
    return s * std::min({2.0 * std::abs(a), 2.0 * std::abs(b), 0.5 * std::abs(a + b)});
}

// Relativistic wave speeds along direction d with normal velocity vn and total speed squared v2 (c_s^2 = 1/3)
static inline void char_speeds_3d(double vn, double v2, double& lm, double& lp) {
    const double cs2 = 1.0 / 3.0;
    double disc = cs2 * (1.0 - v2) * (1.0 - v2 * cs2 - vn * vn * (1.0 - cs2));
    double sdisc = std::sqrt(std::max(0.0, disc));
    double den = 1.0 - v2 * cs2;
    lp = (vn * (1.0 - cs2) + sdisc) / den;
    lm = (vn * (1.0 - cs2) - sdisc) / den;
}

static inline void hll_flux_dir(double eL, double vxL, double vyL, double vzL,
                                double eR, double vxR, double vyR, double vzR,
                                int dir, double& fE, double& fSx, double& fSy, double& fSz) {
    double v2L = std::min(0.999, vxL*vxL + vyL*vyL + vzL*vzL);
    double v2R = std::min(0.999, vxR*vxR + vyR*vyR + vzR*vzR);
    double W2L = 1.0 / (1.0 - v2L), W2R = 1.0 / (1.0 - v2R);
    double hL = (4.0 / 3.0) * eL * W2L, hR = (4.0 / 3.0) * eR * W2R;
    double pL = eL / 3.0, pR = eR / 3.0;

    double UL[4] = {hL - pL, hL * vxL, hL * vyL, hL * vzL};
    double UR[4] = {hR - pR, hR * vxR, hR * vyR, hR * vzR};
    double vnL = (dir == 0) ? vxL : ((dir == 1) ? vyL : vzL);
    double vnR = (dir == 0) ? vxR : ((dir == 1) ? vyR : vzR);
    double FL[4] = {hL * vnL, hL * vxL * vnL + (dir == 0 ? pL : 0.0),
                              hL * vyL * vnL + (dir == 1 ? pL : 0.0),
                              hL * vzL * vnL + (dir == 2 ? pL : 0.0)};
    double FR[4] = {hR * vnR, hR * vxR * vnR + (dir == 0 ? pR : 0.0),
                              hR * vyR * vnR + (dir == 1 ? pR : 0.0),
                              hR * vzR * vnR + (dir == 2 ? pR : 0.0)};
    double lmL, lpL, lmR, lpR;
    char_speeds_3d(vnL, v2L, lmL, lpL);
    char_speeds_3d(vnR, v2R, lmR, lpR);
    double sL = std::min({0.0, lmL, lmR});
    double sR = std::max({0.0, lpL, lpR});
    double F[4];
    if (sL >= 0.0) {
        for (int m = 0; m < 4; ++m) F[m] = FL[m];
    } else if (sR <= 0.0) {
        for (int m = 0; m < 4; ++m) F[m] = FR[m];
    } else {
        double inv = 1.0 / (sR - sL);
        for (int m = 0; m < 4; ++m) F[m] = (sR * FL[m] - sL * FR[m] + sL * sR * (UR[m] - UL[m])) * inv;
    }
    fE = F[0]; fSx = F[1]; fSy = F[2]; fSz = F[3];
}

struct Res3D {
    double delta_pbh;
    double k_over_keva;
    double max_dr_nl;
    double max_v_nl;
    double A1_nl;
    double A1_lin;
    double ratio_A1;
    double vort_ke_frac;        // rotational / total kinetic energy fraction (purely 3D shock vorticity!)
    double om_gw_3d_nl;         // actual integrated 3D TT GW energy density (nonlinear fluid)
    double om_gw_3d_lin;        // actual integrated 3D TT GW energy density (linear fluid)
    double ratio_om_gw_3d;      // ACTUAL 3D TT GW suppression ratio Omega_GW^{3D,NL} / Omega_GW^{3D,lin}
    double ratio_om_gw_peak_k;  // 3D TT GW suppression ratio specifically at resonant peak shell k ~ (2/sqrt(3)) k0
};

static Res3D run_3d_case(double delta_pbh, double k_over_keva, int N) {
    int N3 = N * N * N;
    double L = 1.0;
    double dx = L / N;
    double k0 = 2.0 * M_PI / L;
    double t_eva = (2.0 / 3.0) * k_over_keva / k0;
    double T_ac = 2.0 * M_PI / (k0 / std::sqrt(3.0));
    double t_end = t_eva + 5.0 * T_ac; // 5 full acoustic periods in RD tail (2 shock-steepening + 3 measurement)

    // Construct strictly positive 3D isotropic multi-axis PBH halo profile with exact peak contrast delta_pbh
    // and non-collinear wavevectors (k_x, k_y, k_z) so 3D TT GWs are directly sourced!
    //   P(x,y,z) = exp(alpha * (cos(k0 x) + cos(k0 y) + cos(k0 z) + 0.5*cos(k0(x+y)) + 0.5*cos(k0(y-z)) + 0.5*cos(k0(z-x)))) / Z
    std::vector<double> raw_field(N3);
    for (int ix = 0; ix < N; ++ix) {
        double x = (ix + 0.5) * dx;
        for (int iy = 0; iy < N; ++iy) {
            double y = (iy + 0.5) * dx;
            for (int iz = 0; iz < N; ++iz) {
                double z = (iz + 0.5) * dx;
                raw_field[id3(ix, iy, iz, N)] =
                    std::cos(k0 * x) + std::cos(k0 * y) + std::cos(k0 * z)
                    + 0.45 * std::cos(k0 * (x + y)) + 0.45 * std::cos(k0 * (y - z)) + 0.45 * std::cos(k0 * (z - x));
            }
        }
    }
    // Solve max(exp(alpha * raw)/mean) - 1 = delta_pbh by bisection
    double lo = 0.0, hi = 25.0;
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lo + hi);
        double mx = -1e30, sm = 0.0;
        for (int i = 0; i < N3; ++i) {
            double v = std::exp(mid * raw_field[i]);
            sm += v;
            if (v > mx) mx = v;
        }
        double peak = mx / (sm / N3) - 1.0;
        if (peak < delta_pbh) lo = mid; else hi = mid;
    }
    double alpha = 0.5 * (lo + hi);
    std::vector<double> profile(N3);
    double pmean = 0.0;
    for (int i = 0; i < N3; ++i) { profile[i] = std::exp(alpha * raw_field[i]); pmean += profile[i]; }
    pmean /= N3;
    for (int i = 0; i < N3; ++i) profile[i] /= pmean;

    // Precompute FFT of profile for EXACT paired 3D linear acoustic evolution!
    std::vector<cpx> prof_k(N3), cbuf(N3);
    for (int i = 0; i < N3; ++i) prof_k[i] = cpx(profile[i] - 1.0, 0.0);
    fft3d(prof_k, N, false);

    // Precompute k-vectors
    std::vector<double> k1d(N), k2_g(N3), km_g(N3);
    for (int i = 0; i < N; ++i) k1d[i] = ksgn(i, N) * k0;
    for (int ix = 0; ix < N; ++ix)
        for (int iy = 0; iy < N; ++iy)
            for (int iz = 0; iz < N; ++iz) {
                int id = id3(ix, iy, iz, N);
                k2_g[id] = k1d[ix]*k1d[ix] + k1d[iy]*k1d[iy] + k1d[iz]*k1d[iz];
                km_g[id] = std::sqrt(k2_g[id]);
            }

    // Nonlinear 3D conservative variables
    double e_bg_init = 1e-4;
    std::vector<double> E(N3, e_bg_init), Sx(N3, 0.0), Sy(N3, 0.0), Sz(N3, 0.0);
    std::vector<double> E1(N3), Sx1(N3), Sy1(N3), Sz1(N3);
    std::vector<double> dE1(N3), dSx1(N3), dSy1(N3), dSz1(N3);
    std::vector<double> dE2(N3), dSx2(N3), dSy2(N3), dSz2(N3);
    std::vector<double> pe(N3), pvx(N3), pvy(N3), pvz(N3), pW2(N3);

    // Exact linear 3D Fourier acoustic variables: e_lin_k(k), th_lin_k(k) = div(S_lin)
    // d_t e_lin = -th_lin + dM/dt * prof_k,   d_t th_lin = (k^2/3) e_lin
    std::vector<cpx> elin_k(N3, cpx(0.0, 0.0)), thlin_k(N3, cpx(0.0, 0.0));
    std::vector<double> vx_lin(N3), vy_lin(N3), vz_lin(N3);

    // Exact 3D TT tensor modes h_ij(k), hp_ij(k) for BOTH nonlinear fluid and linear fluid!
    std::vector<std::vector<cpx>> h_nl(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> hp_nl(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> h_ln(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> hp_ln(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> Fnl_prev(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> Fnl_curr(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> Fln_prev(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> Fln_curr(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> S_k(6, std::vector<cpx>(N3));

    auto compute_rhs_3d = [&](const std::vector<double>& Ein,
                              const std::vector<double>& Sxin, const std::vector<double>& Syin, const std::vector<double>& Szin,
                              std::vector<double>& dE, std::vector<double>& dSx, std::vector<double>& dSy, std::vector<double>& dSz) {
        #pragma omp parallel for schedule(static) if(N >= 32)
        for (int i = 0; i < N3; ++i) {
            Prim3 p = cons_to_prim3(Ein[i], Sxin[i], Syin[i], Szin[i]);
            pe[i] = p.e; pvx[i] = p.vx; pvy[i] = p.vy; pvz[i] = p.vz; pW2[i] = p.W2;
            dE[i] = 0.0; dSx[i] = 0.0; dSy[i] = 0.0; dSz[i] = 0.0;
        }
        double inv_dx = 1.0 / dx;
        // Directional face-flux sweeps (X, Y, Z) with MC-limited MUSCL reconstruction + HLL Riemann solver
        for (int dir = 0; dir < 3; ++dir) {
            #pragma omp parallel for schedule(static) if(N >= 32)
            for (int ix = 0; ix < N; ++ix) {
                for (int iy = 0; iy < N; ++iy) {
                    for (int iz = 0; iz < N; ++iz) {
                        int i0 = id3(ix, iy, iz, N);
                        int im = (dir == 0) ? id3((ix-1+N)%N, iy, iz, N) : ((dir == 1) ? id3(ix, (iy-1+N)%N, iz, N) : id3(ix, iy, (iz-1+N)%N, N));
                        int ip = (dir == 0) ? id3((ix+1)%N, iy, iz, N)   : ((dir == 1) ? id3(ix, (iy+1)%N, iz, N)   : id3(ix, iy, (iz+1)%N, N));
                        int ip2= (dir == 0) ? id3((ix+2)%N, iy, iz, N)   : ((dir == 1) ? id3(ix, (iy+2)%N, iz, N)   : id3(ix, iy, (iz+2)%N, N));
                        int im2= (dir == 0) ? id3((ix-2+N)%N, iy, iz, N) : ((dir == 1) ? id3(ix, (iy-2+N)%N, iz, N) : id3(ix, iy, (iz-2+N)%N, N));

                        // Flux at right face (i+1/2): left from i0, right from ip
                        double se0 = mc_lim(pe[i0]-pe[im], pe[ip]-pe[i0]);
                        double sx0 = mc_lim(pvx[i0]-pvx[im], pvx[ip]-pvx[i0]);
                        double sy0 = mc_lim(pvy[i0]-pvy[im], pvy[ip]-pvy[i0]);
                        double sz0 = mc_lim(pvz[i0]-pvz[im], pvz[ip]-pvz[i0]);
                        double sep = mc_lim(pe[ip]-pe[i0], pe[ip2]-pe[ip]);
                        double sxp = mc_lim(pvx[ip]-pvx[i0], pvx[ip2]-pvx[ip]);
                        double syp = mc_lim(pvy[ip]-pvy[i0], pvy[ip2]-pvy[ip]);
                        double szp = mc_lim(pvz[ip]-pvz[i0], pvz[ip2]-pvz[ip]);
                        double fEp, fSxp, fSyp, fSzp;
                        hll_flux_dir(std::max(1e-14, pe[i0]+0.5*se0), pvx[i0]+0.5*sx0, pvy[i0]+0.5*sy0, pvz[i0]+0.5*sz0,
                                     std::max(1e-14, pe[ip]-0.5*sep), pvx[ip]-0.5*sxp, pvy[ip]-0.5*syp, pvz[ip]-0.5*szp,
                                     dir, fEp, fSxp, fSyp, fSzp);

                        // Flux at left face (i-1/2): left from im, right from i0
                        double sem = mc_lim(pe[im]-pe[im2], pe[i0]-pe[im]);
                        double sxm = mc_lim(pvx[im]-pvx[im2], pvx[i0]-pvx[im]);
                        double sym = mc_lim(pvy[im]-pvy[im2], pvy[i0]-pvy[im]);
                        double szm = mc_lim(pvz[im]-pvz[im2], pvz[i0]-pvz[im]);
                        double fEm, fSxm, fSym, fSzm;
                        hll_flux_dir(std::max(1e-14, pe[im]+0.5*sem), pvx[im]+0.5*sxm, pvy[im]+0.5*sym, pvz[im]+0.5*szm,
                                     std::max(1e-14, pe[i0]-0.5*se0), pvx[i0]-0.5*sx0, pvy[i0]-0.5*sy0, pvz[i0]-0.5*sz0,
                                     dir, fEm, fSxm, fSym, fSzm);

                        dE[i0]  -= (fEp  - fEm)  * inv_dx;
                        dSx[i0] -= (fSxp - fSxm) * inv_dx;
                        dSy[i0] -= (fSyp - fSym) * inv_dx;
                        dSz[i0] -= (fSzp - fSzm) * inv_dx;
                    }
                }
            }
        }
    };

    auto project_stress_to_tt = [&](const std::vector<double>& vx_f, const std::vector<double>& vy_f, const std::vector<double>& vz_f,
                                    const std::vector<double>& wt_f, double norm_inv,
                                    std::vector<std::vector<cpx>>& F_out) {
        static const int ci[6] = {0, 1, 2, 0, 0, 1};
        static const int cj[6] = {0, 1, 2, 1, 2, 2};
        const std::vector<double>* vp[3] = {&vx_f, &vy_f, &vz_f};
        for (int c = 0; c < 6; ++c) {
            int a1 = ci[c], a2 = cj[c];
            #pragma omp parallel for schedule(static) if(N >= 32)
            for (int i = 0; i < N3; ++i) {
                cbuf[i] = cpx(wt_f[i] * (*vp[a1])[i] * (*vp[a2])[i] * norm_inv, 0.0);
            }
            fft3d(cbuf, N, false);
            S_k[c] = cbuf;
        }
        #pragma omp parallel for schedule(static) if(N >= 32)
        for (int ix = 0; ix < N; ++ix) {
            double kx = k1d[ix];
            for (int iy = 0; iy < N; ++iy) {
                double ky = k1d[iy];
                for (int iz = 0; iz < N; ++iz) {
                    int id = id3(ix, iy, iz, N);
                    if (id == 0) { for (int c = 0; c < 6; ++c) F_out[c][0] = cpx(0,0); continue; }
                    double kz = k1d[iz], km = km_g[id];
                    double nx = kx/km, ny = ky/km, nz = kz/km;
                    double P[3][3] = {{1-nx*nx, -nx*ny, -nx*nz}, {-ny*nx, 1-ny*ny, -ny*nz}, {-nz*nx, -nz*ny, 1-nz*nz}};
                    cpx S[3][3] = {{S_k[0][id], S_k[3][id], S_k[4][id]},
                                   {S_k[3][id], S_k[1][id], S_k[5][id]},
                                   {S_k[4][id], S_k[5][id], S_k[2][id]}};
                    cpx PS[3][3], M[3][3];
                    for (int r = 0; r < 3; ++r)
                        for (int col = 0; col < 3; ++col)
                            PS[r][col] = P[r][0]*S[0][col] + P[r][1]*S[1][col] + P[r][2]*S[2][col];
                    for (int r = 0; r < 3; ++r)
                        for (int col = 0; col < 3; ++col)
                            M[r][col] = PS[r][0]*P[0][col] + PS[r][1]*P[1][col] + PS[r][2]*P[2][col];
                    cpx trM = M[0][0] + M[1][1] + M[2][2];
                    F_out[0][id] = 4.0 * (M[0][0] - 0.5 * P[0][0] * trM);
                    F_out[1][id] = 4.0 * (M[1][1] - 0.5 * P[1][1] * trM);
                    F_out[2][id] = 4.0 * (M[2][2] - 0.5 * P[2][2] * trM);
                    F_out[3][id] = 4.0 * (M[0][1] - 0.5 * P[0][1] * trM);
                    F_out[4][id] = 4.0 * (M[0][2] - 0.5 * P[0][2] * trM);
                    F_out[5][id] = 4.0 * (M[1][2] - 0.5 * P[1][2] * trM);
                }
            }
        }
    };

    auto step_gw_duhamel = [&](double dt,
                               std::vector<std::vector<cpx>>& h, std::vector<std::vector<cpx>>& hp,
                               const std::vector<std::vector<cpx>>& F0, const std::vector<std::vector<cpx>>& F1) {
        #pragma omp parallel for schedule(static) if(N >= 32)
        for (int id = 1; id < N3; ++id) {
            double k = km_g[id], k2 = k2_g[id];
            double kd = k * dt;
            double c_kd = std::cos(kd), s_kd = std::sin(kd);
            double inv_k = 1.0 / k;
            double I0_u  = (1.0 - c_kd) / k2;
            double I1_u  = (kd > 1e-4) ? ((kd - s_kd) / (k2 * kd)) : (dt * dt / 6.0);
            double I0_up = s_kd * inv_k;
            double I1_up = (kd > 1e-4) ? ((1.0 - c_kd) / (k * kd)) : (0.5 * dt);
            for (int c = 0; c < 6; ++c) {
                cpx u0 = h[c][id], p0 = hp[c][id], a0 = F0[c][id], df = F1[c][id] - a0;
                h[c][id]  = u0 * c_kd + p0 * (s_kd * inv_k) + a0 * I0_u + df * I1_u;
                hp[c][id] = p0 * c_kd - u0 * (k * s_kd)     + a0 * I0_up + df * I1_up;
            }
        }
    };

    std::vector<double> wt_nl(N3), wt_ln(N3, 4.0 / 3.0);
    double t = 0.0, M_prev = 1.0;
    double cfl = 0.25;
    double max_dr_nl = 0.0, max_v_nl = 0.0;
    double A1_nl_sq_acc = 0.0, A1_ln_sq_acc = 0.0, vort_acc = 0.0, ke_acc = 0.0, t_acc = 0.0;
    double t_meas_start = t_eva + 2.0 * T_ac;
    int gw_stride = 2;
    int step = 0;
    double dt_gw_acc = 0.0;
    bool gw_started = false;

    while (t < t_end) {
        double dt = cfl * dx;
        if (t < t_eva && t + dt > t_eva) dt = t_eva - t;
        if (t + dt > t_end) dt = t_end - t;
        if (dt <= 1e-14) break;

        double M_next = (t + dt >= t_eva) ? 0.0 : std::cbrt(std::max(0.0, 1.0 - (t + dt) / t_eva));
        double dM = std::max(0.0, M_prev - M_next);
        M_prev = M_next;

        // 1. Strang-split nonlinear 3D relativistic hydro + Hawking injection
        if (dM > 0.0) {
            #pragma omp parallel for schedule(static) if(N >= 32)
            for (int i = 0; i < N3; ++i) E[i] += 0.5 * dM * profile[i];
        }
        compute_rhs_3d(E, Sx, Sy, Sz, dE1, dSx1, dSy1, dSz1);
        #pragma omp parallel for schedule(static) if(N >= 32)
        for (int i = 0; i < N3; ++i) {
            E1[i]  = E[i]  + dt * dE1[i];
            Sx1[i] = Sx[i] + dt * dSx1[i];
            Sy1[i] = Sy[i] + dt * dSy1[i];
            Sz1[i] = Sz[i] + dt * dSz1[i];
        }
        compute_rhs_3d(E1, Sx1, Sy1, Sz1, dE2, dSx2, dSy2, dSz2);
        #pragma omp parallel for schedule(static) if(N >= 32)
        for (int i = 0; i < N3; ++i) {
            E[i]  = 0.5 * (E[i]  + E1[i]  + dt * dE2[i]);
            Sx[i] = 0.5 * (Sx[i] + Sx1[i] + dt * dSx2[i]);
            Sy[i] = 0.5 * (Sy[i] + Sy1[i] + dt * dSy2[i]);
            Sz[i] = 0.5 * (Sz[i] + Sz1[i] + dt * dSz2[i]);
        }
        if (dM > 0.0) {
            #pragma omp parallel for schedule(static) if(N >= 32)
            for (int i = 0; i < N3; ++i) E[i] += 0.5 * dM * profile[i];
        }

        // 2. Exact paired 3D linear acoustic step in Fourier space
        const double cs = 1.0 / std::sqrt(3.0);
        #pragma omp parallel for schedule(static) if(N >= 32)
        for (int id = 1; id < N3; ++id) {
            double km = km_g[id], om = cs * km;
            double c_om = std::cos(om * dt), s_om = std::sin(om * dt);
            cpx e0 = elin_k[id] + (0.5 * dM) * prof_k[id];
            cpx th0 = thlin_k[id];
            // e' = -th, th' = om^2 e
            cpx e1 = e0 * c_om - (th0 / om) * s_om;
            cpx th1 = th0 * c_om + (om * e0) * s_om;
            elin_k[id] = e1 + (0.5 * dM) * prof_k[id];
            thlin_k[id] = th1;
        }

        t += dt;
        step++;
        dt_gw_acc += dt;

        // 3. Evolve 3D TT GWs after evaporation completes (Poltergeist RD acoustic wave emission phase!)
        if (t >= t_eva - 1e-12 && (step % gw_stride == 0 || t >= t_end - 1e-12)) {
            double E_mean = 0.0;
            for (int i = 0; i < N3; ++i) E_mean += E[i];
            E_mean /= N3;
            double inv_Em = 1.0 / std::max(E_mean, 1e-12);

            for (int i = 0; i < N3; ++i) {
                Prim3 p = cons_to_prim3(E[i], Sx[i], Sy[i], Sz[i]);
                pe[i] = p.e; pvx[i] = p.vx; pvy[i] = p.vy; pvz[i] = p.vz; pW2[i] = p.W2;
                wt_nl[i] = (4.0 / 3.0) * p.e * p.W2;
                max_dr_nl = std::max(max_dr_nl, (E[i] - E_mean) * inv_Em);
                double vm = std::sqrt(p.vx*p.vx + p.vy*p.vy + p.vz*p.vz);
                max_v_nl = std::max(max_v_nl, vm);
            }
            // Linear fluid velocity: S_lin(k) = -i (k/k^2) th_lin(k), v_lin = (3/4) S_lin / E_mean
            for (int dir = 0; dir < 3; ++dir) {
                cbuf[0] = cpx(0,0);
                for (int ix = 0; ix < N; ++ix)
                    for (int iy = 0; iy < N; ++iy)
                        for (int iz = 0; iz < N; ++iz) {
                            int id = id3(ix, iy, iz, N);
                            if (id == 0) continue;
                            double kd = (dir == 0) ? k1d[ix] : ((dir == 1) ? k1d[iy] : k1d[iz]);
                            double fac = (0.75 * inv_Em) * kd / k2_g[id];
                            cpx th = thlin_k[id];
                            cbuf[id] = cpx(fac * th.imag(), -fac * th.real());
                        }
                fft3d(cbuf, N, true);
                std::vector<double>& tgt = (dir == 0) ? vx_lin : ((dir == 1) ? vy_lin : vz_lin);
                for (int i = 0; i < N3; ++i) tgt[i] = cbuf[i].real();
            }

            project_stress_to_tt(pvx, pvy, pvz, wt_nl, inv_Em, Fnl_curr);
            project_stress_to_tt(vx_lin, vy_lin, vz_lin, wt_ln, 1.0, Fln_curr);
            if (!gw_started) {
                Fnl_prev = Fnl_curr;
                Fln_prev = Fln_curr;
                gw_started = true;
            } else {
                step_gw_duhamel(dt_gw_acc, h_nl, hp_nl, Fnl_prev, Fnl_curr);
                step_gw_duhamel(dt_gw_acc, h_ln, hp_ln, Fln_prev, Fln_curr);
                Fnl_prev.swap(Fnl_curr);
                Fln_prev.swap(Fln_curr);
            }

            // Measure fundamental acoustic amplitude and 3D rotational vorticity fraction in post-shock RD tail
            if (t >= t_meas_start) {
                for (int i = 0; i < N3; ++i) cbuf[i] = cpx((E[i] - E_mean) * inv_Em, 0.0);
                fft3d(cbuf, N, false);
                double inv_N3 = 1.0 / N3;
                // Fundamental shell |k| = k0 (6 modes: +/-x, +/-y, +/-z)
                int idx_f[6] = {id3(1,0,0,N), id3(N-1,0,0,N), id3(0,1,0,N), id3(0,N-1,0,N), id3(0,0,1,N), id3(0,0,N-1,N)};
                double a1_nl2 = 0.0, a1_ln2 = 0.0;
                for (int m = 0; m < 6; ++m) {
                    a1_nl2 += std::norm(cbuf[idx_f[m]] * inv_N3);
                    a1_ln2 += std::norm(elin_k[idx_f[m]] * (inv_N3 * inv_Em));
                }
                A1_nl_sq_acc += dt_gw_acc * a1_nl2;
                A1_ln_sq_acc += dt_gw_acc * a1_ln2;

                // Helmholtz decomposition of nonlinear velocity v(k) -> rotational (curl) vs longitudinal (div) kinetic energy
                std::vector<cpx> vxk(N3), vyk(N3), vzk(N3);
                for (int i = 0; i < N3; ++i) vxk[i] = cpx(pvx[i], 0.0);
                for (int i = 0; i < N3; ++i) vyk[i] = cpx(pvy[i], 0.0);
                for (int i = 0; i < N3; ++i) vzk[i] = cpx(pvz[i], 0.0);
                fft3d(vxk, N, false); fft3d(vyk, N, false); fft3d(vzk, N, false);
                double ke_tot = 0.0, ke_rot = 0.0;
                for (int ix = 0; ix < N; ++ix)
                    for (int iy = 0; iy < N; ++iy)
                        for (int iz = 0; iz < N; ++iz) {
                            int id = id3(ix, iy, iz, N);
                            if (id == 0) continue;
                            double kx = k1d[ix], ky = k1d[iy], kz = k1d[iz], k2 = k2_g[id];
                            double v2k = std::norm(vxk[id]) + std::norm(vyk[id]) + std::norm(vzk[id]);
                            cpx kdotv = kx * vxk[id] + ky * vyk[id] + kz * vzk[id];
                            double vlong2 = std::norm(kdotv) / k2;
                            ke_tot += v2k;
                            ke_rot += std::max(0.0, v2k - vlong2);
                        }
                vort_acc += dt_gw_acc * ke_rot;
                ke_acc   += dt_gw_acc * ke_tot;
                t_acc    += dt_gw_acc;
            }
            dt_gw_acc = 0.0;
        }
    }

    // Integrate total 3D TT GW energy density (and resonant peak shell k in [0.9 k0, 1.8 k0])
    static const double mult[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
    double inv_N6 = 1.0 / ((double)N3 * (double)N3);
    double om_nl_tot = 0.0, om_ln_tot = 0.0, om_nl_pk = 0.0, om_ln_pk = 0.0;
    for (int id = 1; id < N3; ++id) {
        double k2 = k2_g[id], km = km_g[id];
        double enl = 0.0, eln = 0.0;
        for (int c = 0; c < 6; ++c) {
            enl += mult[c] * (std::norm(hp_nl[c][id]) + k2 * std::norm(h_nl[c][id]));
            eln += mult[c] * (std::norm(hp_ln[c][id]) + k2 * std::norm(h_ln[c][id]));
        }
        om_nl_tot += enl * inv_N6;
        om_ln_tot += eln * inv_N6;
        if (km >= 0.95 * k0 && km <= 1.85 * k0) {
            om_nl_pk += enl * inv_N6;
            om_ln_pk += eln * inv_N6;
        }
    }

    Res3D r{};
    r.delta_pbh = delta_pbh;
    r.k_over_keva = k_over_keva;
    r.max_dr_nl = max_dr_nl;
    r.max_v_nl = max_v_nl;
    r.A1_nl = std::sqrt(A1_nl_sq_acc / std::max(t_acc, 1e-12));
    r.A1_lin = std::sqrt(A1_ln_sq_acc / std::max(t_acc, 1e-12));
    r.ratio_A1 = r.A1_nl / std::max(r.A1_lin, 1e-30);
    r.vort_ke_frac = vort_acc / std::max(ke_acc, 1e-30);
    r.om_gw_3d_nl = om_nl_tot;
    r.om_gw_3d_lin = om_ln_tot;
    r.ratio_om_gw_3d = om_nl_tot / std::max(om_ln_tot, 1e-30);
    r.ratio_om_gw_peak_k = om_nl_pk / std::max(om_ln_pk, 1e-30);
    return r;
}

int main(int argc, char** argv) {
    int N = (argc >= 2) ? std::atoi(argv[1]) : 24;
    double k_over_keva = (argc >= 3) ? std::atof(argv[2]) : 10.0;
    std::vector<double> deltas = {0.01, 0.2, 1.0, 5.0, 15.0, 40.0};
    if (argc >= 4) {
        deltas.clear();
        for (int i = 3; i < argc; ++i) deltas.push_back(std::atof(argv[i]));
    }

    std::printf("N,delta_pbh,k_over_keva,max_dr_nl,max_v_nl,A1_3d_nl,A1_3d_lin,ratio_A1_3d,vort_ke_frac,OmGW_3d_nl,OmGW_3d_lin,OmGW_3d_nl_over_lin,OmGW_3d_peak_nl_over_lin\n");
    for (double dp : deltas) {
        Res3D r = run_3d_case(dp, k_over_keva, N);
        std::printf("%d,%.4f,%.1f,%.6f,%.6f,%.6e,%.6e,%.6f,%.6f,%.6e,%.6e,%.6e,%.6e\n",
                    N, r.delta_pbh, r.k_over_keva, r.max_dr_nl, r.max_v_nl,
                    r.A1_nl, r.A1_lin, r.ratio_A1, r.vort_ke_frac,
                    r.om_gw_3d_nl, r.om_gw_3d_lin, r.ratio_om_gw_3d, r.ratio_om_gw_peak_k);
        std::fflush(stdout);
    }
    return 0;
}
