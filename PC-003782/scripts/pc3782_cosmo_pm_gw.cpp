// 3D Cosmological Poisson-Clustered PBH N-Body (PM) + Coupled Radiation Fluid + Sourced Tensor GW Solver
// For OpenRSI Physics Commons PC-003782 (Revision-3: Early GW-Phase Timestep + Static-Mode Subtracted Early/Late Split)
//
// Features:
//  - Built-in OpenMP-parallel exact radix-2 Cooley-Tukey 3D FFT (zero external library dependencies)
//  - Discrete Poisson-seeded PBHs in expanding eMD (a ~ eta^2), reaching k_UV / k_NL >= 10-16 and max Delta_delta^2 >> 100
//  - Self-consistent Hawking mass loss M_i(t) = M_i0 (1 - t/t_eva,i)^(1/3) for monochromatic (sigma_M=0) or log-normal (sigma_M>0)
//  - Coupled 3D radiation fluid (delta_r, theta_r) with Strang-split Hawking energy injection & exact acoustic propagator
//  - Exact 2nd-order piecewise-linear Duhamel tensor integrator on u_ij = a h_ij:
//      u_ij'' + (k^2 - a''/a) u_ij = 4 a Lambda_{ij}^{kl} S_{kl}^{tot}
//    with k_max-resolved acoustic/GW timestep control (CLI dt_scale = 1.0, 0.5, 0.25 for explicit time-convergence testing)
//  - Exact linear superposition split of early (pre-evaporation t < t_evap_begin) vs. late (evaporation+RD) tensor modes
//    with GW-phase timestep limit enforced in ALL eras (including t < t_evap_begin) and quasi-static matter-era
//    quadrupole subtraction u_stat = F/omega^2 at t_evap_begin to eliminate step-function quench artifacts!
//  - Paired A/B/C/D modes on identical Poisson seed:
//      mode=0: Full Dynamical PBH evolution through evaporation (gravity weakens with M_i(t) -> adiabatic halo expansion)
//      mode=1: Non-Expanding Static-Halo Control during evaporation (particles feel unreduced M_grav = M_0 so halos keep
//              pure-eMD virial radii without adiabatic expansion, while radiation/GW source uses M_rad(t) = M_i(t))
//      mode=2: Linear-Theory control on identical initial Poisson delta(k)
//      mode=3: Legacy Frozen-Position control (particles frozen at t_evap_begin, kept for backward audit comparison)
//
// Compile: g++ -O3 -fopenmp -std=c++17 pc3782_cosmo_pm_gw.cpp -o pc3782_cosmo_pm_gw -lm

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <complex>
#include <vector>
#include <algorithm>
#include <random>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

struct FastCpx {
    double r, i;
    inline FastCpx() : r(0.0), i(0.0) {}
    inline FastCpx(double re, double im = 0.0) : r(re), i(im) {}
    inline FastCpx operator+(const FastCpx& o) const { return {r + o.r, i + o.i}; }
    inline FastCpx operator-(const FastCpx& o) const { return {r - o.r, i - o.i}; }
    inline FastCpx operator*(const FastCpx& o) const { return {r * o.r - i * o.i, r * o.i + i * o.r}; }
    inline FastCpx operator*(double s) const { return {r * s, i * s}; }
    inline FastCpx& operator*=(double s) { r *= s; i *= s; return *this; }
    inline double real() const { return r; }
    inline double imag() const { return i; }
    inline double norm2() const { return r * r + i * i; }
};
inline FastCpx operator*(double s, const FastCpx& o) { return {s * o.r, s * o.i}; }
using cpx = std::complex<double>;

struct FastFFT3D {
    int N, N2;
    size_t N3;
    std::vector<int> bitrev;
    std::vector<std::vector<FastCpx>> tw_fwd, tw_inv;
    std::vector<size_t> neg_idx;

    explicit FastFFT3D(int n) : N(n), N2(n * n), N3((size_t)n * n * n), bitrev(n), neg_idx(N3) {
        if ((n & (n - 1)) != 0) {
            std::fprintf(stderr, "ERROR: FastFFT3D requires power-of-2 N (got %d)\n", n);
            std::exit(2);
        }
        int bits = 0;
        while ((1 << bits) < n) ++bits;
        for (int i = 0; i < n; ++i) {
            int r = 0;
            for (int b = 0; b < bits; ++b) if (i & (1 << b)) r |= (1 << (bits - 1 - b));
            bitrev[i] = r;
        }
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            std::vector<FastCpx> tf(half), ti(half);
            for (int j = 0; j < half; ++j) {
                double ang = 2.0 * M_PI * j / (double)len;
                tf[j] = {std::cos(-ang), std::sin(-ang)};
                ti[j] = {std::cos( ang), std::sin( ang)};
            }
            tw_fwd.push_back(std::move(tf));
            tw_inv.push_back(std::move(ti));
        }
        for (int x = 0; x < N; ++x) {
            int cx = (N - x) % N;
            for (int y = 0; y < N; ++y) {
                int cy = (N - y) % N;
                for (int z = 0; z < N; ++z) {
                    int cz = (N - z) % N;
                    neg_idx[((size_t)x * N + y) * N + z] = ((size_t)cx * N + cy) * N + cz;
                }
            }
        }
    }

    inline void exec1d(const FastCpx* __restrict__ in, FastCpx* __restrict__ out, bool invert) const {
        const int* __restrict__ br = bitrev.data();
        for (int i = 0; i < N; ++i) out[br[i]] = in[i];
        int st = 0;
        for (int len = 2; len <= N; len <<= 1, ++st) {
            int half = len >> 1;
            const FastCpx* __restrict__ tw = invert ? tw_inv[st].data() : tw_fwd[st].data();
            for (int i = 0; i < N; i += len) {
                for (int j = 0; j < half; ++j) {
                    FastCpx u = out[i + j];
                    FastCpx a = out[i + j + half];
                    FastCpx w = tw[j];
                    double vr = a.r * w.r - a.i * w.i;
                    double vi = a.r * w.i + a.i * w.r;
                    out[i + j]        = {u.r + vr, u.i + vi};
                    out[i + j + half] = {u.r - vr, u.i - vi};
                }
            }
        }
        if (invert) {
            double inv_n = 1.0 / (double)N;
            for (int i = 0; i < N; ++i) { out[i].r *= inv_n; out[i].i *= inv_n; }
        }
    }

    void transform(std::vector<FastCpx>& data, bool invert) const {
        FastCpx* d = data.data();
        #pragma omp parallel if(N >= 64)
        {
            FastCpx inb0[256], inb1[256], inb2[256], inb3[256];
            FastCpx outb[256];
            #pragma omp for schedule(static)
            for (int xy = 0; xy < N2; ++xy) {
                FastCpx* p = d + (size_t)xy * N;
                exec1d(p, outb, invert);
                for (int z = 0; z < N; ++z) p[z] = outb[z];
            }
            #pragma omp for schedule(static)
            for (int x = 0; x < N; ++x) {
                size_t xbase = (size_t)x * N2;
                for (int z = 0; z < N; z += 4) {
                    size_t base = xbase + z;
                    for (int y = 0; y < N; ++y) {
                        const FastCpx* p = d + base + (size_t)y * N;
                        inb0[y] = p[0]; inb1[y] = p[1]; inb2[y] = p[2]; inb3[y] = p[3];
                    }
                    exec1d(inb0, outb, invert);
                    for (int y = 0; y < N; ++y) d[base + (size_t)y * N + 0] = outb[y];
                    exec1d(inb1, outb, invert);
                    for (int y = 0; y < N; ++y) d[base + (size_t)y * N + 1] = outb[y];
                    exec1d(inb2, outb, invert);
                    for (int y = 0; y < N; ++y) d[base + (size_t)y * N + 2] = outb[y];
                    exec1d(inb3, outb, invert);
                    for (int y = 0; y < N; ++y) d[base + (size_t)y * N + 3] = outb[y];
                }
            }
            #pragma omp for schedule(static)
            for (int y = 0; y < N; ++y) {
                size_t ybase = (size_t)y * N;
                for (int z = 0; z < N; z += 4) {
                    size_t base = ybase + z;
                    for (int x = 0; x < N; ++x) {
                        const FastCpx* p = d + (size_t)x * N2 + base;
                        inb0[x] = p[0]; inb1[x] = p[1]; inb2[x] = p[2]; inb3[x] = p[3];
                    }
                    exec1d(inb0, outb, invert);
                    for (int x = 0; x < N; ++x) d[(size_t)x * N2 + base + 0] = outb[x];
                    exec1d(inb1, outb, invert);
                    for (int x = 0; x < N; ++x) d[(size_t)x * N2 + base + 1] = outb[x];
                    exec1d(inb2, outb, invert);
                    for (int x = 0; x < N; ++x) d[(size_t)x * N2 + base + 2] = outb[x];
                    exec1d(inb3, outb, invert);
                    for (int x = 0; x < N; ++x) d[(size_t)x * N2 + base + 3] = outb[x];
                }
            }
        }
    }

    void r2c_single(const std::vector<double>& r_in, std::vector<FastCpx>& work, std::vector<cpx>& out_k) const {
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) work[i] = {r_in[i], 0.0};
        transform(work, false);
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) out_k[i] = cpx(work[i].r, work[i].i);
    }

    void r2c_pair(const std::vector<double>& a, const std::vector<double>& b,
                  std::vector<FastCpx>& work, std::vector<cpx>& ak, std::vector<cpx>& bk) const {
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) work[i] = {a[i], b[i]};
        transform(work, false);
        const size_t* neg = neg_idx.data();
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) {
            FastCpx z1 = work[i], z2 = work[neg[i]];
            ak[i] = cpx(0.5 * (z1.r + z2.r),  0.5 * (z1.i - z2.i));
            bk[i] = cpx(0.5 * (z1.i + z2.i), -0.5 * (z1.r - z2.r));
        }
    }

    void c2r_pair(const std::vector<cpx>& ak, const std::vector<cpx>& bk,
                  std::vector<FastCpx>& work, std::vector<double>& a, std::vector<double>& b) const {
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) {
            work[i] = {ak[i].real() - bk[i].imag(), ak[i].imag() + bk[i].real()};
        }
        transform(work, true);
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) {
            a[i] = work[i].r;
            b[i] = work[i].i;
        }
    }

    void c2r_single(const std::vector<cpx>& ak, std::vector<FastCpx>& work, std::vector<double>& a) const {
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) work[i] = {ak[i].real(), ak[i].imag()};
        transform(work, true);
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t i = 0; i < N3; ++i) a[i] = work[i].r;
    }
};

static const FastFFT3D* g_fft = nullptr;

static void fft3d(std::vector<cpx>& data, int N, bool invert) {
    size_t N3 = (size_t)N * N * N;
    std::vector<FastCpx> work(N3);
    #pragma omp parallel for schedule(static) if(N >= 64)
    for (size_t i = 0; i < N3; ++i) work[i] = {data[i].real(), data[i].imag()};
    g_fft->transform(work, invert);
    #pragma omp parallel for schedule(static) if(N >= 64)
    for (size_t i = 0; i < N3; ++i) data[i] = cpx(work[i].r, work[i].i);
}

inline int idx3(int x, int y, int z, int N) {
    return (x * N + y) * N + z;
}

inline int k_signed(int i, int N) {
    return (i <= N / 2) ? i : (i - N);
}

static void deposit_cic(const std::vector<double>& px, const std::vector<double>& py, const std::vector<double>& pz,
                        const std::vector<double>& w, std::vector<double>& grid, int N) {
    std::fill(grid.begin(), grid.end(), 0.0);
    size_t Np = px.size();
    double dN = (double)N;
    for (size_t i = 0; i < Np; ++i) {
        double wi = w[i];
        if (wi == 0.0) continue;
        double gx = px[i] * dN;
        double gy = py[i] * dN;
        double gz = pz[i] * dN;
        int ix = (int)std::floor(gx);
        int iy = (int)std::floor(gy);
        int iz = (int)std::floor(gz);
        double fx = gx - ix, fy = gy - iy, fz = gz - iz;
        double mx = 1.0 - fx, my = 1.0 - fy, mz = 1.0 - fz;
        int ix0 = ((ix % N) + N) % N, ix1 = (ix0 + 1) % N;
        int iy0 = ((iy % N) + N) % N, iy1 = (iy0 + 1) % N;
        int iz0 = ((iz % N) + N) % N, iz1 = (iz0 + 1) % N;
        grid[idx3(ix0, iy0, iz0, N)] += wi * mx * my * mz;
        grid[idx3(ix0, iy0, iz1, N)] += wi * mx * my * fz;
        grid[idx3(ix0, iy1, iz0, N)] += wi * mx * fy * mz;
        grid[idx3(ix0, iy1, iz1, N)] += wi * mx * fy * fz;
        grid[idx3(ix1, iy0, iz0, N)] += wi * fx * my * mz;
        grid[idx3(ix1, iy0, iz1, N)] += wi * fx * my * fz;
        grid[idx3(ix1, iy1, iz0, N)] += wi * fx * fy * mz;
        grid[idx3(ix1, iy1, iz1, N)] += wi * fx * fy * fz;
    }
}

static void interp_cic_force(const std::vector<double>& px, const std::vector<double>& py, const std::vector<double>& pz,
                             const std::vector<double>& fx_g, const std::vector<double>& fy_g, const std::vector<double>& fz_g,
                             std::vector<double>& ax, std::vector<double>& ay, std::vector<double>& az, int N) {
    size_t Np = px.size();
    double dN = (double)N;
    #pragma omp parallel for schedule(static) if(Np >= 65536)
    for (size_t i = 0; i < Np; ++i) {
        double gx = px[i] * dN;
        double gy = py[i] * dN;
        double gz = pz[i] * dN;
        int ix = (int)std::floor(gx);
        int iy = (int)std::floor(gy);
        int iz = (int)std::floor(gz);
        double fx = gx - ix, fy = gy - iy, fz = gz - iz;
        double mx = 1.0 - fx, my = 1.0 - fy, mz = 1.0 - fz;
        int ix0 = ((ix % N) + N) % N, ix1 = (ix0 + 1) % N;
        int iy0 = ((iy % N) + N) % N, iy1 = (iy0 + 1) % N;
        int iz0 = ((iz % N) + N) % N, iz1 = (iz0 + 1) % N;
        double w000 = mx*my*mz, w001 = mx*my*fz, w010 = mx*fy*mz, w011 = mx*fy*fz;
        double w100 = fx*my*mz, w101 = fx*my*fz, w110 = fx*fy*mz, w111 = fx*fy*fz;
        int i000 = idx3(ix0,iy0,iz0,N), i001 = idx3(ix0,iy0,iz1,N);
        int i010 = idx3(ix0,iy1,iz0,N), i011 = idx3(ix0,iy1,iz1,N);
        int i100 = idx3(ix1,iy0,iz0,N), i101 = idx3(ix1,iy0,iz1,N);
        int i110 = idx3(ix1,iy1,iz0,N), i111 = idx3(ix1,iy1,iz1,N);
        ax[i] = w000*fx_g[i000]+w001*fx_g[i001]+w010*fx_g[i010]+w011*fx_g[i011]
               +w100*fx_g[i100]+w101*fx_g[i101]+w110*fx_g[i110]+w111*fx_g[i111];
        ay[i] = w000*fy_g[i000]+w001*fy_g[i001]+w010*fy_g[i010]+w011*fy_g[i011]
               +w100*fy_g[i100]+w101*fy_g[i101]+w110*fy_g[i110]+w111*fy_g[i111];
        az[i] = w000*fz_g[i000]+w001*fz_g[i001]+w010*fz_g[i010]+w011*fz_g[i011]
               +w100*fz_g[i100]+w101*fz_g[i101]+w110*fz_g[i110]+w111*fz_g[i111];
    }
}

static void compute_delta2_spectrum(const std::vector<cpx>& fk, int N, double L,
                                    int nbins, std::vector<double>& k_bin,
                                    std::vector<double>& delta2_bin, std::vector<int>& counts) {
    k_bin.assign(nbins, 0.0);
    delta2_bin.assign(nbins, 0.0);
    counts.assign(nbins, 0);
    double dk = 2.0 * M_PI / L;
    double inv_N6 = 1.0 / ((double)N * N * N * (double)N * N * N);
    double vol = L * L * L;
    for (int ix = 0; ix < N; ++ix) {
        int kx = k_signed(ix, N);
        for (int iy = 0; iy < N; ++iy) {
            int ky = k_signed(iy, N);
            for (int iz = 0; iz < N; ++iz) {
                int kz = k_signed(iz, N);
                int k2_int = kx*kx + ky*ky + kz*kz;
                if (k2_int == 0) continue;
                double km = std::sqrt((double)k2_int);
                int b = (int)std::round(km) - 1;
                if (b < 0 || b >= nbins) continue;
                cpx val = fk[idx3(ix, iy, iz, N)];
                double p2 = std::norm(val) * inv_N6 * vol;
                double k_phys = km * dk;
                k_bin[b] += k_phys;
                delta2_bin[b] += (k_phys * k_phys * k_phys / (2.0 * M_PI * M_PI)) * p2;
                counts[b]++;
            }
        }
    }
    for (int b = 0; b < nbins; ++b) {
        if (counts[b] > 0) {
            k_bin[b] /= counts[b];
            delta2_bin[b] /= counts[b];
        }
    }
}

int main(int argc, char** argv) {
    // Arguments:
    //   1: N_grid (32, 64, 128)
    //   2: N_p_cube (e.g. 64 => 64^3 particles)
    //   3: a_ratio (a_eva / a_init controlling k_UV / k_NL)
    //   4: sigma_M (0.0, 0.05, 0.20)
    //   5: mode (0=dynamical, 1=static-halo M_grav=M_0 control, 2=linearized, 3=legacy frozen-at-t_evap_begin)
    //   6: seed
    //   7: out_path
    //   8: dt_scale (optional, default 1.0; set 0.5 or 0.25 for explicit time-convergence testing)
    int N = (argc >= 2) ? std::atoi(argv[1]) : 64;
    int Npc = (argc >= 3) ? std::atoi(argv[2]) : 64;
    double a_ratio = (argc >= 4) ? std::atof(argv[3]) : 60.0;
    double sigma_M = (argc >= 5) ? std::atof(argv[4]) : 0.0;
    int mode = (argc >= 6) ? std::atoi(argv[5]) : 0;
    uint64_t seed = (argc >= 7) ? (uint64_t)std::atoll(argv[6]) : 1001ULL;
    std::string out_path = (argc >= 8) ? std::string(argv[7]) : "pc3782_pm_out.csv";
    double dt_scale = (argc >= 9) ? std::atof(argv[8]) : 1.0;
    std::string ckpt_path = (argc >= 10) ? std::string(argv[9]) : "";
    int max_steps_slice = (argc >= 11) ? std::atoi(argv[10]) : 0;

    size_t N3 = (size_t)N * N * N;
    size_t Np = (size_t)Npc * Npc * Npc;
    FastFFT3D fft_plan(N);
    g_fft = &fft_plan;
    std::vector<FastCpx> fft_work(N3);
    std::vector<cpx> cbuf2(N3);
    std::vector<double> rbuf0(N3), rbuf1(N3);

    double L = 1.0;
    double dk = 2.0 * M_PI / L;
    double k_UV = (double)Npc / L;
    double k_NL = std::cbrt(2.0 * M_PI * M_PI * (double)Np) * std::pow(1.0 / a_ratio, 2.0 / 3.0);
    double k_eva = k_NL / 40.0;

    double a_init = 1.0 / a_ratio;
    double eta_eva_ref = 2.0 / k_eva;
    double eta_init = eta_eva_ref * std::sqrt(a_init);
    double t_eva_ref = 2.0 / (3.0 * k_eva);
    double t_init = t_eva_ref * std::pow(a_init, 1.5);
    double rho_m0_com = 3.0 * k_eva * k_eva;

    // Initialize Poisson-distributed PBH positions in [0, 1)^3 and log-normal masses
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> norm(0.0, 1.0);

    std::vector<double> px(Np), py(Np), pz(Np);
    std::vector<double> vx(Np, 0.0), vy(Np, 0.0), vz(Np, 0.0);
    std::vector<double> ax(Np, 0.0), ay(Np, 0.0), az(Np, 0.0);
    std::vector<double> m0(Np), m_cur(Np), t_ev(Np);

    double sum_m = 0.0;
    for (size_t i = 0; i < Np; ++i) {
        px[i] = uni(rng);
        py[i] = uni(rng);
        pz[i] = uni(rng);
        double mr = (sigma_M > 1e-8) ? std::exp(sigma_M * norm(rng)) : 1.0;
        m0[i] = mr;
        t_ev[i] = t_eva_ref * mr * mr * mr;
        sum_m += mr;
    }
    double inv_sum_m = (double)N3 / sum_m;
    for (size_t i = 0; i < Np; ++i) {
        m0[i] *= inv_sum_m;
        m_cur[i] = m0[i];
    }

    // Buffers
    std::vector<double> rho_m_g(N3), rho_ev_g(N3);
    std::vector<double> fx_g(N3), fy_g(N3), fz_g(N3);
    std::vector<double> fx_grav_g(N3), fy_grav_g(N3), fz_grav_g(N3); // for mode=1 unreduced gravity
    std::vector<cpx> dr_k(N3, cpx(0.0, 0.0)), tr_k(N3, cpx(0.0, 0.0));

    // Exact linear superposition split for u_ij = a * h_ij:
    //   u_early + u_late = u_tot identically!
    //   u_early receives source only for t < t_evap_begin, then freely propagates to eta_fin with exact Hubble redshifting.
    //   u_late receives source for t >= t_evap_begin (evaporation + RD acoustic phase).
    std::vector<std::vector<cpx>> u_early(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> up_early(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> u_late(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> up_late(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> F_prev(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> F_curr(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    bool has_F_prev = false;

    std::vector<double> omega_pre_snap_bin;

    std::vector<cpx> cbuf(N3), phik(N3), phik_grav(N3);
    std::vector<std::vector<cpx>> S_k(6, std::vector<cpx>(N3));

    std::vector<double> kx_1d(N), k2_g(N3), km_g(N3);
    std::vector<int> k2_int_g(N3);
    int k2_int_max = 3 * (N / 2) * (N / 2);
    for (int i = 0; i < N; ++i) kx_1d[i] = k_signed(i, N) * dk;
    for (int ix = 0; ix < N; ++ix) {
        int kxi = k_signed(ix, N);
        for (int iy = 0; iy < N; ++iy) {
            int kyi = k_signed(iy, N);
            for (int iz = 0; iz < N; ++iz) {
                int kzi = k_signed(iz, N);
                size_t id = idx3(ix, iy, iz, N);
                int k2i = kxi*kxi + kyi*kyi + kzi*kzi;
                k2_int_g[id] = k2i;
                double k2 = (double)k2i * (dk * dk);
                k2_g[id] = k2;
                km_g[id] = std::sqrt(k2);
            }
        }
    }
    std::vector<double> lut_om(k2_int_max + 1), lut_c(k2_int_max + 1), lut_s(k2_int_max + 1);
    std::vector<double> lut_sinv(k2_int_max + 1), lut_oms(k2_int_max + 1);
    std::vector<double> lut_I0u(k2_int_max + 1), lut_I1u(k2_int_max + 1);
    std::vector<double> lut_I0up(k2_int_max + 1), lut_I1up(k2_int_max + 1);
    std::vector<double> lut_ac_c(k2_int_max + 1), lut_ac_s(k2_int_max + 1), lut_ac_o(k2_int_max + 1), lut_ac_io(k2_int_max + 1);

    auto solve_poisson_grad = [&](double Hc, double Om_m, double Om_r,
                                  const std::vector<cpx>& dm_k, const std::vector<cpx>& dr_k_in,
                                  std::vector<cpx>& phi_out,
                                  std::vector<double>& fx_out, std::vector<double>& fy_out, std::vector<double>& fz_out) {
        double pref = -1.5 * Hc * Hc;
        phi_out[0] = cpx(0.0, 0.0);
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t id = 1; id < N3; ++id) {
            phi_out[id] = (pref / k2_g[id]) * (Om_m * dm_k[id] + Om_r * dr_k_in[id]);
        }
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (int ix = 0; ix < N; ++ix) {
            double kx = kx_1d[ix];
            for (int iy = 0; iy < N; ++iy) {
                double ky = kx_1d[iy];
                for (int iz = 0; iz < N; ++iz) {
                    size_t id = idx3(ix, iy, iz, N);
                    cpx v = phi_out[id];
                    cbuf[id]  = cpx(kx * v.imag(), -kx * v.real());
                    cbuf2[id] = cpx(ky * v.imag(), -ky * v.real());
                }
            }
        }
        fft_plan.c2r_pair(cbuf, cbuf2, fft_work, fx_out, fy_out);
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (int ix = 0; ix < N; ++ix)
            for (int iy = 0; iy < N; ++iy)
                for (int iz = 0; iz < N; ++iz) {
                    size_t id = idx3(ix, iy, iz, N);
                    double kz = kx_1d[iz];
                    cpx v = phi_out[id];
                    cbuf[id] = cpx(kz * v.imag(), -kz * v.real());
                }
        fft_plan.c2r_single(cbuf, fft_work, fz_out);
    };

    // Initial deposit and Zel'dovich growing-mode velocities
    deposit_cic(px, py, pz, m_cur, rho_m_g, N);
    for (size_t id = 0; id < N3; ++id) rbuf0[id] = rho_m_g[id] - 1.0;
    std::vector<cpx> dm_k_init(N3);
    fft_plan.r2c_single(rbuf0, fft_work, dm_k_init);

    double a = a_init;
    double t = t_init;
    double eta = eta_init;
    double R_com = 1e-10 * rho_m0_com * a_init;
    double Hc_init = std::sqrt((rho_m0_com / a) / 3.0);
    solve_poisson_grad(Hc_init, 1.0, 0.0, dm_k_init, dr_k, phik, fx_g, fy_g, fz_g);
    interp_cic_force(px, py, pz, fx_g, fy_g, fz_g, ax, ay, az, N);
    for (size_t i = 0; i < Np; ++i) {
        vx[i] = (2.0 / (3.0 * Hc_init)) * ax[i];
        vy[i] = (2.0 / (3.0 * Hc_init)) * ay[i];
        vz[i] = (2.0 / (3.0 * Hc_init)) * az[i];
    }

    double t_evap_begin = (sigma_M <= 1e-6) ? (0.20 * t_eva_ref) : (0.05 * t_eva_ref);
    double t_evap_end   = (sigma_M <= 1e-6) ? (1.00 * t_eva_ref) : (std::min(5.0, std::exp(2.2 * sigma_M)) * t_eva_ref);

    std::vector<double> w_tmp(Np);
    std::vector<double> g_tmp(N3), g_tmp2(N3);
    std::vector<double> vrx_g(N3, 0.0), vry_g(N3, 0.0), vrz_g(N3, 0.0);

    // Compute exact TT-projected tensor source F_ij(k) = 4 * a * Lambda_{ij}^{kl} S_{kl}
    // for u_ij'' + (k^2 - a''/a) u_ij = F_ij (where u_ij = a * h_ij)
    auto compute_tt_forcing = [&](double a_cur, double Hc, double Om_m, double Om_r,
                                  std::vector<std::vector<cpx>>& F_out) {
        if (Om_r > 1e-6) {
            cbuf[0] = cpx(0.0, 0.0);
            cbuf2[0] = cpx(0.0, 0.0);
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (int ix = 0; ix < N; ++ix) {
                double kx = kx_1d[ix];
                for (int iy = 0; iy < N; ++iy) {
                    double ky = kx_1d[iy];
                    for (int iz = 0; iz < N; ++iz) {
                        size_t id = idx3(ix, iy, iz, N);
                        if (id == 0) continue;
                        double inv_k2 = 1.0 / k2_g[id];
                        cpx tr = tr_k[id];
                        double fx = kx * inv_k2, fy = ky * inv_k2;
                        cbuf[id]  = cpx(fx * tr.imag(), -fx * tr.real());
                        cbuf2[id] = cpx(fy * tr.imag(), -fy * tr.real());
                    }
                }
            }
            fft_plan.c2r_pair(cbuf, cbuf2, fft_work, vrx_g, vry_g);
            cbuf[0] = cpx(0.0, 0.0);
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (int ix = 0; ix < N; ++ix)
                for (int iy = 0; iy < N; ++iy)
                    for (int iz = 0; iz < N; ++iz) {
                        size_t id = idx3(ix, iy, iz, N);
                        if (id == 0) continue;
                        double fz = kx_1d[iz] / k2_g[id];
                        cpx tr = tr_k[id];
                        cbuf[id] = cpx(fz * tr.imag(), -fz * tr.real());
                    }
            fft_plan.c2r_single(cbuf, fft_work, vrz_g);
        }

        static const int ci[6] = {0, 1, 2, 0, 0, 1};
        static const int cj[6] = {0, 1, 2, 1, 2, 2};
        const std::vector<double>* fg[3]  = {&fx_g, &fy_g, &fz_g};
        const std::vector<double>* vrg[3] = {&vrx_g, &vry_g, &vrz_g};

        double fac_r = 4.0 * Hc * Hc * Om_r;
        double a2_rhom0 = rho_m0_com / a_cur;
        bool has_m = (Om_m > 1e-8 && mode != 2);
        bool lin_m = (mode == 2 && Om_m > 1e-8);
        bool has_r = (Om_r > 1e-6);

        // Single-pass fused 6-component CIC stress deposit (6x faster than 6 separate particle loops!)
        static std::vector<double> stress6;
        if (has_m) {
            if (stress6.size() != 6 * N3) stress6.resize(6 * N3);
            std::fill(stress6.begin(), stress6.end(), 0.0);
            double dN = (double)N;
            double* s6 = stress6.data();
            for (size_t i = 0; i < Np; ++i) {
                double mi = m_cur[i];
                if (mi == 0.0) continue;
                double vxi = vx[i], vyi = vy[i], vzi = vz[i];
                double t0 = mi * vxi * vxi, t1 = mi * vyi * vyi, t2 = mi * vzi * vzi;
                double t3 = mi * vxi * vyi, t4 = mi * vxi * vzi, t5 = mi * vyi * vzi;
                double gx = px[i] * dN, gy = py[i] * dN, gz = pz[i] * dN;
                int ix = (int)std::floor(gx), iy = (int)std::floor(gy), iz = (int)std::floor(gz);
                double fx = gx - ix, fy = gy - iy, fz = gz - iz;
                double mx = 1.0 - fx, my = 1.0 - fy, mz = 1.0 - fz;
                int ix0 = ((ix % N) + N) % N, ix1 = (ix0 + 1) % N;
                int iy0 = ((iy % N) + N) % N, iy1 = (iy0 + 1) % N;
                int iz0 = ((iz % N) + N) % N, iz1 = (iz0 + 1) % N;
                size_t ids[8] = {
                    (size_t)idx3(ix0, iy0, iz0, N) * 6, (size_t)idx3(ix0, iy0, iz1, N) * 6,
                    (size_t)idx3(ix0, iy1, iz0, N) * 6, (size_t)idx3(ix0, iy1, iz1, N) * 6,
                    (size_t)idx3(ix1, iy0, iz0, N) * 6, (size_t)idx3(ix1, iy0, iz1, N) * 6,
                    (size_t)idx3(ix1, iy1, iz0, N) * 6, (size_t)idx3(ix1, iy1, iz1, N) * 6
                };
                double ws[8] = {
                    mx*my*mz, mx*my*fz, mx*fy*mz, mx*fy*fz,
                    fx*my*mz, fx*my*fz, fx*fy*mz, fx*fy*fz
                };
                for (int k = 0; k < 8; ++k) {
                    double wk = ws[k];
                    double* dst = s6 + ids[k];
                    dst[0] += wk * t0; dst[1] += wk * t1; dst[2] += wk * t2;
                    dst[3] += wk * t3; dst[4] += wk * t4; dst[5] += wk * t5;
                }
            }
        }

        const double* s6 = has_m ? stress6.data() : nullptr;
        for (int p = 0; p < 3; ++p) {
            int c0 = 2 * p, c1 = 2 * p + 1;
            int a1 = ci[c0], a2 = cj[c0], b1 = ci[c1], b2 = cj[c1];
            const double* fa1 = fg[a1]->data(); const double* fa2 = fg[a2]->data();
            const double* fb1 = fg[b1]->data(); const double* fb2 = fg[b2]->data();
            const double* vra1 = vrg[a1]->data(); const double* vra2 = vrg[a2]->data();
            const double* vrb1 = vrg[b1]->data(); const double* vrb2 = vrg[b2]->data();
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (size_t id = 0; id < N3; ++id) {
                double v0 = 2.0 * fa1[id] * fa2[id];
                double v1 = 2.0 * fb1[id] * fb2[id];
                if (has_m) { v0 += a2_rhom0 * s6[6 * id + c0]; v1 += a2_rhom0 * s6[6 * id + c1]; }
                else if (lin_m) {
                    v0 += (4.0 / 3.0) * Om_m * fa1[id] * fa2[id];
                    v1 += (4.0 / 3.0) * Om_m * fb1[id] * fb2[id];
                }
                if (has_r) { v0 += fac_r * vra1[id] * vra2[id]; v1 += fac_r * vrb1[id] * vrb2[id]; }
                rbuf0[id] = v0;
                rbuf1[id] = v1;
            }
            fft_plan.r2c_pair(rbuf0, rbuf1, fft_work, S_k[c0], S_k[c1]);
        }

        const int k2_bin_max = (N / 2) * (N / 2) + (N / 2); // exact upper bound for round(sqrt(k2i)) <= N/2
        double pre_F = 4.0 * a_cur;
        const int* k2ip_tt = k2_int_g.data();
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (int ix = 0; ix < N; ++ix) {
            double kx = kx_1d[ix];
            for (int iy = 0; iy < N; ++iy) {
                double ky = kx_1d[iy];
                for (int iz = 0; iz < N; ++iz) {
                    size_t id = idx3(ix, iy, iz, N);
                    int k2i = k2ip_tt[id];
                    if (k2i == 0 || k2i > k2_bin_max) {
                        if (k2i == 0) for (int c = 0; c < 6; ++c) F_out[c][0] = cpx(0.0, 0.0);
                        continue;
                    }
                    double kz = kx_1d[iz];
                    double inv_km = 1.0 / km_g[id];
                    double nx = kx * inv_km, ny = ky * inv_km, nz = kz * inv_km;
                    double p00 = 1.0 - nx*nx, p11 = 1.0 - ny*ny, p22 = 1.0 - nz*nz;
                    double p01 = -nx*ny, p02 = -nx*nz, p12 = -ny*nz;

                    // Real-part and imag-part symmetric 3x3 TT projection (exact P*S*P - 0.5*P*Tr(P*S))
                    double sr0 = S_k[0][id].real(), si0 = S_k[0][id].imag();
                    double sr1 = S_k[1][id].real(), si1 = S_k[1][id].imag();
                    double sr2 = S_k[2][id].real(), si2 = S_k[2][id].imag();
                    double sr3 = S_k[3][id].real(), si3 = S_k[3][id].imag();
                    double sr4 = S_k[4][id].real(), si4 = S_k[4][id].imag();
                    double sr5 = S_k[5][id].real(), si5 = S_k[5][id].imag();

                    // v = S * n, s_nn = n . v, trS = S00 + S11 + S22
                    // M = S - n v^T - v n^T + s_nn n n^T;  trM = trS - s_nn
                    double vr0 = sr0*nx + sr3*ny + sr4*nz, vi0 = si0*nx + si3*ny + si4*nz;
                    double vr1 = sr3*nx + sr1*ny + sr5*nz, vi1 = si3*nx + si1*ny + si5*nz;
                    double vr2 = sr4*nx + sr5*ny + sr2*nz, vi2 = si4*nx + si5*ny + si2*nz;
                    double snr = nx*vr0 + ny*vr1 + nz*vr2, sni = nx*vi0 + ny*vi1 + nz*vi2;
                    double htr = 0.5 * (sr0 + sr1 + sr2 - snr), hti = 0.5 * (si0 + si1 + si2 - sni);

                    F_out[0][id] = cpx(pre_F * (sr0 - 2.0*nx*vr0 + snr*nx*nx - p00*htr),
                                       pre_F * (si0 - 2.0*nx*vi0 + sni*nx*nx - p00*hti));
                    F_out[1][id] = cpx(pre_F * (sr1 - 2.0*ny*vr1 + snr*ny*ny - p11*htr),
                                       pre_F * (si1 - 2.0*ny*vi1 + sni*ny*ny - p11*hti));
                    F_out[2][id] = cpx(pre_F * (sr2 - 2.0*nz*vr2 + snr*nz*nz - p22*htr),
                                       pre_F * (si2 - 2.0*nz*vi2 + sni*nz*nz - p22*hti));
                    F_out[3][id] = cpx(pre_F * (sr3 - nx*vr1 - ny*vr0 + snr*nx*ny - p01*htr),
                                       pre_F * (si3 - nx*vi1 - ny*vi0 + sni*nx*ny - p01*hti));
                    F_out[4][id] = cpx(pre_F * (sr4 - nx*vr2 - nz*vr0 + snr*nx*nz - p02*htr),
                                       pre_F * (si4 - nx*vi2 - nz*vi0 + sni*nx*nz - p02*hti));
                    F_out[5][id] = cpx(pre_F * (sr5 - ny*vr2 - nz*vr1 + snr*ny*nz - p12*htr),
                                       pre_F * (si5 - ny*vi2 - nz*vi1 + sni*ny*nz - p12*hti));
                }
            }
        }
    };

    // Exact 2nd-order piecewise-linear Duhamel step for u'' + omega^2 u = F0 + (F1 - F0)*(s/deta)
    // where omega^2 = k^2 - a''/a, with a''/a = (1/2) Hc^2 (1 - 3 w) = (1/2) Hc^2 Om_m!
    auto step_duhamel_u = [&](double deta, double Hc, double Om_m,
                              std::vector<std::vector<cpx>>& u_vec,
                              std::vector<std::vector<cpx>>& up_vec,
                              const std::vector<std::vector<cpx>>* F0_ptr,
                              const std::vector<std::vector<cpx>>* F1_ptr) {
        double app_over_a = 0.5 * Hc * Hc * Om_m; // exact: a''/a = (1/2) Hc^2 (1 - 3w) = (1/2) Hc^2 Om_m
        const int k2_bin_max = (N / 2) * (N / 2) + (N / 2);
        double dk2 = dk * dk;
        for (int k2i = 1; k2i <= k2_bin_max; ++k2i) {
            double k2 = (double)k2i * dk2;
            double om2 = std::max(k2 - app_over_a, 0.01 * k2);
            double om = std::sqrt(om2);
            double od = om * deta;
            double c_od = std::cos(od), s_od = std::sin(od);
            double inv_om = 1.0 / om;
            lut_c[k2i]    = c_od;
            lut_sinv[k2i] = s_od * inv_om;
            lut_oms[k2i]  = om * s_od;
            lut_I0u[k2i]  = (1.0 - c_od) / om2;
            lut_I1u[k2i]  = (od > 1e-4) ? ((od - s_od) / (om2 * od)) : (deta * deta / 6.0);
            lut_I0up[k2i] = s_od * inv_om;
            lut_I1up[k2i] = (od > 1e-4) ? ((1.0 - c_od) / (om * od)) : (0.5 * deta);
        }
        const int* k2ip = k2_int_g.data();
        const double* lc = lut_c.data();
        const double* lsi = lut_sinv.data();
        const double* lom = lut_oms.data();
        const double* l0u = lut_I0u.data();
        const double* l1u = lut_I1u.data();
        const double* l0p = lut_I0up.data();
        const double* l1p = lut_I1up.data();
        bool has_F = (F0_ptr && F1_ptr);
        #pragma omp parallel for schedule(static) if(N >= 64)
        for (size_t id = 1; id < N3; ++id) {
            int k2i = k2ip[id];
            if (k2i > k2_bin_max) continue;
            double c_od = lc[k2i], sinv = lsi[k2i], oms = lom[k2i];
            if (has_F) {
                double I0_u = l0u[k2i], I1_u = l1u[k2i], I0_up = l0p[k2i], I1_up = l1p[k2i];
                for (int c = 0; c < 6; ++c) {
                    cpx u0 = u_vec[c][id];
                    cpx p0 = up_vec[c][id];
                    cpx a0 = (*F0_ptr)[c][id];
                    cpx df = (*F1_ptr)[c][id] - a0;
                    u_vec[c][id]  = cpx(u0.real()*c_od + p0.real()*sinv + a0.real()*I0_u  + df.real()*I1_u,
                                        u0.imag()*c_od + p0.imag()*sinv + a0.imag()*I0_u  + df.imag()*I1_u);
                    up_vec[c][id] = cpx(p0.real()*c_od - u0.real()*oms  + a0.real()*I0_up + df.real()*I1_up,
                                        p0.imag()*c_od - u0.imag()*oms  + a0.imag()*I0_up + df.imag()*I1_up);
                }
            } else {
                for (int c = 0; c < 6; ++c) {
                    cpx u0 = u_vec[c][id];
                    cpx p0 = up_vec[c][id];
                    u_vec[c][id]  = cpx(u0.real()*c_od + p0.real()*sinv, u0.imag()*c_od + p0.imag()*sinv);
                    up_vec[c][id] = cpx(p0.real()*c_od - u0.real()*oms,  p0.imag()*c_od - u0.imag()*oms);
                }
            }
        }
    };

    // Compute Omega_GW(k) from u = a*h, u' = a*(h' + Hc*h) => h = u/a, h' = (u' - Hc*u)/a
    // Exact: Omega_GW(k) = (1 / (96 * Hc^2 * a^2)) * (k^3 / (2 pi^2)) * <|u' - Hc*u|^2 + k^2 |u|^2> * (L^3 / N^6)
    int nbins = N / 2;
    auto compute_omega_split = [&](double a_cur, double Hc,
                                   std::vector<double>& k_out,
                                   std::vector<double>& om_early_out,
                                   std::vector<double>& om_late_out,
                                   std::vector<double>& om_cross_out,
                                   std::vector<double>& om_tot_out) {
        k_out.assign(nbins, 0.0);
        om_early_out.assign(nbins, 0.0);
        om_late_out.assign(nbins, 0.0);
        om_cross_out.assign(nbins, 0.0);
        om_tot_out.assign(nbins, 0.0);
        std::vector<int> cnt(nbins, 0);
        double inv_N6 = 1.0 / ((double)N3 * (double)N3);
        double vol = L * L * L;
        double pref = 1.0 / (96.0 * Hc * Hc * a_cur * a_cur);
        static const double mult[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
        for (int ix = 0; ix < N; ++ix) {
            int kx = k_signed(ix, N);
            for (int iy = 0; iy < N; ++iy) {
                int ky = k_signed(iy, N);
                for (int iz = 0; iz < N; ++iz) {
                    int kz = k_signed(iz, N);
                    int k2i = kx*kx + ky*ky + kz*kz;
                    if (k2i == 0) continue;
                    double km = std::sqrt((double)k2i);
                    int b = (int)std::round(km) - 1;
                    if (b < 0 || b >= nbins) continue;
                    size_t id = idx3(ix, iy, iz, N);
                    double k2 = k2_g[id];
                    double e_ee = 0.0, e_ll = 0.0, e_cr = 0.0, e_tt = 0.0;
                    for (int c = 0; c < 6; ++c) {
                        cpx ue = u_early[c][id];
                        cpx pe = up_early[c][id] - Hc * ue;
                        cpx ul = u_late[c][id];
                        cpx pl = up_late[c][id] - Hc * ul;
                        cpx ut = ue + ul;
                        cpx pt = pe + pl;
                        double w = mult[c];
                        e_ee += w * (std::norm(pe) + k2 * std::norm(ue));
                        e_ll += w * (std::norm(pl) + k2 * std::norm(ul));
                        e_cr += w * 2.0 * (std::real(std::conj(pe) * pl) + k2 * std::real(std::conj(ue) * ul));
                        e_tt += w * (std::norm(pt) + k2 * std::norm(ut));
                    }
                    double k_phys = km * dk;
                    double fac = pref * (k_phys * k_phys * k_phys / (2.0 * M_PI * M_PI)) * inv_N6 * vol;
                    k_out[b]        += k_phys;
                    om_early_out[b] += fac * e_ee;
                    om_late_out[b]  += fac * e_ll;
                    om_cross_out[b] += fac * e_cr;
                    om_tot_out[b]   += fac * e_tt;
                    cnt[b]++;
                }
            }
        }
        for (int b = 0; b < nbins; ++b) {
            if (cnt[b] > 0) {
                k_out[b]        /= cnt[b];
                om_early_out[b] /= cnt[b];
                om_late_out[b]  /= cnt[b];
                om_cross_out[b] /= cnt[b];
                om_tot_out[b]   /= cnt[b];
            }
        }
    };

    // High-k resolution target for GW & acoustic phase convergence:
    // Resolve ALL modes up to k_res = min(10 * k_NL, k_UV, 0.45 * k_nyq) with k_res * deta <= 0.45 * dt_scale!
    // Under exact 2nd-order piecewise-linear Duhamel stepping, phase/amplitude error is (k*deta)^2/12 < 1.7% at 10 k_NL
    // and converges quadratically as dt_scale = 1.0 -> 0.5 -> 0.25!
    double k_nyq = M_PI * N / L;
    double k_res = std::min({10.0 * k_NL, std::max(8.0 * k_NL, k_UV), 0.45 * k_nyq});
    double eta_rd_extra = 6.0 * M_PI / (k_NL / std::sqrt(3.0)); // 3 full acoustic periods of k_NL (30 periods at 10 k_NL) in RD
    double eta_stop_rd = 0.0;
    bool in_rd_tail = false;

    int step_count = 0;
    bool recorded_pre_evap = false;
    std::vector<double> k_bins_save, delta2_pre_evap, delta2_at_evap, phi2_pre_evap, phi2_at_evap;
    std::vector<int> cnt_tmp;

    // Helper: compute current dm_k and (for mode=1) unreduced dm_grav_k
    auto compute_dm_and_fields = [&](double a_cur, double Hc, double Om_m, double Om_r, double f_rem,
                                     std::vector<cpx>& dm_k) {
        if (mode == 2) {
            double grow = a_cur / a_init;
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (size_t id = 0; id < N3; ++id) dm_k[id] = grow * dm_k_init[id];
            solve_poisson_grad(Hc, Om_m, Om_r, dm_k, dr_k, phik, fx_g, fy_g, fz_g);
        } else if (f_rem > 1e-10) {
            deposit_cic(px, py, pz, m_cur, rho_m_g, N);
            double inv_f = 1.0 / f_rem;
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (size_t id = 0; id < N3; ++id) rbuf0[id] = rho_m_g[id] * inv_f - 1.0;
            fft_plan.r2c_single(rbuf0, fft_work, dm_k);
            solve_poisson_grad(Hc, Om_m, Om_r, dm_k, dr_k, phik, fx_g, fy_g, fz_g);
            if (mode == 1) {
                // Static-halo / non-expanding control: particle gravity uses UNREDUCED M_grav = M_0 (pure eMD gravity!)
                // For sigma_M == 0, dm_grav_k == dm_k identically and Hc_eMD^2 = rho_m0_com/(3a), so force = (1/Om_m) * matter force.
                // For sigma_M > 0, deposit m0 directly so halos don't lose gravitational binding mass during evaporation!
                double Hc_emd = std::sqrt((rho_m0_com / a_cur) / 3.0);
                if (sigma_M <= 1e-6) {
                    solve_poisson_grad(Hc_emd, 1.0, 0.0, dm_k, dr_k, phik_grav, fx_grav_g, fy_grav_g, fz_grav_g);
                } else {
                    deposit_cic(px, py, pz, m0, rho_m_g, N);
                    #pragma omp parallel for schedule(static) if(N >= 64)
                    for (size_t id = 0; id < N3; ++id) rbuf0[id] = rho_m_g[id] - 1.0;
                    fft_plan.r2c_single(rbuf0, fft_work, cbuf2);
                    solve_poisson_grad(Hc_emd, 1.0, 0.0, cbuf2, dr_k, phik_grav, fx_grav_g, fy_grav_g, fz_grav_g);
                }
            }
        } else {
            std::fill(dm_k.begin(), dm_k.end(), cpx(0.0, 0.0));
            solve_poisson_grad(Hc, 0.0, Om_r, dm_k, dr_k, phik, fx_g, fy_g, fz_g);
        }
    };

    std::vector<cpx> dm_k(N3), dinj_k(N3);
    bool fields_ready = false;

    const int k2_bin_max_ck = (N / 2) * (N / 2) + (N / 2);
    std::vector<uint32_t> active_k_ids;
    active_k_ids.reserve(N3 / 2 + 1024);
    for (size_t id = 1; id < N3; ++id) {
        if (k2_int_g[id] <= k2_bin_max_ck) active_k_ids.push_back((uint32_t)id);
    }

    auto save_ckpt = [&](const std::string& path) {
        std::string tmp = path + ".tmp";
        FILE* cf = std::fopen(tmp.c_str(), "wb");
        if (!cf) { std::fprintf(stderr, "Failed to write ckpt %s\n", tmp.c_str()); std::exit(2); }
        auto wr = [&](const void* p, size_t sz, size_t n) {
            if (n > 0 && std::fwrite(p, sz, n, cf) != n) { std::fprintf(stderr, "ckpt write err\n"); std::exit(2); }
        };
        uint64_t magic = 0x33373832434B5054ULL;
        wr(&magic, sizeof(magic), 1);
        wr(&N, sizeof(N), 1); wr(&Npc, sizeof(Npc), 1); wr(&mode, sizeof(mode), 1);
        wr(&a, sizeof(a), 1); wr(&t, sizeof(t), 1); wr(&eta, sizeof(eta), 1);
        wr(&R_com, sizeof(R_com), 1); wr(&eta_stop_rd, sizeof(eta_stop_rd), 1);
        int fl_rd = in_rd_tail ? 1 : 0, fl_pre = recorded_pre_evap ? 1 : 0;
        wr(&step_count, sizeof(step_count), 1); wr(&fl_rd, sizeof(fl_rd), 1); wr(&fl_pre, sizeof(fl_pre), 1);
        wr(px.data(), sizeof(double), Np); wr(py.data(), sizeof(double), Np); wr(pz.data(), sizeof(double), Np);
        wr(vx.data(), sizeof(double), Np); wr(vy.data(), sizeof(double), Np); wr(vz.data(), sizeof(double), Np);
        wr(m0.data(), sizeof(double), Np); wr(t_ev.data(), sizeof(double), Np);
        wr(dr_k.data(), sizeof(cpx), N3);  wr(tr_k.data(), sizeof(cpx), N3);
        uint64_t n_act = active_k_ids.size();
        wr(&n_act, sizeof(n_act), 1);
        std::vector<cpx> pack(n_act);
        auto wr_tensor = [&](const std::vector<std::vector<cpx>>& arr) {
            for (int c = 0; c < 6; ++c) {
                for (size_t j = 0; j < n_act; ++j) pack[j] = arr[c][active_k_ids[j]];
                wr(pack.data(), sizeof(cpx), n_act);
            }
        };
        wr_tensor(u_early); wr_tensor(up_early); wr_tensor(u_late); wr_tensor(up_late);
        auto wr_vec = [&](const std::vector<double>& v) {
            uint64_t sz = v.size(); wr(&sz, sizeof(sz), 1);
            if (sz > 0) wr(v.data(), sizeof(double), sz);
        };
        wr_vec(k_bins_save); wr_vec(delta2_pre_evap); wr_vec(delta2_at_evap);
        wr_vec(phi2_pre_evap); wr_vec(phi2_at_evap); wr_vec(omega_pre_snap_bin);
        std::fclose(cf);
        std::rename(tmp.c_str(), path.c_str());
    };

    if (!ckpt_path.empty()) {
        FILE* cf = std::fopen(ckpt_path.c_str(), "rb");
        if (cf) {
            auto rd = [&](void* p, size_t sz, size_t n) {
                if (n > 0 && std::fread(p, sz, n, cf) != n) { std::fprintf(stderr, "ckpt read err\n"); std::exit(2); }
            };
            uint64_t magic = 0; int cN = 0, cNpc = 0, cmode = 0;
            rd(&magic, sizeof(magic), 1);
            rd(&cN, sizeof(cN), 1); rd(&cNpc, sizeof(cNpc), 1); rd(&cmode, sizeof(cmode), 1);
            if (magic != 0x33373832434B5054ULL || cN != N || cNpc != Npc || cmode != mode) {
                std::fprintf(stderr, "ckpt mismatch!\n"); return 2;
            }
            rd(&a, sizeof(a), 1); rd(&t, sizeof(t), 1); rd(&eta, sizeof(eta), 1);
            rd(&R_com, sizeof(R_com), 1); rd(&eta_stop_rd, sizeof(eta_stop_rd), 1);
            int fl_rd = 0, fl_pre = 0;
            rd(&step_count, sizeof(step_count), 1); rd(&fl_rd, sizeof(fl_rd), 1); rd(&fl_pre, sizeof(fl_pre), 1);
            in_rd_tail = (fl_rd != 0); recorded_pre_evap = (fl_pre != 0);
            rd(px.data(), sizeof(double), Np); rd(py.data(), sizeof(double), Np); rd(pz.data(), sizeof(double), Np);
            rd(vx.data(), sizeof(double), Np); rd(vy.data(), sizeof(double), Np); rd(vz.data(), sizeof(double), Np);
            rd(m0.data(), sizeof(double), Np); rd(t_ev.data(), sizeof(double), Np);
            rd(dr_k.data(), sizeof(cpx), N3);  rd(tr_k.data(), sizeof(cpx), N3);
            uint64_t n_act = 0; rd(&n_act, sizeof(n_act), 1);
            if (n_act != active_k_ids.size()) { std::fprintf(stderr, "ckpt n_act mismatch\n"); return 2; }
            std::vector<cpx> pack(n_act);
            auto rd_tensor = [&](std::vector<std::vector<cpx>>& arr) {
                for (int c = 0; c < 6; ++c) {
                    rd(pack.data(), sizeof(cpx), n_act);
                    for (size_t j = 0; j < n_act; ++j) arr[c][active_k_ids[j]] = pack[j];
                }
            };
            rd_tensor(u_early); rd_tensor(up_early); rd_tensor(u_late); rd_tensor(up_late);
            auto rd_vec = [&](std::vector<double>& v) {
                uint64_t sz = 0; rd(&sz, sizeof(sz), 1); v.resize(sz);
                if (sz > 0) rd(v.data(), sizeof(double), sz);
            };
            rd_vec(k_bins_save); rd_vec(delta2_pre_evap); rd_vec(delta2_at_evap);
            rd_vec(phi2_pre_evap); rd_vec(phi2_at_evap); rd_vec(omega_pre_snap_bin);
            std::fclose(cf);
            std::printf("CKPT_LOADED step=%d a=%.6f t=%.6e in_rd=%d <- %s\n", step_count, a, t, (int)in_rd_tail, ckpt_path.c_str());
            std::fflush(stdout);
        }
    }

    int steps_this_slice = 0;
    bool static_transferred = false;
    while (true) {
        double f_rem = 0.0;
        if (t < t_evap_begin) {
            f_rem = 1.0;
        } else {
            #pragma omp parallel for reduction(+:f_rem) schedule(static) if(Np >= 65536)
            for (size_t i = 0; i < Np; ++i) {
                if (t >= t_ev[i]) {
                    m_cur[i] = 0.0;
                } else {
                    double frac = 1.0 - t / t_ev[i];
                    m_cur[i] = m0[i] * std::cbrt(frac);
                }
                f_rem += m_cur[i];
            }
            f_rem /= (double)N3;
        }

        double rho_m = (rho_m0_com * f_rem) / (a * a * a);
        double rho_r = R_com / (a * a * a * a);
        double rho_tot = std::max(rho_m + rho_r, 1e-30);
        double H = std::sqrt(rho_tot / 3.0);
        double Hc = a * H;
        double Om_m = rho_m / rho_tot;
        double Om_r = rho_r / rho_tot;

        // Compute initial fields & TT forcing once; subsequent steps reuse endpoint fields from prior step!
        if (!fields_ready) {
            compute_dm_and_fields(a, Hc, Om_m, Om_r, f_rem, dm_k);
            compute_tt_forcing(a, Hc, Om_m, Om_r, F_prev);
            fields_ready = true;
            has_F_prev = true;
        }

        // Check stopping criterion
        if (!in_rd_tail && Om_m < 1e-3 && t >= t_evap_end) {
            in_rd_tail = true;
            eta_stop_rd = eta + eta_rd_extra;
        }
        if (in_rd_tail && eta >= eta_stop_rd - 1e-12) break;
        if (step_count > 200000) break;

        // Record pre-evaporation diagnostics at onset of evaporation
        if (!recorded_pre_evap && t >= t_evap_begin - 1e-12 * t_eva_ref) {
            recorded_pre_evap = true;
            compute_delta2_spectrum(dm_k, N, L, nbins, k_bins_save, delta2_pre_evap, cnt_tmp);
            compute_delta2_spectrum(phik, N, L, nbins, k_bins_save, phi2_pre_evap, cnt_tmp);
            std::vector<double> tmp_l, tmp_c, tmp_t;
            compute_omega_split(a, Hc, k_bins_save, omega_pre_snap_bin, tmp_l, tmp_c, tmp_t);
        }

        // Record peak-nonlinear snapshot at t = 0.85 t_eva_ref
        if (delta2_at_evap.empty() && t >= 0.85 * t_eva_ref) {
            compute_delta2_spectrum(dm_k, N, L, nbins, k_bins_save, delta2_at_evap, cnt_tmp);
            compute_delta2_spectrum(phik, N, L, nbins, k_bins_save, phi2_at_evap, cnt_tmp);
        }

        // Time-convergent conformal timestep deta controlled by k_res & cusp resolution & dt_scale:
        // Enforce GW-phase limit k_res * deta <= 0.45 * dt_scale in ALL eras (including pre-evaporation t < t_evap_begin)!
        double deta;
        bool is_early_step = (t < t_evap_begin - 1e-12 * t_eva_ref);
        if (!is_early_step && !static_transferred) {
            // Exact quasi-static matter-era quadrupole transfer at t = t_evap_begin:
            //   u_stat(k) = F_prev(k) / omega_k^2, where omega_k^2 = max(k^2 - 0.5*Hc^2*Om_m, 0.01*k^2)
            // Moves u_stat from u_early to u_late (preserving u_early + u_late == u_tot identically)
            // so the sharp source split at t_evap_begin does not inject canceling quench ringing!
            double app_over_a = 0.5 * Hc * Hc * Om_m;
            const int k2_bin_max = (N / 2) * (N / 2) + (N / 2);
            double dk2 = dk * dk;
            const int* k2ip = k2_int_g.data();
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (size_t id = 1; id < N3; ++id) {
                int k2i = k2ip[id];
                if (k2i > k2_bin_max) continue;
                double k2 = (double)k2i * dk2;
                double om2 = std::max(k2 - app_over_a, 0.01 * k2);
                double inv_om2 = 1.0 / om2;
                for (int c = 0; c < 6; ++c) {
                    cpx u_stat = F_prev[c][id] * inv_om2;
                    u_early[c][id] -= u_stat;
                    u_late[c][id]  += u_stat;
                }
            }
            static_transferred = true;
        }
        if (is_early_step) {
            double deta_bg = 0.05 * dt_scale / Hc;
            double deta_gw = 0.45 * dt_scale / k_res;
            // Exact quadratic-midpoint step to hit t_evap_begin without overshooting:
            // (a + 0.5*a*Hc*deta)*deta = t_evap_begin - t
            double dt_rem = t_evap_begin - t;
            double deta_end = dt_rem / (a + 0.5 * Hc * dt_rem);
            deta = std::min({deta_bg, deta_gw, deta_end});
            if (deta < 1e-15) deta = 1e-15;
        } else if (!in_rd_tail) {
            double deta_bg = 0.012 * dt_scale / Hc;
            double deta_gw = 0.45 * dt_scale / k_res; // resolves BOTH GW oscillation k*deta and acoustic cs*k*deta!
            if (sigma_M <= 1e-6 && t < t_eva_ref) {
                double rem_t = t_eva_ref - t;
                // Resolve Hawking cusp down to rem_t ~ 1e-4 t_eva_ref cleanly!
                double deta_cusp = std::max(1e-4 * dt_scale / Hc, 0.08 * dt_scale * rem_t / a);
                deta = std::min({deta_bg, deta_gw, deta_cusp});
                if (t + a * deta >= t_eva_ref) deta = (t_eva_ref - t) / a;
            } else {
                deta = std::min(deta_bg, deta_gw);
            }
        } else {
            double deta_bg = 0.025 * dt_scale / Hc;
            double deta_gw = 0.45 * dt_scale / k_res;
            deta = std::min(deta_bg, deta_gw);
            if (eta + deta > eta_stop_rd) deta = eta_stop_rd - eta;
        }

        // Step 1: Advance PBH positions & velocities
        //   mode=0: full dynamical evaporation gravity (fx_g)
        //   mode=1: non-expanding static-halo control (unreduced eMD gravity fx_grav_g during evaporation!)
        //   mode=2: linear (no particles)
        //   mode=3: legacy frozen positions for t >= t_evap_begin
        bool move_particles = (mode == 0) || (mode == 1) || (mode == 3 && is_early_step);
        if (move_particles && f_rem > 1e-10) {
            bool use_unreduced = (mode == 1 && !is_early_step);
            if (use_unreduced) {
                interp_cic_force(px, py, pz, fx_grav_g, fy_grav_g, fz_grav_g, ax, ay, az, N);
            } else {
                interp_cic_force(px, py, pz, fx_g, fy_g, fz_g, ax, ay, az, N);
            }
            double Hc_drag = use_unreduced ? std::sqrt((rho_m0_com / a) / 3.0) : Hc;
            double damp_v = std::exp(-Hc_drag * deta);
            double kick_fac = (Hc_drag * deta > 1e-6) ? ((1.0 - damp_v) / Hc_drag) : deta;
            #pragma omp parallel for schedule(static) if(Np >= 65536)
            for (size_t i = 0; i < Np; ++i) {
                double vx_new = vx[i] * damp_v + ax[i] * kick_fac;
                double vy_new = vy[i] * damp_v + ay[i] * kick_fac;
                double vz_new = vz[i] * damp_v + az[i] * kick_fac;
                double x_new = px[i] + 0.5 * (vx[i] + vx_new) * deta;
                double y_new = py[i] + 0.5 * (vy[i] + vy_new) * deta;
                double z_new = pz[i] + 0.5 * (vz[i] + vz_new) * deta;
                px[i] = x_new - std::floor(x_new);
                py[i] = y_new - std::floor(y_new);
                pz[i] = z_new - std::floor(z_new);
                vx[i] = vx_new; vy[i] = vy_new; vz[i] = vz_new;
            }
        }

        // Step 2: Advance background (a, t, eta) and Strang-split Hawking radiation injection + exact acoustic rotation
        double a_mid = a + 0.5 * a * Hc * deta;
        double dt = a_mid * deta;
        double t_next = t + dt;
        if (is_early_step && t_next >= t_evap_begin - 1e-12 * t_eva_ref) {
            t_next = t_evap_begin;
        }
        if (sigma_M <= 1e-6 && t < t_eva_ref && t_next >= t_eva_ref - 1e-13 * t_eva_ref) {
            t_next = t_eva_ref;
        }
        double f_rem_next = 0.0;
        if (is_early_step || t_next < t_evap_begin) {
            f_rem_next = 1.0;
        } else {
            #pragma omp parallel for reduction(+:f_rem_next) schedule(static) if(Np >= 65536)
            for (size_t i = 0; i < Np; ++i) {
                double m_next = (t_next >= t_ev[i]) ? 0.0 : (m0[i] * std::cbrt(std::max(0.0, 1.0 - t_next / t_ev[i])));
                w_tmp[i] = std::max(0.0, m_cur[i] - m_next);
                f_rem_next += m_next;
            }
            f_rem_next /= (double)N3;
        }
        double df_evap = std::max(0.0, f_rem - f_rem_next);
        double dR_com = a_mid * rho_m0_com * df_evap;
        double R_com_half = R_com + 0.5 * dR_com;
        double R_com_new  = R_com + dR_com;

        // Compute spatial injection contrast once for Strang-split (half before, half after acoustic step)
        bool do_inj = (df_evap > 1e-14 && R_com_new > 0.0);
        if (do_inj) {
            if (mode == 2) {
                dinj_k = dm_k;
            } else {
                deposit_cic(px, py, pz, w_tmp, rho_ev_g, N);
                double inv_df = 1.0 / df_evap;
                #pragma omp parallel for schedule(static) if(N >= 64)
                for (size_t id = 0; id < N3; ++id) rbuf0[id] = rho_ev_g[id] * inv_df - 1.0;
                fft_plan.r2c_single(rbuf0, fft_work, dinj_k);
            }
            // First half injection
            double alpha1 = (0.5 * dR_com) / R_com_half;
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (size_t id = 1; id < N3; ++id) {
                dr_k[id] = (1.0 - alpha1) * dr_k[id] + alpha1 * dinj_k[id];
                tr_k[id] = (1.0 - alpha1) * tr_k[id];
            }
        }

        // Exact acoustic rotation over deta (using k2_int trig LUT)
        if (R_com_half > 1e-12 * rho_m0_com * a_mid) {
            const double cs_dk = dk / std::sqrt(3.0);
            for (int k2i = 1; k2i <= k2_int_max; ++k2i) {
                double oms = cs_dk * std::sqrt((double)k2i);
                double ang = oms * deta;
                lut_ac_c[k2i]  = std::cos(ang);
                lut_ac_s[k2i]  = std::sin(ang);
                lut_ac_o[k2i]  = oms;
                lut_ac_io[k2i] = 1.0 / oms;
            }
            const int* k2ip = k2_int_g.data();
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (size_t id = 1; id < N3; ++id) {
                int k2i = k2ip[id];
                double c_os = lut_ac_c[k2i], s_os = lut_ac_s[k2i];
                double oms = lut_ac_o[k2i], inv_oms = lut_ac_io[k2i];
                cpx dr_eq = -4.0 * phik[id];
                cpx ddr = dr_k[id] - dr_eq;
                cpx dr_p = -(4.0 / 3.0) * tr_k[id];
                cpx ddr_new  = ddr * c_os + (dr_p * inv_oms) * s_os;
                cpx dr_p_new = dr_p * c_os - ddr * (oms * s_os);
                dr_k[id] = dr_eq + ddr_new;
                tr_k[id] = -0.75 * dr_p_new;
            }
        }

        // Second half injection
        if (do_inj) {
            double alpha2 = (0.5 * dR_com) / R_com_new;
            #pragma omp parallel for schedule(static) if(N >= 64)
            for (size_t id = 1; id < N3; ++id) {
                dr_k[id] = (1.0 - alpha2) * dr_k[id] + alpha2 * dinj_k[id];
                tr_k[id] = (1.0 - alpha2) * tr_k[id];
            }
        }

        // Advance background state to t_next, eta + deta
        double a_new = a + a * Hc * deta + 0.5 * a * Hc * Hc * (1.0 + 0.5 * Om_m) * deta * deta;
        R_com = R_com_new;
        t = t_next;
        eta += deta;
        a = a_new;

        // Update m_cur for endpoint t_next and compute endpoint TT source F_curr for exact 2nd-order Duhamel step!
        double f_rem_end = 0.0;
        if (is_early_step || t < t_evap_begin) {
            f_rem_end = 1.0;
        } else {
            #pragma omp parallel for reduction(+:f_rem_end) schedule(static) if(Np >= 65536)
            for (size_t i = 0; i < Np; ++i) {
                if (t >= t_ev[i]) m_cur[i] = 0.0;
                else m_cur[i] = m0[i] * std::cbrt(std::max(0.0, 1.0 - t / t_ev[i]));
                f_rem_end += m_cur[i];
            }
            f_rem_end /= (double)N3;
        }
        double rho_m_e = (rho_m0_com * f_rem_end) / (a * a * a);
        double rho_r_e = R_com / (a * a * a * a);
        double rho_tot_e = std::max(rho_m_e + rho_r_e, 1e-30);
        double Hc_e = a * std::sqrt(rho_tot_e / 3.0);
        double Om_m_e = rho_m_e / rho_tot_e;
        double Om_r_e = rho_r_e / rho_tot_e;

        compute_dm_and_fields(a, Hc_e, Om_m_e, Om_r_e, f_rem_end, dm_k);
        compute_tt_forcing(a, Hc_e, Om_m_e, Om_r_e, F_curr);

        double Hc_mid = 0.5 * (Hc + Hc_e);
        double Om_m_mid = 0.5 * (Om_m + Om_m_e);
        if (is_early_step) {
            // Early eMD clustering source drives u_early; u_late stays zero
            step_duhamel_u(deta, Hc_mid, Om_m_mid, u_early, up_early, &F_prev, &F_curr);
        } else {
            // u_early propagates FREELY (source=0) with exact Hubble redshifting to eta_fin!
            // u_late receives the evaporation + RD acoustic source!
            step_duhamel_u(deta, Hc_mid, Om_m_mid, u_early, up_early, nullptr, nullptr);
            step_duhamel_u(deta, Hc_mid, Om_m_mid, u_late,  up_late,  &F_prev, &F_curr);
        }
        F_prev.swap(F_curr);
        step_count++;
        steps_this_slice++;
        if (max_steps_slice > 0 && steps_this_slice >= max_steps_slice && !ckpt_path.empty()) {
            save_ckpt(ckpt_path);
            std::printf("CKPT_SAVED step=%d a=%.6f t=%.6e in_rd=%d -> %s\n", step_count, a, t, (int)in_rd_tail, ckpt_path.c_str());
            std::fflush(stdout);
            return 0;
        }
    }
    if (!ckpt_path.empty()) std::remove(ckpt_path.c_str());

    // Final GW spectrum in RD (exact split: early_fin + late_fin + cross_fin == tot!)
    double rho_r_fin = R_com / (a * a * a * a);
    double Hc_fin = a * std::sqrt(rho_r_fin / 3.0);
    std::vector<double> k_fin, om_early_fin, om_late_fin, om_cross_fin, om_tot_fin;
    compute_omega_split(a, Hc_fin, k_fin, om_early_fin, om_late_fin, om_cross_fin, om_tot_fin);

    std::vector<double> k_dr, delta2_dr_fin;
    compute_delta2_spectrum(dr_k, N, L, nbins, k_dr, delta2_dr_fin, cnt_tmp);

    FILE* fp = std::fopen(out_path.c_str(), "w");
    if (!fp) {
        std::fprintf(stderr, "Failed to open %s\n", out_path.c_str());
        return 1;
    }
    std::fprintf(fp, "# N=%d Npc=%d a_ratio=%.4f sigma_M=%.4f mode=%d seed=%llu dt_scale=%.4f k_eva=%.6f k_NL=%.6f k_UV=%.6f kUV_over_kNL=%.6f k_res=%.6f steps=%d a_fin=%.6f Hc_fin=%.6f\n",
                 N, Npc, a_ratio, sigma_M, mode, (unsigned long long)seed, dt_scale,
                 k_eva, k_NL, k_UV, k_UV / k_NL, k_res, step_count, a, Hc_fin);
    std::fprintf(fp, "k,k_over_kNL,k_over_kUV,Delta2_dm_pre,Delta2_dm_evap,Delta2_Phi_pre,Delta2_Phi_evap,Delta2_dr_fin,Omega_GW_pre_snap,Omega_GW_early_fin,Omega_GW_late_fin,Omega_GW_cross_fin,Omega_GW_tot\n");
    for (int b = 0; b < nbins; ++b) {
        if (k_fin[b] <= 0.0) continue;
        double d_pre = (b < (int)delta2_pre_evap.size()) ? delta2_pre_evap[b] : 0.0;
        double d_ev  = (b < (int)delta2_at_evap.size()) ? delta2_at_evap[b] : d_pre;
        double p_pre = (b < (int)phi2_pre_evap.size()) ? phi2_pre_evap[b] : 0.0;
        double p_ev  = (b < (int)phi2_at_evap.size()) ? phi2_at_evap[b] : p_pre;
        double o_ps  = (b < (int)omega_pre_snap_bin.size()) ? omega_pre_snap_bin[b] : 0.0;
        std::fprintf(fp, "%.6f,%.6f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                     k_fin[b], k_fin[b] / k_NL, k_fin[b] / k_UV,
                     d_pre, d_ev, p_pre, p_ev, delta2_dr_fin[b],
                     o_ps, om_early_fin[b], om_late_fin[b], om_cross_fin[b], om_tot_fin[b]);
    }
    std::fclose(fp);
    std::printf("DONE N=%d Npc=%d a_ratio=%.1f sig=%.2f mode=%d dt_scale=%.2f kUV/kNL=%.2f maxD2=%.1f steps=%d -> %s\n",
                N, Npc, a_ratio, sigma_M, mode, dt_scale, k_UV / k_NL,
                delta2_at_evap.empty() ? 0.0 : *std::max_element(delta2_at_evap.begin(), delta2_at_evap.end()),
                step_count, out_path.c_str());
    return 0;
}
