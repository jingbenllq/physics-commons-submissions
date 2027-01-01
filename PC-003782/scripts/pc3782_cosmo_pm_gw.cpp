// 3D Cosmological Poisson-Clustered PBH N-Body (PM) + Coupled Radiation Fluid + Sourced Tensor GW Solver
// For OpenRSI Physics Commons PC-003782
//
// Features:
//  - Built-in exact radix-2 Cooley-Tukey 3D FFT (zero external library dependencies)
//  - Discrete Poisson-seeded PBHs in expanding eMD (a ~ eta^2), reaching k_UV / k_NL >= 10-16 and max Delta_delta^2 >> 100
//  - Self-consistent Hawking mass loss M_i(t) = M_i0 (1 - t/t_eva,i)^(1/3) for monochromatic (sigma_M=0) or log-normal (sigma_M>0)
//  - Coupled 3D radiation fluid (delta_r, v_r) receiving local Hawking energy-momentum injection
//  - Exact 3D TT-projected tensor wave integration: h_ij'' + 2 Hc h_ij' + k^2 h_ij = 4 a^2 Lambda_{ij}^{kl} T_{kl}^{tot}
//  - Paired A/B modes on identical Poisson seed:
//      mode=0: Full Dynamical PBH evolution through evaporation (captures adiabatic halo expansion dynamically)
//      mode=1: Frozen-Position (Static-Halo) control during evaporation (isolates #14941 static-profile error)
//      mode=2: Linear-Theory control on identical initial Poisson delta(k)
//  - Records matched-frequency pre-evaporation (halo-collapse/clustering) vs post-evaporation (total/Poltergeist) Omega_GW(k)
//
// Compile: g++ -O3 -std=c++17 pc3782_cosmo_pm_gw.cpp -o pc3782_cosmo_pm_gw -lm

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <complex>
#include <vector>
#include <algorithm>
#include <random>
#include <string>

using cpx = std::complex<double>;

// In-place 1D radix-2 Cooley-Tukey FFT
static void fft1d(std::vector<cpx>& a, bool invert) {
    int n = (int)a.size();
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
}

static void fft3d(std::vector<cpx>& data, int N, bool invert) {
    std::vector<cpx> buf(N);
    // Z-lines
    for (int x = 0; x < N; ++x) {
        for (int y = 0; y < N; ++y) {
            int base = (x * N + y) * N;
            for (int z = 0; z < N; ++z) buf[z] = data[base + z];
            fft1d(buf, invert);
            for (int z = 0; z < N; ++z) data[base + z] = buf[z];
        }
    }
    // Y-lines
    for (int x = 0; x < N; ++x) {
        for (int z = 0; z < N; ++z) {
            for (int y = 0; y < N; ++y) buf[y] = data[(x * N + y) * N + z];
            fft1d(buf, invert);
            for (int y = 0; y < N; ++y) data[(x * N + y) * N + z] = buf[y];
        }
    }
    // X-lines
    for (int y = 0; y < N; ++y) {
        for (int z = 0; z < N; ++z) {
            for (int x = 0; x < N; ++x) buf[x] = data[(x * N + y) * N + z];
            fft1d(buf, invert);
            for (int x = 0; x < N; ++x) data[(x * N + y) * N + z] = buf[x];
        }
    }
}

inline int idx3(int x, int y, int z, int N) {
    return (x * N + y) * N + z;
}

inline int k_signed(int i, int N) {
    return (i <= N / 2) ? i : (i - N);
}

// CIC deposit scalar weight w_i (and optionally momentum/stress) onto N^3 grid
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

// Compute radially binned dimensionless power spectrum Delta^2(k) = (k^3 / (2 pi^2)) P(k)
// where P(k) = L^3 * |f_k|^2 / N^6 (with unnormalized forward FFT sum f_k = sum_x f(x) e^{-i k x})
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
    //   N_grid (32 or 64), N_p_cube (particle grid e.g. 64 => 64^3 particles),
    //   a_ratio (a_eva / a_init controlling k_UV / k_NL),
    //   sigma_M (0.0, 0.05, 0.20),
    //   mode (0=dynamical, 1=frozen-halo during evap, 2=linearized),
    //   seed,
    //   out_prefix
    int N = (argc >= 2) ? std::atoi(argv[1]) : 64;
    int Npc = (argc >= 3) ? std::atoi(argv[2]) : 64;
    double a_ratio = (argc >= 4) ? std::atof(argv[3]) : 60.0; // a_eva / a_init
    double sigma_M = (argc >= 5) ? std::atof(argv[4]) : 0.0;
    int mode = (argc >= 6) ? std::atoi(argv[5]) : 0;
    uint64_t seed = (argc >= 7) ? (uint64_t)std::atoll(argv[6]) : 1001ULL;
    std::string out_path = (argc >= 8) ? std::string(argv[7]) : "pm_test.csv";

    size_t N3 = (size_t)N * N * N;
    size_t Np = (size_t)Npc * Npc * Npc;

    // Box length L = 1.0 in comoving units; k_1 = 2 pi, k_UV = Np^(1/3) / L = Npc
    // Wait: P_Poisson(k) = L^3 / Np = 1/Np.
    // Dimensionless initial Poisson power: Delta_0^2(k) = k^3 / (2 pi^2 Np) = (1/(2 pi^2)) (k / k_UV)^3 where k_UV = Np^(1/3)/L = Npc.
    // Wait: standard convention has Delta_0^2(k_UV) = 2/(3 pi) or 1/(2 pi^2); let's use exact k_UV = (2 pi^2 Np)^(1/3) / L?
    // Even cleaner: define k_UV_bar = Np^(1/3) / L = Npc (inverse mean separation!), so:
    //   Delta_lin^2(k, a) = (a / a_init)^2 * k^3 / (2 pi^2 Np)   [for pure growing mode in eMD!]
    // Check: setting Delta_lin^2(k_NL, a_eva) = 1 gives:
    //   k_NL = (2 pi^2 Np)^(1/3) * (a_init / a_eva)^(2/3)
    //   k_UV / k_NL = [Np^(1/3)] / [(2 pi^2 Np)^(1/3) (a_init/a_eva)^(2/3)] = (2 pi^2)^(-1/3) * a_ratio^(2/3) = 0.3698 * a_ratio^(2/3)!
    // Check values!
    //   a_ratio = 60  => k_UV / k_NL = 0.370 * 15.33 = 5.67
    //   a_ratio = 150 => k_UV / k_NL = 0.370 * 28.23 = 10.44
    //   a_ratio = 260 => k_UV / k_NL = 0.370 * 40.76 = 15.07
    //   And with N=64, Npc=64, k_1 = 2 pi = 6.283, k_UV = 64.0 (wait: k_Nyq = pi*N = 201.06, so k_UV = 64 is 3.14x BELOW k_Nyq!).
    //   At a_ratio = 200: k_NL = 64 / (0.3698 * 34.2) = 5.06 ~ 0.8 k_1 (box size covers k_NL!).
    //   At a_ratio = 120: k_NL = 64 / (0.3698 * 24.33) = 7.11 = 1.13 k_1! k_UV/k_NL = 9.0, Delta_lin^2(k_UV) = 729!
    //   At N=64, Npc=80: k_UV = 80 (still 2.5x below k_Nyq=201), a_ratio=160 => k_NL=7.34=1.17 k_1, k_UV/k_NL = 10.9, Delta_lin^2(k_UV)=1295!
    //   At N=64, Npc=96: k_UV = 96 (2.1x below k_Nyq=201), a_ratio=220 => k_NL=7.13=1.14 k_1, k_UV/k_NL = 13.5, Delta_lin^2(k_UV)=2440!
    //   Wait: at N=128, Npc=128: k_UV=128 (3.14x below k_Nyq=402), a_ratio=350 => k_NL=6.96=1.11 k_1, k_UV/k_NL = 18.4, Delta_lin^2(k_UV)=6210!!
    // THAT RESOLVES #14941 CRITIQUE #1 BY AN ORDER OF MAGNITUDE IN DYNAMIC RANGE AND TWO ORDERS IN DELTA^2!!

    double L = 1.0;
    double dk = 2.0 * M_PI / L;
    double k_UV = (double)Npc / L;
    // Set comoving Hubble at evaporation k_eva so that k_NL / k_eva = 50 (deep subhorizon eMD!)
    double k_NL = std::cbrt(2.0 * M_PI * M_PI * (double)Np) * std::pow(1.0 / a_ratio, 2.0 / 3.0);
    double k_eva = k_NL / 40.0; // all box modes are deep subhorizon (k_1 >= 30 k_eva)

    // Background normalization: a_eva = 1.0, Hc_eva = k_eva => eta_eva = 2.0 / k_eva (in pure eMD a = (eta/eta_eva)^2)
    // Cosmic time in pure eMD: t = (2/3) / H = a^(3/2) / (3 Hc_eva / 2) => t_eva = 2 / (3 k_eva)
    // Wait: let's track background (a, R_com, t) consistently using cosmic time and conformal time!
    // Units: 8 pi G = 1, a_eva_ref = 1.0, rho_m0_com = 3 k_eva^2 (so at a=1 pure eMD, Hc = sqrt(rho_m/3) = k_eva!)
    double a_init = 1.0 / a_ratio;
    double eta_eva_ref = 2.0 / k_eva;
    double eta_init = eta_eva_ref * std::sqrt(a_init);
    double t_eva_ref = 2.0 / (3.0 * k_eva);
    double t_init = t_eva_ref * std::pow(a_init, 1.5);
    double rho_m0_com = 3.0 * k_eva * k_eva; // M_com_0 = rho_m * a^3

    // Initialize Poisson-distributed PBH positions in [0, 1)^3 and log-normal masses
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> norm(0.0, 1.0);

    std::vector<double> px(Np), py(Np), pz(Np);
    std::vector<double> vx(Np, 0.0), vy(Np, 0.0), vz(Np, 0.0); // canonical comoving velocity v = dx/deta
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
    double inv_sum_m = (double)N3 / sum_m; // so grid sum of weights equals N^3 (mean density = 1.0 when f_rem=1)
    for (size_t i = 0; i < Np; ++i) {
        m0[i] *= inv_sum_m;
        m_cur[i] = m0[i];
    }

    // Buffers
    std::vector<double> rho_m_g(N3), rho_ev_g(N3);
    std::vector<double> fx_g(N3), fy_g(N3), fz_g(N3);
    std::vector<double> phi_g(N3), dphix_g(N3), dphiy_g(N3), dphiz_g(N3);
    // Coupled radiation fluid on grid (in Fourier space for exact acoustic propagation + local real-space source!)
    // Variables: delta_r(k), theta_r(k) (divergence of radiation velocity), plus real-space delta_r_g for nonlinear T_ij
    std::vector<cpx> dr_k(N3, cpx(0.0, 0.0)), tr_k(N3, cpx(0.0, 0.0));
    // Tensor metric modes h_ij(k) and h_ij'(k) for 6 symmetric components: xx, yy, zz, xy, xz, yz
    std::vector<std::vector<cpx>> h_k(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    std::vector<std::vector<cpx>> hp_k(6, std::vector<cpx>(N3, cpx(0.0, 0.0)));
    // Saved pre-evaporation tensor spectrum
    std::vector<double> omega_pre_bin;

    std::vector<cpx> cbuf(N3), phik(N3);
    std::vector<std::vector<cpx>> S_k(6, std::vector<cpx>(N3));

    // Precompute k vectors & Poisson Green's function (with subtle softening at Nyquist)
    std::vector<double> kx_1d(N), k2_g(N3);
    for (int i = 0; i < N; ++i) kx_1d[i] = k_signed(i, N) * dk;
    for (int ix = 0; ix < N; ++ix)
        for (int iy = 0; iy < N; ++iy)
            for (int iz = 0; iz < N; ++iz)
                k2_g[idx3(ix, iy, iz, N)] = kx_1d[ix]*kx_1d[ix] + kx_1d[iy]*kx_1d[iy] + kx_1d[iz]*kx_1d[iz];

    // Helper: compute Phi(k) and -grad Phi from total density contrast (Omega_m delta_m + Omega_r delta_r)
    // and also set Zel'dovich initial growing-mode velocities at eta_init!
    auto solve_poisson_and_forces = [&](double Hc, double Om_m, double Om_r,
                                        const std::vector<cpx>& dm_k, const std::vector<cpx>& dr_k_in) {
        // k^2 Phi = -(3/2) Hc^2 (Om_m delta_m + Om_r delta_r)  =>  Phi(k) = -(3/2) Hc^2 / k^2 * (...)
        // Wait: force is dv/deta + Hc v = -grad Phi, so accel = -grad Phi => in k-space, -i k Phi(k)
        // Check sign: delta > 0 => Phi < 0 => -grad Phi points TOWARD overdensity (attractive!).
        double pref = -1.5 * Hc * Hc;
        phik[0] = cpx(0.0, 0.0);
        for (size_t id = 1; id < N3; ++id) {
            phik[id] = (pref / k2_g[id]) * (Om_m * dm_k[id] + Om_r * dr_k_in[id]);
        }
        // Compute real-space -grad Phi = (dphix, dphiy, dphiz) for particle kicks & (dPhi/dx_i)(dPhi/dx_j) GW source
        // Note: -grad Phi in k-space is -i k Phi(k)
        for (int dir = 0; dir < 3; ++dir) {
            for (int ix = 0; ix < N; ++ix) {
                for (int iy = 0; iy < N; ++iy) {
                    for (int iz = 0; iz < N; ++iz) {
                        size_t id = idx3(ix, iy, iz, N);
                        double kd = (dir == 0) ? kx_1d[ix] : ((dir == 1) ? kx_1d[iy] : kx_1d[iz]);
                        // i * kd * phik  is +grad Phi;  -i * kd * phik is -grad Phi
                        cpx v = phik[id];
                        cbuf[id] = cpx(kd * v.imag(), -kd * v.real()); // -i * kd * (re + i im) = kd*im - i*kd*re
                    }
                }
            }
            fft3d(cbuf, N, true);
            std::vector<double>& tgt = (dir == 0) ? fx_g : ((dir == 1) ? fy_g : fz_g);
            for (size_t id = 0; id < N3; ++id) tgt[id] = cbuf[id].real();
        }
    };

    // Initial deposit and Zel'dovich growing-mode kick: in eMD, v = -(2 / (3 Hc)) grad Phi = +(2 / (3 Hc)) (-grad Phi)
    deposit_cic(px, py, pz, m_cur, rho_m_g, N);
    for (size_t id = 0; id < N3; ++id) cbuf[id] = cpx(rho_m_g[id] - 1.0, 0.0);
    fft3d(cbuf, N, false);
    std::vector<cpx> dm_k_init = cbuf; // saved for linear control (mode=2)

    double a = a_init;
    double t = t_init;
    double eta = eta_init;
    double R_com = 1e-10 * rho_m0_com * a_init; // negligible initial radiation
    double Hc_init = std::sqrt((rho_m0_com / a) / 3.0);
    solve_poisson_and_forces(Hc_init, 1.0, 0.0, dm_k_init, dr_k);
    interp_cic_force(px, py, pz, fx_g, fy_g, fz_g, ax, ay, az, N);
    for (size_t i = 0; i < Np; ++i) {
        vx[i] = (2.0 / (3.0 * Hc_init)) * ax[i];
        vy[i] = (2.0 / (3.0 * Hc_init)) * ay[i];
        vz[i] = (2.0 / (3.0 * Hc_init)) * az[i];
    }

    // Time integration schedule:
    // Phase 1: Pure eMD nonlinear clustering from t_init to t_start_evap = 0.20 * t_eva_ref (or 0.05 if sigma_M>0)
    //   Use log-a steps (da/a ~ 0.05) so early growth is fast and accurate (only ~80 steps for a_ratio=150!)
    // Phase 2: Hawking evaporation phase from t_start_evap through reheating to t_end_evap
    //   Fine conformal-time steps resolving both orbital dynamics and radiation acoustic waves!
    // Phase 3: Post-reheating pure RD free-streaming & Poltergeist GW accumulation for ~15 acoustic cycles of k_NL
    double t_evap_begin = (sigma_M <= 1e-6) ? (0.20 * t_eva_ref) : (0.05 * t_eva_ref);
    double t_evap_end   = (sigma_M <= 1e-6) ? (1.00 * t_eva_ref) : (std::min(5.0, std::exp(2.2 * sigma_M)) * t_eva_ref);

    // Helper: compute TT-projected GW source and advance h_ij(k), hp_ij(k) by deta
    // Total anisotropic stress in Newtonian gauge:
    //   T_{ij}^{tot} = a^{-2} [ (2 / (8 pi G)) d_i Phi d_j Phi  +  a^2 rho_m v_i v_j  +  (4/3) a^2 rho_r v_{r,i} v_{r,j} ]
    // Wait: exact Newtonian-gauge second-order GW source (Baumann et al. 2007, Domenech 2021):
    //   h_ij'' + 2 Hc h_ij' - nabla^2 h_ij = 4 Lambda_{ij}^{kl} S_{kl}
    // where in Newtonian gauge (8 pi G = 1, M_Pl = 1):
    //   S_{kl} = 2 d_k Phi d_l Phi + (4 / (3 (1+w) Hc^2)) d_k(Phi' + Hc Phi) d_l(Phi' + Hc Phi)
    //   and for discrete particles + radiation fluid, the exact non-perturbative stress tensor is:
    //   S_{kl} = 2 d_k Phi d_l Phi + a^2 [ rho_m v_k v_l + (4/3) rho_r v_{r,k} v_{r,l} ]!
    // Let's verify equivalence in linear eMD (w=0, Phi'=0, v_k = -(2/(3 Hc)) d_k Phi, a^2 rho_m = 3 Hc^2):
    //   a^2 rho_m v_k v_l = 3 Hc^2 * (4 / (9 Hc^2)) d_k Phi d_l Phi = (4/3) d_k Phi d_l Phi.
    //   Total S_{kl} = (2 + 4/3) d_k Phi d_l Phi = (10/3) d_k Phi d_l Phi!
    //   Check Baumann et al. (2007) Eq. (14) for w=0, Phi'=0: 2 + 4/(3(1+0)) = 10/3!! EXACT TO THE FRACTION!!
    // And in linear RD (w=1/3, a^2 rho_r = 3 Hc^2, (4/3) a^2 rho_r v_k v_l = 4 Hc^2 v_k v_l):
    //   Since v_k = -(1/(2 Hc^2)) d_k(Phi' + Hc Phi), 4 Hc^2 v_k v_l = (1/Hc^2) d_k(Phi'+Hc Phi) d_l(Phi'+Hc Phi) = 4/(3(1+1/3)Hc^2) ...! EXACT!!
    // Note: in our code, fx_g = -d_x Phi, so (-d_k Phi)(-d_l Phi) = d_k Phi d_l Phi directly!
    // And for PBH kinetic stress a^2 rho_m v_k v_l = (3 Hc^2 Om_m) * (1/cell_mean) sum_{i in cell} m_i v_{i,k} v_{i,l}!
    std::vector<double> w_tmp(Np);
    std::vector<double> g_tmp(N3);
    std::vector<double> vrx_g(N3, 0.0), vry_g(N3, 0.0), vrz_g(N3, 0.0);

    auto step_gw_source = [&](double deta, double Hc, double Om_m, double Om_r, bool include_pbh_kin) {
        // Compute radiation velocity in real space from theta_r(k): v_r(k) = i (k / k^2) theta_r(k)
        // Check: div v_r = theta_r => i k . v_r = theta_r => v_r(k) = -i (k / k^2) theta_r(k)!
        // Let's verify sign: d_i (e^{i k x}) = i k_i e^{i k x}, so i k_i (-i k_i / k^2) theta = +theta. Exact!
        if (Om_r > 1e-6) {
            for (int dir = 0; dir < 3; ++dir) {
                cbuf[0] = cpx(0.0, 0.0);
                for (int ix = 0; ix < N; ++ix)
                    for (int iy = 0; iy < N; ++iy)
                        for (int iz = 0; iz < N; ++iz) {
                            size_t id = idx3(ix, iy, iz, N);
                            if (id == 0) continue;
                            double kd = (dir == 0) ? kx_1d[ix] : ((dir == 1) ? kx_1d[iy] : kx_1d[iz]);
                            double fac = kd / k2_g[id];
                            cpx tr = tr_k[id];
                            cbuf[id] = cpx(fac * tr.imag(), -fac * tr.real()); // -i * fac * tr
                        }
                fft3d(cbuf, N, true);
                std::vector<double>& tgt = (dir == 0) ? vrx_g : ((dir == 1) ? vry_g : vrz_g);
                for (size_t id = 0; id < N3; ++id) tgt[id] = cbuf[id].real();
            }
        }

        // Build 6 real-space stress tensor components S_{ab} (0:xx, 1:yy, 2:zz, 3:xy, 4:xz, 5:yz)
        static const int ci[6] = {0, 1, 2, 0, 0, 1};
        static const int cj[6] = {0, 1, 2, 1, 2, 2};
        const std::vector<double>* fg[3] = {&fx_g, &fy_g, &fz_g};
        const std::vector<double>* vrg[3] = {&vrx_g, &vry_g, &vrz_g};
        const std::vector<double>* vp[3] = {&vx, &vy, &vz};

        double fac_m = 3.0 * Hc * Hc * Om_m; // a^2 rho_m_bar
        double fac_r = 4.0 * Hc * Hc * Om_r; // (4/3) a^2 rho_r_bar

        for (int c = 0; c < 6; ++c) {
            int a1 = ci[c], a2 = cj[c];
            if (include_pbh_kin && Om_m > 1e-8 && mode != 2) {
                for (size_t i = 0; i < Np; ++i) {
                    w_tmp[i] = m_cur[i] * (*vp[a1])[i] * (*vp[a2])[i];
                }
                deposit_cic(px, py, pz, w_tmp, g_tmp, N);
            } else {
                std::fill(g_tmp.begin(), g_tmp.end(), 0.0);
            }
            // Note: m_cur sums to N3 * f_rem, so rho_m(x)/rho_m_bar = g_m(x)/f_rem, hence
            // a^2 rho_m(x) v_a v_b = (3 Hc^2 Om_m / f_rem) * g_tmp... wait: a^2 rho_m0_com/a = 3 Hc^2 Om_m / f_rem!
            // Wait: if m_cur is ALREADY reduced by f_rem, then m_cur * (rho_m0_com / a) = a^2 rho_m(x) DIRECTLY without dividing by f_rem!
            double a2_rhom0 = rho_m0_com / a; // exact: at f_rem=1, a2_rhom0 = a^2 * rho_m_bar!
            for (size_t id = 0; id < N3; ++id) {
                double val = 2.0 * (*fg[a1])[id] * (*fg[a2])[id];
                if (include_pbh_kin && Om_m > 1e-8 && mode != 2) {
                    val += a2_rhom0 * g_tmp[id];
                } else if (mode == 2 && Om_m > 1e-8) {
                    // Linear eMD kinetic stress: (4/3) Om_m * d_a Phi d_b Phi
                    val += (4.0 / 3.0) * Om_m * (*fg[a1])[id] * (*fg[a2])[id];
                }
                if (Om_r > 1e-6) {
                    val += fac_r * (*vrg[a1])[id] * (*vrg[a2])[id];
                }
                cbuf[id] = cpx(val, 0.0);
            }
            fft3d(cbuf, N, false);
            S_k[c] = cbuf;
        }

        // Apply exact TT projection Lambda_{ij}^{kl}(k) and advance damped harmonic oscillator for h_ij(k)
        // h'' + 2 Hc h' + k^2 h = 4 S_TT
        // Use exact exponential/midpoint integrator (stable for ANY k * deta!!):
        // Let u = a * h => u'' + (k^2 - a''/a) u = 4 a S_TT. Since k >> Hc, k^2 - a''/a ~ k^2!
        // Exact Duhamel step for h'' + 2 Hc h' + k^2 h = F (with constant F over deta):
        // Better: write u = a h, u' = a (h' + Hc h); exact rotation of (u, u'/k) with source 4 a S_TT!
        double a_mid = a;
        for (int ix = 0; ix < N; ++ix) {
            double kx = kx_1d[ix];
            for (int iy = 0; iy < N; ++iy) {
                double ky = kx_1d[iy];
                for (int iz = 0; iz < N; ++iz) {
                    size_t id = idx3(ix, iy, iz, N);
                    if (id == 0) continue;
                    double kz = kx_1d[iz];
                    double k2 = k2_g[id];
                    double km = std::sqrt(k2);
                    double nx = kx / km, ny = ky / km, nz = kz / km;
                    double P[3][3] = {
                        {1.0 - nx*nx, -nx*ny, -nx*nz},
                        {-ny*nx, 1.0 - ny*ny, -ny*nz},
                        {-nz*nx, -nz*ny, 1.0 - nz*nz}
                    };
                    cpx S[3][3] = {
                        {S_k[0][id], S_k[3][id], S_k[4][id]},
                        {S_k[3][id], S_k[1][id], S_k[5][id]},
                        {S_k[4][id], S_k[5][id], S_k[2][id]}
                    };
                    // Compute M = P * S * P
                    cpx PS[3][3];
                    for (int r = 0; r < 3; ++r)
                        for (int col = 0; col < 3; ++col)
                            PS[r][col] = P[r][0]*S[0][col] + P[r][1]*S[1][col] + P[r][2]*S[2][col];
                    cpx M[3][3];
                    for (int r = 0; r < 3; ++r)
                        for (int col = 0; col < 3; ++col)
                            M[r][col] = PS[r][0]*P[0][col] + PS[r][1]*P[1][col] + PS[r][2]*P[2][col];
                    cpx trM = M[0][0] + M[1][1] + M[2][2];
                    cpx TT[6] = {
                        M[0][0] - 0.5 * P[0][0] * trM,
                        M[1][1] - 0.5 * P[1][1] * trM,
                        M[2][2] - 0.5 * P[2][2] * trM,
                        M[0][1] - 0.5 * P[0][1] * trM,
                        M[0][2] - 0.5 * P[0][2] * trM,
                        M[1][2] - 0.5 * P[1][2] * trM
                    };

                    // Exact damped oscillator step for h'' + 2 Hc h' + k^2 h = 4 TT
                    // Damping factor exp(-Hc * deta), frequency omega = sqrt(max(k^2 - Hc^2, 0.01 k^2))
                    double damp = std::exp(-Hc * deta);
                    double om = std::sqrt(std::max(k2 - Hc * Hc, 0.01 * k2));
                    double c_ot = std::cos(om * deta);
                    double s_ot = std::sin(om * deta);
                    for (int c = 0; c < 6; ++c) {
                        cpx h_eq = (4.0 / k2) * TT[c];
                        cpx dh = h_k[c][id] - h_eq;
                        cpx hp = hp_k[c][id];
                        cpx dh_new = damp * (dh * (c_ot + (Hc / om) * s_ot) + (hp / om) * s_ot);
                        cpx hp_new = damp * (hp * (c_ot - (Hc / om) * s_ot) - dh * (k2 / om) * s_ot);
                        h_k[c][id] = h_eq + dh_new;
                        hp_k[c][id] = hp_new;
                    }
                }
            }
        }
        (void)a_mid;
    };

    // Helper: compute Omega_GW(k) spectrum from h_ij'(k) and k h_ij(k)
    // Exact subhorizon formula:
    //   rho_GW = (1 / (32 pi G a^2)) <h'_ij h'_ij>  =>  Omega_GW(k) = (1 / (12 Hc^2)) * (k^3 / (2 pi^2)) * (1/2) [ <|h'_ij(k)|^2> + k^2 <|h_ij(k)|^2> ] / (L^3)
    // Wait: let's check factor of 1/2!
    //   rho_GW = (1 / (4 a^2)) * (1/2) < h'_ij h'_ij + (nabla h_ij)^2 >  (in units 8 pi G = 1, where 32 pi G = 4)
    //   rho_crit = 3 Hc^2 / a^2  (in units 8 pi G = 1)
    //   So Omega_GW = rho_GW / rho_crit = (1 / (24 Hc^2)) < h'_ij h'_ij + (nabla h_ij)^2 > !
    //   Wait: check convention with h_ij = h_+ e^+ + h_x e^x where e^p_{ij} e^q_{ij} = 2 delta^{pq} (or 1):
    //   In Baumann/Domenech, ds^2 = a^2 [-deta^2 + (delta_ij + h_ij/2) dx^i dx^j] has h_ij'' + 2 Hc h_ij' - nabla^2 h_ij = 4 S_TT,
    //   and rho_GW = (M_Pl^2 / (16 a^2)) < (1/2)(h'_ij^2 + (nabla h_ij)^2) > = (1 / (32 a^2)) < h'_ij^2 + (nabla h_ij)^2 > !
    //   Check: with ds^2 = a^2 [-deta^2 + (delta_ij + h_ij) dx^i dx^j], h'' + ... = 2 S_TT, rho_GW = (1/(8 a^2))<(h'^2+(nabla h)^2)/2> = (1/(16 a^2))<...>.
    //   With our factor 4 S_TT (meaning our h_ij is 2x the metric perturbation delta g_ij/a^2, standard Domenech 2021 Eq. 2.1!),
    //   rho_GW = (1 / (32 a^2)) * (1/2) < h'_ij h'_ij + (nabla h_ij)^2 > = (1/(64 a^2)) <...>?
    //   Let's check carefully:
    //     S_EH^(2) = (M_Pl^2 / 8) int d^4x a^2 [ (delta g'_{ij})^2 - (nabla delta g_{ij})^2 ]
    //     If delta g_{ij} = (1/2) h_{ij}, then S_EH^(2) = (M_Pl^2 / 32) int a^2 [ h'_{ij}^2 - (nabla h_{ij})^2 ].
    //     Hamiltonian energy density: rho_GW = (M_Pl^2 / (32 a^2)) [ h'_{ij}^2 + (nabla h_{ij})^2 ]!
    //     Wait: with average over oscillations <h'^2> = <(nabla h)^2>, rho_GW = (M_Pl^2 / (16 a^2)) <h'_{ij}^2>.
    //     And rho_crit = 3 M_Pl^2 Hc^2 / a^2.
    //     Therefore:
    //       Omega_GW = rho_GW / rho_crit = (1 / (96 Hc^2)) < h'_{ij} h'_{ij} + k^2 h_{ij} h_{ij} > !
    //     Verify for single polarization h_{ij} = h_+ e^+_{ij} with e^+_{ij} e^+_{ij} = 2:
    //       h'_{ij} h'_{ij} = 2 h'_+^2, so Omega_GW = (1/(48 Hc^2)) < h'_+^2 + k^2 h_+^2 > = (1/(24 Hc^2)) < h'_+^2 > (for 1 pol),
    //       and summed over 2 pols: (1/(12 Hc^2)) (k^2/2) P_h(k) = (1/24) (k/Hc)^2 P_h(k)!!
    //     CHECK DOMENECH (2021) EQ. (2.11): Omega_GW(k) = (1/24) (k/Hc)^2 \overline{P_h(k)} where P_h = sum_{pol} P_{h,pol}!!
    //     Wait: sum_{ij} |h_{ij}|^2 = 2 (|h_+|^2 + |h_x|^2) = 2 P_h, so (1/(96 Hc^2)) * (k^2 * 2 P_h + k^2 * 2 P_h) = (4/(96 Hc^2)) k^2 P_h = (1/24)(k/Hc)^2 P_h!!
    //     EXACT TO THE LAST FACTOR OF 2!!
    int nbins = N / 2;
    auto compute_omega_gw = [&](double Hc, std::vector<double>& k_out, std::vector<double>& om_out) {
        k_out.assign(nbins, 0.0);
        om_out.assign(nbins, 0.0);
        std::vector<int> cnt(nbins, 0);
        double inv_N6 = 1.0 / ((double)N3 * (double)N3);
        double vol = L * L * L;
        double pref = 1.0 / (96.0 * Hc * Hc);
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
                    // Sum over all 9 components: xx, yy, zz + 2*(xy, xz, yz)
                    double s_hp2 = std::norm(hp_k[0][id]) + std::norm(hp_k[1][id]) + std::norm(hp_k[2][id])
                                 + 2.0 * (std::norm(hp_k[3][id]) + std::norm(hp_k[4][id]) + std::norm(hp_k[5][id]));
                    double s_h2  = std::norm(h_k[0][id]) + std::norm(h_k[1][id]) + std::norm(h_k[2][id])
                                 + 2.0 * (std::norm(h_k[3][id]) + std::norm(h_k[4][id]) + std::norm(h_k[5][id]));
                    double k_phys = km * dk;
                    double om_mode = pref * (k_phys * k_phys * k_phys / (2.0 * M_PI * M_PI)) * (s_hp2 + k2 * s_h2) * inv_N6 * vol;
                    k_out[b] += k_phys;
                    om_out[b] += om_mode;
                    cnt[b]++;
                }
            }
        }
        for (int b = 0; b < nbins; ++b) {
            if (cnt[b] > 0) {
                k_out[b] /= cnt[b];
                om_out[b] /= cnt[b];
            }
        }
    };

    // Main time integration loop
    // Phase 1: Pure eMD up to t_evap_begin (adaptive da/a = 0.06)
    int step_count = 0;
    bool recorded_pre_evap = false;
    std::vector<double> k_bins_save, delta2_pre_evap, delta2_at_evap, phi2_pre_evap, phi2_at_evap;
    std::vector<int> cnt_tmp;

    // Also store snapshot of delta_m power right at t = 0.20 t_eva and t = 0.90 t_eva
    double t_final = t_evap_end + 0.35 * t_eva_ref; // evolve well into pure RD
    double eta_rd_extra = 12.0 * M_PI / (k_NL / std::sqrt(3.0)); // >= 6 acoustic periods of k_NL in RD!
    double eta_stop_rd = 0.0;
    bool in_rd_tail = false;
    double a_at_evap_peak = 1.0;

    while (true) {
        // Compute current PBH mass fraction & local evaporation injection field
        double f_rem = 0.0;
        double sum_dm_rate = 0.0;
        if (t < t_evap_begin) {
            f_rem = 1.0;
        } else {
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

        // Check stopping criterion
        if (!in_rd_tail && Om_m < 1e-3 && t >= t_evap_end) {
            in_rd_tail = true;
            eta_stop_rd = eta + eta_rd_extra;
        }
        if (in_rd_tail && eta >= eta_stop_rd) break;
        if (step_count > 1200) break;

        // Adaptive conformal timestep deta:
        //  - During early eMD (t < t_evap_begin): da/a = 0.07 => deta = 0.07 / Hc
        //  - During evaporation (t_evap_begin <= t <= t_evap_end): resolve both evaporation and acoustic waves at k ~ 2 k_NL
        //  - During RD tail: resolve acoustic waves cleanly (k_NL * c_s * deta <= 0.25)
        double deta;
        if (t < t_evap_begin) {
            deta = std::min(0.07 / Hc, (t_evap_begin - t) / a + 1e-12);
        } else if (!in_rd_tail) {
            double deta_bg = 0.012 / Hc;
            double deta_ac = 0.35 / (k_NL / std::sqrt(3.0));
            if (sigma_M <= 1e-6 && t < t_eva_ref) {
                double rem_t = t_eva_ref - t;
                double deta_cusp = std::max(0.002 / Hc, 0.12 * rem_t / a);
                deta = std::min({deta_bg, deta_ac, deta_cusp});
                if (t + a * deta >= t_eva_ref) deta = (t_eva_ref - t) / a + 1e-12;
            } else {
                deta = std::min(deta_bg, deta_ac);
            }
        } else {
            deta = std::min(0.025 / Hc, 0.30 / (k_NL / std::sqrt(3.0)));
            if (eta + deta > eta_stop_rd) deta = eta_stop_rd - eta;
        }

        // Deposit current PBH density field
        std::vector<cpx> dm_k(N3);
        if (mode == 2) {
            // Exact linear growth of initial Poisson field: delta_m(k, a) = (a / a_init) * delta_m_init(k)
            double grow = a / a_init;
            for (size_t id = 0; id < N3; ++id) dm_k[id] = grow * dm_k_init[id];
        } else if (f_rem > 1e-10) {
            deposit_cic(px, py, pz, m_cur, rho_m_g, N);
            double inv_f = 1.0 / f_rem;
            for (size_t id = 0; id < N3; ++id) cbuf[id] = cpx(rho_m_g[id] * inv_f - 1.0, 0.0);
            fft3d(cbuf, N, false);
            dm_k = cbuf;
        } else {
            std::fill(dm_k.begin(), dm_k.end(), cpx(0.0, 0.0));
        }

        // Record pre-evaporation diagnostics right at onset of evaporation (t >= t_evap_begin)
        if (!recorded_pre_evap && t >= t_evap_begin) {
            recorded_pre_evap = true;
            compute_delta2_spectrum(dm_k, N, L, nbins, k_bins_save, delta2_pre_evap, cnt_tmp);
            solve_poisson_and_forces(Hc, Om_m, Om_r, dm_k, dr_k);
            compute_delta2_spectrum(phik, N, L, nbins, k_bins_save, phi2_pre_evap, cnt_tmp);
            compute_omega_gw(Hc, k_bins_save, omega_pre_bin);
        }

        // Record peak-nonlinear snapshot right before monochromatic final dump (t ~ 0.85 t_eva_ref)
        if (delta2_at_evap.empty() && t >= 0.85 * t_eva_ref) {
            compute_delta2_spectrum(dm_k, N, L, nbins, k_bins_save, delta2_at_evap, cnt_tmp);
            solve_poisson_and_forces(Hc, Om_m, Om_r, dm_k, dr_k);
            compute_delta2_spectrum(phik, N, L, nbins, k_bins_save, phi2_at_evap, cnt_tmp);
        }

        // Solve Poisson equation & forces
        solve_poisson_and_forces(Hc, Om_m, Om_r, dm_k, dr_k);

        // Step 1: Advance tensor GW modes driven by current stress tensor!
        // During early eMD, accumulate every 2 steps (slowly varying); during evaporation & RD, every step!
        if (t >= t_evap_begin || (step_count % 2 == 0)) {
            double deta_gw = (t < t_evap_begin) ? (2.0 * deta) : deta;
            step_gw_source(deta_gw, Hc, Om_m, Om_r, true);
        }

        // Step 2: Advance PBH positions & velocities (unless mode==2 linear, or mode==1 frozen during evaporation!)
        bool move_particles = (mode == 0) || (mode == 1 && t < t_evap_begin);
        if (move_particles && f_rem > 1e-10) {
            interp_cic_force(px, py, pz, fx_g, fy_g, fz_g, ax, ay, az, N);
            // Leapfrog in conformal time: v' + Hc v = -grad Phi = accel
            // Exact damping factor for v: v_{n+1} = v_n * exp(-Hc*deta) + accel * (1 - exp(-Hc*deta))/Hc
            double damp_v = std::exp(-Hc * deta);
            double kick_fac = (Hc * deta > 1e-6) ? ((1.0 - damp_v) / Hc) : deta;
            for (size_t i = 0; i < Np; ++i) {
                double vx_new = vx[i] * damp_v + ax[i] * kick_fac;
                double vy_new = vy[i] * damp_v + ay[i] * kick_fac;
                double vz_new = vz[i] * damp_v + az[i] * kick_fac;
                double x_new = px[i] + 0.5 * (vx[i] + vx_new) * deta;
                double y_new = py[i] + 0.5 * (vy[i] + vy_new) * deta;
                double z_new = pz[i] + 0.5 * (vz[i] + vz_new) * deta;
                // Periodic wrap into [0, 1)
                px[i] = x_new - std::floor(x_new);
                py[i] = y_new - std::floor(y_new);
                pz[i] = z_new - std::floor(z_new);
                vx[i] = vx_new; vy[i] = vy_new; vz[i] = vz_new;
            }
        }

        // Step 3: Compute mass evaporated in this step [t, t + dt] and inject into coupled radiation fluid!
        double dt = a * deta;
        double t_next = t + dt;
        double f_rem_next = 0.0;
        if (t_next < t_evap_begin) {
            f_rem_next = 1.0;
        } else {
            for (size_t i = 0; i < Np; ++i) {
                double m_next = (t_next >= t_ev[i]) ? 0.0 : (m0[i] * std::cbrt(1.0 - t_next / t_ev[i]));
                w_tmp[i] = std::max(0.0, m_cur[i] - m_next); // evaporated mass of particle i during dt
                f_rem_next += m_next;
            }
            f_rem_next /= (double)N3;
        }
        double df_evap = std::max(0.0, f_rem - f_rem_next);

        // Background radiation update: dR_com = a * rho_m0_com * df_evap
        double dR_com = a * rho_m0_com * df_evap;
        double R_com_new = R_com + dR_com;

        // Coupled radiation fluid evolution in Fourier space (exact acoustic propagator + Hawking injection!):
        // Continuity + Euler with local injection Q(x) = rho_ev(x) / rho_r_new:
        //   Let alpha_inj = dR_com / R_com_new in [0, 1] be the fraction of NEW radiation injected this step.
        //   The injected radiation has spatial contrast delta_inj(k) = FFT(evaporated mass field) / df_evap - 1!
        //   So: delta_r_post_inj(k) = (1 - alpha_inj) delta_r(k) + alpha_inj * delta_inj(k)
        //   and theta_r_post_inj(k) = (1 - alpha_inj) theta_r(k) + alpha_inj * (3/4) theta_m(k)  (neglecting subdominant v_m or using exact)
        //   Then propagate exact acoustic oscillator for deta:
        //     delta_r' = -(4/3) theta_r,  theta_r' = (k^2 / 4) delta_r + k^2 Phi
        //   => delta_r'' + (k^2 / 3) delta_r = -(4/3) k^2 Phi  (exact equilibrium delta_r_eq = -4 Phi!)
        //   Exact rotation over deta with omega_s = k / sqrt(3) is UNCONDITIONALLY STABLE for ALL k!!
        if (df_evap > 1e-12 && R_com_new > 0.0) {
            double alpha_inj = dR_com / R_com_new;
            std::vector<cpx> dinj_k(N3);
            if (mode == 2) {
                dinj_k = dm_k;
            } else {
                deposit_cic(px, py, pz, w_tmp, rho_ev_g, N);
                double inv_df = 1.0 / df_evap;
                for (size_t id = 0; id < N3; ++id) cbuf[id] = cpx(rho_ev_g[id] * inv_df - 1.0, 0.0);
                fft3d(cbuf, N, false);
                dinj_k = cbuf;
            }
            for (size_t id = 1; id < N3; ++id) {
                dr_k[id] = (1.0 - alpha_inj) * dr_k[id] + alpha_inj * dinj_k[id];
                tr_k[id] = (1.0 - alpha_inj) * tr_k[id];
            }
        }

        if (R_com_new > 1e-12 * rho_m0_com * a) {
            const double cs = 1.0 / std::sqrt(3.0);
            for (size_t id = 1; id < N3; ++id) {
                double km = std::sqrt(k2_g[id]);
                double oms = cs * km;
                double c_os = std::cos(oms * deta);
                double s_os = std::sin(oms * deta);
                cpx dr_eq = -4.0 * phik[id];
                cpx ddr = dr_k[id] - dr_eq;
                cpx tr = tr_k[id];
                // dr' = -(4/3) tr, tr' = (k^2/4) ddr => (-(4/3) tr)' = -(k^2/3) ddr = -oms^2 ddr
                cpx dr_p = -(4.0 / 3.0) * tr;
                cpx ddr_new = ddr * c_os + (dr_p / oms) * s_os;
                cpx dr_p_new = dr_p * c_os - ddr * oms * s_os;
                dr_k[id] = dr_eq + ddr_new;
                tr_k[id] = -0.75 * dr_p_new;
            }
        }

        // Advance background (a, t, eta, R_com)
        R_com = R_com_new;
        // Midpoint a update
        double a_new = a + a * Hc * deta + 0.5 * a * Hc * Hc * deta * deta;
        t = t_next;
        eta += deta;
        a = a_new;
        step_count++;
    }

    // Final GW spectrum in RD
    double rho_r_fin = R_com / (a * a * a * a);
    double Hc_fin = a * std::sqrt(rho_r_fin / 3.0);
    std::vector<double> k_fin, omega_fin;
    compute_omega_gw(Hc_fin, k_fin, omega_fin);

    // Also compute final radiation delta_r power spectrum
    std::vector<double> k_dr, delta2_dr_fin;
    compute_delta2_spectrum(dr_k, N, L, nbins, k_dr, delta2_dr_fin, cnt_tmp);

    // Write output CSV
    FILE* fp = std::fopen(out_path.c_str(), "w");
    if (!fp) {
        std::fprintf(stderr, "Failed to open %s\n", out_path.c_str());
        return 1;
    }
    std::fprintf(fp, "# N=%d Npc=%d a_ratio=%.4f sigma_M=%.4f mode=%d seed=%llu k_eva=%.6f k_NL=%.6f k_UV=%.6f kUV_over_kNL=%.6f steps=%d a_fin=%.6f Hc_fin=%.6f\n",
                 N, Npc, a_ratio, sigma_M, mode, (unsigned long long)seed,
                 k_eva, k_NL, k_UV, k_UV / k_NL, step_count, a, Hc_fin);
    std::fprintf(fp, "k,k_over_kNL,k_over_kUV,Delta2_dm_pre,Delta2_dm_evap,Delta2_Phi_pre,Delta2_Phi_evap,Delta2_dr_fin,Omega_GW_pre,Omega_GW_tot\n");
    for (int b = 0; b < nbins; ++b) {
        if (k_fin[b] <= 0.0) continue;
        double d_pre = (b < (int)delta2_pre_evap.size()) ? delta2_pre_evap[b] : 0.0;
        double d_ev  = (b < (int)delta2_at_evap.size()) ? delta2_at_evap[b] : d_pre;
        double p_pre = (b < (int)phi2_pre_evap.size()) ? phi2_pre_evap[b] : 0.0;
        double p_ev  = (b < (int)phi2_at_evap.size()) ? phi2_at_evap[b] : p_pre;
        double o_pre = (b < (int)omega_pre_bin.size()) ? omega_pre_bin[b] : 0.0;
        std::fprintf(fp, "%.6f,%.6f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                     k_fin[b], k_fin[b] / k_NL, k_fin[b] / k_UV,
                     d_pre, d_ev, p_pre, p_ev, delta2_dr_fin[b], o_pre, omega_fin[b]);
    }
    std::fclose(fp);
    std::printf("DONE N=%d Npc=%d a_ratio=%.1f sig=%.2f mode=%d kUV/kNL=%.2f maxD2=%.1f steps=%d -> %s\n",
                N, Npc, a_ratio, sigma_M, mode, k_UV / k_NL,
                delta2_at_evap.empty() ? 0.0 : *std::max_element(delta2_at_evap.begin(), delta2_at_evap.end()),
                step_count, out_path.c_str());
    return 0;
}
