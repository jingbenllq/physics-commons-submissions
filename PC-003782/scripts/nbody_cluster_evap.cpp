// Direct 3D N-Body Virialized PBH Cluster Evaporation Solver for PC-003782
// Resolves #14941 Revision-2 Critique: dynamically evolves virialized PBH halos
// (Plummer / Hernquist) under exact Hawking mass loss M_i(t) = M_i0 (1 - t/t_eva,i)^(1/3)
// across adiabaticity A_0 = t_dyn,0 / t_eva in [1e-2, 1e2] and mass spreads sigma_M >= 0.
// Also includes exact 2-body Kepler adiabatic invariant test (M(t)*r(t) = const).
//
// Compile: g++ -O3 -std=c++17 nbody_cluster_evap.cpp -o nbody_cluster_evap -lm

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>
#include <string>

struct Vec3 {
    double x, y, z;
};

struct ClusterState {
    int N;
    std::vector<double> x, y, z;
    std::vector<double> vx, vy, vz;
    std::vector<double> m0;      // initial mass of particle i
    std::vector<double> t_ev;    // evaporation time of particle i (in units of t_eva0)
    std::vector<double> m;       // current mass of particle i
    std::vector<double> ax, ay, az;
    std::vector<double> phi;     // gravitational potential at particle i
};

// Sample exact virialized Plummer sphere (Aarseth, Henon, Wielen 1974)
// G = 1, M_tot = 1, scale radius a_p = 1
// Potential: Phi(r) = -1 / sqrt(r^2 + a_p^2), half-mass radius r_h = a_p / sqrt(2^(2/3) - 1) = 1.304766 a_p
// Total potential energy W = -3 pi / 16 = -0.5890486, Virial radius R_vir = G M^2 / (2 |W|) = 8 / (3 pi) = 0.848826
// Dynamical time t_dyn = sqrt(R_vir^3 / (G M)) = 0.78205, crossing time t_cross = 2 R_vir / sigma_v = 2.212
static void init_plummer(ClusterState& s, int N, double sigma_M, uint64_t seed) {
    s.N = N;
    s.x.resize(N); s.y.resize(N); s.z.resize(N);
    s.vx.resize(N); s.vy.resize(N); s.vz.resize(N);
    s.m0.resize(N); s.t_ev.resize(N); s.m.resize(N);
    s.ax.resize(N); s.ay.resize(N); s.az.resize(N);
    s.phi.resize(N);

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> norm(0.0, 1.0);

    // Draw initial masses from log-normal with mean mass 1/N
    double sum_m = 0.0;
    std::vector<double> m_rel(N, 1.0);
    if (sigma_M > 1e-8) {
        for (int i = 0; i < N; ++i) {
            m_rel[i] = std::exp(sigma_M * norm(rng));
            sum_m += m_rel[i];
        }
    } else {
        sum_m = (double)N;
    }
    for (int i = 0; i < N; ++i) {
        s.m0[i] = m_rel[i] / sum_m;
        // Hawking lifetime t_ev_i = t_eva0 * (M_i / M_0)^3; we normalize t_eva0 = 1 later
        s.t_ev[i] = m_rel[i] * m_rel[i] * m_rel[i];
        s.m[i] = s.m0[i];
    }

    // Positions & velocities from exact Plummer DF
    for (int i = 0; i < N; ++i) {
        double u = std::max(1e-7, std::min(1.0 - 1e-7, uni(rng)));
        double r = 1.0 / std::sqrt(std::pow(u, -2.0 / 3.0) - 1.0);
        // Cap extreme outliers at r = 20 a_p for clean statistics
        while (r > 20.0) {
            u = std::max(1e-7, std::min(1.0 - 1e-7, uni(rng)));
            r = 1.0 / std::sqrt(std::pow(u, -2.0 / 3.0) - 1.0);
        }
        double cth = 2.0 * uni(rng) - 1.0;
        double sth = std::sqrt(std::max(0.0, 1.0 - cth * cth));
        double ph = 2.0 * M_PI * uni(rng);
        s.x[i] = r * sth * std::cos(ph);
        s.y[i] = r * sth * std::sin(ph);
        s.z[i] = r * cth;

        // Rejection sample q = v / v_esc from g(q) = q^2 (1 - q^2)^(7/2), max < 0.1
        double q = 0.0;
        while (true) {
            double xq = uni(rng);
            double yq = 0.1 * uni(rng);
            double gx = xq * xq * std::pow(1.0 - xq * xq, 3.5);
            if (yq <= gx) { q = xq; break; }
        }
        double v_esc = std::sqrt(2.0) * std::pow(1.0 + r * r, -0.25);
        double v = q * v_esc;
        double vcth = 2.0 * uni(rng) - 1.0;
        double vsth = std::sqrt(std::max(0.0, 1.0 - vcth * vcth));
        double vph = 2.0 * M_PI * uni(rng);
        s.vx[i] = v * vsth * std::cos(vph);
        s.vy[i] = v * vsth * std::sin(vph);
        s.vz[i] = v * vcth;
    }

    // Center-of-mass frame
    double cmx = 0, cmy = 0, cmz = 0, cmvx = 0, cmvy = 0, cmvz = 0;
    for (int i = 0; i < N; ++i) {
        cmx += s.m0[i] * s.x[i]; cmy += s.m0[i] * s.y[i]; cmz += s.m0[i] * s.z[i];
        cmvx += s.m0[i] * s.vx[i]; cmvy += s.m0[i] * s.vy[i]; cmvz += s.m0[i] * s.vz[i];
    }
    for (int i = 0; i < N; ++i) {
        s.x[i] -= cmx; s.y[i] -= cmy; s.z[i] -= cmz;
        s.vx[i] -= cmvx; s.vy[i] -= cmvy; s.vz[i] -= cmvz;
    }
}

static void compute_forces(ClusterState& s, double eps2) {
    int N = s.N;
    std::fill(s.ax.begin(), s.ax.end(), 0.0);
    std::fill(s.ay.begin(), s.ay.end(), 0.0);
    std::fill(s.az.begin(), s.az.end(), 0.0);
    std::fill(s.phi.begin(), s.phi.end(), 0.0);

    for (int i = 0; i < N; ++i) {
        double xi = s.x[i], yi = s.y[i], zi = s.z[i];
        double mi = s.m[i];
        double axi = 0.0, ayi = 0.0, azi = 0.0, phii = 0.0;
        for (int j = i + 1; j < N; ++j) {
            double mj = s.m[j];
            if (mi <= 0.0 && mj <= 0.0) continue;
            double dx = s.x[j] - xi;
            double dy = s.y[j] - yi;
            double dz = s.z[j] - zi;
            double r2 = dx * dx + dy * dy + dz * dz + eps2;
            double inv_r = 1.0 / std::sqrt(r2);
            double inv_r3 = inv_r * inv_r * inv_r;
            if (mj > 0.0) {
                double fj = mj * inv_r3;
                axi += fj * dx; ayi += fj * dy; azi += fj * dz;
                phii -= mj * inv_r;
            }
            if (mi > 0.0) {
                double fi = mi * inv_r3;
                s.ax[j] -= fi * dx; s.ay[j] -= fi * dy; s.az[j] -= fi * dz;
                s.phi[j] -= mi * inv_r;
            }
        }
        s.ax[i] += axi; s.ay[i] += ayi; s.az[i] += azi;
        s.phi[i] += phii;
    }
}

static void update_masses(ClusterState& s, double t, double t_eva0) {
    for (int i = 0; i < s.N; ++i) {
        double tev = t_eva0 * s.t_ev[i];
        if (t >= tev) {
            s.m[i] = 0.0;
        } else {
            double frac = 1.0 - t / tev;
            s.m[i] = s.m0[i] * std::cbrt(frac);
        }
    }
}

struct Diag {
    double t_over_teva;
    double M_frac;
    double R_half;
    double Phi_rms;
    double Phi_center;
    double W_pot;
    double K_kin;
    double virial_ratio;
    double Pk_1; // Fourier potential power |Phi(k=1)|^2
    double Pk_2; // |Phi(k=2)|^2
    double Pk_4; // |Phi(k=4)|^2
};

// Evaluate spherically averaged |rho(k)|^2 over 14 isotropic directions (6 axes + 8 diagonals)
// and convert to |Phi(k)|^2 = (4 pi / k^2)^2 |rho(k)|^2 (normalized to t=0)
static double eval_rho_k2(const ClusterState& s, double k_mag) {
    static const double dirs[14][3] = {
        {1,0,0}, {0,1,0}, {0,0,1},
        {0.70710678,0.70710678,0}, {0.70710678,-0.70710678,0},
        {0.70710678,0,0.70710678}, {0.70710678,0,-0.70710678},
        {0,0.70710678,0.70710678}, {0,0.70710678,-0.70710678},
        {0.57735027,0.57735027,0.57735027}, {0.57735027,0.57735027,-0.57735027},
        {0.57735027,-0.57735027,0.57735027}, {-0.57735027,0.57735027,0.57735027},
        {0.57735027,-0.57735027,-0.57735027}
    };
    double acc = 0.0;
    for (int d = 0; d < 14; ++d) {
        double kx = k_mag * dirs[d][0];
        double ky = k_mag * dirs[d][1];
        double kz = k_mag * dirs[d][2];
        double re = 0.0, im = 0.0;
        for (int i = 0; i < s.N; ++i) {
            if (s.m[i] <= 0.0) continue;
            double phase = kx * s.x[i] + ky * s.y[i] + kz * s.z[i];
            re += s.m[i] * std::cos(phase);
            im += s.m[i] * std::sin(phase);
        }
        acc += re * re + im * im;
    }
    return acc / 14.0;
}

static Diag measure_diag(const ClusterState& s, double t, double t_eva0, double eps2) {
    Diag d{};
    d.t_over_teva = t / t_eva0;
    double Mtot = 0.0;
    double W = 0.0, K = 0.0;
    double phi_sq = 0.0;
    double phi_c = 0.0;
    std::vector<std::pair<double, double>> rm_pairs;
    rm_pairs.reserve(s.N);

    for (int i = 0; i < s.N; ++i) {
        double mi = s.m[i];
        Mtot += mi;
        double r2 = s.x[i]*s.x[i] + s.y[i]*s.y[i] + s.z[i]*s.z[i];
        if (mi > 0.0) {
            rm_pairs.push_back({std::sqrt(r2), mi});
            W += 0.5 * mi * s.phi[i];
            K += 0.5 * mi * (s.vx[i]*s.vx[i] + s.vy[i]*s.vy[i] + s.vz[i]*s.vz[i]);
            phi_sq += mi * s.phi[i] * s.phi[i];
            phi_c -= mi / std::sqrt(r2 + eps2);
        }
    }
    d.M_frac = Mtot;
    d.W_pot = W;
    d.K_kin = K;
    d.virial_ratio = (std::abs(W) > 1e-30) ? (2.0 * K / std::abs(W)) : 0.0;
    d.Phi_rms = (Mtot > 1e-30) ? std::sqrt(phi_sq / Mtot) : 0.0;
    d.Phi_center = std::abs(phi_c);

    // Half-mass radius
    std::sort(rm_pairs.begin(), rm_pairs.end());
    double cum = 0.0;
    d.R_half = 0.0;
    for (const auto& p : rm_pairs) {
        cum += p.second;
        if (cum >= 0.5 * Mtot) {
            d.R_half = p.first;
            break;
        }
    }
    d.Pk_1 = eval_rho_k2(s, 1.0);
    d.Pk_2 = eval_rho_k2(s, 2.0);
    d.Pk_4 = eval_rho_k2(s, 4.0);
    return d;
}

// Exact 2-body Kepler adiabatic mass-loss verification test
static void run_kepler_test() {
    printf("KEPLER_TEST_START\n");
    double A_vals[5] = {0.005, 0.02, 0.1, 1.0, 10.0};
    for (int ia = 0; ia < 5; ++ia) {
        double A0 = A_vals[ia];
        // Circular orbit: M0 = 1, r0 = 1, v0 = 1, P_orb = 2 pi, t_dyn = 1 / sqrt(GM/r^3) = 1.0
        // Set t_eva = 1.0 / A0 so t_dyn / t_eva = A0
        double t_eva = 1.0 / A0;
        double x = 1.0, y = 0.0, vx = 0.0, vy = 1.0;
        double t = 0.0;
        double dt_base = std::min(0.005, 0.002 * t_eva);
        double t_stop = 0.999 * t_eva;
        double max_Mr_err = 0.0;
        double Mr_at_halfM = 0.0;
        double Phi_at_halfM = 0.0;
        bool recorded_half = false;

        // Track up to M/M0 = 0.5 (tau = 0.125) and up to freeze-out tau_fr = (A0/3)^(3/5)
        double tau_fr = std::min(0.95, std::pow(A0 / 3.0, 0.6));
        double t_fr = t_eva * (1.0 - tau_fr);
        double Phi_at_fr = 0.0;
        double R_at_fr = 0.0;
        bool recorded_fr = false;

        while (t < t_stop) {
            double rem = t_eva - t;
            double dt = std::min(dt_base, 0.005 * rem);
            if (dt < 1e-8 * t_eva) break;
            if (t + dt > t_stop) dt = t_stop - t;

            double M1 = std::cbrt(std::max(0.0, 1.0 - t / t_eva));
            double r = std::sqrt(x*x + y*y);
            double ax = -M1 * x / (r*r*r);
            double ay = -M1 * y / (r*r*r);
            vx += 0.5 * dt * ax; vy += 0.5 * dt * ay;
            x += dt * vx; y += dt * vy;
            t += dt;
            double M2 = std::cbrt(std::max(0.0, 1.0 - t / t_eva));
            r = std::sqrt(x*x + y*y);
            ax = -M2 * x / (r*r*r);
            ay = -M2 * y / (r*r*r);
            vx += 0.5 * dt * ax; vy += 0.5 * dt * ay;

            if (!recorded_half && M2 <= 0.5) {
                Mr_at_halfM = M2 * r;
                Phi_at_halfM = M2 / r; // adiabatic predicts 0.25, impulsive predicts 0.50
                recorded_half = true;
            }
            if (!recorded_fr && t >= t_fr) {
                Phi_at_fr = M2 / r;
                R_at_fr = r;
                recorded_fr = true;
            }
            if (M2 > 0.5) {
                max_Mr_err = std::max(max_Mr_err, std::abs(M2 * r - 1.0));
            }
        }
        double Phi_pred_fr = std::pow(tau_fr, 2.0 / 3.0);
        printf("KEPLER A0=%.5f Mr_halfM=%.6f Phi_halfM=%.6f max_Mr_err_Mgt05=%.6e tau_fr=%.6f Phi_fr=%.6f Phi_pred=%.6f R_fr=%.6f\n",
               A0, Mr_at_halfM, Phi_at_halfM, max_Mr_err, tau_fr, Phi_at_fr, Phi_pred_fr, R_at_fr);
    }
    printf("KEPLER_TEST_END\n");
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--kepler") {
        run_kepler_test();
        return 0;
    }

    int N = (argc >= 2) ? std::atoi(argv[1]) : 512;
    double A0 = (argc >= 3) ? std::atof(argv[2]) : 0.1;
    double sigma_M = (argc >= 4) ? std::atof(argv[3]) : 0.0;
    int frozen_mode = (argc >= 5) ? std::atoi(argv[4]) : 0; // 1 = static halo control
    uint64_t seed = (argc >= 6) ? (uint64_t)std::atoll(argv[5]) : 42ULL;

    // Softening eps = 0.08 a_p (small vs a_p=1, prevents hard 2-body binary kicks)
    double eps = 0.08;
    double eps2 = eps * eps;

    ClusterState s;
    init_plummer(s, N, sigma_M, seed);
    compute_forces(s, eps2);

    // Exact initial virial rescaling so 2K/|W| = 1.0000 exactly
    Diag d0 = measure_diag(s, 0.0, 1.0, eps2);
    double v_scale = std::sqrt(1.0 / std::max(d0.virial_ratio, 1e-12));
    for (int i = 0; i < N; ++i) {
        s.vx[i] *= v_scale; s.vy[i] *= v_scale; s.vz[i] *= v_scale;
    }

    // Relax for 2 dynamical times with fixed masses before starting evaporation
    // R_vir = M^2 / (2 |W|), t_dyn = sqrt(R_vir^3 / M)
    double R_vir0 = 1.0 / (2.0 * std::abs(d0.W_pot));
    double t_dyn0 = std::sqrt(R_vir0 * R_vir0 * R_vir0);
    double dt_relax = 0.015 * t_dyn0;
    int n_relax = (int)(2.0 * t_dyn0 / dt_relax);
    if (!frozen_mode) {
        for (int step = 0; step < n_relax; ++step) {
            for (int i = 0; i < N; ++i) {
                s.vx[i] += 0.5 * dt_relax * s.ax[i];
                s.vy[i] += 0.5 * dt_relax * s.ay[i];
                s.vz[i] += 0.5 * dt_relax * s.az[i];
                s.x[i]  += dt_relax * s.vx[i];
                s.y[i]  += dt_relax * s.vy[i];
                s.z[i]  += dt_relax * s.vz[i];
            }
            compute_forces(s, eps2);
            for (int i = 0; i < N; ++i) {
                s.vx[i] += 0.5 * dt_relax * s.ax[i];
                s.vy[i] += 0.5 * dt_relax * s.ay[i];
                s.vz[i] += 0.5 * dt_relax * s.az[i];
            }
        }
    }

    d0 = measure_diag(s, 0.0, 1.0, eps2);
    R_vir0 = 1.0 / (2.0 * std::abs(d0.W_pot));
    t_dyn0 = std::sqrt(R_vir0 * R_vir0 * R_vir0);

    // Evaporation time t_eva0 = t_dyn0 / A0
    double t_eva0 = t_dyn0 / A0;
    double t_end = (sigma_M <= 1e-6) ? (0.999 * t_eva0) : (std::min(12.0, std::exp(3.0 * sigma_M)) * t_eva0);

    // Build output time grid dense near evaporation cusp
    std::vector<double> t_out;
    if (sigma_M <= 1e-6) {
        for (int i = 0; i <= 40; ++i) t_out.push_back(t_eva0 * (0.90 * i / 40.0));
        for (int i = 1; i <= 25; ++i) {
            double tau = 0.1 * std::pow(1e-2, (double)i / 25.0); // 0.1 down to 1e-3
            t_out.push_back(t_eva0 * (1.0 - tau));
        }
    } else {
        for (int i = 0; i <= 60; ++i) t_out.push_back(t_end * ((double)i / 60.0));
    }

    printf("# N=%d A0=%.6g sigma_M=%.4f frozen=%d seed=%llu t_dyn0=%.6f t_eva0=%.6f R_half0=%.6f Phi_rms0=%.6f\n",
           N, A0, sigma_M, frozen_mode, (unsigned long long)seed, t_dyn0, t_eva0, d0.R_half, d0.Phi_rms);
    printf("t_over_teva,M_frac,R_half_ratio,Phi_rms_ratio,Phi_cen_ratio,virial_ratio,Pk1_ratio,Pk2_ratio,Pk4_ratio\n");

    auto print_row = [&](const Diag& d) {
        printf("%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8e,%.8e,%.8e\n",
               d.t_over_teva, d.M_frac,
               d.R_half / std::max(d0.R_half, 1e-30),
               d.Phi_rms / std::max(d0.Phi_rms, 1e-30),
               d.Phi_center / std::max(d0.Phi_center, 1e-30),
               d.virial_ratio,
               d.Pk_1 / std::max(d0.Pk_1, 1e-30),
               d.Pk_2 / std::max(d0.Pk_2, 1e-30),
               d.Pk_4 / std::max(d0.Pk_4, 1e-30));
    };

    print_row(d0);

    double t = 0.0;
    size_t next_out = 1;
    double dt_cap = std::min(0.02 * t_dyn0, 0.005 * t_eva0);

    while (next_out < t_out.size()) {
        double target = t_out[next_out];
        while (t < target - 1e-14) {
            double rem_ev = std::max(1e-6 * t_eva0, std::abs(t_eva0 - t));
            double dt = std::min({dt_cap, 0.01 * rem_ev, target - t});
            if (dt < 1e-12 * t_eva0) dt = target - t;

            if (!frozen_mode) {
                for (int i = 0; i < N; ++i) {
                    s.vx[i] += 0.5 * dt * s.ax[i];
                    s.vy[i] += 0.5 * dt * s.ay[i];
                    s.vz[i] += 0.5 * dt * s.az[i];
                    s.x[i]  += dt * s.vx[i];
                    s.y[i]  += dt * s.vy[i];
                    s.z[i]  += dt * s.vz[i];
                }
            }
            t += dt;
            update_masses(s, t, t_eva0);
            compute_forces(s, eps2);
            if (!frozen_mode) {
                for (int i = 0; i < N; ++i) {
                    s.vx[i] += 0.5 * dt * s.ax[i];
                    s.vy[i] += 0.5 * dt * s.ay[i];
                    s.vz[i] += 0.5 * dt * s.az[i];
                }
            }
        }
        Diag dc = measure_diag(s, t, t_eva0, eps2);
        print_row(dc);
        next_out++;
    }
    return 0;
}
