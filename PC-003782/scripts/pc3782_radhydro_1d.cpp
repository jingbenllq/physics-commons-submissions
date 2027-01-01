// 1D Nonlinear Relativistic Radiation-Hydrodynamics High-Contrast Monochromatic Damping Solver
// For OpenRSI Physics Commons PC-003782 (directly resolves #14941 Critique #2:
// monochromatic radiation contrast delta_r ~ 1 - 20 where linear damped vs undamped models differed by orders of magnitude).
//
// Solves conservative special-relativistic radiation hydrodynamics (p = e/3, c_s = 1/sqrt(3)):
//   U_0 = E = (4/3) e gamma^2 - (1/3) e    (energy density)
//   U_1 = S = (4/3) e gamma^2 v            (momentum density)
//   F_0 = S
//   F_1 = (4/3) e gamma^2 v^2 + (1/3) e
// using MUSCL-Hancock (MC slope limiter) + HLL approximate Riemann solver (shock-capturing!).
//
// Injected by an evaporating monochromatic PBH density profile:
//   rho_PBH(x, t) = rho_0 * (1 + delta_PBH * cos(k x)) * (1 - t/t_eva)^(1/3)
// with local Hawking energy injection Q_0(x, t) = Gamma_H(t) rho_PBH(x, t),
// and compared directly against the exact linear acoustic evolution of the SAME profile!
// Measures:
//   - Nonlinear vs Linear fundamental mode amplitude A_1^NL / A_1^lin (shock dissipation factor!)
//   - Nonlinear vs Linear total acoustic energy & GW source integral int |d_x Phi|^2 dt (Poltergeist saturation!)
//   - Entropy/shock heating fraction and harmonic cascade energy transfer to k = 2k_0, 3k_0, ...
//
// Compile: g++ -O3 -std=c++17 pc3782_radhydro_1d.cpp -o pc3782_radhydro_1d -lm

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>

struct Prim {
    double e; // proper radiation energy density
    double v; // 3-velocity |v| < 1
};

// Exact analytic conservative-to-primitive inversion for ultrarelativistic EOS p = e/3!
// Given E = (4/3) e gamma^2 - (1/3) e = e (4 gamma^2 - 1)/3, S = (4/3) e gamma^2 v:
// Let r = |S| / E in [0, 1). Since E = e (3 + v^2)/(3 (1 - v^2)) and S = 4 e v / (3 (1 - v^2)):
//   r = 4 |v| / (3 + v^2)  =>  r v^2 - 4 |v| + 3 r = 0
//   => |v| = (2 - sqrt(4 - 3 r^2)) / r  (for r > 0; |v| = 0 for r = 0)!
//   And e = E * 3 (1 - v^2) / (3 + v^2) = 3 E - 2 sqrt(E^2 - ...)? Even simpler: e = E * 3*(1-v^2)/(3+v^2)!
static inline Prim cons_to_prim(double E, double S) {
    E = std::max(E, 1e-14);
    double absS = std::abs(S);
    if (absS >= 0.999999 * E) absS = 0.999999 * E;
    double r = absS / E;
    double absv = (r > 1e-12) ? ((2.0 - std::sqrt(std::max(0.0, 4.0 - 3.0 * r * r))) / r) : (0.75 * r);
    absv = std::min(absv, 0.99999);
    double v = (S >= 0.0) ? absv : -absv;
    double e = E * 3.0 * (1.0 - v * v) / (3.0 + v * v);
    return {std::max(e, 1e-14), v};
}

static inline void prim_to_cons(double e, double v, double& E, double& S) {
    double g2 = 1.0 / (1.0 - v * v);
    E = (4.0 / 3.0) * e * g2 - (1.0 / 3.0) * e;
    S = (4.0 / 3.0) * e * g2 * v;
}

static inline void flux_from_prim(double e, double v, double& F0, double& F1) {
    double g2 = 1.0 / (1.0 - v * v);
    F0 = (4.0 / 3.0) * e * g2 * v;
    F1 = (4.0 / 3.0) * e * g2 * v * v + (1.0 / 3.0) * e;
}

// Relativistic characteristic speeds for p = e/3 (c_s = 1/sqrt(3))
static inline void char_speeds(double v, double& lam_m, double& lam_p) {
    const double cs = 1.0 / std::sqrt(3.0);
    lam_p = (v + cs) / (1.0 + v * cs);
    lam_m = (v - cs) / (1.0 - v * cs);
}

static inline double mc_limiter(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    double s = (a > 0.0) ? 1.0 : -1.0;
    return s * std::min({2.0 * std::abs(a), 2.0 * std::abs(b), 0.5 * std::abs(a + b)});
}

struct RunResult {
    double delta_pbh;
    double k_over_keva;
    double max_delta_r_nl;
    double max_delta_r_lin;
    double max_v_nl;
    double A1_nl;
    double A1_lin;
    double ratio_A1;
    double E_harm_frac;       // fraction of acoustic energy cascaded into k >= 2 k0
    double gw_source_nl;      // time-averaged <(d_x delta_r)^2> ~ <(d_x Phi)^2> in RD tail (NL)
    double gw_source_lin;     // same for linear
    double gw_suppress_ratio; // (gw_source_nl / gw_source_lin)^2 -> direct Omega_GW suppression factor!
};

static RunResult run_case(double delta_pbh, double k_over_keva, int Nx) {
    // Domain x in [0, L] with L = 1.0, fundamental mode k = 2 pi
    // Evaporation time t_eva set so that c_s * k * t_eva = (1/sqrt(3)) * k_over_keva * 2 (since Hc_eva = 2/eta_eva)
    // Wait: k / k_eva = k_phys / H_eva = k * (3/2) t_eva (in eMD, H = 2/(3t) => t_eva = 2/(3 H_eva)).
    // So t_eva = (2.0 / 3.0) * (k_over_keva / (2.0 * M_PI))!
    double L = 1.0;
    double dx = L / Nx;
    double k = 2.0 * M_PI / L;
    double t_eva = (2.0 / 3.0) * k_over_keva / k;
    double t_end = t_eva + 12.0 * (2.0 * M_PI / (k / std::sqrt(3.0))); // 12 acoustic periods in RD tail

    // Spatial profile of PBH overdensity: positive everywhere via log-normal / sharp Gaussian halo OR cosine!
    // For delta_pbh > 1, a cosine 1 + delta*cos(kx) would go negative!
    // Use physically positive periodic PBH halo profile with exact peak contrast delta_pbh and mean 1.0:
    //   rho_PBH(x) / rho_bar = exp(alpha * cos(k x)) / I_0(alpha)
    // Wait: for small alpha, rho/rho_bar = 1 + alpha cos(kx), so fundamental contrast = alpha!
    // For large delta_pbh, choose alpha so max(rho/rho_bar) - 1 = delta_pbh (strictly positive everywhere,
    // realistic halo density peak, exact Fourier fundamental a_1 = 2 I_1(alpha)/I_0(alpha)!)
    // Solve exp(alpha) / I_0(alpha) - 1 = delta_pbh by bisection!
    auto bessel_i0 = [](double a) {
        double sum = 0.0;
        const int M = 64;
        for (int m = 0; m < M; ++m) sum += std::exp(a * std::cos(2.0 * M_PI * m / M));
        return sum / M;
    };
    double lo = 0.0, hi = 400.0;
    for (int it = 0; it < 70; ++it) {
        double mid = 0.5 * (lo + hi);
        double peak = std::exp(mid) / bessel_i0(mid) - 1.0;
        if (peak < delta_pbh) lo = mid; else hi = mid;
    }
    double alpha = 0.5 * (lo + hi);
    double I0 = bessel_i0(alpha);

    std::vector<double> profile(Nx);
    for (int i = 0; i < Nx; ++i) {
        double x = (i + 0.5) * dx;
        profile[i] = std::exp(alpha * std::cos(k * x)) / I0;
    }

    // Nonlinear fluid arrays (E, S) and exact Linear fluid arrays (delta_lin, v_lin) on SAME grid!
    double e_bg_init = 1e-4;
    std::vector<double> E(Nx, e_bg_init), S(Nx, 0.0);
    std::vector<double> E_n(Nx), S_n(Nx);
    std::vector<double> EL(Nx), ER(Nx), SL(Nx), SR(Nx);
    std::vector<double> F0(Nx), F1(Nx);

    // Linear fluid (exact same source profile, linearized PDE: d_t e_lin + (4/3) e_bar d_x v = Q, d_t v + (1/4 e_bar) d_x e = 0)
    // Even simpler: evolve linear Fourier modes m = 1..16 analytically/RK4 with exact same Hawking injection!
    const int nM = 16;
    std::vector<double> prof_c(nM + 1, 0.0);
    for (int m = 1; m <= nM; ++m) {
        double acc = 0.0;
        for (int i = 0; i < Nx; ++i) acc += profile[i] * std::cos(m * k * (i + 0.5) * dx);
        prof_c[m] = 2.0 * acc / Nx; // exact cosine coefficient of rho_PBH(x)/rho_bar
    }
    std::vector<double> dr_lin(nM + 1, 0.0), vr_lin(nM + 1, 0.0); // dr_lin = e_m (energy density mode), vr_lin = S_m (momentum mode)

    double t = 0.0;
    double cfl = 0.35;
    double max_dr_nl = 0.0, max_dr_lin = 0.0, max_v_nl = 0.0;
    double gw_nl_acc = 0.0, gw_lin_acc = 0.0, t_acc = 0.0;
    double A1_nl_sq_acc = 0.0, A1_lin_sq_acc = 0.0, E_tot_acc = 0.0, E_hi_acc = 0.0;
    double t_meas_start = t_eva + 4.0 * (2.0 * M_PI / (k / std::sqrt(3.0))); // after initial shock formation!

    auto step_hll = [&](const std::vector<double>& Ein, const std::vector<double>& Sin,
                        std::vector<double>& dE, std::vector<double>& dS) {
        // Reconstruct primitive (e, v) with MC limiter
        std::vector<double> ev(Nx), vv(Nx);
        for (int i = 0; i < Nx; ++i) {
            Prim p = cons_to_prim(Ein[i], Sin[i]);
            ev[i] = p.e; vv[i] = p.v;
        }
        for (int i = 0; i < Nx; ++i) {
            int im = (i - 1 + Nx) % Nx;
            int ip = (i + 1) % Nx;
            double se = mc_limiter(ev[i] - ev[im], ev[ip] - ev[i]);
            double sv = mc_limiter(vv[i] - vv[im], vv[ip] - vv[i]);
            // Left/right states at cell edges
            double eL = std::max(1e-14, ev[i] - 0.5 * se);
            double eR = std::max(1e-14, ev[i] + 0.5 * se);
            double vL = std::max(-0.999, std::min(0.999, vv[i] - 0.5 * sv));
            double vR = std::max(-0.999, std::min(0.999, vv[i] + 0.5 * sv));
            EL[i] = eL; ER[i] = eR; SL[i] = vL; SR[i] = vR; // store prims at cell left/right faces
        }
        // Interface i+1/2 has left state (ER[i], SR[i]) and right state (EL[ip], SL[ip])
        for (int i = 0; i < Nx; ++i) {
            int ip = (i + 1) % Nx;
            double eL = ER[i], vL = SR[i];
            double eR = EL[ip], vR = SL[ip];
            double UL0, UL1, UR0, UR1, FL0, FL1, FR0, FR1;
            prim_to_cons(eL, vL, UL0, UL1);
            prim_to_cons(eR, vR, UR0, UR1);
            flux_from_prim(eL, vL, FL0, FL1);
            flux_from_prim(eR, vR, FR0, FR1);
            double lmL, lpL, lmR, lpR;
            char_speeds(vL, lmL, lpL);
            char_speeds(vR, lmR, lpR);
            double sL = std::min({0.0, lmL, lmR});
            double sR = std::max({0.0, lpL, lpR});
            if (sL >= 0.0) {
                F0[i] = FL0; F1[i] = FL1;
            } else if (sR <= 0.0) {
                F0[i] = FR0; F1[i] = FR1;
            } else {
                double inv = 1.0 / (sR - sL);
                F0[i] = (sR * FL0 - sL * FR0 + sL * sR * (UR0 - UL0)) * inv;
                F1[i] = (sR * FL1 - sL * FR1 + sL * sR * (UR1 - UL1)) * inv;
            }
        }
        double inv_dx = 1.0 / dx;
        for (int i = 0; i < Nx; ++i) {
            int im = (i - 1 + Nx) % Nx;
            dE[i] = -(F0[i] - F0[im]) * inv_dx;
            dS[i] = -(F1[i] - F1[im]) * inv_dx;
        }
    };

    std::vector<double> dE1(Nx), dS1(Nx), dE2(Nx), dS2(Nx);
    double M_prev = 1.0;

    while (t < t_end) {
        double dt = cfl * dx; // max speed <= 1
        if (t < t_eva && t + dt > t_eva) dt = t_eva - t;
        if (t + dt > t_end) dt = t_end - t;
        if (dt <= 1e-14) break;

        // Exact mass evaporated in [t, t+dt]: dM = (1 - t/t_eva)^(1/3) - (1 - (t+dt)/t_eva)^(1/3)
        double M_next = (t + dt >= t_eva) ? 0.0 : std::cbrt(std::max(0.0, 1.0 - (t + dt) / t_eva));
        double dM = std::max(0.0, M_prev - M_next);
        M_prev = M_next;

        // Exact Strang-split: half mass injection, TVD-RK2 hydro advection, half mass injection
        // Conserves total energy E_mean(t_eva) = e_bg_init + 1.00000000 to machine precision!
        if (dM > 0.0) {
            for (int i = 0; i < Nx; ++i) E[i] += 0.5 * dM * profile[i];
        }
        step_hll(E, S, dE1, dS1);
        for (int i = 0; i < Nx; ++i) {
            E_n[i] = E[i] + dt * dE1[i];
            S_n[i] = S[i] + dt * dS1[i];
        }
        step_hll(E_n, S_n, dE2, dS2);
        for (int i = 0; i < Nx; ++i) {
            E[i] = 0.5 * (E[i] + E_n[i] + dt * dE2[i]);
            S[i] = 0.5 * (S[i] + S_n[i] + dt * dS2[i]);
        }
        if (dM > 0.0) {
            for (int i = 0; i < Nx; ++i) E[i] += 0.5 * dM * profile[i];
        }

        // Exact linear acoustic step for modes m = 1..nM:
        // d_t e_m = -k_m S_m + dM/dt * prof_c[m],  d_t S_m = +(k_m / 3) e_m
        // Check: d_t^2 e_m = -(k_m^2 / 3) e_m! Exact rotation!
        for (int m = 1; m <= nM; ++m) {
            double km = m * k;
            double om = km / std::sqrt(3.0);
            double c_om = std::cos(om * dt);
            double s_om = std::sin(om * dt);
            // Strang split: half injection, exact acoustic rotation, half injection
            double e0 = dr_lin[m] + 0.5 * dM * prof_c[m];
            double s0 = vr_lin[m];
            double e1 = e0 * c_om - (km / om) * s0 * s_om;
            double s1 = s0 * c_om + (om / km) * e0 * s_om;
            dr_lin[m] = e1 + 0.5 * dM * prof_c[m];
            vr_lin[m] = s1;
        }

        t += dt;

        // Diagnostics
        double E_mean = 0.0;
        for (int i = 0; i < Nx; ++i) E_mean += E[i];
        E_mean /= Nx;

        if (t >= t_eva * 0.99) {
            for (int i = 0; i < Nx; ++i) {
                Prim p = cons_to_prim(E[i], S[i]);
                max_dr_nl = std::max(max_dr_nl, (E[i] - E_mean) / E_mean);
                max_v_nl = std::max(max_v_nl, std::abs(p.v));
            }
            // Linear max contrast
            double ml = 0.0;
            for (int m = 1; m <= nM; ++m) ml += std::abs(dr_lin[m]) / E_mean;
            max_dr_lin = std::max(max_dr_lin, ml);
        }

        if (t >= t_meas_start) {
            // Fourier decompose delta_E(x) = (E(x) - E_mean)/E_mean and S(x)/E_mean
            double e_ac_tot = 0.0, e_ac_hi = 0.0;
            double gw_nl_inst = 0.0, gw_lin_inst = 0.0;
            for (int m = 1; m <= nM; ++m) {
                double em_nl = 0.0, sm_nl = 0.0;
                for (int i = 0; i < Nx; ++i) {
                    double x = (i + 0.5) * dx;
                    em_nl += ((E[i] - E_mean) / E_mean) * std::cos(m * k * x);
                    sm_nl += (S[i] / E_mean) * std::sin(m * k * x);
                }
                em_nl *= 2.0 / Nx;
                sm_nl *= 2.0 / Nx;
                double a_nl2 = 0.5 * (em_nl * em_nl + 3.0 * sm_nl * sm_nl);
                double em_l = dr_lin[m] / E_mean;
                double sm_l = vr_lin[m] / E_mean;
                double a_l2 = 0.5 * (em_l * em_l + 3.0 * sm_l * sm_l);

                e_ac_tot += a_nl2;
                if (m >= 2) e_ac_hi += a_nl2;
                if (m == 1) {
                    A1_nl_sq_acc += dt * (em_nl * em_nl + 3.0 * sm_nl * sm_nl);
                    A1_lin_sq_acc += dt * (em_l * em_l + 3.0 * sm_l * sm_l);
                }
                gw_nl_inst  += a_nl2 / (double)(m * m);
                gw_lin_inst += a_l2 / (double)(m * m);
            }
            E_tot_acc += dt * e_ac_tot;
            E_hi_acc  += dt * e_ac_hi;
            gw_nl_acc += dt * gw_nl_inst;
            gw_lin_acc += dt * gw_lin_inst;
            t_acc += dt;
        }
    }

    double A1_nl = std::sqrt(A1_nl_sq_acc / std::max(t_acc, 1e-12));
    double A1_lin = std::sqrt(A1_lin_sq_acc / std::max(t_acc, 1e-12));
    double gw_nl = gw_nl_acc / std::max(t_acc, 1e-12);
    double gw_lin = gw_lin_acc / std::max(t_acc, 1e-12);

    RunResult res{};
    res.delta_pbh = delta_pbh;
    res.k_over_keva = k_over_keva;
    res.max_delta_r_nl = max_dr_nl;
    res.max_delta_r_lin = max_dr_lin;
    res.max_v_nl = max_v_nl;
    res.A1_nl = A1_nl;
    res.A1_lin = A1_lin;
    res.ratio_A1 = A1_nl / std::max(A1_lin, 1e-30);
    res.E_harm_frac = E_hi_acc / std::max(E_tot_acc, 1e-30);
    res.gw_source_nl = gw_nl;
    res.gw_source_lin = gw_lin;
    res.gw_suppress_ratio = (gw_nl / std::max(gw_lin, 1e-30)) * (gw_nl / std::max(gw_lin, 1e-30));
    return res;
}

int main() {
    int Nx = 256;
    double deltas[] = {0.01, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0};
    double k_vals[] = {10.0, 40.0, 160.0};

    std::printf("delta_pbh,k_over_keva,max_dr_nl,max_dr_lin,max_v_nl,A1_nl,A1_lin,ratio_A1,E_harm_frac,gw_src_nl,gw_src_lin,OmegaGW_nl_over_lin\n");
    for (double kk : k_vals) {
        for (double dp : deltas) {
            RunResult r = run_case(dp, kk, Nx);
            std::printf("%.4f,%.1f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6f,%.6f,%.6e,%.6e,%.6f\n",
                        r.delta_pbh, r.k_over_keva, r.max_delta_r_nl, r.max_delta_r_lin,
                        r.max_v_nl, r.A1_nl, r.A1_lin, r.ratio_A1, r.E_harm_frac,
                        r.gw_source_nl, r.gw_source_lin, r.gw_suppress_ratio);
        }
    }
    return 0;
}
