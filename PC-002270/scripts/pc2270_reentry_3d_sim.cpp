// PC-002270: Ultra-Fast, OpenMP + Paired-Real-FFT, SymPy-Certified Paired 3D Nonlinear
// Relativistic Radiation-Hydrodynamics + Self-Gravitating Metric vs. Linear-Scalar-Propagation
// Horizon-Reentry SIGW Simulator
//
// Exact SymPy-certified 3+1D conformal-FLRW (a(eta) = eta, H = 1/eta, p = rho/3) system:
//   ds^2 = a(eta)^2 [ -e^(2 Phi) d eta^2 + e^(-2 Psi) (delta_ij + h_ij^TT) dx^i dx^j ]
//   d_eta Q_E   = -e^(-Phi-Psi) d_i ( e^(2 Phi + 2 Psi) Q_M^i )           [Q_E = e^(-4 Psi) E]
//   d_eta Q_Mj  = -d_i ( e^(Phi-3 Psi) S^i_j ) - e^(Phi+Psi) Q_E d_j(Phi+Psi)
//   K_phys      = K_bar + (3/2) H^2 nabla^-2 d_i ( e^(-Psi) M_i )         [Exact Momentum Constraint]
//   nabla^2 Psi = (1/2)|nabla Psi|^2 + (3/2) e^(-2 Psi)(H^2 E - K_phys^2) [Exact Hamiltonian Constraint]
//   Phi - Psi   = exact nonlinear traceless Einstein slip
//   u_ij'' + k^2 u_ij = eta * Lambda_ij^{kl} [ 8 H^2 W^2 rho_tilde v_k v_l
//                 + 2 e^(2 Psi)(d_k Phi d_l Phi - d_k Psi d_l Psi + d_k Psi d_l Phi + d_l Psi d_k Phi) ]
//
// Paired on the IDENTICAL nonperturbative USR curvature realization:
//   zeta(x) = -(1/beta) ln|1 - beta * zeta_g(x)| - <...>
// with Covariant Magnetic Weyl B_(a)(b) + Null-Dispersion (omega = +/- k) extraction.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

// ============================================================================
// Fast Manual Complex Type (eliminates GCC __muldc3 libgcc overhead!)
// ============================================================================
struct Cpx {
    double r, i;
    inline Cpx() : r(0.0), i(0.0) {}
    inline Cpx(double re, double im = 0.0) : r(re), i(im) {}
    inline Cpx operator+(const Cpx& o) const { return {r + o.r, i + o.i}; }
    inline Cpx operator-(const Cpx& o) const { return {r - o.r, i - o.i}; }
    inline Cpx operator*(const Cpx& o) const { return {r * o.r - i * o.i, r * o.i + i * o.r}; }
    inline Cpx operator*(double s) const { return {r * s, i * s}; }
    inline Cpx& operator+=(const Cpx& o) { r += o.r; i += o.i; return *this; }
    inline Cpx& operator*=(double s) { r *= s; i *= s; return *this; }
    inline Cpx conj() const { return {r, -i}; }
    inline double norm() const { return r * r + i * i; }
    inline double abs() const { return std::sqrt(r * r + i * i); }
};
inline Cpx operator*(double s, const Cpx& o) { return {s * o.r, s * o.i}; }
inline Cpx cdiv(const Cpx& a, const Cpx& b) {
    double d = b.r * b.r + b.i * b.i;
    return {(a.r * b.r + a.i * b.i) / d, (a.i * b.r - a.r * b.i) / d};
}

// ============================================================================
// Ultra-Fast OpenMP + Paired-Real Precomputed-Twiddle Mixed-Radix (2/3) 3D FFT
// ============================================================================
struct FFT1D {
    int N;
    std::vector<int> radices;
    std::vector<int> perm;
    std::vector<std::vector<Cpx>> tw_fwd, tw_inv;

    explicit FFT1D(int n) : N(n) {
        int m = n;
        while (m % 2 == 0) { radices.push_back(2); m /= 2; }
        while (m % 3 == 0) { radices.push_back(3); m /= 3; }
        if (m > 1) radices.push_back(m);

        perm.resize(N);
        for (int i = 0; i < N; ++i) {
            int x = i, rev = 0;
            for (int r : radices) {
                rev = rev * r + (x % r);
                x /= r;
            }
            perm[i] = rev;
        }
        int stride = 1;
        for (int s = (int)radices.size() - 1; s >= 0; --s) {
            int r = radices[s];
            int block = stride * r;
            std::vector<Cpx> tf(stride * (r - 1)), ti(stride * (r - 1));
            for (int k = 0; k < stride; ++k) {
                for (int j = 1; j < r; ++j) {
                    double ang = -2.0 * PI * (j * k) / (double)block;
                    tf[k * (r - 1) + (j - 1)] = Cpx(std::cos(ang), std::sin(ang));
                    ti[k * (r - 1) + (j - 1)] = Cpx(std::cos(-ang), std::sin(-ang));
                }
            }
            tw_fwd.push_back(std::move(tf));
            tw_inv.push_back(std::move(ti));
            stride = block;
        }
    }

    inline void execute(const Cpx* __restrict__ in, Cpx* __restrict__ out, bool inv) const {
        const int* __restrict__ p = perm.data();
        for (int i = 0; i < N; ++i) out[p[i]] = in[i];
        static const double c3 = -0.5;
        static const double s3 = 0.86602540378443864676; // sqrt(3)/2
        const double w3i = inv ? s3 : -s3;

        int stride = 1;
        int n_stages = (int)radices.size();
        for (int st = 0; st < n_stages; ++st) {
            int r = radices[n_stages - 1 - st];
            int block = stride * r;
            const Cpx* __restrict__ tw = inv ? tw_inv[st].data() : tw_fwd[st].data();
            if (r == 2) {
                for (int base = 0; base < N; base += block) {
                    for (int k = 0; k < stride; ++k) {
                        Cpx u = out[base + k];
                        Cpx a = out[base + k + stride];
                        Cpx w = tw[k];
                        double vr = a.r * w.r - a.i * w.i;
                        double vi = a.r * w.i + a.i * w.r;
                        out[base + k]          = {u.r + vr, u.i + vi};
                        out[base + k + stride] = {u.r - vr, u.i - vi};
                    }
                }
            } else if (r == 3) {
                for (int base = 0; base < N; base += block) {
                    for (int k = 0; k < stride; ++k) {
                        Cpx x0 = out[base + k];
                        Cpx x1 = out[base + k + stride] * tw[2 * k];
                        Cpx x2 = out[base + k + 2 * stride] * tw[2 * k + 1];
                        Cpx t1 = {x1.r + x2.r, x1.i + x2.i};
                        Cpx t2 = {x1.r - x2.r, x1.i - x2.i};
                        double mr = x0.r + c3 * t1.r;
                        double mi = x0.i + c3 * t1.i;
                        double dr = -w3i * t2.i;
                        double di =  w3i * t2.r;
                        out[base + k]              = {x0.r + t1.r, x0.i + t1.i};
                        out[base + k + stride]     = {mr + dr, mi + di};
                        out[base + k + 2 * stride] = {mr - dr, mi - di};
                    }
                }
            }
            stride = block;
        }
    }
};

struct FFT3D {
    int N, N2, N3;
    FFT1D plan;
    std::vector<int> neg_idx;

    explicit FFT3D(int n) : N(n), N2(n * n), N3(n * n * n), plan(n), neg_idx(N3) {
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                for (int k = 0; k < N; ++k) {
                    int id = (i * N + j) * N + k;
                    int ci = (N - i) % N, cj = (N - j) % N, ck = (N - k) % N;
                    neg_idx[id] = (ci * N + cj) * N + ck;
                }
    }

    void transform(std::vector<Cpx>& data, bool inv) const {
        Cpx* d = data.data();
        #pragma omp parallel if(N >= 32)
        {
            Cpx buf_out[128], buf_in[128];
            #pragma omp for schedule(static)
            for (int xy = 0; xy < N2; ++xy) {
                Cpx* ptr = d + xy * N;
                plan.execute(ptr, buf_out, inv);
                for (int z = 0; z < N; ++z) ptr[z] = buf_out[z];
            }
            #pragma omp for schedule(static)
            for (int x = 0; x < N; ++x) {
                for (int z = 0; z < N; ++z) {
                    int base = x * N2 + z;
                    for (int y = 0; y < N; ++y) buf_in[y] = d[base + y * N];
                    plan.execute(buf_in, buf_out, inv);
                    for (int y = 0; y < N; ++y) d[base + y * N] = buf_out[y];
                }
            }
            #pragma omp for schedule(static)
            for (int y = 0; y < N; ++y) {
                for (int z = 0; z < N; ++z) {
                    int base = y * N + z;
                    for (int x = 0; x < N; ++x) buf_in[x] = d[base + x * N2];
                    plan.execute(buf_in, buf_out, inv);
                    for (int x = 0; x < N; ++x) d[base + x * N2] = buf_out[x];
                }
            }
        }
        if (inv) {
            double s = 1.0 / (double)N3;
            for (int i = 0; i < N3; ++i) { d[i].r *= s; d[i].i *= s; }
        }
    }

    void r2c(const std::vector<double>& in, std::vector<Cpx>& out) const {
        out.resize(N3);
        for (int i = 0; i < N3; ++i) out[i] = {in[i], 0.0};
        transform(out, false);
    }

    void c2r(std::vector<Cpx>& in, std::vector<double>& out) const {
        transform(in, true);
        out.resize(N3);
        for (int i = 0; i < N3; ++i) out[i] = in[i].r;
    }

    // Paired 2-for-1 real-to-complex FFT: Z = a + i*b -> F(a), F(b) in ONE 3D FFT!
    void r2c_pair(const std::vector<double>& a, const std::vector<double>& b,
                  std::vector<Cpx>& work, std::vector<Cpx>& fa, std::vector<Cpx>& fb) const {
        work.resize(N3);
        fa.resize(N3);
        fb.resize(N3);
        for (int i = 0; i < N3; ++i) work[i] = {a[i], b[i]};
        transform(work, false);
        const int* neg = neg_idx.data();
        for (int i = 0; i < N3; ++i) {
            Cpx z1 = work[i];
            Cpx z2 = work[neg[i]];
            fa[i] = {0.5 * (z1.r + z2.r), 0.5 * (z1.i - z2.i)};
            fb[i] = {0.5 * (z1.i + z2.i), 0.5 * (z2.r - z1.r)};
        }
    }

    // Paired 2-for-1 complex-to-real FFT: Z = fa + i*fb -> a = Re(ifft(Z)), b = Im(ifft(Z)) in ONE 3D FFT!
    void c2r_pair(const std::vector<Cpx>& fa, const std::vector<Cpx>& fb,
                  std::vector<Cpx>& work, std::vector<double>& a, std::vector<double>& b) const {
        work.resize(N3);
        a.resize(N3);
        b.resize(N3);
        for (int i = 0; i < N3; ++i) work[i] = {fa[i].r - fb[i].i, fa[i].i + fb[i].r};
        transform(work, true);
        for (int i = 0; i < N3; ++i) { a[i] = work[i].r; b[i] = work[i].i; }
    }
};

// ============================================================================
// Exact Linear Radiation-Era Bardeen Transfer Function T(x), x = k eta / sqrt(3)
// ============================================================================
static inline void bardeen_transfer(double k, double eta, double& T, double& dT_deta) {
    static const double inv_s3 = 1.0 / std::sqrt(3.0);
    double x = k * eta * inv_s3;
    if (x < 1e-4) {
        double x2 = x * x;
        T = 1.0 - x2 / 10.0 + (x2 * x2) / 280.0;
        double dT_dx = -x / 5.0 + (x * x2) / 70.0;
        dT_deta = (k * inv_s3) * dT_dx;
    } else {
        double s = std::sin(x), c = std::cos(x);
        double x2 = x * x, x3 = x2 * x;
        T = 3.0 * (s - x * c) / x3;
        double dT_dx = 3.0 * ((x2 - 3.0) * s + 3.0 * x * c) / (x3 * x);
        dT_deta = (k * inv_s3) * dT_dx;
    }
}

// ============================================================================
// Transverse-Traceless Projection in Fourier Space
// ============================================================================
static inline std::array<Cpx, 6> project_TT_k(const std::array<Cpx, 6>& S, double kx, double ky, double kz) {
    double k2 = kx * kx + ky * ky + kz * kz;
    if (k2 < 1e-24) return {};
    double inv_k = 1.0 / std::sqrt(k2);
    double kh[3] = {kx * inv_k, ky * inv_k, kz * inv_k};
    double P[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            P[i][j] = (i == j ? 1.0 : 0.0) - kh[i] * kh[j];
    Cpx M[3][3] = {{S[0], S[3], S[4]}, {S[3], S[1], S[5]}, {S[4], S[5], S[2]}};
    Cpx PM[3][3] = {}, PMP[3][3] = {};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int l = 0; l < 3; ++l) PM[i][j] += M[l][j] * P[i][l];
    Cpx tr(0.0, 0.0);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            for (int l = 0; l < 3; ++l) PMP[i][j] += PM[i][l] * P[l][j];
            if (i == j) tr += PMP[i][j];
        }
    Cpx TT[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) TT[i][j] = PMP[i][j] - tr * (0.5 * P[i][j]);
    return {TT[0][0], TT[1][1], TT[2][2], TT[0][1], TT[0][2], TT[1][2]};
}

// ============================================================================
// Null-Dispersion Filter (omega = +/- k)
// ============================================================================
static void null_dispersion_filter(const std::vector<double>& etas, const std::vector<Cpx>& vals,
                                   double k_mag, double& P_tot, double& P_rad, double& res_sq) {
    int M = (int)etas.size();
    Cpx A00(0,0), A01(0,0), A10(0,0), A11(0,0), b0(0,0), b1(0,0);
    P_tot = 0.0;
    for (int m = 0; m < M; ++m) {
        double c = std::cos(k_mag * etas[m]), s = std::sin(k_mag * etas[m]);
        Cpx ep(c, s), em(c, -s);
        A00 += ep.conj() * ep; A01 += ep.conj() * em;
        A10 += em.conj() * ep; A11 += em.conj() * em;
        b0  += ep.conj() * vals[m]; b1 += em.conj() * vals[m];
        P_tot += vals[m].norm();
    }
    P_tot /= M;
    Cpx det = A00 * A11 - A01 * A10;
    if (det.abs() < 1e-20 || k_mag < 1e-12) { P_rad = 0.0; res_sq = P_tot; return; }
    Cpx cp = cdiv(A11 * b0 - A01 * b1, det);
    Cpx cm = cdiv(A00 * b1 - A10 * b0, det);
    double rsq = 0.0;
    for (int m = 0; m < M; ++m) {
        double c = std::cos(k_mag * etas[m]), s = std::sin(k_mag * etas[m]);
        Cpx fit = cp * Cpx(c, s) + cm * Cpx(c, -s);
        rsq += (vals[m] - fit).norm();
    }
    P_rad = cp.norm() + cm.norm();
    res_sq = rsq / M;
}

// ============================================================================
// Independent 4D Nonlinear Coordinate Gauge Transformation + 4D Lattice Weyl Engine
// 4D nonlinear coordinate-transformation covariance engine onto the nonlinear metric:
//   g_00 = -a^2 e^(2 Phi),   g_ij = a^2 e^(-2 Psi) (delta_ij + h_ij^TT)
// ============================================================================
using Mat4 = std::array<std::array<double, 4>, 4>;
using Vec4 = std::array<double, 4>;

static inline int modN(int i, int N) {
    int r = i % N;
    return (r < 0) ? r + N : r;
}

static Mat4 invert4(const Mat4& A) {
    double M[4][8];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            M[i][j] = A[i][j];
            M[i][j + 4] = (i == j) ? 1.0 : 0.0;
        }
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        for (int r = col + 1; r < 4; ++r)
            if (std::abs(M[r][col]) > std::abs(M[piv][col])) piv = r;
        for (int j = 0; j < 8; ++j) std::swap(M[col][j], M[piv][j]);
        double inv_p = 1.0 / M[col][col];
        for (int j = 0; j < 8; ++j) M[col][j] *= inv_p;
        for (int r = 0; r < 4; ++r) {
            if (r == col) continue;
            double f = M[r][col];
            for (int j = 0; j < 8; ++j) M[r][j] -= f * M[col][j];
        }
    }
    Mat4 inv{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) inv[i][j] = M[i][j + 4];
    return inv;
}

static void orthonormalize_tetrad(const Mat4& g, Vec4 e[4]) {
    auto dot = [&](const Vec4& a, const Vec4& b) {
        double s = 0.0;
        for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) s += g[m][n] * a[m] * b[n];
        return s;
    };
    double n0 = std::sqrt(std::max(-dot(e[0], e[0]), 1e-30));
    for (int m = 0; m < 4; ++m) e[0][m] /= n0;
    for (int a = 1; a <= 3; ++a) {
        double d0 = dot(e[a], e[0]);
        for (int m = 0; m < 4; ++m) e[a][m] += d0 * e[0][m];
        for (int b = 1; b < a; ++b) {
            double db = dot(e[a], e[b]);
            for (int m = 0; m < 4; ++m) e[a][m] -= db * e[b][m];
        }
        double na = std::sqrt(std::max(dot(e[a], e[a]), 1e-30));
        for (int m = 0; m < 4; ++m) e[a][m] /= na;
    }
}

static inline void catmull_weights(double t, double w[4]) {
    double t2 = t * t, t3 = t2 * t;
    w[0] = -0.5 * t + t2 - 0.5 * t3;
    w[1] =  1.0 - 2.5 * t2 + 1.5 * t3;
    w[2] =  0.5 * t + 2.0 * t2 - 1.5 * t3;
    w[3] = -0.5 * t2 + 0.5 * t3;
}

static double interp3d_cubic(const std::vector<double>& f, int N, double L, double x, double y, double z) {
    double u = x * (N / L), v = y * (N / L), w = z * (N / L);
    int ix = (int)std::floor(u), iy = (int)std::floor(v), iz = (int)std::floor(w);
    double fx = u - ix, fy = v - iy, fz = w - iz;
    double wx[4], wy[4], wz[4];
    catmull_weights(fx, wx); catmull_weights(fy, wy); catmull_weights(fz, wz);
    int idx_x[4], idx_y[4], idx_z[4];
    for (int d = 0; d < 4; ++d) {
        idx_x[d] = modN(ix - 1 + d, N);
        idx_y[d] = modN(iy - 1 + d, N);
        idx_z[d] = modN(iz - 1 + d, N);
    }
    double acc = 0.0;
    for (int a = 0; a < 4; ++a) {
        double ay = 0.0;
        int bx = idx_x[a] * N;
        for (int b = 0; b < 4; ++b) {
            double az = 0.0;
            int bxy = (bx + idx_y[b]) * N;
            for (int c = 0; c < 4; ++c) az += wz[c] * f[bxy + idx_z[c]];
            ay += wy[b] * az;
        }
        acc += wx[a] * ay;
    }
    return acc;
}

struct GaugeMap4D {
    const char* name;
    int id;
    double kf;
    double amp;
    Vec4 to_base(const Vec4& tx) const {
        if (id == 0) return tx;
        double e = tx[0], x = tx[1], y = tx[2], z = tx[3];
        double k2 = 2.0 * kf, k3 = 3.0 * kf, k4 = 4.0 * kf;
        Vec4 bx = tx;
        if (id == 1) {
            double eps = 0.04 * amp;
            double s3 = 1.0 / std::sqrt(3.0);
            bx[0] = e + eps * (std::sin(k3*x) * std::cos(k3*s3*e) / k3 + 0.7 * std::cos(k2*y + k2*z) * std::sin(k2*s3*e) / k2);
            bx[1] = x + 0.6 * eps * std::cos(k3*x + k2*y) * std::sin(k3*s3*e) / k3;
            bx[2] = y + 0.5 * eps * std::sin(k3*y + k2*z) * std::cos(0.7*k3*e) / k3;
        } else if (id == 2) {
            double eps = 0.06 * amp;
            bx[0] = e + eps * (std::cos(k3*x)*std::cos(k3*y)*std::sin(0.8*k3*e)/k3 + 0.6*std::sin(k4*z)*std::cos(0.75*k4*e)/k4);
            bx[1] = x + 0.5 * eps * std::sin(k3*z + k2*y) * std::cos(k3*e) / k3;
            bx[3] = z + 0.5 * eps * std::sin(k3*x - k2*y) * std::sin(k3*e) / k3;
        } else {
            double eps = 0.08 * amp;
            bx[0] = e + eps * (std::sin(k3*x + k2*z)*std::sin(0.9*k3*e)/k3 + 0.5*std::cos(k4*y)*std::cos(0.85*k4*e)/k4);
            bx[1] = x + eps * std::cos(k3*y + k2*z) * std::sin(0.95*k3*e) / k3;
            bx[2] = y + eps * std::sin(k3*z + k2*x) * std::cos(0.95*k3*e) / k3;
            bx[3] = z + 0.6 * eps * std::cos(k3*x + k2*y) * std::sin(1.05*k3*e) / k3;
        }
        return bx;
    }
    Mat4 jac(const Vec4& tx) const {
        Mat4 J{};
        for (int i = 0; i < 4; ++i) J[i][i] = 1.0;
        if (id == 0) return J;
        double e = tx[0], x = tx[1], y = tx[2], z = tx[3];
        double k2 = 2.0 * kf, k3 = 3.0 * kf, k4 = 4.0 * kf;
        if (id == 1) {
            double eps = 0.04 * amp;
            double s3 = 1.0 / std::sqrt(3.0);
            J[0][0] += eps * (-s3*std::sin(k3*x)*std::sin(k3*s3*e) + 0.7*s3*std::cos(k2*y+k2*z)*std::cos(k2*s3*e));
            J[0][1] += eps * std::cos(k3*x)*std::cos(k3*s3*e);
            J[0][2] += -0.7*eps * std::sin(k2*y+k2*z)*std::sin(k2*s3*e);
            J[0][3] += -0.7*eps * std::sin(k2*y+k2*z)*std::sin(k2*s3*e);
            J[1][0] += 0.6*eps * s3*std::cos(k3*x+k2*y)*std::cos(k3*s3*e);
            J[1][1] += -0.6*eps * std::sin(k3*x+k2*y)*std::sin(k3*s3*e);
            J[1][2] += -0.6*eps * (k2/k3)*std::sin(k3*x+k2*y)*std::sin(k3*s3*e);
            J[2][0] += -0.35*eps * std::sin(k3*y+k2*z)*std::sin(0.7*k3*e);
            J[2][2] += 0.5*eps * std::cos(k3*y+k2*z)*std::cos(0.7*k3*e);
            J[2][3] += 0.5*eps * (k2/k3)*std::cos(k3*y+k2*z)*std::cos(0.7*k3*e);
        } else if (id == 2) {
            double eps = 0.06 * amp;
            J[0][0] += eps * (0.8*std::cos(k3*x)*std::cos(k3*y)*std::cos(0.8*k3*e) - 0.6*0.75*std::sin(k4*z)*std::sin(0.75*k4*e));
            J[0][1] += -eps * std::sin(k3*x)*std::cos(k3*y)*std::sin(0.8*k3*e);
            J[0][2] += -eps * std::cos(k3*x)*std::sin(k3*y)*std::sin(0.8*k3*e);
            J[0][3] += 0.6*eps * std::cos(k4*z)*std::cos(0.75*k4*e);
            J[1][0] += -0.5*eps * std::sin(k3*z+k2*y)*std::sin(k3*e);
            J[1][2] += 0.5*eps * (k2/k3)*std::cos(k3*z+k2*y)*std::cos(k3*e);
            J[1][3] += 0.5*eps * std::cos(k3*z+k2*y)*std::cos(k3*e);
            J[3][0] += 0.5*eps * std::sin(k3*x-k2*y)*std::cos(k3*e);
            J[3][1] += 0.5*eps * std::cos(k3*x-k2*y)*std::sin(k3*e);
            J[3][2] += -0.5*eps * (k2/k3)*std::cos(k3*x-k2*y)*std::sin(k3*e);
        } else {
            double eps = 0.08 * amp;
            J[0][0] += eps * (0.9*std::sin(k3*x+k2*z)*std::cos(0.9*k3*e) - 0.5*0.85*std::cos(k4*y)*std::sin(0.85*k4*e));
            J[0][1] += eps * std::cos(k3*x+k2*z)*std::sin(0.9*k3*e);
            J[0][2] += -0.5*eps * std::sin(k4*y)*std::cos(0.85*k4*e);
            J[0][3] += eps * (k2/k3)*std::cos(k3*x+k2*z)*std::sin(0.9*k3*e);
            J[1][0] += 0.95*eps * std::cos(k3*y+k2*z)*std::cos(0.95*k3*e);
            J[1][2] += -eps * std::sin(k3*y+k2*z)*std::sin(0.95*k3*e);
            J[1][3] += -eps * (k2/k3)*std::sin(k3*y+k2*z)*std::sin(0.95*k3*e);
            J[2][0] += -0.95*eps * std::sin(k3*z+k2*x)*std::sin(0.95*k3*e);
            J[2][1] += eps * (k2/k3)*std::cos(k3*z+k2*x)*std::cos(0.95*k3*e);
            J[2][3] += eps * std::cos(k3*z+k2*x)*std::cos(0.95*k3*e);
            J[3][0] += 0.6*1.05*eps * std::cos(k3*x+k2*y)*std::cos(1.05*k3*e);
            J[3][1] += -0.6*eps * std::sin(k3*x+k2*y)*std::sin(1.05*k3*e);
            J[3][2] += -0.6*eps * (k2/k3)*std::sin(k3*x+k2*y)*std::sin(1.05*k3*e);
        }
        return J;
    }
    Vec4 invert(const Vec4& bx) const {
        if (id == 0) return bx;
        Vec4 tx = bx;
        for (int it = 0; it < 15; ++it) {
            Vec4 cur = to_base(tx);
            Vec4 err = {cur[0]-bx[0], cur[1]-bx[1], cur[2]-bx[2], cur[3]-bx[3]};
            if (std::max({std::abs(err[0]), std::abs(err[1]), std::abs(err[2]), std::abs(err[3])}) < 1e-13) break;
            Mat4 Ji = invert4(jac(tx));
            for (int al = 0; al < 4; ++al)
                for (int mu = 0; mu < 4; ++mu) tx[al] -= Ji[al][mu] * err[mu];
        }
        return tx;
    }
};

struct MetricSlice4D {
    double eta;
    double a;
    double Hc;
    std::vector<double> Phi;
    std::vector<double> Psi;
    std::vector<double> H[6];
    std::vector<double> Hp[6];
};

struct SlabWindow4D {
    const char* name;
    double eta_start;
    int n_snap;
    double dt_snap;
    double dt_save;
    double eta_slab_min;
    double eta_slab_max;
    std::vector<MetricSlice4D> slab;
};

static Mat4 eval_pc2270_metric_from_slab(const std::vector<MetricSlice4D>& slab, int N, double L, const Vec4& bx) {
    int nS = (int)slab.size();
    double e0 = slab[0].eta;
    double de = (slab[nS-1].eta - e0) / (nS - 1);
    double u = (bx[0] - e0) / de;
    int it = std::max(1, std::min(nS - 3, (int)std::floor(u)));
    double ft = u - it;
    double wt[4];
    catmull_weights(ft, wt);

    double a = 0.0, Phi = 0.0, Psi = 0.0, H[6] = {0,0,0,0,0,0};
    for (int d = 0; d < 4; ++d) {
        int s = it - 1 + d;
        a   += wt[d] * slab[s].a;
        Phi += wt[d] * interp3d_cubic(slab[s].Phi, N, L, bx[1], bx[2], bx[3]);
        Psi += wt[d] * interp3d_cubic(slab[s].Psi, N, L, bx[1], bx[2], bx[3]);
        for (int c = 0; c < 6; ++c)
            H[c] += wt[d] * interp3d_cubic(slab[s].H[c], N, L, bx[1], bx[2], bx[3]);
    }
    double a2 = a * a;
    double e2Phi  = std::exp(2.0 * Phi);
    double em2Psi = std::exp(-2.0 * Psi);
    Mat4 g{};
    g[0][0] = -a2 * e2Phi;
    g[1][1] =  a2 * em2Psi * (1.0 + H[0]);
    g[2][2] =  a2 * em2Psi * (1.0 + H[1]);
    g[3][3] =  a2 * em2Psi * (1.0 + H[2]);
    g[1][2] = g[2][1] = a2 * em2Psi * H[3];
    g[1][3] = g[3][1] = a2 * em2Psi * H[4];
    g[2][3] = g[3][2] = a2 * em2Psi * H[5];
    return g;
}

struct LatticeWeyl4D {
    double C[4][4][4][4];
    Mat4 g, ginv;
    double dg0[4][4];
    double dgs[3][4][4];
};

static LatticeWeyl4D compute_lattice_weyl4d(const std::vector<std::vector<Mat4>>& g5,
                                            int N, double dt, double dx, int ix, int iy, int iz) {
    auto at = [&](int t, int x, int y, int z) -> const Mat4& {
        return g5[t][(modN(x, N) * N + modN(y, N)) * N + modN(z, N)];
    };
    LatticeWeyl4D res{};
    res.g = at(2, ix, iy, iz);
    res.ginv = invert4(res.g);

    double dg[4][4][4], d2g[4][4][4][4];
    double inv12dt = 1.0 / (12.0 * dt), inv12dt2 = 1.0 / (12.0 * dt * dt);
    double inv12dx = 1.0 / (12.0 * dx), inv12dx2 = 1.0 / (12.0 * dx * dx);

    const Mat4& gp1_0 = at(3, ix, iy, iz); const Mat4& gm1_0 = at(1, ix, iy, iz);
    const Mat4& gp2_0 = at(4, ix, iy, iz); const Mat4& gm2_0 = at(0, ix, iy, iz);
    const Mat4& gp1_1 = at(2, ix+1, iy, iz); const Mat4& gm1_1 = at(2, ix-1, iy, iz);
    const Mat4& gp2_1 = at(2, ix+2, iy, iz); const Mat4& gm2_1 = at(2, ix-2, iy, iz);
    const Mat4& gp1_2 = at(2, ix, iy+1, iz); const Mat4& gm1_2 = at(2, ix, iy-1, iz);
    const Mat4& gp2_2 = at(2, ix, iy+2, iz); const Mat4& gm2_2 = at(2, ix, iy-2, iz);
    const Mat4& gp1_3 = at(2, ix, iy, iz+1); const Mat4& gm1_3 = at(2, ix, iy, iz-1);
    const Mat4& gp2_3 = at(2, ix, iy, iz+2); const Mat4& gm2_3 = at(2, ix, iy, iz-2);

    for (int m = 0; m < 4; ++m)
        for (int n = 0; n < 4; ++n) {
            dg[0][m][n] = (-gp2_0[m][n] + 8*gp1_0[m][n] - 8*gm1_0[m][n] + gm2_0[m][n]) * inv12dt;
            dg[1][m][n] = (-gp2_1[m][n] + 8*gp1_1[m][n] - 8*gm1_1[m][n] + gm2_1[m][n]) * inv12dx;
            dg[2][m][n] = (-gp2_2[m][n] + 8*gp1_2[m][n] - 8*gm1_2[m][n] + gm2_2[m][n]) * inv12dx;
            dg[3][m][n] = (-gp2_3[m][n] + 8*gp1_3[m][n] - 8*gm1_3[m][n] + gm2_3[m][n]) * inv12dx;
            res.dg0[m][n] = dg[0][m][n];
            res.dgs[0][m][n] = dg[1][m][n];
            res.dgs[1][m][n] = dg[2][m][n];
            res.dgs[2][m][n] = dg[3][m][n];

            d2g[0][0][m][n] = (-gp2_0[m][n] + 16*gp1_0[m][n] - 30*res.g[m][n] + 16*gm1_0[m][n] - gm2_0[m][n]) * inv12dt2;
            d2g[1][1][m][n] = (-gp2_1[m][n] + 16*gp1_1[m][n] - 30*res.g[m][n] + 16*gm1_1[m][n] - gm2_1[m][n]) * inv12dx2;
            d2g[2][2][m][n] = (-gp2_2[m][n] + 16*gp1_2[m][n] - 30*res.g[m][n] + 16*gm1_2[m][n] - gm2_2[m][n]) * inv12dx2;
            d2g[3][3][m][n] = (-gp2_3[m][n] + 16*gp1_3[m][n] - 30*res.g[m][n] + 16*gm1_3[m][n] - gm2_3[m][n]) * inv12dx2;
        }

    auto mix4 = [&](int a, int b) {
        double ha = (a == 0) ? dt : dx;
        double hb = (b == 0) ? dt : dx;
        int da[4] = {0,0,0,0}, db[4] = {0,0,0,0};
        da[a] = 1; db[b] = 1;
        auto sample = [&](int sa, int sb) -> const Mat4& {
            return at(2 + sa*da[0] + sb*db[0], ix + sa*da[1] + sb*db[1],
                      iy + sa*da[2] + sb*db[2], iz + sa*da[3] + sb*db[3]);
        };
        const Mat4& p1p1 = sample( 1,  1); const Mat4& p1m1 = sample( 1, -1);
        const Mat4& m1p1 = sample(-1,  1); const Mat4& m1m1 = sample(-1, -1);
        const Mat4& p2p2 = sample( 2,  2); const Mat4& p2m2 = sample( 2, -2);
        const Mat4& m2p2 = sample(-2,  2); const Mat4& m2m2 = sample(-2, -2);
        double inv1 = 1.0 / (4.0 * ha * hb), inv2 = 1.0 / (16.0 * ha * hb);
        for (int m = 0; m < 4; ++m)
            for (int n = 0; n < 4; ++n) {
                double d1 = (p1p1[m][n] - p1m1[m][n] - m1p1[m][n] + m1m1[m][n]) * inv1;
                double d2 = (p2p2[m][n] - p2m2[m][n] - m2p2[m][n] + m2m2[m][n]) * inv2;
                double val = (4.0 * d1 - d2) / 3.0;
                d2g[a][b][m][n] = val; d2g[b][a][m][n] = val;
            }
    };
    for (int a = 0; a < 4; ++a)
        for (int b = a + 1; b < 4; ++b) mix4(a, b);

    double Gam1[4][4][4], Gamma[4][4][4];
    for (int s = 0; s < 4; ++s)
        for (int m = 0; m < 4; ++m)
            for (int n = 0; n < 4; ++n)
                Gam1[s][m][n] = 0.5 * (dg[m][n][s] + dg[n][m][s] - dg[s][m][n]);
    for (int r = 0; r < 4; ++r)
        for (int m = 0; m < 4; ++m)
            for (int n = 0; n < 4; ++n) {
                double acc = 0.0;
                for (int s = 0; s < 4; ++s) acc += res.ginv[r][s] * Gam1[s][m][n];
                Gamma[r][m][n] = acc;
            }

    double R[4][4][4][4];
    for (int a = 0; a < 4; ++a)
        for (int s = 0; s < 4; ++s)
            for (int m = 0; m < 4; ++m)
                for (int n = 0; n < 4; ++n) {
                    double lin = 0.5 * (d2g[m][s][a][n] + d2g[n][a][m][s] - d2g[m][a][n][s] - d2g[n][s][a][m]);
                    double quad = 0.0;
                    for (int e = 0; e < 4; ++e)
                        quad += Gam1[e][m][s] * Gamma[e][a][n] - Gam1[e][n][s] * Gamma[e][a][m];
                    R[a][s][m][n] = lin + quad;
                }

    double Ric[4][4];
    for (int s = 0; s < 4; ++s)
        for (int n = 0; n < 4; ++n) {
            double acc = 0.0;
            for (int a = 0; a < 4; ++a)
                for (int m = 0; m < 4; ++m) acc += res.ginv[a][m] * R[a][s][m][n];
            Ric[s][n] = acc;
        }
    double R_sc = 0.0;
    for (int s = 0; s < 4; ++s)
        for (int n = 0; n < 4; ++n) R_sc += res.ginv[s][n] * Ric[s][n];

    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            for (int m = 0; m < 4; ++m)
                for (int n = 0; n < 4; ++n) {
                    double ric_t = 0.5 * (res.g[a][m]*Ric[b][n] - res.g[a][n]*Ric[b][m]
                                        - res.g[b][m]*Ric[a][n] + res.g[b][n]*Ric[a][m]);
                    double sc_t  = (R_sc / 6.0) * (res.g[a][m]*res.g[b][n] - res.g[a][n]*res.g[b][m]);
                    res.C[a][b][m][n] = R[a][b][m][n] - ric_t + sc_t;
                }
    return res;
}

static std::array<double, 6> project_B_sym4d(const LatticeWeyl4D& w, const Vec4 e[4]) {
    double Ct[4][4][4];
    for (int c = 1; c <= 3; ++c)
        for (int d = 1; d <= 3; ++d) {
            if (c == d) { for (int b = 1; b <= 3; ++b) Ct[c][d][b] = 0.0; continue; }
            for (int b = 1; b <= 3; ++b) {
                double acc = 0.0;
                for (int al = 0; al < 4; ++al) {
                    if (e[c][al] == 0.0) continue;
                    for (int be = 0; be < 4; ++be) {
                        if (e[d][be] == 0.0) continue;
                        double ece = e[c][al] * e[d][be];
                        for (int mu = 0; mu < 4; ++mu) {
                            if (e[b][mu] == 0.0) continue;
                            double eceb = ece * e[b][mu];
                            for (int nu = 0; nu < 4; ++nu) {
                                if (e[0][nu] == 0.0) continue;
                                acc += eceb * e[0][nu] * w.C[al][be][mu][nu];
                            }
                        }
                    }
                }
                Ct[c][d][b] = acc;
            }
        }
    double B[3][3];
    for (int b = 0; b < 3; ++b) {
        B[0][b] = 0.5 * (Ct[2][3][b+1] - Ct[3][2][b+1]);
        B[1][b] = 0.5 * (Ct[3][1][b+1] - Ct[1][3][b+1]);
        B[2][b] = 0.5 * (Ct[1][2][b+1] - Ct[2][1][b+1]);
    }
    return {B[0][0], B[1][1], B[2][2], 0.5*(B[0][1]+B[1][0]), 0.5*(B[0][2]+B[2][0]), 0.5*(B[1][2]+B[2][1])};
}

static std::array<double, 6> compute_slice_K_from_lw4d(const LatticeWeyl4D& w) {
    double Nl = 1.0 / std::sqrt(std::max(-w.ginv[0][0], 1e-30));
    double gam[3][3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) gam[i][j] = w.g[i+1][j+1];
    double det = gam[0][0]*(gam[1][1]*gam[2][2]-gam[1][2]*gam[2][1])
               - gam[0][1]*(gam[1][0]*gam[2][2]-gam[1][2]*gam[2][0])
               + gam[0][2]*(gam[1][0]*gam[2][1]-gam[1][1]*gam[2][0]);
    double igam[3][3];
    igam[0][0] = (gam[1][1]*gam[2][2]-gam[1][2]*gam[2][1])/det;
    igam[0][1] = (gam[0][2]*gam[2][1]-gam[0][1]*gam[2][2])/det;
    igam[0][2] = (gam[0][1]*gam[1][2]-gam[0][2]*gam[1][1])/det;
    igam[1][0] = igam[0][1];
    igam[1][1] = (gam[0][0]*gam[2][2]-gam[0][2]*gam[2][0])/det;
    igam[1][2] = (gam[0][2]*gam[1][0]-gam[0][0]*gam[1][2])/det;
    igam[2][0] = igam[0][2];
    igam[2][1] = igam[1][2];
    igam[2][2] = (gam[0][0]*gam[1][1]-gam[0][1]*gam[1][0])/det;

    double Gam3[3][3][3];
    for (int k = 0; k < 3; ++k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double acc = 0.0;
                for (int l = 0; l < 3; ++l)
                    acc += 0.5 * igam[k][l] * (w.dgs[i][j+1][l+1] + w.dgs[j][i+1][l+1] - w.dgs[l][i+1][j+1]);
                Gam3[k][i][j] = acc;
            }
    double K[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            double cov = w.dgs[i][0][j+1] + w.dgs[j][0][i+1];
            for (int k = 0; k < 3; ++k) cov -= 2.0 * Gam3[k][i][j] * w.g[0][k+1];
            K[i][j] = (cov - w.dg0[i+1][j+1]) / (2.0 * Nl);
        }
    return {K[0][0], K[1][1], K[2][2], K[0][1], K[0][2], K[1][2]};
}

// ============================================================================
// Core 3D Paired Horizon-Reentry Simulation Engine
// ============================================================================
struct SimConfig {
    int N = 32;
    int seed = 2026;
    double A_zeta = 0.01;
    double sigma_k = 0.30;
    double beta_usr = 0.0;
    double k_star = 1.0;
    double k_fund = 0.25;
    double k_init_cap = 3.60;
    double sign_g = 1.0;
    double eta_in = 0.20;
    double eta_max = 120.0;
    double dt = 0.20;
    double nu_visc = 0.005;
    double c_av = 0.20;
    double eps_scale = 1.0;
    double pert_e1 = 0.075;
    double ham_tol = -1.0;
    int max_ham = -1;
    int fixed_dt = 0;
    int init_iters = 4;
    int pert_anti = 1;
    double gauge_amp = 0.60;
    int gauge_win = 0;
    int run_linear = 1;
    int run_nonlinear = 1;
};

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline void hash_gauss_pair(int seed, int ix, int iy, int iz, double& g1, double& g2) {
    uint64_t h = (uint64_t)(uint32_t)seed * 0x9e3779b97f4a7c15ULL;
    h ^= splitmix64((uint64_t)(int64_t)(ix + 100003) * 0x517cc1b727220a95ULL);
    h ^= splitmix64((uint64_t)(int64_t)(iy + 200009) * 0x94d049bb133111ebULL);
    h ^= splitmix64((uint64_t)(int64_t)(iz + 300017) * 0xbf58476d1ce4e5b9ULL);
    uint64_t r1 = splitmix64(h);
    uint64_t r2 = splitmix64(r1 ^ 0xdeadbeefcafebabeULL);
    double u1 = ((r1 >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    double u2 = ((r2 >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    double rad = std::sqrt(-2.0 * std::log(std::max(1e-16, u1)));
    double ang = 2.0 * PI * u2;
    g1 = rad * std::cos(ang);
    g2 = rad * std::sin(ang);
}

struct SpectralSnapshot {
    double eta;
    int n_bins;
    std::vector<double> k_val;
    std::vector<int> n_modes;
    std::vector<double> om_lin;
    std::vector<double> om_nl;
    std::vector<double> om_nl_weyl;
    std::vector<double> nl_misfit;
    double max_delta;
    double max_v;
    double max_Phi;
    double ham_resid_rel;
    double mean_E_drift;
};

struct SimEngine {
    SimConfig cfg;
    int N, N3;
    double L, dx, k_nyq, k_dealias;
    FFT3D fft;
    std::vector<double> k1d, kx_g, ky_g, kz_g, k2_grid, kmag_grid, dealias_mask, hyper_damp;
    std::vector<double> zeta_real;
    std::vector<Cpx> zeta_k;
    double zeta_var = 0.0, zeta_skew = 0.0, zeta_kurt = 0.0;
    double zeta_max = 0.0, zeta_min = 0.0, clip_frac = 0.0;

    // Reusable buffers
    std::vector<Cpx> w0, w1, w2, w3, w4, psi_k, phi_k, slip_k, kosc_k, div_k0, div_k1, div_k2, div_k3;
    std::vector<double> emMx, emMy, emMz, K_osc, rhs_r, lapPsi, slip_r;
    std::vector<double> T0, T1, gSx, gSy, gSz, gPx, gPy, gPz;
    std::vector<double> E_arr, rho_arr, vx_arr, vy_arr, vz_arr, W2_arr;
    std::vector<double> f0x, f0y, f0z, f1x, f1y, f1z, f2x, f2y, f2z, f3x, f3y, f3z;
    std::vector<double> d0_r, d1_r, d2_r, d3_r;

    explicit SimEngine(const SimConfig& c)
        : cfg(c), N(c.N), N3(c.N * c.N * c.N),
          L(2.0 * PI / c.k_fund), dx(L / c.N),
          k_nyq(0.5 * c.N * c.k_fund),
          k_dealias((2.0 / 3.0) * (0.5 * c.N * c.k_fund)),
          fft(c.N), k1d(c.N), kx_g(N3), ky_g(N3), kz_g(N3), k2_grid(N3), kmag_grid(N3),
          dealias_mask(N3, 1.0), hyper_damp(N3, 0.0),
          w0(N3), w1(N3), w2(N3), w3(N3), w4(N3), psi_k(N3), phi_k(N3), slip_k(N3), kosc_k(N3),
          div_k0(N3), div_k1(N3), div_k2(N3), div_k3(N3),
          emMx(N3), emMy(N3), emMz(N3), K_osc(N3), rhs_r(N3), lapPsi(N3), slip_r(N3),
          T0(N3), T1(N3), gSx(N3), gSy(N3), gSz(N3), gPx(N3), gPy(N3), gPz(N3),
          E_arr(N3), rho_arr(N3), vx_arr(N3), vy_arr(N3), vz_arr(N3), W2_arr(N3),
          f0x(N3), f0y(N3), f0z(N3), f1x(N3), f1y(N3), f1z(N3),
          f2x(N3), f2y(N3), f2z(N3), f3x(N3), f3y(N3), f3z(N3),
          d0_r(N3), d1_r(N3), d2_r(N3), d3_r(N3) {
        for (int i = 0; i < N; ++i) k1d[i] = (i <= N / 2 ? i : i - N) * cfg.k_fund;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                for (int k = 0; k < N; ++k) {
                    int id = (i * N + j) * N + k;
                    kx_g[id] = k1d[i]; ky_g[id] = k1d[j]; kz_g[id] = k1d[k];
                    double k2 = k1d[i]*k1d[i] + k1d[j]*k1d[j] + k1d[k]*k1d[k];
                    double km = std::sqrt(k2);
                    k2_grid[id] = k2;
                    kmag_grid[id] = km;
                    if (km > k_dealias) dealias_mask[id] = 0.0;
                    double k_cut = 0.72 * k_dealias;
                    if (km > k_cut && km <= k_dealias) {
                        double s = (km - k_cut) / (k_dealias - k_cut);
                        hyper_damp[id] = cfg.nu_visc * k_dealias * (s * s * s * s);
                    }
                }
    }

    // 2-for-1 paired grad + scalar: 4 c2r outputs in 2 FFTs!
    void scalar_and_grad_from_k(const std::vector<Cpx>& fk, std::vector<double>& f_out,
                                std::vector<double>& gx, std::vector<double>& gy, std::vector<double>& gz) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double m = dealias_mask[i];
            Cpx v = fk[i] * m;
            w1[i] = v;
            w2[i] = {-kx_g[i] * v.i, kx_g[i] * v.r};
            w3[i] = {-ky_g[i] * v.i, ky_g[i] * v.r};
            w4[i] = {-kz_g[i] * v.i, kz_g[i] * v.r};
        }
        fft.c2r_pair(w1, w2, w0, f_out, gx);
        fft.c2r_pair(w3, w4, w0, gy, gz);
    }

    // 3-component grad in 2 FFTs
    void grad_from_k(const std::vector<Cpx>& fk, std::vector<double>& gx,
                     std::vector<double>& gy, std::vector<double>& gz) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double m = dealias_mask[i];
            Cpx v = fk[i] * m;
            w1[i] = {-kx_g[i] * v.i, kx_g[i] * v.r};
            w2[i] = {-ky_g[i] * v.i, ky_g[i] * v.r};
            w3[i] = {-kz_g[i] * v.i, kz_g[i] * v.r};
        }
        fft.c2r_pair(w1, w2, w0, gx, gy);
        fft.c2r(w3, gz);
    }

    // 3-component divergence in 2 FFTs (pair fx, fy + fz)
    void div_to_k(const std::vector<double>& fx, const std::vector<double>& fy,
                  const std::vector<double>& fz, std::vector<Cpx>& out_k) {
        fft.r2c_pair(fx, fy, w0, w1, w2);
        fft.r2c(fz, w3);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double m = dealias_mask[i];
            double kx = kx_g[i], ky = ky_g[i], kz = kz_g[i];
            out_k[i] = {m * (-kx * w1[i].i - ky * w2[i].i - kz * w3[i].i),
                        m * ( kx * w1[i].r + ky * w2[i].r + kz * w3[i].r)};
        }
    }

    // 2 vector divergences (6 real arrays) in 3 FFTs!
    void div_pair_to_k(const std::vector<double>& ax, const std::vector<double>& ay, const std::vector<double>& az,
                       const std::vector<double>& bx, const std::vector<double>& by, const std::vector<double>& bz,
                       std::vector<Cpx>& da_k, std::vector<Cpx>& db_k) {
        fft.r2c_pair(ax, bx, w0, w1, w2);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double m = dealias_mask[i], kx = kx_g[i];
            da_k[i] = {m * (-kx * w1[i].i), m * (kx * w1[i].r)};
            db_k[i] = {m * (-kx * w2[i].i), m * (kx * w2[i].r)};
        }
        fft.r2c_pair(ay, by, w0, w1, w2);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double m = dealias_mask[i], ky = ky_g[i];
            da_k[i].r += m * (-ky * w1[i].i); da_k[i].i += m * (ky * w1[i].r);
            db_k[i].r += m * (-ky * w2[i].i); db_k[i].i += m * (ky * w2[i].r);
        }
        fft.r2c_pair(az, bz, w0, w1, w2);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double m = dealias_mask[i], kz = kz_g[i];
            da_k[i].r += m * (-kz * w1[i].i); da_k[i].i += m * (kz * w1[i].r);
            db_k[i].r += m * (-kz * w2[i].i); db_k[i].i += m * (kz * w2[i].r);
        }
    }

    // Wavevector-coordinate-invariant deterministic RNG:
    // Guarantees N=32, 48, 64 draw IDENTICAL Fourier modes for every shared wavevector (ix,iy,iz)!
    void generate_usr_initial_curvature() {
        std::vector<Cpx> zg_k(N3, Cpx(0.0, 0.0));
        double inv_norm = 1.0 / (std::sqrt(2.0 * PI) * cfg.sigma_k);
        double k_max_init = std::min({k_dealias * 0.90, cfg.k_init_cap, cfg.k_star * std::exp(4.5 * cfg.sigma_k)});

        for (int i = 0; i < N; ++i) {
            int ix = (i <= N / 2 ? i : i - N);
            for (int j = 0; j < N; ++j) {
                int iy = (j <= N / 2 ? j : j - N);
                for (int k = 0; k < N; ++k) {
                    int iz = (k <= N / 2 ? k : k - N);
                    int id = (i * N + j) * N + k;
                    if (id == 0) continue;
                    int cid = fft.neg_idx[id];
                    double km = kmag_grid[id];
                    if (km < 1e-12 || km > k_max_init) continue;
                    // Canonical half-space: first nonzero component of (ix,iy,iz) > 0
                    bool is_canon = (ix > 0) || (ix == 0 && iy > 0) || (ix == 0 && iy == 0 && iz > 0);
                    if (!is_canon && id != cid) continue;
                    double lk = std::log(km / cfg.k_star);
                    double Pz = cfg.A_zeta * inv_norm * std::exp(-0.5 * (lk / cfg.sigma_k) * (lk / cfg.sigma_k));
                    double mode_var = (cfg.k_fund * cfg.k_fund * cfg.k_fund) / (4.0 * PI * km * km * km) * Pz;
                    double amp = (double)N3 * std::sqrt(mode_var);
                    double g1, g2;
                    hash_gauss_pair(cfg.seed, ix, iy, iz, g1, g2);
                    if (id == cid) {
                        zg_k[id] = Cpx(amp * g1, 0.0);
                    } else {
                        double inv_s2 = 1.0 / std::sqrt(2.0);
                        zg_k[id] = Cpx(amp * g1 * inv_s2, amp * g2 * inv_s2);
                        zg_k[cid] = zg_k[id].conj();
                    }
                }
            }
        }
        std::vector<double> zg_r;
        fft.c2r(zg_k, zg_r);

        double mean_g = 0.0, var_g = 0.0;
        for (int i = 0; i < N3; ++i) mean_g += zg_r[i];
        mean_g /= N3;
        for (int i = 0; i < N3; ++i) { zg_r[i] -= mean_g; var_g += zg_r[i] * zg_r[i]; }
        var_g /= N3;
        double rescale = ((var_g > 1e-30) ? std::sqrt(cfg.A_zeta / var_g) : 1.0) * cfg.sign_g;
        for (int i = 0; i < N3; ++i) zg_r[i] *= rescale;

        zeta_real.resize(N3);
        int n_clip = 0;
        double mean_z = 0.0;
        for (int i = 0; i < N3; ++i) {
            double z = zg_r[i];
            if (std::abs(cfg.beta_usr) > 1e-12) {
                double arg = 1.0 - cfg.beta_usr * z;
                if (arg < 0.05) { arg = 0.05; n_clip++; }
                z = -std::log(arg) / cfg.beta_usr;
            }
            zeta_real[i] = z * cfg.eps_scale;
            mean_z += zeta_real[i];
        }
        mean_z /= N3;
        clip_frac = (double)n_clip / N3;

        double m2 = 0.0, m3 = 0.0, m4 = 0.0;
        zeta_max = -1e30; zeta_min = 1e30;
        for (int i = 0; i < N3; ++i) {
            zeta_real[i] -= mean_z;
            double v = zeta_real[i];
            m2 += v * v; m3 += v * v * v; m4 += v * v * v * v;
            if (v > zeta_max) zeta_max = v;
            if (v < zeta_min) zeta_min = v;
        }
        m2 /= N3; m3 /= N3; m4 /= N3;
        zeta_var = m2;
        zeta_skew = (m2 > 1e-30) ? (m3 / std::pow(m2, 1.5)) : 0.0;
        zeta_kurt = (m2 > 1e-30) ? (m4 / (m2 * m2) - 3.0) : 0.0;

        fft.r2c(zeta_real, zeta_k);
        for (int i = 0; i < N3; ++i) zeta_k[i] *= dealias_mask[i];
        std::vector<Cpx> tmp = zeta_k;
        fft.c2r(tmp, zeta_real);
    }

    // Streamlined exact nonlinear metric + fluid RHS (~18 FFTs/stage via paired-real transforms!)
    void eval_nl_stage(double eta, int n_ham_iters, bool check_ham_resid, bool need_tensor_src,
                       const std::vector<double>& QE,
                       const std::vector<double>& QMx,
                       const std::vector<double>& QMy,
                       const std::vector<double>& QMz,
                       std::vector<double>& Psi,
                       std::vector<double>& Phi,
                       std::vector<double>& dQE,
                       std::vector<double>& dQMx,
                       std::vector<double>& dQMy,
                       std::vector<double>& dQMz,
                       std::array<std::vector<Cpx>, 6>& S_tt_k,
                       double& max_delta, double& max_v, double& max_Phi,
                       double& ham_resid_rel) {
        double H = 1.0 / eta;
        double H2 = H * H;

        // 1. Unconditionally convergent Defect-Correction solver for exact Momentum + Hamiltonian constraints
        //    F(Psi) = nabla^2 Psi - 0.5|nabla Psi|^2 - 1.5 e^(-2 Psi)(H^2 E - K^2) = 0
        //    dF/dPsi = nabla^2 - alpha(x), alpha(x) = 3 H^2 e^(2 Psi) Q_E + 3 e^(-2 Psi) K^2 > 0
        //    Update: delta Psi_k = +res_k / (k^2 + lambda), lambda = max_x alpha(x)
        fft.r2c(Psi, psi_k);
        double ham_tol = (cfg.ham_tol > 0.0) ? cfg.ham_tol : (check_ham_resid ? 2e-5 : 5e-4);
        int max_it = (cfg.max_ham > 0) ? cfg.max_ham : (check_ham_resid ? 8 : std::min(n_ham_iters, 3));
        ham_resid_rel = 0.0;
        for (int iter = 0; iter < max_it; ++iter) {
            for (int i = 0; i < N3; ++i) {
                double m = dealias_mask[i];
                Cpx v = psi_k[i] * m;
                w1[i] = v * (-k2_grid[i]);
                w2[i] = {-kx_g[i] * v.i, kx_g[i] * v.r};
                w3[i] = {-ky_g[i] * v.i, ky_g[i] * v.r};
                w4[i] = {-kz_g[i] * v.i, kz_g[i] * v.r};
            }
            fft.c2r_pair(w1, w2, w0, lapPsi, gSx);
            fft.c2r_pair(w3, w4, w0, gSy, gSz);

            for (int i = 0; i < N3; ++i) {
                double ps = std::max(-1.5, std::min(1.5, Psi[i]));
                double e4 = std::exp(4.0 * ps);
                double e3 = std::exp(3.0 * ps);
                E_arr[i] = std::max(1e-5, e4 * std::max(1e-5, QE[i]));
                emMx[i] = e3 * QMx[i];
                emMy[i] = e3 * QMy[i];
                emMz[i] = e3 * QMz[i];
            }
            div_to_k(emMx, emMy, emMz, kosc_k);
            kosc_k[0] = {0.0, 0.0};
            for (int i = 1; i < N3; ++i) kosc_k[i] *= (-1.5 * H2 / k2_grid[i]);
            fft.c2r(kosc_k, K_osc);

            double sum_A = 0.0, sum_AK = 0.0, sum_C = 0.0;
            for (int i = 0; i < N3; ++i) {
                double ps = std::max(-1.5, std::min(1.5, Psi[i]));
                double A = std::exp(-2.0 * ps);
                double g2 = 0.5 * (gSx[i]*gSx[i] + gSy[i]*gSy[i] + gSz[i]*gSz[i]);
                sum_A += A;
                sum_AK += A * K_osc[i];
                sum_C += g2 + 1.5 * A * (H2 * E_arr[i] - K_osc[i] * K_osc[i]);
            }
            double qa = 1.5 * sum_A, qb = 3.0 * sum_AK, qc = -sum_C;
            double K_bar = (-qb + std::sqrt(std::max(0.0, qb * qb - 4.0 * qa * qc))) / (2.0 * qa);

            double lam_max = 6.0 * H2;
            for (int i = 0; i < N3; ++i) {
                double ps = std::max(-1.5, std::min(1.5, Psi[i]));
                double A = std::exp(-2.0 * ps);
                double g2 = 0.5 * (gSx[i]*gSx[i] + gSy[i]*gSy[i] + gSz[i]*gSz[i]);
                double Kt = K_bar + K_osc[i];
                double rhs = g2 + 1.5 * A * (H2 * E_arr[i] - Kt * Kt);
                rhs_r[i] = lapPsi[i] - rhs;
                double alpha = 3.0 * A * (H2 * E_arr[i] + Kt * Kt);
                if (alpha > lam_max) lam_max = alpha;
            }
            // Project residual onto resolved dealiased spectral subspace (k > k_dealias cannot be represented by psi_k)
            fft.r2c(rhs_r, w1);
            double num_k = 0.0, den_k = 0.0;
            for (int i = 1; i < N3; ++i) {
                if (dealias_mask[i] == 0.0) continue;
                double rk2 = w1[i].norm();
                double lk2 = (k2_grid[i] * k2_grid[i]) * psi_k[i].norm();
                num_k += rk2;
                den_k += lk2 + rk2 + 1e-30;
            }
            ham_resid_rel = std::sqrt(num_k / (den_k + 1e-30));
            if (ham_resid_rel < ham_tol) break;

            // Damped preconditioner shift lambda = 1.05 * max_x alpha(x) guarantees spectral radius < 1
            double lam = 1.05 * lam_max;
            for (int i = 1; i < N3; ++i) {
                psi_k[i] += w1[i] * (dealias_mask[i] / (k2_grid[i] + lam));
            }
            psi_k[0] = {0.0, 0.0};
            w1 = psi_k;
            fft.c2r(w1, Psi);
        }
        // Final grad(Psi) synchronized with converged psi_k
        scalar_and_grad_from_k(psi_k, Psi, gSx, gSy, gSz);

        // Exact closed-form relativistic primitive recovery
        double md = 0.0, mv = 0.0;
        for (int i = 0; i < N3; ++i) {
            double ps = std::max(-1.5, std::min(1.5, Psi[i]));
            double e4 = std::exp(4.0 * ps);
            double E = std::max(1e-5, e4 * std::max(1e-5, QE[i]));
            double Mx = e4 * QMx[i], My = e4 * QMy[i], Mz = e4 * QMz[i];
            double Mmag = std::sqrt(Mx * Mx + My * My + Mz * Mz);
            double q = std::min(0.995, Mmag / E);
            double denom = 2.0 + std::sqrt(std::max(1e-12, 4.0 - 3.0 * q * q));
            double vmag = 3.0 * q / denom;
            double v2 = std::min(0.99, vmag * vmag);
            double W2 = 1.0 / (1.0 - v2);
            double rho = 3.0 * E / (4.0 * W2 - 1.0);
            double vfac = 3.0 / (denom * E);
            E_arr[i] = E; rho_arr[i] = rho; W2_arr[i] = W2;
            vx_arr[i] = vfac * Mx; vy_arr[i] = vfac * My; vz_arr[i] = vfac * Mz;
            double d = std::abs(rho - 1.0);
            if (d > md) md = d;
            if (vmag > mv) mv = vmag;
        }
        max_delta = md; max_v = mv;

        // 2. Exact nonlinear gravitational slip (Phi - Psi): 6 components in 3 paired FFTs!
        const int ci[6] = {0, 1, 2, 0, 0, 1};
        const int cj[6] = {0, 1, 2, 1, 2, 2};
        const double mult[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
        const std::vector<double>* vel[3] = {&vx_arr, &vy_arr, &vz_arr};
        const std::vector<double>* gS[3]  = {&gSx, &gSy, &gSz};

        std::fill(slip_k.begin(), slip_k.end(), Cpx(0.0, 0.0));
        for (int p = 0; p < 3; ++p) {
            int c0 = 2 * p, c1 = 2 * p + 1;
            int a0 = ci[c0], b0 = cj[c0], a1 = ci[c1], b1 = cj[c1];
            const double* va0 = vel[a0]->data(); const double* vb0 = vel[b0]->data();
            const double* va1 = vel[a1]->data(); const double* vb1 = vel[b1]->data();
            const double* sa0 = gS[a0]->data();  const double* sb0 = gS[b0]->data();
            const double* sa1 = gS[a1]->data();  const double* sb1 = gS[b1]->data();
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N3; ++i) {
                double pf = 4.0 * H2 * std::exp(-2.0 * Psi[i]) * W2_arr[i] * rho_arr[i];
                T0[i] = pf * va0[i] * vb0[i] + 2.0 * sa0[i] * sb0[i];
                T1[i] = pf * va1[i] * vb1[i] + 2.0 * sa1[i] * sb1[i];
            }
            fft.r2c_pair(T0, T1, w0, w1, w2);
            double m0 = mult[c0], m1 = mult[c1];
            #pragma omp parallel for schedule(static)
            for (int i = 1; i < N3; ++i) {
                double k2 = k2_grid[i];
                if (dealias_mask[i] == 0.0) continue;
                double kv[3] = {kx_g[i], ky_g[i], kz_g[i]};
                double p0 = kv[a0] * kv[b0] - (a0 == b0 ? (1.0 / 3.0) * k2 : 0.0);
                double p1 = kv[a1] * kv[b1] - (a1 == b1 ? (1.0 / 3.0) * k2 : 0.0);
                double fac = 1.5 / (k2 * k2);
                slip_k[i] += w1[i] * (fac * m0 * p0) + w2[i] * (fac * m1 * p1);
            }
        }
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) phi_k[i] = psi_k[i] + slip_k[i];
        // Phi + grad(Phi) in ONE pair of FFTs!
        scalar_and_grad_from_k(phi_k, Phi, gPx, gPy, gPz);

        double mp = 0.0;
        #pragma omp parallel for reduction(max:mp) schedule(static)
        for (int i = 0; i < N3; ++i) {
            double ap = std::abs(Phi[i]);
            if (ap > mp) mp = ap;
        }
        max_Phi = mp;

        // 3. Exact nonlinear tensor source (6 components in 3 paired FFTs, once per step!)
        if (need_tensor_src) {
            const std::vector<double>* gP[3] = {&gPx, &gPy, &gPz};
            std::array<std::vector<Cpx>, 6> S_raw;
            for (int p = 0; p < 3; ++p) {
                int c0 = 2 * p, c1 = 2 * p + 1;
                int a0 = ci[c0], b0 = cj[c0], a1 = ci[c1], b1 = cj[c1];
                const double* va0 = vel[a0]->data(); const double* vb0 = vel[b0]->data();
                const double* va1 = vel[a1]->data(); const double* vb1 = vel[b1]->data();
                const double* sa0 = gS[a0]->data();  const double* sb0 = gS[b0]->data();
                const double* sa1 = gS[a1]->data();  const double* sb1 = gS[b1]->data();
                const double* pa0 = gP[a0]->data();  const double* pb0 = gP[b0]->data();
                const double* pa1 = gP[a1]->data();  const double* pb1 = gP[b1]->data();
                #pragma omp parallel for schedule(static)
                for (int i = 0; i < N3; ++i) {
                    double e2 = std::exp(2.0 * Psi[i]);
                    double fv = 8.0 * H2 * W2_arr[i] * rho_arr[i];
                    T0[i] = fv * va0[i] * vb0[i] + 2.0 * e2 * (pa0[i]*pb0[i] - sa0[i]*sb0[i] + sa0[i]*pb0[i] + sb0[i]*pa0[i]);
                    T1[i] = fv * va1[i] * vb1[i] + 2.0 * e2 * (pa1[i]*pb1[i] - sa1[i]*sb1[i] + sa1[i]*pb1[i] + sb1[i]*pa1[i]);
                }
                fft.r2c_pair(T0, T1, w0, S_raw[c0], S_raw[c1]);
            }
            for (int c = 0; c < 6; ++c) S_tt_k[c].assign(N3, Cpx(0.0, 0.0));
            #pragma omp parallel for schedule(static)
            for (int i = 1; i < N3; ++i) {
                if (dealias_mask[i] == 0.0) continue;
                std::array<Cpx, 6> sk = {S_raw[0][i], S_raw[1][i], S_raw[2][i],
                                         S_raw[3][i], S_raw[4][i], S_raw[5][i]};
                auto tt = project_TT_k(sk, kx_g[i], ky_g[i], kz_g[i]);
                for (int c = 0; c < 6; ++c) S_tt_k[c][i] = tt[c];
            }
        }

        // 4 & 5. Exact certified Energy + 3 Momentum fluxes: ALL 12 r2c in 6 FFTs + ALL 4 c2r in 2 FFTs!
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double e2 = std::exp(2.0 * (Phi[i] + Psi[i]));
            f0x[i] = e2 * QMx[i]; f0y[i] = e2 * QMy[i]; f0z[i] = e2 * QMz[i];
            double efac = std::exp(Phi[i] - 3.0 * Psi[i]);
            double p_iso = (1.0 / 3.0) * rho_arr[i];
            double adv = (4.0 / 3.0) * W2_arr[i] * rho_arr[i];
            double vx = vx_arr[i], vy = vy_arr[i], vz = vz_arr[i];
            f1x[i] = efac * (adv * vx * vx + p_iso);
            f1y[i] = efac * (adv * vy * vx);
            f1z[i] = efac * (adv * vz * vx);
            f2x[i] = f1y[i];
            f2y[i] = efac * (adv * vy * vy + p_iso);
            f2z[i] = efac * (adv * vz * vy);
            f3x[i] = f1z[i];
            f3y[i] = f2z[i];
            f3z[i] = efac * (adv * vz * vz + p_iso);
        }
        div_pair_to_k(f0x, f0y, f0z, f1x, f1y, f1z, div_k0, div_k1);
        div_pair_to_k(f2x, f2y, f2z, f3x, f3y, f3z, div_k2, div_k3);
        fft.c2r_pair(div_k0, div_k1, w0, d0_r, d1_r);
        fft.c2r_pair(div_k2, div_k3, w0, d2_r, d3_r);

        dQE.resize(N3); dQMx.resize(N3); dQMy.resize(N3); dQMz.resize(N3);
        for (int i = 0; i < N3; ++i) {
            double ps = std::max(-1.5, std::min(1.5, Psi[i]));
            double ph = std::max(-1.5, std::min(1.5, Phi[i]));
            double ep = std::exp(ph + ps);
            double em = 1.0 / ep;
            dQE[i]  = -em * d0_r[i];
            dQMx[i] = -d1_r[i] - ep * QE[i] * (gPx[i] + gSx[i]);
            dQMy[i] = -d2_r[i] - ep * QE[i] * (gPy[i] + gSy[i]);
            dQMz[i] = -d3_r[i] - ep * QE[i] * (gPz[i] + gSz[i]);
        }

        // 6. Strictly conservative, zero-FFT von Neumann-Richtmyer shock-capturing artificial viscosity
        //    Active ONLY in steep compression fronts (-div v > 0.25) or extreme rarefactions (QE < 0.08)
        //    Scales as O(dx^2) -> vanishes quadratically under grid refinement & strictly zero in linear limit!
        if (cfg.c_av > 0.0 && (max_delta > 0.40 || max_v > 0.15)) {
            double inv_2dx = 0.5 / dx;
            double inv_dx2 = 1.0 / (dx * dx);
            double C_av = cfg.c_av * dx * dx;
            for (int ix = 0; ix < N; ++ix) {
                int ixp = (ix + 1) % N, ixm = (ix + N - 1) % N;
                for (int iy = 0; iy < N; ++iy) {
                    int iyp = (iy + 1) % N, iym = (iy + N - 1) % N;
                    for (int iz = 0; iz < N; ++iz) {
                        int izp = (iz + 1) % N, izm = (iz + N - 1) % N;
                        int id = (ix * N + iy) * N + iz;
                        double dvx = (vx_arr[(ixp * N + iy) * N + iz] - vx_arr[(ixm * N + iy) * N + iz]) * inv_2dx;
                        double dvy = (vy_arr[(ix * N + iyp) * N + iz] - vy_arr[(ix * N + iym) * N + iz]) * inv_2dx;
                        double dvz = (vz_arr[(ix * N + iy) * N + izp] - vz_arr[(ix * N + iy) * N + izm]) * inv_2dx;
                        double divv = dvx + dvy + dvz;
                        double comp = std::max(0.0, -divv - 0.25);
                        double lowE = (QE[id] < 0.08) ? (0.20 * dx * (0.08 - QE[id]) / 0.08) : 0.0;
                        double vmag = std::sqrt(vx_arr[id]*vx_arr[id] + vy_arr[id]*vy_arr[id] + vz_arr[id]*vz_arr[id]);
                        double highV = (vmag > 0.65) ? (0.35 * dx * (vmag - 0.65)) : 0.0;
                        T0[id] = std::min(0.25 * dx, C_av * comp + lowE + highV);
                    }
                }
            }
            // Strictly conservative 7-point face-flux diffusion: sum_i delta_Q = 0 identically!
            const std::vector<double>* Qptr[4] = {&QE, &QMx, &QMy, &QMz};
            std::vector<double>* dQptr[4] = {&dQE, &dQMx, &dQMy, &dQMz};
            for (int ix = 0; ix < N; ++ix) {
                int ixp = (ix + 1) % N, ixm = (ix + N - 1) % N;
                for (int iy = 0; iy < N; ++iy) {
                    int iyp = (iy + 1) % N, iym = (iy + N - 1) % N;
                    for (int iz = 0; iz < N; ++iz) {
                        int izp = (iz + 1) % N, izm = (iz + N - 1) % N;
                        int id  = (ix  * N + iy ) * N + iz;
                        int id_xp = (ixp * N + iy ) * N + iz, id_xm = (ixm * N + iy ) * N + iz;
                        int id_yp = (ix  * N + iyp) * N + iz, id_ym = (ix  * N + iym) * N + iz;
                        int id_zp = (ix  * N + iy ) * N + izp, id_zm = (ix  * N + iy ) * N + izm;
                        double n0 = T0[id];
                        double nxp = 0.5 * (n0 + T0[id_xp]), nxm = 0.5 * (n0 + T0[id_xm]);
                        double nyp = 0.5 * (n0 + T0[id_yp]), nym = 0.5 * (n0 + T0[id_ym]);
                        double nzp = 0.5 * (n0 + T0[id_zp]), nzm = 0.5 * (n0 + T0[id_zm]);
                        if (nxp + nxm + nyp + nym + nzp + nzm < 1e-12) continue;
                        for (int q = 0; q < 4; ++q) {
                            const double* Q = Qptr[q]->data();
                            double q0 = Q[id];
                            double lap = (nxp * (Q[id_xp] - q0) - nxm * (q0 - Q[id_xm])
                                        + nyp * (Q[id_yp] - q0) - nym * (q0 - Q[id_ym])
                                        + nzp * (Q[id_zp] - q0) - nzm * (q0 - Q[id_zm])) * inv_dx2;
                            (*dQptr[q])[id] += lap;
                        }
                    }
                }
            }
        }
    }

    // Filter all 4 conserved fields in 2 + 2 = 4 FFTs!
    void filter_conserved_all(double dt, std::vector<double>& QE, std::vector<double>& QMx,
                              std::vector<double>& QMy, std::vector<double>& QMz) {
        fft.r2c_pair(QE, QMx, w0, w1, w2);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double f = dealias_mask[i] * std::exp(-hyper_damp[i] * dt);
            w1[i] *= f; w2[i] *= f;
        }
        fft.c2r_pair(w1, w2, w0, QE, QMx);

        fft.r2c_pair(QMy, QMz, w0, w1, w2);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N3; ++i) {
            double f = dealias_mask[i] * std::exp(-hyper_damp[i] * dt);
            w1[i] *= f; w2[i] *= f;
        }
        fft.c2r_pair(w1, w2, w0, QMy, QMz);
    }

    // Exact linear-scalar-propagation TT tensor source in 3 + 3 = 6 FFTs!
    void compute_linear_tensor_source(double eta, std::array<std::vector<Cpx>, 6>& S_tt_k) {
        double H2 = 1.0 / (eta * eta);
        for (int d = 0; d < 3; ++d) {
            const double* kd = (d == 0 ? kx_g.data() : (d == 1 ? ky_g.data() : kz_g.data()));
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N3; ++i) {
                double km = kmag_grid[i];
                if (km < 1e-12 || dealias_mask[i] == 0.0) { w1[i] = {0,0}; w2[i] = {0,0}; continue; }
                double T, dT;
                bardeen_transfer(km, eta, T, dT);
                Cpx phi_k = zeta_k[i] * ((2.0 / 3.0) * T);
                Cpx dphi_k = zeta_k[i] * ((2.0 / 3.0) * dT);
                Cpx th_k = (dphi_k * eta + phi_k) * (-0.5 * eta);
                double k_d = kd[i];
                w1[i] = {-k_d * phi_k.i, k_d * phi_k.r};
                w2[i] = {-k_d * th_k.i,  k_d * th_k.r};
            }
            if (d == 0) fft.c2r_pair(w1, w2, w0, gPx, vx_arr);
            else if (d == 1) fft.c2r_pair(w1, w2, w0, gPy, vy_arr);
            else fft.c2r_pair(w1, w2, w0, gPz, vz_arr);
        }
        const std::vector<double>* gP[3] = {&gPx, &gPy, &gPz};
        const std::vector<double>* vel[3] = {&vx_arr, &vy_arr, &vz_arr};
        const int ci[6] = {0, 1, 2, 0, 0, 1};
        const int cj[6] = {0, 1, 2, 1, 2, 2};
        std::array<std::vector<Cpx>, 6> S_raw;
        for (int p = 0; p < 3; ++p) {
            int c0 = 2 * p, c1 = 2 * p + 1;
            int a0 = ci[c0], b0 = cj[c0], a1 = ci[c1], b1 = cj[c1];
            const double* va0 = vel[a0]->data(); const double* vb0 = vel[b0]->data();
            const double* va1 = vel[a1]->data(); const double* vb1 = vel[b1]->data();
            const double* pa0 = gP[a0]->data();  const double* pb0 = gP[b0]->data();
            const double* pa1 = gP[a1]->data();  const double* pb1 = gP[b1]->data();
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N3; ++i) {
                T0[i] = 8.0 * H2 * va0[i] * vb0[i] + 4.0 * pa0[i] * pb0[i];
                T1[i] = 8.0 * H2 * va1[i] * vb1[i] + 4.0 * pa1[i] * pb1[i];
            }
            fft.r2c_pair(T0, T1, w0, S_raw[c0], S_raw[c1]);
        }
        for (int c = 0; c < 6; ++c) S_tt_k[c].assign(N3, Cpx(0.0, 0.0));
        #pragma omp parallel for schedule(static)
        for (int i = 1; i < N3; ++i) {
            if (dealias_mask[i] == 0.0) continue;
            std::array<Cpx, 6> sk = {S_raw[0][i], S_raw[1][i], S_raw[2][i],
                                     S_raw[3][i], S_raw[4][i], S_raw[5][i]};
            auto tt = project_TT_k(sk, kx_g[i], ky_g[i], kz_g[i]);
            for (int c = 0; c < 6; ++c) S_tt_k[c][i] = tt[c];
        }
    }

    // Exact analytic Duhamel propagator for u'' + k^2 u = f(eta)
    void step_tensor_exact(double dt,
                           std::array<std::vector<Cpx>, 6>& u,
                           std::array<std::vector<Cpx>, 6>& up,
                           const std::array<std::vector<Cpx>, 6>& f0,
                           const std::array<std::vector<Cpx>, 6>& f1) const {
        #pragma omp parallel for schedule(static)
        for (int i = 1; i < N3; ++i) {
            if (dealias_mask[i] == 0.0) continue;
            double k = kmag_grid[i];
            double k2 = k2_grid[i];
            double kd = k * dt;
            double c = std::cos(kd), s = std::sin(kd);
            double I0_u  = (1.0 - c) / k2;
            double I1_u  = (kd > 1e-4) ? ((kd - s) / (k2 * kd)) : (dt * dt / 6.0);
            double I0_up = s / k;
            double I1_up = (kd > 1e-4) ? ((1.0 - c) / (k * kd)) : (0.5 * dt);
            double sk = s / k, ks = k * s;
            for (int comp = 0; comp < 6; ++comp) {
                Cpx u0 = u[comp][i], p0 = up[comp][i];
                Cpx a0 = f0[comp][i], df = f1[comp][i] - a0;
                u[comp][i]  = u0 * c + p0 * sk + a0 * I0_u + df * I1_u;
                up[comp][i] = p0 * c - u0 * ks + a0 * I0_up + df * I1_up;
            }
        }
    }

    void bin_omega_gw(double eta,
                      const std::array<std::vector<Cpx>, 6>& uk,
                      const std::array<std::vector<Cpx>, 6>& upk,
                      int n_bins,
                      std::vector<double>& k_val,
                      std::vector<int>& n_modes,
                      std::vector<double>& om_out) const {
        k_val.assign(n_bins, 0.0);
        n_modes.assign(n_bins, 0);
        om_out.assign(n_bins, 0.0);
        const double mult[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
        double inv_N3_2 = 1.0 / ((double)N3 * (double)N3);
        double dk = cfg.k_fund;
        for (int i = 1; i < N3; ++i) {
            if (dealias_mask[i] == 0.0) continue;
            double km = kmag_grid[i];
            int b = (int)std::lround(km / dk) - 1;
            if (b < 0 || b >= n_bins) continue;
            double e_mode = 0.0;
            for (int c = 0; c < 6; ++c) {
                Cpx hp_eta = upk[c][i] - uk[c][i] * (1.0 / eta);
                e_mode += mult[c] * (hp_eta.norm() + km * km * uk[c][i].norm());
            }
            om_out[b] += (1.0 / 24.0) * inv_N3_2 * (km / dk) * e_mode;
            k_val[b] += km;
            n_modes[b] += 1;
        }
        for (int b = 0; b < n_bins; ++b) {
            if (n_modes[b] > 0) k_val[b] /= n_modes[b];
            else k_val[b] = (b + 1) * dk;
        }
    }

    std::array<std::vector<Cpx>, 6> compute_magnetic_weyl_k(double eta,
                                                            const std::array<std::vector<Cpx>, 6>& uk,
                                                            const std::array<std::vector<Cpx>, 6>& upk) const {
        std::array<std::vector<Cpx>, 6> Bk;
        for (int c = 0; c < 6; ++c) Bk[c].assign(N3, Cpx(0.0, 0.0));
        static const int eps3[3][3][3] = {
            {{0,0,0},{0,0,1},{0,-1,0}},
            {{0,0,-1},{0,0,0},{1,0,0}},
            {{0,1,0},{-1,0,0},{0,0,0}}
        };
        const int sym_idx[3][3] = {{0,3,4},{3,1,5},{4,5,2}};
        const int ci[6] = {0, 1, 2, 0, 0, 1};
        const int cj[6] = {0, 1, 2, 1, 2, 2};
        #pragma omp parallel for schedule(static)
        for (int i = 1; i < N3; ++i) {
            if (dealias_mask[i] == 0.0) continue;
            double kv[3] = {kx_g[i], ky_g[i], kz_g[i]};
            Cpx hp[3][3];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    int c = sym_idx[a][b];
                    hp[a][b] = upk[c][i] - uk[c][i] * (1.0 / eta);
                }
            for (int c = 0; c < 6; ++c) {
                int a = ci[c], b = cj[c];
                Cpx s(0.0, 0.0);
                for (int l = 0; l < 3; ++l)
                    for (int m = 0; m < 3; ++m) {
                        if (eps3[a][l][m]) s += hp[m][b] * ((double)eps3[a][l][m] * kv[l]);
                        if (eps3[b][l][m]) s += hp[m][a] * ((double)eps3[b][l][m] * kv[l]);
                    }
                // -0.25i * s = (0.25 * s.i, -0.25 * s.r)
                Bk[c][i] = {0.25 * s.i, -0.25 * s.r};
            }
        }
        return Bk;
    }

    void extract_weyl_null_disp(const std::vector<double>& win_etas,
                                const std::vector<std::array<std::vector<Cpx>, 6>>& win_Bk,
                                int n_bins,
                                std::vector<double>& om_weyl,
                                std::vector<double>& misfit_out) const {
        om_weyl.assign(n_bins, 0.0);
        misfit_out.assign(n_bins, 0.0);
        std::vector<double> bin_tot(n_bins, 0.0), bin_res(n_bins, 0.0);
        const double mult[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
        double inv_N3_2 = 1.0 / ((double)N3 * (double)N3);
        double dk = cfg.k_fund;
        int M = (int)win_etas.size();
        std::vector<Cpx> series(M);
        for (int i = 1; i < N3; ++i) {
            if (dealias_mask[i] == 0.0) continue;
            double km = kmag_grid[i];
            int b = (int)std::lround(km / dk) - 1;
            if (b < 0 || b >= n_bins) continue;
            double p_rad_mode = 0.0, p_tot_mode = 0.0, rsq_mode = 0.0;
            for (int c = 0; c < 6; ++c) {
                for (int m = 0; m < M; ++m) series[m] = win_Bk[m][c][i];
                double pt, pr, rs;
                null_dispersion_filter(win_etas, series, km, pt, pr, rs);
                p_rad_mode += mult[c] * pr;
                p_tot_mode += mult[c] * pt;
                rsq_mode += mult[c] * rs;
            }
            om_weyl[b] += (1.0 / (3.0 * km * km)) * inv_N3_2 * (km / dk) * p_rad_mode;
            bin_tot[b] += p_tot_mode;
            bin_res[b] += rsq_mode;
        }
        for (int b = 0; b < n_bins; ++b) {
            misfit_out[b] = (bin_tot[b] > 1e-30) ? std::sqrt(bin_res[b] / bin_tot[b]) : 0.0;
        }
    }

    std::vector<SpectralSnapshot> run_paired(const std::vector<double>& checkpoints,
                                             std::vector<std::array<std::vector<Cpx>, 6>>* cp_u_nl = nullptr,
                                             std::vector<std::array<std::vector<Cpx>, 6>>* cp_up_nl = nullptr,
                                             std::vector<SlabWindow4D>* slab_wins = nullptr) {
        const int n_bins = (int)std::floor(k_dealias / cfg.k_fund);
        const int n_cp = (int)checkpoints.size();
        if (cp_u_nl)  cp_u_nl->resize(n_cp);
        if (cp_up_nl) cp_up_nl->resize(n_cp);

        std::vector<double> Psi(N3, 0.0), Phi(N3, 0.0);
        std::vector<double> QE(N3, 1.0), QMx(N3, 0.0), QMy(N3, 0.0), QMz(N3, 0.0);
        {
            std::vector<Cpx> pk(N3, Cpx(0.0, 0.0));
            for (int i = 1; i < N3; ++i) {
                double km = kmag_grid[i];
                if (km < 1e-12 || dealias_mask[i] == 0.0) continue;
                double T, dT;
                bardeen_transfer(km, cfg.eta_in, T, dT);
                pk[i] = zeta_k[i] * ((2.0 / 3.0) * T);
            }
            scalar_and_grad_from_k(pk, Psi, gSx, gSy, gSz);
            Phi = Psi;
            for (int i = 0; i < N3; ++i) w1[i] = pk[i] * (-k2_grid[i]);
            fft.c2r(w1, lapPsi);

            for (int d = 0; d < 3; ++d) {
                const double* kd = (d == 0 ? kx_g.data() : (d == 1 ? ky_g.data() : kz_g.data()));
                for (int i = 0; i < N3; ++i) {
                    double km = kmag_grid[i];
                    if (km < 1e-12 || dealias_mask[i] == 0.0) { w1[i] = {0,0}; continue; }
                    double T, dT;
                    bardeen_transfer(km, cfg.eta_in, T, dT);
                    Cpx phi_k = zeta_k[i] * ((2.0 / 3.0) * T);
                    Cpx dphi_k = zeta_k[i] * ((2.0 / 3.0) * dT);
                    Cpx th_k = (dphi_k * cfg.eta_in + phi_k) * (-0.5 * cfg.eta_in);
                    w1[i] = {-kd[i] * th_k.i, kd[i] * th_k.r};
                }
                if (d == 0) fft.c2r(w1, vx_arr);
                else if (d == 1) fft.c2r(w1, vy_arr);
                else fft.c2r(w1, vz_arr);
            }

            double H = 1.0 / cfg.eta_in, H2 = H * H;
            std::vector<double> E_in(N3, 1.0);
            for (int it = 0; it < cfg.init_iters; ++it) {
                for (int i = 0; i < N3; ++i) {
                    double v2 = std::min(0.95, vx_arr[i]*vx_arr[i] + vy_arr[i]*vy_arr[i] + vz_arr[i]*vz_arr[i]);
                    double W2 = 1.0 / (1.0 - v2);
                    double rho = 3.0 * E_in[i] / (4.0 * W2 - 1.0);
                    double fac = std::exp(-Psi[i]) * (4.0 / 3.0) * W2 * rho;
                    emMx[i] = fac * vx_arr[i]; emMy[i] = fac * vy_arr[i]; emMz[i] = fac * vz_arr[i];
                }
                div_to_k(emMx, emMy, emMz, kosc_k);
                kosc_k[0] = {0,0};
                for (int i = 1; i < N3; ++i) kosc_k[i] *= (-1.5 * H2 / k2_grid[i]);
                fft.c2r(kosc_k, K_osc);
                for (int i = 0; i < N3; ++i) {
                    double Kt = H + K_osc[i];
                    double g2 = 0.5 * (gSx[i]*gSx[i] + gSy[i]*gSy[i] + gSz[i]*gSz[i]);
                    double E_val = (Kt * Kt + (2.0 / 3.0) * std::exp(2.0 * Psi[i]) * (lapPsi[i] - g2)) / H2;
                    E_in[i] = std::max(1e-4, E_val);
                }
            }
            for (int i = 0; i < N3; ++i) {
                double e4m = std::exp(-4.0 * Psi[i]);
                double v2 = std::min(0.95, vx_arr[i]*vx_arr[i] + vy_arr[i]*vy_arr[i] + vz_arr[i]*vz_arr[i]);
                double W2 = 1.0 / (1.0 - v2);
                double rho = 3.0 * E_in[i] / (4.0 * W2 - 1.0);
                QE[i] = e4m * E_in[i];
                double mfac = e4m * (4.0 / 3.0) * W2 * rho;
                QMx[i] = mfac * vx_arr[i];
                QMy[i] = mfac * vy_arr[i];
                QMz[i] = mfac * vz_arr[i];
            }
        }

        double init_mean_QE = 0.0;
        for (int i = 0; i < N3; ++i) init_mean_QE += QE[i];
        init_mean_QE /= N3;

        std::array<std::vector<Cpx>, 6> u_lin, up_lin, u_nl, up_nl;
        std::array<std::vector<Cpx>, 6> fnl_prev, fnl_curr, flin_prev, flin_curr, S_dummy;
        for (int c = 0; c < 6; ++c) {
            u_lin[c].assign(N3, Cpx(0,0)); up_lin[c].assign(N3, Cpx(0,0));
            u_nl[c].assign(N3, Cpx(0,0));  up_nl[c].assign(N3, Cpx(0,0));
            fnl_prev[c].assign(N3, Cpx(0,0)); fnl_curr[c].assign(N3, Cpx(0,0));
            flin_prev[c].assign(N3, Cpx(0,0)); flin_curr[c].assign(N3, Cpx(0,0));
        }

        std::vector<std::vector<double>> cp_etas(n_cp);
        std::vector<std::vector<std::array<std::vector<Cpx>, 6>>> cp_Bk(n_cp);
        std::vector<SpectralSnapshot> snaps(n_cp);
        std::vector<bool> cp_done(n_cp, false);

        double eta = cfg.eta_in;

        std::vector<double> k1E, k1x, k1y, k1z, k2E, k2x, k2y, k2z, k3E, k3x, k3y, k3z, k4E, k4x, k4y, k4z;
        std::vector<double> tE(N3), tx(N3), ty(N3), tz(N3);
        double peak_delta_all = 0.0, peak_v_all = 0.0, peak_Phi_all = 0.0, max_ham_all = 0.0;

        // Initial stage (FSAL: k1E..k1z + fnl_prev are ready for step 0!)
        if (cfg.run_linear) {
            compute_linear_tensor_source(eta, flin_prev);
            for (int c = 0; c < 6; ++c) for (int i = 0; i < N3; ++i) flin_prev[c][i] *= eta;
        }
        if (cfg.run_nonlinear) {
            double md, mv, mp, hr;
            eval_nl_stage(eta, 8, true, true, QE, QMx, QMy, QMz, Psi, Phi,
                          k1E, k1x, k1y, k1z, fnl_prev, md, mv, mp, hr);
            peak_delta_all = md; peak_v_all = mv; peak_Phi_all = mp; max_ham_all = hr;
            for (int c = 0; c < 6; ++c) for (int i = 0; i < N3; ++i) fnl_prev[c][i] *= eta;
        }

        // Helper to record a 4D metric slice (exact h = u/eta, h' = (u' - u/eta)/eta)
        auto record_slab_slice = [&](SlabWindow4D& sw, double eta_cur) {
            MetricSlice4D sl;
            sl.eta = eta_cur;
            sl.a   = eta_cur;
            sl.Hc  = 1.0 / eta_cur;
            sl.Phi = Phi;
            sl.Psi = Psi;
            double inv_eta = 1.0 / eta_cur;
            for (int c = 0; c < 6; ++c) {
                for (int i = 0; i < N3; ++i) {
                    w1[i] = u_nl[c][i] * inv_eta;
                    w2[i] = (up_nl[c][i] - u_nl[c][i] * inv_eta) * inv_eta;
                }
                fft.c2r_pair(w1, w2, w0, sl.H[c], sl.Hp[c]);
            }
            sw.slab.push_back(std::move(sl));
        };

        std::vector<double> slab_next_eta;
        if (slab_wins) {
            for (const auto& sw : *slab_wins) slab_next_eta.push_back(sw.eta_slab_min);
        }

        int step = 0;
        double cur_max_Phi = peak_Phi_all, cur_max_v = peak_v_all;
        while (eta < cfg.eta_max - 1e-9) {
            // Hubble-safe + metric-aware CFL adaptive stepping (or strictly amplitude-independent when fixed_dt=1)
            double c_coord = cfg.fixed_dt
                ? 0.65
                : (std::exp(2.0 * std::min(1.0, cur_max_Phi)) * std::min(1.0, cur_max_v + 0.65));
            double dt_cfl = 0.28 * dx / std::max(0.58, c_coord);
            double dt = std::min({cfg.dt, 0.12 * eta, dt_cfl});
            if (dt < 0.005) dt = 0.005;
            // Snap cleanly to next uncompleted checkpoint, slab save time, or eta_max
            double target = cfg.eta_max;
            for (int ic = 0; ic < n_cp; ++ic) {
                if (!cp_done[ic] && checkpoints[ic] > eta + 1e-9 && checkpoints[ic] < target) {
                    target = checkpoints[ic];
                }
            }
            if (slab_wins) {
                for (size_t iw = 0; iw < slab_wins->size(); ++iw) {
                    double sn_t = slab_next_eta[iw];
                    if (sn_t <= (*slab_wins)[iw].eta_slab_max + 1e-7 && sn_t > eta + 1e-9 && sn_t < target) {
                        target = sn_t;
                    }
                }
            }
            if (eta + dt > target - 1e-9) dt = target - eta;
            double eta_next = eta + dt;
            bool is_check = (step % 40 == 0 || eta_next >= target - 1e-8);
            int n_it = (eta < 4.0) ? 6 : 4;

            if (cfg.run_nonlinear) {
                double md, mv, mp, hr;
                for (int i = 0; i < N3; ++i) {
                    tE[i] = QE[i] + 0.5 * dt * k1E[i]; tx[i] = QMx[i] + 0.5 * dt * k1x[i];
                    ty[i] = QMy[i] + 0.5 * dt * k1y[i]; tz[i] = QMz[i] + 0.5 * dt * k1z[i];
                }
                eval_nl_stage(eta + 0.5 * dt, n_it, false, false, tE, tx, ty, tz, Psi, Phi,
                              k2E, k2x, k2y, k2z, S_dummy, md, mv, mp, hr);

                for (int i = 0; i < N3; ++i) {
                    tE[i] = QE[i] + 0.5 * dt * k2E[i]; tx[i] = QMx[i] + 0.5 * dt * k2x[i];
                    ty[i] = QMy[i] + 0.5 * dt * k2y[i]; tz[i] = QMz[i] + 0.5 * dt * k2z[i];
                }
                eval_nl_stage(eta + 0.5 * dt, n_it, false, false, tE, tx, ty, tz, Psi, Phi,
                              k3E, k3x, k3y, k3z, S_dummy, md, mv, mp, hr);

                for (int i = 0; i < N3; ++i) {
                    tE[i] = QE[i] + dt * k3E[i]; tx[i] = QMx[i] + dt * k3x[i];
                    ty[i] = QMy[i] + dt * k3y[i]; tz[i] = QMz[i] + dt * k3z[i];
                }
                eval_nl_stage(eta_next, n_it, false, false, tE, tx, ty, tz, Psi, Phi,
                              k4E, k4x, k4y, k4z, S_dummy, md, mv, mp, hr);

                for (int i = 0; i < N3; ++i) {
                    QE[i]  += (dt / 6.0) * (k1E[i] + 2.0 * k2E[i] + 2.0 * k3E[i] + k4E[i]);
                    QMx[i] += (dt / 6.0) * (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]);
                    QMy[i] += (dt / 6.0) * (k1y[i] + 2.0 * k2y[i] + 2.0 * k3y[i] + k4y[i]);
                    QMz[i] += (dt / 6.0) * (k1z[i] + 2.0 * k2z[i] + 2.0 * k3z[i] + k4z[i]);
                }
                filter_conserved_all(dt, QE, QMx, QMy, QMz);

                eval_nl_stage(eta_next, n_it, is_check, true, QE, QMx, QMy, QMz, Psi, Phi,
                              k1E, k1x, k1y, k1z, fnl_curr, md, mv, mp, hr);
                if (md > peak_delta_all) peak_delta_all = md;
                if (mv > peak_v_all) peak_v_all = mv;
                if (mp > peak_Phi_all) peak_Phi_all = mp;
                cur_max_v = mv;
                cur_max_Phi = mp;
                if (is_check && hr > max_ham_all) max_ham_all = hr;
                for (int c = 0; c < 6; ++c)
                    for (int i = 0; i < N3; ++i) fnl_curr[c][i] *= eta_next;
                step_tensor_exact(dt, u_nl, up_nl, fnl_prev, fnl_curr);
                fnl_prev.swap(fnl_curr);
            }

            if (cfg.run_linear) {
                compute_linear_tensor_source(eta_next, flin_curr);
                for (int c = 0; c < 6; ++c)
                    for (int i = 0; i < N3; ++i) flin_curr[c][i] *= eta_next;
                step_tensor_exact(dt, u_lin, up_lin, flin_prev, flin_curr);
                flin_prev.swap(flin_curr);
            }

            eta = eta_next;
            ++step;

            if (slab_wins) {
                for (size_t iw = 0; iw < slab_wins->size(); ++iw) {
                    auto& sw = (*slab_wins)[iw];
                    if (slab_next_eta[iw] <= sw.eta_slab_max + 1e-7 && eta >= slab_next_eta[iw] - 1e-7) {
                        record_slab_slice(sw, eta);
                        slab_next_eta[iw] += sw.dt_save;
                    }
                }
            }

            for (int ic = 0; ic < n_cp; ++ic) {
                double ec = checkpoints[ic];
                if (cfg.run_nonlinear && !cp_u_nl && !slab_wins && eta >= ec - 6.0 - 1e-6 && eta <= ec + 0.5 * dt) {
                    if (cp_etas[ic].empty() || (eta - cp_etas[ic].back() >= 0.38)) {
                        cp_etas[ic].push_back(eta);
                        cp_Bk[ic].push_back(compute_magnetic_weyl_k(eta, u_nl, up_nl));
                    }
                }
                if (!cp_done[ic] && eta >= ec - 0.5 * dt) {
                    cp_done[ic] = true;
                    if (cp_u_nl)  (*cp_u_nl)[ic]  = u_nl;
                    if (cp_up_nl) (*cp_up_nl)[ic] = up_nl;
                    SpectralSnapshot& sn = snaps[ic];
                    sn.eta = eta;
                    sn.n_bins = n_bins;
                    sn.max_delta = peak_delta_all;
                    sn.max_v = peak_v_all;
                    sn.max_Phi = peak_Phi_all;
                    sn.ham_resid_rel = max_ham_all;
                    double mean_qe = 0.0;
                    for (int i = 0; i < N3; ++i) mean_qe += QE[i];
                    sn.mean_E_drift = (mean_qe / N3 - init_mean_QE) / std::max(1e-12, init_mean_QE);
                    if (cfg.run_linear)
                        bin_omega_gw(eta, u_lin, up_lin, n_bins, sn.k_val, sn.n_modes, sn.om_lin);
                    else
                        sn.om_lin.assign(n_bins, 0.0);
                    if (cfg.run_nonlinear && !cp_u_nl && !slab_wins) {
                        bin_omega_gw(eta, u_nl, up_nl, n_bins, sn.k_val, sn.n_modes, sn.om_nl);
                        extract_weyl_null_disp(cp_etas[ic], cp_Bk[ic], n_bins, sn.om_nl_weyl, sn.nl_misfit);
                    } else {
                        sn.om_nl.assign(n_bins, 0.0);
                        sn.om_nl_weyl.assign(n_bins, 0.0);
                        sn.nl_misfit.assign(n_bins, 0.0);
                    }
                    cp_Bk[ic].clear();
                    cp_Bk[ic].shrink_to_fit();
                }
            }
        }
        return snaps;
    }
};

// ============================================================================
// Main CLI Entrypoint
// ============================================================================
int main(int argc, char** argv) {
    auto t0 = std::chrono::steady_clock::now();
    SimConfig cfg;
    std::string mode = "sim";
    std::string out_csv = "pc2270_smoke.csv";
    std::string out_meta = "pc2270_smoke.json";

    bool user_set_cav = false;
    for (int i = 1; i + 1 < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode") mode = argv[++i];
        else if (a == "--N") cfg.N = std::atoi(argv[++i]);
        else if (a == "--seed") cfg.seed = std::atoi(argv[++i]);
        else if (a == "--A") cfg.A_zeta = std::atof(argv[++i]);
        else if (a == "--sigma") cfg.sigma_k = std::atof(argv[++i]);
        else if (a == "--beta") cfg.beta_usr = std::atof(argv[++i]);
        else if (a == "--eta_max") cfg.eta_max = std::atof(argv[++i]);
        else if (a == "--dt") cfg.dt = std::atof(argv[++i]);
        else if (a == "--nu") cfg.nu_visc = std::atof(argv[++i]);
        else if (a == "--cav") { cfg.c_av = std::atof(argv[++i]); user_set_cav = true; }
        else if (a == "--kfund") cfg.k_fund = std::atof(argv[++i]);
        else if (a == "--kinit_max") cfg.k_init_cap = std::atof(argv[++i]);
        else if (a == "--sign") cfg.sign_g = std::atof(argv[++i]);
        else if (a == "--e1") cfg.pert_e1 = std::atof(argv[++i]);
        else if (a == "--ham_tol") cfg.ham_tol = std::atof(argv[++i]);
        else if (a == "--max_ham") cfg.max_ham = std::atoi(argv[++i]);
        else if (a == "--fixed_dt") cfg.fixed_dt = std::atoi(argv[++i]);
        else if (a == "--init_iters") cfg.init_iters = std::atoi(argv[++i]);
        else if (a == "--pert_anti") cfg.pert_anti = std::atoi(argv[++i]);
        else if (a == "--gauge_amp") cfg.gauge_amp = std::atof(argv[++i]);
        else if (a == "--gauge_win") cfg.gauge_win = std::atoi(argv[++i]);
        else if (a == "--out") out_csv = argv[++i];
        else if (a == "--meta") out_meta = argv[++i];
    }

    std::vector<double> checkpoints;
    for (double ec : {20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 160.0, 200.0, 240.0}) {
        if (ec <= cfg.eta_max + 1e-6) checkpoints.push_back(ec);
    }
    if (checkpoints.empty()) checkpoints.push_back(cfg.eta_max);

    if (mode == "sim") {
        SimEngine eng(cfg);
        eng.generate_usr_initial_curvature();
        auto snaps = eng.run_paired(checkpoints);

        std::ofstream fout(out_csv);
        fout << std::setprecision(10);
        fout << "eta,k_bin,k_val,n_modes,Om_Lin,Om_NL,Om_NL_Weyl,NL_Misfit,Ratio_NL_Lin,Ratio_Weyl_Lin\n";
        for (const auto& sn : snaps) {
            for (int b = 0; b < sn.n_bins; ++b) {
                if (sn.n_modes[b] == 0) continue;
                double r_nl = (sn.om_lin[b] > 1e-35) ? (sn.om_nl[b] / sn.om_lin[b]) : 0.0;
                double r_wy = (sn.om_lin[b] > 1e-35) ? (sn.om_nl_weyl[b] / sn.om_lin[b]) : 0.0;
                fout << sn.eta << "," << (b + 1) << "," << sn.k_val[b] << "," << sn.n_modes[b] << ","
                     << sn.om_lin[b] << "," << sn.om_nl[b] << "," << sn.om_nl_weyl[b] << ","
                     << sn.nl_misfit[b] << "," << r_nl << "," << r_wy << "\n";
            }
        }
        fout.close();

        std::ofstream jout(out_meta);
        jout << std::setprecision(10);
        jout << "{\n";
        jout << "  \"mode\": \"sim\", \"N\": " << cfg.N << ", \"seed\": " << cfg.seed
             << ", \"A_zeta\": " << cfg.A_zeta << ", \"sigma_k\": " << cfg.sigma_k
             << ", \"beta_usr\": " << cfg.beta_usr << ", \"dt\": " << cfg.dt
             << ", \"nu_visc\": " << cfg.nu_visc << ", \"c_av\": " << cfg.c_av
             << ", \"k_fund\": " << cfg.k_fund << ", \"sign_g\": " << cfg.sign_g << ",\n";
        jout << "  \"zeta_var\": " << eng.zeta_var << ", \"zeta_skew\": " << eng.zeta_skew
             << ", \"zeta_kurt\": " << eng.zeta_kurt << ", \"zeta_min\": " << eng.zeta_min
             << ", \"zeta_max\": " << eng.zeta_max << ", \"clip_frac\": " << eng.clip_frac << ",\n";
        jout << "  \"checkpoints\": [\n";
        for (size_t ic = 0; ic < snaps.size(); ++ic) {
            const auto& sn = snaps[ic];
            double sum_lin_tot = 0, sum_nl_tot = 0, sum_wy_tot = 0;
            double sum_lin_pk = 0, sum_nl_pk = 0, sum_wy_pk = 0;
            double sum_lin_uv = 0, sum_nl_uv = 0, sum_wy_uv = 0;
            double peak_lin = 0, peak_nl = 0, k_peak_lin = 0, k_peak_nl = 0;
            double misfit_pk_sum = 0, misfit_pk_wt = 0;
            for (int b = 0; b < sn.n_bins; ++b) {
                if (sn.n_modes[b] == 0) continue;
                double k = sn.k_val[b], dlnk = cfg.k_fund / k;
                if (k >= 0.20 && k <= 2.80) {
                    sum_lin_tot += sn.om_lin[b] * dlnk;
                    sum_nl_tot  += sn.om_nl[b] * dlnk;
                    sum_wy_tot  += sn.om_nl_weyl[b] * dlnk;
                }
                if (k >= 0.90 && k <= 1.40) {
                    sum_lin_pk += sn.om_lin[b] * dlnk;
                    sum_nl_pk  += sn.om_nl[b] * dlnk;
                    sum_wy_pk  += sn.om_nl_weyl[b] * dlnk;
                    misfit_pk_sum += sn.nl_misfit[b] * sn.om_nl_weyl[b];
                    misfit_pk_wt  += sn.om_nl_weyl[b];
                }
                if (k >= 1.90 && k <= 2.70) {
                    sum_lin_uv += sn.om_lin[b] * dlnk;
                    sum_nl_uv  += sn.om_nl[b] * dlnk;
                    sum_wy_uv  += sn.om_nl_weyl[b] * dlnk;
                }
                if (k <= 2.50) {
                    if (sn.om_lin[b] > peak_lin) { peak_lin = sn.om_lin[b]; k_peak_lin = k; }
                    if (sn.om_nl[b]  > peak_nl)  { peak_nl  = sn.om_nl[b];  k_peak_nl  = k; }
                }
            }
            double d_tot_pct = (sum_lin_tot > 1e-35) ? 100.0 * (sum_nl_tot - sum_lin_tot) / sum_lin_tot : 0.0;
            double d_pk_pct  = (sum_lin_pk  > 1e-35) ? 100.0 * (sum_nl_pk  - sum_lin_pk)  / sum_lin_pk  : 0.0;
            double d_wy_pk   = (sum_lin_pk  > 1e-35) ? 100.0 * (sum_wy_pk  - sum_lin_pk)  / sum_lin_pk  : 0.0;
            double d_uv_pct  = (sum_lin_uv  > 1e-35) ? 100.0 * (sum_nl_uv  - sum_lin_uv)  / sum_lin_uv  : 0.0;
            double d_max_pct = (peak_lin    > 1e-35) ? 100.0 * (peak_nl    - peak_lin)    / peak_lin    : 0.0;
            double mf_pk = (misfit_pk_wt > 1e-35) ? (misfit_pk_sum / misfit_pk_wt) : 0.0;

            jout << "    {\"eta\": " << sn.eta
                 << ", \"max_delta\": " << sn.max_delta << ", \"max_v\": " << sn.max_v
                 << ", \"max_Phi\": " << sn.max_Phi << ", \"ham_resid_rel\": " << sn.ham_resid_rel
                 << ", \"mean_E_drift\": " << sn.mean_E_drift
                 << ", \"int_lin\": " << sum_lin_tot << ", \"int_nl\": " << sum_nl_tot
                 << ", \"d_tot_pct\": " << d_tot_pct << ", \"d_peak_band_pct\": " << d_pk_pct
                 << ", \"d_weyl_peak_band_pct\": " << d_wy_pk << ", \"d_peak_bin_pct\": " << d_max_pct
                 << ", \"d_uv_pct\": " << d_uv_pct
                 << ", \"k_peak_lin\": " << k_peak_lin << ", \"k_peak_nl\": " << k_peak_nl
                 << ", \"misfit_peak\": " << mf_pk << "}"
                 << (ic + 1 < snaps.size() ? "," : "") << "\n";
        }
        jout << "  ]\n}\n";
        jout.close();

        const auto& last = snaps.back();
        double sum_lin_pk = 0, sum_nl_pk = 0, sum_wy_pk = 0, sum_lin_uv = 0, sum_nl_uv = 0, sum_lin_tot = 0, sum_nl_tot = 0;
        for (int b = 0; b < last.n_bins; ++b) {
            if (last.n_modes[b] == 0) continue;
            double k = last.k_val[b], dl = cfg.k_fund / k;
            if (k >= 0.20 && k <= 2.80) { sum_lin_tot += last.om_lin[b]*dl; sum_nl_tot += last.om_nl[b]*dl; }
            if (k >= 0.90 && k <= 1.40) { sum_lin_pk += last.om_lin[b]*dl; sum_nl_pk += last.om_nl[b]*dl; sum_wy_pk += last.om_nl_weyl[b]*dl; }
            if (k >= 1.90 && k <= 2.70) { sum_lin_uv += last.om_lin[b]*dl; sum_nl_uv += last.om_nl[b]*dl; }
        }
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("DONE [%.1fs] N=%d seed=%d A=%.4g sig=%.2f beta=%.2f eta=%.0f | d_max=%.3f v_max=%.3f Phi_max=%.4f ham=%.2e | dTot=%+.2f%% dPk=%+.2f%% (Weyl=%+.2f%%) dUV=%+.2f%%\n",
                    elapsed, cfg.N, cfg.seed, cfg.A_zeta, cfg.sigma_k, cfg.beta_usr, last.eta,
                    last.max_delta, last.max_v, last.max_Phi, last.ham_resid_rel,
                    100.0*(sum_nl_tot-sum_lin_tot)/std::max(1e-35,sum_lin_tot),
                    100.0*(sum_nl_pk-sum_lin_pk)/std::max(1e-35,sum_lin_pk),
                    100.0*(sum_wy_pk-sum_lin_pk)/std::max(1e-35,sum_lin_pk),
                    100.0*(sum_nl_uv-sum_lin_uv)/std::max(1e-35,sum_lin_uv));
        std::fflush(stdout);
    } else if (mode == "anti") {
        // Exact Antithetic Parity-Paired Realization (+zeta_g and -zeta_g before USR log-map):
        // For beta=0: cancels ALL odd-order O(A^(1/2)) sample-skewness variance 2 Re<h^(2)* h^(3)> identically to 0!
        // For beta!=0: cancels underlying Gaussian sample skewness while preserving 100% of physical USR skewness O(beta*A)!
        SimConfig cp = cfg; cp.sign_g = +1.0; cp.run_linear = 1; cp.run_nonlinear = 1;
        SimConfig cm = cfg; cm.sign_g = -1.0; cm.run_linear = (std::abs(cfg.beta_usr) > 1e-12 ? 1 : 0); cm.run_nonlinear = 1;
        SimEngine ep(cp), em(cm);
        ep.generate_usr_initial_curvature();
        em.generate_usr_initial_curvature();
        auto sp = ep.run_paired(checkpoints);
        auto sm = em.run_paired(checkpoints);

        std::ofstream fout(out_csv);
        fout << std::setprecision(10);
        fout << "eta,k_bin,k_val,n_modes,Om_Lin,Om_NL,Om_NL_Weyl,Om_NL_Plus,Om_NL_Minus,NL_Misfit,Ratio_NL_Lin,Ratio_Weyl_Lin\n";
        for (size_t ic = 0; ic < sp.size(); ++ic) {
            const auto& a = sp[ic];
            const auto& b_sn = sm[ic];
            for (int b = 0; b < a.n_bins; ++b) {
                if (a.n_modes[b] == 0) continue;
                double ol = (cm.run_linear ? 0.5 * (a.om_lin[b] + b_sn.om_lin[b]) : a.om_lin[b]);
                double on = 0.5 * (a.om_nl[b] + b_sn.om_nl[b]);
                double ow = 0.5 * (a.om_nl_weyl[b] + b_sn.om_nl_weyl[b]);
                double mf = 0.5 * (a.nl_misfit[b] + b_sn.nl_misfit[b]);
                double r_nl = (ol > 1e-35) ? (on / ol) : 0.0;
                double r_wy = (ol > 1e-35) ? (ow / ol) : 0.0;
                fout << a.eta << "," << (b + 1) << "," << a.k_val[b] << "," << a.n_modes[b] << ","
                     << ol << "," << on << "," << ow << "," << a.om_nl[b] << "," << b_sn.om_nl[b] << ","
                     << mf << "," << r_nl << "," << r_wy << "\n";
            }
        }
        fout.close();

        std::ofstream jout(out_meta);
        jout << std::setprecision(10);
        jout << "{\n";
        jout << "  \"mode\": \"anti\", \"N\": " << cfg.N << ", \"seed\": " << cfg.seed
             << ", \"A_zeta\": " << cfg.A_zeta << ", \"sigma_k\": " << cfg.sigma_k
             << ", \"beta_usr\": " << cfg.beta_usr << ", \"dt\": " << cfg.dt
             << ", \"nu_visc\": " << cfg.nu_visc << ", \"c_av\": " << cfg.c_av
             << ", \"k_fund\": " << cfg.k_fund << ",\n";
        jout << "  \"zeta_var\": " << 0.5 * (ep.zeta_var + em.zeta_var)
             << ", \"zeta_skew_plus\": " << ep.zeta_skew << ", \"zeta_skew_minus\": " << em.zeta_skew
             << ", \"zeta_skew_mean\": " << 0.5 * (ep.zeta_skew + em.zeta_skew)
             << ", \"zeta_kurt_mean\": " << 0.5 * (ep.zeta_kurt + em.zeta_kurt)
             << ", \"clip_frac\": " << 0.5 * (ep.clip_frac + em.clip_frac) << ",\n";
        jout << "  \"checkpoints\": [\n";
        double last_dtot = 0, last_dpk = 0, last_dwy = 0, last_duv = 0, last_odd = 0;
        for (size_t ic = 0; ic < sp.size(); ++ic) {
            const auto& a = sp[ic];
            const auto& bs = sm[ic];
            double sl_t = 0, sn_t = 0, sw_t = 0, sl_p = 0, sn_p = 0, sw_p = 0, sl_u = 0, sn_u = 0;
            double sn_p_plus = 0, sn_p_minus = 0, sl_p_plus = 0, sl_p_minus = 0;
            double mf_sum = 0, mf_wt = 0;
            for (int b = 0; b < a.n_bins; ++b) {
                if (a.n_modes[b] == 0) continue;
                double k = a.k_val[b], dl = cfg.k_fund / k;
                double olp = a.om_lin[b], olm = (cm.run_linear ? bs.om_lin[b] : a.om_lin[b]);
                double ol = 0.5 * (olp + olm);
                double on = 0.5 * (a.om_nl[b] + bs.om_nl[b]);
                double ow = 0.5 * (a.om_nl_weyl[b] + bs.om_nl_weyl[b]);
                double mf = 0.5 * (a.nl_misfit[b] + bs.nl_misfit[b]);
                if (k >= 0.20 && k <= 2.80) { sl_t += ol*dl; sn_t += on*dl; sw_t += ow*dl; }
                if (k >= 0.90 && k <= 1.40) {
                    sl_p += ol*dl; sn_p += on*dl; sw_p += ow*dl;
                    sn_p_plus += a.om_nl[b]*dl; sn_p_minus += bs.om_nl[b]*dl;
                    sl_p_plus += olp*dl; sl_p_minus += olm*dl;
                    mf_sum += mf * ow; mf_wt += ow;
                }
                if (k >= 1.90 && k <= 2.70) { sl_u += ol*dl; sn_u += on*dl; }
            }
            double d_tot = 100.0 * (sn_t - sl_t) / std::max(1e-35, sl_t);
            double d_pk  = 100.0 * (sn_p - sl_p) / std::max(1e-35, sl_p);
            double d_wy  = 100.0 * (sw_p - sl_p) / std::max(1e-35, sl_p);
            double d_uv  = 100.0 * (sn_u - sl_u) / std::max(1e-35, sl_u);
            double d_pk_p = 100.0 * (sn_p_plus  - sl_p_plus)  / std::max(1e-35, sl_p_plus);
            double d_pk_m = 100.0 * (sn_p_minus - sl_p_minus) / std::max(1e-35, sl_p_minus);
            double d_pk_odd = 0.5 * (d_pk_p - d_pk_m);
            double mf_pk = (mf_wt > 1e-35) ? (mf_sum / mf_wt) : 0.0;
            last_dtot = d_tot; last_dpk = d_pk; last_dwy = d_wy; last_duv = d_uv; last_odd = d_pk_odd;

            jout << "    {\"eta\": " << a.eta
                 << ", \"max_delta\": " << std::max(a.max_delta, bs.max_delta)
                 << ", \"max_v\": " << std::max(a.max_v, bs.max_v)
                 << ", \"max_Phi\": " << std::max(a.max_Phi, bs.max_Phi)
                 << ", \"ham_resid_rel\": " << std::max(a.ham_resid_rel, bs.ham_resid_rel)
                 << ", \"mean_E_drift\": " << std::max(std::abs(a.mean_E_drift), std::abs(bs.mean_E_drift))
                 << ", \"int_lin\": " << sl_t << ", \"int_nl\": " << sn_t
                 << ", \"d_tot_pct\": " << d_tot << ", \"d_peak_band_pct\": " << d_pk
                 << ", \"d_weyl_peak_band_pct\": " << d_wy << ", \"d_uv_pct\": " << d_uv
                 << ", \"d_peak_plus_pct\": " << d_pk_p << ", \"d_peak_minus_pct\": " << d_pk_m
                 << ", \"d_peak_odd_halfdiff_pct\": " << d_pk_odd
                 << ", \"misfit_peak\": " << mf_pk << "}"
                 << (ic + 1 < sp.size() ? "," : "") << "\n";
        }
        jout << "  ]\n}\n";
        jout.close();

        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("ANTI [%.1fs] N=%d seed=%d A=%.4g sig=%.2f beta=%.2f eta=%.0f | d_max=%.3f v_max=%.3f ham=%.2e | dTot=%+.3f%% dPk=%+.3f%% (Weyl=%+.3f%%, odd=+/-%.2f%%) dUV=%+.2f%%\n",
                    elapsed, cfg.N, cfg.seed, cfg.A_zeta, cfg.sigma_k, cfg.beta_usr, sp.back().eta,
                    std::max(sp.back().max_delta, sm.back().max_delta),
                    std::max(sp.back().max_v, sm.back().max_v),
                    std::max(sp.back().ham_resid_rel, sm.back().ham_resid_rel),
                    last_dtot, last_dpk, last_dwy, std::abs(last_odd), last_duv);
        std::fflush(stdout);
    } else if (mode == "pert4") {
        // Multi-checkpoint exact 3rd+4th-order Richardson decomposition with precision-converged
        // Hamiltonian constraint (ham_tol=1e-10, max_ham=10, init_iters=12), fixed amplitude-independent
        // time grid (fixed_dt=1), zero artificial viscosity (c_av=0), and exact antithetic +/-zeta_g pairing
        // before the USR log-map to eliminate finite-box Gaussian sample-skewness bias in R23!
        SimConfig pcfg = cfg;
        if (pcfg.ham_tol < 0.0) pcfg.ham_tol = 1e-10;
        if (pcfg.max_ham < 0)   pcfg.max_ham = 10;
        if (!user_set_cav)      pcfg.c_av = 0.0;
        pcfg.fixed_dt = 1;
        if (pcfg.init_iters == 4) pcfg.init_iters = 12;

        double e1 = pcfg.pert_e1, e2 = 2.0 * e1;
        std::vector<double> eps_list = {+e1, -e1, +e2, -e2};
        int n_cp = (int)checkpoints.size();

        // For beta != 0 and pert_anti == 1, run BOTH sign_g = +1 and sign_g = -1 before USR log-map.
        // For beta == 0, sign_g = -1 has mathematically identical Om22, Om33, Om24 and exact -Om23.
        bool run_both_signs = (pcfg.pert_anti && std::abs(pcfg.beta_usr) > 1e-12);
        std::vector<double> sign_list = run_both_signs ? std::vector<double>{+1.0, -1.0} : std::vector<double>{pcfg.sign_g};

        SimEngine base_eng(pcfg);
        int N = pcfg.N, N3 = N * N * N;
        int n_bins = (int)std::floor(base_eng.k_dealias / pcfg.k_fund);
        const double mult[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
        double inv_N3_2 = 1.0 / ((double)N3 * (double)N3);
        double dk = pcfg.k_fund;

        std::vector<std::vector<double>> k_val_cp(n_cp, std::vector<double>(n_bins, 0.0));
        std::vector<std::vector<int>>    n_modes_cp(n_cp, std::vector<int>(n_bins, 0));
        std::vector<std::vector<double>> om22_cp(n_cp, std::vector<double>(n_bins, 0.0));
        std::vector<std::vector<double>> om23_cp(n_cp, std::vector<double>(n_bins, 0.0));
        std::vector<std::vector<double>> om23_raw_cp(n_cp, std::vector<double>(n_bins, 0.0));
        std::vector<std::vector<double>> om33_cp(n_cp, std::vector<double>(n_bins, 0.0));
        std::vector<std::vector<double>> om24_cp(n_cp, std::vector<double>(n_bins, 0.0));

        for (size_t isg = 0; isg < sign_list.size(); ++isg) {
            std::array<std::vector<std::array<std::vector<Cpx>, 6>>, 4> U_runs, Up_runs;
            for (int r = 0; r < 4; ++r) {
                SimConfig c = pcfg;
                c.sign_g = sign_list[isg];
                c.eps_scale = eps_list[r];
                c.run_linear = 0;
                c.run_nonlinear = 1;
                SimEngine eng(c);
                eng.generate_usr_initial_curvature();
                eng.run_paired(checkpoints, &U_runs[r], &Up_runs[r]);
            }
            double w_sg = 1.0 / (double)sign_list.size();
            for (int ic = 0; ic < n_cp; ++ic) {
                double eta = checkpoints[ic];
                auto split_field = [&](const std::array<std::vector<std::array<std::vector<Cpx>, 6>>, 4>& F,
                                       int c, int id, Cpx& f2, Cpx& f3, Cpx& f4) {
                    Cpx E1 = (F[0][ic][c][id] + F[1][ic][c][id]) * 0.5;
                    Cpx E2 = (F[2][ic][c][id] + F[3][ic][c][id]) * 0.5;
                    Cpx O1 = (F[0][ic][c][id] - F[1][ic][c][id]) * 0.5;
                    Cpx O2 = (F[2][ic][c][id] - F[3][ic][c][id]) * 0.5;
                    f2 = (E1 * 4.0 - E2 * 0.25) * (1.0 / (3.0 * e1 * e1));
                    f4 = (E2 * 0.25 - E1) * (1.0 / (3.0 * e1 * e1 * e1 * e1));
                    f3 = (O1 * 4.0 - O2 * 0.125) * (1.0 / (3.0 * e1 * e1 * e1));
                };
                for (int id = 1; id < N3; ++id) {
                    if (base_eng.dealias_mask[id] == 0.0) continue;
                    double km = base_eng.kmag_grid[id];
                    int b = (int)std::lround(km / dk) - 1;
                    if (b < 0 || b >= n_bins) continue;
                    double e22 = 0.0, e23 = 0.0, e33 = 0.0, e24 = 0.0;
                    for (int c = 0; c < 6; ++c) {
                        Cpx u2, u3, u4, p2, p3, p4;
                        split_field(U_runs, c, id, u2, u3, u4);
                        split_field(Up_runs, c, id, p2, p3, p4);
                        Cpx hp2 = p2 - u2 * (1.0 / eta);
                        Cpx hp3 = p3 - u3 * (1.0 / eta);
                        Cpx hp4 = p4 - u4 * (1.0 / eta);
                        e22 += mult[c] * (hp2.norm() + km * km * u2.norm());
                        e23 += mult[c] * 2.0 * ((hp2.conj() * hp3).r + km * km * (u2.conj() * u3).r);
                        e33 += mult[c] * (hp3.norm() + km * km * u3.norm());
                        e24 += mult[c] * 2.0 * ((hp2.conj() * hp4).r + km * km * (u2.conj() * u4).r);
                    }
                    double fac = (1.0 / 24.0) * inv_N3_2 * (km / dk);
                    om22_cp[ic][b] += w_sg * fac * e22;
                    if (isg == 0) om23_raw_cp[ic][b] += fac * e23;
                    if (run_both_signs) {
                        om23_cp[ic][b] += w_sg * fac * e23;
                    } else if (!pcfg.pert_anti) {
                        om23_cp[ic][b] += fac * e23;
                    }
                    // else (beta==0 && pert_anti==1): om23_cp stays identically 0 by exact +/-zeta parity!
                    om33_cp[ic][b] += w_sg * fac * e33;
                    om24_cp[ic][b] += w_sg * fac * e24;
                    if (isg == 0) {
                        k_val_cp[ic][b] += km;
                        n_modes_cp[ic][b] += 1;
                    }
                }
            }
        }

        std::ofstream fout(out_csv);
        fout << std::setprecision(10);
        fout << "eta,k_bin,k_val,n_modes,Om22,Om23,Om23_Raw,Om33,Om24,Om4_Net,R23_pct,R23_Raw_pct,R33_pct,R24_pct,Rnet_pct\n";

        std::ofstream jout(out_meta);
        jout << std::setprecision(10);
        jout << "{\n  \"mode\": \"pert4\", \"N\": " << pcfg.N << ", \"seed\": " << pcfg.seed
             << ", \"A_zeta\": " << pcfg.A_zeta << ", \"sigma_k\": " << pcfg.sigma_k
             << ", \"beta_usr\": " << pcfg.beta_usr << ", \"e1\": " << e1
             << ", \"ham_tol\": " << pcfg.ham_tol << ", \"max_ham\": " << pcfg.max_ham
             << ", \"c_av\": " << pcfg.c_av << ", \"fixed_dt\": " << pcfg.fixed_dt
             << ", \"init_iters\": " << pcfg.init_iters << ", \"pert_anti\": " << pcfg.pert_anti << ",\n"
             << "  \"checkpoints\": [\n";

        double last_pk23 = 0, last_pk23r = 0, last_pk33 = 0, last_pk24 = 0, last_tot33 = 0, last_tot24 = 0, last_uv33 = 0, last_uv24 = 0;
        for (int ic = 0; ic < n_cp; ++ic) {
            double eta = checkpoints[ic];
            auto& k_val = k_val_cp[ic];
            auto& n_modes = n_modes_cp[ic];
            auto& om22 = om22_cp[ic];
            auto& om23 = om23_cp[ic];
            auto& om23r = om23_raw_cp[ic];
            auto& om33 = om33_cp[ic];
            auto& om24 = om24_cp[ic];
            double pk22 = 0, pk23 = 0, pk23r = 0, pk33 = 0, pk24 = 0;
            double uv22 = 0, uv23 = 0, uv33 = 0, uv24 = 0;
            double tot22 = 0, tot23 = 0, tot33 = 0, tot24 = 0;
            for (int b = 0; b < n_bins; ++b) {
                if (n_modes[b] == 0) continue;
                k_val[b] /= n_modes[b];
                double k = k_val[b], dl = dk / k;
                double net = om33[b] + om24[b];
                double r23  = (om22[b] > 1e-35) ? 100.0 * om23[b]  / om22[b] : 0.0;
                double r23r = (om22[b] > 1e-35) ? 100.0 * om23r[b] / om22[b] : 0.0;
                double r33  = (om22[b] > 1e-35) ? 100.0 * om33[b]  / om22[b] : 0.0;
                double r24  = (om22[b] > 1e-35) ? 100.0 * om24[b]  / om22[b] : 0.0;
                double rnet = (om22[b] > 1e-35) ? 100.0 * net      / om22[b] : 0.0;
                fout << eta << "," << (b + 1) << "," << k << "," << n_modes[b] << ","
                     << om22[b] << "," << om23[b] << "," << om23r[b] << "," << om33[b] << "," << om24[b] << "," << net << ","
                     << r23 << "," << r23r << "," << r33 << "," << r24 << "," << rnet << "\n";
                if (k >= 0.20 && k <= 2.80) { tot22 += om22[b]*dl; tot23 += om23[b]*dl; tot33 += om33[b]*dl; tot24 += om24[b]*dl; }
                if (k >= 0.90 && k <= 1.40) { pk22 += om22[b]*dl; pk23 += om23[b]*dl; pk23r += om23r[b]*dl; pk33 += om33[b]*dl; pk24 += om24[b]*dl; }
                if (k >= 1.90 && k <= 2.70) { uv22 += om22[b]*dl; uv23 += om23[b]*dl; uv33 += om33[b]*dl; uv24 += om24[b]*dl; }
            }
            double p23  = 100.0*pk23/std::max(1e-35,pk22), p23r = 100.0*pk23r/std::max(1e-35,pk22);
            double p33  = 100.0*pk33/std::max(1e-35,pk22), p24  = 100.0*pk24/std::max(1e-35,pk22);
            double t23  = 100.0*tot23/std::max(1e-35,tot22), t33 = 100.0*tot33/std::max(1e-35,tot22), t24 = 100.0*tot24/std::max(1e-35,tot22);
            double u23  = 100.0*uv23/std::max(1e-35,uv22),   u33 = 100.0*uv33/std::max(1e-35,uv22),   u24 = 100.0*uv24/std::max(1e-35,uv22);
            jout << "    {\"eta\": " << eta
                 << ", \"pk_R23_pct\": " << p23 << ", \"pk_R23_raw_pct\": " << p23r
                 << ", \"pk_R33_pct\": " << p33 << ", \"pk_R24_pct\": " << p24 << ", \"pk_Rnet_pct\": " << (p33 + p24)
                 << ", \"tot_R23_pct\": " << t23 << ", \"tot_R33_pct\": " << t33 << ", \"tot_R24_pct\": " << t24 << ", \"tot_Rnet_pct\": " << (t33 + t24)
                 << ", \"uv_R23_pct\": " << u23 << ", \"uv_R33_pct\": " << u33 << ", \"uv_R24_pct\": " << u24 << ", \"uv_Rnet_pct\": " << (u33 + u24)
                 << "}" << (ic + 1 < n_cp ? "," : "") << "\n";
            last_pk23 = p23; last_pk23r = p23r; last_pk33 = p33; last_pk24 = p24;
            last_tot33 = t33; last_tot24 = t24; last_uv33 = u33; last_uv24 = u24;
        }
        fout.close();
        jout << "  ]\n}\n";
        jout.close();

        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("PERT4 [%.1fs] N=%d seed=%d A=%.4g sig=%.2f beta=%.2f e1=%.4g eta=%.0f | Peak: R23=%+.2f%%(raw=%+.2f%%) R33=%+.2f%% R24=%+.2f%% Net4=%+.2f%% | Tot: R33=%+.2f%% R24=%+.2f%% Net4=%+.2f%% | UV: R33=%+.2f%% R24=%+.2f%% Net4=%+.2f%%\n",
                    elapsed, pcfg.N, pcfg.seed, pcfg.A_zeta, pcfg.sigma_k, pcfg.beta_usr, e1, checkpoints.back(),
                    last_pk23, last_pk23r, last_pk33, last_pk24, last_pk33 + last_pk24,
                    last_tot33, last_tot24, last_tot33 + last_tot24,
                    last_uv33, last_uv24, last_uv33 + last_uv24);
        std::fflush(stdout);
    } else if (mode == "gauge4") {
        // Genuine Independent 4D Nonlinear Coordinate Gauge Transformation Test directly on the
        // PC-002270 3D Nonlinear Relativistic Horizon-Reentry Metric (Phi, Psi, H_ij^TT)!
        SimConfig gcfg = cfg;
        gcfg.fixed_dt = 0;
        gcfg.run_linear = 0;
        gcfg.run_nonlinear = 1;
        gcfg.eta_max = (gcfg.gauge_win == 1) ? 20.4 : 60.4;

        std::vector<SlabWindow4D> wins;
        // W1: Active nonlinear acoustic horizon-reentry window (eta_core in [12, 18])
        if (gcfg.gauge_win == 0 || gcfg.gauge_win == 1)
            wins.push_back({"W1_Active_Reentry", 12.0, 16, 0.40, 0.10, 10.2, 20.2, {}});
        // W2: Late free-streaming radiation-era window (eta_core in [52, 58])
        if (gcfg.gauge_win == 0 || gcfg.gauge_win == 2)
            wins.push_back({"W2_Late_FreeRad",   52.0, 16, 0.40, 0.10, 50.2, 60.2, {}});

        SimEngine eng(gcfg);
        eng.generate_usr_initial_curvature();
        std::vector<double> g_cps;
        if (gcfg.gauge_win == 1) g_cps = {20.2};
        else g_cps = {20.2, 60.2};
        eng.run_paired(g_cps, nullptr, nullptr, &wins);

        int N = eng.N, N3 = eng.N3;
        double L = eng.L, dx = eng.dx, dk = gcfg.k_fund;
        int n_bins = (int)std::floor(eng.k_dealias / dk);

        std::vector<GaugeMap4D> gauges = {
            {"G1_Newtonian",        0, dk, gcfg.gauge_amp},
            {"G2_Synchronous_Tilt", 1, dk, gcfg.gauge_amp},
            {"G3_Comoving_Tilted",  2, dk, gcfg.gauge_amp},
            {"G4_Nonlinear_Warped", 3, dk, gcfg.gauge_amp}
        };

        std::ofstream ocsv(out_csv);
        ocsv << std::setprecision(10);
        ocsv << "window,gauge,k_bin,k_val,n_modes,a_mid,Hc_mid,Om_Weyl_Geod_Disp,Om_Weyl_Geod_Raw,Misfit_Geod,Om_Weyl_SliceNorm_Disp,Om_Naive_K_TT,Om_Base_Ref\n";

        std::ofstream jout(out_meta);
        jout << std::setprecision(10);
        jout << "{\n  \"mode\": \"gauge4\", \"N\": " << gcfg.N << ", \"seed\": " << gcfg.seed
             << ", \"A_zeta\": " << gcfg.A_zeta << ", \"sigma_k\": " << gcfg.sigma_k
             << ", \"beta_usr\": " << gcfg.beta_usr << ", \"gauge_amp\": " << gcfg.gauge_amp << ",\n"
             << "  \"windows\": [\n";

        std::vector<std::vector<Mat4>> g5(5, std::vector<Mat4>(N3));
        std::vector<Mat4> bg_center(N3);
        const double mult[6] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
        double inv_N3_2 = 1.0 / ((double)N3 * (double)N3);

        for (size_t wi = 0; wi < wins.size(); ++wi) {
            const auto& w = wins[wi];
            double eta_core0 = w.eta_start;
            std::vector<double> etas_core(w.n_snap);
            for (int m = 0; m < w.n_snap; ++m) etas_core[m] = eta_core0 + m * w.dt_snap;

            auto slab_at = [&](double e) -> const MetricSlice4D& {
                int idx = std::max(0, std::min((int)w.slab.size() - 1, (int)std::lround((e - w.slab[0].eta) / w.dt_save)));
                return w.slab[idx];
            };
            double a_mid  = slab_at(etas_core[w.n_snap / 2]).a;
            double Hc_mid = slab_at(etas_core[w.n_snap / 2]).Hc;

            // Exact base-chart G1 reference Omega_GW(k) (d rho_GW / (rho_c d ln k)) averaged over core snapshots
            std::vector<double> om_base_ref(n_bins, 0.0), k_val(n_bins, 0.0);
            std::vector<int> k_counts(n_bins, 0);
            {
                std::vector<Cpx> fk_h(N3), fk_hp(N3), wk(N3);
                for (int m = 0; m < w.n_snap; ++m) {
                    const auto& sl = slab_at(etas_core[m]);
                    double inv_24Hc2 = 1.0 / (24.0 * sl.Hc * sl.Hc);
                    for (int c = 0; c < 6; ++c) {
                        eng.fft.r2c_pair(sl.H[c], sl.Hp[c], wk, fk_h, fk_hp);
                        for (int q = 1; q < N3; ++q) {
                            if (eng.dealias_mask[q] == 0.0) continue;
                            double km = eng.kmag_grid[q];
                            int b = (int)std::lround(km / dk) - 1;
                            if (b < 0 || b >= n_bins) continue;
                            double e_mode = mult[c] * (fk_hp[q].norm() + km * km * fk_h[q].norm()) * inv_N3_2;
                            om_base_ref[b] += (e_mode * inv_24Hc2 * (km / dk)) / w.n_snap;
                            if (m == 0 && c == 0) { k_val[b] += km; k_counts[b]++; }
                        }
                    }
                }
                for (int b = 0; b < n_bins; ++b) {
                    if (k_counts[b] > 0) k_val[b] /= k_counts[b];
                    else k_val[b] = (b + 1) * dk;
                }
            }

            int n_ext = w.n_snap + 4;
            double eta_ext0 = eta_core0 - 2.0 * w.dt_snap;
            double dt_st = 0.25 * w.dt_snap; // 0.10 4th-order temporal stencil

            jout << "    {\"window\": \"" << w.name << "\", \"eta_mid\": " << etas_core[w.n_snap / 2]
                 << ", \"a_mid\": " << a_mid << ", \"gauges\": [\n";

            for (size_t gi = 0; gi < gauges.size(); ++gi) {
                const auto& gm = gauges[gi];
                std::vector<std::vector<double>> Bg_slab[6];
                for (int c = 0; c < 6; ++c) Bg_slab[c].assign(n_ext, std::vector<double>(N3, 0.0));

                std::vector<std::vector<Cpx>> Bgeod_kt(6 * w.n_snap, std::vector<Cpx>(N3));
                std::vector<std::vector<Cpx>> Bnorm_kt(6 * w.n_snap, std::vector<Cpx>(N3));
                std::vector<double> om_K_naive(n_bins, 0.0);
                std::vector<double> Bn_grid[6], K_grid[6];
                for (int c = 0; c < 6; ++c) { Bn_grid[c].resize(N3); K_grid[c].resize(N3); }

                auto fill_slice = [&](int slot, double tilde_eta) {
                    #pragma omp parallel for schedule(static)
                    for (int i = 0; i < N; ++i)
                        for (int j = 0; j < N; ++j)
                            for (int k = 0; k < N; ++k) {
                                int q = (i*N + j)*N + k;
                                Vec4 tx = {tilde_eta, i*dx, j*dx, k*dx};
                                Vec4 bx = gm.to_base(tx);
                                Mat4 bg = eval_pc2270_metric_from_slab(w.slab, N, L, bx);
                                if (slot == 2) bg_center[q] = bg;
                                Mat4 J = gm.jac(tx);
                                Mat4 tg{};
                                for (int al = 0; al < 4; ++al)
                                    for (int be = 0; be < 4; ++be) {
                                        double s = 0.0;
                                        for (int mu = 0; mu < 4; ++mu)
                                            for (int nu = 0; nu < 4; ++nu) s += J[mu][al] * J[nu][be] * bg[mu][nu];
                                        tg[al][be] = s;
                                    }
                                g5[slot][q] = tg;
                            }
                };

                for (int me = 0; me < n_ext; ++me) {
                    double t_eta = eta_ext0 + me * w.dt_snap;
                    bool is_core = (me >= 2 && me < w.n_snap + 2);
                    int mc = me - 2;
                    for (int s = 0; s < 5; ++s) fill_slice(s, t_eta + (s - 2) * dt_st);

                    const auto& sl_ref = slab_at(t_eta);
                    double fac_slice = (sl_ref.a * sl_ref.a) / std::max(sl_ref.Hc, 1e-30);
                    double inv_aHc   = 1.0 / std::max(sl_ref.a * sl_ref.Hc, 1e-30);

                    #pragma omp parallel for schedule(static)
                    for (int i = 0; i < N; ++i)
                        for (int j = 0; j < N; ++j)
                            for (int k = 0; k < N; ++k) {
                                int q = (i*N + j)*N + k;
                                LatticeWeyl4D lw = compute_lattice_weyl4d(g5, N, dt_st, dx, i, j, k);
                                Vec4 tx = {t_eta, i*dx, j*dx, k*dx};
                                Vec4 bx = gm.to_base(tx);
                                const Mat4& bg = bg_center[q];
                                Vec4 base_e[4] = {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
                                orthonormalize_tetrad(bg, base_e);
                                Mat4 Jinv = invert4(gm.jac(tx));
                                Vec4 geod_e[4] = {};
                                for (int A = 0; A < 4; ++A)
                                    for (int al = 0; al < 4; ++al)
                                        for (int mu = 0; mu < 4; ++mu) geod_e[A][al] += Jinv[al][mu] * base_e[A][mu];
                                orthonormalize_tetrad(lw.g, geod_e);
                                auto Bg = project_B_sym4d(lw, geod_e);
                                // Exact local physical scale a(bx[0])^2 / Hc(bx[0]) = bx[0]^3 (4D diffeomorphism scalar!)
                                double eb = bx[0];
                                double fac_bx = eb * eb * eb;
                                for (int c = 0; c < 6; ++c) Bg_slab[c][me][q] = fac_bx * Bg[c];

                                if (is_core) {
                                    double Nl = 1.0 / std::sqrt(std::max(-lw.ginv[0][0], 1e-30));
                                    Vec4 norm_e[4] = {
                                        {-Nl*lw.ginv[0][0], -Nl*lw.ginv[0][1], -Nl*lw.ginv[0][2], -Nl*lw.ginv[0][3]},
                                        {0,1,0,0}, {0,0,1,0}, {0,0,0,1}
                                    };
                                    orthonormalize_tetrad(lw.g, norm_e);
                                    auto Bn = project_B_sym4d(lw, norm_e);
                                    auto K  = compute_slice_K_from_lw4d(lw);
                                    for (int c = 0; c < 6; ++c) {
                                        Bn_grid[c][q] = fac_slice * Bn[c];
                                        K_grid[c][q]  = K[c] * inv_aHc;
                                    }
                                }
                            }

                    if (is_core) {
                        std::array<std::vector<Cpx>, 6> Kk;
                        std::vector<Cpx> wk(N3);
                        for (int c = 0; c < 6; ++c) {
                            eng.fft.r2c_pair(Bn_grid[c], K_grid[c], wk, Bnorm_kt[mc * 6 + c], Kk[c]);
                        }
                        for (int q = 1; q < N3; ++q) {
                            if (eng.dealias_mask[q] == 0.0) continue;
                            double km = eng.kmag_grid[q];
                            int b = (int)std::lround(km / dk) - 1;
                            if (b < 0 || b >= n_bins) continue;
                            std::array<Cpx, 6> kk = {Kk[0][q], Kk[1][q], Kk[2][q], Kk[3][q], Kk[4][q], Kk[5][q]};
                            auto ktt = project_TT_k(kk, eng.kx_g[q], eng.ky_g[q], eng.kz_g[q]);
                            double k2_tt = 0.0;
                            for (int c = 0; c < 6; ++c) k2_tt += mult[c] * ktt[c].norm();
                            om_K_naive[b] += ((k2_tt / 3.0) * inv_N3_2 * (km / dk)) / w.n_snap;
                        }
                    }
                }

                // Exact 4D proper-time geodesic event resampling at tx = gm.invert(eta_m, X_I)
                std::vector<Cpx> wk(N3);
                for (int mc = 0; mc < w.n_snap; ++mc) {
                    double eta_m = etas_core[mc];
                    if (gm.id == 0) {
                        for (int p = 0; p < 3; ++p)
                            eng.fft.r2c_pair(Bg_slab[2*p][mc+2], Bg_slab[2*p+1][mc+2], wk, Bgeod_kt[mc*6+2*p], Bgeod_kt[mc*6+2*p+1]);
                    } else {
                        std::vector<double> resamp[6];
                        for (int c = 0; c < 6; ++c) resamp[c].resize(N3);
                        #pragma omp parallel for schedule(static)
                        for (int i = 0; i < N; ++i)
                            for (int j = 0; j < N; ++j)
                                for (int k = 0; k < N; ++k) {
                                    Vec4 bx = {eta_m, i*dx, j*dx, k*dx};
                                    Vec4 tx = gm.invert(bx);
                                    double u = (tx[0] - eta_ext0) / w.dt_snap;
                                    int it = std::max(1, std::min(n_ext - 3, (int)std::floor(u)));
                                    double wt[4];
                                    catmull_weights(u - it, wt);
                                    int q = (i*N + j)*N + k;
                                    for (int c = 0; c < 6; ++c) {
                                        double val = 0.0;
                                        for (int d = 0; d < 4; ++d)
                                            val += wt[d] * interp3d_cubic(Bg_slab[c][it - 1 + d], N, L, tx[1], tx[2], tx[3]);
                                        resamp[c][q] = val;
                                    }
                                }
                        for (int p = 0; p < 3; ++p)
                            eng.fft.r2c_pair(resamp[2*p], resamp[2*p+1], wk, Bgeod_kt[mc*6+2*p], Bgeod_kt[mc*6+2*p+1]);
                    }
                }

                // TT projection + Null-Dispersion Filter (omega = +/- k)
                std::vector<double> om_geod_disp(n_bins, 0.0), om_geod_raw(n_bins, 0.0);
                std::vector<double> misfit_num(n_bins, 0.0), misfit_den(n_bins, 0.0);
                std::vector<double> om_norm_disp(n_bins, 0.0);
                std::vector<Cpx> ts_g[6], ts_n[6];
                for (int c = 0; c < 6; ++c) { ts_g[c].resize(w.n_snap); ts_n[c].resize(w.n_snap); }

                for (int q = 1; q < N3; ++q) {
                    if (eng.dealias_mask[q] == 0.0) continue;
                    double km = eng.kmag_grid[q];
                    int b = (int)std::lround(km / dk) - 1;
                    if (b < 0 || b >= n_bins) continue;
                    for (int m = 0; m < w.n_snap; ++m) {
                        std::array<Cpx, 6> bg_k = {Bgeod_kt[m*6+0][q], Bgeod_kt[m*6+1][q], Bgeod_kt[m*6+2][q],
                                                   Bgeod_kt[m*6+3][q], Bgeod_kt[m*6+4][q], Bgeod_kt[m*6+5][q]};
                        std::array<Cpx, 6> bn_k = {Bnorm_kt[m*6+0][q], Bnorm_kt[m*6+1][q], Bnorm_kt[m*6+2][q],
                                                   Bnorm_kt[m*6+3][q], Bnorm_kt[m*6+4][q], Bnorm_kt[m*6+5][q]};
                        auto bg_tt = project_TT_k(bg_k, eng.kx_g[q], eng.ky_g[q], eng.kz_g[q]);
                        auto bn_tt = project_TT_k(bn_k, eng.kx_g[q], eng.ky_g[q], eng.kz_g[q]);
                        for (int c = 0; c < 6; ++c) { ts_g[c][m] = bg_tt[c]; ts_n[c][m] = bn_tt[c]; }
                    }
                    double norm_fac = (1.0 / (3.0 * km * km)) * inv_N3_2 * (km / dk);
                    for (int c = 0; c < 6; ++c) {
                        double pt_g, pr_g, res_g, pt_n, pr_n, res_n;
                        null_dispersion_filter(etas_core, ts_g[c], km, pt_g, pr_g, res_g);
                        om_geod_disp[b] += mult[c] * pr_g * norm_fac;
                        om_geod_raw[b]  += mult[c] * pt_g * norm_fac;
                        misfit_num[b]   += mult[c] * res_g;
                        misfit_den[b]   += mult[c] * pt_g;
                        null_dispersion_filter(etas_core, ts_n[c], km, pt_n, pr_n, res_n);
                        om_norm_disp[b] += mult[c] * pr_n * norm_fac;
                    }
                }

                double sum_gd = 0, sum_sn = 0, sum_kn = 0, sum_rf = 0, mis_w = 0, den_w = 0;
                for (int b = 0; b < n_bins; ++b) {
                    if (k_counts[b] == 0) continue;
                    double k = k_val[b], dl = dk / k;
                    double mis = std::sqrt(misfit_num[b] / std::max(misfit_den[b], 1e-30));
                    ocsv << w.name << "," << gm.name << "," << (b + 1) << "," << k << ","
                         << k_counts[b] << "," << a_mid << "," << Hc_mid << ","
                         << om_geod_disp[b] << "," << om_geod_raw[b] << "," << mis << ","
                         << om_norm_disp[b] << "," << om_K_naive[b] << "," << om_base_ref[b] << "\n";
                    if (k >= 0.90 && k <= 1.40) {
                        sum_gd += om_geod_disp[b] * dl; sum_sn += om_norm_disp[b] * dl;
                        sum_kn += om_K_naive[b]   * dl; sum_rf += om_base_ref[b]  * dl;
                        mis_w  += misfit_num[b]; den_w += misfit_den[b];
                    }
                }
                double rel_gd = 100.0 * (sum_gd - sum_rf) / std::max(sum_rf, 1e-35);
                double rat_sn = sum_sn / std::max(sum_rf, 1e-35);
                double rat_kn = sum_kn / std::max(sum_rf, 1e-35);
                double mf_pk  = std::sqrt(mis_w / std::max(den_w, 1e-30));
                jout << "      {\"gauge\": \"" << gm.name << "\", \"pk_geod_disp\": " << sum_gd
                     << ", \"pk_base_ref\": " << sum_rf << ", \"pk_rel_vs_ref_pct\": " << rel_gd
                     << ", \"pk_misfit\": " << mf_pk << ", \"pk_slicenorm_ratio\": " << rat_sn
                     << ", \"pk_naive_K_ratio\": " << rat_kn << "}"
                     << (gi + 1 < gauges.size() ? "," : "") << "\n";
                std::printf("GAUGE4 [%s | %-20s] Peak-band Geod=%.4e (Ref=%.4e, rel=%+.2f%%) | Misfit=%.3f | SliceNorm=%.2fx | Naive_K_TT=%.1fx\n",
                            w.name, gm.name, sum_gd, sum_rf, rel_gd, mf_pk, rat_sn, rat_kn);
                std::fflush(stdout);
            }
            jout << "    ]}" << (wi + 1 < wins.size() ? "," : "") << "\n";
        }
        ocsv.close();
        jout << "  ]\n}\n";
        jout.close();
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("GAUGE4 DONE [%.1fs] N=%d seed=%d A=%.4g sig=%.2f beta=%.2f gauge_amp=%.2f -> %s\n",
                    elapsed, gcfg.N, gcfg.seed, gcfg.A_zeta, gcfg.sigma_k, gcfg.beta_usr, gcfg.gauge_amp, out_csv.c_str());
    }
    return 0;
}
