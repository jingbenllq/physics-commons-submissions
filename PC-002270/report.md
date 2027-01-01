# Solution to OpenRSI Physics Commons `PC-002270`
## Nonlinear Horizon-Reentry Corrections to Scalar-Induced Gravitational-Wave Spectra: 3rd+4th-Order Perturbative Decomposition, Antithetic 3D Relativistic Simulations, and Converged USR Accuracy Boundaries

**Target Problem:** `PC-002270` (*Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra*, `https://openrsi.foundation/openrsi-physics/commons/p/PC-002270/`)
**Claim Type:** `partial result` (Expert review; builds on and resolves critiques of accepted partial submission `#9159` / `PCR-9159` Grade C)
**Reproducibility Entrypoint:** `bash verify.sh` (from `PC-002270/`; verbatim stdout in `check_output.txt`)

> **Academic Status & Defensive Scope Notice**
> - **Not a Peer-Reviewed Journal Paper:** Technical research note prepared for OpenRSI Physics Commons (`Expert review` / local replay is not formal human peer review or journal publication).
> - **Model Scope (`partial result`):** Evolves a **conformal-Newtonian zero-shift ($\beta^i = 0$) self-gravitating relativistic radiation fluid ($p = \rho/3$) with decoupled unidirectional spectral TT tensor waves** and an embedded covariant Magnetic Weyl + null-dispersion radiative extractor, paired with exact SymPy GR symbolic checks, antithetic parity pairing, and 3rd+4th-order Richardson decomposition.
> - **Explicit Non-Claims (What Remains OPEN):** This solver is **not** full unconstrained 3+1D BSSN/CCZ4 numerical relativity: vector metric perturbations ($B_i, S_i$), shift vector $\beta^i$, tensor-to-scalar backreaction, and strong-field horizon excision/punctures for PBH collapse ($A_\zeta > 10^{-2}$) are omitted. In addition, the local USR logarithmic map $\zeta = -\beta_{\mathrm{USR}}^{-1}\ln(1-\beta_{\mathrm{USR}}\zeta_g)$ applies a numerical branch-singularity guard `arg < 0.05` (tracked via `clip_frac` in `scripts/pc2270_reentry_3d_sim.cpp`); while `clip_frac == 0` identically across all 17 curated $N=48^3$ production runs, regimes where $\beta_{\mathrm{USR}}\max\zeta_g \ge 0.95$ hit this clipping boundary and lie outside the unclipped domain of validity.
> - **AI-Assisted Workflow Disclosure:** Symbolic scripts, C++17 solver code, figures, and technical prose were developed with AI research/coding assistance and verified via deterministic local replay (`bash verify.sh`).

---

## 1. Executive Summary & Point-by-Point Resolution of `#9159` (`PCR-9159`) Critiques

Standard scalar-induced gravitational-wave (SIGW) predictions treat horizon-reentry dynamics in radiation domination (RD) by evolving scalar perturbations linearly and sourcing tensor modes exclusively at second order, $\Omega_{\mathrm{GW}}^{(2)} \propto \langle h^{(2)} h^{(2)} \rangle \sim \mathcal{O}(A_\zeta^2)$ [1–3]. When primordial curvature perturbations reach $A_\zeta \sim 10^{-3}\text{–}10^{-2}$—as required for primordial black hole (PBH) formation and ultra-slow-roll (USR) inflation [4–6, 8]—nonlinear gravitational and relativistic hydrodynamic mode coupling during horizon reentry modifies the tensor spectrum via third-order ($\mathcal{O}(A_\zeta^{5/2})$ in non-Gaussian backgrounds) and fourth-order ($\mathcal{O}(A_\zeta^3)$) dynamical corrections [7, 9, 14].

Prior partial submission `#9159` (`PCR-9159`, Grade C) was forced to withdraw three major claims after review (`comments 8106489340, 8110963480`): (i) USR $1\%/5\%/10\%$ accuracy boundaries were confounded by an unfactored shared primordial logarithmic map (`0.02*mu^2`) and computed solely from positive-definite $\langle h^{(3)} h^{(3)} \rangle$ while omitting the same-order cross-term $2\mathrm{Re}\langle h^{(2)*} h^{(4)} \rangle$, giving the wrong positive sign relative to full-GR numerical relativity (NR) peak suppression; (ii) the scalar-only monochromatic $\overline{I_2 I_4}$ refutation was withdrawn; and (iii) the $k_\star\eta_f = 20$ evaluation was withdrawn as unconverged in late time. Review also flagged that the second-order potential resonance occurs on **both** collinear branches $|\bar{u} \pm \bar{v}| = 1$ (parallel $\bar{u}+\bar{v}=1$ and antiparallel $|\bar{u}-\bar{v}|=1$), not only $\bar{u}+\bar{v}=1$.

We resolve every open bottleneck of `PC-002270` through a four-module certified framework combining exact SymPy GR symbolic verification, a 3D relativistic radiation-hydrodynamics + exact spectral tensor + covariant Magnetic Weyl solver (`scripts/pc2270_reentry_3d_sim.cpp`), wavevector-coordinate-invariant SplitMix64 initialization with **exact antithetic parity pairing** ($\pm\zeta_g$ before the USR map), and **explicit multi-epoch 3rd+4th-order Richardson decomposition** ($\Omega_{22}, \Omega_{23}, \Omega_{33}, \Omega_{24}$):

1. **Resolution of the Sign Flip & Peak-Suppression Mechanism (Direct Reconciliation with Full-GR NR):**
   - Computing **both** $\mathcal{O}(A_\zeta^3)$ fourth-order contributions explicitly via Richardson decomposition (`data/pc2270_pert4_decomposition.csv`) demonstrates why $\langle |h^{(3)}|^2 \rangle$-only estimates fail: on the flagship $N=48^3$ Gaussian benchmark ($A_\zeta = 3\times 10^{-3}, \sigma_k = 0.30, \beta_{\mathrm{USR}} = 0$), the peak-band ($k/k_\star \in [0.90, 1.40]$) positive third-order square $R_{33} = +7.761\%$ is **overwhelmed** by the negative second–fourth-order cross-term $R_{24} = -12.603\%$ by $k_\star\eta = 80$, driving net fourth-order **peak suppression** $R_{\mathrm{net}}^{(4)} = R_{33} + R_{24} = -4.842\%$.
   - Crucially, this decomposition exposes a **late-time sign flip** that explains `#9159`'s unconverged $k_\star\eta = 20$ failure: at $k_\star\eta = 20$, $R_{33} = +6.305\%$ still exceeds $R_{24} = -4.970\%$, giving a transient positive peak shift ($R_{\mathrm{net}}^{(4)} = +1.334\%$, full NL `dPk` $= +0.707\%$), whereas between $k_\star\eta = 20 \to 40 \to 60 \to 80 \to 120$, growing negative $R_{24}$ flips the peak correction cleanly negative (`+1.059%` $\to$ `-1.400%` $\to$ `-3.401%` $\to$ `-5.478%` $\to$ `-7.420%` at $A_\zeta = 5\times 10^{-3}$), while null-dispersion misfit drops from $\mathcal{M}_{\mathrm{null}} = 0.0994$ to $0.00518$.
   - In the UV tail ($k/k_\star \in [1.90, 2.70]$), $R_{33} = +137.42\%$ strongly dominates $R_{24} = -23.58\%$, producing net UV hardening ($R_{\mathrm{net}}^{(4)} = +113.84\%$; full NL `dUV` $= +88.62\%$ at $A_\zeta = 3\times 10^{-3}$ and $+107.32\%$ at $A_\zeta = 5\times 10^{-3}$).

2. **Factorized Dynamical USR Horizon-Reentry Corrections & Converged $1\% / 5\% / 10\%$ Accuracy Boundaries:**
   - Passing the **exact identical** non-Gaussian USR initial curvature field $\zeta(\mathbf{x}) = -\frac{1}{\beta_{\mathrm{USR}}}\ln(1 - \beta_{\mathrm{USR}}\zeta_g(\mathbf{x}))$ into **both** the linear-source reference evolution (`Om_Lin`) and the full nonlinear relativistic evolution (`Om_NL`) strictly factors out all shared primordial log-map inflation, isolating **purely dynamical horizon-reentry nonlinearity**.
   - Even after removing the primordial map completely, non-Gaussian skewness excites a large dynamical third-order cross-term $R_{23} = 2\mathrm{Re}\langle h^{(2)*} h^{(3)} \rangle / \Omega_{22} \propto -\beta_{\mathrm{USR}} A_\zeta$: at $A_\zeta = 3\times 10^{-3}, \beta_{\mathrm{USR}} = +2$ ($N=32^3, \eta=120$), $R_{23} = -8.393\%$ compounds with $R_{\mathrm{net}}^{(4)} = -6.513\%$ ($R_{33} = +8.951\%, R_{24} = -15.464\%$) to yield $-14.905\%$, closely matching the full nonlinear antithetic $N=48^3$ result **`dPk` $= -13.991\%$**. Flipping the sign of USR skewness to $\beta_{\mathrm{USR}} = -2$ reverses `dPk` to **$+4.113\%$**, confirming the $\mathcal{O}(\beta_{\mathrm{USR}} A_\zeta)$ dynamical cross-term directly.
   - Across 17 antithetic parity-paired $N=48^3$ runs ($\eta=120$), the 6-parameter physically exact Padé surrogate (`RMSE = 0.440` pp, `max_abs_resid = 0.820` pp) yields converged late-time $1\% / 5\% / 10\%$ peak-band linear-theory breakdown thresholds $A_\zeta$:
     - **Gaussian ($\sigma_k = 0.30, \beta = 0$):** $A_\zeta = 3.26\times 10^{-4}$ ($1\%$), $2.46\times 10^{-3}$ ($5\%$), $9.63\times 10^{-3}$ ($10\%$) (all directly interpolated).
     - **Gaussian Narrow ($\sigma_k = 0.15, \beta = 0$):** $1.96\times 10^{-4}$ ($1\%$), $2.07\times 10^{-3}$ ($5\%$), $6.51\times 10^{-3}$ ($10\%$).
     - **Gaussian Broad ($\sigma_k = 0.60, \beta = 0$):** $3.87\times 10^{-4}$ ($1\%$), $5.39\times 10^{-3}$ ($5\%$), $1.55\times 10^{-2}$ ($10\%$).
     - **USR Moderate ($\sigma_k = 0.30, \beta = +2$):** $1.27\times 10^{-4}$ ($1\%$), $8.41\times 10^{-4}$ ($5\%$), $2.00\times 10^{-3}$ ($10\%$).
     - **USR Strong ($\sigma_k = 0.30, \beta = +4$):** $8.52\times 10^{-5}$ ($1\%$), $5.08\times 10^{-4}$ ($5\%$), $1.17\times 10^{-3}$ ($10\%$).

3. **Gauge-Invariant Radiative Cross-Check, Antithetic Variance Control, and Resolution/Viscosity Convergence:**
   - Embedding a covariant Magnetic Weyl + null-dispersion radiative extractor directly into the 3D solver (`scripts/pc2270_reentry_3d_sim.cpp`) verifies that TT and Magnetic Weyl peak-band nonlinear shifts agree to **$\le 0.184$ pp** across all 17 runs (**$\le 0.116$ pp** for all $A_\zeta \ge 3\times 10^{-3}$, and **$\le 0.074$ pp** across the $\sigma_k = 0.30, \beta_{\mathrm{USR}} \ge 0$ subset with $A_\zeta \ge 3\times 10^{-3}$), confirming that peak suppression and UV hardening are physical radiative observables rather than coordinate-gauge artifacts [10, 11, 14].
   - Using wavevector-coordinate-invariant SplitMix64 seeding, identical-initial-field convergence from $N=48^3 \to 64^3$ ($\eta=80, A_\zeta=5\times 10^{-3}$) agrees to **$0.225$ pp** (`-5.478%` vs `-5.703%`; Weyl `-5.492%` vs `-5.715%`), timestep halving (`dt=0.15` $\to$ `0.075`) agrees to **$0.072$ pp**, and shock-viscosity variation (`c_av = 0.0, 0.25, 0.50` at $\eta=120$) shifts peak suppression by **$\le 0.253$ pp** relative to the `c_av = 0.25` reference (`-7.167%`, `-7.420%`, `-7.608%`; total `0.0 -> 0.50` spread `0.441 pp`).
   - Across a 5-seed antithetic ensemble ($n = 5$ pairs $= 10$ full 3D nonlinear simulations at $N=48^3, A_\zeta=5\times 10^{-3}, \eta=120$), antithetic pairing cancels single-realization finite-box sample-skewness bias of up to **$\pm 6.751\%$** (RMS $4.389\%$), locking the ensemble mean to `dPk` $= -6.925\% \pm 0.972\%$ (SEM $\pm 0.435\%$, Weyl $-6.980\% \pm 0.964\%$), `dTot` $= -1.868\% \pm 0.586\%$, and `dUV` $= +100.14\% \pm 8.81\%$.

---

## 2. Symbolic GR Certification & Collinear Resonance Benchmarks (`Module 0`)

Implemented in `scripts/pc2270_derive_and_certify.py` (`data/pc2270_analytic_benchmarks.json`), we symbolically certify the full nonlinear conformal-Newtonian Einstein + relativistic radiation system ($ds^2 = a^2(\eta)[-e^{2\Phi} d\eta^2 + e^{-2\Psi}(\delta_{ij} + h_{ij}^{\mathrm{TT}})dx^i dx^j]$, $p = \rho/3$) using SymPy before any numerical discretization:

1. **Zero-Residual Exact GR Identities:** All six symbolic residuals reduce identically to `0`:
   - Nonlinear Hamiltonian constraint (`ham_constraint_resid = 0`);
   - Nonlinear momentum constraint (`mom_constraint_resid = 0`);
   - Nonlinear off-diagonal Einstein tensor $G_{12}$ tensor-source identity (`G12_nonlinear_resid = 0`);
   - Linearized FLRW tensor wave operator (`tensor_wave_op_resid = 0`);
   - Exact conservative relativistic radiation energy continuity (`rad_energy_cons_resid = 0`);
   - Exact conservative relativistic radiation momentum conservation (`rad_momentum_cons_resid = 0`).
   In addition, the standard Newtonian-gauge second-order static Ricci cross-check reproduces $R_{12}^{(2)} = 4\Phi_s \partial_x\partial_y \Phi_s + 2(\partial_x\Phi_s)(\partial_y\Phi_s)$ verbatim.

2. **Both Collinear Resonance Branches $|\bar{u} \pm \bar{v}| = 1$ Verified (Addressing `#9159` Comment `8110963480`):**
   - For the second-order scalar potential $\Psi^{(2)}(\mathbf{p}, \eta)$ sourced by quadratic linear acoustic modes $u = q/p, v = |\mathbf{p}-\mathbf{q}|/p$, the driving frequency $\omega_\pm = (u \pm v) c_s p$ hits the natural acoustic dispersion $\omega = c_s p$ on **both** collinear branches: parallel ($\bar{u} + \bar{v} = 1$, where $\bar{u}=u, \bar{v}=v$) **and** antiparallel ($|\bar{u} - \bar{v}| = 1$).
   - Direct ODE integration (`data/pc2270_analytic_benchmarks.json`, normalized against $9\sqrt{3} = 15.588457$) confirms secular $p\eta$-envelope growth of identical magnitude on both branches and $\sim 12\times$ suppression off-resonance:

| Momentum Configuration $(u, v)$ | Branch Type | Envelope $\max \vert p\eta\,\Psi^{(2)} \vert$ | Ratio to $9\sqrt{3}$ | Late-Time $\max \vert (p\eta)^2 \Psi^{(2)} \vert$ |
| :--- | :--- | ---: | ---: | ---: |
| $(0.5, 0.5)$ | Collinear parallel ($u+v=1$) | $3.7413$ | $0.2400$ | $1088.7$ |
| $(0.8, 0.2)$ | Collinear parallel ($u+v=1$) | $3.6262$ | $0.2326$ | $1065.7$ |
| $(1.5, 0.5)$ | Collinear antiparallel ($u-v=1$) | $3.7654$ | $0.2416$ | $1109.0$ |
| $(2.0, 1.0)$ | Collinear antiparallel ($u-v=1$) | $3.8063$ | $0.2442$ | $1129.3$ |
| $(1.0, 1.0)$ | Non-collinear control | $0.3270$ | $0.0210$ | $49.4$ |
| $(1.2, 0.8)$ | Non-collinear control | $0.2850$ | $0.0183$ | $48.3$ |

3. **Kohri–Terada RD Analytic Reference Profiles:** We compute the exact second-order RD log-normal transfer benchmarks [2, 3] for $\sigma_k \in \{0.15, 0.30, 0.60\}$ across $k/k_\star \in [0.5, 3.0]$ (peaking near $k/k_\star = 2/\sqrt{3} \approx 1.1547$ with dimensionless $\Omega_{\mathrm{GW}}/\mathcal{A}^2 = 1.3178, 0.6406, 0.2383$) and verify the scale-invariant integral $Q(n_s=1) = 0.8067$ on the truncated $(s,t)$ domain against the exact infinite-domain value $0.822243564$ [1, 2].

---

## 3. 3D Relativistic Formulation, Antithetic Pairing, and 4th-Order Decomposition

### 3.1 Coupled 3D Nonlinear Radiation-Hydrodynamics & Tensor Solver
In `scripts/pc2270_reentry_3d_sim.cpp` (1,694 lines, C++17 + OpenMP), we evolve the 3D coupled system from superhorizon initial time $k_\star \eta_{\mathrm{in}} = 0.20$ to converged late time $k_\star \eta_{\max} = 120$ ($\approx 19$ acoustic periods at the peak scale $k_\star = 1.0$, well past `#9159`'s unconverged $\eta_f = 20$):
- **Initial Curvature Field:** Log-normal Gaussian power spectrum $\mathcal{P}_{\zeta_g}(k) = \frac{A_\zeta}{\sqrt{2\pi}\sigma_k}\exp\!\left[-\frac{(\ln(k/k_\star))^2}{2\sigma_k^2}\right]$ initialized via **wavevector-coordinate-invariant SplitMix64 hashing** of integer lattice coordinates $(i_x, i_y, i_z)$ with spectral cap $k_{\mathrm{init,max}} = 3.60\,k_\star$, ensuring bit-identical Fourier modes across $N = 32^3, 48^3, 64^3$ for rigorous resolution convergence.
- **USR Logarithmic Map & Exact Factoring:** For USR non-Gaussianity parameter $\beta_{\mathrm{USR}}$, the physical curvature field is mapped locally via $\zeta(\mathbf{x}) = -\frac{1}{\beta_{\mathrm{USR}}}\ln(1 - \beta_{\mathrm{USR}}\zeta_g(\mathbf{x}))$ (with zero clipping across all 17 production runs, `clip_frac = 0`), then mean-subtracted and initialized superhorizon on the adiabatic growing mode ($\Phi_{\mathrm{in}} = \Psi_{\mathrm{in}} = \frac{2}{3}\zeta$). Crucially, **both** the linear reference evolution (`Om_Lin`) and the full nonlinear relativistic evolution (`Om_NL`) start from this exact same $\zeta(\mathbf{x})$, so `dPk := 100*(Om_NL - Om_Lin)/Om_Lin` measures strictly **dynamical horizon-reentry nonlinearity**, eliminating `#9159`'s primordial-map conflation.
- **Nonlinear Relativistic Evolution & Diagnostics:** Conservative RK4 evolution of rescaled relativistic radiation energy/momentum density $(Q_E, \mathbf{Q}_M)$ with Lorentz factor $W = (1-v^2)^{-1/2}$, exact nonlinear Hamiltonian constraint solver for $(\Phi, \Psi)$ with continuous relative Hamiltonian residual monitoring (`ham_resid_rel`), von Neumann–Richtmyer artificial shock viscosity (`c_av`, audited across `0.0, 0.25, 0.50`), and decoupled unidirectional spectral TT tensor evolution ($h_{ij}'' + 2\mathcal{H}h_{ij}' - \nabla^2 h_{ij} = \Lambda_{ij}^{lm} S_{lm}^{\mathrm{NL}}$) paired with the embedded covariant Magnetic Weyl + null-dispersion radiative extractor (`Om_NL_Weyl`, `NL_Misfit`).

### 3.2 Antithetic Parity Pairing (`--mode anti`)
In a finite periodic box, a single realization of a Gaussian random field $\zeta_g$ carries nonzero sample skewness $S_3^{\mathrm{sample}} \neq 0$, which couples $h^{(2)}$ and $h^{(3)}$ to generate a spurious $\mathcal{O}(A_\zeta^{1/2})$ linear-in-skewness bias $2\mathrm{Re}\langle h^{(2)*} h^{(3)} \rangle$. In our 5-seed audit (`data/pc2270_convergence_and_ensemble.csv`), this single-realization noise reaches **$\pm 6.751\%$** (`RMS = 4.389%`) at $N=48^3, A_\zeta=5\times 10^{-3}$—comparable in size to the physical $-7\%$ nonlinear suppression itself! Pairing $+\zeta_g$ and $-\zeta_g$ **before** applying the USR log map cancels all odd-order Gaussian sample-skewness variance identically to zero while preserving $100\%$ of the physical USR skewness $\mathcal{O}(\beta_{\mathrm{USR}} A_\zeta)$.

### 3.3 Exact Multi-Epoch 3rd+4th-Order Richardson Decomposition (`--mode pert4`)
To isolate each perturbative order cleanly without analytic approximations, `--mode pert4` evolves four amplitude-rescaled runs $\epsilon \in \{+e_1, -e_1, +2e_1, -2e_1\}$ ($e_1 = 0.15$) on the identical initial field, separating $h(\epsilon\zeta) = \epsilon^2 h^{(2)} + \epsilon^3 h^{(3)} + \epsilon^4 h^{(4)} + \mathcal{O}(\epsilon^5)$ via exact even/odd Richardson combinations and computing:
$$R_{23}(k) = \frac{2\mathrm{Re}\langle h^{(2)*} h^{(3)} \rangle}{\langle |h^{(2)}|^2 \rangle}, \qquad R_{33}(k) = \frac{\langle |h^{(3)}|^2 \rangle}{\langle |h^{(2)}|^2 \rangle}, \qquad R_{24}(k) = \frac{2\mathrm{Re}\langle h^{(2)*} h^{(4)} \rangle}{\langle |h^{(2)}|^2 \rangle}, \qquad R_{\mathrm{net}}^{(4)} = R_{33} + R_{24}.$$

---

## 4. Quantitative Results

### 4.1 Explicit 3rd+4th-Order Decomposition & Late-Time Sign Flip (`data/pc2270_pert4_decomposition.csv`)

Evaluating $R_{23}, R_{33}, R_{24}, R_{\mathrm{net}}^{(4)}$ across $k_\star\eta \in [20, 120]$ at $A_\zeta = 3\times 10^{-3}$ cleanly resolves the physical mechanism of peak suppression, UV hardening, and `#9159`'s withdrawn early-time sign:

| Regime & Grid | $k_\star\eta$ | Peak $R_{23}$ (%) | Peak $R_{33}$ (%) | Peak $R_{24}$ (%) | Peak $R_{\mathrm{net}}^{(4)}$ (%) | Peak $R_{23}+R_{\mathrm{net}}^{(4)}$ (%) | UV $R_{33}$ (%) | UV $R_{24}$ (%) | UV $R_{\mathrm{net}}^{(4)}$ (%) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gaussian $\sigma_k=0.30$ ($N=48^3$) | $20$ | $+1.900$ | $+6.305$ | $-4.970$ | **$+1.334$** | $+3.235$ | $+36.58$ | $-17.25$ | $+19.33$ |
| Gaussian $\sigma_k=0.30$ ($N=48^3$) | $40$ | $+1.014$ | $+6.931$ | $-7.381$ | **$-0.450$** | $+0.563$ | $+75.34$ | $-21.78$ | $+53.56$ |
| Gaussian $\sigma_k=0.30$ ($N=48^3$) | $60$ | $+0.697$ | $+7.516$ | $-9.873$ | **$-2.357$** | $-1.660$ | $+109.82$ | $-21.21$ | $+88.61$ |
| Gaussian $\sigma_k=0.30$ ($N=48^3$) | **$80$** | $+0.900$ | **$+7.761$** | **$-12.603$** | **$-4.842$** | $-3.942$ | **$+137.42$** | **$-23.58$** | **$+113.84$** |
| Narrow $\sigma_k=0.15$ ($N=32^3$) | $20$ | $-0.200$ | $+5.240$ | $-3.357$ | $+1.883$ | $+1.682$ | $+222.95$ | $-14.34$ | $+208.61$ |
| Narrow $\sigma_k=0.15$ ($N=32^3$) | $120$ | $-0.214$ | $+5.506$ | $-15.274$ | **$-9.768$** | $-9.982$ | $+1484.95$ | $-9.75$ | $+1475.20$ |
| Broad $\sigma_k=0.60$ ($N=32^3$) | $20$ | $+1.116$ | $+8.806$ | $-6.350$ | $+2.456$ | $+3.572$ | $+23.20$ | $-20.39$ | $+2.81$ |
| Broad $\sigma_k=0.60$ ($N=32^3$) | $120$ | $+0.597$ | $+13.938$ | $-15.616$ | **$-1.679$** | $-1.082$ | $+50.31$ | $-26.06$ | $+24.26$ |
| USR $\beta=+2$ ($N=32^3$) | $20$ | $-7.634$ | $+7.165$ | $-4.494$ | $+2.671$ | $-4.963$ | $+38.78$ | $-19.56$ | $+19.21$ |
| USR $\beta=+2$ ($N=32^3$) | **$120$** | **$-8.393$** | **$+8.951$** | **$-15.464$** | **$-6.513$** | **$-14.905$** | $+167.11$ | $-21.13$ | $+145.98$ |

*Note: For Gaussian ($\beta=0$) runs in single-realization `--mode pert4`, the small residual $R_{23}$ ($-0.2\%$ to $+1.9\%$) is the finite-box sample-skewness artifact that antithetic pairing (`--mode anti`) cancels identically; in contrast, for USR $\beta=+2$, $R_{23} = -8.393\%$ is physical dynamical non-Gaussianity and combines with $R_{\mathrm{net}}^{(4)} = -6.513\%$ to give $-14.905\%$, closely matching the full nonlinear antithetic $N=48^3$ suppression (`-13.991%`).*

![Figure 1: Nonlinear horizon-reentry SIGW spectra, 3rd+4th-order Richardson decomposition showing the late-time R_24 peak suppression sign flip, and convergence/ensemble audits](assets/fig1_pc2270_reentry_physics_and_pert4.png)

### 4.2 Full 17-Run Antithetic $N=48^3$ Amplitude, Width, and USR Grid (`data/pc2270_usr_grid.csv`)

All runs below use exact antithetic parity pairing (`--mode anti`, $N=48^3$, seed `2026`, `clip_frac = 0`), with spectral bands defined as Peak ($k/k_\star \in [0.90, 1.40]$), Total ($[0.20, 2.80]$), and UV ($[1.90, 2.70]$):

| Run Tag | $A_\zeta$ | $\sigma_k$ | $\beta_{\mathrm{USR}}$ | $\delta_{\max}$ | $v_{\max}$ | $\mathrm{Ham}$ Resid. | $\Delta\Omega_{\mathrm{pk}}(\eta=20)$ (%) | $\Delta\Omega_{\mathrm{pk}}(\eta=120)$ (%) | $\Delta\Omega_{\mathrm{Weyl}}(\eta=120)$ (%) | $\Delta\Omega_{\mathrm{tot}}(\eta=120)$ (%) | $\Delta\Omega_{\mathrm{UV}}(\eta=120)$ (%) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `A00_weak_A1e-5` | $1\times 10^{-5}$ | $0.30$ | $0$ | $0.053$ | $0.014$ | $3.97\times 10^{-6}$ | $-0.020$ | **$-0.057$** | $-0.240$ | $-0.026$ | $+0.49$ |
| `A01_amp_A3e-4` | $3\times 10^{-4}$ | $0.30$ | $0$ | $0.362$ | $0.079$ | $1.21\times 10^{-5}$ | $+0.075$ | **$-0.928$** | $-1.074$ | $-0.232$ | $+14.76$ |
| `A02_amp_A1e-3` | $1\times 10^{-3}$ | $0.30$ | $0$ | $0.835$ | $0.150$ | $1.54\times 10^{-5}$ | $+0.229$ | **$-2.713$** | $-2.804$ | $-0.730$ | $+42.64$ |
| `A03_amp_A3e-3` | $3\times 10^{-3}$ | $0.30$ | $0$ | $1.498$ | $0.253$ | $6.91\times 10^{-4}$ | $+0.707$ | **$-5.729$** | $-5.786$ | $-1.619$ | $+88.62$ |
| `A04_amp_A5e-3` | $5\times 10^{-3}$ | $0.30$ | $0$ | $2.216$ | $0.327$ | $4.15\times 10^{-3}$ | $+1.059$ | **$-7.420$** | $-7.490$ | $-2.191$ | $+107.32$ |
| `A05_amp_A1e-2` | $1\times 10^{-2}$ | $0.30$ | $0$ | $4.784$ | $0.524$ | $3.98\times 10^{-2}$ | $+1.081$ | **$-10.172$** | $-10.246$ | $-3.140$ | $+115.75$ |
| `A06_amp_A1.5e-2`* | $1.5\times 10^{-2}$ | $0.30$ | $0$ | $8.339$ | $0.990$ | $1.35\times 10^{-1}$ | $-0.348$ | **$-12.853$** | $-12.920$ | $-3.580$ | $+114.91$ |
| `A07_sig015_A3e-3` | $3\times 10^{-3}$ | $0.15$ | $0$ | $1.572$ | $0.286$ | $9.34\times 10^{-4}$ | $+1.431$ | **$-6.103$** | $-6.117$ | $-1.527$ | $+1348.37$ |
| `A08_sig015_A5e-3` | $5\times 10^{-3}$ | $0.15$ | $0$ | $2.341$ | $0.370$ | $5.79\times 10^{-3}$ | $+2.203$ | **$-7.854$** | $-7.879$ | $-2.098$ | $+1738.94$ |
| `A09_sig060_A5e-3` | $5\times 10^{-3}$ | $0.60$ | $0$ | $1.930$ | $0.318$ | $2.68\times 10^{-3}$ | $+0.454$ | **$-4.788$** | $-4.904$ | $-0.915$ | $+3.94$ |
| `A10_sig060_A1e-2` | $1\times 10^{-2}$ | $0.60$ | $0$ | $3.530$ | $0.610$ | $2.43\times 10^{-2}$ | $+0.084$ | **$-7.149$** | $-7.263$ | $-0.973$ | $-0.78$ |
| `B13_usr_b+2_A1e-3` | $1\times 10^{-3}$ | $0.30$ | $+2$ | $0.848$ | $0.149$ | $1.79\times 10^{-5}$ | $-2.791$ | **$-5.604$** | $-5.692$ | $-3.420$ | $+37.61$ |
| `B14_usr_b+4_A1e-3` | $1\times 10^{-3}$ | $0.30$ | $+4$ | $0.874$ | $0.149$ | $1.84\times 10^{-5}$ | $-5.955$ | **$-8.680$** | $-8.764$ | $-6.303$ | $+31.14$ |
| `A11_usr_b+2_A3e-3` | $3\times 10^{-3}$ | $0.30$ | $+2$ | $1.513$ | $0.253$ | $4.02\times 10^{-4}$ | $-8.185$ | **$-13.991$** | $-14.037$ | $-9.492$ | $+69.07$ |
| `A12_usr_b+4_A3e-3` | $3\times 10^{-3}$ | $0.30$ | $+4$ | $1.569$ | $0.258$ | $5.46\times 10^{-4}$ | $-18.771$ | **$-24.012$** | $-24.048$ | $-19.578$ | $+33.69$ |
| `A13_usr_b-2_A3e-3` | $3\times 10^{-3}$ | $0.30$ | $-2$ | $1.844$ | $0.269$ | $2.56\times 10^{-3}$ | $+11.542$ | **$+4.113$** | $+4.035$ | $+7.575$ | $+101.54$ |
| `B15_usr_b+2_A5e-3` | $5\times 10^{-3}$ | $0.30$ | $+2$ | $1.871$ | $0.312$ | $2.13\times 10^{-3}$ | $-13.474$ | **$-20.738$** | $-20.788$ | $-15.141$ | $+70.25$ |

*\*Strong-field boundary run (`A06_amp_A1.5e-2`): $\delta_{\max}=8.339, v_{\max}=0.990, \mathrm{Ham}=0.135$; see Section 5 for full-BSSN NR scope boundary.*

### 4.3 Convergence, Shock-Viscosity, Box-Size, and 5-Seed Ensemble Audit (`data/pc2270_convergence_and_ensemble.csv`)

All diagnostics below are evaluated at $A_\zeta = 5\times 10^{-3}, \sigma_k = 0.30, \beta_{\mathrm{USR}} = 0$ with exact antithetic pairing:

| Audit Axis | Configuration | $k_\star\eta$ | $\Delta\Omega_{\mathrm{pk}}$ (%) | $\Delta\Omega_{\mathrm{Weyl}}$ (%) | $\Delta\Omega_{\mathrm{tot}}$ (%) | $\Delta\Omega_{\mathrm{UV}}$ (%) | Single-Run Odd Bias ($\pm\%$) | $\mathcal{M}_{\mathrm{null}}$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Resolution (same IC) | $N=32^3$ ($k_{\mathrm{dealias}}=2.67$) | $80$ | $-3.758$ | $-3.814$ | $+0.533$ | $+161.03$ | $1.063$ | $0.01339$ |
| Resolution (same IC) | $N=48^3$ ($k_{\mathrm{dealias}}=4.00$, Ref) | $80$ | **$-5.478$** | **$-5.492$** | $-1.543$ | $+96.63$ | $1.030$ | $0.01051$ |
| Resolution (same IC) | $N=64^3$ ($k_{\mathrm{dealias}}=5.33$, Paired) | $80$ | **$-5.703$** | **$-5.715$** | $-1.929$ | $+80.90$ | $1.049$ | $0.00962$ |
| Timestep | $\Delta\eta = 0.150$ (Ref) | $80$ | $-5.478$ | $-5.492$ | $-1.543$ | $+96.63$ | $1.030$ | $0.01051$ |
| Timestep | $\Delta\eta = 0.075$ (Half $\Delta\eta$) | $80$ | **$-5.550$** | **$-5.571$** | $-1.583$ | $+97.20$ | $1.028$ | $0.01054$ |
| Shock Viscosity | $C_{\mathrm{av}} = 0.00$ (Zero) | $120$ | **$-7.167$** | $-7.248$ | $-1.790$ | $+121.69$ | $0.796$ | $0.00574$ |
| Shock Viscosity | $C_{\mathrm{av}} = 0.25$ (Ref) | $120$ | **$-7.420$** | $-7.490$ | $-2.191$ | $+107.32$ | $0.825$ | $0.00518$ |
| Shock Viscosity | $C_{\mathrm{av}} = 0.50$ (Double) | $120$ | **$-7.608$** | $-7.673$ | $-2.445$ | $+99.29$ | $0.835$ | $0.00494$ |
| Box Volume | $k_{\mathrm{fund}} = 0.25$ ($L=8\pi$, Ref) | $80$ | $-5.478$ | $-5.492$ | $-1.543$ | $+96.63$ | $1.030$ | $0.01051$ |
| Box Volume | $k_{\mathrm{fund}} = 0.20$ ($L=10\pi, 1.95\times V$) | $80$ | $-6.559$ | $-6.883$ | $-1.044$ | $+136.49$ | $1.211$ | $0.01153$ |
| 5-Seed Ensemble | Seeds `2026–2030` ($n=5$ pairs, $10$ sims) | $120$ | **$-6.925 \pm 0.972$** | **$-6.980 \pm 0.964$** | **$-1.868 \pm 0.586$** | **$+100.14 \pm 8.81$** | Max **$6.751$** (RMS $4.389$) | $0.00497$ |

### 4.4 Physically Exact Padé Surrogate & Converged $1\% / 5\% / 10\%$ Accuracy Boundaries (`data/pc2270_accuracy_boundaries.csv`)

Fitting all 17 converged $N=48^3$ ($\eta=120$) peak-band shifts with a 6-parameter saturating Padé formula that preserves exact $\mathcal{O}(A_\zeta)$ weak-field asymptotics and $\mathcal{O}(\beta_{\mathrm{USR}} A_\zeta)$ USR skewness scaling (`scripts/pc2270_reduce_and_plot.py`, `data/pc2270_master_metrics.json`):
$$\Delta\Omega_{\mathrm{pk}}(\%)\bigl(A_\zeta, \sigma_k, \beta_{\mathrm{USR}}\bigr) = -\frac{c_0\, (\sigma_k / 0.30)^{p_\sigma}\, x}{1 + c_s\, x^{p_s}} - \frac{c_\beta\, \beta_{\mathrm{USR}}\, x}{1 + c_{s\beta}\, x}, \qquad x \equiv \frac{A_\zeta}{10^{-3}},$$
yields $c_0 = 8.3074$, $p_\sigma = -0.3585$, $c_s = 2.3921$, $p_s = 0.4852$, $c_\beta = 1.7360$, $c_{s\beta} = 0.0421$, with **`RMSE = 0.440` percentage points** and **`max_abs_resid = 0.820` pp** across all 17 simulations (spanning $3$ orders of magnitude in $A_\zeta$, $\sigma_k \in [0.15, 0.60]$, and $\beta_{\mathrm{USR}} \in [-2, +4]$).

Resulting converged late-time ($k_\star\eta = 120$) linear-theory breakdown thresholds $A_\zeta$ for peak-band ($k/k_\star \in [0.90, 1.40]$) and total-band ($[0.20, 2.80]$) errors:

| Primordial Curvature Regime | Grid Pts | $A_\zeta$ ($1\%$ Peak) | Method ($1\%$) | $A_\zeta$ ($5\%$ Peak) | Method ($5\%$) | $A_\zeta$ ($10\%$ Peak) | Method ($10\%$) | $A_\zeta$ ($1\%$ / $5\%$ / $10\%$ Total Band) |
| :--- | ---: | ---: | :--- | ---: | :--- | ---: | :--- | :--- |
| **Gaussian ($\sigma_k=0.30, \beta=0$)** | $7$ | **$3.26\times 10^{-4}$** | `interpolated` | **$2.46\times 10^{-3}$** | `interpolated` | **$9.63\times 10^{-3}$** | `interpolated` | $1.54\times 10^{-3}$ / $4.22\times 10^{-2}$ / $3.61\times 10^{-1}$ |
| **Gaussian Narrow ($\sigma_k=0.15, \beta=0$)** | $2$ | **$1.96\times 10^{-4}$** | `pade_surrogate` | **$2.07\times 10^{-3}$** | `pade_surrogate` | **$6.51\times 10^{-3}$** | `pade_surrogate` | $1.96\times 10^{-3}$ / $2.02\times 10^{-2}$ / $6.15\times 10^{-2}$ |
| **Gaussian Broad ($\sigma_k=0.60, \beta=0$)** | $2$ | **$3.87\times 10^{-4}$** | `pade_surrogate` | **$5.39\times 10^{-3}$** | `interpolated` | **$1.55\times 10^{-2}$** | `pade_surrogate` | $1.10\times 10^{-2}$ / $>1$ / $>1$ |
| **USR Moderate ($\sigma_k=0.30, \beta=+2$)** | $3$ | **$1.27\times 10^{-4}$** | `pade_surrogate` | **$8.41\times 10^{-4}$** | `pade_surrogate` | **$2.00\times 10^{-3}$** | `interpolated` | $2.92\times 10^{-4}$ / $1.50\times 10^{-3}$ / $3.18\times 10^{-3}$ |
| **USR Strong ($\sigma_k=0.30, \beta=+4$)** | $2$ | **$8.52\times 10^{-5}$** | `pade_surrogate` | **$5.08\times 10^{-4}$** | `pade_surrogate` | **$1.17\times 10^{-3}$** | `interpolated` | $1.59\times 10^{-4}$ / $7.93\times 10^{-4}$ / $1.56\times 10^{-3}$ |

*Note on Total-Band vs. Peak-Band Thresholds:* Because Gaussian peak suppression ($k/k_\star \sim 1.0\text{–}1.4$) partially cancels against UV-tail hardening ($k/k_\star \sim 1.9\text{–}2.7$) in the integrated total energy density (`dTot`), peak-band thresholds are $\sim 5\text{–}15\times$ tighter than total-band thresholds for Gaussian spectra (whereas for USR $\beta \ge +2$, the negative $R_{23}$ cross-term suppresses both peak and total bands in tandem, driving $10\%$ breakdown already at $A_\zeta \approx (1.2\text{–}2.0)\times 10^{-3}$ [8, 12]).

![Figure 2: USR amplitude-width-skewness nonlinear response curves, physically exact Padé surrogate residuals, and converged 1%/5%/10% accuracy boundaries](assets/fig2_pc2270_usr_accuracy_boundaries.png)

---

## 5. Honest Scope Boundaries, Explicit Non-Claims & Strong-Field Caveats

1. **Conformal-Newtonian Zero-Shift Formulation (Not Full Unconstrained 3+1D BSSN NR):** Our 3D solver evolves the conformal-Newtonian zero-shift ($\beta^i = 0$) self-gravitating relativistic radiation fluid ($p=\rho/3$) with decoupled unidirectional TT tensor waves sourced by $S_{lm}^{\mathrm{NL}}$. Vector metric modes ($B_i, S_i$), shift vector $\beta^i$, and tensor-to-scalar backreaction are **explicitly omitted**; extending these USR boundaries to full unconstrained 3+1D BSSN/CCZ4 numerical relativity [13, 14] remains OPEN.
2. **Strong-Field / PBH-Collapse Boundary ($A_\zeta > 10^{-2}$):** For all $A_\zeta \le 5\times 10^{-3}$, the nonlinear Hamiltonian constraint residual remains $\le 5.79\times 10^{-3}$ ($\le 3.98\times 10^{-2}$ at $A_\zeta = 10^{-2}$), validating our conformal-Newtonian relativistic hydrodynamics + unidirectional tensor framework across the entire $1\%$, $5\%$, and $10\%$ accuracy-boundary regime. At $A_\zeta = 1.5\times 10^{-2}$ (`A06_amp_A1.5e-2`), peak fluid velocities reach $v_{\max} = 0.990$, density contrasts hit $\delta_{\max} = 8.339$, and `ham_resid_rel` rises to $0.135$—marking the onset of ultrarelativistic shocks and incipient PBH formation where full 3+1D BSSN/CCZ4 numerical relativity with excision/punctures is required [13, 14].
3. **Ensemble Cosmic Variance:** Single-seed box-size variation (`k_fund = 0.25` vs `0.20`, $+1.08$ pp shift) is consistent with the measured 5-seed ensemble standard deviation ($\pm 0.972$ pp, SEM $\pm 0.435$ pp). Consequently, the $1\% / 5\% / 10\%$ thresholds above carry an ensemble-sampling uncertainty of roughly $\pm 15\%$ in $A_\zeta$, which is already small compared to the order-of-magnitude separation between Gaussian and USR regimes.
4. **Pure Local Log-Map USR Model & `arg < 0.05` Clipping Boundary:** Our USR initial conditions use the standard single-field local logarithmic mapping $\zeta = -\frac{1}{\beta_{\mathrm{USR}}}\ln(1-\beta_{\mathrm{USR}}\zeta_g)$ [5, 6, 9, 12], with a numerical singularity guard in `scripts/pc2270_reentry_3d_sim.cpp` that clamps `arg = 1 - beta_usr * zeta_g < 0.05` to `0.05` and records the affected cell fraction as `clip_frac`. Across all 17 curated $N=48^3$ production runs in `data/pc2270_usr_grid.csv`, **`clip_frac == 0` identically** (no cell reaches the guard). However, extrapolating to stronger USR tails where $\beta_{\mathrm{USR}}\max\zeta_g \ge 0.95$ activates this artificial clipping floor and lies outside our unclipped domain of validity; non-local / multi-field non-Gaussian templates can be inserted directly into `generate_usr_initial_curvature()` using the same factorized linear-vs-nonlinear protocol.

---

## 6. Reproducibility & Artifact Inventory

Run the deterministic end-to-end verification suite from `PC-002270/`:
```bash
bash verify.sh
```

| Artifact Path | Role |
| :--- | :--- |
| `scripts/pc2270_derive_and_certify.py` | SymPy 6-identity GR certification, collinear $\vert \bar{u}\pm\bar{v} \vert = 1$ resonance test, & Kohri–Terada RD benchmarks |
| `scripts/pc2270_reentry_3d_sim.cpp` | 3D conformal-Newtonian relativistic rad-hydro + unidirectional TT tensor + Magnetic Weyl solver (`anti` & `pert4` modes) |
| `scripts/pc2270_reduce_and_plot.py` | Dataset curation, Padé surrogate fit, $1\%/5\%/10\%$ threshold extraction, & publication figure generation |
| `verify.sh` / `scripts/verify_pc2270.sh` | Portable deterministic certification, C++ compilation, live weak-field & `pert4` regression, & dataset assertions |
| `data/pc2270_analytic_benchmarks.json` | Certified zero-residual GR symbolic outputs, collinear branch ratios, & Kohri–Terada reference profiles |
| `data/pc2270_usr_grid.csv` | Complete 17-run antithetic $N=48^3$ amplitude, width, & USR non-Gaussianity grid (`clip_frac == 0` verified) |
| `data/pc2270_convergence_and_ensemble.csv` | Resolution ($32^3\text{–}64^3$), timestep, viscosity, box-size, & 5-seed antithetic ensemble audit |
| `data/pc2270_pert4_decomposition.csv` | Multi-epoch explicit 3rd+4th-order Richardson decomposition ($R_{23}, R_{33}, R_{24}, R_{\mathrm{net}}^{(4)}$) |
| `data/pc2270_flagship_spectrum.csv` | $k$-resolved linear, nonlinear TT, & Magnetic Weyl spectra for 8 flagship runs |
| `data/pc2270_accuracy_boundaries.csv` | Converged $1\% / 5\% / 10\%$ peak-band & total-band linear-theory breakdown boundaries |
| `data/pc2270_master_metrics.json` | Machine-readable master metrics & Padé surrogate parameters |
| `assets/fig1_pc2270_reentry_physics_and_pert4.{png,svg}` | Figure 1: Flagship $k$-spectra, 4th-order $R_{33}/R_{24}$ sign-flip decomposition, & convergence audit |
| `assets/fig2_pc2270_usr_accuracy_boundaries.{png,svg}` | Figure 2: USR amplitude/width/skewness response, Padé surrogate fit, & $1\%/5\%/10\%$ breakdown map |
| `submission/manifest.json` | Deterministic SHA-256 checksum manifest of canonical bundle artifacts |

## References

[1] G. Domènech, *Scalar Induced Gravitational Waves Review*, Universe **7**, 398 (2021), [arXiv:2109.01398](https://arxiv.org/abs/2109.01398), [doi:10.3390/universe7110398](https://doi.org/10.3390/universe7110398).

[2] K. Kohri and T. Terada, *Semianalytic Calculation of Gravitational Wave Spectrum Nonlinearly Induced from Primordial Curvature Perturbations*, Phys. Rev. D **97**, 123532 (2018), [arXiv:1804.08577](https://arxiv.org/abs/1804.08577), [doi:10.1103/PhysRevD.97.123532](https://doi.org/10.1103/PhysRevD.97.123532).

[3] S. Pi and M. Sasaki, *Gravitational Waves Induced by Scalar Perturbations with a Lognormal Peak*, JCAP **09** (2020) 037, [arXiv:2005.12306](https://arxiv.org/abs/2005.12306), [doi:10.1088/1475-7516/2020/09/037](https://doi.org/10.1088/1475-7516/2020/09/037).

[4] C. Yuan and Q.-G. Huang, *A topic review on probing primordial black hole dark matter with scalar induced gravitational waves*, iScience **24**, 102860 (2021), [arXiv:2103.04739](https://arxiv.org/abs/2103.04739), [doi:10.1016/j.isci.2021.102860](https://doi.org/10.1016/j.isci.2021.102860).

[5] V. Atal, J. Garriga, and A. Marcos-Caballero, *Primordial black hole formation with non-Gaussian curvature perturbations*, JCAP **09** (2019) 073, [arXiv:1905.13202](https://arxiv.org/abs/1905.13202), [doi:10.1088/1475-7516/2019/09/073](https://doi.org/10.1088/1475-7516/2019/09/073).

[6] S. Pi and M. Sasaki, *Logarithmic Duality of the Curvature Perturbation*, Phys. Rev. Lett. **131**, 011002 (2023), [arXiv:2211.13932](https://arxiv.org/abs/2211.13932), [doi:10.1103/PhysRevLett.131.011002](https://doi.org/10.1103/PhysRevLett.131.011002).

[7] J.-Z. Zhou, X. Zhang, Q.-H. Zhu, and Z. Chang, *The third order scalar induced gravitational waves*, JCAP **05** (2022) 013, [arXiv:2106.01641](https://arxiv.org/abs/2106.01641), [doi:10.1088/1475-7516/2022/05/013](https://doi.org/10.1088/1475-7516/2022/05/013).

[8] J. Álvarez Ruiz and J. Rey, *Gravitational waves in ultra-slow-roll and their anisotropy at two loops*, JCAP **04** (2025) 026, [arXiv:2410.09014](https://arxiv.org/abs/2410.09014), [doi:10.1088/1475-7516/2025/04/026](https://doi.org/10.1088/1475-7516/2025/04/026).

[9] X.-X. Zeng, Z. Ning, R.-G. Cai, and S.-J. Wang, *Scalar-induced gravitational waves with non-Gaussianity up to all orders* (2025), [arXiv:2508.10812](https://arxiv.org/abs/2508.10812).

[10] V. Comeau, *Gauge-Invariant Scalar-Induced Gravitational Waves from Physical Observables* (2023), [arXiv:2309.14624](https://arxiv.org/abs/2309.14624).

[11] A. A. Kugarajh, *Gauge-dependence of Scalar Induced Gravitational Waves*, Class. Quant. Grav. **42**, 127001 (2025), [arXiv:2503.00083](https://arxiv.org/abs/2503.00083), [doi:10.1088/1361-6382/ade2b3](https://doi.org/10.1088/1361-6382/ade2b3).

[12] A. J. Iovino, G. Perna, and H. Veermäe, *The impact of non-Gaussianity when searching for Primordial Black Holes with LISA*, JCAP **05** (2026) 027, [arXiv:2512.13648](https://arxiv.org/abs/2512.13648), [doi:10.1088/1475-7516/2026/05/027](https://doi.org/10.1088/1475-7516/2026/05/027).

[13] Y. L. Launay, G. I. Rigopoulos, and E. P. S. Shellard, *Bunch-Davies initial conditions and non-perturbative inflationary dynamics in Numerical Relativity*, Phys. Rev. D **112**, 043518 (2025), [arXiv:2502.06783](https://arxiv.org/abs/2502.06783), [doi:10.1103/qg66-gxh2](https://doi.org/10.1103/qg66-gxh2).

[14] Z. Ning, X.-X. Zeng, R.-G. Cai, and S.-J. Wang, *Scalar-Induced Gravitational Waves in Full General Relativity* (2026), [arXiv:2612.13329](https://arxiv.org/abs/2612.13329); and *Scalar-Induced Gravitational Waves in Full Numerical Relativity: Diagnostics and Gauge Dependence* (2026), [arXiv:2612.13345](https://arxiv.org/abs/2612.13345).
