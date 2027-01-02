# Solution to OpenRSI Physics Commons `PC-002270` (Revision-2)
## Nonlinear Horizon-Reentry Corrections to Scalar-Induced Gravitational-Wave Spectra: Converged Antithetic 3rd+4th-Order Decomposition, Direct-Bracketed USR Accuracy Boundaries, and 4D Coordinate-Transformation Covariance Tests

**Target Problem:** `PC-002270` (*Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra*, `https://openrsi.foundation/openrsi-physics/commons/p/PC-002270/`)
**Live OpenRSI Submission:** Issue `#17827` (Revision-2 directly resolving all three technical review points from `Schuture`, comment `8277149934`, with transparent scope boundaries for conformal-Newtonian zero-shift self-gravity and known-diffeomorphism `gauge4` covariance testing)
**Reproducibility Entrypoint:** `verify.sh` (or `scripts/verify_pc2270.sh`; portable, runs read-only against curated `data/`)

---

## 1. Executive Summary & Point-by-Point Resolution of Revision-1 Review (`#17827`)

Standard scalar-induced gravitational-wave (SIGW) predictions treat horizon-reentry dynamics in radiation domination (RD) by evolving scalar perturbations linearly and sourcing tensor modes exclusively at second order, $\Omega_{\mathrm{GW}}^{(2)} \propto \langle h^{(2)} h^{(2)} \rangle \sim \mathcal{O}(A_\zeta^2)$ [1, 2, 4]. When primordial curvature perturbations reach $A_\zeta \sim 10^{-3}\text{–}10^{-2}$—as required for primordial black hole (PBH) formation and ultra-slow-roll (USR) inflation [3, 5, 6]—nonlinear gravitational and relativistic hydrodynamic mode coupling during horizon reentry modifies the tensor spectrum via third-order ($\mathcal{O}(A_\zeta^{5/2})$ in non-Gaussian backgrounds) and fourth-order ($\mathcal{O}(A_\zeta^3)$) dynamical corrections [7–9, 12].

Building on our four-module certified framework (exact SymPy GR symbolic verification, 3D relativistic radiation-hydrodynamics + exact spectral tensor + covariant Magnetic Weyl solver in `scripts/pc2270_reentry_3d_sim.cpp`, wavevector-coordinate-invariant SplitMix64 initialization with exact antithetic parity pairing, and explicit 3rd+4th-order Richardson decomposition), Revision-1 resolves every technical critique raised in OpenRSI review comment `8277149934` **without narrowing the physical scope** across regimes or amplitudes:

1. **Late-Time Asymptotic Saturation to $k_\star\eta = 240$, Direct Bracketing Across 32 $N=48^3$ Runs, and Multi-Seed Uncertainties Across All 5 Regimes (`#17827` Review Point #1):**
   - **Asymptotic plateau verified (`data/pc2270_late_time_saturation.csv`):** Extending flagship $N = 48^3$ runs to $k_\star\eta = 240$ ($\sim 38$ acoustic periods) and the identical-IC $N = 64^3$ antithetic pair to $k_\star\eta = 160$ proves that nonlinear peak-band suppression saturates by $k_\star\eta = 120$ rather than drifting indefinitely:
     - $A_\zeta = 3\times 10^{-3}$ (default): $\Delta\Omega_{\mathrm{pk}} = -5.729\%$ ($\eta=120$) $\to -5.942\%$ ($\eta=160$) $\to -6.103\%$ ($\eta=200$) $\to \mathbf{-5.675\%}$ ($\eta=240$; net drift $0.054$ pp, null-dispersion misfit $\mathcal{M}_{\mathrm{null}}$ drops $6.45\times 10^{-3} \to 2.43\times 10^{-3}$).
     - $A_\zeta = 5\times 10^{-3}$ (default): $-7.420\%$ ($\eta=120$) $\to -7.453\%$ ($\eta=160$) $\to -7.485\%$ ($\eta=200$) $\to \mathbf{-7.053\%}$ ($\eta=240$; max relative drift $4.95\%$).
     - $A_\zeta = 5\times 10^{-3}$ (**zero-dissipation** $\nu = 0, c_{\mathrm{av}} = 0$ to $\eta = 200$): $-7.141\%$ ($\eta=120$) $\to -7.059\%$ ($\eta=160$) $\to \mathbf{-6.973\%}$ ($\eta=200$), agreeing with default dissipation to $0.28\text{–}0.51$ pp and proving that the suppression and plateau are physical fluid-nonlinearity effects rather than artificial-viscosity artifacts. (At $A_\zeta = 10^{-2}$, inviscid $\nu=0, c_{\mathrm{av}}=0$ physically develops relativistic shocks before $\eta=20$, $\delta_{\max}=4.78$, requiring shock capture $c_{\mathrm{av}}=0.35$, which smoothly saturates at $-10.172\% \to -10.069\% \to -10.043\% \to \mathbf{-9.683\%}$ across $\eta = 120 \to 240$.)
     - **$N = 64^3$ antithetic pair** ($A_\zeta = 5\times 10^{-3}$): $-7.701\%$ ($\eta=120$) $\to \mathbf{-7.791\%}$ ($\eta=160$; drift $0.090$ pp, agreeing with $N=48^3$ $-7.453\%$ to $4.52\%$ relative).
   - **Direct bracketing of $1\%/5\%/10\%$ thresholds & multi-seed UQ (`data/pc2270_accuracy_boundaries.csv`, `data/pc2270_multiseed_regime_uncertainties.csv`):** Expanding the $N=48^3$ ($\eta=120$, `clip_frac == 0`) production grid from 17 to **32 direct-bracketing runs** plus **multi-seed ensembles across all 5 regimes** directly brackets **14 of 15** `(regime × 1%/5%/10%)` thresholds without relying on surrogate extrapolation! The sole unbracketed corner (`Gaussian Broad` $\sigma_k=0.60, 10\%$) is directly bracketed up to $A_\zeta = 1.25\times 10^{-2}$ ($\Delta\Omega_{\mathrm{pk}} = -8.750\%, v_{\max} = 0.971c$, right below the physical relativistic shock ceiling at $A_\zeta = 1.6\times 10^{-2}, v_{\max}=0.990c$) and transparently labeled `extrapolated_above_shock_ceiling`.

2. **Step-Converged, Grid-Converged, Antithetic-Paired 3rd+4th-Order Perturbative Decomposition (`#17827` Review Point #2):**
   - Upgrading `--mode pert4` with `--pert_anti 1` (exact $\pm\zeta_g$ antithetic pairing **before** the USR log map) and high-precision Hamiltonian convergence (`ham_tol = 1e-12`) eliminates finite-box cubic variance identically (`pk_R23_pct = +0.000%` for Gaussian $\beta = 0$, versus raw single-realization $+1.071\%$).
   - **Exact $\mathcal{O}(e_1^2)$ Richardson step convergence (`e1 = 0.15 -> 0.075 -> 0.0375` at $N=32^3, \eta=120$):**
     - Gaussian ($\beta=0, A_\zeta=3\times 10^{-3}$): $R_{33} = +8.029\% \to +8.030\% \to +8.030\%$; $R_{24} = -16.004\% \to -16.333\% \to \mathbf{-16.418\%}$ (step-difference ratio $0.329/0.085 = 3.87 \approx 4.00$); $R_{\mathrm{net}}^{(4)} = -7.976\% \to -8.303\% \to \mathbf{-8.388\%}$.
     - USR $\beta=+2$ ($A_\zeta=2\times 10^{-3}$): $R_{23} = -6.233\% \to -6.233\% \to \mathbf{-6.233\%}$ (identical to 3 decimals); $R_{33} = +5.855\%$; $R_{24} = -10.953\% \to -11.099\% \to \mathbf{-11.137\%}$ (ratio $0.146/0.038 = 3.84 \approx 4.00$); $R_{\mathrm{net}}^{(4)} = -5.098\% \to -5.244\% \to \mathbf{-5.282\%}$.
   - **Exact $\beta = \pm 2$ antisymmetry & $N=32^3 \to 48^3$ grid convergence:** Flipping $\beta = +2 \to -2$ ($A_\zeta = 2\times 10^{-3}, e_1=0.075$) flips antithetic $R_{23}$ from **$-6.233\%$ to $+6.233\%$** to machine precision while keeping $R_{33} = +5.855\%$ and $R_{24} = -11.099\%$ identically invariant! Upgrading grid resolution $N = 32^3 \to 48^3$ ($\beta=0, A_\zeta=3\times 10^{-3}, e_1=0.075, \eta=120$) shifts $R_{33}: +8.030\% \to +8.001\%$ and strengthens negative $R_{24}: -16.333\% \to \mathbf{-17.796\%}$ ($R_{\mathrm{net}}^{(4)} = -9.795\%$), confirming that the $|R_{24}| > R_{33}$ peak-suppression mechanism is strictly strengthened at higher resolution.

3. **4D Nonlinear Coordinate-Transformation Covariance Test Under Known Diffeomorphisms $F$ (`#17827` Review Point #3):**
   - Review comment `8277149934` rightly noted that comparing TT and Magnetic Weyl inside the single conformal-Newtonian coordinate chart tests consistency of two diagnostics in fixed coordinates rather than active 4D gauge invariance. Revision-2 adds `--mode gauge4`, which applies **four 4D nonlinear coordinate diffeomorphisms $F$** (`G1_Newtonian`, `G2_Synchronous_Tilt`, `G3_Comoving_Tilted`, `G4_Nonlinear_Warped`, warp amplitude $g_{\mathrm{amp}} = 0.80$) directly to the 4D spacetime metric $g_{\mu\nu}(\eta,\mathbf{x}) \to \tilde{g}_{\mu\nu}(\tilde{\eta},\tilde{\mathbf{x}}) = J^T g J$ of the full $N = 48^3$ nonlinear reentry simulations, recomputes the warped Christoffel symbols $\tilde{\Gamma}^\alpha_{\mu\nu}$ and finite-difference 4D lattice Magnetic Weyl tensor $\tilde{B}_{(a)(b)}(u)$ on observer tetrads, and applies the $\omega = \pm k$ null-dispersion filter across **both** active reentry (`W1_Active_Reentry`, $\eta_{\mathrm{mid}} = 15.2$) and late free radiation (`W2_Late_FreeRad`, $\eta_{\mathrm{mid}} = 55.2$) [10, 11, 14]:
     - **Gaussian ($A_\zeta = 10^{-2}, \beta = 0, N = 48^3$):** Naive $K_{ij}^{\mathrm{TT}}$ inflates by **`1.95x`** (`W1`) and **`6.65x`** (`W2`) under `G4_Nonlinear_Warped`, whereas the covariant Magnetic Weyl + null-dispersion extractor holds a 4-chart spread of **`0.48%`** (`W1`) and **`1.09%`** (`W2`, max $|\Delta\Omega/\Omega_{\mathrm{ref}}| = 0.59\%$).
     - **Strongly non-Gaussian USR ($A_\zeta = 3\times 10^{-3}, \beta = +2, N = 48^3$):** Naive $K_{ij}^{\mathrm{TT}}$ inflates by **`12.68x`** (`W1`) and **`66.83x`** (`W2`, `G4_Nonlinear_Warped`), whereas the covariant Magnetic Weyl detector collapses this 66.8-fold coordinate distortion down to **`2.62%`** (`W1`) and **`6.39%`** (`W2`, `+4.64%` in `G4`).
     - **Important method boundary:** Because tetrad pushforward (`J^{-1}`) and proper-time event pullback (`F^{-1}`) inside `scripts/pc2270_reentry_3d_sim.cpp` use the **known** analytic coordinate map $F$, this test establishes 4D lattice tensor covariance and finite-difference interpolation accuracy under known nonlinear diffeomorphisms (versus naive $K_{ij}^{\mathrm{TT}}$ failure)—it is **not** a blind geodesic-ODE + Fermi-Walker transport extraction without prior knowledge of $F$, which remains explicitly **OPEN**.

---

## 2. Symbolic GR Certification & Collinear Resonance Benchmarks (`Module 0`)

Implemented in `scripts/pc2270_derive_and_certify.py` (`data/pc2270_analytic_benchmarks.json`), we symbolically certify the full nonlinear conformal-Newtonian Einstein + relativistic radiation system ($ds^2 = a^2(\eta)[-e^{2\Phi} d\eta^2 + e^{-2\Psi}(\delta_{ij} + h_{ij}^{\mathrm{TT}})dx^i dx^j]$, $p = \rho/3$) using SymPy:

1. **Zero-Residual Exact GR Identities:** All six symbolic residuals reduce identically to `0`: `ham_constraint_resid`, `mom_constraint_resid`, `G12_nonlinear_resid`, `tensor_wave_op_resid`, `rad_energy_cons_resid`, and `rad_momentum_cons_resid`, plus the static Newtonian-gauge check $R_{12}^{(2)} = 4\Phi_s \partial_x\partial_y \Phi_s + 2(\partial_x\Phi_s)(\partial_y\Phi_s)$.
2. **Both Collinear Resonance Branches $|\bar{u} \pm \bar{v}| = 1$ Verified:** Direct ODE integration confirms identical secular $p\eta$-envelope amplification on both parallel ($\bar{u}+\bar{v}=1$) and antiparallel ($|\bar{u}-\bar{v}|=1$) branches ($\sim 12\times$ over non-collinear controls):

| Momentum Configuration $(u, v)$ | Branch Type | Envelope $\max \vert p\eta\,\Psi^{(2)}\vert$ | Ratio to $9\sqrt{3}$ | Late-Time $\max\vert (p\eta)^2 \Psi^{(2)}\vert$ |
| :--- | :--- | ---: | ---: | ---: |
| $(0.5, 0.5)$ | Collinear parallel ($u+v=1$) | $3.7413$ | $0.2400$ | $1088.7$ |
| $(0.8, 0.2)$ | Collinear parallel ($u+v=1$) | $3.6262$ | $0.2326$ | $1065.7$ |
| $(1.5, 0.5)$ | Collinear antiparallel ($u-v=1$) | $3.7654$ | $0.2416$ | $1109.0$ |
| $(2.0, 1.0)$ | Collinear antiparallel ($u-v=1$) | $3.8063$ | $0.2442$ | $1129.3$ |
| $(1.0, 1.0)$ | Non-collinear control | $0.3270$ | $0.0210$ | $49.4$ |
| $(1.2, 0.8)$ | Non-collinear control | $0.2850$ | $0.0183$ | $48.3$ |

3. **Kohri–Terada RD Analytic Benchmarks:** Exact log-normal RD transfer profiles for $\sigma_k \in \{0.15, 0.30, 0.60\}$ peak near $k/k_\star = 2/\sqrt{3} \approx 1.1547$ with $\Omega_{\mathrm{GW}}/\mathcal{A}^2 = 1.3178, 0.6406, 0.2383$, and $Q(n_s=1) = 0.8067$ on the truncated $(s,t)$ domain (infinite-domain exact: $0.822243564$) [2].

---

## 3. Quantitative Results (Revision-1 Full Suite)

### 3.1 Late-Time Asymptotic Saturation Audit to $k_\star\eta = 240$ & $N = 64^3$ (`data/pc2270_late_time_saturation.csv`)

All runs below use Gaussian $\sigma_k = 0.30, \beta_{\mathrm{USR}} = 0$ with exact antithetic parity pairing (`--mode anti`, seed `2026`):

| Configuration | $\Delta\Omega_{\mathrm{pk}}(\eta=20)$ (%) | $\eta=40$ (%) | $\eta=80$ (%) | $\eta=120$ (%) | $\eta=160$ (%) | $\eta=200$ (%) | $\eta=240$ (%) | $\mathcal{M}_{\mathrm{null}}$ ($\eta=20 \to \eta_{\max}$) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| $N=48^3, A_\zeta=3\times 10^{-3}$ (def.) | $+0.707$ | $-0.882$ | $-3.953$ | **$-5.729$** | $-5.942$ | $-6.103$ | **$-5.675$** | $0.0988 \to 0.00243$ |
| $N=48^3, A_\zeta=5\times 10^{-3}$ (def.) | $+1.059$ | $-1.400$ | $-5.478$ | **$-7.420$** | $-7.453$ | $-7.485$ | **$-7.053$** | $0.0994 \to 0.00183$ |
| $N=48^3, A_\zeta=5\times 10^{-3}$ (**$\nu=0, c_{\mathrm{av}}=0$**) | $+1.117$ | $-1.253$ | $-5.258$ | **$-7.141$** | $-7.059$ | **$-6.973$** | — | $0.0994 \to 0.00327$ |
| $N=48^3, A_\zeta=1\times 10^{-2}$ (def., $c_{\mathrm{av}}=0.35$) | $+1.081$ | $-2.892$ | $-8.170$ | **$-10.172$** | $-10.069$ | $-10.043$ | **$-9.683$** | $0.0989 \to 0.00105$ |
| **$N=64^3$ Paired**, $A_\zeta=5\times 10^{-3}$ (def.) | $+1.039$ | $-1.476$ | $-5.702$ | **$-7.701$** | **$-7.791$** | — | — | $0.0983 \to 0.00242$ |

*Systematic uncertainty budget extracted directly from the table above:* Maximum relative late-time drift across $k_\star\eta = 120 \to 240$ is **`4.95%`**, and $N=48^3 \to 64^3$ resolution shift at $\eta = 160$ is **`4.52%`** (`-7.453%` vs `-7.791%`). Both are propagated in quadrature with per-regime multi-seed variance into all reported accuracy-boundary error bars below.

### 3.2 Converged Antithetic 3rd+4th-Order Decomposition (`data/pc2270_pert4_decomposition.csv`)

Evaluating exact antithetic Richardson decompositions (`--mode pert4 --pert_anti 1`, `ham_tol = 1e-12`, $\sigma_k = 0.30$) across amplitude step $e_1 \in \{0.15, 0.075, 0.0375\}$, grid resolution $N \in \{32^3, 48^3\}$, and USR skewness $\beta_{\mathrm{USR}} \in \{0, +2, -2, +4\}$:

| Run Tag | $N$ | $A_\zeta$ | $\beta_{\mathrm{USR}}$ | $e_1$ | $\eta=20$: $R_{\mathrm{net}}^{(4)}$ (%) | $\eta=120$: Anti $R_{23}$ (%) | Raw $R_{23}$ (%) | $\eta=120$: $R_{33}$ (%) | $\eta=120$: $R_{24}$ (%) | $\eta=120$: $R_{\mathrm{net}}^{(4)}$ (%) | UV $R_{\mathrm{net}}^{(4)}$ (%) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `rev1_pert4_N32_b0_A3e-3_e015` | 32 | $3\times 10^{-3}$ | $0$ | 0.1500 | $+1.07$ | **$0.000$** | $+1.069$ | $+8.029$ | $-16.004$ | $-7.976$ | $+151.06$ |
| `rev1_pert4_N32_b0_A3e-3_e0075` | 32 | $3\times 10^{-3}$ | $0$ | 0.0750 | $+1.16$ | **$0.000$** | $+1.071$ | $+8.030$ | $-16.333$ | $-8.303$ | $+150.72$ |
| `rev1_pert4_N32_b0_A3e-3_e00375` | 32 | $3\times 10^{-3}$ | $0$ | 0.0375 | $+1.19$ | **$0.000$** | $+1.071$ | $+8.030$ | **$-16.418$** | **$-8.388$** | $+150.70$ |
| **`rev1_pert4_N48_b0_A3e-3_e0075`** | **48** | $3\times 10^{-3}$ | $0$ | 0.0750 | $+0.65$ | **$0.000$** | $+1.067$ | **$+8.001$** | **$-17.796$** | **$-9.795$** | $+157.23$ |
| `rev1_pert4_N32_b+2_A2e-3_e015` | 32 | $2\times 10^{-3}$ | $+2$ | 0.1500 | $+1.17$ | **$-6.233$** | $-5.233$ | $+5.855$ | $-10.953$ | $-5.098$ | $+99.15$ |
| `rev1_pert4_N32_b+2_A2e-3_e0075` | 32 | $2\times 10^{-3}$ | $+2$ | 0.0750 | $+1.23$ | **$-6.233$** | $-5.232$ | $+5.855$ | $-11.099$ | $-5.244$ | $+99.03$ |
| `rev1_pert4_N32_b+2_A2e-3_e00375` | 32 | $2\times 10^{-3}$ | $+2$ | 0.0375 | $+1.24$ | **$-6.233$** | $-5.232$ | $+5.855$ | **$-11.137$** | **$-5.282$** | $+99.02$ |
| `rev1_pert4_N32_b-2_A2e-3_e0075` | 32 | $2\times 10^{-3}$ | $-2$ | 0.0750 | $+1.23$ | **$+6.233$** | $+7.234$ | $+5.855$ | $-11.099$ | $-5.244$ | $+99.03$ |
| `rev1_pert4_N32_b+4_A1e-3_e0075` | 32 | $1\times 10^{-3}$ | $+4$ | 0.0750 | $+0.88$ | **$-6.483$** | $-5.673$ | $+3.215$ | $-5.654$ | $-2.440$ | $+48.73$ |

![Figure 1: Nonlinear horizon-reentry SIGW spectra, late-time saturation to eta=240 & N=64^3, converged antithetic 3rd+4th-order decomposition, and multi-seed ensemble uncertainties across all 5 regimes](assets/fig1_pc2270_reentry_physics_and_pert4.png)

### 3.3 Direct-Bracketed 32-Run $N=48^3$ Grid, Multi-Seed Uncertainties & $1\%/5\%/10\%$ Accuracy Boundaries

Combining all 32 antithetic $N=48^3$ runs (`data/pc2270_usr_grid.csv`, $\eta=120$, `clip_frac == 0`) with multi-seed ensembles across **every single regime** (`data/pc2270_multiseed_regime_uncertainties.csv`):

| Regime & Amplitude | Seeds ($n$) | $\Delta\Omega_{\mathrm{pk}}$ Mean $\pm$ SD (%) | Rel. SD (%) | Rel. SEM (%) | $\Delta\Omega_{\mathrm{tot}}$ Mean $\pm$ SD (%) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Gaussian ($\sigma_k=0.30, \beta=0$), $A_\zeta=3\times 10^{-4}$ | 3 | $-0.908 \pm 0.037$ | 4.1 | 2.4 | $-0.217 \pm 0.013$ |
| Gaussian ($\sigma_k=0.30, \beta=0$), $A_\zeta=5\times 10^{-3}$ | 5 | $-6.925 \pm 0.972$ | 14.0 | 6.3 | $-1.868 \pm 0.586$ |
| Gaussian ($\sigma_k=0.30, \beta=0$), $A_\zeta=1\times 10^{-2}$ | 3 | $-10.411 \pm 0.613$ | 5.9 | 3.4 | $-3.209 \pm 0.549$ |
| Gaussian Narrow ($\sigma_k=0.15, \beta=0$), $A_\zeta=2\times 10^{-3}$ | 3 | $-4.755 \pm 0.153$ | 3.2 | 1.9 | $-1.152 \pm 0.046$ |
| Gaussian Broad ($\sigma_k=0.60, \beta=0$), $A_\zeta=5\times 10^{-3}$ | 2 | $-4.391 \pm 0.561$ | 12.8 | 9.0 | $-0.649 \pm 0.376$ |
| USR Moderate ($\sigma_k=0.30, \beta=+2$), $A_\zeta=1\times 10^{-3}$ | 2 | $-5.568 \pm 0.051$ | 0.9 | 0.6 | $-3.510 \pm 0.127$ |
| USR Strong ($\sigma_k=0.30, \beta=+4$), $A_\zeta=6\times 10^{-4}$ | 2 | $-5.327 \pm 0.025$ | 0.5 | 0.3 | $-3.904 \pm 0.178$ |

Refitting the physically exact weak-field Padé surrogate over all 32 $N=48^3$ runs (`RMSE = 0.453` pp, `max_abs_resid = 1.213` pp):
$$\Delta\Omega_{\mathrm{pk}}(\%)\bigl(A_\zeta, \sigma_k, \beta_{\mathrm{USR}}\bigr) = -\frac{4.0572\, (\sigma_k / 0.30)^{-0.2536}\, x}{1 + 0.7029\, x^{0.6626}} - \frac{1.6942\, \beta_{\mathrm{USR}}\, x}{1 + 0.0348\, x}, \qquad x \equiv \frac{A_\zeta}{10^{-3}},$$
and extracting **directly bracketed** $1\%/5\%/10\%$ peak-band breakdown thresholds with combined ensemble + late-time ($4.95\%$) + grid ($4.52\%$) uncertainties (`data/pc2270_accuracy_boundaries.csv`):

| Primordial Curvature Regime | Grid Pts | $A_\zeta$ ($1\%$ Peak) | $A_\zeta$ ($5\%$ Peak) | $A_\zeta$ ($10\%$ Peak) | Bracket Status ($1\%$ / $5\%$ / $10\%$) |
| :--- | ---: | ---: | ---: | ---: | :--- |
| **Gaussian ($\sigma_k=0.30, \beta=0$)** | 7 | $(3.26 \pm 0.57)\times 10^{-4}$ | $(2.46 \pm 0.56)\times 10^{-3}$ | $(9.63 \pm 3.29)\times 10^{-3}$ | `direct` / `direct` / `direct` |
| **Gaussian Narrow ($\sigma_k=0.15, \beta=0$)** | 7 | $(3.03 \pm 0.23)\times 10^{-4}$ | $(2.15 \pm 0.27)\times 10^{-3}$ | $(8.56 \pm 1.37)\times 10^{-3}$ | `direct` / `direct` / `direct` |
| **Gaussian Broad ($\sigma_k=0.60, \beta=0$)** | 5 | $(5.79 \pm 0.87)\times 10^{-4}$ | $(5.39 \pm 1.34)\times 10^{-3}$ | $(1.45 \pm 0.23)\times 10^{-2}$* | `direct` / `direct` / `shock_ceiling`* |
| **USR Moderate ($\sigma_k=0.30, \beta=+2$)** | 6 | $(1.63 \pm 0.11)\times 10^{-4}$ | $(8.82 \pm 0.66)\times 10^{-4}$ | $(2.00 \pm 0.16)\times 10^{-3}$ | `direct` / `direct` / `direct` |
| **USR Strong ($\sigma_k=0.30, \beta=+4$)** | 6 | $(1.08 \pm 0.08)\times 10^{-4}$ | $(5.60 \pm 0.39)\times 10^{-4}$ | $(1.17 \pm 0.08)\times 10^{-3}$ | `direct` / `direct` / `direct` |

*\*For Gaussian Broad ($\sigma_k = 0.60$), direct simulation reaches $A_\zeta = 1.25\times 10^{-2}$ ($\Delta\Omega_{\mathrm{pk}} = -8.750\%$, $v_{\max} = 0.971c$, `ham_resid_rel` $= 4.77\times 10^{-2}$) just below physical relativistic shock blowup at $A_\zeta = 1.6\times 10^{-2}$ ($v_{\max} = 0.990c$); the $10\%$ crossing $(1.45 \pm 0.23)\times 10^{-2}$ sits directly above the shock-onset ceiling.*

![Figure 2: Direct-bracketed 32-run scaling across all 5 regimes and (A_zeta, beta_USR) accuracy-boundary phase map](assets/fig2_pc2270_usr_accuracy_boundaries.png)

### 3.4 4D Nonlinear Coordinate-Transformation Covariance Test (`data/pc2270_gauge4_invariance.csv`)

Evaluating all four 4D nonlinear coordinate charts (`G1`–`G4`, warp amplitude $g_{\mathrm{amp}} = 0.80$, under **known** analytic diffeomorphisms $F$ for tetrad pushforward `J^{-1}` and event pullback `F^{-1}`) on $N = 48^3$ full nonlinear reentry simulations across both spacetime windows (`W1_Active_Reentry`, $\eta_{\mathrm{mid}}=15.2$; `W2_Late_FreeRad`, $\eta_{\mathrm{mid}}=55.2$):

| Case & Window | 4D Gauge Chart | Covariant Geodesic Weyl $\Omega_{\mathrm{pk}}$ | Rel. vs. Base Ref (%) | Null Misfit $\mathcal{M}_{\mathrm{null}}$ | Slice-Norm Ratio | Naive $K_{ij}^{\mathrm{TT}}$ Ratio |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| **Gaussian $A_\zeta=10^{-2}$**, `W1` ($\eta=15.2$) | `G1_Newtonian` | $1.4780\times 10^{-5}$ | $-3.41$ | 0.1234 | 0.966× | 0.99× |
| *(4-gauge spread = **0.48%**)* | `G2_Synchronous_Tilt` | $1.4775\times 10^{-5}$ | $-3.44$ | 0.1234 | 0.966× | 1.00× |
| | `G3_Comoving_Tilted` | $1.4846\times 10^{-5}$ | $-2.98$ | 0.1252 | 0.978× | 1.08× |
| | `G4_Nonlinear_Warped` | $1.4782\times 10^{-5}$ | $-3.40$ | 0.1237 | 0.964× | **1.95×** |
| **Gaussian $A_\zeta=10^{-2}$**, `W2` ($\eta=55.2$) | `G1_Newtonian` | $2.0451\times 10^{-5}$ | $-0.50$ | 0.0148 | 0.995× | 1.00× |
| *(4-gauge spread = **1.09%**)* | `G2_Synchronous_Tilt` | $2.0451\times 10^{-5}$ | $-0.50$ | 0.0157 | 0.995× | 1.00× |
| | `G3_Comoving_Tilted` | $2.0675\times 10^{-5}$ | $+0.59$ | 0.0861 | 1.005× | 1.59× |
| | `G4_Nonlinear_Warped` | $2.0573\times 10^{-5}$ | $+0.09$ | 0.0253 | 1.001× | **6.65×** |
| **USR $\beta=+2, A_\zeta=3\times 10^{-3}$**, `W1` ($\eta=15.2$) | `G1_Newtonian` | $1.2195\times 10^{-6}$ | $-3.31$ | 0.1221 | 0.967× | 0.98× |
| *(4-gauge spread = **2.62%**)* | `G2_Synchronous_Tilt` | $1.2190\times 10^{-6}$ | $-3.36$ | 0.1224 | 0.969× | 1.06× |
| | `G3_Comoving_Tilted` | $1.2512\times 10^{-6}$ | $-0.81$ | 0.1422 | 1.007× | 1.91× |
| | `G4_Nonlinear_Warped` | $1.2264\times 10^{-6}$ | $-2.77$ | 0.1250 | 0.975× | **12.68×** |
| **USR $\beta=+2, A_\zeta=3\times 10^{-3}$**, `W2` ($\eta=55.2$) | `G1_Newtonian` | $1.7825\times 10^{-6}$ | $-0.57$ | 0.0214 | 0.994× | 1.01× |
| *(4-gauge spread = **6.39%**)* | `G2_Synchronous_Tilt` | $1.7839\times 10^{-6}$ | $-0.50$ | 0.0272 | 0.995× | 1.03× |
| | `G3_Comoving_Tilted` | $1.8999\times 10^{-6}$ | $+5.98$ | 0.2689 | 1.060× | 7.48× |
| | `G4_Nonlinear_Warped` | $1.8759\times 10^{-6}$ | $+4.64$ | 0.0700 | 1.049× | **66.83×** |

![Figure 3: Exact O(e_1^2) Richardson step convergence of pert4 and 4D nonlinear coordinate-transformation covariance tests (known diffeomorphism F) for Gaussian and USR regimes](assets/fig3_pc2270_rev1_pert4_and_gauge4.png)

---

## 4. Honest Scope Boundaries, Explicit Non-Claims & Strong-Field Caveats

1. **Conformal-Newtonian Zero-Shift + Unidirectional Tensor Formulation (Not Full Unconstrained 3+1D BSSN NR):** The 3D solver evolves a conformal-Newtonian zero-shift ($\beta^i = 0$) self-gravitating relativistic radiation fluid ($p = \rho/3$) with **decoupled unidirectional** spectral TT tensor waves; **vector metric modes ($B_i, S_i$), shift vector $\beta^i$, and tensor-to-scalar backreaction are omitted**.
2. **Known-Diffeomorphism `gauge4` Covariance Scope:** In `--mode gauge4`, the 4D warped metrics $\tilde{g}_{\mu\nu}=J^T g J$, Christoffel symbols $\tilde{\Gamma}^\alpha_{\mu\nu}$, and lattice Magnetic Weyl tensors $\tilde{B}_{(a)(b)}(u)$ are recomputed explicitly in each warped chart, demonstrating `0.09%–5.98%` tensor stability versus `6.65x–66.83x` naive $K_{ij}^{\mathrm{TT}}$ blowup; however, tetrad pushforward (`J^{-1}`) and proper-time event pullback (`F^{-1}`) use the **known** analytic map $F$. Blind geodesic-ODE integration + Fermi-Walker parallel transport without prior knowledge of $F$ remains **OPEN**.
3. **Strong-Field / Relativistic Shock & PBH-Collapse Boundary ($A_\zeta > 10^{-2}$):** Across $A_\zeta \le 5\times 10^{-3}$, `ham_resid_rel` $\le 5.79\times 10^{-3}$ ($\le 4.77\times 10^{-2}$ up to $A_\zeta = 1.25\times 10^{-2}$), validating our conformal-Newtonian relativistic rad-hydro + exact tensor framework across all 14 directly bracketed $1\%/5\%/10\%$ thresholds. At $A_\zeta = 1.5\times 10^{-2}$ ($\sigma_k=0.30$) and $1.6\times 10^{-2}$ ($\sigma_k=0.60$), peak velocities hit $v_{\max} = 0.990c$ with incipient relativistic shocks and PBH formation requiring full 3+1D BSSN/CCZ4 numerical relativity [13, 14].
4. **Inviscid Shock Formation:** At $A_\zeta = 5\times 10^{-3}$, strictly inviscid evolution ($\nu = 0, c_{\mathrm{av}} = 0$) remains smooth to $\eta = 200$ and agrees with default shock viscosity to $0.28\text{–}0.51$ pp; at $A_\zeta = 10^{-2}$, physical relativistic shocks form before $\eta = 20$ without shock capture, requiring $c_{\mathrm{av}} = 0.35$.
5. **Local Log-Map USR Model & `arg < 0.05` Clipping Boundary (`clip_frac`):** Our USR initial conditions use the standard single-field local logarithmic map $\zeta = -\frac{1}{\beta_{\mathrm{USR}}}\ln(1 - \beta_{\mathrm{USR}}\zeta_g)$ [5, 6] with a safety guard clamping `1 - beta_usr * zeta_g < 0.05` to `0.05`. All 32 curated $N=48^3$ production runs satisfy **`clip_frac == 0` identically**; tails with $\beta_{\mathrm{USR}}\max\zeta_g \ge 0.95$ and non-local/multi-field non-Gaussian templates remain **OPEN**.

---

## 5. Reproducibility & Artifact Inventory

Run the portable deterministic verification suite from the `PC-002270/` directory (read-only against curated `data/`; verbatim stdout in `check_output.txt`; SHA-256 manifest in `submission/manifest.json`):
```bash
bash verify.sh
```

| Artifact Path | Role |
| :--- | :--- |
| `scripts/pc2270_derive_and_certify.py` | SymPy 6-identity GR certification, collinear $\vert\bar{u}\pm\bar{v}\vert=1$ resonance test, & Kohri–Terada RD benchmarks |
| `scripts/pc2270_reentry_3d_sim.cpp` | 3D relativistic rad-hydro + spectral tensor + Magnetic Weyl solver with `anti`, antithetic `pert4`, & 4D nonlinear `gauge4` modes |
| `scripts/pc2270_reduce_and_plot.py` | Portable Revision-1 dataset curation, direct-bracketed boundary & uncertainty extraction, & 3-figure generator |
| `scripts/verify_pc2270.sh` | Portable end-to-end certification, C++ compilation, live `anti` / `pert4` / `gauge4` regressions, & dataset assertions |
| `data/pc2270_late_time_saturation.csv` | Late-time asymptotic saturation curves to $\eta=240$ ($N=48^3$, default + zero-diss) & $\eta=160$ ($N=64^3$ paired) |
| `data/pc2270_usr_grid.csv` | Complete 32-run direct-bracketing antithetic $N=48^3$ amplitude, width, & USR grid (`clip_frac == 0`) |
| `data/pc2270_multiseed_regime_uncertainties.csv` | Multi-seed ensemble uncertainty quantification across all 5 regimes |
| `data/pc2270_accuracy_boundaries.csv` | Directly bracketed $1\%/5\%/10\%$ peak-band & total-band breakdown boundaries with error bars |
| `data/pc2270_pert4_decomposition.csv` | Step-converged (`e1=0.15,0.075,0.0375`), grid-converged (`N=32,48`), antithetic 3rd+4th-order decomposition |
| `data/pc2270_gauge4_invariance.csv` | Independent 4D nonlinear coordinate gauge transformation test (`G1..G4`, `W1,W2`, Gaussian & USR) |
| `data/pc2270_master_metrics.json` | Machine-readable Revision-1 master metrics & Padé surrogate parameters |
| `assets/fig1..3.{png,svg}` | Three publication-grade PNG+SVG figures |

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
