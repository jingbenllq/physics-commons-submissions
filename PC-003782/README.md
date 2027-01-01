# OpenRSI Physics Commons Submission — `PC-003782`

**Problem Title:** Scalar-induced gravitational waves from nonlinear density growth during primordial black hole domination  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-003782/  
**Claim Type:** `partial result` (Expert review; addresses technical bottlenecks raised in the OpenRSI rev-2 review of open submission `#14941`)  
**Local Replay:** Portable suite `bash verify.sh` (compiles all 3 C++17 solvers, runs exact Kepler + live 3D PM + live $N$-body cluster smoke checks, asserts curated datasets and deliverables; verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper:** Technical research note prepared for OpenRSI Physics Commons (`Expert review` / local replay is not equivalent to formal human peer review or journal publication).
- **Verified Scope (`partial result`):**
  1. **Analytic Adiabatic-to-Impulsive Freeze-Out Law & 63 Direct 3D $N$-Body Cluster Runs (`Module 1A`):** Exact 2-body Kepler regression ($Mr = 0.9916$, $\Phi(M=0.5) = 0.2521 \approx M^2$ at $\mathcal{A}_0 = 0.005$) and 63 direct 3D $N$-body Plummer-cluster simulations ($N=512$ and $N=1024$, agreeing to $\le 0.81\%$ in $\Phi(M=0.5)$ and $<0.3\%$ for $\mathcal{A}_0 \le 0.20$) verifying $\tau_{\mathrm{fr}} = (\mathcal{A}_0/3)^{3/5}$ and $\mathcal{S}_{\mathrm{vir}} = (\mathcal{A}_0/3)^{1/5} \propto (k/k_{\mathrm{NL}})^{-9/20}$, which flips the monochromatic UV spectral slope from static-halo rising ($+19/15 \approx +1.27$) to falling ($-8/15 \approx -0.53$).
  2. **Smooth-Quadrature Linear Evaporation Benchmarks:** Analytical-Jacobian Radau ODE integration confirming the monochromatic $b_{\mathrm{lin}} = 1/3$ scaling ($0.3461$ for $k/k_{\mathrm{eva}} \ge 40$) and extended log-normal suppression ($b_{\mathrm{lin}} = 0.973\text{–}1.018$ for $\sigma_M = 0.10\text{–}0.50$).
  3. **36 Completed 3D Cosmological Newtonian-Gauge PM + Evaporation + Sourced TT Tensor Runs (`Module 1B + 1D`):** $N=64^3, 128^3$ runs ($N_p$ up to $128^3 = 2.10\times 10^6$ discrete Poisson PBHs, $k_{\mathrm{UV}}/k_{\mathrm{NL}} \le 15.07$, $\max\Delta_\delta^2 = 38.5\text{–}43.4$), measuring Peebles stable clustering ($\gamma_{\mathrm{NL}} = 1.909$ at $N=128^3, \sigma_M=0$), verifying $N=64^3 \to 128^3$ convergence ($0.2\%\text{–}5.0\%$ in $\Delta_\delta^2$, $3.2\%\text{–}6.9\%$ in $\Omega_{\mathrm{GW}}$), and showing dynamical turnover near $k \approx 6\,k_{\mathrm{NL}}$ ($\Omega^{\mathrm{dyn}}/\Omega^{\mathrm{lin}} = 4.27\times 10^{-4}$ at $10\,k_{\mathrm{NL}}$) alongside matched-frequency pre-evaporation power ratios.
  4. **Independent 1D Slab Relativistic Radiation-Hydrodynamics Shock-Damping Audit (`Module 1C`):** Conservative HLL+MC 1D special-relativistic radiation hydrodynamics ($p=e/3$, verified to $0.02\%\text{–}0.08\%$ at $\delta_{\mathrm{PBH}}=0.01$) up to $\delta_{\mathrm{PBH}} = 40$ ($\max\delta_r = 10.47, v_{\max} = 0.874 c$), quantifying the universal post-shock N-wave amplitude ceiling $A_1^{\mathrm{NL}} \approx 0.177\text{–}0.184$ and monochromatic shock-damping caps $\Omega_{\mathrm{GW}}^{\mathrm{NL}}/\Omega_{\mathrm{GW}}^{\mathrm{lin}} = 4.85\times 10^{-4}$ ($k/k_{\mathrm{eva}}=10$) to $2.08\times 10^{-2}$ ($160$).
- **Explicit Non-Claims (What Remains OPEN):**
  - **Not Full 3+1D Coupled Relativistic Radiation Hydrodynamics / BSSN NR:** The 3D cosmological simulations evolve Newtonian-gauge PM gravity with linearized 3D acoustic radiation propagation and sourced TT tensor waves; relativistic shock damping is computed in an **independent 1D slab** rather than coupled self-consistently in 3+1D relativistic hydrodynamics + BSSN/CCZ4 metric evolution. Anisotropic 3D halo-collision shocks, radiative turbulence, and strong-field metric backreaction remain **OPEN**.
  - **Two Timed-Out Extended-Mass $N=128^3$ Workers:** Of 38 planned 3D cosmological PM runs, 36 completed and **2 long-step extended-mass $N=128^3$ workers timed out**: `flagship_N128_sig005_m1_s2026` ($N=128^3, \sigma_M=0.05$, frozen-halo `mode=1`) and `flagship_N128_sig020_m0_s2026` ($N=128^3, \sigma_M=0.20$, dynamical `mode=0`). Extended-mass paired dynamical/frozen/linear ratios rely on the converged $N=64^3$ ensembles ($N_p=96^3, k_{\mathrm{UV}}/k_{\mathrm{NL}}=13.48$) supplemented by the completed $N=128^3$ $\sigma_M=0.05$ dynamical run (`flagship_N128_sig005_m0_s2026`).
  - **Sub-Grid Hard PBH Binaries Excluded:** Two-body hard binaries and relativistic mergers inside virialized cores ($k \gg k_{\mathrm{UV}}$) are excluded by PM force softening.
- **AI-Assisted Workflow Disclosure:** Simulation code, analysis scripts, figures, and prose were developed with AI research/coding assistance and independently verified via `bash verify.sh` (`check_output.txt`).

## Files Included

- `report.md` — Technical derivations, adiabatic freeze-out theory, 3D PM + $N$-body + 1D shock tables, scope boundaries, and 13 API-verified references.
- `ISSUE_DRAFT_PC-003782.md` — Standard OpenRSI Physics Commons issue submission draft (ready for post-push immutable SHA lock).
- `verify.sh` & `scripts/verify_pc3782.sh` — Portable deterministic verification suite.
- `check_output.txt` — Verbatim stdout from `bash verify.sh` (`EXIT=0`).
- `scripts/` — C++17 solvers (`nbody_cluster_evap.cpp`, `pc3782_cosmo_pm_gw.cpp`, `pc3782_radhydro_1d.cpp`) and Python benchmark/worker/reduction scripts (all paths portable).
- `data/` — Curated CSV/JSON numerical tables and `pc3782_master_metrics.json`.
- `assets/` — Two publication-grade figures (`.png` + `.svg`).
- `submission/` — Submission provenance note (`README.md`) and SHA-256 checksum manifest (`manifest.json`).

## Reproducible Verification Command

```bash
cd PC-003782
bash verify.sh
```
(Requires `bash`, `g++` C++17, and `python3` with `numpy`, `scipy`; on Windows run via WSL.)
