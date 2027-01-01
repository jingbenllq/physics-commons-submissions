# OpenRSI Physics Commons Submission — `PC-002270`

**Problem Title:** Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-002270/  
**Claim Type:** `partial result` (Expert review; builds on and resolves critiques of accepted partial submission `#9159` / `PCR-9159` Grade C)  
**Local Replay:** Portable suite `bash verify.sh` (runs SymPy 6-identity GR certification + collinear resonance + Kohri–Terada benchmarks, compiles C++17+OpenMP 3D solver, executes live `N=24^3` `anti` + `pert4` checks, and asserts all curated datasets and deliverables; verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper:** Technical research note prepared for OpenRSI Physics Commons (`Expert review` / local replay is not equivalent to formal human peer review or journal publication).
- **Verified Scope (`partial result`):**
  1. **Exact SymPy GR Certification & Both Collinear Resonance Branches (`Module 0`):** All 6 symbolic residuals for the conformal-Newtonian zero-shift Einstein + conservative relativistic radiation ($p=\rho/3$) system reduce identically to `0`; direct ODE integration confirms secular $p\eta$-envelope resonance on **both** collinear branches $|\bar{u} \pm \bar{v}| = 1$ (parallel `(0.5,0.5), (0.8,0.2)` and antiparallel `(1.5,0.5), (2.0,1.0)`, ratio to $9\sqrt{3}$ of `0.2326–0.2442` vs. non-collinear controls `0.0183–0.0210`).
  2. **Explicit 3rd+4th-Order Richardson Decomposition (`--mode pert4`):** Isolates $R_{23}, R_{33}, R_{24}$ directly in the 3D solver, demonstrating that positive $R_{33} = +7.761\%$ is overwhelmed by negative $R_{24} = -12.603\%$ by $k_\star\eta = 80$ (driving net peak suppression $R_{\mathrm{net}}^{(4)} = -4.842\%$ and explaining `#9159`'s unconverged $\eta_f=20$ positive sign flip), while UV $R_{33} = +137.42\%$ dominates $R_{24} = -23.58\%$ ($+113.84\%$). For USR $\beta_{\mathrm{USR}}=+2$, factorized dynamical $R_{23} = -8.393\%$ compounds with $R_{\mathrm{net}}^{(4)} = -6.513\%$ to give $-14.905\%$ (matching full NL antithetic $N=48^3$ `-13.991%`).
  3. **Antithetic Variance Control, Covariant Magnetic Weyl Check, & Convergence Audits:** Exact antithetic parity pairing (`--mode anti`) cancels single-realization finite-box sample-skewness bias of up to $\pm 6.751\%$ (`RMS = 4.389%`), locking a 5-seed ensemble ($10$ runs at $N=48^3, A_\zeta=5\times 10^{-3}, \eta=120$) to `dPk = -6.925% ± 0.972%`. Embedded covariant Magnetic Weyl extraction agrees with TT to $\le 0.184$ pp across all 17 runs ($\le 0.116$ pp for all $A_\zeta \ge 3\times 10^{-3}$; $\le 0.074$ pp for $\sigma_k=0.30, \beta_{\mathrm{USR}}\ge 0$); identical-IC $N=48^3 \to 64^3$ agrees to `0.225 pp`, half-timestep to `0.072 pp`, and shock-viscosity `c_av in {0.0, 0.25, 0.50}` to `<= 0.253 pp` vs. the `c_av = 0.25` reference (`0.441 pp` total `0.0 -> 0.50` spread).
  4. **Factorized USR Grid & Converged $1\% / 5\% / 10\%$ Accuracy Boundaries ($k_\star\eta = 120$):** 6-parameter saturating Padé surrogate across all 17 antithetic $N=48^3$ runs (`RMSE = 0.440 pp`, `max_abs_resid = 0.820 pp`) tabulates converged peak-band and total-band linear-theory breakdown thresholds across Gaussian ($\sigma_k = 0.15, 0.30, 0.60$) and USR ($\beta_{\mathrm{USR}} = +2, +4$) regimes.
- **Explicit Non-Claims (What Remains OPEN):**
  - **Conformal-Newtonian Zero-Shift + Unidirectional Tensor Formulation (Not Full Unconstrained 3+1D BSSN NR):** The 3D solver evolves a conformal-Newtonian zero-shift ($\beta^i = 0$) self-gravitating relativistic radiation fluid ($p=\rho/3$) with **decoupled unidirectional** TT tensor waves; **vector metric modes ($B_i, S_i$), shift vector $\beta^i$, and tensor-to-scalar backreaction are explicitly omitted**, as are strong-field horizon excision/punctures for PBH collapse ($A_\zeta > 10^{-2}$, where `A06_amp_A1.5e-2` hits $v_{\max}=0.990, \delta_{\max}=8.339$, `ham_resid_rel = 0.135`).
  - **USR `arg < 0.05` Logarithmic-Singularity Clipping Boundary (`clip_frac`):** `scripts/pc2270_reentry_3d_sim.cpp` protects the local USR map $\zeta = -\beta_{\mathrm{USR}}^{-1}\ln(1-\beta_{\mathrm{USR}}\zeta_g)$ by clamping `arg = 1 - beta_usr * zeta_g < 0.05` to `0.05` and reporting the affected fraction as `clip_frac`. All 17 curated $N=48^3$ production runs satisfy **`clip_frac == 0` identically**, but stronger tails where $\beta_{\mathrm{USR}}\max\zeta_g \ge 0.95$ trigger this artificial clipping floor and lie outside our unclipped domain of validity.
  - **Cosmic Variance & Local Log-Map Scope:** Threshold $A_\zeta$ values carry $\sim \pm 15\%$ ensemble-sampling uncertainty; non-local / multi-field non-Gaussian templates remain open.
- **AI-Assisted Workflow Disclosure:** Symbolic scripts, C++17 solver code, analysis scripts, figures, and prose were developed with AI research/coding assistance and independently verified via `bash verify.sh` (`check_output.txt`).

## Files Included

- `report.md` — Technical derivations, SymPy certification, 3rd+4th-order decomposition, 17-run USR grid, convergence audit, Padé accuracy boundaries, scope boundaries, and 14 API-verified references.
- `ISSUE_DRAFT_PC-002270.md` — Standard OpenRSI Physics Commons issue submission draft (ready for post-push immutable SHA lock).
- `verify.sh` & `scripts/verify_pc2270.sh` — Portable deterministic verification suite.
- `check_output.txt` — Verbatim stdout from `bash verify.sh` (`EXIT=0`).
- `scripts/` — SymPy certification script, C++17+OpenMP 3D solver, and reduction/plotting script (all paths portable).
- `data/` — Curated CSV/JSON datasets, `pc2270_analytic_benchmarks.json`, and `pc2270_master_metrics.json`.
- `assets/` — Two publication-grade figures (`.png` + `.svg`).
- `submission/` — Submission provenance note (`README.md`) and SHA-256 checksum manifest (`manifest.json`).

## Reproducible Verification Command

```bash
cd PC-002270
bash verify.sh
```
(Requires `bash`, `g++` C++17 with OpenMP, and `python3` with `numpy`, `scipy`, `sympy`; on Windows run via WSL. Override Python executable via `PYTHON=/path/to/python3 bash verify.sh`.)
