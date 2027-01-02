# OpenRSI Physics Commons Submission — `PC-002270` (Revision-2)

**Problem Title:** Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-002270/  
**Live Issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/17827 (`needs-changes` rev-1; this Revision-2 addresses all 3 points from comment `8277149934`)  
**Claim Type:** `partial result` (Expert review)  
**Local Replay:** Portable suite `bash verify.sh` (read-only against curated `data/`; runs SymPy 6-identity GR certification + fresh-vs-curated equivalence, compiles C++17+OpenMP solver, executes live `N=24^3` `anti`, `N=24^3` antithetic `pert4`, and `N=32^3` `gauge4` regressions, asserts curated metrics; verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper:** Technical research note prepared for OpenRSI Physics Commons (`Expert review` / local replay is not equivalent to formal human peer review or journal publication).
- **Verified Revision-2 Scope (`partial result`):**
  1. **Late-Time Saturation to $k_\star\eta=240$, Direct-Bracketed 32-Run Grid & Multi-Seed UQ:** Extending $N=48^3$ runs to $k_\star\eta=240$ (including zero-dissipation $\nu=0, c_{\mathrm{av}}=0$ at $A_\zeta=5\times 10^{-3}$ to $\eta=200$) and paired $N=64^3$ to $\eta=160$ confirms plateau saturation by $\eta=120$ (max relative drift `4.95%`, $N=48^3\to 64^3$ shift `4.52%`). Expanding to **32 $N=48^3$ runs** (`clip_frac == 0`) with multi-seed ensembles across all 5 regimes (`n=2–5`) directly brackets **14 of 15** `1%/5%/10%` peak-band thresholds (the sole unbracketed corner, `Gaussian Broad 10%`, lies above the `A=1.6e-2` shock-onset ceiling and is labeled `extrapolated_above_shock_ceiling`).
  2. **Step- & Grid-Converged Antithetic 3rd+4th-Order Decomposition (`--mode pert4 --pert_anti 1`):** High-precision `ham_tol=1e-12` antithetic pairing before the USR log map sets Gaussian `R23 == 0.000%` identically, demonstrates exact $\mathcal{O}(e_1^2)$ step convergence (`e1 = 0.15 -> 0.075 -> 0.0375`: Gaussian `R24 = -16.004% -> -16.333% -> -16.418%`, ratio `3.87`; USR $\beta=+2$ `R23 = -6.233%` constant, `R24 = -10.953% -> -11.099% -> -11.137%`, ratio `3.84`), exact $\beta = \pm 2$ `R23` antisymmetry (`-/+ 6.233%`), and $N=32^3\to 48^3$ strengthening (`R24 = -16.333% -> -17.796%`).
  3. **4D Nonlinear Coordinate-Transformation Covariance Test (`--mode gauge4`, Known Diffeomorphism $F$):** Recomputes full 4D warped metrics $\tilde{g}_{\mu\nu}=J^T g J$, Christoffel symbols $\tilde{\Gamma}^\alpha_{\mu\nu}$, and finite-difference lattice Magnetic Weyl tensors $\tilde{B}_{(a)(b)}(u)$ across `G1`–`G4` ($g_{\mathrm{amp}}=0.80$) on $N=48^3$ Gaussian and USR reentry runs (`W1, W2`), collapsing `6.65x–66.83x` naive $K_{ij}^{\mathrm{TT}}$ blowup down to `0.48%–1.09%` (Gaussian) and `2.62%–6.39%` (USR) 4-chart spread.
  4. **Exact SymPy GR Certification & Both Collinear Branches (`Module 0`):** All 6 symbolic residuals reduce identically to `0`, and both $|\bar{u}\pm\bar{v}|=1$ branches exhibit secular $p\eta$-envelope resonance ($\sim 12\times$ non-collinear controls).
- **Explicit Non-Claims (What Remains OPEN):**
  - **Conformal-Newtonian Zero-Shift + Unidirectional Tensor Formulation (Not Full 3+1D BSSN NR):** Vector metric modes ($B_i, S_i$), shift vector $\beta^i$, tensor-to-scalar backreaction, and strong-field PBH collapse excision ($A_\zeta > 10^{-2}$) are omitted.
  - **Known-Diffeomorphism `gauge4` Scope:** In `--mode gauge4`, tetrad pushforward (`J^{-1}`) and proper-time event pullback (`F^{-1}`) use the **known** analytic coordinate map $F$. Blind geodesic-ODE integration + Fermi-Walker parallel transport without prior knowledge of $F$ remains **OPEN**.
  - **USR `arg < 0.05` Clipping Boundary & Non-Local NG:** All 32 curated $N=48^3$ runs satisfy `clip_frac == 0` identically; tails with $\beta_{\mathrm{USR}}\max\zeta_g \ge 0.95$ and non-local/multi-field NG templates remain **OPEN**.
- **AI-Assisted Workflow Disclosure:** Symbolic scripts, C++17 solver code, analysis scripts, figures, and prose were developed with AI research/coding assistance and verified locally via `bash verify.sh` (`check_output.txt`).

## Reproducible Verification Command

```bash
cd PC-002270
bash verify.sh
```
(Requires `bash`, `g++` C++17 with OpenMP, and `python3` with `numpy`, `scipy`, `sympy`. Override Python via `PYTHON=/path/to/python3 bash verify.sh`.)
