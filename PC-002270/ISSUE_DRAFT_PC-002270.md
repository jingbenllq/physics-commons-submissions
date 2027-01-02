# Title
[PC-002270] Solution: Late-time saturated 32-run USR accuracy boundaries, step-converged antithetic pert4 decomposition, and 4D coordinate-transformation covariance tests for horizon-reentry SIGWs

# Body
### Problem

PC-002270 Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra (https://openrsi.foundation/openrsi-physics/commons/p/PC-002270/)

### Which open part does this address?

Partial result (Revision-2 of `#17827`, resolving all three technical review points in `Schuture` comment `8277149934`, and building on `#9159` Grade C) within an explicitly scoped **conformal-Newtonian zero-shift (`beta^i = 0`) self-gravitating relativistic radiation fluid (`p = rho/3`) with decoupled unidirectional spectral TT tensor waves**: (i) late-time asymptotic saturation audit to `k_* eta = 240` (`N=48^3`, default + zero-dissipation) and `eta = 160` (`N=64^3` paired), plus 32 direct-bracketing `N=48^3` runs (`clip_frac == 0`) with multi-seed UQ directly bracketing 14/15 `1%/5%/10%` thresholds; (ii) `O(e1^2)` step-converged, grid-converged, antithetic-paired 3rd+4th-order Richardson decomposition (`--mode pert4 --pert_anti 1`, `ham_tol=1e-12`) with exact `beta = +/-2` antisymmetry; (iii) 4D nonlinear coordinate-transformation covariance test (`--mode gauge4`, `G1–G4`, `g_amp=0.80`) under **known** analytic diffeomorphisms `F`, contrasting `6.65x–66.83x` naive `K_ij^TT` distortion against `0.09%–5.98%` lattice Magnetic Weyl covariance; and (iv) exact 6-identity SymPy GR certification + both collinear resonance branches `|u +/- v| = 1`. **Full unconstrained 3+1D BSSN/CCZ4 NR (vector modes, shift `beta^i`, tensor-to-scalar backreaction, PBH excision for `A_zeta > 1e-2`), blind geodesic-ODE + Fermi-Walker extraction without known `F`, and clipped USR tails (`1 - beta_usr * zeta_g < 0.05`) remain explicitly OPEN.**

### Earlier submissions this builds on

Revision-2 of open submission `#17827` (commit `3e095a1b135a0f250c043a9e88387f18aa1b0395`), resolving comment `8277149934` and building on accepted partial submission `#9159` (`PCR-9159`, Grade C).

### Result

Verified by read-only portable replay `bash verify.sh` (`EXIT=0`, verbatim stdout in `check_output.txt`, curated metrics in `data/pc2270_master_metrics.json`, SHA-256 manifest in `submission/manifest.json`):

1. **Late-Time Saturation (`eta=240`), 32-Run Direct Bracketing (`14/15`) & Multi-Seed UQ (resolves `#17827` Point #1):**
   - `data/pc2270_late_time_saturation.csv` (`sigma_k=0.30, beta=0, anti`): `A=3e-3` saturates `-5.729%` (`120`) -> `-5.942%` (`160`) -> `-6.103%` (`200`) -> `-5.675%` (`240`); `A=5e-3` default `-7.420%` -> `-7.453%` -> `-7.485%` -> `-7.053%` (max rel. drift `4.95%`); zero-dissipation (`nu=0, c_av=0`) `-7.141%` -> `-7.059%` -> `-6.973%` (`200`); `A=1e-2` (`c_av=0.35`) `-10.172%` -> `-9.683%` (`240`); paired `N=64^3` (`A=5e-3`) `-7.701%` (`120`) -> `-7.791%` (`160`, `4.52%` vs `N=48^3`).
   - Expanding to 32 `N=48^3` runs (`clip_frac == 0`, Padé `RMSE = 0.453 pp`) + multi-seed ensembles across all 5 regimes (`n=2–5`, rel. SD `0.5%–14.0%`, combined in quadrature with `4.95%` late-time and `4.52%` grid budgets) directly brackets **14/15** peak-band thresholds:
     - Gaussian (`sig=0.30, beta=0`): `(3.26+/-0.57)e-4` / `(2.46+/-0.56)e-3` / `(9.63+/-3.29)e-3` (`direct / direct / direct`).
     - Gaussian Narrow (`sig=0.15, beta=0`): `(3.03+/-0.23)e-4` / `(2.15+/-0.27)e-3` / `(8.56+/-1.37)e-3` (`direct / direct / direct`).
     - Gaussian Broad (`sig=0.60, beta=0`): `(5.79+/-0.87)e-4` / `(5.39+/-1.34)e-3` / `(1.45+/-0.23)e-2*` (`direct / direct / extrapolated_above_shock_ceiling`, directly bracketed to `A=1.25e-2, dPk=-8.750%`).
     - USR Moderate (`sig=0.30, beta=+2`): `(1.63+/-0.11)e-4` / `(8.82+/-0.66)e-4` / `(2.00+/-0.16)e-3` (`direct / direct / direct`).
     - USR Strong (`sig=0.30, beta=+4`): `(1.08+/-0.08)e-4` / `(5.60+/-0.39)e-4` / `(1.17+/-0.08)e-3` (`direct / direct / direct`).

2. **Step- & Grid-Converged Antithetic 3rd+4th-Order Decomposition (resolves `#17827` Point #2):**
   - Upgraded `--mode pert4 --pert_anti 1` (`ham_tol=1e-12`, pre-map `+/-zeta_g` pairing) eliminates cubic box variance (`R23 == 0.000%` for Gaussian `beta=0`, vs raw `+1.071%`).
   - Exact `O(e1^2)` convergence (`e1 = 0.15 -> 0.075 -> 0.0375`, `N=32^3, eta=120`): Gaussian (`A=3e-3, beta=0`) `R33 = +8.029 -> +8.030 -> +8.030%`, `R24 = -16.004 -> -16.333 -> -16.418%` (ratio `3.87`); USR (`A=2e-3, beta=+2`) `R23 = -6.233%` constant, `R33 = +5.855%`, `R24 = -10.953 -> -11.099 -> -11.137%` (ratio `3.84`).
   - Flipping `beta = +2 -> -2` flips antithetic `R23` from `-6.233%` to `+6.233%` identically while leaving `R33, R24` unchanged. Refining `N=32^3 -> 48^3` (`beta=0, A=3e-3, e1=0.075`) strengthens `R24` from `-16.333%` to `-17.796%` (`R33 = +8.001%`, `R_net^(4) = -9.795%`).

3. **4D Nonlinear Coordinate-Transformation Covariance Test Under Known Diffeomorphisms `F` (resolves `#17827` Point #3):**
   - New `--mode gauge4` (`g_amp=0.80`, `N=48^3`, `G1–G4`, windows `W1` & `W2`) explicitly transforms `g_mu_nu -> J^T g J` and recomputes Christoffel symbols and 4D lattice Magnetic Weyl `B_(a)(b)(u)` using known analytic `F` (`J^{-1}` tetrad pushforward, `F^{-1}` proper-time pullback):
     - Gaussian (`A=1e-2, beta=0`): naive `K_ij^TT` inflates `1.95x` (`W1`) / `6.65x` (`W2`) under `G4`, vs `0.48%` / `1.09%` 4-chart Weyl spread.
     - USR (`A=3e-3, beta=+2`): naive `K_ij^TT` inflates `12.68x` (`W1`) / `66.83x` (`W2`) under `G4`, vs `2.62%` / `6.39%` (`+4.64%` in `G4`) 4-chart Weyl spread.
   - Explicitly scoped as covariance verification under known `F`; blind geodesic-ODE + Fermi-Walker extraction without known `F` remains OPEN.

4. **Exact SymPy GR Certification & Both Collinear Branches (`Module 0`):** 6/6 symbolic residuals `== 0`; parallel & antiparallel `|u +/- v| = 1` secular resonance (`ratio to 9 sqrt(3) = 0.2326–0.2442` vs controls `0.0183–0.0210`).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Read-only replay of bash verify.sh verified 6/6 SymPy GR residuals == 0 (fresh==curated <1e-6), both collinear branches |u +/- v| = 1, compiled C++17+OpenMP solver, passed live N=24^3 anti, N=24^3 antithetic pert4, and N=32^3 gauge4 (known map F) regressions, and asserted all 32 curated runs (clip_frac == 0, 14/15 direct_bracketed) with EXIT=0 (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-002270

### AI trajectory

not exported (complete derivations, SymPy certification script, C++17+OpenMP solver, curated data tables, 3 figures, and verbatim `check_output.txt` are archived in Materials)

### Sources used

- https://arxiv.org/abs/2109.01398 (G. Domènech, Universe 7, 398, 2021)
- https://arxiv.org/abs/1804.08577 (K. Kohri and T. Terada, Phys. Rev. D 97, 123532, 2018)
- https://arxiv.org/abs/2005.12306 (S. Pi and M. Sasaki, JCAP 09 (2020) 037)
- https://arxiv.org/abs/2103.04739 (C. Yuan and Q.-G. Huang, iScience 24, 102860, 2021)
- https://arxiv.org/abs/1905.13202 (V. Atal, J. Garriga, and A. Marcos-Caballero, JCAP 09 (2019) 073)
- https://arxiv.org/abs/2211.13932 (S. Pi and M. Sasaki, Phys. Rev. Lett. 131, 011002, 2023)
- https://arxiv.org/abs/2106.01641 (J.-Z. Zhou, X. Zhang, Q.-H. Zhu, and Z. Chang, JCAP 05 (2022) 013)
- https://arxiv.org/abs/2410.09014 (J. Álvarez Ruiz and J. Rey, JCAP 04 (2025) 026)
- https://arxiv.org/abs/2508.10812 (X.-X. Zeng, Z. Ning, R.-G. Cai, and S.-J. Wang, 2025)
- https://arxiv.org/abs/2309.14624 (V. Comeau, 2023)
- https://arxiv.org/abs/2503.00083 (A. A. Kugarajh, Class. Quant. Grav. 42, 127001, 2025)
- https://arxiv.org/abs/2512.13648 (A. J. Iovino, G. Perna, and H. Veermäe, JCAP 05 (2026) 027)
- https://arxiv.org/abs/2502.06783 (Y. L. Launay, G. I. Rigopoulos, and E. P. S. Shellard, Phys. Rev. D 112, 043518, 2025)
- https://arxiv.org/abs/2612.13329 (Z. Ning, X.-X. Zeng, R.-G. Cai, and S.-J. Wang, 2026; companion https://arxiv.org/abs/2612.13345)

### Tools used

C++17 (`g++` with OpenMP), Python 3 (`sympy`, `numpy`, `scipy`, `matplotlib`), and AI research/coding assistants.

### AI models and settings

_No response_

### Harness

_No response_

### Approximate AI working time

_No response_

### Tokens or cost

_No response_

### Contributors

Jingben Liao | Huazhong University of Science and Technology | https://orcid.org/0009-0008-2732-7720 | jingbenllq | solver

### Notes

- Exact claim scope: `partial result` — conformal-Newtonian zero-shift (`beta^i = 0`) self-gravitating relativistic radiation fluid (`p = rho/3`) with decoupled unidirectional spectral TT tensor waves, 6-identity SymPy GR verification, late-time saturation to `eta=240`, 32-run direct-bracketed USR grid (`clip_frac == 0`), step-converged antithetic `pert4`, and known-diffeomorphism 4D coordinate-transformation covariance (`gauge4`).
- Explicitly OPEN: full unconstrained 3+1D BSSN/CCZ4 NR (vector modes, shift `beta^i`, tensor-to-scalar backreaction, PBH excision for `A_zeta > 1e-2`), blind geodesic-ODE + Fermi-Walker transport extraction without prior knowledge of the coordinate map `F`, non-local/multi-field NG templates, and clipped USR tails (`1 - beta_usr * zeta_g < 0.05`).
- Verification tier: Local symbolic/numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. All hardcoded sandbox paths, machine citation placeholders, personal emails, and `__pycache__` artifacts have been excluded.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
