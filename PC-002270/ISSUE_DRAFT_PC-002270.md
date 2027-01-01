# Title
[PC-002270] Solution: 3rd+4th-order Richardson decomposition, antithetic 3D conformal-Newtonian relativistic simulations, and converged factorized USR accuracy boundaries for horizon-reentry SIGWs

# Body
### Problem

PC-002270 Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra (https://openrsi.foundation/openrsi-physics/commons/p/PC-002270/)

### Which open part does this address?

Partial result building on accepted partial submission `#9159` (`PCR-9159`, Grade C) and resolving every critique raised in reviewer comments `8106489340` and `8110963480` within an explicitly scoped **conformal-Newtonian zero-shift (`beta^i = 0`) self-gravitating relativistic radiation fluid (`p = rho/3`) with decoupled unidirectional spectral TT tensor waves** and an embedded covariant Magnetic Weyl + null-dispersion radiative extractor: (i) exact 6-identity SymPy GR symbolic certification and direct verification of **both** collinear resonance branches `|u +/- v| = 1`; (ii) explicit multi-epoch 3rd+4th-order Richardson decomposition (`R_23, R_33, R_24`) demonstrating that growing negative `R_24` overwhelms positive `R_33` between `k_* eta = 20` and `80-120` (reconciling `#9159`'s unconverged early-time positive sign with full-GR NR peak suppression); (iii) exact antithetic parity pairing (`+/- zeta_g` before the USR map) canceling single-realization finite-box sample-skewness bias up to `+/- 6.751%`, paired with resolution (`32^3 -> 64^3`), timestep, shock-viscosity, and covariant Magnetic Weyl convergence audits; and (iv) factorized dynamical USR horizon-reentry simulations (passing the identical mapped `zeta(x)` to both linear and nonlinear evolutions, with `clip_frac == 0` verified across all 17 `N=48^3` runs) yielding converged `1% / 5% / 10%` linear-theory accuracy boundaries at `k_* eta = 120`. **Full unconstrained 3+1D BSSN/CCZ4 numerical relativity (including vector metric modes `B_i, S_i`, shift vector `beta^i`, tensor-to-scalar backreaction, and strong-field PBH collapse excision at `A_zeta > 1e-2`) and clipped USR tails (`1 - beta_usr * zeta_g < 0.05`) are explicitly left OPEN.**

### Earlier submissions this builds on

Builds on and directly resolves the withdrawn claims and review critiques of accepted partial submission `#9159` (`PCR-9159`, Grade C, commit `4815438e`, reviewer comments `8106489340` and `8110963480`): unfactored primordial log-map conflation, `<|h^(3)|^2>`-only wrong positive sign, unconverged `k_* eta_f = 20` evaluation, and missing antiparallel `|u - v| = 1` collinear resonance branch.

### Result

Verified by portable local replay `bash verify.sh` (`EXIT=0`, verbatim stdout in `check_output.txt`, curated metrics in `data/pc2270_master_metrics.json`, SHA-256 manifest in `submission/manifest.json`):

1. **Exact Symbolic GR Certification & Both Collinear Resonance Branches `|u +/- v| = 1` (`Module 0`):**
   - All 6 SymPy symbolic residuals (`ham_constraint_resid`, `mom_constraint_resid`, `G12_nonlinear_resid`, `tensor_wave_op_resid`, `rad_energy_cons_resid`, `rad_momentum_cons_resid`) reduce identically to `0`.
   - Direct ODE integration confirms secular `p*eta`-envelope resonance of identical magnitude on **both** parallel (`u+v=1`: `(0.5,0.5)` ratio `0.2400`, `(0.8,0.2)` ratio `0.2326` to `9 sqrt(3)`) and antiparallel (`|u-v|=1`: `(1.5,0.5)` ratio `0.2416`, `(2.0,1.0)` ratio `0.2442`) collinear branches—`~12x` above non-collinear controls (`0.0210, 0.0183`).

2. **Explicit 3rd+4th-Order Richardson Decomposition (`--mode pert4`) & Mechanism of Peak Suppression / Late-Time Sign Flip:**
   - Gaussian flagship (`N=48^3, A_zeta = 3e-3, sigma_k = 0.30, beta_USR = 0`): at early time `k_* eta = 20`, positive `R_33 = +6.305%` exceeds `R_24 = -4.970%` (`R_net^(4) = +1.334%`, explaining `#9159`'s unconverged `eta_f = 20` positive shift). By `k_* eta = 80`, negative `R_24 = -12.603%` overcomes `R_33 = +7.761%`, driving net peak suppression `R_net^(4) = -4.842%`; in the UV tail (`k/k_* in [1.90, 2.70]`), `R_33 = +137.42%` dominates `R_24 = -23.58%` to yield net UV hardening (`+113.84%`).
   - Factorized dynamical USR cross-term (`A_zeta = 3e-3, beta_USR = +2, N=32^3, eta=120`): passing identical non-Gaussian `zeta(x)` to linear and nonlinear runs yields dynamical `R_23 = -8.393%` compounding with `R_net^(4) = -6.513%` (`R_33=+8.951%, R_24=-15.464%`) to give `-14.905%`, matching full nonlinear antithetic `N=48^3` `dPk = -13.991%` (flipping to `+4.113%` at `beta_USR = -2` and `-24.012%` at `beta_USR = +4`).

3. **Antithetic Variance Cancellation, Embedded Covariant Magnetic Weyl Cross-Check, & Convergence Audit:**
   - Antithetic pairing (`--mode anti`) cancels single-realization finite-box sample-skewness bias up to `+/- 6.751%` (`RMS = 4.389%`) identically, locking a 5-seed ensemble (`n=5` pairs = 10 3D NL runs at `N=48^3, A_zeta=5e-3, eta=120`) to `dPk = -6.925% +/- 0.972%` (`SEM +/- 0.435%`), `dTot = -1.868% +/- 0.586%`, and `dUV = +100.14% +/- 8.81%`.
   - Using wavevector-coordinate-invariant SplitMix64 seeding, identical-IC refinement `N=48^3 -> 64^3` (`eta=80`) agrees to `0.225 pp` (`-5.478%` vs `-5.703%`), half-timestep agrees to `0.072 pp`, shock viscosity (`c_av = 0.0, 0.25, 0.50` at `eta=120`) shifts peak suppression by `<= 0.253 pp` relative to the `c_av = 0.25` reference (`-7.167%`, `-7.420%`, `-7.608%`; `0.441 pp` across `0.0 -> 0.50`), weak-field `A_zeta = 1e-5` yields `dPk = -0.0565%` (`ham = 3.97e-6`), and embedded covariant Magnetic Weyl agrees with TT to `<= 0.184 pp` across all 17 runs (`<= 0.116 pp` for all `A_zeta >= 3e-3`; `<= 0.074 pp` for `sigma_k = 0.30, beta_USR >= 0`).

4. **Physically Exact Padé Surrogate & Converged `1% / 5% / 10%` Accuracy Boundaries (`k_* eta = 120`, `clip_frac == 0`):**
   - Fitting all 17 converged `N=48^3` antithetic runs (`clip_frac == 0` identically) with `dPk(%) = -8.3074*(sig/0.30)^(-0.3585)*x/(1 + 2.3921*x^0.4852) - 1.7360*beta*x/(1 + 0.0421*x)` (`x = A_zeta/1e-3`, `RMSE = 0.440 pp`, `max_abs_resid = 0.820 pp`) yields peak-band (`k/k_* in [0.90, 1.40]`) breakdown thresholds `A_zeta` (`1% / 5% / 10%`):
     - Gaussian (`sig=0.30, beta=0`): `3.26e-4 / 2.46e-3 / 9.63e-3` (all directly interpolated; total band `1.54e-3 / 4.22e-2 / 3.61e-1`).
     - Gaussian Narrow (`sig=0.15, beta=0`): `1.96e-4 / 2.07e-3 / 6.51e-3` (Padé; total band `1.96e-3 / 2.02e-2 / 6.15e-2`).
     - Gaussian Broad (`sig=0.60, beta=0`): `3.87e-4 / 5.39e-3 / 1.55e-2` (`5%` interp., rest Padé; total band `1.10e-2 / >1 / >1`).
     - USR Moderate (`sig=0.30, beta=+2`): `1.27e-4 / 8.41e-4 / 2.00e-3` (`10%` interp., rest Padé; total band `2.92e-4 / 1.50e-3 / 3.18e-3`).
     - USR Strong (`sig=0.30, beta=+4`): `8.52e-5 / 5.08e-4 / 1.17e-3` (`10%` interp., rest Padé; total band `1.59e-4 / 7.93e-4 / 1.56e-3`).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of bash verify.sh verified 6/6 SymPy GR residuals == 0, both collinear branches |u +/- v| = 1, compiled C++17+OpenMP solver, passed live N=24^3 anti & pert4 checks, and asserted all 17 curated runs (clip_frac == 0) with EXIT=0 (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-002270 (replace `<COMMIT_SHA>` with the immutable 40-char commit SHA immediately after human-approved `git commit && git push`; SHA-256 checksums of all canonical artifacts are recorded in `PC-002270/submission/manifest.json`)

### AI trajectory

not exported (complete derivations, SymPy certification script, C++17+OpenMP solver, curated data tables, figures, and verbatim `check_output.txt` are archived in Materials)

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

C++17 (`g++` with OpenMP), Python 3 (`sympy`, `numpy`, `scipy`, `pandas`, `matplotlib`), and AI research/coding assistants.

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

- Exact claim scope: `partial result` — conformal-Newtonian zero-shift (`beta^i = 0`) self-gravitating relativistic radiation fluid (`p = rho/3`) with **decoupled unidirectional** spectral TT tensor evolution and embedded covariant Magnetic Weyl + null-dispersion radiative extractor, paired with 6-identity SymPy GR verification, exact antithetic parity pairing, and 3rd+4th-order Richardson decomposition.
- Explicitly OPEN: full unconstrained 3+1D BSSN/CCZ4 numerical relativity (vector metric modes `B_i, S_i`, shift vector `beta^i`, tensor-to-scalar backreaction, and strong-field PBH collapse excision/punctures for `A_zeta > 1e-2`, where `A06_amp_A1.5e-2` reaches `v_max=0.990, delta_max=8.339, ham_resid_rel=0.135`), non-local / multi-field non-Gaussian templates, and USR regimes violating `1 - beta_usr * zeta_g >= 0.05` (where the `arg < 0.05` clipping guard in `scripts/pc2270_reentry_3d_sim.cpp` activates; `clip_frac == 0` identically across all 17 curated `N=48^3` runs).
- Verification tier: Local symbolic/numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. All hardcoded local paths, machine citation placeholders, personal emails, and `__pycache__` artifacts have been excluded.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
