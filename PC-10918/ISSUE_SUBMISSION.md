# Title
[PC-10918] Solution: Subtracted crossing-symmetric 4-point dispersion relations, curved-space dS_4 EFThedron bounds, and horizon-scale contact trispectrum exclusions

# Body
### Problem

PC-10918 Dispersion relations that bound interactions in cosmological effective field theory (https://openrsi.foundation/openrsi-physics/commons/p/PC-010918/)

### Which open part does this address?

Partial result directly addressing the open 4-point contact-interaction problem in exact dS_4 for **unitary heavy-exchange UV completions** beyond prior 2-point Källén–Lehmann (`arXiv:2512.20706`, `arXiv:2612.35392`) and unsubtracted exchange-bispectrum (`arXiv:2506.19198`, `arXiv:2604.06145`) bounds: specifically, (i) a 3-step unitarity derivation of twice-subtracted `s+t+u` crossing-symmetric 4-point dispersion relations in exact dS_4 over arbitrary even-spin heavy principal-series towers (`J = 0, 2, 4, ...`, `rho_J(mu) >= 0`) eliminating unfixed `lambda_0 phi^4` contact couplings; (ii) curved-space crossing null constraints (`N_4`, `N_5`, `N_6`), exact 6x6 bulk-to-Mellin contact mixing matrices `M_6` through 12-derivative order, **numerical LP bounds and 36-angle outer polygons over the sampled dS_4 spectrum** (strictly under the principal-series gap `mu >= mu_gap`, with dual-feasibility diagnostics and explicit operator-truncation & basis-sensitivity error budgets), and quantitative connection to `arXiv:2612.35392`'s locality ceiling `N_*` and `exp(-pi Lambda/H)` floor; and (iii) sampled-spectrum numerical LP and truncation-inflated horizon-scale (`k_T != 0`) `lambda_0`-subtracted contact trispectrum exclusion islands and leading weakly boost-broken EFT of Inflation slow-roll mapping (`alpha_bb = Xbar/Lambda^4 << 1`). **Unconditional analytic proof of dual-functional positivity over un-sampled continuous `(mu, J)` in `b*H > 0.05`, full Fronsdal-gap (`M_J >= Lambda`) `c_{4,max}` optimization, non-perturbative dS_4 QFTs with unsuppressed light-field loops, strong boost breaking (`c_s << 1`), and dynamical massless graviton exchange are explicitly left OPEN.**

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-10918 at preparation time; builds beyond the settled 2-point/exchange literature in `arXiv:2506.19198`, `arXiv:2512.20706`, and `arXiv:2612.35392`).

### Result

Verified 11/11 by standalone clean-room script `verify_pc10918.py` (`EXIT=0`, `591.90 s`, verbatim stdout in `check_output.txt`, snapshot in `pc10918_results.json`):

1. **Exact dS_4 Bulk Operator-Ordering Shifts & Massive Spin-2 Propagator (Checks 1–2):** Directly verified on Poincaré dS_4 mode functions (`0` residual) that `O_{3,0}^Box = O~_{3,0} + 6 H^2 ((nabla phi)^2)^2` (massless `phi`) and `+10 H^2 ((nabla varphi)^2)^2` (conformal `varphi`), direct Poincaré in-in IBP `varphi^2 (nabla varphi)^2 = -(2/3) H^2 varphi^4` (vanishing `eta = 0` flux), and arbitrary-spin TT shift `M_{TT,J}^2 - M_J^2 = (2 + 2J - J^2) H^2`. Direct 4D Poincaré Christoffel tensor computation confirms the spin-2 intertwiner and linearized Einstein gauge invariance (`0` residual), yielding `h = -g_2/(3(M_2^2 - 2H^2)) T` (Higuchi pole), exact trace kernel `-1/(4(M_2^2+2H^2-Box)) - (M_2^2-6H^2)/(12(M_2^2-2H^2)(M_2^2-6H^2-Box))` (spurious pole at `Box = M_2^2 - 6H^2` cancels identically; recovers flat `-1/3` and Porrati massless `-1/2`), conformal traceless decoupling (`T_conf = 0`), and massless `c_{2,0}^{(J=2)}[phi] = (g_2^2/(3 M_2^2)) (1 - 2.5 H^2/M_2^2)/(1 - 4 H^4/M_2^4)` whose local `Box = 0` expansion converges iff `M_2^2 > 6 H^2` with a principal-series zero at `mu = 1/2`.
2. **Unitarity Derivation of Dispersion Relations & Exact 6x6 Bulk-to-Mellin Contact Map (Checks 3–5, 11):** Scoped explicitly to **unitary heavy-exchange UV completions** in dS_4 (tree-level heavy even-spin principal-series exchanges, Regge-bounded heavy towers obeying `|M(s_hat, t_hat)| = o(|s_hat|^2)`, and heavy-sector Källén–Lehmann loop/bubble exchanges; unsuppressed light-field loops left OPEN). Derived in 3 steps: (i) `S^4`/dS_4 Hilbert-space unitarity yields `rho_J(mu) >= 0` (1-loop bubble verified to `I_bub/I_spec = 0.999999991`); (ii) shadow-symmetric Mellin exchange kernel with positive sign verified via `J=0` Casimir Green's function (`residual = 2.257e-36`), `J=2` bulk Fierz–Pauli sign, and `mu=150` optical-theorem limit `+P_J(1+2t/M^2)/(M^2-s)` for all even `J = 0..12` (`g_2 > 0, c_2 > 0`); (iii) twice-subtracted fixed-`t_hat` Cauchy contour deformation with `3F2` Regge decay `|s*M(s)| = [0.31817, 0.32892, 0.33214] -> 1/3` at `s = (1000, 4000, 16000)`. Derived exact `N_4 = N_5 = N_6 = 0`, exact `J=0, 2` series through degree 6, and **exact 6x6 bulk-to-Mellin matrices `M_6(Delta_phi, H^2)`** (`det = 120`, `O_{n+2,0}^Box` plus `O_{6,1}^{K4}`), cancelling 100% of `J=0` shifts through `O(H^4/M^4)` (reducing `J=0` `c_4/c_2` error by 12x–38x vs `M_4^{-1}`). Exact `O(K^2)` upper-triangular `mpmath` solver across **139 `Delta_phi=2` + 56 `Delta_phi=3` states** (`mu in [15, 150], J <= 96`, `dps=24 vs 60 rel=0.00e+00`) reproduces both reviewer mixtures at `LH=15.07`: `(15,2)+(19.5,4)` gives `c_3 = (M_4: -3.42149, M_6: -3.40794)` and `(15,2)+(15,14)` gives `c_4 = (M_4: 1.50211, M_6: 1.25678)`.
3. **Sampled-Spectrum Numerical LP dS EFThedron Bounds, Truncation Error Budget & 4-Point Locality Ceiling (Checks 6–8, 11):** All bounds and 36-angle 2D outer polygons below are **numerical LP results over the sampled dS_4 spectrum** strictly under the **principal-series gap `mu >= mu_gap`** (plus an asymptotic flat-space tail restricted to `M >= max(150H, 3Lambda), b*H <= 0.05`), accompanied by dual-feasibility diagnostics (`Phi_diag >= +2.2e-06 > 0`, `dual_gap = 5.0e-06`, `lam_4 <= 0`) across: (i) the dense `J <= 96` table past horizon peaks `J_* = 20, 28, 46, 80` (`Dphi=2`) & `24, 42` (`Dphi=3`) with strict post-peak decay; (ii) continuous-`mu` Brent cutting-plane refinement on active low spins; (iii) exact analytic flat-domain audit restricted to `b*H <= 0.05` (`c_2 = -lam_4/4 >= 0`) plus exact flat large-`J` envelope `c_3^{flat}(J->inf) >= -3.39297 > -3.40812`; and (iv) finite-`b*H` curved-space spot checks (`Phi_dS(80,18) = +0.92986`, `Phi_dS(100,22) = +0.83805` at `LH=15.07`; `Phi_dS(150,10) = +0.85129` at `LH=50.02`). *An unconditional analytic proof covering un-sampled continuous `(mu, J)` in `b*H > 0.05` is explicitly left OPEN.* Sampled-spectrum `Dphi=2` bounds: `LH=15.07` Mellin `[-6.92720, +1.82749]` (`g4_max=1.73763`), Bulk `M_6` `[-3.40812, +0.99981]` (`c4_max=1.2607`, `M_4: 1.5037`, `pure: 1.5754`, `N456: -3.36033`); `20.06` Bulk `[-3.45864, +1.00027]` (`c4_max=1.1284`); `30.04` Bulk `[-3.50045, +1.00001]` (`c4_max=1.0578`); `50.02` Bulk `[-3.52385, +1.00001]` (`c4_max=1.0205`). **Fronsdal gap `M_J >= Lambda` note:** we explicitly withdraw any claim that `c_{4,max}` is unchanged under `M_J >= Lambda`; at `LH=15.07`, spins `J >= 16` open all `mu >= 0`, so positive `N_4 = 0` mixtures `(15,2)+(5,16)` and `(15,2)+(0.5,16)` give `c_4 = 1.37542` (`c_3 = -3.12952`) and `1.41144` (`c_3 = -3.13124`), widening `c_{4,max}` substantially above `1.26070` (sampled Fronsdal LP `c3_min = -3.40812, c4_max = 1.41144`). Sampled-spectrum `Dphi=3` Bulk `M_6`: `20.06` `[-3.48586, +1.00133]` (`c4_max=1.10123`), `30.04` `[-3.51266, +1.00003]` (`c4_max=1.04262`), `50.02` `[-3.52827, +1.00001]` (`c4_max=1.01508`). Explicit operator-truncation & `y^2`-basis budget (`Dphi=2`): `J=0` `c_4` error `M_4 -> M_6` is `33.15% -> 2.678%` (`15.07`), `7.95% -> 1.080%` (`20.06`), `0.90% -> 0.037%` (`30.04`), `0.10% -> 0.001%` (`50.02`); `c_3` `(M_6-M_4, y^2-shift)` is `(0.01357, 0.01349)` (`15.07`), `(0.00193, 0.00191)` (`20.06`), `(0.00015, 0.00015)` (`30.04`), `(0.00000, 0.00000)` (`50.02`); `J>=2` `c_4` `y^2`-shift is `0.3147` (`15.07`), `0.0713` (`20.06`), `0.0098` (`30.04`), `0.0009` (`50.02`). All 4 unitary UV models at `LH=30.04` lie inside both 36-angle sampled-spectrum islands, while ghost `J=2` (`viol M:+1.2657, B:+0.8991`), `N_4`-violating `J=4` (`viol M:+15.6969, B:+7.3395`), wrong-sign, and Higuchi-violating counterexamples are excluded. Exact 38-digit 4-point bootstrap ODE truncation confirms Stokes vs physical BD collider floors (`2.99e-05` at `mu=5` to `1.71e-19` at `mu=16`).
4. **Sampled-Spectrum Horizon-Scale (`k_T = 4`) Contact Trispectrum & Weakly Boost-Broken EFTI (Checks 9–10):** Exact rational templates through 10-deriv `O_{5,0}^Box` (`Delta S_3(Fold-Eq) = 1071/8` conformal, `29743/72` massless; quadrature err `0.0`). At `LH=20.06` (`mu >= mu_gap`), bisected linear-fractional numerical LP bounds (dual-feasibility checked on the sampled spectrum) + combined truncation inflation (`|c_5bar|<=10` + `dc_3=0.0022, dc_4=0.084`) give: Conformal `dT_min = 0.24038 > 0`, `R_Sq in [0.24760, 0.25832]` (`+-3.8e-05`), `R_Rh in [0.43567, 0.44372]` (`+-4.8e-05`); Massless `dT_min = 8.3824 > 0`, `R_Sq in [0.24933, 0.25234]` (`+-4.9e-06`), `R_Rh in [0.43699, 0.43925]` (`+-5.9e-06`), excluding `N_4`-violating bulk `J=4` (`R_Sq = 0.27427`) by `> 400x` total error. Slow-roll expansion (`alpha_bb << 1`) gives `c_s^{-2} - 1 = 4 alpha_bb (c_2 + c_3 H^2/Lambda^2) + O(alpha_bb^2)`, exact background cancellation (`0`), and sampled-spectrum `Delta_phi=3` bounds at `LH=30.04`: `c_3/c_2 in [-3.51266, +1.00003] Lambda^{-2}` (`trunc +-3.40e-04 -> [-3.51300, +1.00037]`; symmetric `[-3.59668, +0.99342]`; sound-speed shift `[-0.00389, +0.00111]`, `trunc +-3.77e-07`).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc10918.py passed 11/11 checks with EXIT=0 in 591.90s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/main/PC-10918 (live Issue #14819 pins the exact immutable 40-char Revision 3 commit SHA)

### AI trajectory

not exported (complete derivations, verification script, figure script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://arxiv.org/abs/2203.08121 (D. Baumann, D. Green, A. Joyce, E. Pajer, G. L. Pimentel, C. Sleight, and M. Taronna, SciPost Phys. Comm. Rep. 1, 2024)
- https://arxiv.org/abs/2512.20706 (M. H. G. Lee and S. Melville, Phys. Rev. D 114, 023504, 2026)
- https://arxiv.org/abs/2612.35392 (M. Carrillo Gonzalez, C. de Rham, S. Jazayeri, and A. J. Tolley, 2026)
- https://arxiv.org/abs/2506.19198 (C. de Rham, S. Jazayeri, and A. J. Tolley, Phys. Rev. D 112, 083531, 2025)
- https://arxiv.org/abs/2604.06145 (D. Ghosh, S. Maity, and F. Ullah, 2026)
- https://arxiv.org/abs/2306.00090 (M. Loparco, J. Penedones, K. Salehi Vaziri, and Z. Sun, 2023)
- https://arxiv.org/abs/2108.01695 (L. Di Pietro, V. Gorbenko, and S. Komatsu, JHEP 03, 023, 2022)
- https://arxiv.org/abs/1907.01143 (C. Sleight and M. Taronna, JHEP 02, 098, 2020)
- https://arxiv.org/abs/1811.00024 (N. Arkani-Hamed, D. Baumann, H. Lee, and G. L. Pimentel, JHEP 04, 105, 2020)
- https://arxiv.org/abs/0709.0293 (C. Cheung, P. Creminelli, A. L. Fitzpatrick, J. Kaplan, and L. Senatore, JHEP 03, 014, 2008)
- https://arxiv.org/abs/2011.02957 (S. Caron-Huot and V. Van Duong, JHEP 05, 280, 2021)
- https://arxiv.org/abs/2011.02400 (A. J. Tolley, Z.-Y. Wang, and S.-Y. Zhou, JHEP 05, 255, 2021)
- https://arxiv.org/abs/2012.15849 (N. Arkani-Hamed, T.-C. Huang, and Y.-t. Huang, JHEP 05, 259, 2021)
- https://arxiv.org/abs/2106.10274 (S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, JHEP 11, 164, 2021)
- https://arxiv.org/abs/2102.05683 (T. Grall and S. Melville, Phys. Rev. D 105, L121301, 2022)
- https://arxiv.org/abs/2212.08009 (S. Agui Salcedo, M. H. G. Lee, S. Melville, and E. Pajer, JHEP 06, 020, 2023)
- https://arxiv.org/abs/2310.02490 (D. Green, Y. Huang, C.-H. Shen, and D. Baumann, JHEP 04, 034, 2024)
- https://arxiv.org/abs/2508.08359 (P. Chakraborty, T. Cohen, D. Green, and Y. Huang, 2025)
- https://arxiv.org/abs/2508.15627 (P. Dey, Z. Huang, and A. Lipstein, 2025)
- https://arxiv.org/abs/2602.03841 (C. Chowdhury, S. Jazayeri, A. Lipstein, J. Marshall, J. Mei, and I. Sachs, 2026)

### Tools used

Python 3 (SymPy, mpmath, NumPy, SciPy HiGHS LP, Matplotlib) and AI research/coding assistants.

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

- Exact claim scope: partial result — exact dS_4 crossing-symmetric 4-point contact EFT dispersion relations for **unitary heavy-exchange UV completions** across even spins `J=0,2,4,...`, curved-space null constraints (`N_4, N_5, N_6`), exact 6x6 bulk-to-Mellin contact mixing matrix `M_6` through 12-derivative order, sampled-spectrum numerical LP bounds (strictly under the principal-series gap `mu >= mu_gap`, with dual-feasibility diagnostics and explicit truncation error budgets), 4-point locality ceiling `N_*` & `exp(-pi Lambda/H)` floor verification, horizon-scale (`k_T != 0`) `lambda_0`-subtracted contact trispectrum exclusion islands, and leading weakly boost-broken EFTI slow-roll mapping (`alpha_bb << 1`).
- Explicitly OPEN: unconditional analytic proof of dual-functional positivity over un-sampled continuous `(mu, J)` in `b*H > 0.05`, complete Fronsdal-gap (`M_J >= Lambda`) `c_{4,max}` & 2D island optimization (low-`mu` `J >= 16` widens `c_{4,max}` above `1.26070` at `LH=15.07`), non-perturbative dS_4 QFTs with unsuppressed light-field loops (IR cuts & secular logarithms), strong boost breaking (`c_s << 1`), dynamical massless graviton exchange, `O(H^6/Lambda^6)` 14-derivative truncation residuals, `O(H^4/Lambda^4)` 12-derivative `y^2`-operator basis dependence for spinning `J >= 2` (`O_{6,1}^{K4}` convention), and local EFT expansions beyond the non-perturbative locality ceiling `N_*` (`Lambda/H <= 10` at `k=4`).
- Verification tier: Local symbolic/arbitrary-precision checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

---

# Recheck Comment Draft (Template — live comment pins exact Revision 3 commit SHA)

Thank you for the second review. Both points have been addressed in Revision 3 (linked above at the pinned Revision 3 commit SHA in Materials above, `verify_pc10918.py` passes `11/11` with `EXIT=0` in `591.90 s`, verbatim stdout in `check_output.txt`):

1. **Fronsdal gap `M_J >= Lambda` vs principal-series gap `mu >= mu_gap` (Point 1):**
   - We reproduced your exact counterexample at `Lambda/H = 15.07` in Check 6 (`verify_pc10918.py`): the positive `N_4 = 0` bulk `M_6^{-1}` mixture of `(15, 2)` and `(5, 16)` gives `c_4 = 1.37542` (`c_3 = -3.12952`), and `(15, 2) + (0.5, 16)` gives `c_4 = 1.41144` (`c_3 = -3.13124`), because for `J >= ceil(Lambda/H + 1/2) = 16` the Fronsdal condition `mu^2 + (J - 1/2)^2 >= Lambda^2/H^2` opens all `mu >= 0`.
   - We have **withdrawn** the statement that the bounds / `c_{4,max}` are unchanged under the Fronsdal gap `M_J >= Lambda` across `ISSUE_SUBMISSION.md`, `report.md` (Section 4.1), `PC-10918/README.md`, and root `README.md`. All primary bounds and 2D islands are now explicitly restricted to the **principal-series gap `mu >= mu_gap`**, the Fronsdal column is labeled `Fronsdal c3_min (sampled)`, and full optimization of `c_{4,max}` over all low-`mu` Fronsdal-gap states is listed explicitly as **OPEN**.

2. **Sampled-spectrum numerical LP terminology (Point 2):**
   - We removed every claim of `"dual-certified"` bounds, islands, trispectrum ranges, and EFTI ranges across `report.md`, `PC-10918/README.md`, `ISSUE_SUBMISSION.md`, root `README.md`, `generate_figures_pc10918.py` (both regenerated figure titles), and `verify_pc10918.py` (output headers and docstrings).
   - Every bound, 36-angle outer polygon, horizon trispectrum interval, and EFTI range is now explicitly described as a **numerical LP result over the sampled `dS_4` spectrum** (139 `Delta_phi=2` + 56 `Delta_phi=3` states, `J <= 96`, plus a flat-space tail restricted to `M >= max(150H, 3Lambda)` and `b*H <= 0.05`) accompanied by numerical dual-feasibility diagnostics (`dual_gap = 5.0e-06`, `min Phi_diag >= +2.2e-06`, low-spin continuous-`mu` Brent scans, flat large-`J` envelope, and finite-`b*H` spot checks at `(80,18), (100,22), (150,10)`).
   - An unconditional analytic proof that `Phi_dual(mu, J) >= 0` holds everywhere across un-sampled continuous `(mu, J)` in the curved-space wedge `b*H > 0.05` is now explicitly listed as **OPEN** in the Non-Claims sections.

/recheck
