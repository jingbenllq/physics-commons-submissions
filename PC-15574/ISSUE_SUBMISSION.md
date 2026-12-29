# Title
[PC-15574] Solution: Bare-model SIGW spectrum, non-planar Gaussian vanishing theorem, de Sitter UV revival, and 16/81 PBH bounds for single-burst bumpy inflation

# Body
### Problem

PC-15574 Scalar-induced gravitational-wave spectrum of bumpy inflation from a single particle-production burst (https://openrsi.foundation/openrsi-physics/commons/p/PC-015574/)

### Which open part does this address?

Partial result (Revision 3 addressing `Schuture`'s 3-point Revision-2 review on `#11518`): Gaussian-template RD SIGW estimate for the bare burst at turnaround `lambda ~ 12-15` (non-Gaussian/nonlinear bare evolution left open; paper's `O(0.1)` linear enhancement excluded only via unreviewed companion `#11510`) plus a direct phase-preserving mode-function 1-loop curvature, 1-loop box trispectrum, and retuned PBH-safe LISA study of a different, localized tachyonic-window `O(N_chi)` model.

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-15574 at preparation time; incorporates closed challenge `#7700` and references unreviewed companion submission `PC-15575`, issue `#11510`).

### Result

Revision 3 addressing all 3 Revision-2 review points on `#11518`, verified 10/10 by `verify_pc15574.py` (`EXIT=0`, 81.01 s):

1. **Bare `arXiv:2608.26920v2` burst — Gaussian-template estimate (Point 3):** Explicitly evaluated at UV-converged **turnaround `lambda ~ 12-15`** (`14.919` PTA, `12.411` LISA, identical to `PC-15575` Rev 3) — **not** at `arXiv:2608.26920v2`'s `lambda = 612` and `g = 5e-3`. The paper's linear curvature enhancement (peak of order `0.1`) is **not** included here and is dismissed **only** on the basis of the unreviewed companion submission `#11510`. Using the bare Barnaby template `F_IR(x) = (Si(x) - sin x)^2 / x^3` (`F_IR_max = 0.112027` at `x = 3.3462`, RD SIGW peak `0.42870` at `x_GW = 3.5321`, IR slope `f^2.090`):
   - PTA (`N_* = 36.58`, `phi_* = 3.191`, `lambda_turn = 14.919`, `kappa_H = 140.2`): `P_R^resc = 9.8317e-5`, Gaussian-template `Omega_{GW,0} h^2 = 1.046e-13`, linear ceiling `<= 4.614e-20` (cond. `#11510`).
   - LISA (`N_* = 23.27`, `phi_* = 2.968`, `lambda_turn = 12.411`, `kappa_H = 167.6`): `P_R^resc = 5.6934e-5`, Gaussian-template `Omega_{GW,0} h^2 = 2.245e-14`, linear ceiling `<= 4.912e-21` (cond. `#11510`).
   Full non-Gaussian/nonlinear bare-burst evolution remains open.
2. **Direct phase-preserving mode-function 1-loop amplitude & full-band 1-loop box trispectrum of the tachyonic-window `O(N_chi)` model (Points 1–2):** Computed directly from the de Sitter mode functions `chi_p(t) = e^{-3t/2} V_p(t)` (keeping phases; no Barnaby `F_IR` or static `|beta_p|^2` toy kernel) via `R_k = -lambda * int dt G_k(t) t int d^3p/(2pi)^3 :chi_p chi_{k-p}:` with `G_k(t) = (sin x - x cos x)/x^3`, `x = k e^{-t}`:
   - **Withdrawn Revision-2 point (`M_tach = 5.491, N_chi = 1`)**: Exact mode-function 1-loop yields `PR_pk = 6.081e-6` (not `3.04e-4`), `f_PBH = 2.41e-79`, and LISA SNR `= 0.0089` (`~0.01`, not `21.3`), confirming the reviewer's independent calculation.
   - **Retuned primary benchmark (`M_tach = 5.842, lambda = 5e-7, N_chi = 1`)**: `tau_w = 1.0382`, full `2.0764`, `PR_pk(table) = 2.91911e-4` vs direct uninterpolated `2.91669e-4` (`0.083%` diff), cutoff sensitivity (`t_lo=0, t_end=5.0, p_cut=12.0`) `0.0012%`, `max|I_pp - I_mp|/max|I_pp| = 6.947e-5`, `W_err = 8.59e-6`, exponential UV tail `|beta_p|^2 ~ exp(-1.928 p)` (`R^2 = 0.99287` vs Gaussian `0.95034`), scalar peak `x_pk^R = 1.8062` (IR `k^2.977`), and calibrated KT RD baseline `0.46202` at `x_GW = 2.0483` (flat limit `0.81462` vs `0.8222`).
   - **Exact mode-function 1-loop box trispectra (`M_tach = 5.842`)**: 105-pairing Wick enumeration gives `60` valid contractions = `4 k=0 + 8 N_chi^2 Gauss + 32 N_chi planar (4/N_chi) + 16 N_chi non-planar (2/N_chi)`. Resonance-split `(t, s)` planar box derived directly from complex `I_{++}(Q_1)*I_{-+}(Q_2)` matches KT to `<= 0.0001%` across all 11 points in `[0.20, 7.50]`, giving `c_box^pl(0.20, 0.40, 0.70, 1.85, 4.00, 5.50) = +0.9989, +1.1011, +1.1382, +0.1015, +0.1235, +0.1428 (/N_chi)`. Exact operator-ordered full-band non-planar MC (`I_{++} I_{++} I_{--} I_{--}`) confirms Minkowski Gaussian machine zero (`+1.08e-26 +/- 1.08e-26`) and strictly positive de Sitter contributions across the entire band: `c_box^np(0.40, 0.70, 1.00, 1.50, 1.85, 3.00, 4.00, 5.50) = +0.0738, +0.0739, +0.0503, +0.0145, +0.0135, +0.0304, +0.0537, +0.1138 (/N_chi)` (`+14.5` to `+58.8 sigma`).
3. **Retuned realized PBH-safe LISA benchmarks (verified under both linear & full coupled backreaction) vs. recomputed general upper limits (Point 2):** Each realized benchmark below (`lambda = 5e-7`, `f_* = 3.0 mHz`, `C_c = 0.50`) uses its own exact mode-function 1-loop amplitude, **both** planar and non-planar exact mode-function box factors (`1 + (c_box^pl + c_box^np)/N_chi`, Robson et al. 2019, `T_eff = 3 yr`), and an explicit self-consistent coupled background + mode + exact adjoint `G_k^eff(Delta m_phi^2)` cross-check confirming `f_PBH < 1` under both treatments:
   - `N_chi = 1, M_tach = 5.842`: `g_min^cpl = 0.9829`, `PR_lin = 2.9191e-4` (`f_lin = 0.646`), `PR_cpl = 2.9350e-4` (`f_cpl = 0.702`), `Omega_pk = 7.090e-13`, `SNR = 21.6` (`23.7` no WD), `T2 = 3.14e-14`.
   - `N_chi = 2, M_tach = 5.831`: `g_min^cpl = 0.9678`, `PR_lin = 5.1512e-4` (`f_lin = 0.552`), `PR_cpl = 5.2034e-4` (`f_cpl = 0.649`), `Omega_pk = 2.098e-12`, `SNR = 56.4` (`60.5` no WD), `T2 = 5.28e-15`.
   - `N_chi = 4, M_tach = 5.816`: `g_min^cpl = 0.9404`, `PR_lin = 8.6888e-4` (`f_lin = 0.439`), `PR_cpl = 8.8514e-4` (`f_cpl = 0.602`), `Omega_pk = 5.815e-12`, `SNR = 145.1` (`153.9` no WD), `T2 = 4.58e-16`.
   - `N_chi = 8, M_tach = 5.795`: `g_min^cpl = 0.8931`, `PR_lin = 1.3701e-3` (`f_lin = 0.273`), `PR_cpl = 1.4164e-3` (`f_cpl = 0.501`), `Omega_pk = 1.427e-11`, `SNR = 341.9` (`360.1` no WD), `T2 = 1.18e-17`.
   - Conservative `C_c = 0.40` realized check (`N_chi = 4, M_tach = 5.761`): `g_min^cpl = 0.9565`, `PR_lin = 4.671e-4` (`f_lin = 0.402`), `PR_cpl = 4.734e-4` (`f_cpl = 0.505`), `Omega_pk = 1.682e-12`, `SNR = 41.6`.
   Recomputed general `f_PBH = 1` upper-limit tables (`alpha_C = 0.82806` at `r_m k_* = 1.3104`, full `c_box^tot(pk) = +0.1092/N_chi`; PTA no-go `1.136e-11` to `1.717e-10` for `N_chi <= 8`; Gaussian LISA `9.0334e-3`) are cleanly separated as **upper limits not realized by a single fixed benchmark**.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc15574.py (Revision 3) passed 10/10 checks with EXIT=0 in 81.01s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/d927e9b29fdad9ffe4e4f5aa2f2983676cafee60/PC-15574 (pinned commit `d927e9b29fdad9ffe4e4f5aa2f2983676cafee60`)

### AI trajectory

not exported (complete derivations, verification script, figure script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://arxiv.org/abs/2608.26920v2 (K. D. Lozanov, X. Pritchard, and M. Sasaki, 2026)
- https://arxiv.org/abs/0902.0615 (N. Barnaby, Z. Huang, L. Kofman, and D. Pogosyan, Phys. Rev. D 80, 043501, 2009)
- https://arxiv.org/abs/2109.01398 (G. Domenech, Universe 7, 398, 2021)
- https://arxiv.org/abs/2105.01659 (P. Adshead, K. D. Lozanov, and Z. J. Weiner, JCAP 10 (2021) 080)
- https://arxiv.org/abs/2207.14267 (S. Garcia-Saenz, L. Pinol, S. Renaux-Petel, and D. Werth, JCAP 03 (2023) 057)
- https://arxiv.org/abs/2011.03014 (I. Musco, V. De Luca, G. Franciolini, and A. Riotto, Phys. Rev. D 103, 063538, 2021)
- https://arxiv.org/abs/2211.01728 (G. Ferrante, G. Franciolini, A. J. Iovino, and A. Urbano, Phys. Rev. D 107, 043520, 2023)
- https://arxiv.org/abs/2310.16482 (A. Escriva and C.-M. Yoo, JCAP 04 (2024) 048)
- https://arxiv.org/abs/2306.17149 (G. Franciolini, A. J. Iovino, V. Vaskonen, and H. Veermae, Phys. Rev. Lett. 131, 201401, 2023)
- https://arxiv.org/abs/2306.16219 (A. Afzal et al. [NANOGrav Collaboration], ApJL 951, L11, 2023)
- https://arxiv.org/abs/1803.01944 (T. Robson, N. J. Cornish, and C. Liu, Class. Quant. Grav. 36, 105011, 2019)
- https://arxiv.org/abs/1908.00546 (T. L. Smith and R. Caldwell, Phys. Rev. D 100, 104055, 2019)
- https://arxiv.org/abs/2501.11320 (J. E. Gammal et al. [LISA Cosmology Working Group], 2025)

### Tools used

Python 3 (numpy, scipy, matplotlib) and AI research/coding assistants.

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

- Exact claim scope: partial result — bare Gaussian-template RD SIGW estimate evaluated at UV-converged turnaround `lambda ~ 12-15` (NOT `arXiv:2608.26920v2`'s `lambda = 612, g = 5e-3`; paper's `O(0.1)` linear enhancement excluded only via unreviewed companion `#11510`), plus a direct phase-preserving mode-function 1-loop amplitude, full-band planar + non-planar 1-loop box trispectrum, and retuned PBH-safe LISA study (`M_tach = 5.795-5.842`, verified PBH-safe under both linear & self-consistent coupled backreaction) of a different, localized tachyonic-window `O(N_chi)` model. General `f_PBH = 1` curves are explicitly separated as upper limits.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
