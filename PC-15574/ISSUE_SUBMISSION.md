# Title
[PC-15574] Solution: Bare-model SIGW spectrum, non-planar Gaussian vanishing theorem, de Sitter UV revival, and 16/81 PBH bounds for single-burst bumpy inflation

# Body
### Problem

PC-15574 Scalar-induced gravitational-wave spectrum of bumpy inflation from a single particle-production burst (https://openrsi.foundation/openrsi-physics/commons/p/PC-015574/)

### Which open part does this address?

Partial result (Revision 2 addressing `Schuture`'s 2 review points on `#11518`): Gaussian-template RD SIGW estimate for the bare burst (non-Gaussian/nonlinear bare evolution left open) plus a non-Gaussian 1-loop box trispectrum and realized PBH-safe LISA study of a different, localized tachyonic-window `O(N_chi)` model.

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-15574 at preparation time; incorporates closed challenge `#7700` and references unreviewed companion submission `PC-15575`, issue `#11510`).

### Result

Revision 2 addressing both review points on `#11518`, verified 10/10 by `verify_pc15574.py` (`EXIT=0`, 52.37 s):

1. **Bare `arXiv:2608.26920v2` burst — Gaussian-template estimate (Point 1):** Using the bare Barnaby rescattering template `F_IR(x) = (Si(x) - sin x)^2 / x^3` (`F_IR_max = 0.112027` at `x = 3.3431`, RD SIGW peak `0.42871` at `x_GW = 3.5321`, IR slope `f^2.090`) at self-consistent `alpha = 1/6` turnaround couplings:
   - PTA (`N_* = 36.58`, `phi_* = 3.191`, `lambda_turn = 14.823`, `kappa_H = 140.0`): `P_R^resc = 9.7209e-5`, Gaussian-template `Omega_{GW,0} h^2 = 1.022e-13`.
   - LISA (`N_* = 23.27`, `phi_* = 2.968`, `lambda_turn = 12.358`, `kappa_H = 167.4`): `P_R^resc = 5.6505e-5`, Gaussian-template `Omega_{GW,0} h^2 = 2.211e-14`.
   The previously asserted "at most ~2x" bare box multiplier is **dropped** (uncomputed); full non-Gaussian/nonlinear bare evolution remains open. The low bare linear ceiling (`<= 4.614e-20` PTA, `<= 4.912e-21` LISA) is explicitly **conditional on unreviewed companion `#11510`**.
2. **Non-Gaussian 1-loop box trispectrum of the tachyonic-window `O(N_chi)` model (PBH-safe `M_tach = 5.491`):** At `lambda = 5e-7`, `Delta_{R,SR} = 2.0e-5`, `M_tach = 5.491` (`tau_w = 0.9758`, full `1.9517`), exact de Sitter mode evolution gives an exponential UV tail `|beta_p|^2 ~ exp(-1.879 p)` (`R^2 = 0.99297` vs Gaussian `0.95057`), 3D scalar peak `x_pk^R = 1.6242` (`geom = 0.1005`, IR `k^2.975`), and KT baseline `0.45429` at `x_GW = 1.8765` (flat limit `0.81462` vs `0.8222`). Exact 105-pairing Wick enumeration confirms `60` valid contractions = `4 k=0 + 8 N_chi^2 Gauss + 32 N_chi planar (4/N_chi) + 16 N_chi non-planar (2/N_chi)` with zero connected tadpoles. Resonance-split `(t, s)` quadrature agrees with KT to `<= 0.001%` across all 12 points in `[0.20, 9.00]`, giving `c_box^pl(0.20, 0.40, 0.70, 1.75, 3.60) = +0.6577, +0.7358, +0.7516, +0.0653, +0.1209 (/N_chi)`. Algebraically, the Minkowski Gaussian non-planar box vanishes identically; clean paired-rotation MC (`2/N_chi` weight, normalized spin-2 factor) confirms Minkowski machine zero (`+1.64e-17 +/- 1.02e-17`) and dS UV revivals `+9.215e-4 +/- 6.22e-5` (`+14.81 sigma`, `+0.0511/N_chi`) at `x = 3.60` and `+4.599e-5 +/- 3.95e-6` (`+11.65 sigma`, `+0.1008/N_chi`) at `x = 4.80`.
3. **Explicitly realized PBH-safe LISA benchmarks vs. upper limits (Point 2):** Each realized benchmark below (`lambda = 5e-7`, `f_* = 3.0 mHz`, `C_c = 0.50`) computes `Omega_{GW,0} h^2` and 4-yr LISA SNR (Robson et al. 2019, `T_eff = 3 yr`) directly from its **own model-computed 3D curvature amplitude** (NOT from the `f_PBH = 1` bound):
   - `N_chi = 1, M_tach = 5.491`: `PR_model = 3.0386e-4`, `f_PBH = 0.901`, `Omega_pk = 7.234e-13`, `SNR = 21.3` (`22.9` no WD), `T2 = 6.74e-14`.
   - `N_chi = 2, M_tach = 5.481`: `PR_model = 5.4288e-4`, `f_PBH = 0.958`, `Omega_pk = 2.240e-12`, `SNR = 60.9` (`64.7` no WD), `T2 = 1.77e-14`.
   - `N_chi = 4, M_tach = 5.466`: `PR_model = 9.1743e-4`, `f_PBH = 0.820`, `Omega_pk = 6.303e-12`, `SNR = 164.1` (`172.9` no WD), `T2 = 1.81e-15`.
   - `N_chi = 8, M_tach = 5.447`: `PR_model = 1.4816e-3`, `f_PBH = 0.830`, `Omega_pk = 1.632e-11`, `SNR = 415.1` (`435.5` no WD), `T2 = 1.32e-16`.
   - Conservative `C_c = 0.40` realized check (`N_chi = 4, M_tach = 5.410`): `PR_model = 4.847e-4`, `f_PBH = 0.566`, `Omega_pk = 1.758e-12`, `SNR = 45.9`.
   The old withdrawn `N_chi = 1, M_tach = 5.600` point yields `PR_3D = 1.106e-3` and `f_PBH = 1.83e6` (severely overproduces PBHs; withdrawn). General `f_PBH = 1` curves (`alpha_C = 0.81866` at `r_m k_* = 1.4381`; PTA no-go `<= 1.098e-11` to `1.718e-10` for `N_chi <= 8`; Gaussian LISA `9.1694e-3`) are separated and labeled as **upper limits not realized by a single fixed benchmark**.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc15574.py (Revision 2) passed 10/10 checks with EXIT=0 in 52.37s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/02367d9ffed240468a43a22d2daaebd6d0021b91/PC-15574 (pinned commit `02367d9ffed240468a43a22d2daaebd6d0021b91`)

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

- Exact claim scope: partial result — Gaussian-template RD SIGW estimate for the bare burst (no uncomputed box multiplier; linear ceiling conditional on unreviewed companion `#11510`), plus a non-Gaussian 1-loop box & realized PBH-safe LISA study of a different, localized tachyonic-window `O(N_chi)` model. General `f_PBH = 1` curves are explicitly separated as upper limits.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
