# Title
[PC-15574] Solution: Bare-model SIGW spectrum, non-planar Gaussian vanishing theorem, de Sitter UV revival, and 16/81 PBH bounds for single-burst bumpy inflation

# Body
### Problem

PC-15574 Scalar-induced gravitational-wave spectrum of bumpy inflation from a single particle-production burst (https://openrsi.foundation/openrsi-physics/commons/p/PC-015574/)

### Which open part does this address?

Whole problem (incorporating post-challenge specification #7700): self-consistent parameter tuple (g, lambda, phi_*, k_*), literal bare-model SIGW spectrum, connected 1-loop box trispectra for bilinear rescattering, and exact nonlinear compaction PBH bounds.

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-15574 at preparation time; incorporates closed challenge #7700 and builds on companion submission PC-15575).

### Result

Complete resolution separating the literal bare arXiv:2608.26920v2 burst from a radiatively controlled tachyonic-window O(N_chi) completion, verified 12/12 by verify_pc15574.py (EXIT=0, 22.14 s):

1. **Literal bare-model SIGW spectrum (alpha = 1/6 self-consistent turnaround):** Using the exact bare Barnaby rescattering template F_IR(x) = (Si(x) - sin x)^2 / x^3 (F_IR_max = 0.112027 at x = 3.3431, RD SIGW peak 0.42871 at x_GW = 3.5321, IR slope f^{2.090}) and coupled-ODE turnaround couplings (no eq:Vintf bug):
   - PTA (N_* = 36.58, phi_* = 3.191 M_Pl, lambda_turn = 14.823): P_R^resc = 9.7209e-5, Omega_{GW,0} h^2 = 1.022e-13 (Gaussian; causal linear ceiling <= 4.614e-20).
   - LISA (N_* = 23.27, phi_* = 2.968 M_Pl, lambda_turn = 12.358): P_R^resc = 5.6505e-5, Omega_{GW,0} h^2 = 2.211e-14 (Gaussian; causal linear ceiling <= 4.912e-21).
   Both bands are unobservable and non-perturbative (see PC-15575).
2. **Radiatively controlled tachyonic-window O(N_chi) completion (LISA-band Delta_{R,SR} = 2.0e-5, lambda = 5e-7, M_tach = 5.60, half-width tau_w = 0.9952, full width 1.9904):** Exact de Sitter mode integration yields an exponential UV tail |beta_p|^2 ~ exp(-1.904 p) (R^2 = 0.99355 vs Gaussian R^2 = 0.95215). Exact 3D momentum convolution places the curvature peak at x_pk^R = 1.6242 (geom_ratio = 0.0974, IR slope k^{2.974}). The calibrated Kohri-Terada RD baseline (flat limit 0.81462 vs 0.8222) peaks at Omega_GW^(G)/P_R^2 = 0.45322 at x_GW = 1.7190 (IR slope f^{1.868}).
3. **Exact 105-pairing Wick enumeration & resonance-split planar box:** Enumerating all 7!! = 105 pairings of 4 normal-ordered bilinear vertices yields 60 valid contractions = 4 k=0 + 8 N_chi^2 Gaussian + 32 N_chi planar (4/N_chi) + 16 N_chi non-planar (2/N_chi), ZERO connected tadpoles. Resonance-split elliptic (t, s) quadrature agrees with KT to <= 0.001% across all 12 points in [0.20, 9.00], showing a strong IR shoulder lift c_box^pl(0.20, 0.40, 0.70) = +0.6669, +0.7466, +0.7574 (/N_chi) vs peak +0.0653/N_chi (x = 1.75).
4. **Exact non-planar vanishing theorem & clean paired-rotation MC:** Algebraically, sum_r |a_r - abar|^2 cancels q_1.q_3 identically and is invariant under phi_3 -> phi_3 + pi/2 while spin-2 flips sign, forcing the Minkowski Gaussian non-planar box to vanish identically. With exact 2/N_chi weight and normalized spin-2 factor, paired-rotation MC confirms Minkowski machine zero (+1.75e-17 +/- 1.08e-17 at x = 3.60) and de Sitter positive UV revivals: +8.561e-4 +/- 5.74e-5 (+14.91 sigma, +0.0525/N_chi) at x = 3.60 and +4.114e-5 +/- 3.61e-6 (+11.39 sigma, +0.1024/N_chi) at x = 4.80.
5. **Exact 16/81 nonlinear compaction PBH bounds (alpha_C = 0.81849 at r_m k_* = 1.4834, C_c in [0.40, 0.59]):** PTA no-go: Omega_{GW,0} h^2 <= 1.096e-11 (N_chi = 1) to 1.714e-10 (N_chi = 8) at f_PBH = 1 (>= 58x below NANOGrav ~1e-8). LISA asteroid-mass window (f_* = 3.0 mHz, M_H = 1.167e-12 M_sun): Omega_{GW,0} h^2 = 7.316e-13 (N_chi = 1, 4-yr SNR 21.8), 2.246e-12 (N_chi = 2, SNR 61.9), 6.434e-12 (N_chi = 4, SNR 170.3), 1.661e-11 (N_chi = 8, SNR 430.6) incl. Galactic WD confusion noise (Robson et al. 2019; Type-II fraction <= 8.30e-14; remains SNR 6.4-125.7 even at C_c = 0.40).

### Claim

literal bare-model RD SIGW spectrum (PTA & LISA), exact Wick combinatorics, resonance-split planar box trispectrum, exact Minkowski Gaussian non-planar vanishing theorem with de Sitter UV revival, and 16/81 nonlinear compaction PBH/SNR bounds (no 3+1D nonlinear lattice simulation of bare strongly coupled burst)

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc15574.py passed 12/12 checks with EXIT=0 in 22.14s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/273d107c415241735af671b3e03382cfaa93439c/PC-15574 (pinned commit `273d107c415241735af671b3e03382cfaa93439c`)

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

- Defensive scope & non-claims: Literal bare-model RD SIGW spectrum is evaluated analytically/numerically without a 3+1D nonlinear lattice simulation of the strongly coupled burst. Non-Gaussian box trispectrum and PBH/SNR analyses apply to the radiatively controlled tachyonic-window O(N_chi) completion. PBH bounds use spherical threshold compaction + chi^2_{N_chi} Gamma survival tail rather than full 3D numerical-relativity peak theory.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
