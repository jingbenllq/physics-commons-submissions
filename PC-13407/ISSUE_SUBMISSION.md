# Title
[PC-13407] Solution: Double-soft dilaton theorem at an unstable scalar pole

# Body
### Problem

PC-13407 Double-soft dilaton theorem at an unstable scalar pole (https://openrsi.foundation/openrsi-physics/commons/p/PC-013407/)

### Which open part does this address?

Whole problem (both questions: rigorous Sheet-II pole-residue formulation including continuation path, anomalous threshold, and limit ordering; and whether consistency requires Delta_O = d - 2; including the d = 4 linear sigma model entry point).

### Earlier submissions this builds on

None (0 issues of any kind on PC-13407 at preparation time).

### Result

Revision 2 resolution of both questions (addressing review comments on #10334). (1) Rigorous Sheet-II pole-residue formulation: The single-soft dilatation Ward identity D_O^I(0) = -Delta_O <O> relates to the complex Sheet-II pole product F_D^2 s_D via the exact dispersion sum rule -Delta_O <O> = Re(F_D^2 s_D) + Delta_{cut} with Im(F_D^2 s_D) != 0 at any finite width Gamma_D > 0. By the Identity Theorem, the off-shell 3-point Ward identity continues across the elastic two-pion cut onto Sheet II to give G_{3,M}^{II,II}(0; s, s) = -2 F_D^2 s_D^3 / (s - s_D)^2 + F_D^2 s_D^2 (d - 2 - 2 Delta_O) / (s - s_D) + reg., fixing Theta_D^{II}(0) = 2 s_D at arbitrary finite width Gamma_D > 0. Order A (q -> 0 first) and Order B (s_1, s_2 -> s_D symmetrically on Sheet (I, II, II) first) commute inside |t| < min(4 m_pi^2, |t_{anom}(s_D)|) with t_{anom}(s_D) = 4 s_D - s_D^2 / m_pi^2, whereas mismatched Sheet (I, II, I) diverges as 1/sqrt(-t). (2) Refutation of Delta_O = d - 2: Consistency does NOT require Delta_O = d - 2 either for a stable dilaton (computing the exact off-shell non-pole remainder -q.R_{rem}/F_D = [2 m_D^4 - (d-2) m_D^2 (q^2 - p.q)] / (q^2 - 2 p.q) directly from the dilatation Ward identity in tree-level DET for arbitrary q^2, without citing massless-scalar soft theorems, and exposing the omitted -x.partial h(x) term in Schwartz-space IBP) or for an unstable Sheet-II pole (Theta_D^{II}(0) = 2 s_D holds identically for all Delta_O in (0, d)). Confirmed non-perturbatively in the revised anomaly-free d = 3 two-sector large-N O(N)_chi x O(N)_pi BMB flat-direction model (exact global-minimum flat direction y = eps x and exact M_D = 0 at g_p = delta = 0; tiny scale-invariant detuning delta = 0.005 plus single weak explicit scale-breaking operator -g_p (-rho_chi)^p across Delta_O in {0.5, 1.0, 1.5, 2.0, 2.5}, strictly local polynomials at p = 1, 2, with 2 m_pi = 0.03 < M_D in [0.1224, 0.2732] << x_0 = 1.0 and explicit delta -> 0+ scaling) and in the d = 4 large-N linear sigma model (lambda in {0.2, 0.5, 1, 2, 4}).

### Claim

full solution

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc13407.py (Revision 2) passed all 5 modules with exit code 0 in 8.84s (35-50 digit mpmath checks across tree-level DET off-shell R_rem, d=3 two-sector BMB flat-direction model at delta=g_p=0 and delta=0.005 across Delta_O in {0.5, 1.0, 1.5, 2.0, 2.5}, delta->0+ scaling, zero-Sheet-I-pole dispersion sum rule rel_err=3.783e-49, elastic unitarity and Woodbury to 4.894e-55, Nickel triangle vs. Feynman quadrature diff=0.0, anomalous threshold / limit-order tests, and d=4 linear sigma model; verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/0ee0afd7e54792de1581712a20654706f32bd3d6/PC-13407

### AI trajectory

not exported (complete proofs, literature survey, verification script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://doi.org/10.48550/arxiv.2312.13761 (R. Zwicky, 2023/2024)
- https://doi.org/10.22323/1.466.0151 (R. Zwicky, arXiv:2508.16501, 2025)
- https://doi.org/10.48550/arxiv.2508.18537 (R. Stegeman and R. Zwicky, JHEP 03 (2026) 184)
- https://doi.org/10.1007/jhep05(2026)159 (R. Stegeman and R. Zwicky, arXiv:2512.12315, 2026)
- https://doi.org/10.1103/physrevlett.52.1188 (W. A. Bardeen, M. Moshe, and M. Bander, Phys. Rev. Lett. 52, 1188, 1984)
- https://doi.org/10.1140/epja/i2010-10955-5 (J. Gegelia and S. Scherer, 2010)
- https://doi.org/10.48550/arxiv.2312.13520 (K. Aoki and Y.-T. Huang, 2023)

### Tools used

Python 3 (sympy, mpmath) and AI research/coding assistants.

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

- Defensive scope & non-claims: (1) Non-perturbative checks are carried out at leading 1/N in O(N) models; finite-N multi-particle inelastic cuts above s_{inel} are not explicitly solved numerically. (2) In the d = 3 model, p in {0.5, 1.5, 2.5} are fractional powers of rho smooth around rho_bar > 0 (non-polynomial at rho = 0), while the strictly local polynomial operator p = 2 (rho^2 = (phi^2 / 2N)^2, Delta_O = 2 != d - 2 = 1) already provides a clean local polynomial counterexample. (3) The d = 4 large-N linear sigma model carries a nonzero trace anomaly beta(lambda) = lambda^2/(8 pi^2) and a Landau-pole UV cutoff Lambda_L, rather than being a UV-complete IR fixed point.
- Sign convention note: Table 2 reports sp extracted from the Euclidean 3-point correlator G_{3,E}^{II,II}(0; s, s), carrying single-pole coefficient 2 Delta_O - (d - 2) = 2 Delta_O - 1, opposite in overall sign to Minkowski G_{3,M} = -G_{3,E} in Section 3.3 (which carries d - 2 - 2 Delta_O).
- Pre-submission audit fixes: Replaced an overconfident 'None' limitations claim with the 3 explicit caveats above, clarified the Euclidean/Minkowski sign note, replaced raw \Fone(s) with F_1(s), cleaned all citation placeholders, and recorded verbatim check_output.txt.
- Verification tier: Local numerical/symbolic checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
