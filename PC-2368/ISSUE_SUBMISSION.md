# Title
[PC-2368] Solution: Obstruction theorems for the half-space fixed-w_parallel crossing-symmetric dispersion relation

# Body
### Problem

PC-2368 Half-space crossing-symmetric dispersion relation isolating finitely many gravitational EFT Wilson coefficients (https://openrsi.foundation/openrsi-physics/commons/p/PC-002368/)

### Which open part does this address?

Whole problem (addresses the full fixed-w_parallel obstruction question in the updated PC-2368 card following closed challenge #7613, accounting for cuts of the measure and specifying the accuracy of boundary-local effects).

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-2368 at preparation time; acknowledges closed challenge-partly-upheld #7613 clarifying the link to arXiv:2610.19149v1).

### Result

Complete negative resolution (obstruction). Under the fixed-w_parallel twice-subtracted dispersion relation (2SDR) prescription from Dong (2026, v1), no nonzero finite Borel smearing over (dq_w, k_i) -- whether factorized or non-factorized, positive or signed, on the continuous half-space or two-wall Dirichlet-Dirichlet (DD) strip -- can simultaneously satisfy ISO(1,2) UV positivity on both s_parallel- and u_parallel-cuts and isolate a nonempty finite set of local bulk EFT Wilson coefficients. (1) Obstruction Theorem 1 proves the universal degree bound deg_{q_w^2}[sigma^2](X^p Y^q)_{even} <= 2 and collapses (W_0, W_0^{cross}, W_2, W_2^{cross}, W_4^{cross}) to zero on H_{sym} via s_parallel- and u_parallel-cut spin-0/spin-2 positivity, Laplace uniqueness on a bulk massive scalar resonance, Cauchy-Schwarz polarization, and diagonal-maximum dominance of C_4(p), extending to every real subtraction point s_0 in R. (2) Obstruction Theorem 2 establishes exact forward-endpoint dichotomy identities at q_w = 0 and uses shifted Poisson-kernel and Stieltjes-Perron arguments to restrict UV-positive factorized or boundary-reaching smearings to equal-mode standing waves (whose graviton-to-local IR ratio diverges as (15 + 2 pi^2)/(36 pi^2) * Y_0^2 = 0.0977727154 * Y_0^2), with explicit 2x2 Gram-matrix counterexamples including shifted cutoffs supported strictly on q_w >= q_*. (3) Section 5 catalogs all four measure/kinematic cuts (including the pure half-space sigma^{1/4} graviton continuum branch point) and quantifies super-exponential wall-layer suppression O(exp(-2 sigma_{wp}^2 y_0^2)).

### Claim

full solution

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc2368.py passed with exit code 0 in 7.60s (50-digit Cauchy contour error 4.17619e-51, symbolic decompositions, 10,000-point random dichotomy scan, contact-vanishing state moments p = 1..8, 2x2 Gram-matrix counterexamples, propagator expansions, and wall-layer integrals; verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/0ee0afd7e54792de1581712a20654706f32bd3d6/PC-2368

### AI trajectory

not exported (complete proofs, literature survey, verification script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://arxiv.org/abs/2610.19149v1 and https://arxiv.org/abs/2610.19149v2 (Z. Dong, Infrared-Finite Positivity Bounds in 4D Gravity, 2026)
- https://doi.org/10.48550/arxiv.2510.12138 (Z.-Y. Dong, J. Jeong, and A. Pomarol, 2025)
- https://doi.org/10.48550/arxiv.2202.08280 (K. Haring and A. Zhiboedov, 2022)
- https://doi.org/10.1007/jhep07(2021)110 (S. Caron-Huot, D. Mazac, L. Rastelli, and D. Simmons-Duffin, 2021)
- https://doi.org/10.1103/physrevlett.126.181601 (A. Sinha and A. Zahed, 2021)

### Tools used

Python 3 (sympy, mpmath, numpy, scipy) and AI research/coding assistants.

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

- Defensive scope & non-claims: Both obstruction theorems apply strictly to the fixed-w_parallel 2SDR prescription posed in Dong (2026, v1) and updated in closed challenge #7613. They do NOT obstruct compact t_parallel-channel R-curve moment functionals with finite-cutoff EFT truncation used in Dong (2026, v2), nor do they rule out all infrared-finite 4D gravitational positivity bounds.
- Rigor tiers: Algebraic decompositions, Laplace-uniqueness arguments, Cauchy-Schwarz operator collapses, forward-endpoint dichotomy identities, and shifted Poisson-kernel / Stieltjes-Perron proofs are analytic derivations; the 50-digit Cauchy contour check, 10,000-point scan, 2x2 Gram-matrix tables, and Gaussian wall-layer integrals are finite numerical checks verifying those formulas.
- Pre-submission audit fixes: Closed the W_0^{cross} non-factorized kernel step in Theorem 1 Step 1 using u_parallel-cut spin-0 UV positivity plus Cauchy-Schwarz polarization, replaced the Theorem 2 Step 1/2 draft with explicit shifted Poisson-kernel and Stieltjes-Perron arguments, cleaned all citation placeholders, and recorded verbatim check_output.txt.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
