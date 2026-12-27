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

Kernel-scoped negative resolution (obstruction, Revision 2 addressing #10329). (1) Canonical Dong:2025dpy fixed-w_parallel 2SDR kernel Omega = 1/(s_parallel - c)^3 (s_0 = c, the half-space image of arXiv:2510.12138 Appendix A eq. (A.6)): Obstruction Theorem 1 proves deg_{q_w^2}[sigma^2](X^p Y^q)_{even} <= 2 and collapses (W_0, W_0^{cross}, W_2, W_2^{cross}, W_4^{cross}) to zero on H_{sym} for ALL finite Borel measures (factorized or non-factorized, positive or signed), on both the half-space and DD strip. The earlier claim extending Theorem 1 to every real s_0 is withdrawn because Lemma 1 fails for s_0 != c ([s'^2, q_w^6](X^3)_{even} = -24(s_0 - c) != 0); Section 3.1 is scoped strictly to unsmeared / W_0 > 0 scalar-probe poles. (2) Obstruction Theorem 2 (both kernels): Exact forward-endpoint dichotomy identities plus shifted Poisson-kernel and Stieltjes-Perron arguments restrict UV-positive factorized or boundary-reaching smearings to equal-mode standing waves (graviton-to-local IR ratio (15 + 2 pi^2)/(36 pi^2) * Y_0^2 = 0.0977727154 * Y_0^2 -> infinity), with explicit 2x2 Gram-matrix counterexamples including shifted cutoffs on q_w >= q_*. (3) Literal arXiv:2610.19149v1 eq. (5.40) kernel Omega_{(5.40)} = -1/(s_h^2 u_h) at fixed w_parallel (Section 6): Theorem 2 extends verbatim to factorized/boundary-reaching smearings (2x2 Gram matrix fails at ell = 0 on s-cut and ell = 4 on u-cut); the unsymmetrized kernel fails to truncate even in flat space (infinite Catalan series sum_{n>=2} C_n q_w^{2n}/M^{6+2n}) and carries strictly positive M^2 > 0 singularities in half-space (obstructing all nonnegative measures); zero-mean signed measures collapse completely via the Catalan-Chebyshev induction (ell=0: +C_m > 0, ell=2: -(4m+10)/(m+1) C_{m-1} < 0); and symmetrizing under (t_parallel, k_3) <-> (u_parallel, k_4) violates u-cut UV positivity even in flat space (UV_u_sym = -0.501694 < 0). Uncovered boundaries: non-factorized signed measures with W_0 != 0 for -1/(s_h^2 u_h), and general signed measures with s_0 != c. (4) Section 5 catalogs all four measure/kinematic cuts and quantifies super-exponential wall-layer suppression O(exp(-2 sigma_{wp}^2 y_0^2)).

### Claim

full obstruction for canonical kernel 1/(s_parallel - c)^3; kernel-scoped obstruction for literal eq. (5.40) kernel -1/(s_h^2 u_h) (non-factorized signed W_0 != 0 and s_0 != c signed measures explicitly uncovered)

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc2368.py (Revision 2) passed Sections 1-6 with exit code 0 in 10.10s (50-digit Cauchy contour error 4.17619e-51 for 1/sigma^3 and 1.27e-52 / 5.72e-53 for eq. (5.40), Lemma 1 failure check for s_0 != c, symbolic M^2 > 0 singularity positivity, Catalan-Chebyshev induction m=1..12, 10,000-point dichotomy scan, 2x2 Gram-matrix counterexamples for both kernels, propagator expansions, and wall-layer integrals; verbatim log in check_output.txt).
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
