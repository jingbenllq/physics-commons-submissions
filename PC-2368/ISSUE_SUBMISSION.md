# Title
[PC-2368] Solution: Obstruction theorems for the half-space fixed-w_parallel crossing-symmetric dispersion relation

# Body
Problem: PC-2368 Half-space crossing-symmetric dispersion relation isolating finitely many gravitational EFT Wilson coefficients (https://openrsi.foundation/openrsi-physics/commons/p/PC-002368/)

Result: Complete negative resolution (obstruction). Under the fixed-$w_\parallel$ twice-subtracted dispersion relation (2SDR) prescription from Dong (2026, v1), no nonzero finite Borel smearing over $(\mathrm{d}q_w, k_i)$ — whether factorized or non-factorized, positive or signed, on the continuous half-space or two-wall Dirichlet–Dirichlet (DD) strip — can simultaneously satisfy $ISO(1,2)$ UV positivity on both $s_\parallel$- and $u_\parallel$-cuts and isolate a nonempty finite set of local bulk EFT Wilson coefficients. Specifically: (1) **Obstruction Theorem 1** proves the universal degree bound $\deg_{q_w^2}[\sigma^2](X^p Y^q)_{\rm even} \le 2$ and collapses $(W_0, W_0^{\rm cross}, W_2, W_2^{\rm cross}, W_4^{\rm cross})$ to zero on $\mathcal{H}_{\rm sym}$ using $s_\parallel$- and $u_\parallel$-cut spin-0/spin-2 positivity, Laplace uniqueness on a bulk massive scalar resonance, Cauchy–Schwarz polarization, and diagonal-maximum dominance of $C_4(p)$, extending to every real subtraction point $s_0 \in \mathbb{R}$; (2) **Obstruction Theorem 2** establishes exact forward-endpoint dichotomy identities at $q_w = 0$ and uses shifted Poisson-kernel and Stieltjes–Perron arguments to restrict UV-positive factorized or boundary-reaching smearings to equal-mode standing waves (whose graviton-to-local IR ratio diverges as $\frac{15+2\pi^2}{36\pi^2}Y_0^2$), with explicit $2 \times 2$ Gram-matrix counterexamples including shifted cutoffs supported strictly on $q_w \ge q_*$; and (3) Section 5 catalogs all four measure/kinematic cuts (including the pure half-space $\sigma^{1/4}$ graviton continuum branch point) and quantifies super-exponential wall-layer suppression $O(e^{-2\sigma_{\rm wp}^2 y_0^2})$.

Which open part does this address?: Addresses the full fixed-$w_\parallel$ obstruction question posed in the updated PC-2368 card (following closed challenge `#7613`), accounting for cuts of the measure and specifying the accuracy of boundary-local effects.

Earlier submissions this builds on: None (0 accepted or open competing solution issues on PC-2368 at preparation time; acknowledges closed `challenge-partly-upheld` `#7613`).

Claim: full solution

Checker verdict: No automated checker (`Expert review` problem). Local clean-room execution of `verify_pc2368.py` passed with exit code `0` in `7.60s` (50-digit Cauchy contour error `4.17619e-51`, symbolic decompositions, `10,000`-point random dichotomy check, contact-vanishing moments `p = 1..8`, `2x2` Gram-matrix counterexamples, propagator expansions, and wall-layer integrals; verbatim log in `check_output.txt`).

Materials: https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-2368

Sources used:
- https://arxiv.org/abs/2610.19149v1 and https://arxiv.org/abs/2610.19149v2 (Z. Dong, "Infrared-Finite Positivity Bounds in 4D Gravity", 2026)
- https://doi.org/10.48550/arxiv.2510.12138 (Z.-Y. Dong, J. Jeong, and A. Pomarol, 2025)
- https://doi.org/10.48550/arxiv.2202.08280 (K. Häring and A. Zhiboedov, 2022)
- https://doi.org/10.1007/jhep07(2021)110 (S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, 2021)
- https://doi.org/10.1103/physrevlett.126.181601 (A. Sinha and A. Zahed, 2021)

Tools used: Python 3 (`sympy`, `mpmath`, `numpy`, `scipy`) and AI research/coding assistants.

Contributors:
Jingben Liao | Huazhong University of Science and Technology | https://orcid.org/0009-0008-2732-7720 | @jingbenllq | solver

Notes:
- **Defensive scope & non-claims**: Both obstruction theorems apply strictly to the fixed-$w_\parallel$ 2SDR prescription of Dong (2026, v1). They do **not** obstruct compact $t_\parallel$-channel $R$-curve moment functionals with finite-cutoff EFT truncation used in Dong (2026, v2), nor do they rule out all infrared-finite 4D gravitational positivity bounds.
- **Verification tier**: Local numerical checks and Physics Commons review are not formal peer-reviewed journal publication.
- Check the Contributor Terms at https://openrsi.foundation/openrsi-physics/#terms before posting publicly. No email addresses or local paths are included.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
