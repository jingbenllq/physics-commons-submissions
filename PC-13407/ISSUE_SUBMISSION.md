# Title
[PC-13407] Solution: Double-soft dilaton theorem at an unstable scalar pole

# Body
Problem: PC-13407 Double-soft dilaton theorem at an unstable scalar pole (https://openrsi.foundation/openrsi-physics/commons/p/PC-013407/)

Result: Complete resolution of both questions. (1) **Rigorous Sheet-II pole-residue formulation**: Single-soft dilatation Ward identity $D_{\mathcal{O}}^{\text{I}}(0) = -\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle$ relates to the complex Sheet-II pole product $F_D^2 s_D$ through the exact dispersion sum rule $-\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle = \operatorname{Re}(F_D^2 s_D) + \Delta_{\text{cut}}$ with $\operatorname{Im}(F_D^2 s_D) \neq 0$ at any finite width $\Gamma_D > 0$. By the Identity Theorem, the off-shell 3-point Ward identity continues across the elastic two-pion cut onto Sheet II to give the exact Laurent expansion $G_{3,M}^{\text{II,II}}(0;s,s) = -2 F_D^2 s_D^3/(s-s_D)^2 + F_D^2 s_D^2(d-2-2\Delta_{\mathcal{O}})/(s-s_D) + \text{reg.}$, fixing $\Theta_D^{\text{II}}(0) = 2 s_D$ at arbitrary finite width $\Gamma_D > 0$. Order A ($q \to 0$ first) and Order B ($s_1, s_2 \to s_D$ symmetrically on Sheet `(I, II, II)` first) commute inside the anomalous-threshold disk $|t| < \min(4 m_\pi^2, |t_{\text{anom}}(s_D)|)$ ($t_{\text{anom}}(s_D) = 4 s_D - s_D^2/m_\pi^2$), whereas mismatched Sheet `(I, II, I)` diverges as $1/\sqrt{-t}$, and at $m_\pi = 0$ the $q$-channel pion bubble resummation cancels the triangle IR divergence. (2) **Refutation of $\Delta_{\mathcal{O}} = d - 2$**: Consistency does **not** require $\Delta_{\mathcal{O}} = d - 2$ either for a stable dilaton (identifying two errors in the derivation: omitting the massive-leg $1/(p\cdot q)$ bremsstrahlung pole in $\lim_{q\to 0} i q\cdot R$, and omitting $-x\cdot\partial h(x)$ in Schwartz-space IBP) or for an unstable Sheet-II pole ($\Theta_D^{\text{II}}(0) = 2 s_D$ holds identically for all $\Delta_{\mathcal{O}} \in (0, d)$), confirmed non-perturbatively in an anomaly-free $d = 3$ large-$N$ $O(N)$ model ($\Delta_{\mathcal{O}} \in \{0.5, 1.0, 1.5, 2.0, 2.5\}$, including strictly local polynomial $p = 2$) and the $d = 4$ large-$N$ linear sigma model ($\lambda \in \{0.2, 0.5, 1, 2, 4\}$).

Which open part does this address?: Both questions posed in PC-13407 (rigorous Sheet-II pole-residue formulation including continuation path, anomalous threshold, and limit ordering; and whether consistency requires $\Delta_{\mathcal{O}} = d - 2$), including the $d = 4$ linear sigma model entry point.

Earlier submissions this builds on: None (0 issues of any kind on PC-13407 at preparation time).

Claim: full solution

Checker verdict: No automated checker (`Expert review` problem). Local clean-room execution of `verify_pc13407.py` passed all 5 modules with exit code `0` in `3.08s` (30–46 digit `mpmath` checks across tree-level DET, $d = 3$ large-$N$ $O(N)$ at $m_\pi = 0$ and $m_\pi = 0.32023167$, dispersion sum rule and elastic unitarity to $10^{-46}$, triangle vs. Feynman quadrature to $5.47\times 10^{-48}$, anomalous threshold / limit-order tests, and $d = 4$ linear sigma model; verbatim log in `check_output.txt`).

Materials: https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-13407

Sources used:
- https://doi.org/10.48550/arxiv.2312.13761 (R. Zwicky, 2023/2024)
- https://doi.org/10.22323/1.466.0151 (R. Zwicky, `arXiv:2508.16501`, 2025)
- https://doi.org/10.48550/arxiv.2508.18537 (R. Stegeman and R. Zwicky, JHEP 03 (2026) 184)
- https://doi.org/10.1007/jhep05(2026)159 (R. Stegeman and R. Zwicky, `arXiv:2512.12315`, 2026)
- https://doi.org/10.1007/jhep04(2022)011 (C. Cheung, A. Helset, and J. Parra-Martinez, 2022)
- https://doi.org/10.1140/epja/i2010-10955-5 (J. Gegelia and S. Scherer, 2010)
- https://doi.org/10.48550/arxiv.2312.13520 (K. Aoki and Y.-T. Huang, 2023)

Tools used: Python 3 (`sympy`, `mpmath`) and AI research/coding assistants.

Contributors:
Jingben Liao | Huazhong University of Science and Technology | https://orcid.org/0009-0008-2732-7720 | @jingbenllq | solver

Notes:
- **Defensive scope & non-claims**: (1) Non-perturbative checks are carried out at leading $1/N$ in $O(N)$ models (finite-$N$ multi-particle inelastic cuts above $s_{\text{inel}}$ are not explicitly solved numerically); (2) in the $d = 3$ model, $p \in \{0.5, 1.5, 2.5\}$ are fractional powers of $\rho$ smooth around $\bar\rho > 0$, while the strictly local polynomial operator $p = 2$ ($\rho^2 = (\vec{\phi}^2/2N)^2$, $\Delta_{\mathcal{O}} = 2 \neq d - 2 = 1$) already provides a clean local polynomial counterexample; (3) the $d = 4$ large-$N$ linear sigma model carries a nonzero trace anomaly $\beta(\lambda)$ and Landau-pole UV cutoff $\Lambda_L$, rather than being a UV-complete IR fixed point.
- **Verification tier**: Local numerical/symbolic checks and Physics Commons review are not formal peer-reviewed journal publication.
- Check the Contributor Terms at https://openrsi.foundation/openrsi-physics/#terms before posting publicly. No email addresses or local paths are included.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
