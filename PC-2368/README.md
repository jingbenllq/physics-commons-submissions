# OpenRSI Physics Commons Submission — PC-2368

**Problem Title:** Half-space crossing-symmetric dispersion relation isolating finitely many gravitational EFT Wilson coefficients  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-002368/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** Accepted Issue `#10329` (status `AI-checked`, grade **`C`**; Revision 3 prepared in response to `Schuture`'s grade-upgrade comment `#issuecomment-8128505712`; closed `challenge-partly-upheld` `#7613`)  
**Local Replay:** Passed (`EXIT=0` in `22.8s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Rigor Tiers**: Exact algebraic identities, Laplace-uniqueness arguments, Cauchy–Schwarz operator collapses, forward-endpoint dichotomy identities, Poisson/Stieltjes–Perron proofs, the Catalan–Chebyshev induction, the Titchmarsh–Grönwall equal-mode theorem, the Hermite–Vandermonde discrete-mode theorem, and the 3rd-order bulk-EFT PDE / adjoint analysis are analytic derivations; the 40–50 digit `mpmath` Cauchy contour integrals (`err = 4.176e-51` for `1/sigma^3`, `err = 1.27e-52` for eq. (5.40), `err <= 1.53e-40` for $S_3$-symmetric spinning probes), `10,000`-point scan, `2x2` Gram-matrix tables, signed UV-positivity counterexample, Hermite decoupling checks, and Gaussian wall-layer integrals are finite numerical checks of those formulas.
- **Non-Claims & Uncovered Boundaries**:
  1. Obstruction Theorems 1 and 2 apply strictly to the fixed-$w_\parallel$ twice-subtracted dispersion relation (2SDR) prescription posed in Dong (2026, v1) and addressed in PC-2368 (`#7613`). They do **not** obstruct compact $t_\parallel$-channel $R$-curve moment functionals with finite-cutoff EFT truncation used in Dong (2026, v2), nor do they rule out all infrared-finite 4D gravitational positivity bounds.
  2. *Canonical kernel vs. literal eq. (5.40) kernel*: Theorem 1 covers all finite Borel measures (factorized or non-factorized, positive or signed) **strictly for the canonical subtraction point $s_0 = c$**, i.e., $\Omega = 1/(s_\parallel - c)^3$ (the half-space image of `Dong:2025dpy` Appendix A eq. (A.6), $1/s^{\prime 3}$). It is **not** claimed for general signed measures with $s_0 \neq c$ (where Lemma 1's degree bound fails: $[s^{\prime 2}, q_w^6](X^3)_{\rm even} = -24(s_0 - c) \neq 0$).
  3. For the literal `arXiv:2610.19149v1` eq. (5.40) kernel $\Omega_{(5.40)} = -1/(s_h^2 u_h)$ at fixed $w_\parallel$, Revisions 2–3 prove obstruction for: (a) all factorized or boundary-reaching smearings (Theorem 2 extends verbatim, with identical-scalar $3\leftrightarrow 4$ symmetry stated explicitly), (b) all equal-mode factorized signed measures $\mathrm{d}W(k)\otimes\mathrm{d}\nu(q_w)$ for arbitrary finite nonnegative Borel $\mathrm{d}W$ (discrete or continuous; Theorem 6.1, Titchmarsh–Grönwall), (c) all nonnegative measures (infinite EFT tower even in flat space + strictly positive $M^2 > 0$ singularities in half-space), (d) all zero-mean signed measures ($W_0\vert_{\mathcal{H}_{\rm sym}} = 0 \implies W_{2m}\vert_{\mathcal{H}_{\rm sym}} = 0$ via Catalan–Chebyshev induction), (e) all general non-factorized signed Borel measures on any finite discrete normal-mode set, including the entire finite-cutoff DD strip (Theorem 6.2, $S_3$-symmetric spinning probes + odd Hermite decoupling + block-Vandermonde Volterra–Grönwall + $q_w=0$ diagonal-maximum positivity + Catalan–Chebyshev), (f) the $(t_\parallel, k_3)\leftrightarrow(u_\parallel, k_4)$-symmetrized variant (violates $u$-cut positivity even in flat space), and (g) all interior adjoint PDE nullspace modes $\varphi \in C_c^\infty(\{u>|v|, c>0\})$ in continuous 3D (Section 6.4). **Uncovered**: continuous half-space non-factorized signed measures with $W_0 \neq 0$ (boundary-touching $\varphi|_{c=0}\neq 0$ adjoint modes and measures outside $\overline{\operatorname{Im}(\mathcal{L}^\dagger)}$) for $-1/(s_h^2 u_h)$.
- **Revision 2 Changelog (addressing `#10329`)**:
  1. Withdrew the overbroad claim that Theorem 1 holds for every real subtraction point $s_0 \in \mathbb{R}$; explicitly verified the $q_w^6$ failure of Lemma 1 for $X^3$ at $s_0 \neq c$ and scoped Section 3.1 strictly to unsmeared / $W_0 > 0$ scalar-probe poles.
  2. Added Section 6 extending the obstruction directly to the literal `arXiv:2610.19149v1` eq. (5.40) kernel $-1/(s_h^2 u_h)$ at fixed $w_\parallel$, clarified the exact origin of $1/(s_\parallel - c)^3$ in `Dong:2025dpy` Appendix A eq. (A.6), and documented the uncovered signed-measure boundaries.
- **Revision 3 Changelog (addressing `#10329` grade-upgrade review `#issuecomment-8128505712`)**:
  1. Explicitly stated the identical-scalar symmetry assumption of Theorem 2 ($W$ Hermitian on $\mathcal{H}_{\rm sym}$, symmetric under $1\leftrightarrow 2$ and $3\leftrightarrow 4$), with a remark showing distinguishable $(k_1, k_2; k_1, k_2)$ satisfies $D_s = D_u = 0$ and that nonzero diagonal support is automatic from $s_\parallel$-cut PSD + Weierstrass approximation.
  2. Added Theorem 6.1 proving obstruction for all equal-mode factorized signed measures $\mathrm{d}W(k)\otimes\mathrm{d}\nu(q_w)$ (arbitrary finite nonnegative Borel $\mathrm{d}W$, discrete or continuous; Titchmarsh–Grönwall), plus explicit signed UV-positive counterexample $\delta_0 - 0.5\delta_{0.25}$.
  3. Added Theorem 6.2 proving obstruction for all general non-factorized signed Borel measures on any finite discrete normal-mode set (covering the entire finite-cutoff DD strip) via $S_3$-symmetric spinning-resonance probes (Lemma 6.1), odd Hermite decoupling, block-Vandermonde Volterra–Grönwall, $q_w=0$ diagonal-maximum positivity, and Catalan–Chebyshev collapse.
  4. Added Section 6.4 deriving the exact 3rd-order bulk-EFT PDE $\frac{1}{2}\mathcal{L}[\mathcal{I}_{p,q}] = 0$ and formal adjoint $\frac{1}{2}\mathcal{L}^\dagger[\varphi] = \partial_c[\cdots] - 4\varphi_{vv}$, excluding all interior $\varphi \in C_c^\infty(\{u>|v|, c>0\})$ via $W_0 \succeq 0$ Laplace positivity and honestly marking the remaining continuous-3D boundary.
- **AI-Assisted Workflow Disclosure**: Proof drafting, literature organization, and verification scripting were developed with AI research/coding assistance; the mathematical steps were subsequently audited and patched before packaging.

## Executive Summary

Kernel-scoped negative resolution (Obstruction):
1. **Canonical `Dong:2025dpy` kernel $\Omega = 1/(s_\parallel - c)^3$ ($s_0 = c$):** No nonzero finite Borel smearing (factorized or non-factorized, positive or signed) simultaneously satisfies $ISO(1,2)$ UV positivity on both cuts and isolates finitely many local bulk EFT Wilson coefficients (Theorem 1: `deg_{q_w^2} <= 2`, $W_0 = W_0^{\rm cross} = W_2 = W_2^{\rm cross} = W_4^{\rm cross} = 0$ on $\mathcal{H}_{\rm sym}$; Theorem 2: forward-endpoint dichotomy + shifted Poisson-kernel / Stieltjes–Perron with explicit identical-scalar symmetry).
2. **Literal `arXiv:2610.19149v1` eq. (5.40) kernel $\Omega_{(5.40)} = -1/(s_h^2 u_h)$ at fixed $w_\parallel$:** Obstructed for all factorized/boundary-reaching smearings (Theorem 2 extends verbatim; $2\times 2$ Gram-matrix fails at $\ell = 0$ on $s$-cut and $\ell = 4$ on $u$-cut), all equal-mode factorized signed measures (Theorem 6.1, arbitrary Borel $\mathrm{d}W \ge 0$), all nonnegative measures (Catalan series even in flat space + positive $M^2 > 0$ singularities), all zero-mean signed measures (Catalan–Chebyshev $\ell=0/+C_m$, $\ell=2/-\frac{4m+10}{m+1}C_{m-1}$ induction), all general non-factorized signed Borel measures on any finite discrete normal-mode set / finite-cutoff DD strip (Theorem 6.2), the $t\leftrightarrow u$-symmetrized kernel (negative $u$-cut weight even in flat space), and all interior continuous-3D adjoint PDE nullspace modes (Section 6.4).
3. **Measure cuts & wall-layer accuracy:** Classification of all four measure/kinematic cuts (including the half-space $\sigma^{1/4}$ graviton continuum branch point) and super-exponential wall-layer error fractions $O(e^{-2\sigma_{\rm wp}^2 y_0^2})$.

## Files Included

- `report.md` — Complete mathematical proof, derivations, Revisions 2–3 scope refinements, and Section 6 extensions (Theorems 6.1–6.2, Section 6.4).
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc2368.py` — Standalone reproducible symbolic/numerical verification suite (Sections 1–6, incl. 6F–6I).
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `22.8s`).
- `ISSUE_SUBMISSION.md` — Updated submission record matching Revision 3 and `#10329`.

## Reproducible Verification Command

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`:
```bash
python3 -u verify_pc2368.py
```
