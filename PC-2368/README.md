# OpenRSI Physics Commons Submission — PC-2368

**Problem Title:** Half-space crossing-symmetric dispersion relation isolating finitely many gravitational EFT Wilson coefficients  
**Problem Page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-002368/  
**Evaluation Mode:** `Expert review` (no automated checker program)  
**Live Competition Audit:** Open Issue `#10329` (`needs-changes` review by `Schuture` addressed in Revision 2; closed `challenge-partly-upheld` `#7613`)  
**Local Replay:** Passed (`EXIT=0` in `10.10s`, verbatim log in `check_output.txt`)

## Academic Status & Defensive Scope Notice

- **Not a Peer-Reviewed Journal Paper**: This directory archives an independent research note prepared for OpenRSI Physics Commons. Local verification and platform `AI-checked` / `Expert review` statuses are **not** equivalent to formal peer review or journal publication.
- **Rigor Tiers**: Exact algebraic identities, Laplace-uniqueness arguments, Cauchy–Schwarz operator collapses, forward-endpoint dichotomy identities, Poisson/Stieltjes–Perron proofs, and the Catalan–Chebyshev induction are analytic derivations; the 50-digit `mpmath` Cauchy contour integrals (`err = 4.176e-51` for `1/sigma^3`, `err = 1.27e-52` for eq. (5.40)), `10,000`-point scan, `2x2` Gram-matrix tables, and Gaussian wall-layer integrals are finite numerical checks of those formulas.
- **Non-Claims & Uncovered Boundaries**:
  1. Obstruction Theorems 1 and 2 apply strictly to the fixed-$w_\parallel$ twice-subtracted dispersion relation (2SDR) prescription posed in Dong (2026, v1) and addressed in PC-2368 (`#7613`). They do **not** obstruct compact $t_\parallel$-channel $R$-curve moment functionals with finite-cutoff EFT truncation used in Dong (2026, v2), nor do they rule out all infrared-finite 4D gravitational positivity bounds.
  2. *Canonical kernel vs. literal eq. (5.40) kernel*: Theorem 1 covers all finite Borel measures (factorized or non-factorized, positive or signed) **strictly for the canonical subtraction point $s_0 = c$**, i.e., $\Omega = 1/(s_\parallel - c)^3$ (the half-space image of `Dong:2025dpy` Appendix A eq. (A.6), $1/s^{\prime 3}$). It is **not** claimed for general signed measures with $s_0 \neq c$ (where Lemma 1's degree bound fails: $[s^{\prime 2}, q_w^6](X^3)_{\rm even} = -24(s_0 - c) \neq 0$).
  3. For the literal `arXiv:2610.19149v1` eq. (5.40) kernel $\Omega_{(5.40)} = -1/(s_h^2 u_h)$ at fixed $w_\parallel$, Revision 2 proves obstruction for: (a) all factorized or boundary-reaching smearings (Theorem 2 extends verbatim), (b) all nonnegative measures (infinite EFT tower even in flat space + strictly positive $M^2 > 0$ singularities in half-space), (c) all zero-mean signed measures ($W_0\vert_{\mathcal{H}_{\rm sym}} = 0 \implies W_{2m}\vert_{\mathcal{H}_{\rm sym}} = 0$ via Catalan–Chebyshev induction), and (d) the $(t_\parallel, k_3)\leftrightarrow(u_\parallel, k_4)$-symmetrized variant (violates $u$-cut positivity even in flat space). **Uncovered**: non-factorized signed measures with $W_0 \neq 0$ for the literal $-1/(s_h^2 u_h)$ kernel.
- **Revision 2 Changelog (addressing `#10329`)**:
  1. Withdrew the overbroad claim that Theorem 1 holds for every real subtraction point $s_0 \in \mathbb{R}$; explicitly verified the $q_w^6$ failure of Lemma 1 for $X^3$ at $s_0 \neq c$ and scoped Section 3.1 strictly to unsmeared / $W_0 > 0$ scalar-probe poles.
  2. Added Section 6 extending the obstruction directly to the literal `arXiv:2610.19149v1` eq. (5.40) kernel $-1/(s_h^2 u_h)$ at fixed $w_\parallel$, clarified the exact origin of $1/(s_\parallel - c)^3$ in `Dong:2025dpy` Appendix A eq. (A.6), and documented the uncovered signed-measure boundaries.
- **AI-Assisted Workflow Disclosure**: Proof drafting, literature organization, and verification scripting were developed with AI research/coding assistance; the mathematical steps were subsequently audited and patched before packaging.

## Executive Summary

Kernel-scoped negative resolution (Obstruction):
1. **Canonical `Dong:2025dpy` kernel $\Omega = 1/(s_\parallel - c)^3$ ($s_0 = c$):** No nonzero finite Borel smearing (factorized or non-factorized, positive or signed) simultaneously satisfies $ISO(1,2)$ UV positivity on both cuts and isolates finitely many local bulk EFT Wilson coefficients (Theorem 1: `deg_{q_w^2} <= 2`, $W_0 = W_0^{\rm cross} = W_2 = W_2^{\rm cross} = W_4^{\rm cross} = 0$ on $\mathcal{H}_{\rm sym}$; Theorem 2: forward-endpoint dichotomy + shifted Poisson-kernel / Stieltjes–Perron).
2. **Literal `arXiv:2610.19149v1` eq. (5.40) kernel $\Omega_{(5.40)} = -1/(s_h^2 u_h)$ at fixed $w_\parallel$:** Obstructed for all factorized/boundary-reaching smearings (Theorem 2 extends verbatim; $2\times 2$ Gram-matrix fails at $\ell = 0$ on $s$-cut and $\ell = 4$ on $u$-cut), all nonnegative measures (Catalan series even in flat space + positive $M^2 > 0$ singularities), all zero-mean signed measures (Catalan–Chebyshev $\ell=0/+C_m$, $\ell=2/-\frac{4m+10}{m+1}C_{m-1}$ induction), and the $t\leftrightarrow u$-symmetrized kernel (negative $u$-cut weight even in flat space).
3. **Measure cuts & wall-layer accuracy:** Classification of all four measure/kinematic cuts (including the half-space $\sigma^{1/4}$ graviton continuum branch point) and super-exponential wall-layer error fractions $O(e^{-2\sigma_{\rm wp}^2 y_0^2})$.

## Files Included

- `report.md` — Complete mathematical proof, derivations, Revision 2 scope refinements, and Section 6 extension to eq. (5.40).
- `literature_survey.md` — Detailed arXiv prior-art survey and convention reconciliation.
- `verify_pc2368.py` — Standalone reproducible symbolic/numerical verification suite (Sections 1–6).
- `check_output.txt` — Verbatim local verification replay log (`EXIT=0`, `10.10s`).
- `ISSUE_SUBMISSION.md` — Updated submission record matching Revision 2 and `#10329`.

## Reproducible Verification Command

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`:
```bash
python3 -u verify_pc2368.py
```
