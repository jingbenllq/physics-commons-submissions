# Title
[PC-5327] Solution: Structural no-go/endpoint theorems (A-E) and certified primal-dual bounds for spin-two coupling maximization (partial result)

# Body
### Problem

PC-5327 Analytic scalar four-point amplitudes maximizing the lightest spin-two coupling (https://openrsi.foundation/openrsi-physics/commons/p/PC-005327/)

### Which open part does this address?

Non-Lean structural/obstruction analysis and certified primal-dual bootstrap bounds across mu_c in [1.001, 10] (plus exact mu_c -> 1+ and mu_c -> infinity endpoints and exact k_max = 5 closed-form curve). Leaves open the construction (and formal Lean 4 proof) of an exact closed-form interior meromorphic amplitude attaining the maximum for finite mu_c > 1.

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-5327 at preparation time).

### Result

Establishes five structural theorems (Theorems A-E) and globally certified primal-dual LP bounds (k_max <= 14) across mu_c in [1.001, 10]: (1) Theorem A proves no rational/finite-mass 4D scalarless 2SDR amplitude exists at all for any mu_c > 1 (requiring infinitely many masses, unbounded spins, and alpha(1) >= 2); (2) Theorem B proves the universal J=2 null-constraint identities p_{k,0}(6) = -3((k-2)!)^2 and p_{k,r}(6) = 0 (r >= 1) across all 35 exact constraints for k = 4..16; (3) Theorem C uniquely solves the mu_c -> infinity Stieltjes moment problem via the Carleman-determinate Bessel-K_0 measure dnu*(x) = 6 K_0(2 sqrt(x)) dx proving B(infinity) = 1/4, and derives the exact rational Gauss-quadrature upper-bound sequence B_{2p+5}(infinity) = B_{2p+6}(infinity); (4) Theorem D derives the exact closed-form piecewise cubic/plateau curve B_5(mu_c) for all mu_c >= 1 and proves analytically that all heavy spin-2 daughters are strictly excluded (F_5(y, 2) >= B_5 > 0); and (5) Theorem E proves that all four Cheung-Hillman-Remmen hypergeometric deformed string families (verified 4D-unitary across 49 parameter points) suffer exact discontinuous O(1) lightest-spin-2 deficits as mu_c -> 1+ (-9.5003% for dVS/dDBI; -32.1252% for SUSY-dVS/dDBI), with dVS/dDBI restricted to mu_c in (1, 2). Certified k_max = 8..14 bounds refine mu_c = 3.0 to 0.82728636 (certified 0.82733739, gap 5.10e-5).

### Claim

partial result

### Checker verdict

```json
Official Lean checker NOT run / NOT targeted (this is a non-Lean partial result; no interior closed-form maximizer or Lean 4 proof is included). Local clean-room replay of verify_pc5327.py passed 81/81 independent symbolic and numerical checks with exit code 0 in 30.10s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-5327

### AI trajectory

not exported (complete proofs, literature survey, verification script, figures, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://doi.org/10.1007/jhep05(2026)149 (J. D. Berman, H. Elvang, N. Geiser, and L. L. Lin, arXiv:2412.13368, 2026)
- https://arxiv.org/abs/2607.27300 (S.-H. Shao and A. Vichi, 2026)
- https://doi.org/10.48550/arxiv.2408.03362 (C. Cheung, A. Hillman, and G. N. Remmen, 2024)
- https://doi.org/10.1103/physrevlett.133.251601 (C. Cheung, A. Hillman, and G. N. Remmen, 2024)
- https://doi.org/10.1007/jhep07(2021)110 (S. Caron-Huot, D. Mazac, L. Rastelli, and D. Simmons-Duffin, 2021)
- https://doi.org/10.1007/jhep10(2017)026 (S. Caron-Huot, Z. Komargodski, A. Sever, and A. Zhiboedov, 2017)
- https://doi.org/10.1007/jhep02(2025)103 (C. Eckner, F. Figueroa, and P. Tourkine, 2025)

### Tools used

Python 3 (sympy, mpmath, numpy, scipy/HiGHS) and AI research/coding assistants.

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

- Defensive scope & Lean checker note: PC-5327's automated Lean checker targets a formal Lean 4 proof of interior maximizer attainment. Because constructing an exact closed-form interior amplitude remains open, this submission is honestly scoped as a non-Lean Claim: partial result providing structural no-go/endpoint theorems (Theorems A-E) and certified primal-dual LP bounds for maintainer/reviewer assessment.
- Pre-submission audit fixes: Added the Phragmen-Lindelof / polynomial-boundedness justification to Theorem A, fixed mangled author names in Reference [7] (J. D. Berman, H. Elvang, and A. Herderschee), added Shao & Vichi (arXiv:2607.27300), removed all citation placeholders and workbench-internal link prefixes, cleaned a scratch comment from verify_pc5327.py, and recorded verbatim check_output.txt.
- Verification tier: Local Python/SymPy/mpmath checks and Physics Commons review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [ ] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
