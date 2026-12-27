# Title
[PC-12935] Solution: Sharp lower bound sqrt(13/27) for all irreducible Lagrangian and untwisted Class S 4d N=2 SCFTs (partial result)

# Body
### Problem

PC-12935 Sharp lower bound on higher-spin tower decay at large central charge in 4d N=2 SCFTs (https://openrsi.foundation/openrsi-physics/commons/p/PC-012935/)

### Which open part does this address?

All irreducible (single-stress-tensor) Lagrangian 4d N=2 SCFTs (c > 20/3) and all untwisted regular-punctured ADE Class S theories (incorporating the irreducibility hypothesis added in closed challenge #7694); leaves open the abstract bootstrap / 2d VOA proof for hypothetical unknown non-Lagrangian SCFTs with a/c in (53/52, 5/4].

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-12935 at preparation time; acknowledges closed challenge-partly-upheld #7694 adding the irreducibility / single-stress-tensor hypothesis and SO(4)-USp(2) = A_1 Class S wording).

### Result

Complete exact proof that inf alpha = sqrt(13/27) is strictly sharp for all irreducible Lagrangian 4d N=2 SCFTs (c > 20/3) in the Bhardwaj-Tachikawa classification and for all untwisted regular-punctured ADE Class S theories at any weak-coupling cusp G_{free}. (1) Theorem 1 scans all 795 conformal-eligible 1/2/3-gons (0 4-gons) via the exact Casimir excess identity, finds the exact negative-excess set {H_0, H_1, H_2, H_3} and zero-excess set {T_1, T_2, full(2,2,2)}, classifies all 6 isolated finite-c exceptions (all c <= 20/3, explaining closed challenge #7694), certifies all 40 non-star USp(4) completions via local discharging (min Delta_{local} = +1/162 > 0), proves uniqueness of the equality locus (unpunctured A_1 Class S of genus g >= 2 at overall weak coupling), and records the infinite discrete SO(2N)-USp(2N-2) circular-quiver family in [sqrt(13/27), 1/sqrt(2)). (2) Theorem 2 & Corollary 2.1 derive the universal Hofman-Maldacena bound alpha^2 >= 1/(4(a/c) - 2) and prove alpha >= sqrt(13/27) for all untwisted regular-punctured ADE Class S theories. (3) Section 4 audits 17 known non-Lagrangian building blocks across twisted Class S, Argyres-Douglas, rank-1/2, and S-fold SCFTs (all exceeding rho = 2/27 by > 2.03x, minimum rho = 19/126).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc12935.py (pure Python stdlib fractions.Fraction, zero floating-point reliance in proofs) passed with exit code 0 in 1.39s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/0ee0afd7e54792de1581712a20654706f32bd3d6/PC-12935

### AI trajectory

not exported (complete proofs, literature survey, verification script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://arxiv.org/abs/2608.28333 (G. Fenati, M. Montero, and I. Valenzuela, Stress-Testing Swampland Bounds with Class S Theories, 2026)
- https://doi.org/10.1007/jhep12(2013)100 (L. Bhardwaj and Y. Tachikawa, 2013)
- https://doi.org/10.1007/jhep03(2013)006 (D. Xie and P. Zhao, 2013)
- https://doi.org/10.1007/s00220-014-2272-x (C. Beem et al., 2015)
- https://doi.org/10.1103/physrevlett.122.241603 (C. Beem, 2019)
- https://doi.org/10.1007/jhep05(2014)120 (M. Lemos, W. Peelaers, and L. Rastelli, 2014)

### Tools used

Python 3 standard library (fractions.Fraction) and AI research/coding assistants.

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

- Defensive scope & non-claims: Honestly submitted as Claim: partial result. While every irreducible Lagrangian 4d N=2 SCFT (c > 20/3) and every untwisted regular-punctured ADE Class S theory is proved rigorously, establishing alpha >= sqrt(13/27) purely from abstract 4d N=2 superconformal bootstrap / 2d VOA axioms for arbitrary hypothetical non-Lagrangian SCFTs remains open (abstract axioms currently yield only alpha >= 1/sqrt(3)).
- Non-Lagrangian audit: Section 4 compiles published anomaly coefficients for 17 known non-Lagrangian building blocks and is not a classification theorem over unknown non-Lagrangian theories.
- Pre-submission audit fixes: Corrected the A_{N-1} full-puncture excess in Corollary 2.1 to N(N-1)/2 > 0 (only trivial/no-puncture gives 0), corrected alpha_4 rounding from 0.704707 to 0.704698, removed an outdated VM-outage disclaimer, cleaned all citation placeholders and duplicate reference entries, and recorded verbatim check_output.txt.
- Verification tier: Local exact-arithmetic replay and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
