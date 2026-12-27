# Title
[PC-13567] Solution: Chiral algebra A(4), gauged superconformal index through tau^14, MLDEs, and nilpotency n(A(4))=3 for the frozen IV*_{Q=1} SCFT (partial result)

# Body
### Problem

PC-13567 Existence and chiral algebra of the frozen rank-one IV*_{Q=1} N=2 SCFT (https://openrsi.foundation/openrsi-physics/commons/p/PC-013567/)

### Which open part does this address?

Computes the gauged superconformal index of Jiang's proposed N=1 SU(2)_diag gauging of the rank-1 N=3 Z_3 S-fold (arXiv:2610.09504) through tau^14, evaluates its Schur/Macdonald/Coulomb/HL limits to distinguish A(4) from W(4), proves n(A(4))=3 algebraically, and derives the explicit 3rd-order Gamma^0(2) and 9th-order SL(2,Z) MLDEs. Leaves open non-perturbative proof of no accidental IR symmetries along the RG flow (with emergent SU(2)_H gauging), all-orders Schur matching beyond q^4, and uniqueness against a separate W(4) SCFT.

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-13567 at preparation time).

### Result

Combines exact 2d VOA/MLDE/nilpotency analysis at c_{2d} = -25/2 with an exact calculation of the superconformal index of (T_{Z_3}^{N=3} + 2) /_{N=1} SU(2)_{diag} from published C_0..C_{20} data (arXiv:2610.09504): (1) exact a-maximization gives a = 55/48, c = 25/24, and matches all 6 coefficients of the N=2 anomaly polynomial; (2) the gauged index through tau^14 exhibits a unique Evtikhiev +t(p+q) enhancement supercurrent, zero flavor symmetry, I_C(u) = (1-u^3)^{-1}, I_{HL}(t) = 1 + t^{5/2}, exact p-cancellation in the Schur limit matching chi_{A(4)}(q) = 1 + q^2 + 2 q^{5/2} + q^3 + 2 q^{7/2} + 2 q^4 (excluding W(4), Virasoro, W(2,7), and the alternating character), and Macdonald splitting into D_{1(0,1/2)} + Dbar_{1(1/2,0)}; (3) free-boson realization yields the exact L Ltilde OPE and level-6 null vector proving n(A(4)) = 3; and (4) explicit unique monic 3rd-order Gamma^0(2) MLDE for A(4) and 9th-order SL(2,Z) MLDE for W(4) verified to q^{35} with 0 mismatches.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc13567.py passed with exit code 0 in 1.38s (exact rational arithmetic, 50-digit modular S-transforms, MLDEs verified to q^35, and exact tau^14 reduced-index cancellation; verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-13567

### AI trajectory

not exported (complete proofs, literature survey, verification script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://arxiv.org/abs/1602.02764 (P. C. Argyres, M. Lotito, Y. Lu, and M. Martone, JHEP 05 (2016) 088)
- https://arxiv.org/abs/2503.05975 (A. Deb, C. Meneghelli, and L. Rastelli, JHEP 12 (2026) 092)
- https://arxiv.org/abs/2607.08813 (J. Chen, A. Deb, and L. Rastelli, 2026)
- https://arxiv.org/abs/2609.02437 (Y. Jiang, Sept 2026)
- https://arxiv.org/abs/2610.09504 (Y. Jiang, Oct 2026)
- https://arxiv.org/abs/2612.28698 (S. Benvenuti, Dec 2026)
- https://arxiv.org/abs/1312.5344 (C. Beem et al., 2013/2015)
- https://arxiv.org/abs/1110.3740 (A. Gadde et al., 2011)
- https://arxiv.org/abs/1708.08307 (M. Evtikhiev, 2017)
- https://arxiv.org/abs/2308.13598 (A. Arabi Ardehali, M. Martone, and M. Rossello, 2023)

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

- Defensive scope & non-claims: Honestly submitted as Claim: partial result. IR existence remains conditional on absence of accidental IR symmetries along the two-stage RG flow (including emergent SU(2)_H gauging), Schur matching is verified through q^4 from published C_0..C_{20} data, and uniqueness against a separate W(4) SCFT remains open.
- Pre-submission audit fixes: Fixed the exponent typo +(pq)^{1/2}(p+q)(pq/t)^{3/2}(1-t/p)(1-t/q) in Section 6.4, clarified the 4d spin-statistics formula (-1)^F = (-1)^{2(h - R_{Schur})} = +1 in Section 1, added a complete References list, removed 17 scratch comments from verify_pc13567.py, and recorded verbatim check_output.txt.
- Verification tier: Local exact-arithmetic checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [ ] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
