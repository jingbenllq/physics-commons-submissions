# Title
[PC-14060] Solution: Radial-quantization reduction, axiomatic no-go lemma, and exact planar C_T=infinity refutation for broken-vacuum scalar OPE convergence (partial result)

# Body
### Problem

PC-14060 Absolute convergence of the scalar OPE in a conformally broken vacuum (https://openrsi.foundation/openrsi-physics/commons/p/PC-014060/)

### Which open part does this address?

Advances beyond the settled 1-loop planar N=4 SYM result (Ivanovskiy et al. 2024) by establishing: (1) an exact radial-quantization Hilbert-space sufficiency and universal-cover holomorphy criterion; (2) an axiomatic no-go lemma showing Kallen-Lehmann positivity, UV CFT scaling, local normality, and all-orders perturbative convergence are insufficient; and (3) an exact proof that finite C_T is indispensable via the strong-coupling planar (N=infinity) probe D3-brane Witten diagram (R_a = 2 z_0 < infinity) contrasted with exact finite-N 1/2-BPS entirety. Leaves open non-perturbative all-distance convergence for the full non-BPS spectrum at finite C_T and fixed nonzero coupling.

### Earlier submissions this builds on

None on Physics Commons (0 accepted or open competing issues at preparation time). Builds directly on the already-settled published/preprint results listed on the PC-14060 card: Ivanovskiy et al. (arXiv:2405.19043, 2024) and Cuomo-Rastelli-Sharon (arXiv:2406.02679, 2024).

### Result

Establishes three exact theorems plus exact/perturbative benchmarks: (1) Theorem 1 proves the unconditional Tauberian bound sum_{Delta_k<=Delta} |g_{ij}^k|^2 <= C_{ij} Delta^{2 min(Delta_i,Delta_j)}, reduces all-distance convergence and exact equality to boundedness of the exterior functional l_{v,R} on H_{rad}(S_1^{d-1}) with Z_{vac}(vR) < infinity for all R > 0, and proves universal-cover holomorphy is necessary; (2) Theorem 2 constructs three explicit reflection-positive, UV-conformal counterexamples showing finite radius at fixed g in (0,1) despite infinite perturbative radius, complex left-half-plane Breit-Wigner branch points despite Lorentzian smoothness, and an exact e^{-1/(Mr)} discrepancy between correlator and convergent OPE sum; and (3) Theorem 3 evaluates the planar strong-coupling probe D3-brane Witten diagram I_2(r) in closed form, locating bulk-cone branch points at r = +/- 2 i z_0 and proving strictly finite OPE radius R_a = 2 z_0 = sqrt(lambda)/(pi M_W) at C_T = infinity, contrasted with the entire finite-N 1/2-BPS norm _1F_1(1; N; N R^2/z_0^2) (and sinh(u)/u for SU(2)).

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc14060.py passed all 7 high-precision mpmath verification suites with exit code 0 in 4.29s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-14060

### AI trajectory

not exported (complete proofs, literature survey, verification script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://doi.org/10.48550/arxiv.2406.02679 (G. Cuomo, L. Rastelli, and A. Sharon, JHEP 12 (2024) 144)
- https://doi.org/10.48550/arxiv.2405.19043 (V. Ivanovskiy et al., 2024)
- https://doi.org/10.1103/physrevd.86.105043 (D. Pappadopulo, S. Rychkov, J. Espin, and R. Rattazzi, 2012)
- https://doi.org/10.1103/physrevd.97.045009 (G. K. Karananas and M. Shaposhnikov, 2018)
- https://doi.org/10.1007/s00220-012-1457-4 (S. Hollands and C. Kopper, 2012)
- https://doi.org/10.1007/s00220-015-2486-6 (J. Holland, S. Hollands, and C. Kopper, 2015)
- https://doi.org/10.1103/physrevd.94.125017 (H. Omid, G. W. Semenoff, and L. C. R. Wijewardhana, 2016)
- https://arxiv.org/abs/1802.10266 (L. Iliesiu et al., JHEP 10 (2018) 070)

### Tools used

Python 3 (mpmath) and AI research/coding assistants.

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

- Defensive scope & non-claims: Honestly submitted as Claim: partial result. Non-perturbative all-distance convergence for the full non-BPS spectrum at finite C_T and fixed nonzero coupling remains open (see Section 6 for the three sharp obstructions and the finite-N smoothing diagnostic).
- Pre-submission audit fixes: Tightened Theorem 2(c) wording to explicitly separate the entire compact-interval piece -int_0^M J_0 e^{-mu r} dmu (absorbed into the convergent OPE) from the exact e^{-1/(Mr)} discrepancy, cleaned all citation placeholders and malformed reference LaTeX, removed an outdated VM note in literature_survey.md, and recorded verbatim check_output.txt.
- Verification tier: Local numerical checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [ ] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
