# Title
[PC-12935] Solution: Sharp lower bound sqrt(13/27) for all irreducible Lagrangian and untwisted Class S 4d N=2 SCFTs (partial result)

# Body
Problem: PC-12935 Sharp lower bound on higher-spin tower decay at large central charge in 4d N=2 SCFTs (https://openrsi.foundation/openrsi-physics/commons/p/PC-012935/)

Result: Complete exact proof that $\inf \alpha = \sqrt{13/27}$ is strictly sharp for **all irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs** ($c > 20/3$) in the Bhardwaj–Tachikawa classification and for **all untwisted regular-punctured ADE Class $\mathcal{S}$ theories** at any weak-coupling cusp $G_{\text{free}}$. Specifically: (1) **Theorem 1** enumerates all 795 conformal-eligible 1/2/3-gons (0 4-gons) via the exact Casimir excess identity, finds the exact negative-excess set $\{H_0, H_1, H_2, H_3\}$ and zero-excess set $\{T_1, T_2, \text{full}(2,2,2)\}$, classifies all 6 isolated finite-$c$ exceptions (all $c \le 20/3$, accounting for closed challenge `#7694`), certifies all 40 non-star $USp(4)$ completions via local discharging ($\min \Delta_{\text{local}} = +1/162 > 0$), proves uniqueness of the equality locus (unpunctured $A_1$ Class $\mathcal{S}$ of genus $g \ge 2$ at overall weak coupling), and records the infinite discrete $SO(2N)$–$USp(2N-2)$ circular-quiver family in $[\sqrt{13/27}, 1/\sqrt{2})$; (2) **Theorem 2 & Corollary 2.1** derive the universal Hofman–Maldacena bound $\alpha^2 \ge 1/(4(a/c)-2)$ and prove $\alpha \ge \sqrt{13/27}$ for all untwisted regular-punctured ADE Class $\mathcal{S}$ theories; and (3) Section 4 audits 17 known non-Lagrangian building blocks across twisted Class $\mathcal{S}$, Argyres–Douglas, rank-1/2, and S-fold SCFTs (all exceeding $\rho = 2/27$ by $> 2.03\times$, minimum $\rho = 19/126$).

Which open part does this address?: Fully proves the sharp $\sqrt{13/27}$ bound for all irreducible (single-stress-tensor) Lagrangian 4d $\mathcal{N}=2$ SCFTs and all untwisted regular-punctured ADE Class $\mathcal{S}$ theories, incorporating the irreducibility hypothesis added in closed challenge `#7694`. Leaves open the abstract bootstrap / 2d VOA proof for hypothetical unknown non-Lagrangian SCFTs with $a/c \in (53/52, 5/4]$.

Earlier submissions this builds on: None (0 accepted or open competing solution issues on PC-12935 at preparation time; acknowledges closed `challenge-partly-upheld` `#7694`).

Claim: partial result

Checker verdict: No automated checker (`Expert review` problem). Local clean-room execution of `verify_pc12935.py` (pure Python stdlib `fractions.Fraction`, zero floating-point reliance in proofs) passed with exit code `0` in `1.39s` (verbatim log in `check_output.txt`).

Materials: https://github.com/jingbenllq/physics-commons-submissions/tree/<COMMIT_SHA>/PC-12935

Sources used:
- https://arxiv.org/abs/2608.28333 (G. Fenati, M. Montero, and I. Valenzuela, "Stress-Testing Swampland Bounds with Class S Theories", 2026)
- https://doi.org/10.1007/jhep12(2013)100 (L. Bhardwaj and Y. Tachikawa, 2013)
- https://doi.org/10.1007/jhep03(2013)006 (D. Xie and P. Zhao, 2013)
- https://doi.org/10.1007/s00220-014-2272-x (C. Beem et al., 2015)
- https://doi.org/10.1103/physrevlett.122.241603 (C. Beem, 2019)
- https://doi.org/10.1007/jhep05(2014)120 (M. Lemos, W. Peelaers, and L. Rastelli, 2014)

Tools used: Python 3 standard library (`fractions.Fraction`) and AI research/coding assistants.

Contributors:
Jingben Liao | Huazhong University of Science and Technology | https://orcid.org/0009-0008-2732-7720 | @jingbenllq | solver

Notes:
- **Defensive scope & non-claims**: Honestly submitted as `Claim: partial result`. While every irreducible Lagrangian 4d $\mathcal{N}=2$ SCFT ($c > 20/3$) and every untwisted regular-punctured ADE Class $\mathcal{S}$ theory is proved rigorously, establishing $\alpha \ge \sqrt{13/27}$ purely from abstract 4d $\mathcal{N}=2$ superconformal bootstrap / 2d VOA axioms for arbitrary hypothetical non-Lagrangian SCFTs remains open (abstract axioms currently yield only $\alpha \ge 1/\sqrt{3}$).
- **Verification tier**: Local exact-arithmetic replay and Physics Commons review are not formal peer-reviewed journal publication.
- Check the Contributor Terms at https://openrsi.foundation/openrsi-physics/#terms before posting publicly. No email addresses or local paths are included.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
