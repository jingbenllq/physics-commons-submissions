# Literature Survey: Existence and Chiral Algebra of the Frozen Rank-One $\mathrm{IV}^*_{Q=1}$ $\mathcal{N}=2$ SCFT (PC-13567)

*Compiled from public arXiv metadata, direct LaTeX source inspection of primary arXiv preprints, and cross-referenced citations from the seed bibliography. Full arXiv URLs are listed for every arXiv paper cited below in accordance with arXiv Terms of Use.*

---

## 1. Executive Summary of the Literature Landscape

The frozen rank-one four-dimensional $\mathcal{N}=2$ SCFT labelled by Kodaira fibre $\mathrm{IV}^*_{Q=1}$ (also denoted $[\mathrm{IV}^*,\varnothing]_{Q=1}$) sits at the intersection of four active research programs:
1. **Geometric classification of rank-one 4d $\mathcal{N}=2$ Coulomb branches** (Argyres–Lotito–Lü–Martone 2015–2018), which established the consistency of the Seiberg–Witten geometry with $\Delta_u = 3$, trivial Higgs branch ($h_1 = 0$), no flavor symmetry, no $\mathcal{N}=2$-preserving relevant deformations, and central charges $c_{4d} = 25/24$, $a_{4d} = 55/48$, and predicted its appearance on the mass-deformed Coulomb branch of the rank-one $\mathcal{N}=3$ $\mathbb{C}^3/\mathbb{Z}_4$ S-fold theory ($\mathrm{III}^* \to \{\mathrm{IV}^*_{Q=1}, I_1\}$).
2. **4d $\mathcal{N}=2$ SCFT / 2d VOA correspondence, Higgs-branch conjecture, and nilpotency index** (Beem–Lemos–Liendo–Peelaers–Rastelli–van Rees 2013; Beem–Rastelli 2017; Deb–Meneghelli–Rastelli 2025/2026; Chen–Deb–Rastelli 2026), which narrowed the $C_2$-cofinite VOA candidates at $c_{2d} = -12 c_{4d} = -25/2$ to the logarithmic $(1,4)$ triplet algebra $\mathcal{W}(4)$ and its $\mathbb{Z}_2$-extension, the doublet algebra $\mathcal{A}(4)$, with RG monotonicity of the nilpotency index $\mathfrak{n}$ ($\mathfrak{n}(\mathcal{A}(4))=3 \le \mathfrak{n}(\mathbb{C}^3/\mathbb{Z}_4)=4 < \mathfrak{n}(\mathcal{W}(4))$) favoring $\mathcal{A}(4)$.
3. **Logarithmic $(1,p)$ triplet $\mathcal{W}(p)$ and doublet $\mathcal{A}(p)$ VOAs and modular differential equations** (Kausch; Fuchs–Hwang–Semikhatov–Tipunin 2003; Feigin–Gainutdinov–Semikhatov–Tipunin 2005–2007; Adamović–Milas 2008–2013; Arabi Ardehali–Martone–Murthy 2023), which proved $C_2$-cofiniteness, exact vacuum characters, and modular $S$-transformations for both $\mathcal{W}(4)$ and $\mathcal{A}(4)$ and clarified high-temperature Cardy asymptotics when $c_{4d} - a_{4d} < 0$.
4. **$\mathcal{N}=1$ supersymmetry-enhancing Lagrangians and discrete/emergent gauging** (Maruyoshi–Song 2016; Agarwal–Maruyoshi–Song 2016; Evtikhiev 2017; Zafrir 2019–2020; Jiang 2026 `arXiv:2609.02437` & `arXiv:2610.09504`; Benvenuti 2026 `arXiv:2612.28698`), culminating in Jiang's October 2026 proposal (`arXiv:2610.09504`, Section 4) realizing $\mathcal{T}_{\mathrm{IV}^*_{Q=1}}$ by $\mathcal{N}=1$ gauging of the emergent $SU(2)_H$ flavor symmetry of the rank-one $\mathcal{N}=3$ $\mathbb{Z}_3$ S-fold theory together with one fundamental chiral doublet $\mathbf{2}$.

Crucially, as verified by direct arXiv query (December 2026) and inspection of `arXiv:2610.09504/ref.bib`, Jiang's promised follow-up paper (`Jiang2026`, listed as *"in preparation"* in `2610.09504`) had **not yet appeared on arXiv** at the time of this investigation, and Section 4 of `arXiv:2610.09504` only performed the $a$-maximization check ($a = 55/48$, $c = 25/24$) without publishing the gauged superconformal index or its Schur limit comparison with $\mathcal{A}(4)$ vs. $\mathcal{W}(4)$.

---

## 2. Detailed Audit of Seed Sources: Established Claims vs. Open Questions

### 2.1 Argyres, Lotito, Lü, Martone (2016) — `arXiv:1602.02764`
- **URL:** https://arxiv.org/abs/1602.02764 (JHEP 05 (2016) 088, DOI: `10.1007/jhep05(2016)088`)
- **Related papers in series:** `arXiv:1505.04814` (https://arxiv.org/abs/1505.04814, Paper I) and `arXiv:1609.04404` (https://arxiv.org/abs/1609.04404, Paper III).
- **Established claims:**
  - Classified rank-one scale-invariant Coulomb-branch (Seiberg–Witten) geometries by Kodaira singularity type, Dirac pairing / charge quantization $Q$, and allowed mass deformations.
  - Identified the frozen singularity $[\mathrm{IV}^*,\varnothing]_{Q=1}$ (distinct from the $Q=\sqrt{2}$ version) with Coulomb-branch chiral operator dimension $\Delta_u = 3$, trivial Higgs branch ($h_1 = 0$), zero flavor symmetry, no $\mathcal{N}=2$-preserving relevant deformations, and geometric central charges $c_{4d} = 25/24$ and $a_{4d} = 55/48$ (so $c_{4d} - a_{4d} = -5/48 < 0$, $2a_{4d} - c_{4d} = 5/4$).
  - Argued from the deformation pattern of the rank-one $\mathcal{N}=3$ $\mathbb{C}^3/\mathbb{Z}_4$ geometry ($\mathrm{III}^*$ splitting into $\{\mathrm{IV}^*_{Q=1}, I_1\}$ upon turning on the $\mathcal{N}=2$-preserving mass deformation) that the frozen $\mathrm{IV}^*_{Q=1}$ theory must appear on the Coulomb branch of the $\mathbb{C}^3/\mathbb{Z}_4$ $\mathcal{N}=3$ theory.
- **What remained open:**
  - A consistent Seiberg–Witten geometry is necessary, not sufficient, for the existence of a unitary 4d $\mathcal{N}=2$ SCFT. No UV construction, string/F-theory engineering, superconformal index, or 2d chiral algebra was provided.

### 2.2 Deb, Meneghelli, Rastelli (2025/2026) — `arXiv:2503.05975`
- **Title:** *The Nilpotency Index for 4d $\mathcal{N}=2$ SCFTs*
- **URL:** https://arxiv.org/abs/2503.05975 (v2; JHEP 12 (2026) 092; full LaTeX source `sections/Sresults.tex` inspected directly).
- **Established claims:**
  - Defined the nilpotency index $\mathfrak{n}(\mathcal{T})$ as the smallest positive integer $n$ such that $[T]^n = 0$ in Zhu's $C_2$ algebra $R_{\mathbb{V}} = \mathbb{V}/C_2(\mathbb{V})$, and formulated two structural conjectures: (1) Rank conjecture $\mathfrak{n}(\mathcal{T}) \ge \operatorname{rank}(\mathcal{T}) + 1$ (so $\mathfrak{n} \ge 2$ at rank 1); (2) RG monotonicity conjecture $\mathfrak{n}(\mathcal{T}_{\mathrm{IR}}) \le \mathfrak{n}(\mathcal{T}_{\mathrm{UV}})$ along $\mathcal{N}=2$ RG flows.
  - Analyzed the frozen $\mathrm{IV}^*_{Q=1}$ candidate VOAs at $c_{2d} = -12 c_{4d} = -25/2$:
    - Ruled out the Virasoro VOA and $\mathcal{W}(2,7)$ at $c = -25/2$ as **not $C_2$-cofinite** (incompatible with the Higgs-branch conjecture for a Higgsless theory, which demands a $C_2$-cofinite / lisse VOA).
    - Identified the two $C_2$-cofinite logarithmic candidates: the $(1,4)$ triplet algebra $\mathcal{W}(4)$ (strong generators of weights $2, 7, 7, 7$) and the $(1,4)$ doublet algebra $\mathcal{A}(4)$ (strong generators $T, L, \tilde{L}$ of weights $2, 5/2, 5/2$).
    - Recorded the exact vacuum characters $\chi_{\mathcal{W}(4)}(q) = \chi^{\Lambda}_{1,4}(q)$ and $\chi_{\mathcal{A}(4)}(q) = \chi^{\Lambda}_{1,4}(q) + \chi^{\Pi}_{1,4}(q) = 1 + q^2 + 2q^{5/2} + q^3 + 2q^{7/2} + 2q^4 + \dots$ and noted that **both** reproduce $a_{4d} = 55/48$ via a chiral-weight $h = -5/16$ contribution in their modular $S$-transforms (corresponding to $e^{-\frac{4\pi i}{\tau}(c_{4d}-a_{4d})}$ with $c_{\mathrm{eff}} = 48(c_{4d}-a_{4d}) = -5$, which is *not* the minimum chiral weight $h_{\min} = -9/16$ because $c_{4d} - a_{4d} < 0$).
    - Stated (Footnote in `Sresults.tex`) that $\chi_{\mathcal{W}(4)}$ satisfies a 9th-order $SL(2,\mathbb{Z})$ MLDE while $\chi_{\mathcal{A}(4)}$ satisfies a 3rd-order twisted MLDE whose $S$-conjugate MLDE contains $h = -5/16$ (without printing explicit MLDE coefficients).
    - Exhibited the $L\tilde{L}$ OPE of $\mathcal{A}(4)$ and the level-6 null vector $T^3 + \frac{15}{2} L'\tilde{L} - \frac{15}{4} L\tilde{L}' - \frac{3}{4} T T'' - \frac{1}{16} T^{(4)} = 0$, establishing $\mathfrak{n}(\mathcal{A}(4)) = 3$.
    - Found no null vector of the required form in $\mathcal{W}(4)$ up to level 8, establishing $\mathfrak{n}(\mathcal{W}(4)) > 4$.
    - Computed $\mathfrak{n}(\mathbb{C}^3/\mathbb{Z}_4) = 4$ for the rank-one $\mathcal{N}=3$ $\mathbb{C}^3/\mathbb{Z}_4$ parent theory; under the RG monotonicity conjecture along $\mathbb{C}^3/\mathbb{Z}_4 \to \mathrm{IV}^*_{Q=1}$, $\mathcal{A}(4)$ ($\mathfrak{n}=3 \le 4$) is compatible whereas $\mathcal{W}(4)$ ($\mathfrak{n}>4$) violates it.
- **What remained open:**
  - Existence of the 4d $\mathrm{IV}^*_{Q=1}$ SCFT was not established, and the preference for $\mathcal{A}(4)$ over $\mathcal{W}(4)$ rested on the unproven RG monotonicity conjecture rather than a direct Schur-index computation.

### 2.3 Chen, Deb, Rastelli (2026) — `arXiv:2607.08813`
- **Title:** *Higgsless Lagrangian SCFTs and Strongly Finite VOAs*
- **URL:** https://arxiv.org/abs/2607.08813 (v2; full LaTeX source `v2_new.tex` and `bibliref.bib` inspected directly).
- **Established claims:**
  - Systematic classification of Higgsless 4d $\mathcal{N}=2$ SCFTs and their associated strongly finite ($C_2$-cofinite) VOAs, highlighting an ADE pattern of logarithmic VOAs $W_{\sqrt{p}P(\mathfrak{g})}$ (for $\mathfrak{g}=A_1$ and even $p$, $W_{\sqrt{p}P(A_1)} \cong \mathcal{A}(p)$).
  - Placed $\mathcal{A}(4)$ as the isolated rank-one Higgsless logarithmic VOA corresponding to $\mathrm{IV}^*_{Q=1}$ alongside the infinite $(A_2, D_{3m+1}) \leftrightarrow \mathcal{A}(4m+2)$ family of Jiang (`arXiv:2609.02437`).
  - Discussed Jiang's integrality criterion: non-rational (logarithmic) strongly finite VOAs arise from Higgsless 4d $\mathcal{N}=2$ SCFTs whose Coulomb-branch spectrum contains integer scaling dimensions (here $\Delta_u = 3 \in \mathbb{Z}$).
  - Cited `arXiv:2610.09504` (`Jiang:2026frozen`) for the $\mathcal{N}=1$ gauging construction of $\mathrm{IV}^*_{Q=1}$ and noted the subtlety of high-temperature asymptotics when $c_{4d} - a_{4d} < 0$.
- **What remained open:**
  - Did not independently compute the superconformal index or Schur index of Jiang's gauged theory.

### 2.4 Jiang (Sept 2026) — `arXiv:2609.02437`
- **Title:** *An Infinite Family of Non-Rational VOAs from Strongly Coupled 4d Higgsless SCFTs*
- **URL:** https://arxiv.org/abs/2609.02437 (v3; metadata and abstract retrieved via arXiv API).
- **Established claims:**
  - Identified the chiral algebras of the $(A_2, D_{3m+1})$ Argyres–Douglas Higgsless SCFTs with the logarithmic doublet algebras $\mathcal{A}(4m+2)$ (starting with $(A_2, D_4) \leftrightarrow \mathcal{A}(6)$ of Buican–Nishinaka, `arXiv:1603.00887`), where the doublet generator conformal weight $h_{2,1} = (3p-2)/4 = 3m+1$ is an integer.
  - Formulated the Coulomb-branch integrality criterion linking integer $\Delta_u$ to non-rational (logarithmic) $C_2$-cofinite VOAs.

### 2.5 Jiang (Oct 2026) — `arXiv:2610.09504`
- **Title:** *Emergent $\mathcal{N}=3$ and Frozen $\mathcal{N}=2$ SCFTs from $\mathcal{N}=1$ Gauge Theory*
- **URL:** https://arxiv.org/abs/2610.09504 (v1; full LaTeX source `N=1_Lag_N=3_SCFT_arxiv_v1.tex` and `ref.bib` inspected directly).
- **Established claims:**
  - Constructed an explicit 3-node $\mathcal{N}=1$ $SU(2)^3$ quiver gauge theory with 12 chiral multiplet species and a 7-term superpotential (Eq. 268) flowing to the rank-one $\mathcal{N}=3$ $\mathbb{Z}_3$ S-fold SCFT ($a = c = 5/4$), with manifest $U(1)_V \times U(1)_H$ flavor symmetry enhancing in the IR to $U(1)_V \times SU(2)_H$ (the Cartan $U(1)_H$ inside $SU(2)_H$).
  - Computed the full 4-fugacity superconformal index $\mathcal{I}(\tau, \rho, \sigma, \xi) = \sum_{n=0}^{\infty} C_n(\rho, \sigma, \xi)\tau^n$ (reporting exact explicit polynomials $C_0, \dots, C_{20}$ in Appendix A, with $C_n$ stated to have been computed to $n \le 60$), closed-form Schur index Eq. (525), Macdonald index Eq. (538), and analytic Coulomb index in Appendix B.
  - **Section 4 (Frozen $\mathrm{IV}^*_{Q=1}$ proposal):** Proposed realizing the frozen rank-one $\mathrm{IV}^*_{Q=1}$ SCFT via $\mathcal{N}=1$ gauging of the emergent $SU(2)_H$ symmetry of $\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}$ coupled to one fundamental chiral doublet $\Phi \in \mathbf{2}$ (required to cancel the Witten global $SU(2)$ anomaly because $k_{SU(2)_H} = 5$ is odd):
    $$\mathcal{T}_{\mathrm{IV}^*_{Q=1}} \;\longleftarrow\; \left(\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3} \oplus \mathbf{2}\right) \big/_{\mathcal{N}=1} SU(2)_{\mathrm{diag}}.$$
  - Showed via $a$-maximization that the gauged theory has a unique local maximum reproducing $a = 55/48$ and $c = 25/24$ with $R_\Phi = 1/3$.
- **What remained open in `arXiv:2610.09504`:**
  - The gauged superconformal index, the Evtikhiev $\mathcal{N}=1 \to \mathcal{N}=2$ supercurrent check, the Coulomb/Hall–Littlewood/Macdonald limits, and the Schur-limit comparison against $\chi_{\mathcal{A}(4)}(q)$ vs. $\chi_{\mathcal{W}(4)}(q)$ were **not included** in `2610.09504` (deferred to `Jiang2026`, *"in preparation"*, which has not yet appeared on arXiv as of Dec 2026).
  - Non-perturbative proof that no accidental IR symmetries emerge along the RG flow (for either the 3-node UV quiver or the 4th emergent-$SU(2)_H$ gauging) remains open.

### 2.6 Benvenuti (Dec 2026) — `arXiv:2612.28698`
- **Title:** *$\mathcal{N}=1$ Lagrangians with supersymmetry enhancement for D-type conformal matter on a torus*
- **URL:** https://arxiv.org/abs/2612.28698 (v1; `sections/introduction.tex` inspected directly).
- **Established claims:**
  - Placed Jiang's `arXiv:2610.09504` gauging of $\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}$ explicitly in the category of **"gauging an emergent symmetry"**: in the 3-node $SU(2)^3$ UV quiver, only the Cartan $U(1)_H \subset SU(2)_H$ is manifest, while the full non-Abelian $SU(2)_H$ emerges at the IR $\mathcal{N}=3$ fixed point. Consequently, the gauging defines an IR gauging of the strongly coupled $\mathcal{N}=3$ theory (not a purely perturbative 4-node UV Lagrangian without first flowing to the $\mathcal{N}=3$ fixed point), although the superconformal index integral depends only on the Cartan fugacity $\xi$ and is therefore computable exactly from the 3-node index.

---

## 3. Additional Core References Verified in This Investigation

| Reference | arXiv / DOI | Role in PC-13567 |
|---|---|---|
| Beem, Lemos, Liendo, Peelaers, Rastelli, van Rees (2013/2015) | https://arxiv.org/abs/1312.5344 | 4d $\mathcal{N}=2$ SCFT / 2d VOA correspondence; $c_{2d} = -12 c_{4d}$; Schur multiplet dictionary ($\hat{\mathcal{B}}_R, \hat{\mathcal{C}}_{R(j_1,j_2)}, \mathcal{D}_{R(0,j_2)}, \bar{\mathcal{D}}_{R(j_1,0)}$). |
| Gadde, Rastelli, Razamat, Yan (2011) | https://arxiv.org/abs/1110.3740 | Full 4d $\mathcal{N}=2$ superconformal index $(p,q,t)$, Macdonald, Schur, Coulomb, and Hall–Littlewood limits; exact short-multiplet index formulas. |
| Di Pietro, Komargodski (2014) | https://arxiv.org/abs/1407.6061 | High-temperature Cardy asymptotics of 4d supersymmetric indices controlled by $c_{4d} - a_{4d}$. |
| Arabi Ardehali (2015); Arabi Ardehali, Martone, Murthy (2023) | https://arxiv.org/abs/1512.03376; https://arxiv.org/abs/2308.13598 | High-temperature asymptotics of Schur indices when $c_{4d} - a_{4d} < 0$; explanation of why $c_{\mathrm{eff}} = 48(c_{4d}-a_{4d})$ need not correspond to the minimal chiral weight $h_{\min}$. |
| Evtikhiev (2017) | https://arxiv.org/abs/1708.08307 | Reduced superconformal index criterion for $\mathcal{N}=1 \to \mathcal{N}=2$ (and $\mathcal{N}=3$) supersymmetry enhancement via the $+t(p+q)$ extra supercurrent term. |
| Maruyoshi, Song (2016); Agarwal, Maruyoshi, Song (2016) | https://arxiv.org/abs/1606.05632; https://arxiv.org/abs/1610.05311 | Prototype $\mathcal{N}=1$ Lagrangian RG flows with IR supersymmetry enhancement to non-Lagrangian $\mathcal{N}=2$ SCFTs. |
| Buican, Nishinaka (2016) | https://arxiv.org/abs/1603.00887 | Chiral algebra of $(A_2, D_4)$ identified with the $p=6$ doublet algebra $\mathcal{A}(6)$ ($c_{2d}=-24$). |
| Nishinaka, Tachikawa (2016); Bonetti, Meneghelli, Rastelli (2018) | https://arxiv.org/abs/1602.01503; https://arxiv.org/abs/1810.03612 | Chiral algebra and free-field realization of rank-one $\mathcal{N}=3$ S-fold SCFTs including $\mathbb{Z}_3$ and $\mathbb{Z}_4$. |
| Fuchs, Hwang, Semikhatov, Tipunin (2003); Feigin, Gainutdinov, Semikhatov, Tipunin (2005/2007) | https://arxiv.org/abs/hep-th/0306274; https://arxiv.org/abs/hep-th/0504093; https://arxiv.org/abs/0705.2471 | Exact characters, free-field realizations, and modular $S$-transformations of $(1,p)$ triplet $\mathcal{W}(p)$ and doublet $\mathcal{A}(p)$ logarithmic VOAs. |
| Adamović, Milas (2008, 2010, 2013) | https://arxiv.org/abs/0707.1857; https://arxiv.org/abs/1006.5134; https://arxiv.org/abs/1212.6771 | Rigorous proof of $C_2$-cofiniteness (lisse property) of $\mathcal{W}(p)$ and $\mathcal{A}(p)$ and structure of Zhu's algebra. |
| Intriligator, Wecht (2003) | https://arxiv.org/abs/hep-th/0304128 | Exact 4d $\mathcal{N}=1$ $a$-maximization determining the IR superconformal $U(1)_R$ symmetry. |

---

## 4. Summary of Gaps Directly Addressed by Our Independent Computation

Comparing the published literature against the exact open questions of PC-13567 reveals five concrete calculations that were either unpublished or stated without explicit derivation, all of which we resolve independently in `verify_pc13567.py` and `report.md`:
1. **Direct computation of the gauged superconformal index** of $\left(\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}\oplus\mathbf{2}\right)/_{\mathcal{N}=1} SU(2)_{\mathrm{diag}}$ through $\tau^{14}$, its reduced index, Evtikhiev $\mathcal{N}=1\to\mathcal{N}=2$ supercurrent check, and full $\mathcal{N}=2$ anomaly polynomial match.
2. **Direct Schur, Macdonald, Coulomb, and Hall–Littlewood limits** of the gauged index, decisively selecting $\mathcal{A}(4)$ over $\mathcal{W}(4)$, Virasoro, and $\mathcal{W}(2,7)$, and resolving the 4d spin-statistics / multiplet identification ($\mathcal{D}_{1(0,1/2)} \oplus \bar{\mathcal{D}}_{1(1/2,0)}$ with $(-1)^F = +1$, all-positive $\chi^\Lambda_{1,4} + \chi^\Pi_{1,4}$).
3. **Explicit construction and verification of the unique monic 3rd-order $\Gamma^0(2)$ twisted MLDE** for $\mathcal{A}(4)$ (and its $S$-conjugate $\Gamma_0(2)$ MLDE with double root $h = -5/16$) and the **unique monic 9th-order $SL(2,\mathbb{Z})$ MLDE** for $\mathcal{W}(4)$, verified through $q^{35}$ with zero mismatches.
4. **First-principles free-boson algebraic proof** of the $L\tilde{L}$ OPE, level-5 identity, exact level-6 null vector ($[T]^3 = 0$), and level-4 independence ($[T]^2 \neq 0$) proving $\mathfrak{n}(\mathcal{A}(4)) = 3$.
5. **Rigorous delineation of what is proved vs. what remains conditional** (absence of accidental IR symmetries along the two-stage RG flow with emergent $SU(2)_H$ gauging, and all-orders equivalence beyond $q^4$).
