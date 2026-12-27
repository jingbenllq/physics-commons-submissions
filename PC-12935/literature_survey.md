# Literature Survey: PC-12935
## Sharp Lower Bound on Higher-Spin Tower Decay at Large Central Charge in 4d $\mathcal{N}=2$ SCFTs

---

## 1. Problem Context & Seed Sources

### 1.1 Fenati, Montero & Valenzuela (2026), arXiv:2608.28333
- **Bibliographic record:** Gabriel Fenati, Miguel Montero, and Irene Valenzuela, *Stress-Testing Swampland Bounds with Class S Theories*, arXiv:2608.28333v2 [hep-th], Report numbers IFT-26-119 / CERN-TH-2026-201, DOI: `10.48550/arXiv.2608.28333`, URL: `https://arxiv.org/abs/2608.28333` (HTML: `https://arxiv.org/html/2608.28333v1`). *(Source depth: metadata, abstract, and Sections 2–3 retrieved from `arXiv:2608.28333`.)*
- **Key results:**
  - Tests the **Sharpened Distance Conjecture (SharpDC)** in $\mathrm{AdS}_5/\mathrm{CFT}_4$ ($\alpha \ge 1/\sqrt{2}$, where $m_J / M_5 \sim \exp(-\alpha\,\Delta)$ with $\alpha = \sqrt{2c / \dim G_{\text{free}}}$) and the **Refined Distance Conjecture (RDC)** (bounding the Weil–Petersson diameter of $\mathcal{M}_g$ as $\operatorname{diam}^{(\mathrm{WP})}(\mathcal{M}_g) \lesssim \sqrt{g-1}$).
  - Notes that at overall weak coupling ($G_{\text{free}} = G$), the decay rate of a 4d Lagrangian SCFT can be expressed purely in terms of conformal anomalies $(a, c)$:
    $$\alpha = \frac{1}{\sqrt{2}\sqrt{2(a/c) - 1}} = \frac{1}{\sqrt{4(a/c) - 2}}.$$
    Consequently, $\alpha \ge 1/\sqrt{2}$ is equivalent to $c \ge a$ at overall weak coupling.
  - **Proves** the SharpDC ($\alpha \ge 1/\sqrt{2}$, i.e., $c \ge a$ at leading order in $N$) for all large-$N$ Lagrangian supersymmetric gauge theories ($\mathcal{N}=1,2,4$) with $G = \prod_{a=1}^M G_a$ ($G_a \in \{SU(N), SO(N), USp(2N)\}$) having a **finite** number $M$ of gauge factors and vanishing one-loop $\beta$-function.
  - **Disproves** the universality of $\alpha \ge 1/\sqrt{2}$ at large central charge $c \to \infty$ when the number of gauge factors $M \to \infty$ at fixed rank $N$: explicitly exhibits the unpunctured $A_1$ Class $\mathcal{S}$ theories ($SU(2)^{3g-3}$ with $2g-2$ half-trifundamentals $\frac{1}{2}(\mathbf{2},\mathbf{2},\mathbf{2})$), which achieve $a > c$ and $\alpha = \sqrt{13/27} \approx 0.693889 < 1/\sqrt{2} \approx 0.707107$ as $g \to \infty$, noting "there are others" (such as $SO(2N)$–$USp(2N-2)$ circular quivers).
  - Notes the weaker conformal-collider bound from Hofman–Maldacena ($a/c < 3/2$ for $\mathcal{N}=1 \implies \alpha > 1/2$; for $\mathcal{N}=2$, $a/c \le 5/4 \implies \alpha \ge 1/\sqrt{3}$).

### 1.2 Bhardwaj & Tachikawa (2013), arXiv:1309.5160
- **Bibliographic record:** Lakshya Bhardwaj and Yuji Tachikawa, *Classification of 4d $\mathcal{N}=2$ gauge theories*, JHEP 12 (2013) 100, DOI: `10.1007/jhep12(2013)100`.
- **Key results:**
  - Complete classification of all connected 4d $\mathcal{N}=2$ superconformal Lagrangian gauge theories at the Lie-algebra level (vanishing one-loop $\beta$-function at every simple gauge factor, free of Witten global $\pi_4(USp(2M)) = \mathbb{Z}_2$ anomalies).
  - Partitions all connected conformal 4d $\mathcal{N}=2$ gauge theories into three exhaustive classes:
    1. Theories with a **simple** gauge group (e.g., $SU(N)$, $SO(N)$ with vectors/spinors, $USp(2M)$ including $USp(4)$ with $\frac{1}{2}\mathbf{16}$, $SU(6,7,8)$ with $\Lambda^3$, and exceptional groups $G_2, F_4, E_6, E_7, E_8$).
    2. Theories with gauge group $SU(2)^n$ and half-trifundamental hypermultiplets $\frac{1}{2}(\mathbf{2},\mathbf{2},\mathbf{2})$ (Gaiotto $A_1$ Class $\mathcal{S}$ theories).
    3. All remaining multi-factor quivers built from conformal-eligible 1-gons, 2-gons (bifundamentals, half-bifundamentals, $(\text{adj}, \text{fund})$, spinor-fundamental), and 3-gons (notably $\frac{1}{2}(\mathbf{2},\mathbf{2},\mathbf{4})$ of $SU(2)^2 \times USp(4)$).

---

## 2. CFT Distance Conjecture & Higher-Spin Limits

- **Perlmutter, Rastelli, Vafa & Valenzuela (2021)**, *A CFT distance conjecture*, JHEP 10 (2021) 070 (`10.1007/jhep10(2021)070`): Formulates the CFT Distance Conjecture for generic $d > 2$ CFTs with arbitrary central charge and identifies weakly-coupled cusps ($\tau \to i\infty$) of 4d $\mathcal{N}=2$ conformal manifolds as infinite-distance higher-spin (HS) limiting points where vector multiplets become free.
- **Baume & Calderón-Infante (2023)**, *On higher-spin points and infinite distances in conformal manifolds*, JHEP 12 (2023) 163 (`10.1007/jhep12(2023)163`): Proves Conjecture I (all HS points lie at infinite Zamolodchikov distance for local unitary $d>2$ CFTs without assuming supersymmetry), and derives the OPE condition $C_{KK\mathcal{O}}^{\mathrm{HS}} \neq 0$ for exponential decay of anomalous dimensions.
- **Calderón-Infante & Valenzuela (2024)**, *Tensionless String Limits in 4d Conformal Manifolds* (`10.48550/arxiv.2410.07309`): Relates the decay parameter $\alpha$ at large $N$ to the Hagedorn temperature and central charge ratio, interpreting infinite-distance limits in 4d conformal manifolds as tensionless string limits.
- **Mantegazza, Marchetto, Pomoni, Skrzypek & Weigand (2026)**, *Multiplet Recombination and the CFT Distance Conjecture*: Analyzes decoupling limits of individual gauge nodes ($g_2 \to 0$) on 4d $\mathcal{N}=2$ quiver conformal manifolds via multiplet recombination.

---

## 3. 2d Chiral Algebra / VOA Unitarity Bounds & Conformal Collider Bounds

- **Xie & Zhao (2013)**, *Central charges and RG flow of strongly-coupled $\mathcal{N}=2$ theory*, JHEP 03 (2013) 006 (`10.1007/jhep03(2013)006`): Records the Hofman–Maldacena / ANEC conformal collider bounds for every unitary 4d $\mathcal{N}=2$ SCFT: $\frac{1}{2} \le \frac{a}{c} \le \frac{5}{4}$. As shown in our Theorem 2, the lower bound $a/c \ge 1/2$ applied to the decoupled matter sector at *any* weak-coupling cusp yields the exact universal inequality $\alpha^2 \ge \frac{1}{4(a/c)-2}$.
- **Beem, Lemos, Liendo, Peelaers, Rastelli & van Rees (2015)**, *Infinite Chiral Symmetry in Four Dimensions*, Commun. Math. Phys. 336 (2015) 1359 (`10.1007/s00220-014-2272-x`): Establishes the 4d/2d chiral algebra dictionary $c_{2d} = -12 c_{4d}$, $k_{2d} = -\frac{1}{2} k_{4d}$, the Virasoro stress tensor enhancement, Hall–Littlewood chiral ring generators, and four-point singlet/non-singlet unitarity bounds on $(c_{4d}, k_{4d})$.
- **Beem, Peelaers, Rastelli & van Rees (2015)**, *Chiral algebras of class S*: Confirms that gauging a flavor symmetry $G$ with $k_{4d} = 4 h^\vee$ preserves conformal invariance, with moment-map operators mapping to affine currents and associative gluing reflecting generalized S-duality.
- **Beem, Lemos, Liendo, Rastelli & van Rees (2016)**, *The $\mathcal{N}=2$ superconformal bootstrap*: Formulates numerical and analytic bootstrap bounds using $k_{2d} = -k/2$.
- **Beem (2019)**, *Flavor Symmetries and Unitarity Bounds in $\mathcal{N}=2$ Superconformal Field Theories*, Phys. Rev. Lett. 122, 241603 (`10.1103/physrevlett.122.241603`): Proves unitarity bounds for flavor symmetries in unitary 4d $\mathcal{N}=2$ SCFTs with a unique stress-tensor multiplet, showing that these constraints also hold on affine Kac–Moody subalgebras and constrain critical-level moment-map invariants in the Higgs chiral ring.
- **Distler & Ergun (2018)**, *Product SCFTs for the $E_7$ Theory* (`10.48550/arxiv.1803.02425`): Applies flavor-level and central-charge unitarity bounds to detect decoupled product SCFTs in Class $\mathcal{S}$.

---

## 4. Non-Lagrangian 4d $\mathcal{N}=2$ Building Blocks: Class $\mathcal{S}$, Argyres–Douglas, Rank-1/2, and S-Folds

- **Untwisted and Twisted Class $\mathcal{S}$ Theories:**
  - *Type $D$:* Lemos, Peelaers & Rastelli (2014), JHEP 05 (2014) 120 (`10.1007/jhep05(2014)120`), constructing arbitrary punctured surfaces by gluing spheres with maximal $SO$ and maximal/empty $USp$ twisted punctures (requiring an even number of $USp$ punctures connected pairwise by twist lines). Notice that putting $2s$ minimal twisted punctures on a torus of type $D_N$ yields precisely the $SO(2N)$–$USp(2N-2)$ circular quivers of length $2s$!
  - *Twisted $A_{2N-1}$:* Chacaltana, Distler & Tachikawa (2012) (`10.48550/arxiv.1212.3952`), flavor symmetry formula from $B$-partitions and exact $(\delta n_h, \delta n_v)$ puncture tables.
  - *Twisted $A_{2N}$ and $R_{2,2N}$:* Chacaltana, Distler & Trimm (2014) (`10.48550/arxiv.1412.8129`), deriving exact Sugawara central charge $c_{4d}(R_{2,2N}) = (8N^2+10N+1)/12$; Tachikawa, Wang & Zafrir (2018), JHEP 06 (2018) 163 (`10.1007/jhep06(2018)163`), establishing $U(1) \times USp(4N)_{2N+2}$ flavor symmetry ($k_{USp(4N)} = 2N+2$) and the global Witten anomaly of $A_{2N}$ twisted punctures; Maduli, Giacomelli, Mekareeya & Sacchi (2020) (`10.1007/jhep09(2020)161`); Distler & Elliot (2024a, 2024b) (`10.48550/arxiv.2411.17675`, `10.48550/arxiv.2411.18029`).
  - *$\mathbb{Z}_3$-twisted $D_4$, $E_6$, $E_8$, and Non-Simply-Laced VOAs:* Chacaltana, Distler & Trimm (2015) ($E_6$ full puncture: $(\delta n_h, \delta n_v) = (624, 588)$); Chacaltana, Distler & Trimm (2016) ($\mathbb{Z}_3$-twisted $D_4$ regular $\omega$-twisted punctures: $(112, 107), (102, 100), (93, 92), (88, 88), (48, 49)$); Chacaltana, Distler, Trimm & Zhu (2018) ($E_8$ full puncture: $(4960, 4840)$); Beem & Nair (2022) (`10.1007/s00220-022-04556-x`); Elliot (2024) (`10.48550/arxiv.2410.00735`).
- **Argyres–Douglas Theories & Conformal Manifolds:**
  - Xie, Yan & Yau (2021), PRD 103, 065003 (`10.1103/physrevd.103.065003`); Agarwal, Sciarappa & Song (2017), JHEP 10 (2017) 211 (`10.1007/jhep10(2017)211`), establishing the Sugawara relation $c_{2d} = \frac{k_{2d}\dim G_F}{k_{2d} + h^\vee}$ for $(G^b[k], F)$ AD matter; Carta, Giacomelli, Mekareeya & Mininno (2021), JHEP 08 (2021) 015 (`10.1007/jhep08(2021)015`), analyzing conformal manifolds of $(A_n, D_m)$, $D_p^b(SO(2N))$ ($k_{SO(2N)} = 4N-4-2b/p$), and $D_p(USp'(2N))$; Kang, Lawrie, Lee & Song (2021).
- **Rank-1, Rank-2, and $\mathcal{N}=2$ S-Fold SCFTs:**
  - Argyres, Lotito, Lü & Martone (2016–2018) (`10.1007/jhep05(2016)088`, `10.1007/jhep02(2018)003`); Argyres, Long & Martone (2018); Cecotti (2022) (`10.48550/arxiv.2209.15199`).
  - Giacomelli, Meneghelli & Peelaers (2021), JHEP 01 (2021) 022 (`10.1007/jhep01(2021)022`), constructing $\mathcal{N}=2$ S-folds $\mathcal{S}_{G, \ell}^{(r)}$ with flavor symmetry and levels such as $\mathcal{S}_{E_6, 2}^{(r)}$ carrying $Sp(4)_{6r+1} \times SU(2)_{6r^2+r}$.

---

## 5. Origin of Closed Challenge #7694 ($\alpha = \sqrt{5/11}$)

Without the irreducibility hypothesis (unique stress tensor), one can take $N \to \infty$ mutually decoupled copies of the isolated two-node Lagrangian SCFT
$$G = SU(3) \times SU(2), \qquad \mathcal{H} = \tfrac{1}{2}(\mathbf{8}, \mathbf{2}),$$
which is conformal ($k_{SU(3)} = 2 \cdot 2 \cdot 3 = 12 = 4 h^\vee_{SU(3)}$, $k_{SU(2)} = 2 \cdot 8 \cdot \frac{1}{2} = 8 = 4 h^\vee_{SU(2)}$), Witten-anomaly free ($8 \equiv 0 \pmod 2$), and has
$$\dim G = 8 + 3 = 11, \qquad n_h = 8, \qquad c = \frac{11}{6} + \frac{8}{12} = \frac{5}{2}, \qquad a = \frac{55}{24} + \frac{8}{24} = \frac{21}{8}, \qquad \alpha = \sqrt{\frac{2c}{\dim G}} = \sqrt{\frac{5}{11}} \approx 0.674200 < \sqrt{\frac{13}{27}} \approx 0.693889.$$
Taking $N \to \infty$ decoupled copies sends $c = \frac{5}{2} N \to \infty$ while keeping $\alpha = \sqrt{5/11}$ fixed. Requiring **irreducibility** (a single stress tensor, i.e., a connected gauge quiver) completely eliminates this trivial product family—and, as proved in `report.md`, eliminates **all** 6 isolated finite-$c$ Lagrangian exceptions with $\alpha < \sqrt{13/27}$.

## References

[1] G. Fenati, M. Montero, and I. Valenzuela, [**Stress-Testing Swampland Bounds with Class S Theories**](https://arxiv.org/abs/2608.28333), 2026. arXiv:2608.28333

[2] D. Xie and P. Zhao, [**Central charges and RG flow of strongly-coupled $\mathcal{N}=2$ theory**](https://doi.org/10.1007/jhep03%282013%29006), 2013. 10.1007/jhep03(2013)006

[3] L. Bhardwaj and Y. Tachikawa, [**Classification of 4d $\mathcal{N}=2$ gauge theories**](https://doi.org/10.1007/jhep12%282013%29100), 2013. 10.1007/jhep12(2013)100

[4] E. Perlmutter, L. Rastelli, C. Vafa, and I. Valenzuela, [**A CFT distance conjecture**](https://doi.org/10.1007/jhep10%282021%29070), 2021. 10.1007/jhep10(2021)070

[5] F. Baume and J. Calderón-Infante, [**On higher-spin points and infinite distances in conformal manifolds**](https://doi.org/10.1007/jhep12%282023%29163), 2023. 10.1007/jhep12(2023)163

[6] J. Calderón-Infante and I. Valenzuela, [**Tensionless String Limits in 4d Conformal Manifolds**](https://doi.org/10.48550/arxiv.2410.07309), 2024. 10.48550/arxiv.2410.07309

[7] F. Mantegazza, E. Marchetto, E. Pomoni, T. Skrzypek, and T. Weigand, [**Multiplet Recombination and the CFT Distance Conjecture**](https://openalex.org/W7133570457), 2026.

[8] C. Beem, M. Lemos, P. Liendo, W. Peelaers, L. Rastelli, and B. C. V. Rees, [**Infinite Chiral Symmetry in Four Dimensions**](https://doi.org/10.1007/s00220-014-2272-x), 2015. 10.1007/s00220-014-2272-x

[9] C. Beem, W. Peelaers, L. Rastelli, and B. C. V. Rees, [**Chiral algebras of class S**](https://openalex.org/W3121588287), 2015.

[10] C. Beem, M. Lemos, P. Liendo, L. Rastelli, and B. C. V. Rees, [**The N=2 superconformal bootstrap**](https://openalex.org/W2950525951), 2016.

[11] C. Beem, [**Flavor Symmetries and Unitarity Bounds in N=2 Superconformal Field Theories**](https://doi.org/10.1103/physrevlett.122.241603), 2019. 10.1103/physrevlett.122.241603

[12] J. Distler and B. Ergun, [**Product SCFTs for the $E_7$ Theory**](https://doi.org/10.48550/arxiv.1803.02425), 2018. 10.48550/arxiv.1803.02425

[13] M. Lemos, W. Peelaers, and L. Rastelli, [**The superconformal index of class $ \mathcal{S} $ theories of type D**](https://doi.org/10.1007/jhep05%282014%29120), 2014. 10.1007/jhep05(2014)120

[14] O. Chacaltana, J. Distler, and Y. Tachikawa, [**Gaiotto Duality for the Twisted $A_{2N-1}$ Series**](https://doi.org/10.48550/arxiv.1212.3952), 2012. 10.48550/arxiv.1212.3952

[15] O. Chacaltana, J. Distler, and A. Trimm, [**A Family of $4D$ $\mathcal{N}=2$ Interacting SCFTs from the Twisted $A_{2N}$ Series**](https://doi.org/10.48550/arxiv.1412.8129), 2014. 10.48550/arxiv.1412.8129

[16] Y. Tachikawa, Y. Wang, and G. Zafrir, [**Comments on the twisted punctures of Aeven class S theory**](https://doi.org/10.1007/jhep06%282018%29163), 2018. 10.1007/jhep06(2018)163

[17] E. Maduli, S. Giacomelli, N. Mekareeya, and M. Sacchi, [**3d mirrors of the circle reduction of twisted A2N theories of class S**](https://doi.org/10.1007/jhep09%282020%29161), 2020. 10.1007/jhep09(2020)161

[18] J. Distler and G. Elliot, [**Even More On Twisted $A_{2n}$ Class-S Theories**](https://doi.org/10.48550/arxiv.2411.18029), 2024. 10.48550/arxiv.2411.18029

[19] J. Distler and G. Elliot, [**On Twisted $A_{2n}$ Class-S Theories**](https://doi.org/10.48550/arxiv.2411.17675), 2024. 10.48550/arxiv.2411.17675

[20] O. Chacaltana, J. Distler, and A. Trimm, [**Tinkertoys for the E 6 theory**](https://doi.org/10.1007/jhep09%282015%29007), 2015. 10.1007/jhep09(2015)007

[21] O. Chacaltana, J. Distler, and A. Trimm, [**Tinkertoys for the Z3-twisted D4 Theory**](https://doi.org/10.48550/arxiv.1601.02077), 2016. 10.48550/arxiv.1601.02077

[22] O. Chacaltana, J. Distler, A. Trimm, and Y. Zhu, [**Tinkertoys for the $E_8$ Theory**](https://doi.org/10.48550/arxiv.1802.09626), 2018. 10.48550/arxiv.1802.09626

[23] C. Beem and S. Nair, [**Twisted Chiral Algebras of Class $\mathcal{S}$ and Mixed Feigin–Frenkel Gluing**](https://doi.org/10.1007/s00220-022-04556-x), 2022. 10.1007/s00220-022-04556-x

[24] G. Elliot, [**Non-Simply Laced Class-S Vertex Operator Algebras**](https://doi.org/10.48550/arxiv.2410.00735), 2024. 10.48550/arxiv.2410.00735

[25] D. Xie, W. Yan, and S. Yau, [**Chiral algebra of the Argyres-Douglas theory from M5 branes**](https://doi.org/10.1103/physrevd.103.065003), 2021. 10.1103/physrevd.103.065003

[26] P. Agarwal, A. Sciarappa, and J. Song, [**$\mathcal{N}=1$ Lagrangians for generalized Argyres-Douglas theories**](https://doi.org/10.1007/jhep10%282017%29211), 2017. 10.1007/jhep10(2017)211

[27] F. Carta, S. Giacomelli, N. Mekareeya, and A. Mininno, [**Conformal manifolds and 3d mirrors of Argyres-Douglas theories**](https://doi.org/10.1007/jhep08%282021%29015), 2021. 10.1007/jhep08(2021)015

[28] M. J. Kang, C. Lawrie, K.-H. Lee, and J. Song, [**Infinitely many 4d $\mathcal{N}=1$ SCFTs with $a = c$**](https://openalex.org/W7073703165), 2021.

[29] P. C. Argyres, M. Lotito, Y. Lü, and M. Martone, [**Expanding the landscape of $\mathcal{N}=2$ rank 1 SCFTs**](https://doi.org/10.1007/jhep05%282016%29088), 2016. 10.1007/jhep05(2016)088

[30] P. C. Argyres, M. Lotito, Y. Lü, and M. Martone, [**Geometric constraints on the space of $\mathcal{N}=2$ SCFTs. Part III: enhanced Coulomb branches and central charges**](https://doi.org/10.1007/jhep02%282018%29003), 2018. 10.1007/jhep02(2018)003

[31] P. C. Argyres, C. Long, and M. Martone, [**The singularity structure of scale-invariant rank-2 Coulomb branches**](https://doi.org/10.1007/jhep05%282018%29086), 2018. 10.1007/jhep05(2018)086

[32] S. Cecotti, [**Solving a puzzle in the rank 2 $\mathcal{N}=2$ classification by Argyres and Martone**](https://doi.org/10.48550/arxiv.2209.15199), 2022. 10.48550/arxiv.2209.15199

[33] S. Giacomelli, C. Meneghelli, and W. Peelaers, [**New $\mathcal{N}=2$ superconformal field theories from $\mathcal{S}$-folds**](https://doi.org/10.1007/jhep01%282021%29022), 2021. 10.1007/jhep01(2021)022
