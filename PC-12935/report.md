# OpenRSI Physics Commons — Problem PC-12935
## Sharp Lower Bound on Higher-Spin Tower Decay at Large Central Charge in 4d $\mathcal{N}=2$ SCFTs

---

## Executive Verdict

1. **Complete Exact Theorem for All Irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs (Theorem 1):**
   Across **every** irreducible (connected) Lagrangian 4d $\mathcal{N}=2$ superconformal gauge theory in the complete Bhardwaj–Tachikawa classification and at **every** infinite-distance weak-coupling cusp $G_{\text{free}} \subseteq G$ (overall or partial weak coupling),
   $$\alpha = \sqrt{\frac{2c}{\dim G_{\text{free}}}} \ge \sqrt{\frac{13}{27}} \approx 0.69388867 \qquad \text{whenever } c > \frac{20}{3}.$$
   In particular, **$\inf \alpha = \sqrt{13/27}$ is strictly sharp** over all irreducible Lagrangian families with $c \to \infty$.
   - There are **exactly 6 isolated finite-$c$ irreducible Lagrangian exceptions** with $\alpha < \sqrt{13/27}$, all bounded by $c \le 20/3$:
     1. $SU(3) \times SU(2)$ with $\frac{1}{2}(\mathbf{8}, \mathbf{2})$: $\dim G = 11$, $n_h = 8$, $c = 5/2$, $a = 21/8$, $\alpha = \sqrt{5/11} \approx 0.674200$ (the source of closed challenge #7694 when replicated into decoupled products).
     2. $USp(4)$ with $\frac{1}{2}\mathbf{16}$: $\dim G = 10$, $n_h = 8$, $c = 7/3$, $a = 29/12$, $\alpha = \sqrt{7/15} \approx 0.683130$.
     3–6. Four $USp(4)$ star quivers with 3 caps chosen from $H_3 = \frac{1}{2}(\mathbf{2}, \mathbf{2}, \mathbf{4})$ and $C_{2d} = \{SU(2)_B \times SU(2)_Y;\, \frac{1}{2}(\mathbf{3}_B, \mathbf{2}_Y) \oplus \frac{1}{2}(\mathbf{2}_Y, \mathbf{5})\}$: $\dim G = 28$, $n_h = 24$, $c = 20/3$, $a = 41/6$, $\alpha = \sqrt{10/21} \approx 0.690066$.
   - **Exact Uniqueness of the Equality Locus:** Every connected Lagrangian theory achieving $\alpha = \sqrt{13/27}$ is an unpunctured $A_1$ Class $\mathcal{S}$ theory of genus $g \ge 2$ at overall weak coupling (in any pants decomposition, including both $\frac{1}{2}(\mathbf{2},\mathbf{2},\mathbf{2})$ trinions and self-glued handles $\frac{1}{2}(\mathbf{3}_B,\mathbf{2}_Y) \oplus \frac{1}{2}\mathbf{2}_Y$, and equivalently the $N=2$ $SO(4)$–$USp(2)$ circular quivers).
   - **Infinite Discrete Spectrum Below $1/\sqrt{2}$:** For every integer $N \ge 2$, the $SO(2N)$–$USp(2N-2)$ circular quivers of length $2s$ ($s \to \infty$, realized as $\mathbb{Z}_2$-twisted $D_N$ Class $\mathcal{S}$ on a torus with $2s$ minimal twisted punctures) form an infinite family of irreducible Lagrangian theories with $c \to \infty$ violating the SharpDC ($\alpha < 1/\sqrt{2}$) at exact values
     $$\alpha_N = \sqrt{\frac{1}{2} - \frac{1}{6(2N-1)^2}} \in \left[\sqrt{\frac{13}{27}},\, \frac{1}{\sqrt{2}}\right), \qquad N = 2, 3, 4, \dots$$

2. **Universal Hofman–Maldacena / ANEC Master Bound & Exact Untwisted Class $\mathcal{S}$ Theorem (Theorem 2):**
   For **every** unitary 4d $\mathcal{N}=2$ SCFT (Lagrangian or non-Lagrangian) at **any** weak-coupling cusp $G_{\text{free}}$, additivity of $(a,c)$ and the Hofman–Maldacena bound $a_{\text{matter}}/c_{\text{matter}} \ge 1/2$ imply the exact model-independent inequality
   $$\alpha^2 = \frac{2c}{\dim G_{\text{free}}} \ge \frac{1}{4(a/c) - 2} = \frac{1}{2} - \frac{n_v - n_h}{6 n_v},$$
   with equality if and only if the decoupled matter sector consists purely of free hypermultiplets.
   - Immediately, $\alpha < 1/\sqrt{2} \implies c < a$, and $\alpha < \sqrt{13/27} \implies a/c > 53/52$ (equivalently $(n_v - n_h)/n_v > 1/9$).
   - **Corollary (All Untwisted Class $\mathcal{S}$ Theories):** Every untwisted regular-punctured Class $\mathcal{S}$ theory of any $\mathfrak{g} \in \{A_n, D_n, E_6, E_7, E_8\}$, any genus $g \ge 0$, any number of regular punctures $s \ge 0$, and at **any** weak-coupling cusp satisfies $\alpha \ge \sqrt{13/27}$, with equality exclusively for unpunctured $A_1$ ($g \ge 2, s = 0$) at overall weak coupling.

3. **Non-Lagrangian Landscape Audit & Honest Open Boundary (Theorem 3 & Section 5):**
   Every known non-Lagrangian building block surveyed across twisted Class $\mathcal{S}$ ($(D_N,\mathbb{Z}_2)$, $(A_{2N-1},\mathbb{Z}_2)$, $(A_{2N},\mathbb{Z}_2)$, $(D_4,\mathbb{Z}_3)$, $(E_6,\mathbb{Z}_2)$), $T_{\mathfrak{g}}$, $R_{2,2N}$, Argyres–Douglas $D_p(G)$ and $(A_n, D_m)$, canonical rank-1 SCFTs ($H_1, H_2, D_4, E_6, E_7, E_8$ MN), rank-2 SCFTs, and $\mathcal{N}=2$ S-folds has cost ratio $\rho = c/W > 2/27$ by a factor of at least $2.03\times$ (minimum among checked non-Lagrangian blocks: $\rho(E_7\text{ MN}, SU(2)^7) = 19/126 \approx 0.1508$ vs. $2/27 \approx 0.0741$), so **no known irreducible 4d $\mathcal{N}=2$ SCFT family at $c \to \infty$ beats $\sqrt{13/27}$**.
   - **Scope Boundary:** Abstract 4d $\mathcal{N}=2$ bootstrap and 2d VOA unitarity axioms alone currently prove only $\alpha \ge 1/\sqrt{3}$ (from $a/c \le 5/4$) and do not yet rule out a hypothetical unknown large-$c$ non-Lagrangian SCFT with $a/c \in (53/52, 5/4]$ admitting a conformal gauging with $n_v^{\text{free}} > \frac{27}{26} \cdot 2c_{\text{total}}$. Proving $a/c \le 53/52$ (or $\rho \ge 2/27$ on non-Lagrangian blocks) purely from 4d $\mathcal{N}=2$ bootstrap / 2d VOA axioms remains an open mathematical-physics problem.

> **Academic Status & Defensive Scope Notice**
>
> - **Not a Peer-Reviewed Journal Paper**: This document is a technical research note prepared for OpenRSI Physics Commons (`PC-12935`, evaluated by `Expert review`). Automated verification and Physics Commons listings do **not** constitute formal peer review or journal publication.
> - **Claim Scope (`partial result`)**: Proves the sharp lower bound $\inf \alpha = \sqrt{13/27}$ for **all irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs** ($c > 20/3$, with complete census of the 6 finite-$c$ exceptions) and **all untwisted regular-punctured ADE Class $\mathcal{S}$ theories**. Establishing $\alpha \ge \sqrt{13/27}$ purely from abstract 4d $\mathcal{N}=2$ bootstrap / 2d VOA axioms for arbitrary hypothetical non-Lagrangian SCFTs remains **open** (abstract axioms currently give only $1/\sqrt{3}$).
> - **Rigor Tiers & Local Verification**: Exact rational proofs and discharging certificates are executed deterministically in pure Python `fractions.Fraction` arithmetic via `verify_pc12935.py` (local replay passed with `EXIT=0`, see `check_output.txt`). The survey of 17 known non-Lagrangian building blocks compiles published anomaly coefficients and is not a classification theorem over unknown non-Lagrangian theories.
> - **AI-Assisted Workflow Disclosure**: Derivation organization, literature compilation, and verification scripting were prepared with AI research/coding assistance; factual errors and typos caught during audit (including the $A_{N-1}$ full-puncture excess formula and $N=4$ rounding) were corrected before packaging.

---

## 1. Conventions and the Master Excess Identity

We adopt standard 4d $\mathcal{N}=2$ SCFT conventions:
- Dynkin indices $T(R)$ are normalized so that $T(\mathbf{N}_{SU(N)}) = \frac{1}{2}$, $T(\mathbf{2M}_{USp(2M)}) = \frac{1}{2}$, $T(\mathbf{N}_{SO(N)}) = 1$, and $T(\mathrm{adj}_G) = h_G^\vee$ (the dual Coxeter number). The quadratic Casimir satisfies $C_2(R) = \frac{\dim G}{\dim R} T(R)$.
- Effective vector and hypermultiplet numbers $(n_v, n_h)$ are defined for any 4d $\mathcal{N}=2$ SCFT from its Weyl anomaly coefficients $(a, c)$ via
  $$a = \frac{5}{24} n_v + \frac{1}{24} n_h, \qquad c = \frac{1}{6} n_v + \frac{1}{12} n_h \quad \Longleftrightarrow \quad n_v = 8a - 4c, \qquad n_h = -16a + 20c.$$
- A free full hypermultiplet in $R$ contributes $n_h = \dim R$, $c = \frac{1}{12}\dim R$, and 4d flavor central charge $k_G = 4 T(R)$. A free half-hypermultiplet in a pseudo-real representation $R$ contributes $n_h = \frac{1}{2}\dim R$, $c = \frac{1}{24}\dim R$, and $k_G = 2 T(R)$ (with $k_{2d} = -\frac{1}{2} k_{4d}$, $c_{2d} = -12 c_{4d}$).
- At an infinite-distance cusp where a semisimple non-Abelian gauge group $G_{\text{free}} = \prod_{i=1}^M G_i$ becomes weakly coupled, the decoupled remainder decomposes into mutually decoupled matter/SCFT blocks $\{M_a\}$ (each $M_a$ either an irreducible free full/half-hypermultiplet or an interacting non-Lagrangian SCFT, possibly carrying strongly coupled gauge factors). Vanishing of the 1-loop $\beta$-function at every weakly coupled simple factor $G_i$ requires
  $$\sum_a k_{G_i}(M_a) = 4 h_i^\vee \qquad \forall\, i = 1, \dots, M,$$
  and additivity of the stress-tensor central charge gives
  $$c = \frac{1}{6}\dim G_{\text{free}} + \sum_a c(M_a), \qquad \dim G_{\text{free}} = \sum_{i=1}^M \dim G_i.$$

### Lemma 1.1 (Universal Block-Excess Identity)
For each decoupled block $M_a$, define its **gauge-budget weight** $W(M_a)$, **cost ratio** $\rho(M_a)$, and **excess** $\Delta(M_a)$ relative to $\rho_\star = 2/27$:
$$W(M_a):= \sum_{i=1}^M \frac{\dim G_i}{4 h_i^\vee}\, k_{G_i}(M_a), \qquad \rho(M_a):= \frac{c(M_a)}{W(M_a)}, \qquad \Delta(M_a):= c(M_a) - \frac{2}{27} W(M_a) = W(M_a)\!\left(\rho(M_a) - \frac{2}{27}\right).$$
Then, for **any** 4d $\mathcal{N}=2$ SCFT (Lagrangian or non-Lagrangian) at **any** weak-coupling cusp $G_{\text{free}}$:
$$\sum_a W(M_a) = \dim G_{\text{free}}, \qquad \alpha^2 - \frac{13}{27} = \frac{2c}{\dim G_{\text{free}}} - \frac{13}{27} = \frac{2}{\dim G_{\text{free}}} \sum_a \Delta(M_a).$$

*Proof.* Summing $W(M_a)$ over $a$ and applying conformality $\sum_a k_{G_i}(M_a) = 4 h_i^\vee$ yields $\sum_a W(M_a) = \sum_i \frac{\dim G_i}{4 h_i^\vee}(4 h_i^\vee) = \dim G_{\text{free}}$. Substituting $c = \frac{1}{6}\dim G_{\text{free}} + \sum_a c(M_a)$ gives
$$\alpha^2 - \frac{13}{27} = \frac{1}{3} + \frac{2}{\dim G_{\text{free}}}\sum_a c(M_a) - \frac{13}{27} = \frac{2}{\dim G_{\text{free}}}\sum_a \left(c(M_a) - \frac{2}{27} W(M_a)\right) = \frac{2}{\dim G_{\text{free}}}\sum_a \Delta(M_a). \qquad \square$$

### Lemma 1.2 (Casimir Formula for Irreducible Free Hypermultiplets)
For any irreducible full or half hypermultiplet $H_a$ transforming in $R_1 \otimes \dots \otimes R_m$ of $G_{i_1} \times \dots \times G_{i_m}$:
$$W(H_a) = 12\, c(H_a) \sum_{j=1}^m \frac{C_2(R_j)}{h_{i_j}^\vee}, \qquad \rho(H_a) = \frac{1}{12 \sum_{j=1}^m C_2(R_j)/h_{i_j}^\vee}, \qquad \Delta(H_a) = c(H_a)\!\left(1 - \frac{8}{9}\sum_{j=1}^m \frac{C_2(R_j)}{h_{i_j}^\vee}\right).$$
In particular, $\Delta(H_a) \le 0 \iff \sum_{j=1}^m C_2(R_j)/h_{i_j}^\vee \ge \frac{9}{8}$.

*Proof.* For a full hypermultiplet, $c(H_a) = \frac{1}{12}\prod_l \dim R_l$ and $k_{G_{i_j}}(H_a) = 4 T(R_j)\prod_{l\neq j}\dim R_l = \frac{4 C_2(R_j)}{\dim G_{i_j}} \prod_l \dim R_l$, hence $W_{i_j}(H_a) = \frac{C_2(R_j)}{h_{i_j}^\vee}\prod_l \dim R_l = 12 c(H_a) C_2(R_j)/h_{i_j}^\vee$. For a half-hypermultiplet in a pseudo-real representation, both $c(H_a)$ and every $k_{G_{i_j}}(H_a)$ are halved, leaving $W(H_a)/c(H_a)$ invariant. $\square$

### Lemma 1.3 (Monotonicity Under Partial Weak Coupling)
For any 4d $\mathcal{N}=2$ SCFT and any two weak-coupling cusps with $G_{\text{free}}^{(1)} \subsetneq G_{\text{free}}^{(2)}$, $\alpha(G_{\text{free}}^{(1)}) = \sqrt{\frac{\dim G_{\text{free}}^{(2)}}{\dim G_{\text{free}}^{(1)}}}\,\alpha(G_{\text{free}}^{(2)}) > \alpha(G_{\text{free}}^{(2)})$. Thus, for any Lagrangian theory, $\alpha$ is minimized at overall weak coupling ($G_{\text{free}} = G$).

---

## 2. Theorem 1: Complete Classification for All Irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs

### Theorem 1 (Exact Lagrangian Classification & Sharp Infimum)
Let $\mathcal{T}$ be any irreducible (connected) Lagrangian 4d $\mathcal{N}=2$ SCFT in the Bhardwaj–Tachikawa classification, and let $G_{\text{free}} \subseteq G$ be any weak-coupling cusp. Then:
1. **Strict Lower Bound for Large $c$:** Whenever $c > \frac{20}{3}$,
   $$\alpha = \sqrt{\frac{2c}{\dim G_{\text{free}}}} \ge \sqrt{\frac{13}{27}} \approx 0.69388867.$$
2. **Complete List of Finite-$c$ Exceptions ($\alpha < \sqrt{13/27}$):** There exist **precisely 6** irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs (all isolated, with $c \le 20/3$) violating $\alpha \ge \sqrt{13/27}$:

| # | Gauge Group $G$ | Matter Content $\mathcal{H}$ | $\dim G$ | $n_h$ | $c$ | $a$ | $\alpha^2 = 2c/\dim G$ | $\alpha$ |
|---|---|---|---|---|---|---|---|---|
| 1 | $SU(3) \times SU(2)$ | $\frac{1}{2}(\mathbf{8}, \mathbf{2})$ | 11 | 8 | $5/2$ | $21/8$ | $5/11$ | $0.674200$ |
| 2 | $USp(4)$ | $\frac{1}{2}\mathbf{16}$ | 10 | 8 | $7/3$ | $29/12$ | $7/15$ | $0.683130$ |
| 3 | $USp(4) \times SU(2)^6$ | $3 \times H_3$ | 28 | 24 | $20/3$ | $41/6$ | $10/21$ | $0.690066$ |
| 4 | $USp(4) \times SU(2)^6$ | $2 \times H_3 \oplus C_{2d}$ | 28 | 24 | $20/3$ | $41/6$ | $10/21$ | $0.690066$ |
| 5 | $USp(4) \times SU(2)^6$ | $H_3 \oplus 2 \times C_{2d}$ | 28 | 24 | $20/3$ | $41/6$ | $10/21$ | $0.690066$ |
| 6 | $USp(4) \times SU(2)^6$ | $3 \times C_{2d}$ | 28 | 24 | $20/3$ | $41/6$ | $10/21$ | $0.690066$ |

   Here $H_3 = \frac{1}{2}(\mathbf{2}, \mathbf{2}, \mathbf{4})$ on $SU(2)^2 \times USp(4)$ and $C_{2d} = \{SU(2)_B \times SU(2)_Y;\, \frac{1}{2}(\mathbf{3}_B, \mathbf{2}_Y) \oplus \frac{1}{2}(\mathbf{2}_Y, \mathbf{5})\}$ on $SU(2)^2 \times USp(4)$.
3. **Exact Equality Locus ($\alpha = \sqrt{13/27}$):** Equality holds if and only if $\mathcal{T}$ is an unpunctured $A_1$ Class $\mathcal{S}$ theory of genus $g \ge 2$ at overall weak coupling ($G_{\text{free}} = SU(2)^{3g-3}$, $n_v = 9(g-1)$, $n_h = 8(g-1)$, $c = \frac{13}{6}(g-1)$, $a = \frac{53}{24}(g-1)$), realized by any pants decomposition built from $\frac{1}{2}(\mathbf{2}, \mathbf{2}, \mathbf{2})$ trinions and self-glued handles $\frac{1}{2}(\mathbf{3}_B, \mathbf{2}_Y) \oplus \frac{1}{2}\mathbf{2}_Y$.

### Proof of Theorem 1

By Lemma 1.3, it suffices to prove the bound at overall weak coupling ($G_{\text{free}} = G$).

#### Step 1: Complete Census of Conformal-Eligible Hypermultiplets with $\Delta(H_a) \le 0$
By Lemma 1.2, an irreducible conformal-eligible ($k_{G_j} \le 4 h_j^\vee$) hypermultiplet $H_a$ in $R_1 \otimes \dots \otimes R_m$ satisfies $\Delta(H_a) \le 0$ iff $\sum_{j=1}^m C_2(R_j)/h_{i_j}^\vee \ge \frac{9}{8}$.

1. **1-gons ($m = 1$, single simple group $G$):**
   - For any adjoint representation, $C_2(\mathrm{adj})/h^\vee = 1 < \frac{9}{8}$.
   - For $SU(N)$ ($N \ge 2$):
     - Fundamental: $\frac{N^2-1}{2N^2} < \frac{1}{2} < \frac{9}{8}$.
     - $\Lambda^2$: $\frac{(N+1)(N-2)}{N^2} < 1 < \frac{9}{8}$.
     - $\mathrm{Sym}^2$ ($N \ge 3$): $\frac{(N-1)(N+2)}{N^2} = 1 + \frac{1}{N} - \frac{2}{N^2}$, whose unique maximum over $N \ge 3$ is at $N = 4$ giving **exactly $\frac{9}{8}$** ($T_1 = \mathbf{10}$ of $SU(4)$, $k = 12, \Delta = 0$); for $N = 3$ it is $10/9 < 9/8$ and for all $N \ge 5$ it is strictly $< 9/8$.
     - $\Lambda^3$ (conformal only for $N=6,7,8$): $C_2/h^\vee = \frac{7}{8}$ ($N=6$), $\frac{48}{49}$ ($N=7$), $\frac{135}{128} < \frac{144}{128} = \frac{9}{8}$ ($N=8$).
     - $\mathrm{Sym}^3(\mathbf{2}) = \mathbf{4}$ of $SU(2)$ has $T = 5 \implies k_{\text{half}} = 10 > 8$ (non-conformal).
   - For $USp(2M)$ ($M \ge 2$; $USp(2) = SU(2)$ already counted):
     - Fundamental $\mathbf{2M}$: $\frac{2M+1}{4(M+1)} < \frac{1}{2}$.
     - Traceless antisymmetric $\Lambda^2_0$: $\frac{M(2M+1)(M-1)}{(M+1)(M(2M-1)-1)} < 1$.
     - $USp(6)$ $\Lambda^3_0 = \mathbf{14}'$: $T = \frac{5}{2}$, $C_2/h^\vee = \frac{15}{16} < 1$.
     - **$USp(4)$ $\mathbf{16}$** (highest weight $(1,1)$, $\mathbf{4}\otimes\mathbf{5} = \mathbf{16}\oplus\mathbf{4}$): pseudo-real with $T(\mathbf{16}) = 6$, $k_{\text{half}} = 12 = 4 h^\vee_{USp(4)}$. Restricting to a minimal $SU(2) \subset USp(4)$ gives $\mathbf{4} \to \mathbf{2}\oplus 2\cdot\mathbf{1}$, $\mathbf{5} \to 2\cdot\mathbf{2}\oplus\mathbf{1}$, hence $\mathbf{16} \to 2\cdot\mathbf{3} \oplus 4\cdot\mathbf{2} \oplus 2\cdot\mathbf{1}$ (4 doublets $\equiv 0 \pmod 2$, **Witten-anomaly free**). Its Casimir ratio is
       $$\frac{C_2(\mathbf{16})}{h^\vee} = \frac{(10/16)\cdot 6}{3} = \frac{5}{4} > \frac{9}{8} \implies \Delta(H_0) = \frac{2}{3}\left(1 - \frac{8}{9}\cdot\frac{5}{4}\right) = -\frac{2}{27}.$$
       Because $k_{USp(4)}(H_0) = 12$ saturates the node completely, $H_0$ forms **isolated Exception #2** ($c = 7/3$, $a = 29/12$, $24(c-a) = -2$, $\alpha^2 = 7/15$).
     - All higher irreps of $USp(2M)$ ($M \ge 2$) violate $k \le 4 h^\vee$ (e.g., $\mathbf{14}$ and $\mathbf{20}$ of $USp(4)$ have $k = 28, 24 > 12$; $\mathbf{64}$ of $USp(6)$ has $k_{\text{half}} = 48 > 16$; $\mathbf{48}$ and $\mathbf{42}$ of $USp(8)$ have $k = 28 > 20$).
   - For $SO(N)$ ($N \ge 7$; $SO(3)=SU(2)$, $SO(4)=SU(2)^2$, $SO(5)=USp(4)$, $SO(6)=SU(4)$):
     - Vector $\mathbf{N}$: $\frac{N-1}{2(N-2)} \le \frac{3}{5} < \frac{9}{8}$.
     - Spinors (conformal only for $N \le 14$): $C_2/h^\vee = \frac{N(N-1)}{16(N-2)}$, which reaches its maximum at $N = 14$ with $\frac{91}{96} < 1 < \frac{9}{8}$.
     - $\mathrm{Sym}^2_0$ has $T = N+2 > N-2 = h^\vee$, non-conformal.
   - For exceptional groups ($G_2, F_4, E_6, E_7, E_8$): all conformal-eligible non-adjoint irreps have $C_2/h^\vee < 1$: $G_2(\mathbf{7}): \frac{1}{2}$, $F_4(\mathbf{26}): \frac{2}{3}$, $E_6(\mathbf{27}): \frac{13}{18}$, $E_7(\mathbf{56}): \frac{19}{24}$.

2. **2-gons ($m = 2$, $R_1 \otimes R_2$ of $G_1 \times G_2$):**
   Conformal eligibility requires $2(\dim R_2) T(R_1) \le 4 h_1^\vee$ and $2(\dim R_1) T(R_2) \le 4 h_2^\vee$ (with factor 4 instead of 2 if $R_1 \otimes R_2$ is not pseudo-real).
   - **One factor adjoint ($C_2/h^\vee = 1$):** Requires $\dim R_2 \le 2$ (and half-hyper), forcing $G_2 = SU(2)$, $R_2 = \mathbf{2}$ (pseudo-real). Then $k_{SU(2)} = \dim G_1 \le 8$, leaving **exactly two** simple groups $G_1$:
     - $G_1 = SU(3)$: **$H_1 = \frac{1}{2}(\mathbf{8}, \mathbf{2})$** of $SU(3) \times SU(2)$: $\sum C_2/h^\vee = 1 + \frac{3}{8} = \frac{11}{8}$, $\Delta(H_1) = -\frac{4}{27}$, $k = (12, 8)$ both saturated, even Witten anomaly ($8 \equiv 0 \pmod 2$). This is **isolated Exception #1** ($c = 5/2, a = 21/8, \alpha^2 = 5/11$).
     - $G_1 = SU(2)$: **$H_2 = \frac{1}{2}(\mathbf{3}_B, \mathbf{2}_Y)$** of $SU(2)_B \times SU(2)_Y$: $\sum C_2/h^\vee = \frac{11}{8}$, $\Delta(H_2) = -\frac{1}{18}$, $k_B = 8$ (saturated), $k_Y = 3$ ($k_Y^{\text{rem}} = 5$, **odd Witten anomaly** on $SU(2)_Y$).
   - **Neither factor adjoint:**
     - $(SU(N)\text{ fund}, SU(M)\text{ fund})$: $\sum C_2/h^\vee < \frac{1}{2} + \frac{1}{2} = 1 < \frac{9}{8}$.
     - $(USp(2M)\text{ fund}, USp(2K)\text{ fund})$ (full): $< \frac{1}{2} + \frac{1}{2} = 1$.
     - $(USp(2M)\text{ fund}, SO(N)\text{ vec})$ (half): $\frac{2M+1}{4(M+1)} + \frac{N-1}{2(N-2)}$. For $N \ge 7$, $\frac{N-1}{2(N-2)} \le \frac{3}{5}$, so the sum is $< \frac{1}{2} + \frac{3}{5} = \frac{11}{10} < \frac{9}{8}$. For $N = 6$ ($SU(4)\,\Lambda^2$), $\frac{5}{8} + \frac{2M+1}{4(M+1)} < \frac{5}{8} + \frac{1}{2} = \frac{9}{8}$ strictly! For $N = 5$ ($USp(4)\,\mathbf{5}$), $k_{SO(5)} = 4M \le 12 \implies M \in \{1, 2, 3\}$, giving $\sum C_2/h^\vee = \frac{25}{24}, \frac{13}{12}, \frac{53}{48}$, all strictly $< \frac{9}{8} = \frac{54}{48}$.
     - Spinor $\otimes$ fundamental: Only conformal for $SO(7,8,9)$ with $USp(2M)$, giving maximum at $\frac{1}{2}(\mathbf{16}_{SO(9)}, \mathbf{6}_{USp(6)})$ with $\sum C_2/h^\vee = \frac{9}{14} + \frac{7}{16} = \frac{121}{112} < \frac{9}{8}$.
     - Exceptional $\otimes$ fundamental: Only $\frac{1}{2}(\mathbf{7}_{G_2}, \mathbf{2M}_{USp(2M)})$ ($M \le 4$), giving $\sum C_2/h^\vee < \frac{1}{2} + \frac{1}{2} = 1$.

3. **3-gons ($m = 3$) and higher ($m \ge 4$):**
   In any $m$-gon with $m \ge 4$, the product of the other $m-1$ dimensions is $\ge 8$, forcing $2 \cdot 8 \cdot T(R_j) \le 4 h_j^\vee \implies 4 T(R_j) \le h_j^\vee$; checking all simple Lie algebras shows **zero** conformal-eligible $m \ge 4$ hypermultiplets exist (because any $G$ with $4 T(R) \le h^\vee$ has $\dim R \ge 4$, making the product of the other three dimensions $\ge 64$, exceeding $4 h^\vee / (2 T)$ for every group).
   For $m = 3$, the product of the other two dimensions is $\ge 4$, so $2 T(R_j) \le h_j^\vee$. Checking all pseudo-real/full triples leaves **exactly two** conformal-eligible 3-gons:
   - **$T_2 = \frac{1}{2}(\mathbf{2}, \mathbf{2}, \mathbf{2})$** of $SU(2)^3$: $k = (4, 4, 4)$, $\sum C_2/h^\vee = 3 \cdot \frac{3}{8} = \frac{9}{8}$, **$\Delta(T_2) = 0$**.
   - **$H_3 = \frac{1}{2}(\mathbf{2}, \mathbf{2}, \mathbf{4})$** of $SU(2)^2 \times USp(4)$: $k = (8, 8, 4)$ (both $SU(2)$s saturated, $k_{USp(4)}^{\text{rem}} = 8$, even Witten anomaly), $\sum C_2/h^\vee = \frac{3}{8} + \frac{3}{8} + \frac{5}{12} = \frac{7}{6} > \frac{9}{8}$, **$\Delta(H_3) = -\frac{2}{81}$**.

Thus **$\{H_0, H_1, H_2, H_3\}$** is the complete list of negative-excess blocks, and **$\{T_1, T_2\}$** is the complete list of zero-excess blocks.

#### Step 2: Exhaustive Completion & Discharging Certificate
Because $H_0$ and $H_1$ saturate all their gauge nodes, they are isolated finite-$c$ exceptions (#1 and #2). Any other connected quiver with $\sum_a \Delta(H_a) \le 0$ must use $H_2$, $H_3$, $T_1$, or $T_2$.

1. **Completions of $H_2 = \frac{1}{2}(\mathbf{3}_B, \mathbf{2}_Y)$ on $SU(2)_Y$ ($k_Y^{\text{rem}} = 5$, odd Witten anomaly):**
   The complete list of conformal-eligible blocks attachable to $SU(2)_Y$ with $k_Y \le 5$ is:
   - $\frac{1}{2}\mathbf{2}_Y$: $(k_Y, w_Y, \Delta) = (1, 1, +\frac{1}{18})$
   - $\mathbf{2}_Y$ (full): $(2, 0, +\frac{1}{9})$
   - $H_2$: $(3, 1, -\frac{1}{18})$
   - $T_2 = \frac{1}{2}(\mathbf{2}_Y, \mathbf{2}_1, \mathbf{2}_2)$: $(4, 0, 0)$
   - $(\mathbf{2}_Y, \mathbf{2}_Z)$ (full): $(4, 0, +\frac{1}{9})$
   - $\frac{1}{2}(\mathbf{2}_Y, \mathbf{5}_{USp(4)})$: $(5, 1, +\frac{5}{162})$

   Enumerating every multiset summing to $k_Y = 5$ with total Witten parity $w_Y \equiv 1 \pmod 2$ gives **exactly three** classes of completions:
   - **Unique negative completion:** $H_2 \oplus \frac{1}{2}(\mathbf{2}_Y, \mathbf{5}_{USp(4)}) =: C_{2d}$, which saturates both $SU(2)_B$ and $SU(2)_Y$, contributes $k_{USp(4)} = 4$ (even Witten anomaly) to $USp(4)$, and has exact excess
     $$\Delta(C_{2d}) = -\frac{1}{18} + \frac{5}{162} = -\frac{2}{81} = \Delta(H_3)!$$
   - **Zero-excess completions ($\Delta = 0$):** Either $H_2 \oplus \frac{1}{2}\mathbf{2}_Y \oplus T_2$ (a self-glued $A_1$ Class $\mathcal{S}$ handle attached to a trinion, since $\mathbf{2}\otimes\mathbf{2} = \mathbf{3}\oplus\mathbf{1}$) or $2 H_2 \oplus \mathbf{2}_Y$ (genus-2 $A_1$ surface with two self-glued handles connected by a separating $SU(2)_Y$ neck).
   - **All other completions:** Strictly positive excess ($\Delta \ge +\frac{1}{9}$).

2. **Completions of $USp(4)$ carrying $m \in \{1, 2, 3\}$ negative caps from $\{H_3, C_{2d}\}$:**
   Every remaining negative-excess building block in any non-isolated quiver is now a **cap** in $\{H_3, C_{2d}\}$ attached to a $USp(4)$ node, each carrying $k_{USp(4)} = 4$, $w_{USp(4)} = 0$, $\dim G_{\text{cap}} = 6$, $n_h = 8$, and $\Delta = -\frac{2}{81}$.
   - **$m = 3$ caps on $USp(4)$:** $k_{USp(4)} = 12$ is saturated! The quiver terminates as one of the **4 isolated $USp(4)$ star quivers** (Exceptions #3–#6: $\dim G = 10 + 3\cdot 6 = 28$, $n_h = 24$, $c = 20/3$, $a = 41/6$, $\alpha^2 = \frac{13}{27} + \frac{2}{28}(-\frac{6}{81}) = \frac{10}{21}$).
   - **$m \in \{1, 2\}$ caps on $USp(4)$ (open to infinite quivers):** Define a local discharging assignment on every non-star quiver by assigning to each $USp(4)$ node: (i) $100\%$ of $\Delta$ of its attached caps and single-node matter; (ii) $100\%$ of $\Delta$ of any bridge to a non-$USp(4)$ node (which has no remaining negative blocks); (iii) for any $USp(4)$–$USp(4)$ bridge:
     - $(\mathbf{4}, \mathbf{4})$ ($k = (8, 8)$, $\Delta = +\frac{28}{81}$): split $\frac{1}{2}$ each ($+\frac{14}{81} \gg \frac{2}{81}$ per endpoint).
     - $\frac{1}{2}(\mathbf{4}_A, \mathbf{5}_B)$ ($k_A = 5$ odd Witten, $k_B = 8$ even Witten, $\Delta = +\frac{5}{162}$): assign $0$ to endpoint $A$ and $100\%$ ($+\frac{5}{162}$) to endpoint $B$. On endpoint $A$ ($k_A^{\text{rem}} = 7$, odd Witten), at most $m=1$ cap ($-\frac{4}{162}$) can fit, and the remaining $k = 3$ with odd Witten forces $3 \times \frac{1}{2}\mathbf{4}$ ($+3 \cdot \frac{17}{162} = +\frac{51}{162}$), giving local sum $+\frac{47}{162} > 0$. On endpoint $B$ ($k_B^{\text{rem}} = 4$), at most $m=1$ cap ($-\frac{4}{162}$) fits, giving $+\frac{5}{162} - \frac{4}{162} = +\frac{1}{162} > 0$!
     - Any non-$H_2$-completed $\frac{1}{2}(\mathbf{5}_{USp(4)}, \mathbf{2}_{SU(2)})$ bridge has $k_{SU(2)}^{\text{rem}} = 3$ (odd Witten), uniquely completed by $3 \times \frac{1}{2}\mathbf{2}$ ($+\frac{1}{6}$), giving combined excess $\frac{5}{162} + \frac{1}{6} = +\frac{16}{81} \gg \frac{4}{81}$.
     - Every bridge from $USp(4)$ to $SO(n)$ ($n \ge 6$), $SU(N)$ ($N \ge 2$), $G_2$, or $SO(7,8)$ spinors has $\Delta \ge +\frac{2}{27} = +\frac{6}{81} > \frac{4}{81}$ (e.g., $\frac{1}{2}(\mathbf{4}, \mathbf{6}_{SU(4)})$ has $\Delta = +\frac{2}{27}$, $(\mathbf{4}, \mathbf{2}_{SU(2)})$ has $\Delta = +\frac{16}{81}$, $\frac{1}{2}\mathbf{4}$ has $\Delta = +\frac{17}{162}$, $\mathbf{5}$ has $\Delta = +\frac{55}{324}$).

   Consequently, **every** non-star $USp(4)$ node carrying $m \in \{1, 2\}$ caps has strictly positive local discharged excess $\Delta_{\text{local}} \ge +\frac{1}{162} > 0$!

3. **Equality Locus ($\sum_a \Delta_a = 0$):**
   Every block with $\Delta_a \neq 0$ has been discharged into strictly positive local sums except on the 6 finite exceptions and the zero-excess handles $H_2 \oplus \frac{1}{2}\mathbf{2}_Y$. Moreover, $T_1 = \mathbf{10}$ of $SU(4)$ ($k = 12, k^{\text{rem}} = 4$) cannot be completed with $\Delta = 0$ since every block touching $SU(4)$ with $k_{SU(4)} \le 4$ has $\Delta > 0$. Hence $\sum_a \Delta_a = 0$ holds **if and only if** the entire connected quiver consists exclusively of $SU(2)$ gauge nodes glued by $T_2 = \frac{1}{2}(\mathbf{2}, \mathbf{2}, \mathbf{2})$ and/or self-glued handles $H_2 \oplus \frac{1}{2}\mathbf{2}_Y$ — precisely all pants decompositions of unpunctured $A_1$ Class $\mathcal{S}$ theories of genus $g \ge 2$. $\square$

### Remark 2.1: Infinite Discrete Lagrangian Family in $(\sqrt{13/27}, 1/\sqrt{2})$
For any integers $N \ge 2$ and $s \ge 1$, consider the circular alternating quiver of length $2s$:
$$G = \bigl(SO(2N) \times USp(2N-2)\bigr)^s, \qquad \mathcal{H} = \bigoplus_{j=1}^{2s} \tfrac{1}{2}(\mathbf{2N}, \mathbf{2N-2}).$$
Every $SO(2N)$ node has $k = 2 \cdot 2(2N-2)\cdot 1 = 4(2N-2) = 4 h^\vee$, every $USp(2N-2)$ node has $k = 2 \cdot 2(2N)\cdot \frac{1}{2} = 4N = 4 h^\vee$ and even Witten anomaly ($4N \equiv 0 \pmod 2$). Its exact invariants are:
$$n_v = s\bigl(N(2N-1) + (N-1)(2N-1)\bigr) = s(2N-1)^2, \qquad n_h = s\cdot 4N(N-1) = s\bigl((2N-1)^2 - 1\bigr),$$
$$\frac{a}{c} = \frac{6(2N-1)^2 - 1}{6(2N-1)^2 - 2} > 1, \qquad \alpha_N^2 = \frac{2c}{n_v} = \frac{1}{2} - \frac{1}{6(2N-1)^2}.$$
- $N = 2$: $SO(4)$–$USp(2)$ circular quiver (which equals unpunctured $A_1$ Class $\mathcal{S}$ of genus $g = s + 1$): $\alpha_2^2 = 13/27$ ($\alpha_2 \approx 0.693889$).
- $N = 3$: $SO(6)$–$USp(4)$ circular quiver: $\alpha_3^2 = 37/75$ ($\alpha_3 \approx 0.702377 < 1/\sqrt{2}$).
- $N = 4$: $SO(8)$–$USp(6)$ circular quiver: $\alpha_4^2 = 73/147$ ($\alpha_4 \approx 0.704698 < 1/\sqrt{2}$).
- As $s \to \infty$ at any fixed $N \ge 2$, $c \to \infty$ while $\alpha = \alpha_N < 1/\sqrt{2}$, realizing an infinite discrete sequence of SharpDC-violating large-$c$ families realized geometrically as $\mathbb{Z}_2$-twisted $D_N$ Class $\mathcal{S}$ on a torus with $2s$ minimal twisted punctures.

---

## 3. Theorem 2: Universal Hofman–Maldacena Bound & All Untwisted Class $\mathcal{S}$ Theories

### Theorem 2 (Model-Independent ANEC / Hofman–Maldacena Bound)
Let $\mathcal{T}$ be **any** unitary 4d $\mathcal{N}=2$ SCFT (Lagrangian or non-Lagrangian) at **any** infinite-distance weak-coupling cusp with decoupled non-Abelian gauge group $G_{\text{free}}$. Then
$$\alpha^2 = \frac{2c}{\dim G_{\text{free}}} \ge \frac{1}{4(a/c) - 2} = \frac{1}{2} - \frac{n_v - n_h}{6 n_v},$$
with equality if and only if the decoupled matter sector $\mathcal{T}_{\text{matter}}$ consists purely of free hypermultiplets.

*Proof.* By additivity of $a$ and $c$ across the weakly-coupled gauge sector $G_{\text{free}}$ and decoupled matter $\mathcal{T}_{\text{matter}}$,
$$n_v(\mathcal{T}) = 8a(\mathcal{T}) - 4c(\mathcal{T}) = \dim G_{\text{free}} + 4\bigl(2 a(\mathcal{T}_{\text{matter}}) - c(\mathcal{T}_{\text{matter}})\bigr).$$
By the Hofman–Maldacena / ANEC conformal collider bound for unitary 4d $\mathcal{N}=2$ SCFTs, every unitary sector satisfies $a(\mathcal{T}_{\text{matter}}) / c(\mathcal{T}_{\text{matter}}) \ge \frac{1}{2}$, with equality iff $\mathcal{T}_{\text{matter}}$ is a collection of free hypermultiplets. Hence $n_v(\mathcal{T}_{\text{matter}}) = 4(2a_{\text{matter}} - c_{\text{matter}}) \ge 0$, which yields
$$\dim G_{\text{free}} \le n_v(\mathcal{T}) = 8a - 4c \implies \alpha^2 = \frac{2c}{\dim G_{\text{free}}} \ge \frac{2c}{8a - 4c} = \frac{1}{4(a/c) - 2} = \frac{1}{2} - \frac{n_v - n_h}{6 n_v}. \qquad \square$$

### Immediate Consequences of Theorem 2
1. **Strict Necessary Condition for Beating $1/\sqrt{2}$ or $\sqrt{13/27}$:**
   $$\alpha < \frac{1}{\sqrt{2}} \implies \frac{a}{c} > 1 \;\;(n_v > n_h); \qquad \alpha < \sqrt{\frac{13}{27}} \implies \frac{a}{c} > \frac{53}{52} \;\; \left(\frac{n_v - n_h}{n_v} > \frac{1}{9}\right).$$
2. **Absolute Unconditional Bound from Hofman–Maldacena Alone:** Since $a/c \le 5/4$ for every unitary 4d $\mathcal{N}=2$ SCFT, Theorem 2 gives the completely universal bound $\alpha \ge \frac{1}{\sqrt{4(5/4)-2}} = \frac{1}{\sqrt{3}} \approx 0.577350$ (saturated only by a free vector multiplet).

### Corollary 2.1 (Exact Proof for All Untwisted Regular-Punctured Class $\mathcal{S}$ Theories)
For **every** untwisted Class $\mathcal{S}$ theory of type $\mathfrak{g} \in \{A_n, D_n, E_6, E_7, E_8\}$ on a Riemann surface $\Sigma_{g,s}$ of genus $g \ge 0$ with $s \ge 0$ arbitrary regular untwisted punctures $\{Y_1, \dots, Y_s\}$, and at **any** weak-coupling cusp $G_{\text{free}}$,
$$\alpha \ge \sqrt{\frac{13}{27}},$$
with equality **if and only if** $\mathfrak{g} = A_1$, $g \ge 2$, $s = 0$, and $G_{\text{free}} = SU(2)^{3g-3}$ (overall weak coupling).

*Proof.* The effective vector and hypermultiplet numbers of $\mathcal{T}[\mathfrak{g}, \Sigma_{g,s}, \{Y_\ell\}]$ are
$$n_v = (g-1)\left(\frac{4}{3} h_{\mathfrak{g}}^\vee \dim\mathfrak{g} + r_{\mathfrak{g}}\right) + \sum_{\ell=1}^s \delta n_v(Y_\ell), \qquad n_h = (g-1)\frac{4}{3} h_{\mathfrak{g}}^\vee \dim\mathfrak{g} + \sum_{\ell=1}^s \delta n_h(Y_\ell),$$
where each untwisted regular puncture $Y$ (labeled by an $\mathfrak{su}(2) \hookrightarrow \mathfrak{g}$ Nahm embedding with $\frac{1}{2}\mathbb{Z}$-grading $\mathfrak{g} = \bigoplus_m \mathfrak{g}_m$) satisfies $\delta n_v(Y) \ge 0$ and
$$\delta n_h(Y) - \delta n_v(Y) = \frac{1}{2}\bigl(\dim\mathfrak{g}_0 - r_{\mathfrak{g}} + \dim\mathfrak{g}_{1/2}\bigr) \ge 0$$
(e.g., for full punctures: $A_{N-1}$ gives $\frac{1}{2}(\dim\mathfrak{su}(N) - (N-1)) = \frac{N(N-1)}{2} > 0$, $E_6$ gives $624 - 588 = 36$, and $E_8$ gives $4960 - 4840 = 120$; only the trivial/no-puncture limit gives $0$).
- If $g \in \{0, 1\}$, then $n_v - n_h = (g-1) r_{\mathfrak{g}} - \sum_\ell (\delta n_h(Y_\ell) - \delta n_v(Y_\ell)) \le 0$, so $c \ge a$ and Theorem 2 yields $\alpha \ge 1/\sqrt{2} > \sqrt{13/27}$.
- If $g \ge 2$, since $\delta n_v(Y_\ell) \ge 0$ and $\delta n_h(Y_\ell) - \delta n_v(Y_\ell) \ge 0$,
  $$\frac{n_v - n_h}{n_v} \le \frac{(g-1) r_{\mathfrak{g}}}{(g-1)\left(\frac{4}{3} h_{\mathfrak{g}}^\vee \dim\mathfrak{g} + r_{\mathfrak{g}}\right)} = \frac{1}{\frac{4}{3} h_{\mathfrak{g}}^\vee (h_{\mathfrak{g}} + 1) + 1},$$
  using $\dim\mathfrak{g} = r_{\mathfrak{g}}(h_{\mathfrak{g}} + 1)$ for all simply-laced $\mathfrak{g}$ ($h_{\mathfrak{g}} = h_{\mathfrak{g}}^\vee$). This ratio is strictly decreasing in $h_{\mathfrak{g}}^\vee \ge 2$, achieving its unique maximum at $\mathfrak{g} = A_1$ ($h^\vee = 2$):
  $$\frac{n_v - n_h}{n_v} \le \frac{1}{\frac{4}{3}(2)(3) + 1} = \frac{1}{9}.$$
  By Theorem 2, $\alpha^2 \ge \frac{1}{2} - \frac{1}{6}\cdot\frac{1}{9} = \frac{13}{27}$, with equality iff $\mathfrak{g} = A_1$, $s = 0$, and overall weak coupling. $\square$

---

## 4. Exhaustive Survey of Non-Lagrangian 4d $\mathcal{N}=2$ Building Blocks

By Lemma 1.1, a weak-coupling gauging of non-Lagrangian SCFT blocks $\{M_a\}$ (possibly mixed with free hypermultiplets) can only approach or beat $\alpha = \sqrt{13/27}$ if at least one block has cost ratio $\rho(M_a) = c(M_a)/W(M_a) \le \frac{2}{27} \approx 0.074074$. Table 1 compiles exact $\rho(M_a)$ values across every major family of non-Lagrangian 4d $\mathcal{N}=2$ SCFTs:

| Non-Lagrangian Family / Block | Gauged Flavor Symmetry $G_F$ ($k_{4d}$) | $c_{4d}$ | $W$ | $\rho = c/W$ | Decimal $\rho$ | Ratio to $2/27$ |
|---|---|---|---|---|---|---|
| $T_{\mathfrak{g}}$ ($\mathfrak{g} \in \{A,D,E\}$) | $\mathfrak{g}^3$ ($k = 2 h^\vee$ each) | $\frac{1}{6}h^\vee\dim\mathfrak{g} - \frac{1}{4}\dim\mathfrak{g} + \frac{r}{12}$ | $\frac{3}{2}\dim\mathfrak{g}$ | $\frac{1}{9}(h^\vee-\frac{3}{2}) + \frac{r}{18\dim\mathfrak{g}}$ | $\ge 0.18056$ ($\mathfrak{g}\neq A_1$) | $\ge 2.44\times$ |
| $T_3$ ($E_6$ MN) | $SU(3)^3$ ($k = 6$) | $13/6$ | $12$ | $13/72$ | $0.18056$ | $2.44\times$ |
| $T_4$ | $SU(4)^3$ ($k = 8$) | $13/2$ | $45/2$ | $13/45$ | $0.28889$ | $3.90\times$ |
| $E_7$ MN (max subalg.) | $SU(2)^7 \subset E_7$ ($k = 8$) | $19/6$ | $21$ | $19/126$ | $0.15079$ | $2.04\times$ |
| $E_8$ MN (max subalg.) | $SU(3)^4 \subset E_8$ ($k = 12$) | $31/6$ | $32$ | $31/192$ | $0.16146$ | $2.18\times$ |
| $D_4$ MN | $SU(2)^4 \subset SO(8)$ ($k = 4$) | $7/6$ | $6$ | $7/36$ | $0.19444$ | $2.62\times$ |
| $H_1 = (A_1, A_3)$ | $SU(2)$ ($k = 8/3$) | $2/3$ | $1$ | $2/3$ | $0.66667$ | $9.00\times$ |
| $H_2 = (A_1, D_4)$ | $SU(3)$ ($k = 3$) | $7/6$ | $2$ | $7/12$ | $0.58333$ | $7.88\times$ |
| $R_{2,2N}$ ($N \ge 1$) | $USp(4N)$ ($k = 2N+2$) | $\frac{8N^2+10N+1}{12}$ | $\frac{N(4N+1)(N+1)}{2N+1}$ | $\frac{(8N^2+10N+1)(2N+1)}{12N(N+1)(4N+1)}$ | $(0.333, 0.475]$ | $> 4.50\times$ |
| Argyres–Douglas $D_p(G)$ ($\gcd(p,h^\vee)=1$) | $G$ ($k = \frac{2(p-1)}{p} h^\vee$) | $\frac{p-1}{12}\dim G$ | $\frac{p-1}{2p}\dim G$ | $p/6$ ($p \ge 2$) | $\ge 0.33333$ | $\ge 4.50\times$ |
| Rank-2 AD $Sp(4)_{13/3}$ | $USp(4)$ ($k = 13/3$) | $13/6$ | $65/18$ | $3/5$ | $0.60000$ | $8.10\times$ |
| Rank-2 $(E_8)_{20}$ | $SU(5)^2 \subset E_8$ ($k = 20$) | $31/3$ | $48$ | $31/144$ | $0.21528$ | $2.91\times$ |

### Twisted Class $\mathcal{S}$ Series & $\mathcal{N}=2$ S-Folds
- **Twisted $D_N$ ($\mathbb{Z}_2$):** Torus with $2s$ minimal twisted punctures gives the $SO(2N)$–$USp(2N-2)$ circular quivers ($\alpha_N \ge \sqrt{13/27}$, equality only at $N=2$); all larger punctures have $\delta n_h \ge \delta n_v$.
- **$\mathbb{Z}_3$-Twisted $D_4$:** Among all five regular $\omega$-twisted punctures, four satisfy $\delta n_h \ge \delta n_v$: $(112, 107)$, $(102, 100)$, $(93, 92)$, $(88, 88)$. Only the minimal puncture $G_2$ has $\delta n_v > \delta n_h$, with $(\delta n_h, \delta n_v) = (48, 49)$. Placing $s$ minimal twisted punctures on a torus gives $(n_v - n_h)/n_v = 1/49 \ll 1/9$, so Theorem 2 gives $\alpha^2 \ge \frac{1}{2} - \frac{1}{6\cdot 49} = \frac{73}{147} \approx 0.4966 > \frac{13}{27}$.
- **Twisted $A_{2N}$:** Minimal twisted fixtures decompose into $D_2(SU(2N+1))$ blocks (which satisfy $n_h = 2 n_v > n_v$ and $\rho = 1/3 \gg 2/27$) and $R_{2,2N}$ blocks ($\rho > 1/3$).
- **Twisted $A_{2N-1}$ and Twisted $E_6$:** Full/subregular twisted punctures satisfy $\delta n_h \ge \delta n_v$ (e.g., $[4^2, 1]$ in twisted $A_7$ has $(257, 511/2)$ with $\delta n_h - \delta n_v = +3/2 > 0$), and minimal punctures on higher-rank surfaces keep $(n_v - n_h)/n_v \ll 1/9$.
- **$\mathcal{N}=2$ S-folds $\mathcal{S}_{G,\ell}^{(r)}$:** Flavor levels grow linearly or quadratically with $r$ (e.g., $Sp(4)_{6r+1} \times SU(2)_{6r^2+r}$ for $\mathcal{S}_{E_6, 2}^{(r)}$, $SU(2)_{12r+2}$ for $\mathcal{S}_{A_2, 4}^{(r)}$), quickly exceeding the conformal gauging threshold $4 h^\vee$ as $r$ grows while $c \sim O(r^2)$, driving $\rho \to \infty$.

---

## 5. Why Abstract Bootstrap / VOA Axioms Alone Do Not Yet Close the Non-Lagrangian Gap

Could a yet-undiscovered non-Lagrangian 4d $\mathcal{N}=2$ SCFT block $\mathcal{T}_{\text{new}}$ have $\rho(\mathcal{T}_{\text{new}}) < 2/27$ and be conformally gauged into an arbitrarily large connected quiver?
- **What is known from 2d VOA / bootstrap axioms:**
  1. For a single simple flavor factor $G_F$ at conformally gaugable level $k_{4d} \le 4 h^\vee$, because 4d $\mathcal{N}=2$ chiral algebras are non-unitary in 2d ($c_{2d} = -12 c_{4d} < 0$ and $k_{2d} = -k_{4d}/2 < 0$), the Sugawara bound of Beem (2019) gives $c_{2d} \ge c_{\text{Sug,tot}}$ when all flavor factors lie above the critical level $k_{4d} > 2 h^\vee$ (while at most **one** simple factor can be sub-critical, $k_{4d} < 2 h^\vee$). Notice the sign! Because $c_{2d} = -12 c_{4d}$, the inequality $c_{2d} \ge c_{\text{Sug,tot}}$ gives an **UPPER** bound on $c_{4d}$, not a lower bound!
  2. The **lower** bound on $c_{4d}$ from four-point flavor-current unitarity (Lemos–Liendo 2016) scales only as $c_{4d} \gtrsim \sqrt{\dim G_F}$ at large $\dim G_F$, which is parametric weaker than $W \sim \dim G_F$ (giving $\rho \sim (\dim G_F)^{-1/2} \to 0$ as an abstract bootstrap lower bound).
  3. Hofman–Maldacena alone gives $a/c \le 5/4$ $\implies \alpha \ge 1/\sqrt{3} \approx 0.577350$ (Theorem 2).
- **Concluding Assessment:**
  - **Proved sharp ($\inf \alpha = \sqrt{13/27}$):** For **all** irreducible Lagrangian 4d $\mathcal{N}=2$ SCFTs (Theorem 1) and **all** untwisted regular-punctured Class $\mathcal{S}$ theories of any ADE type, genus, and punctures (Theorem 2 + Corollary 2.1).
  - **Supported across all known constructions:** Every known twisted Class $\mathcal{S}$, Argyres–Douglas, rank-1/2, and S-fold non-Lagrangian building block exceeds $\rho = 2/27$ by more than a factor of $2\times$.
  - **Open in full generality:** Establishing $\alpha \ge \sqrt{13/27}$ (or equivalently ruling out large-$c$ conformally gaugable non-Lagrangian SCFTs with $a/c > 53/52$) purely from abstract 4d $\mathcal{N}=2$ superconformal bootstrap / 2d VOA axioms remains open.

---

## 6. Reproducibility & Verification Script

The exact-arithmetic Python script `verify_pc12935.py` (using only Python's standard library `fractions.Fraction`) independently verifies:
1. All simple Lie algebra invariants and the Casimir identity (Lemma 1.2) across $SU(2..20)$, $USp(4..30)$, $SO(7..24)$, and $G_2, F_4, E_6, E_7, E_8$, plus explicit $SU(2) \subset USp(4)$ Witten-anomaly branching for $\frac{1}{2}\mathbf{16}$.
2. Exhaustive enumeration of all conformal-eligible 1-, 2-, 3-, and 4-gons, verifying that $\{H_0, H_1, H_2, H_3\}$ and $\{T_1, T_2\}$ are the complete $\Delta < 0$ and $\Delta = 0$ sets, plus analytical large-$N$ bounds.
3. Exhaustive multiset enumeration of all Witten-anomaly-free completions of $H_2$ on $SU(2)_Y$ and all non-star completions of $USp(4)$ carrying $m \in \{1, 2\}$ negative caps, verifying the discharging certificate ($\min \Delta_{\text{local}} = +\frac{1}{162} > 0$) and the 6 isolated finite-$c$ exceptions.
4. Exact verification of the $SO(2N)$–$USp(2N-2)$ circular quivers, untwisted Class $\mathcal{S}$ $A/D/E$ bounds, $\mathbb{Z}_3$-twisted $D_4$ punctures, and non-Lagrangian building blocks.

To run locally:
```bash
python3 -u./verify_pc12935.py
```

## References

[1] G. Fenati, M. Montero, and I. Valenzuela, *Stress-Testing Swampland Bounds with Class S Theories*, [arXiv:2608.28333](https://arxiv.org/abs/2608.28333) (2026).

[2] L. Bhardwaj and Y. Tachikawa, *Classification of 4d $\mathcal{N}=2$ gauge theories*, JHEP **12** (2013) 100, [doi:10.1007/jhep12(2013)100](https://doi.org/10.1007/jhep12%282013%29100).

[3] D. Xie and P. Zhao, *Central charges and RG flow of strongly-coupled $\mathcal{N}=2$ theory*, JHEP **03** (2013) 006, [doi:10.1007/jhep03(2013)006](https://doi.org/10.1007/jhep03%282013%29006).

[4] E. Perlmutter, L. Rastelli, C. Vafa, and I. Valenzuela, *A CFT distance conjecture*, JHEP **10** (2021) 070, [doi:10.1007/jhep10(2021)070](https://doi.org/10.1007/jhep10%282021%29070).

[5] C. Beem, M. Lemos, P. Liendo, W. Peelaers, L. Rastelli, and B. C. van Rees, *Infinite Chiral Symmetry in Four Dimensions*, Commun. Math. Phys. **336** (2015) 1359, [doi:10.1007/s00220-014-2272-x](https://doi.org/10.1007/s00220-014-2272-x).

[6] C. Beem, W. Peelaers, L. Rastelli, and B. C. van Rees, *Chiral algebras of class S*, JHEP **05** (2015) 020.

[7] C. Beem, *Flavor Symmetries and Unitarity Bounds in $\mathcal{N}=2$ Superconformal Field Theories*, Phys. Rev. Lett. **122**, 241603 (2019), [doi:10.1103/physrevlett.122.241603](https://doi.org/10.1103/physrevlett.122.241603).

[8] M. Lemos, W. Peelaers, and L. Rastelli, *The superconformal index of class $\mathcal{S}$ theories of type D*, JHEP **05** (2014) 120, [doi:10.1007/jhep05(2014)120](https://doi.org/10.1007/jhep05%282014%29120).

[9] O. Chacaltana, J. Distler, and Y. Tachikawa, *Gaiotto Duality for the Twisted $A_{2N-1}$ Series*, [arXiv:1212.3952](https://doi.org/10.48550/arxiv.1212.3952) (2012).

[10] O. Chacaltana, J. Distler, and A. Trimm, *A Family of 4D $\mathcal{N}=2$ Interacting SCFTs from the Twisted $A_{2N}$ Series*, [arXiv:1412.8129](https://doi.org/10.48550/arxiv.1412.8129) (2014).

[11] O. Chacaltana, J. Distler, and A. Trimm, *Tinkertoys for the $E_6$ theory*, JHEP **09** (2015) 007, [doi:10.1007/jhep09(2015)007](https://doi.org/10.1007/jhep09%282015%29007).

[12] O. Chacaltana, J. Distler, and A. Trimm, *Tinkertoys for the $\mathbb{Z}_3$-twisted $D_4$ Theory*, [arXiv:1601.02077](https://doi.org/10.48550/arxiv.1601.02077) (2016).

[13] O. Chacaltana, J. Distler, A. Trimm, and Y. Zhu, *Tinkertoys for the $E_8$ Theory*, [arXiv:1802.09626](https://doi.org/10.48550/arxiv.1802.09626) (2018).

[14] Y. Tachikawa, Y. Wang, and G. Zafrir, *Comments on the twisted punctures of $A_{\text{even}}$ class S theory*, JHEP **06** (2018) 163, [doi:10.1007/jhep06(2018)163](https://doi.org/10.1007/jhep06%282018%29163).

[15] P. Agarwal, A. Sciarappa, and J. Song, *$\mathcal{N}=1$ Lagrangians for generalized Argyres–Douglas theories*, JHEP **10** (2017) 211, [doi:10.1007/jhep10(2017)211](https://doi.org/10.1007/jhep10%282017%29211).

[16] S. Giacomelli, C. Meneghelli, and W. Peelaers, *New $\mathcal{N}=2$ superconformal field theories from $\mathcal{S}$-folds*, JHEP **01** (2021) 022, [doi:10.1007/jhep01(2021)022](https://doi.org/10.1007/jhep01%282021%29022).

[17] J. Distler and G. Elliot, *On Twisted $A_{2n}$ Class-S Theories*, [arXiv:2411.17675](https://doi.org/10.48550/arxiv.2411.17675) (2024); *Even More On Twisted $A_{2n}$ Class-S Theories*, [arXiv:2411.18029](https://doi.org/10.48550/arxiv.2411.18029) (2024).

[18] G. Elliot, *Non-Simply Laced Class-S Vertex Operator Algebras*, [arXiv:2410.00735](https://doi.org/10.48550/arxiv.2410.00735) (2024).
