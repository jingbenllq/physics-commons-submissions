# Literature Survey: Absolute Convergence of the Scalar OPE in a Conformally Broken Vacuum (PC-14060)

## Scope & Methodology

This survey synthesizes the published and preprint literature governing **PC-14060**: whether the position-space scalar operator product expansion (OPE)
$$\langle \mathcal{O}_i(x)\mathcal{O}_j(0)\rangle_v = \sum_{k \text{ scalar primary}} g_{ij}^k \langle \mathcal{O}_k \rangle_v |x|^{\Delta_k - \Delta_i - \Delta_j}$$
for two scalar primaries $\mathcal{O}_i, \mathcal{O}_j$ in a Poincaré-invariant conformally broken vacuum $|v\rangle$ on the moduli space of a local unitary interacting CFT ($d > 2$, finite $C_T$) is **absolutely convergent** and **equal** to the exact two-point function at every finite nonzero Euclidean separation $|x| > 0$, at fixed nonzero coupling within the full theory.

*Retrieval Note*: All claims and bibliographic entries below are verified from published DOIs and canonical arXiv records for the seed papers (arXiv:1708.02220, arXiv:2406.02679, arXiv:2405.19043, arXiv:1208.6449, arXiv:1105.3375, arXiv:1411.1785) and cited companion literature.

---

## 1. Seed References & Direct Literature on Broken-Vacuum OPE Convergence

### 1.1 Unbroken-Vacuum Benchmark: Pappadopulo, Rychkov, Espin & Rattazzi (2012)
- **Citation**: Duccio Pappadopulo, Slava Rychkov, Johnny Espin, Riccardo Rattazzi, *"Operator product expansion convergence in conformal field theory"*, Phys. Rev. D 86, 105043 (2012), DOI: `10.1103/physrevd.86.105043` (arXiv:1208.6449).
- **Core Results**:
  - Establishes OPE convergence in the **unbroken conformal vacuum** $|0\rangle$ via radial quantization on the cylinder $S^{d-1} \times \mathbb{R}$, assuming a complete Hilbert space of normalizable states on $S^{d-1}$ with diagonalizable dilatation Hamiltonian $D$.
  - Flat-space correlators with inversion-invariant ($x \mapsto x/x^2$) operator insertions compute radial-quantization state norms.
  - Convergence of the 4-point function OPE is proved **without assumptions on OPE coefficient sizes or density of states**, improving upon earlier axiomatic proofs (Mack 1977, Luscher 1976) by also deriving exponential convergence rates via Tauberian bounds on $\sum_{\Delta_k \le \Delta} |g_{ii}^k|^2$.
  - Companion radial-coordinate refinement: Matthijs Hogervorst & Slava Rychkov, *"Radial coordinates for conformal blocks"*, Phys. Rev. D 87, 106004 (2013), DOI: `10.1103/physrevd.87.106004`; textbook exposition in Marc Gillioz, *"Conformal Field Theory for Particle Physicists"* (2023), DOI: `10.1007/978-3-031-27086-4`.
- **Relevance to PC-14060**: Provides the unconditional polynomial Tauberian bound on the unbroken CFT OPE coefficients $\sum_{\Delta_k \le \Delta} |g_{ij}^k|^2 \le C_{ij} \Delta^{2\min(\Delta_i,\Delta_j)}$; however, its norm proof relies directly on inversion invariance of the conformal vacuum $|0\rangle$, which is **broken** by $|v\rangle$.

### 1.2 Explicit Recognition of the Open Problem: Karananas & Shaposhnikov (2018)
- **Citation**: Georgios K. Karananas & Mikhail Shaposhnikov, *"CFT data and spontaneously broken conformal invariance"*, Phys. Rev. D 97, 045009 (2018), DOI: `10.1103/physrevd.97.045009` (arXiv:1708.02220).
  - *Authorship Correction*: The problem seed list parenthetically attributed arXiv:1708.02220 (PRD 97, 045009) to "Karananas-Monin"; the verified authors of PRD 97, 045009 (arXiv:1708.02220) are Georgios K. Karananas and Mikhail Shaposhnikov.
- **Core Results**:
  - Formulates consistency constraints linking unbroken CFT data $(g_{ij}^k, \Delta_k)$ to spontaneously broken-phase correlation functions and dilaton low-energy behavior.
  - Explicitly states that **it is not known whether the conformal OPE series converges in CFTs with a spontaneously broken vacuum**, because existing convergence proofs (Mack 1977, Pappadopulo et al. 2012) were derived exclusively for unbroken vacua.
  - Identifies OPE convergence and analytic continuation into the IR regime as the central obstacle to turning broken-phase identities into rigorous CFT bootstrap constraints.

### 1.3 Moduli-Space Bootstrap & Cardy-Like State Formulation: Cuomo, Rastelli & Sharon (2024)
- **Citations**:
  1. Gabriel Cuomo, Leonardo Rastelli & Adar Sharon, *"Moduli Spaces in CFT: Bootstrap Equation in a Perturbative Example"*, JHEP 12 (2024) 144, DOI: `10.48550/arxiv.2406.02679` (arXiv:2406.02679; `https://arxiv.org/abs/2406.02679`).
  2. Gabriel Cuomo, Leonardo Rastelli & Adar Sharon, *"Moduli Spaces in CFT: Large Charge Operators"*, DOI: `10.48550/arxiv.2406.19441` (arXiv:2406.19441; `https://arxiv.org/abs/2406.19441`).
- **Core Results**:
  - Combines the scalar OPE with the Källén–Lehmann spectral decomposition on the moduli space to derive the **moduli-space bootstrap equation** (Eq. 2.12 of arXiv:2406.02679):
    $$\sum_k g_{ij}^k \xi_k L^{\Delta_k - \Delta_i - \Delta_j} - \xi_i \xi_j = v^{-\Delta_i - \Delta_j} \int dm^2 \, \rho_{ij}(m^2) G_{m^2}(x), \qquad L = v|x|,$$
    where $G_{m^2}(x) = \frac{m^{d-2}}{(2\pi)^{d/2}(m|x|)^{(d-2)/2}} K_{(d-2)/2}(m|x|)$.
  - Rewrites the broken-vacuum two-point function in radial quantization via a **Cardy-like state at infinity** $\langle v, \vec\phi |$ (Eq. 2.15):
    $$\langle \mathcal{O}_i(x)\mathcal{O}_j(0)\rangle_v = {}_{\text{rad}}\langle v, \vec\phi | \mathcal{O}_i(x)\mathcal{O}_j(0) | 0 \rangle_{\text{rad}} = \sum_{l,k} (\mathcal{N}^{-1})_{lk} \xi_k v^{\Delta_k} {}_{\text{rad}}\langle 0 | \mathcal{O}_k(\infty)\mathcal{O}_i(x)\mathcal{O}_j(0) | 0 \rangle_{\text{rad}}$$.
  - Argues that it is **plausible** that the short-distance OPE is **absolutely convergent for any $|x| < \infty$** "under mild assumptions", noting that a **sufficient condition** is that the radial-quantization state at infinity has **finite norm**—which holds in free field theory and is argued to hold to all orders in perturbation theory.
  - Tests the bootstrap equation explicitly in the **real ABC model** ($W = \frac{g}{2} ABC$ in $d = 4 - \epsilon$, a minimal perturbative 3d $\mathcal{N}=1$ moduli-space model), finding that reproducing moduli-space correlators at arbitrary distances from the OPE requires CFT data to arbitrarily high order in $\epsilon$ and reflects nontrivial relations among CFT data.
  - In the companion paper (arXiv:2406.19441), analyzes large-charge semiclassical states on the cylinder $S^{d-1} \times \mathbb{R}$, proving linear growth $\Delta(Q) \sim \alpha_0 Q$ along moduli spaces and interpreting moduli-space resonant states as quantum scar states.
- **Relevance to PC-14060**: Directly motivates the radial-quantization Cardy-state strategy, while explicitly leaving a **non-perturbative** proof of finite state norm at fixed nonzero coupling open ("seems plausible... under mild assumptions... we will argue that it remains true to all orders in perturbation theory").

### 1.4 Coulomb Branch of $\mathcal{N}=4$ SYM: Ivanovskiy et al. (2024) & Coronado, Komatsu & Zarembo (2025)
- **Citations**:
  1. Vyacheslav Ivanovskiy, Shota Komatsu, V. Mishnyakov, Nikolay Terziev, Nikita Zaigraev & Konstantin Zarembo, *"Vacuum Condensates on the Coulomb Branch"*, DOI: `10.48550/arxiv.2405.19043` (arXiv:2405.19043; `https://arxiv.org/abs/2405.19043`).
  2. Frank Coronado, Shota Komatsu & Konstantin Zarembo, *"Coulomb Branch and Integrability"*, DOI: `10.48550/arxiv.2506.07222` (arXiv:2506.07222; `https://arxiv.org/abs/2506.07222`).
- **Core Results**:
  - Studies the Higgsed Coulomb branch $U(N) \to U(1) \times U(N-1)$ of planar $\mathcal{N}=4$ SYM at weak coupling via integrable spin-chain boundary-state overlaps.
  - Computes one-loop two-point functions in the $\ell = 1$ sector and shows that **the radius of convergence of the OPE in position space is infinite up to the one-loop order computed**.
  - Notes that $1/N$ corrections govern the leading large-distance algebraic decay of connected correlators via dilaton exchange.
  - Proposes a conjectural nonperturbative formula Eq. (6.48) linking Coulomb-branch correlators to large-charge insertions at the conformal point (with a holographic probe D3-brane interpretation in $\text{AdS}_5$), while explicitly leaving finite-coupling asymptotic verification and CFT-axiom derivation as open problems.
  - Coronado–Komatsu–Zarembo (2025) extend single-trace non-BPS one-point functions on the planar Coulomb branch to finite 't Hooft coupling via a closed-form determinant expression valid asymptotically for sufficiently long operators up to wrapping corrections.
- **Relevance to PC-14060**: Provides the exact planar vs. finite-$N$ $\mathcal{N}=4$ SYM testbed. Crucially, as demonstrated in our main analysis, the probe D3-brane holographic dual at $N = \infty, \lambda \gg 1$ exhibits a **strictly finite** position-space radius of convergence $R_a = 2 z_0 = \frac{\sqrt{\lambda}}{\pi M_W}$ due to bulk lightcone reflection—directly demonstrating why the finite-$C_T$ hypothesis in PC-14060 is indispensable!

### 1.5 All-Orders Perturbative OPE Convergence: Hollands, Kopper, Holland & Fröb (2012–2016)
- **Citations**:
  1. Stefan Hollands & Christoph Kopper, *"The Operator Product Expansion Converges in Perturbative Field Theory"*, Commun. Math. Phys. 313, 257–290 (2012), DOI: `10.1007/s00220-012-1457-4` (arXiv:1105.3375; `https://arxiv.org/abs/1105.3375`).
  2. Jan Holland & Stefan Hollands, *"Operator product expansion algebra"*, J. Math. Phys. 54, 072302 (2013), DOI: `10.1063/1.4810780`.
  3. Jan Holland, Stefan Hollands & Christoph Kopper, *"The Operator Product Expansion Converges in Massless $\varphi_4^4$-Theory"*, Commun. Math. Phys. 342, 385–440 (2016), DOI: `10.1007/s00220-015-2486-6` (arXiv:1411.1785; `https://arxiv.org/abs/1411.1785`).
  4. Markus B. Fröb & Jan Holland, *"All-order existence of and recursion relations for the operator product expansion in Yang-Mills theory"*, DOI: `10.48550/arxiv.1603.08012` (arXiv:1603.08012; `https://arxiv.org/abs/1603.08012`).
- **Core Results**:
  - Using Wilson–Wegner–Polchinski flow equations, proves that in both massive and massless Euclidean $\varphi_4^4$ theory at **any fixed finite loop order $l$**, the OPE remainder truncated at dimension $\Delta$ with $n$ spectator fields satisfies the factorial decay bound (Eq. 7 of Hollands–Kopper 2012; Eq. 4 of Holland–Hollands–Kopper 2015):
    $$\left| R_\Delta^{(l)} \right| \le C(n, l, A, B, \hat f) \cdot \frac{1}{\sqrt{\Delta!}} \left(\tilde{K} m |x| \sup\left(1, \frac{|\vec p|_n}{m}\right)^{n+2l+1}\right)^\Delta$$.
  - Consequently, for compactly supported momentum-space spectator test functions (or super-exponential decay $|\hat F_i(p)| \lesssim e^{-|p|^a}$ with $a > 2(N+2L+3)$), the OPE converges at **arbitrary finite Euclidean distances** at every fixed loop order.
  - Crucially, the constant $\tilde{K} = \tilde{K}(n, l)$ depends on the loop order $l$ (and grows factorially in $l$), so these proofs **strictly hold at fixed finite loop order** and make **no statement about non-perturbative convergence at fixed nonzero coupling**.

---

## 2. Adjacent Benchmarks: Large-$N$ Moduli Spaces, Thermal CFTs, and Coulomb-Branch Structure

### 2.1 Large-$N$ Tricritical $O(N)$ $(\vec\phi^2)^3$ Model (BMB): Omid, Semenoff & Wijewardhana (2016)
- **Citation**: Hamid Omid, Gordon W. Semenoff & L. C. R. Wijewardhana, *"Light dilaton in the large N tricritical O(N) model"*, Phys. Rev. D 94, 125017 (2016), DOI: `10.1103/physrevd.94.125017`.
- **Core Results**:
  - At $N = \infty$, the 3d tricritical $O(N)$ vector model has an exact moduli space with spontaneously broken scale invariance and an exact massless dilaton pole in $\langle \delta\chi(p)\delta\chi(-p)\rangle$.
  - At next-to-leading order in $1/N$, scale invariance is violated by logarithmic terms in the effective action and the dilaton becomes a **tachyon**, demonstrating that the non-supersymmetric BMB moduli space does **not** survive at finite $N$ (finite $C_T$).

### 2.2 Thermal CFTs & Defect Comparisons: Finite-Radius OPE Benchmarks
- **Citations**:
  1. Luca Iliesiu, Murat Koloğlu, Raghu Mahajan, Eric Perlmutter & David Simmons-Duffin, *"The conformal bootstrap at finite temperature"*, JHEP 10 (2018) 070, DOI: `10.1007/jhep10(2018)070`.
  2. Julien Barrat, Enrico Marchetto, Alessio Miscioscia & Elli Pomoni, *"Thermal Bootstrap for the Critical $O(N)$ Model"*, Phys. Rev. Lett. 134, 211604 (2025), DOI: `10.1103/physrevlett.134.211604`.
  3. Julien Barrat, Bartomeu Fiol, Enrico Marchetto, Alessio Miscioscia & Elli Pomoni, *"Report on scipost_202408_00012v1"* (2024), DOI: `10.21468/scipost.report.10167`.
- **Core Contrast**: In thermal CFTs on $S^1_\beta \times \mathbb{R}^{d-1}$, the OPE has a **strictly finite** radius of convergence $|x| < \beta$ due to periodic thermal image singularities at $\tau = \pm \beta$ along the Euclidean time circle. In contrast, a Poincaré-invariant moduli-space vacuum $|v\rangle$ lives on flat $\mathbb{R}^d$ without compactified Euclidean time, removing geometric image singularities—though, as shown in our analysis, infinite towers of equally spaced massive states or planar bulk-cone echoes can generate **Lorentzian-axis** singularities at $r = \pm i t_*$ that play an analogous convergence-limiting role!

### 2.3 4d $\mathcal{N}=2$ Coulomb Branch Geometry & Superconformal Manifolds
- **Citations**:
  - Philip C. Argyres, Cody Long & Mario Martone, *"The singularity structure of scale-invariant rank-2 Coulomb branches"*, JHEP 05 (2018) 086, DOI: `10.1007/jhep05(2018)086`.
  - Philip C. Argyres & Mario Martone, *"Construction and classification of Coulomb branch geometries"*, DOI: `10.48550/arxiv.2003.04954`.
  - Mario Martone, *"Towards the classification of rank-$r$ $\mathcal{N}=2$ SCFTs. Part I"*, JHEP 12 (2020) 021, DOI: `10.1007/jhep12(2020)021`.
  - Eric Perlmutter, Leonardo Rastelli, Cumrun Vafa & Irene Valenzuela, *"A CFT distance conjecture"*, JHEP 10 (2021) 070, DOI: `10.1007/jhep10(2021)070`.
  - Vasilis Niarchos, Constantinos Papageorgakis, Alessandro Pini & Elli Pomoni, *"(Mis-)matching type-B anomalies on the Higgs branch"* (2021).

---

## 3. Summary Table of Literature Status on Broken-Vacuum OPE Convergence

| Regime / Model | Reference | Finite $C_T$? | Coupling Regime | Position-Space OPE Radius $R_a$ | Status in Literature |
|---|---|---|---|---|---|
| Unbroken CFT vacuum $|0\rangle$ | Pappadopulo et al. (2012) | Yes | Non-perturbative | Closest other operator insertion | **Proved** |
| Massive / massless $\varphi_4^4$ | Hollands–Kopper (2012); Holland–Hollands–Kopper (2015) | Yes | Fixed finite loop order $l$ | $R_a = \infty$ (per loop order) | **Proved** (perturbative only) |
| Real ABC model ($d = 4-\epsilon$) | Cuomo–Rastelli–Sharon (2024) | Yes | Tree / 1-loop (argued all-order pert.) | $R_a = \infty$ | **Checked at 1-loop**; non-perturbative open |
| Planar $\mathcal{N}=4$ SYM Coulomb branch | Ivanovskiy et al. (2024) | **No** ($N = \infty$) | Tree / 1-loop ($\ell=1$ sector) | $R_a = \infty$ at 1-loop; **$R_a = 2z_0 < \infty$ at $\lambda \gg 1$ (this work)** | **1-loop checked**; strong-coupling finite-$R_a$ derived here |
| Thermal CFT ($S_\beta^1 \times \mathbb{R}^{d-1}$) | Iliesiu et al. (2018); Barrat et al. (2025) | Yes | Non-perturbative | $R_a = \beta < \infty$ | **Proved** (thermal image bound) |
| General moduli-space CFT ($d > 2$, finite $C_T$) | Karananas–Shaposhnikov (2018); Cuomo–Rastelli–Sharon (2024) | Yes | **Fixed nonzero coupling (full theory)** | **Conjectured $\infty$; unproved non-perturbatively** | **Open** (core target of PC-14060) |

## References

[1] D. Pappadopulo, S. Rychkov, J. Espin, and R. Rattazzi, [**Operator product expansion convergence in conformal field theory**](https://doi.org/10.1103/physrevd.86.105043), 2012. 10.1103/physrevd.86.105043

[2] M. Hogervorst and S. Rychkov, [**Radial coordinates for conformal blocks**](https://doi.org/10.1103/physrevd.87.106004), 2013. 10.1103/physrevd.87.106004

[3] M. Gillioz, [**Conformal Field Theory for Particle Physicists**](https://doi.org/10.1007/978-3-031-27086-4), 2023. 10.1007/978-3-031-27086-4

[4] G. K. Karananas and M. Shaposhnikov, [**CFT data and spontaneously broken conformal invariance**](https://doi.org/10.1103/physrevd.97.045009), 2018. 10.1103/physrevd.97.045009

[5] G. Cuomo, L. Rastelli, and A. Sharon, [**Moduli Spaces in CFT: Bootstrap Equation in a Perturbative Example**](https://doi.org/10.48550/arxiv.2406.02679), 2024. 10.48550/arxiv.2406.02679

[6] G. Cuomo, L. Rastelli, and A. Sharon, [**Moduli Spaces in CFT: Large Charge Operators**](https://doi.org/10.48550/arxiv.2406.19441), 2024. 10.48550/arxiv.2406.19441

[7] V. Ivanovskiy, S. Komatsu, V. Mishnyakov, N. Terziev, N. Zaigraev, and K. Zarembo, [**Vacuum Condensates on the Coulomb Branch**](https://doi.org/10.48550/arxiv.2405.19043), 2024. 10.48550/arxiv.2405.19043

[8] F. Coronado, S. Komatsu, and K. Zarembo, [**Coulomb Branch and Integrability**](https://doi.org/10.48550/arxiv.2506.07222), 2025. 10.48550/arxiv.2506.07222

[9] S. Hollands and C. Kopper, [**The Operator Product Expansion Converges in Perturbative Field Theory**](https://doi.org/10.1007/s00220-012-1457-4), 2012. 10.1007/s00220-012-1457-4

[10] J. Holland and S. Hollands, [**Operator product expansion algebra**](https://doi.org/10.1063/1.4810780), 2013. 10.1063/1.4810780

[11] J. Holland, S. Hollands, and C. Kopper, [**The Operator Product Expansion Converges in Massless $\varphi_4^4$-Theory**](https://doi.org/10.1007/s00220-015-2486-6), 2015. 10.1007/s00220-015-2486-6

[12] M. B. Fröb and J. Holland, [**All-order existence of and recursion relations for the operator product expansion in Yang-Mills theory**](https://doi.org/10.48550/arxiv.1603.08012), 2016. 10.48550/arxiv.1603.08012

[13] H. Omid, G. W. Semenoff, and L. C. R. Wijewardhana, [**Light dilaton in the large N tricritical O(N) model**](https://doi.org/10.1103/physrevd.94.125017), 2016. 10.1103/physrevd.94.125017

[14] L. Iliesiu, M. Koloğlu, R. Mahajan, E. Perlmutter, and D. Simmons-Duffin, [**The Conformal Bootstrap at Finite Temperature**](https://arxiv.org/abs/1802.10266), *arxiv.org*, 2018. 10.1007/JHEP10(2018)070

[15] J. Barrat, E. Marchetto, A. Miscioscia, and E. Pomoni, [**Thermal Bootstrap for the Critical O ( N ) Model**](https://doi.org/10.1103/physrevlett.134.211604), 2025. 10.1103/physrevlett.134.211604

[16] J. Barrat, B. Fiol, E. Marchetto, A. Miscioscia, and E. Pomoni, [**Report on scipost_202408_00012v1**](https://doi.org/10.21468/scipost.report.10167), 2024. 10.21468/scipost.report.10167

[17] P. C. Argyres, C. Long, and M. Martone, [**The singularity structure of scale-invariant rank-2 Coulomb branches**](https://doi.org/10.1007/jhep05%282018%29086), 2018. 10.1007/jhep05(2018)086

[18] P. C. Argyres and M. Martone, [**Construction and classification of Coulomb branch geometries**](https://doi.org/10.48550/arxiv.2003.04954), 2020. 10.48550/arxiv.2003.04954

[19] M. Martone, [**Towards the classification of rank-$r$ $\mathcal{N}=2$ SCFTs. Part I. Twisted partition function and central charge formulae**](https://doi.org/10.1007/jhep12%282020%29021), 2020. 10.1007/jhep12(2020)021

[20] E. Perlmutter, L. Rastelli, C. Vafa, and I. Valenzuela, [**A CFT distance conjecture**](https://doi.org/10.1007/jhep10%282021%29070), 2021. 10.1007/jhep10(2021)070

[21] V. Niarchos, C. Papageorgakis, A. Pini, and E. Pomoni, [**(Mis-)matching type-B anomalies on the Higgs branch**](https://openalex.org/W3125646457), 2021.
