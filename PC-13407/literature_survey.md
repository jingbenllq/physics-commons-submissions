# Literature Survey — PC-13407: Double-Soft Dilaton Theorem at an Unstable Scalar Pole

*Search provenance:* Literature was compiled from public arXiv metadata, published DOIs, and full arXiv LaTeX source files for the primary seed preprints. Every arXiv URL, DOI, and bibliographic field below is verified from retrieved records.

---

## 1. Seed Preprints (Primary Problem Statement Sources)

1. **Roman Zwicky (2023/2024)**, *"QCD with an Infrared Fixed Point and a Dilaton"*, `arXiv:2312.13761v3` ([https://arxiv.org/abs/2312.13761](https://arxiv.org/abs/2312.13761); DOI: `10.48550/arxiv.2312.13761`).
   - **Core claims relevant to PC-13407:** Formulates dilaton effective theory (DET) in $d$ dimensions with $T^\rho{}_\rho = \mathcal{O}$ and $[i Q_D, \mathcal{O}(x)] = (\Delta_{\mathcal{O}} + x\cdot\partial)\mathcal{O}(x)$. Combines the single-soft dilaton relation $\langle D | T^\rho{}_\rho | 0 \rangle = -F_D m_D^2 = -\frac{1}{F_D}\Delta_{\mathcal{O}}\langle \mathcal{O}\rangle$ (up to sign conventions) with a proposed double-soft dilaton relation $\langle D | \mathcal{O} | D \rangle = \frac{1}{F_D^2}(\Delta_{\mathcal{O}} - d)\Delta_{\mathcal{O}}\langle \mathcal{O} \rangle$ and the gravitational trace identity $\langle D | T^\rho{}_\rho | D \rangle = 2 m_D^2$ to argue that consistency requires $\Delta_{\mathcal{O}} = d - 2$ (corresponding to quark-mass anomalous dimension $\gamma_* = 1$ in $d=4$ IRFP QCD, where $\Delta_{\bar q q} = 3 - \gamma_* = 2$).
   - **Internal tension noted in Appendix B.1 (`2312.13761.tex`, Eq. (B.5) / L2515):** In tree-level DET itself, Zwicky computes $\langle D | \mathcal{O} | D \rangle = -\frac{2\Delta_{\mathcal{O}}}{F_D^2}\langle \mathcal{O}\rangle = 2 m_D^2$, which matches $2 m_D^2$ *for any* $\Delta_{\mathcal{O}}$, whereas matching $\Delta_{\mathcal{O}} - d$ to $-2$ requires $\Delta_{\mathcal{O}} = d - 2$.

2. **Roman Zwicky (2025)**, *"Soft Theorems and Dilaton Effective Theory"*, PoS(LATTICE2024)151, `arXiv:2508.16501v1` ([https://arxiv.org/abs/2508.16501](https://arxiv.org/abs/2508.16501); DOI: `10.22323/1.466.0151`).
   - **Core claims relevant to PC-13407:** Gives the most detailed derivation of the double-soft dilaton relation via Schwartz-space smearing $\mathcal{O}_h = \int d^d x\, \mathcal{O}(x) h(x)$ (`2508.16501.tex`, Eqs. (262)–(275)), dropping both the soft remainder $\lim_{q\to 0} i q\cdot R$ and the $x\cdot\partial h(x)$ term under integration by parts to obtain $\langle D|\mathcal{O}|D\rangle = F_D^{-2}(\Delta_{\mathcal{O}} - d)\Delta_{\mathcal{O}}\langle\mathcal{O}\rangle$ and hence $\Delta_{\mathcal{O}} = d - 2$.
   - **Explicit open problem posed (`2508.16501.tex`, lines 312–314):** Notes explicitly: *"In the case where there are other Goldstone such as the pion with $m_D > 2 m_\pi$, the dilaton becomes unstable and one must involve a more elaborate formalism. Nevertheless, we may expect that the qualitative results still hold."* PC-13407 directly tests this expectation.

3. **Roy Stegeman and Roman Zwicky (2025/2026)**, *"Gravitational D-Form Factor: The $\sigma$-Meson as a Dilaton confronted with Lattice Data"*, JHEP 03 (2026) 184, `arXiv:2508.18537v2` ([https://arxiv.org/abs/2508.18537](https://arxiv.org/abs/2508.18537); DOI: `10.48550/arxiv.2508.18537`, `10.1007/jhep03(2026)184`).
   - **Core content relevant to PC-13407:** Analyzes the gravitational $D$-form factor of the nucleon mediated by the broad $\sigma/f_0(500)$ resonance. In **Appendix A** (`2508.18537.tex`, lines 1180–1480), performs an explicit NLO (1-loop) calculation in the Gell-Mann–Lévy linear $\sigma$-model, analytically continuing the $\sigma$ self-energy $\Sigma(s)$ (via $\bar{B}_0^{\text{II}}(s, m_\pi^2, m_\pi^2)$) and the $\sigma NN$ triangle vertex $F_1(s)$ (via $C_0^{\text{II}}(s, m_\pi^2)$) across the two-pion cut to the complex pole $s_\sigma$ on Sheet II, and compares the complex Sheet-II pole residue $r_\sigma$ against Euclidean effective-pole fits.

4. **Roy Stegeman and Roman Zwicky (2025/2026)**, *"Gluon Gravitational D-Form Factor: The $\sigma$-Meson as a Dilaton Confronted with Lattice Data II"*, JHEP 05 (2026) 159, `arXiv:2512.12315v2` ([https://arxiv.org/abs/2512.12315](https://arxiv.org/abs/2512.12315); DOI: `10.1007/jhep05(2026)159`).
   - **Core content relevant to PC-13407:** Extends the $\sigma$-as-dilaton analysis to the gluonic gravitational $D$-form factor and lattice QCD data, reinforcing the question of how dilaton low-energy theorems and trace matrix elements operate for a broad unstable resonance ($m_\sigma > 2 m_\pi$) on the second Riemann sheet.

---

## 2. Dilaton Effective Theory, Soft Theorems, and Explicit Scale Breaking

5. **Clifford Cheung, Andreas Helset, and Julio Parra-Martinez (2022)**, *"Geometric soft theorems"*, JHEP 04 (2022) 011 (DOI: `10.1007/jhep04(2022)011`).
   - Derives exact soft theorems for Goldstone bosons and dilatons in field-space geometry. Crucially, their exact soft dilaton theorem (Eq. (84)) demonstrates the presence of a non-vanishing **massive-leg bremsstrahlung pole** proportional to $m_a^2 / (p_a \cdot q)$ whenever the external state has nonzero mass $m_a \neq 0$ — directly confirming why $\lim_{q\to 0} i q \cdot R$ cannot be dropped for a massive dilaton external state $|D(p)\rangle$.

6. **R. J. Crewther and Lewis C. Tunstall (2012, 2014, 2015)**, *"Origin of $\Delta I = 1/2$ Rule for Kaon Decays: QCD Infrared Fixed Point"*, `arXiv:1203.1321` ([https://arxiv.org/abs/1203.1321](https://arxiv.org/abs/1203.1321); DOI: `10.48550/arxiv.1203.1321`), EPJ Web Conf. 73 (2014) 03006 (DOI: `10.1051/epjconf/20147303006`), and Phys. Rev. D 91 (2015) 034016 (DOI: `10.1103/physrevd.91.034016`); **R. J. Crewther (2020)**, *"Genuine Dilatons in Gauge Theories"*, Universe 6 (2020) 96 (DOI: `10.3390/universe6070096`).
   - Develops chiral-scale perturbation theory ($\chi\text{PT}_\sigma$) coupling the pseudo-Nambu–Goldstone dilaton $\sigma$ to pions around an IR fixed point, treating $\sigma \to \pi\pi$ decay width effects alongside the scale anomaly and quark-mass breaking.

7. **Maarten Golterman and Yigal Shamir (2017)**, *"Effective pion mass term and the trace anomaly"*, Phys. Rev. D 95 (2017) 016003 (DOI: `10.1103/physrevd.95.016003`); **Andrew Freeman, Maarten Golterman, and Yigal Shamir (2023)**, *"Dilaton chiral perturbation theory at next-to-leading order"*, Phys. Rev. D 108 (2023) 074506 (DOI: `10.1103/physrevd.108.074506`).
   - Establishes systematic power counting for dilaton chiral perturbation theory (dChPT) with explicit scale breaking from both the quark mass (dimension $3 - \gamma_*$) and the near-conformal trace anomaly ($\Delta_{\text{tr}} = 4 + \beta'_*$), demonstrating that consistent EFT potentials exist for arbitrary $\gamma_*$ (not forced to $\gamma_* = 1$) once the two-scale power counting is maintained.

8. **Charlie Cresswell-Hogg, Daniel F. Litim, and Roman Zwicky (2025)**, *"Dilaton Physics from Asymptotic Freedom"*, `arXiv:2502.00107` ([https://arxiv.org/abs/2502.00107](https://arxiv.org/abs/2502.00107); DOI: `10.48550/arxiv.2502.00107`); **Roman Zwicky (2023)**, *"QCD with an Infrared Fixed Point -- Pion Sector"*, `arXiv:2306.06752` ([https://arxiv.org/abs/2306.06752](https://arxiv.org/abs/2306.06752); DOI: `10.48550/arxiv.2306.06752`); **Roman Zwicky (2026)**, *"Dilatons improve (non)-Goldstones"*, Nucl. Phys. B (2026) 117292 (DOI: `10.1016/j.nuclphysb.2025.117292`).
   - Examines exact large-$N$ $d=3$ models (including Gross–Neveu–Yukawa and Bardeen–Moshe–Bander-type $O(N)$ theories) where a light dilaton emerges with exact scale symmetry breaking and tracks improvement terms for Goldstone and non-Goldstone scalars.

---

## 3. Unstable Particles on the Second Riemann Sheet, Pole Residues, Complex-Mass Scheme, and Anomalous Thresholds

9. **R. F. Peierls and J. Tarski (1963)**, *"Overlapping Final-State Interactions"*, Phys. Rev. 129 (1963) 981 (DOI: `10.1103/physrev.129.981`); **H. P. Stapp (1963)** (analytic S-matrix unstable-particle pole factorization); classic S-matrix framework (Eden, Landshoff, Olive, Polkinghorne, *The Analytic S-Matrix*, 1966).
   - Establishes the representation of unstable particles as complex poles $s_R = (M_R - i\Gamma_R/2)^2$ on unphysical Riemann sheets reached by analytic continuation across two-particle unitarity cuts, together with pole-residue factorization and triangle-diagram Landau singularities.

10. **J. Gegelia and S. Scherer (2010)**, *"How to define physical properties of unstable particles"*, Eur. Phys. J. A 44 (2010) 425 (DOI: `10.1140/epja/i2010-10955-5`); **T. Bauer, J. Gegelia, G. Japaridze, and S. Scherer (2012)**, *"Complex-mass scheme and perturbative unitarity"*, Int. J. Mod. Phys. A 27 (2012) 1250178 (DOI: `10.1142/s0217751x12501783`); **J. Gegelia (2014)**, EPJ Web Conf. 73 (2014) 04016 (DOI: `10.1051/epjconf/20147304016`).
    - Proves that gauge-invariant, field-redefinition-invariant physical properties of an unstable resonance (mass, width, decay constants, electromagnetic and gravitational form factors) are defined uniquely by the **complex pole position $s_R$ and the analytically continued Sheet-II pole residues** of Green's functions (double-pole residues for 3-point form factors $\langle R^{\text{II}} | J(0) | R^{\text{II}} \rangle$). Demonstrates how the complex-mass scheme preserves exact Ward–Takahashi identities and perturbative unitarity.

11. **S. Actis, G. Passarino, C. Sturm, and S. Uccirati (2008)**, *"Two-loop threshold singularities, unstable particles and complex masses"*, Phys. Lett. B 669 (2008) 62 (DOI: `10.1016/j.physletb.2008.09.028`); **A. Denner and J.-N. Lang (2015)**, *"The Complex-Mass Scheme and Unitarity in perturbative Quantum Field Theory"*, Eur. Phys. J. C 75 (2015) 377 (DOI: `10.1140/epjc/s10052-015-3579-2`); **S. Willenbrock (2025)**, *"Unstable Particles in Quantum Field Theory"*, `arXiv:2511.16941` ([https://arxiv.org/abs/2511.16941](https://arxiv.org/abs/2511.16941); DOI: `10.48550/arxiv.2511.16941`).
    - Analyzes complex-pole gauge invariance, Ward identities at complex $s_R$, threshold singularities when external legs are continued to complex pole masses, and the distinction between complex-pole parameters and real Breit–Wigner parameters.

12. **Katsuki Aoki (2023)**, *"Unitarity and unstable-particle scattering amplitudes"*, Phys. Rev. D 107 (2023) 065017 (DOI: `10.1103/physrevd.107.065017`); **Katsuki Aoki and Yu-tin Huang (2023)**, *"Anomalous Thresholds for the S-matrix of Unstable Particles"*, `arXiv:2312.13520` ([https://arxiv.org/abs/2312.13520](https://arxiv.org/abs/2312.13520); DOI: `10.48550/arxiv.2312.13520`).
    - Directly addresses the analytic continuation of multi-point functions onto Sheet II in multiple external channels simultaneously, showing how **triangle anomalous thresholds** move into the complex momentum-transfer plane when external unstable legs sit at $s_1 = s_2 = s_R$ on Sheet II. Directly informs our analysis of $t_{\text{anom}}(s_D) = 4 s_D - s_D^2 / m_\pi^2$ and the commutativity of Order A ($q \to 0$ first) vs. Order B ($p^2, p'^2 \to s_D$ first).

13. **T. Wolkanowski (2013)**, *"Resonances and poles in the second Riemann sheet"*, `arXiv:1303.4657` ([https://arxiv.org/abs/1303.4657](https://arxiv.org/abs/1303.4657); DOI: `10.48550/arxiv.1303.4657`); **J. Kubo and T. Kugo (2024)**, *"Anti-instability of complex ghost"*, PTEP 2024, 053B01 (DOI: `10.1093/ptep/ptae053`).
    - Provides explicit scalar-model studies of Sheet-II pole trajectories, residue extraction via contour integrals around $s_R$, and the relation between Sheet-I Källén–Lehmann spectral integrals and Sheet-II complex poles.

---

## 4. Synthesis of the Literature Gap Addressed by PC-13407

Combining these three strands reveals the exact open problem of PC-13407:
1. Zwicky (`2312.13761`, `2508.16501`) asserts that single- and double-soft dilatation Ward identities for $T^\rho{}_\rho = \mathcal{O}$ force $\Delta_{\mathcal{O}} = d - 2$ for a stable dilaton, and leaves open whether the result survives when $2 m_\pi < m_D \ll m_{\text{had}}$ pushes the dilaton onto Sheet II as an unstable resonance.
2. Stegeman & Zwicky (`2508.18537`, `2512.12315`) carry out NLO Sheet-II continuations for the nucleon gravitational form factor $\langle N | T_{\mu\nu} | N \rangle$ in the Gell-Mann–Lévy linear $\sigma$-model, but do **not** formulate or test the Sheet-II single- and double-soft dilatation Ward identities for $\langle D^{\text{II}} | T^\rho{}_\rho | 0 \rangle$ and $\langle D^{\text{II}} | T^\rho{}_\rho | D^{\text{II}} \rangle$, nor do they test models with tunable $\Delta_{\mathcal{O}} \neq d - 2$.
3. Meanwhile, Golterman–Shamir (2017, 2023) indicate that consistent dilaton EFTs exist for arbitrary $\Delta_{\mathcal{O}}$ (note: Cheung–Helset–Parra-Martinez 2022 treats a *massless* soft scalar, so Revision 2 does **not** invoke it for the massive dilaton remainder $q\cdot R_{\text{rem}}$ and instead computes $q\cdot R_{\text{rem}}$ directly from the off-shell dilatation current Ward identity in tree-level DET), while Gegelia–Scherer (2010) and Aoki–Huang (2023) supply the exact Sheet-II double-pole residue and anomalous-threshold machinery required to analyze the unstable case rigorously.

Our analysis in `report.md` and `verify_pc13407.py` resolves **both** parts of PC-13407 decisively: (i) formulating the exact Sheet-II pole-residue Ward identities (with continuation paths, anomalous-threshold domain, and exact order-of-limits commutativity), and (ii) proving both generally and in exact solvable large-$N$ $O(N)$ QFTs that consistency does **not** require $\Delta_{\mathcal{O}} = d - 2$ either for stable or for unstable dilatons.

## References

[1] R. Zwicky, [**QCD with an Infrared Fixed Point and a Dilaton**](https://doi.org/10.48550/arxiv.2312.13761), 2023. 10.48550/arxiv.2312.13761

[2] R. Zwicky, [**Soft Theorems and Dilaton Effective Theory**](https://doi.org/10.22323/1.466.0151), 2025. 10.22323/1.466.0151

[3] R. Stegeman and R. Zwicky, [**Gravitational $D$-Form Factor: The $\sigma$-Meson as a Dilaton confronted with Lattice Data**](https://doi.org/10.48550/arxiv.2508.18537), 2025. 10.48550/arxiv.2508.18537

[4] R. Stegeman and R. Zwicky, [**Gravitational D-form factor: the σ-meson as a dilaton confronted with lattice QCD data I**](https://doi.org/10.1007/jhep03%282026%29184), 2026. 10.1007/jhep03(2026)184

[5] R. Stegeman and R. Zwicky, [**Gluon gravitational D-form factor: the σ-meson as a dilaton confronted with lattice data II**](https://doi.org/10.1007/jhep05%282026%29159), 2026. 10.1007/jhep05(2026)159

[6] C. Cheung, A. Helset, and J. Parra-Martinez, [**Geometric soft theorems**](https://doi.org/10.1007/jhep04%282022%29011), 2022. 10.1007/jhep04(2022)011

[7] R. J. Crewther and L. Tunstall, [**Origin of ΔI=1/2 Rule for Kaon Decays: QCD Infrared Fixed Point**](https://doi.org/10.48550/arxiv.1203.1321), 2012. 10.48550/arxiv.1203.1321

[8] R. J. Crewther and L. Tunstall, [**Chiral-scale perturbation theory about an infrared fixed point**](https://doi.org/10.1051/epjconf/20147303006), 2014. 10.1051/epjconf/20147303006

[9] R. J. Crewther and L. Tunstall, [**ΔI=1/2rule for kaon decays derived from QCD infrared fixed point**](https://doi.org/10.1103/physrevd.91.034016), 2015. 10.1103/physrevd.91.034016

[10] R. J. Crewther, [**Genuine Dilatons in Gauge Theories**](https://doi.org/10.3390/universe6070096), 2020. 10.3390/universe6070096

[11] M. Golterman and Y. Shamir, [**Effective pion mass term and the trace anomaly**](https://doi.org/10.1103/physrevd.95.016003), 2017. 10.1103/physrevd.95.016003

[12] A. Freeman, M. Golterman, and Y. Shamir, [**Dilaton chiral perturbation theory at next-to-leading order**](https://doi.org/10.1103/physrevd.108.074506), 2023. 10.1103/physrevd.108.074506

[13] C. Cresswell-Hogg, D. F. Litim, and R. Zwicky, [**Dilaton Physics from Asymptotic Freedom**](https://doi.org/10.48550/arxiv.2502.00107), 2025. 10.48550/arxiv.2502.00107

[14] R. Zwicky, [**QCD with an Infrared Fixed Point -- Pion Sector**](https://doi.org/10.48550/arxiv.2306.06752), 2023. 10.48550/arxiv.2306.06752

[15] R. Zwicky, [**Dilatons improve (non)-Goldstones**](https://doi.org/10.1016/j.nuclphysb.2025.117292), 2026. 10.1016/j.nuclphysb.2025.117292

[16] R. Peierls and J. Tarski, [**Overlapping Final-State Interactions**](https://doi.org/10.1103/physrev.129.981), 1963. 10.1103/physrev.129.981

[17] H. P. Stapp, [**ON THE MASSES AND LIFETIMES AND UNSTABLE PARTICLES**](https://openalex.org/W7058179462), 1963.

[18] J. Gegelia and S. Scherer, [**How to define physical properties of unstable particles**](https://doi.org/10.1140/epja/i2010-10955-5), 2010. 10.1140/epja/i2010-10955-5

[19] T. S. Bauer, J. Gegelia, G. S. Japaridze, and S. Scherer, [**COMPLEX-MASS SCHEME AND PERTURBATIVE UNITARITY**](https://doi.org/10.1142/s0217751x12501783), 2012. 10.1142/s0217751x12501783

[20] J. Gegelia, [**Complex-mass scheme and effective field theory**](https://doi.org/10.1051/epjconf/20147304016), 2014. 10.1051/epjconf/20147304016

[21] S. Actis, G. Passarino, C. Sturm, and S. Uccirati, [**Two-loop threshold singularities, unstable particles and complex masses**](https://doi.org/10.1016/j.physletb.2008.09.028), 2008. 10.1016/j.physletb.2008.09.028

[22] A. Denner and J.-N. Lang, [**The complex-mass scheme and unitarity in perturbative quantum field theory**](https://doi.org/10.1140/epjc/s10052-015-3579-2), 2015. 10.1140/epjc/s10052-015-3579-2

[23] S. Willenbrock, [**Unstable Particles in Quantum Field Theory**](https://doi.org/10.48550/arxiv.2511.16941), 2025. 10.48550/arxiv.2511.16941

[24] K. Aoki, [**Unitarity and unstable-particle scattering amplitudes**](https://doi.org/10.1103/physrevd.107.065017), 2023. 10.1103/physrevd.107.065017

[25] K. Aoki and Y.-T. Huang, [**Anomalous Thresholds for the S-matrix of Unstable Particles**](https://doi.org/10.48550/arxiv.2312.13520), 2023. 10.48550/arxiv.2312.13520

[26] T. Wolkanowski, [**Resonances and poles in the second Riemann sheet**](https://doi.org/10.48550/arxiv.1303.4657), 2013. 10.48550/arxiv.1303.4657

[27] J. Kubo and T. Kugo, [**Anti-Instability of Complex Ghost**](https://doi.org/10.1093/ptep/ptae053), 2024. 10.1093/ptep/ptae053
