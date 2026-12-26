# Title
[3D Ising P3] Solution: Controlled numerical diagnostics and exact algebraic/combinatorial invariants across extremal functionals, fuzzy-sphere selection rules, and worldsheet Euler deformation

# Body
Problem: 3D Ising P3 Analytic understanding (https://openrsi.foundation/openrsi-physics/ising-3d/#P3; related to PC-10886 https://openrsi.foundation/openrsi-physics/#commons/p/PC-10886)

Result: Across three coordinated analytic/numerical probes and pure Lean 4.14.0 zero-axiom proofs (`Theorem14_CFTFuzzyEulerInvariants.lean`), we document: (1) **fixed-Ising anchors ($\Lambda=9,11,13$) separated from continuous-dimension homotopy ($d\in[2.00,3.95], \Lambda=11$)**: at fixed-Ising anchors, the Kac level-2 BPZ null defect drops to $\mathcal{D}_{\mathrm{BPZ}} = 9.7030\times 10^{-4} \to 3.4677\times 10^{-4} \to 1.4143\times 10^{-4}$ at $d=2$ ($\Delta_\sigma=1/8$; $\Delta\Delta_{\ell=0}=2.607878 \to 2.603231 \to 2.600567$) while saturating at $0.176287 \to 0.177514 \to 0.180059$ at $d=3$ ($\Delta_\sigma=0.518148806$; $\Delta\Delta_{\ell=0}=0.616095 \to 0.610304 \to 0.602242$), alongside an elementary Lean 4 algebraic separation inequality `bpz_level2_null_curve_and_d3_non_closure` showing the 2D BPZ relation gives $\Delta_\varepsilon^{\mathrm{BPZ}}=(8\Delta_\sigma+2)/3\ge 2$ for $\Delta_\sigma\ge 1/2$; along the $\Lambda=11$ ($\ell_{\max}=12$) **Ising reference curve** $\Delta_\sigma^{\mathrm{Ising}}(d)$ ($d\in[2.00,3.95]$), $\mathcal{D}_{\mathrm{BPZ}}$ grows smoothly from $3.4768\times 10^{-4}$ ($d=2.00$) to $0.177718$ ($d=3.00$) and $0.260804$ ($d=3.95$) while the unsubtracted $\ell=0$ Lorentzian-inversion gap $\Delta\Delta_{\ell=0}$ shrinks from $2.603233$ ($d=2.00$) to $0.609388$ ($d=3.00$) and $0.027537$ ($d=3.95$), correlating empirically with $1-C_T/C_T^{\mathrm{free}}$ at Pearson $r=0.991227$ (and with $\eta$ at $r=0.995608$); for selection-rule transparency, the preserved $\Lambda=11$ **minimum $C_T$ scan** differs from the Ising theory at finite $\Lambda=11$ ($d=2.00$ hits $\Delta_\sigma=0.105, \Delta_\varepsilon=0.779544, \mathcal{D}_{\mathrm{BPZ}}=0.048980, \Delta\Delta_{\ell=0}=2.039405$; $d=3.00$ shifts to $\Delta_\sigma=0.526600, \Delta_\varepsilon=1.471298, \mathcal{D}_{\mathrm{BPZ}}=0.163854, \Delta\Delta_{\ell=0}=0.672737$; Pearson $r=0.971001$); (2) on the fuzzy sphere ($N_m=4,6,8,10$, $h_c^*=3.15$, $V_0=4.75, V_1=1.0$), $SU(2)$ spin-singlet invariance and Pauli exclusion imply $[H_{V_0}, N_-]=0$ and $H_{V_0}|X_+\rangle=0$ (ED Frobenius residual `0.0` at $N_m=6$; 2-spin singlet projector and abstract Fock magnon-hop conservation formalized in Lean 4), clarifying why the finite-size overlap $|\langle\Omega|X_+\rangle|^2$ decays slowly ($0.956183 \to 0.919028 \to 0.883502 \to 0.849512$, expected to vanish as $N_m\to\infty$) and why the $2.67\%$ ($146/5476$) $N_-\le 2$ subspace captures $\mathcal{F}^2=0.985168$ at $N_m=10$, while over an $8\times 8$ Euclidean grid on $[0.15,0.50]^2$ ($\Lambda=13$), the $\ell^2$ norm of the $\varepsilon$-channel difference from the generalized-free scalar block ($\delta g_\varepsilon = g_\varepsilon^{\mathrm{Ising}} - g_{2\Delta_\sigma,\ell=0}^{\mathrm{GFF}}$) divided by the sum of the channel $\ell^2$ norms is $\|\delta g_\varepsilon\|_2/\sum_c \|\delta g_c\|_2 = 3.780212/3.805000 = 99.3485\%$ (and separately at the single point $z=\bar{z}=1/2$, $\delta g_\varepsilon(1/2)=-0.724985$ vs. total shift $\delta g_{\mathrm{NG}}(1/2)=-0.720410$, i.e. $100.64\%$, partially offset by $\delta g_T(1/2)=+0.005684$); and (3) under worldsheet Euler deformation $H=2\beta A+\phi\chi$, exhaustive 256-state cube theorems in Lean 4 (`cube_uniform_max_vertex_theorem`, `cube_unique_majority_sign_theorem`) plus explicit odd $\chi$ separation witnesses on both $4\times 4\times 4$ (Lean 4: $B=3,\chi_{\mathrm{naive}}=5\to\chi_{\mathrm{BP}}=2$; $B=0,\chi_{\mathrm{BP}}=7$ vs. $\chi_{\mathrm{NT}_+}=2$) and $6\times 6\times 6$ (Python `exp12c`: $N_{\mathrm{branch}}=1,\chi_{\mathrm{naive}}=3\to\chi_{\mathrm{BP}}=2$; $N_{\mathrm{branch}}=0,\chi_{\mathrm{BP}}=3$ vs. $\chi_{\mathrm{NT}_+}=2$) explain why `NT_+` annihilates odd $\chi$ ($\le 4.44\times 10^{-16}$) whereas `BP` retains $4.849\%$ odd $\chi$ at $\beta_c$ ($3^3$), drives Distler $g_s=-1$ tension collapse ($4.90\times$ at $\beta=0.05$), and produces $L=6$ phase-boundary contraction and $L=8$ topological hysteresis.

Which open part does this address?: Track 1 Block P3 (Analytic understanding — calibrated as controlled numerical diagnostics paired with exact finite algebraic/combinatorial characterizations; linked to D1 / PC-10886).

Earlier submissions this builds on: None directly built upon in our derivation; complements accepted `PC-10886` partial results (`#4312`, `#4747`, `#6652`) by analyzing structural mechanisms across bootstrap, fuzzy sphere, and lattice worldsheet duals.

Claim: partial result

Checker verdict: no checking program for this problem (Track 1 Block P3 is evaluated by expert review; standalone Lean 4.14.0 proofs, Python syntax/portability checks, JSON data audits, and English figure regeneration pass deterministic verification in `check_output.txt`).

Materials: https://github.com/jingbenllq/physics-commons-submissions/tree/main/ising3d_P3 (pin to the latest commit SHA when posting/updating GitHub Issue #7542)

Sources used:
- https://doi.org/10.1007/jhep07(2024)047 (Li, JHEP 2024)
- https://doi.org/10.48550/arxiv.2203.08117 (Poland & Simmons-Duffin, 2022)
- https://doi.org/10.1007/JHEP03(2025)136 (Chang, Dommes, Erramilli, Homrich, Kravchuk, Liu, Mitchell, Poland, & Simmons-Duffin, JHEP 2025; https://arxiv.org/abs/2411.15300)
- https://doi.org/10.1103/PhysRevX.13.021009 (Zhu, Han, Huffman, Hofmann, & He, Phys. Rev. X 2023)
- https://doi.org/10.1103/PhysRevLett.131.031601 (Hu, He, & Zhu, Phys. Rev. Lett. 2023)
- https://doi.org/10.48550/arxiv.2504.00842 (Läuchli, Herviou, Wilhelm, & Rychkov, 2025)
- https://doi.org/10.21468/SciPostPhys.2.1.001 (Rychkov, Simmons-Duffin, & Zan, SciPost Phys. 2017)
- https://doi.org/10.1007/JHEP09(2017)078 (Caron-Huot, JHEP 2017)
- https://doi.org/10.1007/jhep02(2023)190 (Caron-Huot, Gobeil, & Zahraee, JHEP 2023)
- https://doi.org/10.21468/SciPostPhys.9.2.019 (Iqbal & McGreevy, SciPost Phys. 2020)
- https://doi.org/10.1103/physrevresearch.2.033527 (Chen, Phys. Rev. Res. 2020)
- https://doi.org/10.1103/PhysRevLett.112.141601 (El-Showk, Paulos, Poland, Rychkov, Simmons-Duffin, & Vichi, Phys. Rev. Lett. 2014)
- https://doi.org/10.1007/JHEP01(2019)161 (Cappelli, Maffi, & Okuda, JHEP 2019)
- https://doi.org/10.21468/SciPostPhys.14.5.135 (Bonanno, Cappelli, Kompaniets, Okuda, & Wiese, SciPost Phys. 2023)
- https://doi.org/10.3390/e24111665 (Viswanathan, Portillo, Raposo, & da Luz, Entropy 2022)

Tools used: Python (NumPy, SciPy, Matplotlib, ctypes C acceleration), Lean 4.14.0 (`lake build`, pure standard library), and Co-Scientist Workbench AI research assistant.

AI trajectory: <Optional for Grade B/C partial results; required only if aiming for Grade A—export this agent session via https://openrsi.foundation/openrsi-physics/trace/pc_trace.py and link or include under trace/ if applicable, otherwise write 'not applicable' or omit>

Contributors:
<Full name> | <Affiliation ("Independent researcher" if none)> | <Profile link (optional)> | <GitHub handle (optional)> | solver

Notes:
- Submitted honestly as `Claim: partial result` for Track 1 Block P3 (expert review). In particular: (a) `bpz_level2_null_curve_and_d3_non_closure` formalizes the elementary algebraic inequality separating 2D level-2 BPZ from $d=3$ Ising, and the empirical correlations ($r=0.991227$ along the Ising reference curve; $r=0.971001$ along the minimum $C_T$ scan) are controlled numerical diagnostics rather than analytic bounds; (b) $[H_{V_0},N_-]=0$ follows from Pauli exclusion and $SU(2)$ invariance of the $m_{\mathrm{rel}}=0$ singlet pseudopotential, formalized in Lean at the 2-spin / abstract `swapMagnon` level while verified via ED on $N_m=6$, and $|\langle\Omega|X_+\rangle|^2$ is a finite-size overlap decaying monotonically with $N_m$; (c) the worldsheet Euler study evaluates a deformed lattice model ($L\le 8$) alongside exact 256-state cube combinatorics.
- Primary reviewer report is provided in English at `submission/3d_ising_target_a_cft_analytical_report_en.md` (with the corrected Simplified Chinese version at `submission/3d_ising_target_a_cft_analytical_report.md` and an English 4-panel figure in `submission/assets/`).
- Check the Contributor Terms at https://openrsi.foundation/openrsi-physics/#terms before posting publicly, and do not include email addresses in the public issue.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
