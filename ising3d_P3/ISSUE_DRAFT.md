# Title
[3D Ising P3] Solution: Controlled numerical diagnostics and exact algebraic/combinatorial invariants across extremal functionals, fuzzy-sphere selection rules, and worldsheet Euler deformation

# Body
Problem: 3D Ising P3 Analytic understanding (https://openrsi.foundation/openrsi-physics/ising-3d/#P3; related to PC-10886 https://openrsi.foundation/openrsi-physics/#commons/p/PC-10886)

Result: Across three coordinated analytic/numerical probes and pure Lean 4.14.0 zero-axiom proofs (`Theorem14_CFTFuzzyEulerInvariants.lean`), we document: (1) along continuous-dimension extremal-functional homotopy $d\in[2.00,3.95]$ ($\Lambda=11$; anchors at $\Lambda=9,11,13$), the Kac level-2 BPZ null defect drops to $1.4143\times 10^{-4}$ at $d=2$ ($\Lambda=13$) while saturating at $0.180059$ at $d=3$ (alongside an elementary Lean 4 algebraic separation inequality `bpz_level2_null_curve_and_d3_non_closure` showing the 2D BPZ relation gives $\Delta_\varepsilon^{\mathrm{BPZ}}=(8\Delta_\sigma+2)/3\ge 2$ for $\Delta_\sigma\ge 1/2$), and the $\ell=0$ Lorentzian-inversion Regge subtraction gap $\Delta\Delta_{\ell=0}$ shrinks from $2.039405$ ($d=2.00$) to $0.672744$ ($d=3.00$) and $0.056076$ ($d=3.95$), correlating empirically with $1-C_T/C_T^{\mathrm{free}}$ at Pearson $r=0.960870$; (2) on the fuzzy sphere ($N_m=4,6,8,10$, $h_c^*=3.15$, $V_0=4.75, V_1=1.0$), $SU(2)$ spin-singlet invariance and Pauli exclusion imply $[H_{V_0}, N_-]=0$ and $H_{V_0}|X_+\rangle=0$ (ED Frobenius residual `0.0` at $N_m=6$; 2-spin singlet projector and abstract Fock magnon-hop conservation formalized in Lean 4), clarifying why the finite-size overlap $|\langle\Omega|X_+\rangle|^2$ decays slowly ($0.956183 \to 0.919028 \to 0.883502 \to 0.849512$, expected to vanish as $N_m\to\infty$) and why the $2.67\%$ ($146/5476$) $N_-\le 2$ subspace captures $\mathcal{F}^2=0.985168$ at $N_m=10$, while single $\varepsilon$ exchange accounts for $99.3485\%$ of the crossing $L^2$ non-Gaussianity norm at $z=\bar{z}=1/2$; and (3) under worldsheet Euler deformation $H=2\beta A+\phi\chi$, exhaustive 256-state cube theorems in Lean 4 (`cube_uniform_max_vertex_theorem`, `cube_unique_majority_sign_theorem`) plus explicit odd-$\chi$ separation witnesses on both $4\times 4\times 4$ (Lean 4: $B=3,\chi_{\mathrm{naive}}=5\to\chi_{\mathrm{BP}}=2$; $B=0,\chi_{\mathrm{BP}}=7$ vs. $\chi_{\mathrm{NT}_+}=2$) and $6\times 6\times 6$ (Python `exp12c`: $N_{\mathrm{branch}}=1,\chi_{\mathrm{naive}}=3\to\chi_{\mathrm{BP}}=2$; $N_{\mathrm{branch}}=0,\chi_{\mathrm{BP}}=3$ vs. $\chi_{\mathrm{NT}_+}=2$) explain why `NT_+` annihilates odd-$\chi$ ($\le 4.44\times 10^{-16}$) whereas `BP` retains $4.849\%$ odd-$\chi$ at $\beta_c$ ($3^3$), drives Distler $g_s=-1$ tension collapse ($4.90\times$ at $\beta=0.05$), and produces $L=6$ phase-boundary contraction and $L=8$ topological hysteresis.

Which open part does this address?: Track 1 Block P3 (Analytic understanding — calibrated as controlled numerical diagnostics paired with exact finite algebraic/combinatorial characterizations; linked to D1 / PC-10886).

Earlier submissions this builds on: None directly built upon in our derivation; complements accepted `PC-10886` partial results (`#4312`, `#4747`, `#6652`) by analyzing structural mechanisms across bootstrap, fuzzy sphere, and lattice worldsheet duals.

Claim: partial result

Checker verdict: no checking program for this problem (Track 1 Block P3 is evaluated by expert review; standalone Lean 4.14.0 proofs, Python syntax/portability checks, JSON data audits, and English figure regeneration pass deterministic verification in `check_output.txt`).

Materials: <TODO: Upload `physics_commons_ising3d_P3_bundle_repaired.tar.gz` or the `ising3d_P3/` folder to a public GitHub repository or public gist and paste its permanent URL here>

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
- https://doi.org/10.3390/e24111665 (Viswanathan, Portillo, Raposo, & da Luz, Entropy 2022)

Tools used: Python (NumPy, SciPy, Matplotlib, ctypes C acceleration), Lean 4.14.0 (`lake build`, pure standard library), and Co-Scientist Workbench AI research assistant.

AI trajectory: <Optional for Grade B/C partial results; required only if aiming for Grade A—export this agent session via https://openrsi.foundation/openrsi-physics/trace/pc_trace.py and link or include under trace/ if applicable, otherwise write 'not applicable' or omit>

Contributors:
<Full name> | <Affiliation ("Independent researcher" if none)> | <Profile link (optional)> | <GitHub handle (optional)> | solver

Notes:
- Submitted honestly as `Claim: partial result` for Track 1 Block P3 (expert review). In particular: (a) `bpz_level2_null_curve_and_d3_non_closure` formalizes the elementary algebraic inequality separating 2D level-2 BPZ from $d=3$ Ising and the $r=0.960870$ correlation is an empirical diagnostic rather than an analytic bound; (b) $[H_{V_0},N_-]=0$ follows from Pauli exclusion and $SU(2)$ invariance of the $m_{\mathrm{rel}}=0$ singlet pseudopotential, formalized in Lean at the 2-spin / abstract `swapMagnon` level while verified via ED on $N_m=6$, and $|\langle\Omega|X_+\rangle|^2$ is a finite-size overlap decaying monotonically with $N_m$; (c) the worldsheet Euler study evaluates a deformed lattice model ($L\le 8$) alongside exact 256-state cube combinatorics.
- Primary reviewer report is provided in English at `submission/3d_ising_target_a_cft_analytical_report_en.md` (with the corrected Simplified Chinese version at `submission/3d_ising_target_a_cft_analytical_report.md` and an English 4-panel figure in `submission/assets/`).
- Check the Contributor Terms at https://openrsi.foundation/openrsi-physics/#terms before posting publicly, and do not include email addresses in the public issue.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
