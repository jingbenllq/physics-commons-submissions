# Controlled Numerical Diagnostics and Exact Algebraic/Combinatorial Invariants for the 3D Ising CFT (Target A / Phase 12)

**Scope**: 3D Ising Track 1, Block P3 (*Analytic understanding*, linked to `D1` / `PC-10886`), submitted honestly as `Claim: partial result`.
**Supporting code and verified datasets**:
- Stage A1 (extremal functionals & continuous-dimension homotopy): `scripts/exp12a_extremal_functional_d_interp.py`, `data/exp12a_extremal_functional_d_interp.json`
- Stage A2 (fuzzy-sphere $s$-wave singlet selection rule & non-Gaussianity attribution): `scripts/exp12b_fuzzy_sphere_hidden_algebra.py`, `data/exp12b_fuzzy_sphere_hidden_algebra.json`
- Stage A3 (Euler-deformed 3D Ising lattice worldsheet & Distler sign cancellation): `scripts/exp12c_worldsheet_gs_euler_phase.py`, `data/exp12c_worldsheet_gs_euler_phase.json`
- Lean 4.14.0 pure-stdlib proofs: `lean4/Ising3D/Theorem14_CFTFuzzyEulerInvariants.lean` (plus `Theorem11` and `Cyclotomic8`; 0 `sorryAx`, 9 `#print axioms` checks in `data/exp12_lean4_verification_log.txt`)
- Figure: `assets/exp12_target_a_cft_analytical_framework.{png,svg}` (regenerated from JSON via `scripts/plot_exp12_target_a.py`)

---

## Executive Summary

This report synthesizes three coordinated numerical-diagnostic and exact algebraic/combinatorial analyses across single-correlator conformal bootstrap, quantum fuzzy-sphere regularization, and an Euler-deformed 3D Ising lattice worldsheet model, paired with pure **Lean 4.14.0** machine checks of finite exact invariants. **It does not claim closed-form critical exponents (`D1` / `P1`) or a new all-orders CFT theorem**; instead it documents verified quantitative mechanisms, exact finite-lattice obstructions, and cross-framework diagnostics with explicit scope boundaries:

1. **Stage A1 (Fixed-Ising anchors $\Lambda=9,11,13$ vs. continuous-dimension homotopy $d\in[2.00, 3.95]$ at $\Lambda=11$)**: Separating the fixed-Ising anchors from the continuous-dimension homotopy clarifies both the BPZ defect and the $\ell=0$ Lorentzian-inversion gap $\Delta\Delta_{\ell=0}=\Delta_{\ell=0,\mathrm{EFM}}-\Delta_{\ell=0,\mathrm{inv}}$. At the **fixed-Ising anchors**, $d=2$ ($\Delta_\sigma=1/8$) gives $\mathcal{D}_{\mathrm{BPZ}} = 9.7030\times 10^{-4} \to 3.4677\times 10^{-4} \to 1.4143\times 10^{-4}$ and $\Delta\Delta_{\ell=0} = 2.607878 \to 2.603231 \to 2.600567$ across $\Lambda = 9, 11, 13$, whereas $d=3$ ($\Delta_\sigma=0.518148806$) saturates at $\mathcal{D}_{\mathrm{BPZ}} = 0.176287 \to 0.177514 \to 0.180059$ and $\Delta\Delta_{\ell=0} = 0.616095 \to 0.610304 \to 0.602242$. Along the **$\Lambda=11$ continuous-dimension homotopy evaluated on the Ising reference curve** $\Delta_\sigma^{\mathrm{Ising}}(d)$ ($d\in[2.00, 3.95]$, $\ell_{\max}=12$), $\mathcal{D}_{\mathrm{BPZ}}$ grows smoothly from $3.4768\times 10^{-4}$ ($d=2.00$) to $0.177718$ ($d=3.00$) and $0.260804$ ($d=3.95$), while $\Delta\Delta_{\ell=0}$ decreases monotonically from $2.603233$ ($d=2.00$) to $0.609388$ ($d=3.00$) and $0.027537$ ($d=3.95$), correlating empirically with $1-C_T/C_T^{\mathrm{free}}$ at Pearson $r=0.991227$ (and with $\eta$ at $r=0.995608$). For selection-rule sensitivity, we also preserve the **$\Lambda=11$ minimum $C_T$ scan** side-by-side: because single-correlator $C_T$-minimization at finite $\Lambda=11$ deviates from the Ising theory (selecting $\Delta_\sigma=0.105,\Delta_\varepsilon=0.779544$ at $d=2.00$ and $\Delta_\sigma=0.526600,\Delta_\varepsilon=1.471298$ at $d=3.00$), it inflates $\mathcal{D}_{\mathrm{BPZ}}(d=2.00)$ to $0.048980$, shifts $\Delta\Delta_{\ell=0}$ to $2.039405$ ($d=2.00$) and $0.672737$ ($d=3.00$), and lowers Pearson $r(\Delta\Delta_{\ell=0}, 1-C_T/C_T^{\mathrm{free}})$ to $0.971001$. Lean 4 `Theorem14.bpz_level2_null_curve_and_d3_non_closure` records the elementary algebraic inequality showing that the 2D level-2 BPZ formula gives $\Delta_\varepsilon^{\mathrm{BPZ}}=(8\Delta_\sigma+2)/3\ge 2$ for every unitary $d=3$ scalar ($\Delta_\sigma\ge 1/2$), strictly above $\Delta_\varepsilon\le 3/2$.
2. **Stage A2 (Fuzzy-sphere $s$-wave singlet conservation & A1 $\leftrightarrow$ A2 non-Gaussianity attribution)**: By Pauli exclusion and $SU(2)$ spin-rotation invariance, the dominant $m_{\mathrm{rel}}=0$ ($J=2s$) Haldane pseudopotential $H_{V_0}$ projects purely onto spin-singlet pairs and therefore satisfies $[H_{V_0}, N_-]=0$ and $H_{V_0}|X_+\rangle=0$ (ED Frobenius residual `0.0` at $N_m=6$). At tractable finite sizes ($N_m=4,6,8,10$, $h_c^*=3.15$, $V_0=4.75, V_1=1.0$), the $2.67\%$ ($146/5476$) $N_-\le 2$ subspace captures $\mathcal{F}^2=0.985168$ of $|\Omega\rangle$ with low orbital entanglement $S_{\mathrm{vN}}=0.308544$. Crucially, $|\langle\Omega|X_+\rangle|^2$ decays monotonically ($0.956183 \to 0.919028 \to 0.883502 \to 0.849512$) as a finite-size critical overlap expected to vanish as $N_m\to\infty$. Over an $8\times 8$ Euclidean grid on $(z,\bar{z})\in[0.15,0.50]^2$ ($\Lambda=13$), defining each channel non-Gaussian shift $\delta g_c$ as the difference between the interacting conformal block channel and the corresponding generalized-free-field (GFF) block (so $\delta g_\varepsilon = g_\varepsilon^{\mathrm{Ising}} - g_{2\Delta_\sigma,\ell=0}^{\mathrm{GFF}}$), the $\varepsilon$-channel $\ell^2$ norm divided by the sum of the channel $\ell^2$ norms is $\|\delta g_\varepsilon\|_2 / \sum_c \|\delta g_c\|_2 = 3.780212 / 3.805000 = 99.3485\%$. Separately, at the single crossing-symmetric point $z=\bar{z}=1/2$, $g_{\mathrm{A1}}(1/2)=1.767167$ vs. $g_{\mathrm{GFF}}(1/2)=2.487577$ ($\delta g_{\mathrm{NG}}(1/2)=-0.720410$), where the scalar channel difference from the GFF scalar block is $\delta g_\varepsilon(1/2)=-0.724985$ ($100.64\%$ of $\delta g_{\mathrm{NG}}(1/2)$, partially offset by $\delta g_T(1/2)=+0.005684$), while $g_{\mathrm{FS}}(1/2)$ approaches $g_{\mathrm{A1}}(1/2)$ monotonically ($1.664119 \to 1.727038$).
3. **Stage A3 (Euler-deformed lattice worldsheet $H=2\beta A+\phi\chi$, $g_s=e^\phi$)**: Lean 4 `Theorem14A` exhaustively proves the 256-state cube uniform-max-vertex and unique-majority-sign theorems. Explicit odd $\chi$ separation witnesses are verified on both $4\times 4\times 4$ (Lean 4: `witnessBranchRect4` with $B=3,\chi_{\mathrm{naive}}=5\to\chi_{\mathrm{BP}}=2$; `witnessOddChiBridge4` with $B=0,\chi_{\mathrm{BP}}=7$ vs. $\chi_{\mathrm{NT}_+}=2$) and $6\times 6\times 6$ (Python `exp12c`: `single_branch_point_rectification` with $N_{\mathrm{branch}}=1,\chi_{\mathrm{naive}}=3\to\chi_{\mathrm{BP}}=2$; `balanced_bridge_odd_chi_witness` with $N_{\mathrm{branch}}=0,\chi_{\mathrm{BP}}=3$ vs. $\chi_{\mathrm{NT}_+}=2$). On exact $3\times 3\times\infty$ transfer matrices, `NT_+` has zero odd $\chi$ weight ($\le 4.44\times 10^{-16}$), whereas `BP` carries $29.201\%$ ($3^3$) / $37.924\%$ ($3^2\times 4$) odd $\chi$ weight at $\beta=0.05$—driving Distler $g_s=-1$ cancellation ($|Z_3(-1)/Z_3(+1)|=0.415981$) and a $4.90\times$ domain-wall tension drop ($\sigma_{\mathrm{DW}}: 0.309557 \to 0.063111$)—and still retains $4.849\%$ odd $\chi$ weight at $\beta_c=0.221655$.

![Figure 1: Four-panel summary of Stages A1–A3 across continuous-dimension homotopy, fuzzy-sphere low-rank magnon skeleton, exact 3x3xInf worldsheet Distler sign cancellation, and L=6 Monte Carlo phase diagram.](assets/exp12_target_a_cft_analytical_framework.png)

---

## 1. Stage A1: Extremal Functionals, Continuous-Dimension Homotopy, and $\ell=0$ Subtraction Gap

### 1.1 High-Order Fixed-Ising Anchors ($\Lambda = 9, 11, 13$)

Using a radial $(\rho,\bar{\rho})$ Casimir conformal block engine (PDE residual $\le 9.464\times 10^{-16}$ across $d\in\{2.0,2.5,3.0,3.5,4.0\}$, $\ell\in\{0,2,4\}$) and preconditioned single-correlator $\langle\sigma\sigma\sigma\sigma\rangle$ extremal functional (EFM) linear programming ($n_{\mathrm{deriv}}=15,21,28$), Table 1 compares the fixed-Ising anchors at $d=2$ ($\Delta_\sigma=1/8$, $\ell_{\max}=12$) and $d=3$ ($\Delta_\sigma=0.518148806$, $\ell_{\max}=14$ for $\Lambda=9,11$ and $\ell_{\max}=20$ for $\Lambda=13$), including both the BPZ defect $\mathcal{D}_{\mathrm{BPZ}}$ and the unsubtracted $\ell=0$ Caron-Huot Lorentzian-inversion gap $\Delta\Delta_{\ell=0}$ directly at each anchor.

**Table 1. High-order fixed-Ising EFM anchors at $d=2$ and $d=3$ ($\Lambda = 9, 11, 13$).**

| $\Lambda$ | $d$ | $n_{\mathrm{deriv}}$ | $\Delta_\sigma$ | $\Delta_\varepsilon$ bound | $\lambda_{\sigma\sigma\varepsilon}$ | $C_T/C_T^{\mathrm{free}}$ | $\mathcal{D}_{\mathrm{BPZ}}$ | $\Delta\Delta_{\ell=0}$ ($\mathrm{EFM}-\mathrm{inv}$) | $\delta p_{\ell=0}^{\mathrm{sub}}$ | Crossing rel. residual |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 9 | 2 | 15 | 0.125000000 | 1.002839 | 0.499367 | 0.498253 | 9.703015e-04 | 2.607878 | +0.253566 | 1.091e-05 |
| 9 | 3 | 15 | 0.518148806 | 1.423741 | 1.046839 | 0.946053 | 1.762865e-01 | 0.616095 | -1.499380 | 3.515e-08 |
| 11 | 2 | 21 | 0.125000000 | 1.001297 | 0.499760 | 0.499814 | 3.467716e-04 | 2.603231 | +0.251683 | 7.828e-08 |
| 11 | 3 | 21 | 0.518148806 | 1.420485 | 1.048485 | 0.946978 | 1.775138e-01 | 0.610304 | -1.502565 | 2.487e-07 |
| 13 | 2 | 28 | 0.125000000 | 1.000462 | 0.499905 | 0.499815 | 1.414306e-04 | 2.600567 | +0.250591 | 1.987e-08 |
| 13 | 3 | 28 | 0.518148806 | 1.415718 | 1.052073 | 0.957418 | 1.800589e-01 | 0.602242 | -1.505505 | 1.741e-05 |

Note explicitly that the null defect $\mathcal{D}_{\mathrm{BPZ}} = 1.4143\times 10^{-4}$ at $d=2$ comes from the **$\Lambda=13$ fixed-Ising anchor** at $\Delta_\sigma = 1/8$ (dropping by a factor of $6.9\times$ from $\Lambda=9$, with extremal functional response $\alpha_{\cos}=5.0454\times 10^{-3}$ at the $(\Delta=3,\ell=2)$ Kac null state), whereas the $\Lambda=11$ $d=2$ anchor gives $\mathcal{D}_{\mathrm{BPZ}} = 3.4677\times 10^{-4}$. At $d=3$, $\mathcal{D}_{\mathrm{BPZ}}$ remains pinned near $0.176$–$0.180$ across $\Lambda = 9, 11, 13$. Exact benchmark controls recover $d=2$ Ising ($\lambda_{\sigma\sigma\varepsilon}=0.500000000002$, err $2.04\times 10^{-12}$; $C_T/C_T^{\mathrm{free}}=0.5000000010$, err $1.05\times 10^{-9}$) and $d=4$ free scalar ($\lambda_{\phi\phi\phi^2}=1.4142135625$, err $1.44\times 10^{-10}$).

### 1.2 Continuous-Dimension Homotopy ($d\in[2.00, 3.95], \Lambda=11, \ell_{\max}=12$): Ising Reference Curve vs. Minimum $C_T$ Selection Rule

To evaluate the continuous-dimension evolution directly on the Ising family while also exposing how single-correlator $\Lambda=11$ selection rules affect the gaps and correlation, `exp12a_extremal_functional_d_interp.py` computes **both** series at uniform $\Lambda=11, \ell_{\max}=12$:

1. **Table 2a (Primary series — Ising reference curve $\Delta_\sigma^{\mathrm{Ising}}(d)$)**: evaluates single-correlator $\Lambda=11$ EFM and Lorentzian inversion along the literature Ising curve ($d=2.00$: exact $1/8$; $d\in\{2.25,2.50,2.75\}$: Cappelli, Maffi, & Okuda [20]; $d=3.00$: 3D Ising anchor [5]; $d\in\{3.25,3.50,3.75\}$: Bonanno et al. [21], extending El-Showk et al. [19]; $d=3.95$: 3-loop $4-\varepsilon$ expansion $\Delta_\sigma=(d-2)/2 + \frac{1}{2}(\varepsilon^2/54 + 109\varepsilon^3/5832)$ at $\varepsilon=0.05$).
2. **Table 2b (Comparison series — single-correlator minimum $C_T$ scan)**: preserves the local minimum $C_T$ scan over $\Delta_\sigma$ at $\Lambda=11$. At finite $\Lambda=11$, single-correlator $C_T$-minimization does **not** coincide with the Ising theory (for example, at $d=2.00$ it hits the scan boundary $\Delta_\sigma=0.105, \Delta_\varepsilon=0.779544$ with $\mathcal{D}_{\mathrm{BPZ}}=0.048980$, and at $d=3.00$ it shifts to $\Delta_\sigma=0.526600, \Delta_\varepsilon=1.471298$).

**Table 2a. $\Lambda=11$ ($\ell_{\max}=12$) continuous-dimension homotopy along the Ising reference curve $\Delta_\sigma^{\mathrm{Ising}}(d)$.**

| $d$ | $\Delta_\sigma^{\mathrm{Ising}}$ | $\Delta_\varepsilon^{\mathrm{bound}}$ | $\lambda_{\sigma\sigma\varepsilon}$ | $C_T/C_T^{\mathrm{free}}$ | $\mathcal{D}_{\mathrm{BPZ}}$ | $\Delta\Delta_{\ell=0}$ ($\mathrm{EFM}-\mathrm{inv}$) | $\delta p_{\ell=0}^{\mathrm{sub}}$ | Thomae error | Ref. source |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.00 | 0.1250000 | 1.001298 | 0.499760 | 0.499809 | 3.4768e-04 | 2.603233 | +0.251684 | 0.000e+00 | Exact 2D Ising |
| 2.25 | 0.2082200 | 1.081752 | 0.652199 | 0.676347 | 4.9272e-02 | 1.685584 | +0.687796 | 0.000e+00 | CMO 2019 [20] |
| 2.50 | 0.3034100 | 1.181113 | 0.794617 | 0.805034 | 9.6510e-02 | 1.187075 | +2.390482 | 0.000e+00 | CMO 2019 [20] |
| 2.75 | 0.4074700 | 1.294886 | 0.926668 | 0.889916 | 1.3953e-01 | 0.856772 | -5.747869 | 2.156e-16 | CMO 2019 [20] |
| 3.00 | 0.5181488 | 1.419968 | 1.048758 | 0.947252 | 1.7772e-01 | 0.609388 | -1.503049 | 1.387e-16 | 3D anchor [5] |
| 3.25 | 0.6338830 | 1.554604 | 1.158270 | 0.974937 | 2.0906e-01 | 0.410126 | -0.796037 | 0.000e+00 | BCKOW 2023 [21] |
| 3.50 | 0.7533980 | 1.697772 | 1.255587 | 0.990367 | 2.3392e-01 | 0.246068 | -0.443272 | 0.000e+00 | BCKOW 2023 [21] |
| 3.75 | 0.8757175 | 1.848954 | 1.339119 | 0.996640 | 2.5182e-01 | 0.112296 | -0.204568 | 2.124e-16 | BCKOW 2023 [21] |
| 3.95 | 0.9750243 | 1.976469 | 1.394612 | 0.997738 | 2.6080e-01 | 0.027537 | -0.054537 | 1.744e-16 | 3-loop $4-\varepsilon$ |

*(Uniform spin cutoff note: Table 2a uses $\ell_{\max}=12$ and bisection tolerance $10^{-6}$ uniformly across all nine dimensions. At $d=2.00$ this matches the $\Lambda=11$ anchor in Table 1 to $2\times 10^{-6}$ ($\Delta\Delta_{\ell=0}=2.603233$ vs. $2.603231$); at $d=3.00$, the $\ell_{\max}=12$ vs. $\ell_{\max}=14$ spin cutoff produces a $9.2\times 10^{-4}$ difference in $\Delta\Delta_{\ell=0}$, $0.609388$ vs. $0.610304$, and $2.0\times 10^{-4}$ in $\mathcal{D}_{\mathrm{BPZ}}$, $0.177718$ vs. $0.177514$.)*

**Table 2b. Selection-rule comparison: $\Lambda=11$ ($\ell_{\max}=12$) minimum $C_T$ scan points (not identical to the Ising theory at finite $\Lambda=11$).**

| $d$ | $\Delta_\sigma^{\min C_T}$ | $\Delta_\varepsilon^{\min C_T}$ | $\lambda_{\sigma\sigma\varepsilon}^{\min C_T}$ | $C_T/C_T^{\mathrm{free}}$ | $\mathcal{D}_{\mathrm{BPZ}}^{\min C_T}$ | $\Delta\Delta_{\ell=0}^{\min C_T}$ | $\delta p_{\ell=0}^{\mathrm{sub}}$ | Shift vs. Ising ref ($\delta\Delta\Delta_{\ell=0}$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.00 | 0.105000 | 0.779544 | 0.490487 | 0.491716 | 0.048980 | 2.039405 | -0.095016 | -0.563828 |
| 2.25 | 0.204333 | 1.057174 | 0.651049 | 0.672603 | 0.053686 | 1.651274 | +0.601833 | -0.034310 |
| 2.50 | 0.304000 | 1.183999 | 0.794582 | 0.804926 | 0.095937 | 1.190502 | +2.447832 | +0.003427 |
| 2.75 | 0.408333 | 1.299921 | 0.925849 | 0.889358 | 0.138307 | 0.863291 | -5.443179 | +0.006519 |
| 3.00 | 0.526600 | 1.471298 | 1.034991 | 0.936664 | 0.163854 | 0.672737 | -1.369298 | +0.063349 |
| 3.25 | 0.636667 | 1.579001 | 1.148593 | 0.973269 | 0.201520 | 0.441655 | -0.798663 | +0.031529 |
| 3.50 | 0.756400 | 1.733524 | 1.237941 | 0.988803 | 0.222072 | 0.290899 | -0.475320 | +0.044832 |
| 3.75 | 0.877000 | 1.876538 | 1.322778 | 0.995932 | 0.242056 | 0.144899 | -0.243787 | +0.032603 |
| 3.95 | 0.975033 | 1.977753 | 1.393478 | 0.997023 | 0.260230 | 0.028910 | -0.057641 | +0.001373 |

The Thomae $_3F_2$ crossing-kernel identity error stays $\le 2.156\times 10^{-16}$ across both series, and crossing residuals remain $\le 1.40\times 10^{-5}$ at every point. Comparing selection rules quantitatively: along the Ising reference curve (Table 2a), $C_T/C_T^{\mathrm{free}}$ rises monotonically to $0.997738$ ($d=3.95$), $\Delta\Delta_{\ell=0}$ tracks $1 - C_T/C_T^{\mathrm{free}}$ with Pearson $r = 0.991227$ (and tracks $\eta$ with $r = 0.995608$), and $\mathcal{D}_{\mathrm{BPZ}}(d=2.00) = 3.4768\times 10^{-4}$ connects smoothly to the $d=2$ Virasoro decoupling limit; along the minimum $C_T$ scan (Table 2b), finite $\Lambda=11$ drift away from the Ising curve (especially the $d=2.00$ boundary hit at $\Delta_\sigma=0.105$ and the $d=3.00$ shift to $\Delta_\sigma=0.526600, \Delta_\varepsilon=1.471298$) changes $\Delta\Delta_{\ell=0}$ by $-0.5638$ at $d=2.00$ and $+0.0633$ at $d=3.00$, inflates $\mathcal{D}_{\mathrm{BPZ}}(d=2.00)$ to $0.048980$, and reduces Pearson $r(\Delta\Delta_{\ell=0}, 1-C_T/C_T^{\mathrm{free}})$ to $0.971001$ (while $r(\Delta\Delta_{\ell=0}, \eta) = 0.995065$). We explicitly classify these correlations as controlled numerical diagnostics rather than closed analytic error bounds.

---

## 2. Stage A2: Fuzzy-Sphere $s$-Wave Singlet Conservation and A1 $\leftrightarrow$ A2 Attribution

### 2.1 Origin of $[H_{V_0}, N_-] = 0$ and Finite-Size Low-Rank Structure

In the half-filled ($N_e=N_m$) fuzzy-sphere Ising model [10, 11] with Haldane pseudopotentials $V_0=4.75, V_1=1.0$ and $h_c^*=3.15$, two fermions in the relative $s$-wave channel ($m_{\mathrm{rel}}=0$, total pair angular momentum $J=2s$, symmetric orbital wavefunction) must form a **spin singlet** by Pauli exclusion. Because the spin-singlet projector is $SU(2)$-invariant, $H_{V_0}$ commutes with $S_x = (N_+ - N_-)/2$ and hence with the $\sigma^x$-magnon count $N_-$, and annihilates the fully polarized state $|X_+\rangle$ ($N_-=0$). Direct operator checks at $N_m=6$ confirm $\|[H_{V_0},N_-]\|_F = 0.0$ and $\|H_{V_0}|X_+\rangle\|_2 = 0.0$ (whereas $H_{V_1}$ breaks conservation: $\|[H_{V_1},N_-]\|_F = 24.4048$, $\|H_{V_1}|X_+\rangle\|_2 = 9.4868$), with $SO(3)$ stress-tensor multiplet splitting $1.95\times 10^{-14}$.

**Table 3. Fuzzy-sphere exact diagonalization results at $h_c^*=3.15$ ($V_0=4.75, V_1=1.0$).**

| $N_m$ | $\dim_{\mathrm{even}}(L_z=0)$ | $\vert\langle\Omega\vert X_+\rangle\vert^2$ | $N_-\le 2$ dim. frac. | $\mathcal{F}^2$ ($N_-\le 2$) | $S_{\mathrm{vN}}(\Omega)$ | $\Delta_\sigma^{\mathrm{FS}}$ | $\Delta_\varepsilon^{\mathrm{FS}}$ | $\lambda_{\sigma\sigma\varepsilon}^{\mathrm{FS}}$ | $g_{\mathrm{FS}}(1/2)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4 | 10 | 0.956183 | 90.00% (9/10) | 0.999685 | 0.130745 | 0.528342 | 1.379369 | 0.960323 | 1.664119 |
| 6 | 60 | 0.919028 | 50.00% (30/60) | 0.997350 | 0.199640 | 0.519481 | 1.381415 | 0.993838 | 1.700579 |
| 8 | 536 | 0.883502 | 13.62% (73/536) | 0.992452 | 0.257651 | 0.519488 | 1.392101 | 1.009589 | 1.717446 |
| 10 | 5476 | 0.849512 | 2.67% (146/5476) | 0.985168 | 0.308544 | 0.519734 | 1.398758 | 1.018527 | 1.727038 |

*Finite-size note*: The overlap $|\langle\Omega|X_+\rangle|^2$ decreases steadily from $0.956$ ($N_m=4$) to $0.850$ ($N_m=10$) and is expected to vanish in the critical thermodynamic limit $N_m\to\infty$. Thus, the $s$-wave singlet conservation explains the low-rank skeleton at finite tractable sizes ($N_m\le 10$) rather than asserting persistent product-state overlap as $N_m\to\infty$.

### 2.2 Conformal Generator Closure and A1 $\leftrightarrow$ A2 Non-Gaussianity Attribution

**Table 4. Fuzzy-sphere conformal generator ($\Lambda_z$) closure across $N_m=4$–$10$.**

| $N_m$ | Vacuum leakage $\Vert K\Omega\Vert$ | $\sigma\to\partial\sigma$ capture | $\varepsilon\to\partial\varepsilon$ capture | Max $L^2$ residual |
| :---: | :---: | :---: | :---: | :---: |
| 4 | 0.043163 | 0.998957 | 1.000000 | 6.619e-14 |
| 6 | 0.050608 | 0.997728 | 0.998946 | 3.293e-13 |
| 8 | 0.055183 | 0.997089 | 0.998421 | 5.045e-11 |
| 10 | 0.058266 | 0.996684 | 0.998195 | 5.724e-10 |

To decompose the non-Gaussian shift $\delta g_{\mathrm{NG}}(z,\bar{z}) = g_{\mathrm{A1}}(z,\bar{z}) - g_{\mathrm{GFF}}(z,\bar{z})$ ($\Lambda=13$ extremal spectrum at $d=3$) by conformal channel, `exp12b_fuzzy_sphere_hidden_algebra.py` evaluates each channel difference relative to the corresponding generalized-free-field (GFF) block over an $8\times 8$ uniform Euclidean grid on $(z,\bar{z})\in[0.15, 0.50]^2$ (64 points): $\delta g_\varepsilon = g_\varepsilon^{\mathrm{Ising}} - g_{2\Delta_\sigma,\ell=0}^{\mathrm{GFF}}$, $\delta g_T = g_T^{\mathrm{Ising}} - g_{2\Delta_\sigma+2,\ell=2}^{\mathrm{GFF}}$, $\delta g_{C_4} = g_{C_4}^{\mathrm{Ising}} - g_{2\Delta_\sigma+4,\ell=4}^{\mathrm{GFF}}$, $\delta g_{\varepsilon'} = g_{\varepsilon',\mathrm{sub}}^{\mathrm{Ising}}$, $\delta g_{T'} = g_{T',\mathrm{sub}}^{\mathrm{Ising}}$ ($0$), and $\delta g_{\mathrm{rest}} = g_{\ell\ge 6}^{\mathrm{Ising}} - (g_{\mathrm{GFF}}-1-g_0^{\mathrm{GFF}}-g_2^{\mathrm{GFF}}-g_4^{\mathrm{GFF}})$. The **$99.3485\%$** figure is the discrete $\ell^2$ norm of the $\varepsilon$-channel difference divided by the sum of the channel $\ell^2$ norms over this $8\times 8$ grid on $[0.15,0.50]^2$: $\|\delta g_\varepsilon\|_2 / \sum_c \|\delta g_c\|_2 = 3.780212 / 3.805000 = 99.3485\%$ (for comparison, $\|\delta g_{\mathrm{NG}}\|_2 = 3.766825$), followed by $T_{\mu\nu}$ ($0.017400$, $0.4573\%$), $\varepsilon'$ ($0.001490$, $0.0392\%$), $C_4$ ($0.000668$, $0.0175\%$), and higher-spin/twist remainder ($0.005230$, $0.1374\%$). Separately, at the single crossing-symmetric point $z=\bar{z}=1/2$, $g_{\mathrm{A1}}(1/2)=1.767167$ vs. $g_{\mathrm{GFF}}(1/2)=2.487577$ gives $\delta g_{\mathrm{NG}}(1/2)=-0.720410$, where the $\varepsilon$-channel difference from the GFF scalar block is $\delta g_\varepsilon(1/2) = g_\varepsilon^{\mathrm{Ising}}(1/2) - g_{2\Delta_\sigma}^{\mathrm{GFF}}(1/2) = 0.670061 - 1.395046 = -0.724985$ ($100.635\%$ of $\delta g_{\mathrm{NG}}(1/2)$), partially offset by $\delta g_T(1/2)=+0.005684$ ($-0.789\%$), $\delta g_{\varepsilon'}(1/2)=+0.000698$, $\delta g_{C_4}(1/2)=+0.000310$, and $\delta g_{\mathrm{rest}}(1/2)=-0.002117$. Sequential crossing residuals at $\Lambda=13$ drop from $0.321331$ ($I+\varepsilon$) to $0.025949$ ($+T$), $0.004527$ ($+C_4$), $0.001737$ ($+\varepsilon'$), and $0.000360$ (all extremal operators).

---

## 3. Stage A3: Euler-Deformed 3D Ising Lattice Worldsheet ($H=2\beta A+\phi\chi$)

### 3.1 Exact 256-State Cube Theorems and Reconciled Odd $\chi$ Witnesses

Following Iqbal–McGreevy [7], we examine the local Euler-deformed lattice action $H = 2\beta A + \phi\chi$ ($g_s = e^\phi$) under the branch-point (`BP`) and smooth non-touching (`NT_+` / `NT_sym`) worldsheet protocols. Lean 4 `Theorem14A` exhaustively verifies all $2^8=256$ configurations of an elementary $2\times 2\times 2$ cube (`cube_uniform_max_vertex_theorem`, `cube_unique_majority_sign_theorem`, `cube_balanced_tie_and_z2_duality`: 32 balanced ties occur iff $n_+=4$ and $f_4>0$, split into 30 with $f_4=2$ and 2 Néel states with $f_4=6$).

To avoid ambiguity between lattice sizes, both verified witness sets are reported explicitly:
- **Lean 4 formal witnesses ($4\times 4\times 4$ periodic torus, `lattice_4x4x4_branch_rectification_and_odd_chi_witness`)**:
  - `witnessSphere4`: $(A, E, B, \chi_{\mathrm{naive}}, \chi_{\mathrm{BP}}, \chi_{\mathrm{NT}_+}) = (6, 12, 0, 2, 2, 2)$
  - `witnessBranchRect4`: $(24, 48, 3, 5, 2, 2)$ ($B=3$ branch points rectify odd $\chi_{\mathrm{naive}}=5$ to even $\chi_{\mathrm{BP}}=2$)
  - `witnessOddChiBridge4`: $(34, 68, 0, 7, 7, 2)$ ($B=0$ yet odd $\chi_{\mathrm{BP}}=7$ vs. even $\chi_{\mathrm{NT}_+}=2$)
- **Python `exp12c` controls ($6\times 6\times 6$ periodic cube, `data/exp12c_worldsheet_gs_euler_phase.json`)**:
  - `single_branch_point_rectification`: $A=24, E_{\mathrm{base}}=48, N_{\mathrm{branch}}=1, V_{\max}=27$, odd $\chi_{\mathrm{naive}}=3$ rectified to even $\chi_{\mathrm{BP}}=2$ (matching $\chi_{\mathrm{NT}_+}=2$)
  - `balanced_bridge_odd_chi_witness`: $A=32, E_{\mathrm{base}}=64, N_{\mathrm{branch}}=0, V_{\max}=35$, odd $\chi_{\mathrm{BP}}=3$ vs. even $\chi_{\mathrm{NT}_+}=2$

Standard topology controls (vacuum $\chi=0$, sphere $2$, double sphere $4$, torus $0$, genus-2 $-2$, 3D Néel $\chi/N_{\mathrm{site}}=1.0$) match identically, and $\phi=0$ partition functions agree with standard 3D Ising to relative error $\le 1.132\times 10^{-14}$.

### 3.2 Exact $3\times 3\times\infty$ Transfer Matrix, Distler $g_s=-1$ Cancellation, and Phase Diagram

**Table 5. Exact $3\times 3\times\infty$ / $3\times 3\times L_z$ worldsheet Euler-parity and Distler $g_s=-1$ tension data.**

| $\beta$ | $\vert Z_3(-1)/Z_3(+1)\vert$ | $\vert Z_4(-1)/Z_4(+1)\vert$ | BP odd $\chi$ ($3^3$) | BP odd $\chi$ ($3^2\times 4$) | $\Delta f_{\mathrm{sign}}$ | $\sigma_{\mathrm{DW}}(+1)$ | $\sigma_{\mathrm{DW}}(-1)$ | $\mathrm{NT}_+$ odd $\chi$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.050000 | 0.415981 | 0.241519 | 29.201% | 37.924% | 0.043168 | 0.309557 | 0.063111 | 4.44e-16 |
| 0.100000 | 0.523238 | 0.354773 | 23.838% | 32.261% | 0.031277 | 0.206808 | 0.072116 | 0.00e+00 |
| 0.150000 | 0.667673 | 0.521518 | 16.616% | 23.924% | 0.020081 | 0.133405 | 0.071950 | 0.00e+00 |
| 0.200000 | 0.837262 | 0.749275 | 8.137% | 12.536% | 0.009936 | 0.072352 | 0.052811 | -1.11e-16 |
| 0.221655 | 0.903028 | 0.850521 | 4.849% | 7.474% | 0.006220 | 0.050118 | 0.039658 | 1.67e-16 |
| 0.250000 | 0.962226 | 0.945855 | 1.889% | 2.707% | 0.002631 | 0.027281 | 0.023362 | -3.33e-16 |
| 0.300000 | 0.996272 | 0.995989 | 0.186% | 0.201% | 0.000282 | 0.007041 | 0.006632 | 1.11e-16 |
| 0.350000 | 0.999763 | 0.999803 | 0.012% | 0.010% | 0.000020 | 0.001675 | 0.001645 | -2.22e-16 |
| 0.400000 | 0.999987 | 0.999990 | 0.001% | 0.000% | 0.000001 | 0.000437 | 0.000434 | 1.11e-16 |

On $3^3$, the leading complex Fisher zero moves from $\beta=0.242831+0.171327i$ ($\phi=0$) to $\beta=0.243252+0.179388i$ ($g_s=-1$, `BP`, rel. res. $2.42\times 10^{-16}$); at $\beta=0$, the leading `NT_sym` dilaton zero lies at $g_s=0.246736+0.405977i$ ($|g_s|=0.475074$). In $L=4,6,8$ Monte Carlo at $\phi=0$, $\langle\chi\rangle=0$ crosses at $\beta=0.1780, 0.2015, 0.2083$ (`BP`) and $0.2171, 0.2266, 0.2300$ (`NT_sym`), matching the $3\times 3\times\infty$ cylinder crossings ($0.1647$ and $0.2267$). On the 63-point $L=6$ $(\beta,\phi)$ grid, `NT_sym` shrinks `SW_Packed_Neel` from `10/63` (`BP`: `FM=32, PM=21, Neel=10`) to `7/63` (`NT_sym`: `FM=33, PM=23, Neel=7`, confined to $\beta\le 0.06$), and produces strong $L=8$ topological hysteresis at $\phi=-1.4$ ($\Delta|m_{\mathrm{stag}}|=0.7500$ at $\beta=0$ and $0.9732$ at $\beta_c$, vs. $5.94\times 10^{-4}$ and $0.01628$ under `BP`).

---

## 4. Formalization Scope (`Theorem14_CFTFuzzyEulerInvariants.lean`)

- **Part A (`cube_uniform_max_vertex_theorem`, `cube_unique_majority_sign_theorem`, `cube_balanced_tie_and_z2_duality`, `lattice_4x4x4_branch_rectification_and_odd_chi_witness`)**: Exact exhaustive machine checks on all 256 $2\times 2\times 2$ cubes and the three $4\times 4\times 4$ periodic torus configurations listed in §3.1.
- **Part B (`su2_singlet_projector_commutes_with_Nx_and_annihilates_polarized`, `arbitrary_Nm_swave_magnon_conservation`, `arbitrary_Nm_polarized_Xplus_annihilated`)**: Machine-checked on the $4\times 4$ 2-spin singlet projector and for abstract Fock magnon-hop swaps (`swapMagnon`) conserving `magnonCount` for arbitrary $N_m$; does **not** formalize the full second-quantized Haldane Hamiltonian on arbitrary $N_m$.
- **Part C (`diagonal_stress_tensor_ward_identity_and_free_benchmarks`, `bpz_level2_null_curve_and_d3_non_closure`)**: Elementary denominator-cleared algebraic identities, free-scalar Ward benchmarks ($3/8$ at $d=3$, $4/3$ at $d=4$), and the linear inequality separating 2D level-2 BPZ ($\Delta_\varepsilon^{\mathrm{BPZ}}\ge 2$ for $\Delta_\sigma\ge 1/2$) from $\Delta_\varepsilon\le 3/2$.

All 9 `#print axioms` checks depend only on standard Lean axioms (`propext`, `Quot.sound`, `Classical.choice`) with zero `sorryAx`.

---

## 5. Limitations

1. Stage A1 uses single-correlator $\langle\sigma\sigma\sigma\sigma\rangle$ EFM ($\Lambda\le 13$) rather than mixed $(\sigma,\varepsilon,T_{\mu\nu})$ bootstrap islands; the empirical correlations ($r=0.991227$ along the Ising reference curve; $r=0.971001$ along the minimum $C_T$ scan) are controlled numerical diagnostics rather than analytic bounds.
2. Stage A2 covers finite sizes $N_m\le 10$ where $|\langle\Omega|X_+\rangle|^2$ decays monotonically with $N_m$; $[H_{V_0},N_-]=0$ is an immediate $SU(2)$ singlet symmetry consequence rather than a new dynamical theorem.
3. Stage A3 studies a deformed lattice model at $3\times 3\times\infty$ and $L=4,6,8$; direct continuum CFT spectral consequences remain open.

---

## References

1. Li, W. (2024). Easy bootstrap for the 3D Ising model: a hybrid approach of the lightcone bootstrap and error minimization methods. *Journal of High Energy Physics*, 2024(07), 047. `DOI: 10.1007/jhep07(2024)047`
2. Poland, D., & Simmons-Duffin, D. (2022). Snowmass White Paper: The Numerical Conformal Bootstrap. `DOI: 10.48550/arxiv.2203.08117`
3. Viswanathan, G. M., Portillo, M. A. G., Raposo, E. P., & da Luz, M. G. E. (2022). What Does It Take to Solve the 3D Ising Model? Minimal Necessary Conditions for a Valid Solution. *Entropy*, 24(11), 1665. `DOI: 10.3390/e24111665`
4. Läuchli, A. M., Herviou, L., Wilhelm, P. H., & Rychkov, S. (2025). Exact Diagonalization, Matrix Product States and Conformal Perturbation Theory Study of a 3D Ising Fuzzy Sphere Model. `DOI: 10.48550/arxiv.2504.00842`
5. Chang, C.-H., Dommes, V., Erramilli, R. S., Homrich, A., Kravchuk, P., Liu, A., Mitchell, M. S., Poland, D., & Simmons-Duffin, D. (2025). Bootstrapping the 3d Ising Stress Tensor. *Journal of High Energy Physics*, 2025(03), 136 (`arXiv:2411.15300`). `DOI: 10.1007/JHEP03(2025)136`
6. Poland, D., Prilepina, V., & Tadić, P. (2025). Mixed five-point correlators in the 3d Ising model. `DOI: 10.48550/arxiv.2507.01223`
7. Iqbal, N., & McGreevy, J. (2020). Toward a 3d Ising model with a weakly-coupled string theory dual. *SciPost Physics*, 9(2), 019. `DOI: 10.21468/SciPostPhys.9.2.019`
8. Cho, M., Gabai, B., Lin, Y.-H., Rodriguez, V. A., Sandor, J., & Yin, X. (2022). Bootstrapping the Ising Model on the Lattice. `DOI: 10.48550/arxiv.2206.12538`
9. El-Showk, S., Paulos, M. F., Poland, D., Rychkov, S., Simmons-Duffin, D., & Vichi, A. (2014). Solving the 3d Ising Model with the Conformal Bootstrap II. c-Minimization and Precise Critical Exponents. *Journal of Statistical Physics*, 157, 869–914. `DOI: 10.1007/s10955-014-1042-7`
10. Zhu, W., Han, C., Huffman, E., Hofmann, J. S., & He, Y.-C. (2023). Uncovering Conformal Symmetry in the 3D Ising Transition: State-Operator Correspondence from a Quantum Fuzzy Sphere Regularization. *Physical Review X*, 13(2), 021009. `DOI: 10.1103/PhysRevX.13.021009`
11. Hu, L., He, Y.-C., & Zhu, W. (2023). Operator Product Expansion Coefficients of the 3D Ising Criticality via Quantum Fuzzy Spheres. *Physical Review Letters*, 131(3), 031601. `DOI: 10.1103/PhysRevLett.131.031601`
12. Rychkov, S., Simmons-Duffin, D., & Zan, B. (2017). Non-gaussianity of the critical 3d Ising model. *SciPost Physics*, 2(1), 001. `DOI: 10.21468/SciPostPhys.2.1.001`
13. Caron-Huot, S. (2017). Analyticity in Spin in Conformal Theories. *Journal of High Energy Physics*, 2017(09), 078. `DOI: 10.1007/JHEP09(2017)078`
14. Rychkov, S. (2025). Conformal bootstrap: From Polyakov to our times. *International Journal of Modern Physics A*, 40(34), 2530021. `DOI: 10.1142/s0217751x25300212`
15. Chen, Y.-A. (2020). Exact bosonization in arbitrary dimensions. *Physical Review Research*, 2(3), 033527. `DOI: 10.1103/physrevresearch.2.033527`
16. Aizenman, M. (2025). Geometric Analysis of Ising Models, Part III. *Mathematical Physics, Analysis and Geometry*, 28, 32 (`arXiv:2509.02850`). `DOI: 10.1007/s11040-025-09528-w`
17. Viswanathan, G. M. (2023). A fermionic path integral for exact enumeration of polygons on the simple cubic lattice. `DOI: 10.48550/arxiv.2305.17046`
18. Caron-Huot, S., Gobeil, Y., & Zahraee, Z. (2023). The leading trajectory in the 2+1D Ising CFT. *Journal of High Energy Physics*, 2023(02), 190. `DOI: 10.1007/jhep02(2023)190`
19. El-Showk, S., Paulos, M., Poland, D., Rychkov, S., Simmons-Duffin, D., & Vichi, A. (2014). Conformal Field Theories in Fractional Dimensions. *Physical Review Letters*, 112(14), 141601 (`arXiv:1309.5089`). `DOI: 10.1103/PhysRevLett.112.141601`
20. Cappelli, A., Maffi, L., & Okuda, S. (2019). Critical Ising model in varying dimension by conformal bootstrap. *Journal of High Energy Physics*, 2019(01), 161 (`arXiv:1811.07751`). `DOI: 10.1007/JHEP01(2019)161`
21. Bonanno, C., Cappelli, A., Kompaniets, M., Okuda, S., & Wiese, K. J. (2023). Benchmarking the Ising universality class in $3 \le d < 4$ dimensions. *SciPost Physics*, 14(5), 135 (`arXiv:2210.03051`). `DOI: 10.21468/SciPostPhys.14.5.135`
