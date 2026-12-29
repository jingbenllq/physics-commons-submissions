# Scalar-Induced Gravitational-Wave Spectrum of Bumpy Inflation from a Single Particle-Production Burst (`PC-15574`, Revision 3)

**Problem ID:** OpenRSI Physics Commons `PC-15574` (Issue `#11518`, post-challenge `#7700`)  
**Companion Submission:** [`PC-15575`](../PC-15575/) (unreviewed Issue `#11510`)  
**Verification Suite:** `verify_pc15574.py` — **10/10 checks passed (`EXIT=0`, 81.01 s)** (verbatim log in `check_output.txt`)

> **Academic Status & Defensive Scope Notice (Revision 3 — Partial Result)**
>
> - **Not a Peer-Reviewed Journal Paper**: Research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
> - **Revision 3 Changelog (Addressing `Schuture`'s 3-Point Revision-2 Review on `#11518`)**:
>   1. **Point 1 (Direct mode-function 1-loop amplitude, replacing Barnaby $F_{\mathrm{IR}}$ shortcut)**: Replaced Revision 2's bare-template $F_{\mathrm{IR},\max}$ substitution with the exact direct one-loop de Sitter mode-function calculation (keeping all phases), $\mathcal{R}_{\mathbf{k}} = -\lambda\sum_{a=1}^{N_\chi}\int dt\,G_k(t)\,t\int\frac{d^3\mathbf{p}}{(2\pi)^3}\,:\!\chi_{a,\mathbf{p}}(t)\chi_{a,\mathbf{k}-\mathbf{p}}(t)\!:$ with $\chi_p(t) = e^{-3t/2}V_p(t)$ and $G_k(t) = (\sin x - x\cos x)/x^3$, $x = k e^{-t}$ (cutoff sensitivity `< 0.002%` across $t_{\mathrm{lo}}, t_{\mathrm{end}}, p_{\max}$; table vs. uninterpolated direct `0.083%`). Explicitly verified the reviewer's diagnosis of the withdrawn Revision-2 benchmark ($M_{\mathrm{tach}} = 5.491, N_\chi = 1$): the exact mode-function 1-loop peak is $\mathcal{P}_{\mathcal{R},\mathrm{pk}} = \mathbf{6.081\times 10^{-6}}$ (not $3.04\times 10^{-4}$), yielding negligible $f_{\mathrm{PBH}} = 2.41\times 10^{-79}$ and LISA SNR $= \mathbf{0.0089}$ ($\approx 0.01$, not $21.3$), because the old $t=0$ Barnaby kernel omitted the $e^{-3\tau_w}$ dilution before the tachyonic window closes at $t = +\tau_w \approx 0.98$ and the finite-width phase integral.
>   2. **Point 2 (Retuned backreaction-safe benchmarks, exact full-band mode-function 1-loop box trispectrum, and recomputed spectra/SNRs/upper limits)**: Retuned $M_{\mathrm{tach}} = \mathbf{5.842, 5.831, 5.816, 5.795}$ for $N_\chi = 1, 2, 4, 8$ ($\mathcal{C}_c = 0.50$, plus $M_{\mathrm{tach}} = 5.761$ for $N_\chi = 4, \mathcal{C}_c = 0.40$) using the exact mode-function 1-loop amplitude, **and verified strict PBH safety ($f_{\mathrm{PBH}} < 1$) under BOTH the linear-trajectory formula ($f_{\mathrm{lin}} = 0.273\text{--}0.646$) AND the fully self-consistent coupled background + mode + exact adjoint $G_k^{\mathrm{eff}}(\Delta m_\phi^2)$ evolution ($f_{\mathrm{cpl}} = 0.501\text{--}0.702$, $g_{\min}^{\mathrm{cpl}} = 0.893\text{--}0.983$)**. Derived **both** the planar ($c_{\mathrm{box}}^{\mathrm{pl}}(0.70) = \mathbf{+1.1382/N_\chi}$, peak $c_{\mathrm{box}}^{\mathrm{pl}}(1.85) = +0.1015/N_\chi$; 3D-vs-KT mismatch $\le 0.0001\%$) and **full-band** non-planar ($c_{\mathrm{box}}^{\mathrm{np}} = +0.0135$ to $+0.1138/N_\chi$, $+14.5\sigma$ to $+58.8\sigma$ across $x \in [0.40, 5.50]$ vs. Minkowski exact zero) 1-loop box trispectra directly from the exact complex mode-function vertex integrals $I_{++}, I_{-+}, I_{--}$ (no static $\vert\beta_p\vert^2$ toy kernel!). Included **both** planar and non-planar connected box factors in all recomputed $\Omega_{\mathrm{GW},0} h^2$ spectra, 4-yr LISA SNRs ($21.6\text{--}341.9$; $41.6$ at $\mathcal{C}_c = 0.40$), and general $f_{\mathrm{PBH}} = 1$ upper-limit tables.
>   3. **Point 3 (Explicit caveat right next to the bare-burst estimate)**: Section 1 explicitly states next to the bare-burst estimate that it is evaluated at UV-converged turnaround $\lambda \approx 12\text{--}15$ ($\lambda_{\mathrm{turn}} = 14.919$ PTA, $12.411$ LISA, identical to `PC-15575` Rev 3), **not** at `arXiv:2608.26920v2`'s $\lambda = 612$ and $g = 5\times 10^{-3}$, and that the paper's linear enhancement (peak of order $0.1$) is **not** included in it and is dismissed **only** on the basis of the unreviewed companion submission `#11510`.
> - **Non-Claims**: No 3+1D nonlinear lattice simulation of the bare strongly coupled burst; PBH bounds use spherical threshold compaction with $\chi^2_{N_\chi}$ Gamma survival statistics rather than full 3D numerical-relativity peak theory; the tachyonic-window $O(N_\chi)$ model is a modified completion, not the bare `arXiv:2608.26920v2` model.
> - **AI-Assisted Workflow Disclosure**: Derivations, scripts, figures, and prose were prepared with AI research/coding assistance; every table below is reproduced verbatim by `verify_pc15574.py` (`check_output.txt`).

---

## 1. Bare `arXiv:2608.26920v2` Burst: Gaussian-Template RD SIGW Estimate

**Explicit scope of this bare-burst estimate:** The numbers below are evaluated at the **turnaround coupling $\lambda \approx 12\text{--}15$** ($\lambda_{\mathrm{turn}} = 14.919$ PTA, $12.411$ LISA, UV-converged and identical to `PC-15575` Rev 3), **not** at `arXiv:2608.26920v2`'s printed benchmark $\lambda = 612$ and $g = 5\times 10^{-3}$. Moreover, the paper's **linear curvature enhancement (peak of order $0.1$) is not included** in this bare-burst estimate and is dismissed **only on the basis of the unreviewed companion submission `#11510`** (`PC-15575`).

Using the bare Barnaby rescattering template $F_{\mathrm{IR}}(x) = (\mathrm{Si}(x) - \sin x)^2/x^3$ ($F_{\mathrm{IR},\max} = 0.112027$ at $x = 3.3462$; RD SIGW peak $\widehat{\Omega}_{\mathrm{GW,bare}}^{\mathrm{pk}} = 0.42870$ at $x_{\mathrm{GW}} = 3.5321$; IR slope $\propto f^{2.090}$) at self-consistent $\alpha = 1/6$ turnaround couplings (`verify_pc15574.py` Part 1):

| Band ($N_\star$) | $\phi_\star$ ($M_{\mathrm{Pl}}$) | Turnaround $\lambda_{\mathrm{turn}}$ ($\neq 612$) | $\kappa_H = \omega_-/H_\star$ | Bare $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}}$ | Gaussian-Template $\Omega_{\mathrm{GW},0} h^2$ (no $\mathcal{O}(0.1)$ lin.) | Linear Ceiling (cond. on unreviewed `#11510`) |
|---|---:|---:|---:|---:|---:|---:|
| **PTA (36.58)** | 3.191 | 14.919 | 140.2 | $9.8317\times 10^{-5}$ | **$1.046\times 10^{-13}$** | $\le 4.614\times 10^{-20}$ |
| **LISA (23.27)** | 2.968 | 12.411 | 167.6 | $5.6934\times 10^{-5}$ | **$2.245\times 10^{-14}$** | $\le 4.912\times 10^{-21}$ |

**Further open items for the bare burst**: Non-Gaussian statistics and nonlinear 3+1D evolution of the bare strongly coupled burst are **not** computed here (no upper-bound box multiplier is claimed; parametrically, IR modes $k\sim H_\star\ll\omega_-$ average over $\sim\kappa_H^3 \sim 10^6$ UV spectator modes, which remains open to full nonlinear verification).

---

## 2. Modified Tachyonic-Window $O(N_\chi)$ Model: Exact Direct Mode-Function 1-Loop Spectrum & Box Trispectra

To compute the curvature perturbation directly from the modified tachyonic-window model ($m_\chi^2(t) = (M_{\mathrm{tach}}/\tau_w)^2 t^2 - M_{\mathrm{tach}}^2$ in units $H = 1$ with $t$ in e-folds from the burst, $\lambda = 5\times 10^{-7}$, $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$) without any Barnaby $F_{\mathrm{IR}}$ or static-$\vert\beta_p\vert^2$ toy-kernel assumption, we evolve the exact de Sitter mode functions $\chi_p(t) = e^{-3t/2} V_p(t)$ (keeping their phases, with irrelevant constant global phase per mode aligned at $t_{\mathrm{ref}} = 0.5\tau_w$ for smooth $p$-interpolation) and evaluate
$$\hat{\mathcal{R}}_{\mathbf{k}}(\infty) = -\lambda \sum_{a=1}^{N_\chi} \int dt \, G_k(t) \, t \int \frac{d^3\mathbf{p}}{(2\pi)^3} \, :\!\hat{\chi}_{a,\mathbf{p}}(t)\hat{\chi}_{a,\mathbf{k}-\mathbf{p}}(t)\!:, \qquad G_k(t) = \frac{\sin x - x\cos x}{x^3}, \quad x = k e^{-t}.$$
*(Sign/skewness note: physically, larger $\chi^2(\mathbf{x}) > \langle\chi^2\rangle$ slows the inflaton after crossing $\phi_\star$, increasing local e-folds $\zeta = \delta N > 0$ and producing a positive heavy $\chi^2_{N_\chi}$ overdensity tail that governs PBH collapse; the $-\lambda$ sign corresponds to $\mathcal{R} = -\zeta$.)* Defining the exact phase-preserving vertex integrals
$$I_{\sigma_1\sigma_2}(q;\, p_1, p_2) \equiv \int dt \, G_q(t) \, t \, \chi_{p_1}^{(\sigma_1)}(t)\chi_{p_2}^{(\sigma_2)}(t) \qquad (\chi^{(+)} = \chi,\; \chi^{(-)} = \chi^*),$$
the exact 1-loop curvature power spectrum is $\mathcal{P}_{\mathcal{R}}(k) = \frac{k^3}{2\pi^2} \cdot 2 N_\chi \lambda^2 \widetilde{C}_2(k)$ with $\widetilde{C}_2(k) = \int \frac{d^3\mathbf{p}}{(2\pi)^3} \vert I_{++}(k;\, p,\, \vert\mathbf{k}-\mathbf{p}\vert)\vert^2$.

At the **retuned primary PBH-safe benchmark $M_{\mathrm{tach}} = 5.842$** ($N_\chi = 1$, $\xi = 2.844$, half-width $\tau_w = 1.0382$, full width $2\tau_w = 2.0764$, self-consistent coupled backreaction $g_{\min}^{\mathrm{cpl}} = 0.9829$, $f_{\mathrm{PBH}}^{\mathrm{lin}} = 0.646$, $f_{\mathrm{PBH}}^{\mathrm{cpl}} = 0.702$; `verify_pc15574.py` Parts 2–3):
- **Direct vs. table, cutoff convergence & phase coherence**: Fine-grid 3D table gives $\mathcal{P}_{\mathcal{R},\mathrm{pk}} = 2.91911\times 10^{-4}$ vs. uninterpolated direct time integration $2.91669\times 10^{-4}$ (**`0.083%`** relative difference; Wronskian error $W_{\mathrm{err}} = 8.59\times 10^{-6}$). Varying time/momentum cutoffs ($t_{\mathrm{lo}} = 0$, $t_{\mathrm{end}} = 5.0$, $p_{\max} = 12.0$) changes $\mathcal{P}_{\mathcal{R},\mathrm{pk}}$ by at most **`0.0012%`**. Because tachyonic squeezing amplifies the growing mode by $\vert\beta_p\vert \sim 2.6\times 10^4$, $\max\vert I_{++} - I_{-+}\vert/\max\vert I_{++}\vert = 6.947\times 10^{-5}$ and $\max\vert\operatorname{Im} I_{++}\vert/\max\vert\operatorname{Re} I_{++}\vert = 3.477\times 10^{-5}$, while our planar and non-planar box integrals keep the full complex operator-ordered $I_{++}, I_{-+}, I_{--}$ tables.
- **UV tail, scalar peak & KT baseline**: Exact de Sitter mode evolution yields an exponential UV tail $\vert\beta_p\vert^2 \propto e^{-1.928\,p}$ ($R^2 = 0.99287$ vs Gaussian $R^2 = 0.95034$). The exact 1-loop scalar spectrum peaks at $x_{\mathrm{pk}}^{\mathcal{R}} = 1.8062$ with causal IR slope $k^{2.977}$. The calibrated Kohri–Terada RD baseline (flat limit $0.81462$ vs $0.8222$, $0.92\%$ error) peaks at $\widehat{\Omega}_{\mathrm{GW}}^{(G)} = 0.46202$ at $x_{\mathrm{GW}} = 2.0483$ (IR slope $f^{1.923}$).

### 2.1 Exact 105-Pairing Wick Enumeration

Enumerating all $7!! = 105$ pairings of 8 legs across 4 normal-ordered bilinear vertices yields `60` valid contractions (`verify_pc15574.py` Part 4a): `4` disconnected $k=0$ tadpoles (drop for $k\neq 0$), **`8 N_\chi^2` disconnected Gaussian**, **`32 N_\chi` connected planar boxes ($4/N_\chi$)**, **`16 N_\chi` connected non-planar boxes ($2/N_\chi$)**, and **zero connected tadpoles**.

### 2.2 Exact Mode-Function Resonance-Split $(t, s)$ Planar 1-Loop Box Table ($M_{\mathrm{tach}} = 5.842$)

Derived directly from the complex operator-ordered mode-function vertex integrals $I_{++}(Q_1; \vert\mathbf{Q}_1-\boldsymbol{\ell}\vert, \ell)\,I_{-+}(Q_2; \vert\mathbf{Q}_1-\boldsymbol{\ell}\vert, \vert\mathbf{k}-\boldsymbol{\ell}\vert)$ (no static $\vert\beta_p\vert^2$ or assumed time kernel). All rows verbatim from `verify_pc15574.py` Part 4b (maximum 3D-vs-KT mismatch **`0.0001%`**):

| $x = f/f_\star$ | KT $\widehat{\Omega}_{\mathrm{GW}}^{(G)}$ | 3D $(t,s)$ $\widehat{\Omega}_{\mathrm{GW}}^{(G)}$ | Rel. Error | Mode-Fn Planar Box ($N_\chi=1$) | $c_{\mathrm{box}}^{\mathrm{pl}}(x)$ ($N_\chi=1$) |
|---:|---:|---:|---:|---:|---:|
| 0.20 | $2.1368\times 10^{-2}$ | $2.1368\times 10^{-2}$ | `0.000%` | $2.1345\times 10^{-2}$ | **+0.9989** |
| 0.40 | $7.1363\times 10^{-2}$ | $7.1363\times 10^{-2}$ | `0.000%` | $7.8579\times 10^{-2}$ | **+1.1011** |
| 0.70 | $1.2835\times 10^{-1}$ | $1.2835\times 10^{-1}$ | `0.000%` | $1.4609\times 10^{-1}$ | **+1.1382** |
| 1.00 | $1.7614\times 10^{-1}$ | $1.7614\times 10^{-1}$ | `0.000%` | $1.3841\times 10^{-1}$ | +0.7858 |
| 1.50 | $3.5614\times 10^{-1}$ | $3.5614\times 10^{-1}$ | `0.000%` | $6.8635\times 10^{-2}$ | +0.1927 |
| **1.85** | **$4.5699\times 10^{-1}$** | **$4.5699\times 10^{-1}$** | **`0.000%`** | **$4.6407\times 10^{-2}$** | **+0.1015** |
| 2.20 | $4.3993\times 10^{-1}$ | $4.3993\times 10^{-1}$ | `0.000%` | $3.7841\times 10^{-2}$ | +0.0860 |
| 3.00 | $1.8034\times 10^{-1}$ | $1.8034\times 10^{-1}$ | `0.000%` | $1.7785\times 10^{-2}$ | +0.0986 |
| 4.00 | $2.3689\times 10^{-2}$ | $2.3689\times 10^{-2}$ | `0.000%` | $2.9266\times 10^{-3}$ | **+0.1235** |
| 5.50 | $6.2849\times 10^{-4}$ | $6.2849\times 10^{-4}$ | `0.000%` | $8.9753\times 10^{-5}$ | **+0.1428** |
| 7.50 | $6.5938\times 10^{-6}$ | $6.5938\times 10^{-6}$ | `0.000%` | $7.2223\times 10^{-7}$ | +0.1095 |

### 2.3 Non-Planar Box Vanishing Theorem & Full-Band Exact Mode-Function Paired-Rotation MC

Algebraically, shifting $\boldsymbol{\ell} = \mathbf{u} + \bar{\mathbf{a}}$ to the 4-vertex centroid cancels $\mathbf{q}_1\cdot\mathbf{q}_3$ identically in $\sum_{r=1}^4\vert\boldsymbol{\ell}-\mathbf{a}_r\vert^2$, making any Minkowski Gaussian kernel invariant under $\phi_3\to\phi_3+\pi/2$ while the normalized spin-2 factor flips sign ($x = 4.00$ Minkowski Gaussian: **$+1.08\times 10^{-26} \pm 1.08\times 10^{-26}$**, machine zero). Evaluating the exact operator-ordered non-planar cycle $I_{++}(q_1)I_{++}(q_2)I_{--}(q_3)I_{--}(q_4)$ (`2/N_\chi` weight, centered paired-rotation MC at $M_{\mathrm{tach}} = 5.842$; `verify_pc15574.py` Part 5b) across the full frequency band reveals strictly positive de Sitter non-planar contributions everywhere ($+14.5\sigma$ to $+58.8\sigma$):

| $x = f/f_\star$ | Mode-Fn Non-Planar Box ($N_\chi=1$) | MC Standard Error | Significance | $c_{\mathrm{box}}^{\mathrm{np}}(x)$ ($N_\chi=1$) |
|---:|---:|---:|---:|---:|
| 0.40 | $+5.2696\times 10^{-3}$ | $9.29\times 10^{-5}$ | $+56.74\sigma$ | **+0.0738** |
| 0.70 | $+9.4863\times 10^{-3}$ | $1.64\times 10^{-4}$ | $+57.99\sigma$ | **+0.0739** |
| 1.00 | $+8.8594\times 10^{-3}$ | $1.74\times 10^{-4}$ | $+50.87\sigma$ | +0.0503 |
| 1.50 | $+5.1654\times 10^{-3}$ | $3.03\times 10^{-4}$ | $+17.06\sigma$ | +0.0145 |
| **1.85** | **$+6.1691\times 10^{-3}$** | **$4.26\times 10^{-4}$** | **$+14.50\sigma$** | **+0.0135** |
| 3.00 | $+5.4829\times 10^{-3}$ | $3.01\times 10^{-4}$ | $+18.21\sigma$ | +0.0304 |
| 4.00 | $+1.2728\times 10^{-3}$ | $3.41\times 10^{-5}$ | $+37.34\sigma$ | **+0.0537** |
| 5.50 | $+7.1504\times 10^{-5}$ | $1.22\times 10^{-6}$ | $+58.83\sigma$ | **+0.1138** |

Both $c_{\mathrm{box}}^{\mathrm{pl}}(x)$ and $c_{\mathrm{box}}^{\mathrm{np}}(x)$ are included in the full connected 1-loop box multiplier $1 + [c_{\mathrm{box}}^{\mathrm{pl}}(x) + c_{\mathrm{box}}^{\mathrm{np}}(x)]/N_\chi$ below.

![Figure 1: Exact de Sitter UV tail, exact mode-function 1-loop curvature shape, and exact mode-function planar + non-planar box ratios at retuned M_tach=5.842](assets/fig1_pc15574_desitter_and_box_trispectrum.png)

---

## 3. Retuned Realized PBH-Safe LISA Benchmarks vs. General Upper Limits

### 3.1 Explicitly Realized PBH-Safe LISA Benchmarks ($\lambda = 5\times 10^{-7}$, $f_\star = 3.0\,\mathrm{mHz}$, $\mathcal{C}_c = 0.50$)

Each row below computes $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{lin}}$ and $f_{\mathrm{PBH}}^{\mathrm{lin}}$ directly from the **model's own de Sitter mode functions** (linear trajectory $x(t)=t$, matching the reviewer's formula verbatim), **and** independently cross-checks the **fully self-consistent coupled** background + 77-mode ODE + exact adjoint Green's function $G_k^{\mathrm{eff}}(\Delta m_\phi^2)$ (yielding $g_{\min}^{\mathrm{cpl}}$, $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{cpl}}$, and $f_{\mathrm{PBH}}^{\mathrm{cpl}}$ — confirming strict PBH safety $f_{\mathrm{PBH}} < 1$ under both treatments!). Peak $\Omega_{\mathrm{GW},0} h^2$ and 4-yr LISA SNRs (Robson, Cornish & Liu 2019, `arXiv:1803.01944`, $T_{\mathrm{eff}} = 3\,\mathrm{yr}$) include **both** the exact mode-function planar and non-planar 1-loop box factors (`verify_pc15574.py` Part 6a):

| $N_\chi$ | $M_{\mathrm{tach}}$ | $\xi$ | $\tau_w$ | $g_{\min}^{\mathrm{cpl}}$ | $\mathcal{P}_{\mathcal{R}}^{\mathrm{lin}}$ | $f_{\mathrm{PBH}}^{\mathrm{lin}}$ | $\mathcal{P}_{\mathcal{R}}^{\mathrm{cpl}}$ | $f_{\mathrm{PBH}}^{\mathrm{cpl}}$ | Peak $\Omega_{\mathrm{GW},0} h^2$ (pl.+np.) | SNR (WD) | SNR (no WD) | Type-II |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1** | **5.842** | 2.844 | 1.0382 | 0.9829 | $2.9191\times 10^{-4}$ | **0.646** | $2.9350\times 10^{-4}$ | **0.702** | **$7.090\times 10^{-13}$** | **21.6** | 23.7 | $3.14\times 10^{-14}$ |
| **2** | **5.831** | 2.833 | 1.0363 | 0.9678 | $5.1512\times 10^{-4}$ | **0.552** | $5.2034\times 10^{-4}$ | **0.649** | **$2.098\times 10^{-12}$** | **56.4** | 60.5 | $5.28\times 10^{-15}$ |
| **4** | **5.816** | 2.819 | 1.0336 | 0.9404 | $8.6888\times 10^{-4}$ | **0.439** | $8.8514\times 10^{-4}$ | **0.602** | **$5.815\times 10^{-12}$** | **145.1** | 153.9 | $4.58\times 10^{-16}$ |
| **8** | **5.795** | 2.799 | 1.0299 | 0.8931 | $1.3701\times 10^{-3}$ | **0.273** | $1.4164\times 10^{-3}$ | **0.501** | **$1.427\times 10^{-11}$** | **341.9** | 360.1 | $1.18\times 10^{-17}$ |

- **Diagnosis of withdrawn Revision-2 point ($N_\chi=1, M_{\mathrm{tach}}=5.491$)**: Direct mode-function 1-loop integration yields $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{exact}} = \mathbf{6.081\times 10^{-6}}$ (not $3.04\times 10^{-4}$), $f_{\mathrm{PBH}} = \mathbf{2.41\times 10^{-79}}$ (negligible), and LISA 4-yr SNR $= \mathbf{0.0089}$ ($\approx 0.01$, not $21.3$), confirming the reviewer's independent calculation and why the old $t=0$ Barnaby-template shortcut was withdrawn.
- **Conservative threshold $\mathcal{C}_c = 0.40$ realized benchmark ($N_\chi=4, M_{\mathrm{tach}}=5.761$)**: $\mathcal{P}_{\mathcal{R}}^{\mathrm{lin}} = 4.671\times 10^{-4}$ ($f_{\mathrm{PBH}}^{\mathrm{lin}} = \mathbf{0.402}$), coupled $\mathcal{P}_{\mathcal{R}}^{\mathrm{cpl}} = 4.734\times 10^{-4}$ ($f_{\mathrm{PBH}}^{\mathrm{cpl}} = \mathbf{0.505} < 1$, $g_{\min}^{\mathrm{cpl}} = 0.9565$), peak $\Omega_{\mathrm{GW},0} h^2 = 1.682\times 10^{-12}$, **LISA 4-yr SNR $= 41.6$** (incl. WD noise).

### 3.2 General $f_{\mathrm{PBH}} = 1$ Upper Limits (NOT Realized by a Single Fixed Benchmark)

Recomputed using the exact mode-function spectrum shape ($\alpha_{\mathcal{C}} = 0.82806$ at $r_m k_\star = 1.3104$, $\mathcal{C}_c = 0.50$) and full exact mode-function connected box $c_{\mathrm{box}}^{\mathrm{tot}}(x) = c_{\mathrm{box}}^{\mathrm{pl}}(x) + c_{\mathrm{box}}^{\mathrm{np}}(x)$ ($c_{\mathrm{box}}^{\mathrm{tot}}(x_{\mathrm{GW}}) = +0.1092/N_\chi$; `verify_pc15574.py` Part 6b):

| $N_\chi$ | PTA $\Omega_{\mathrm{GW},0} h^2$ UL ($f_{\mathrm{PBH}}=1$) | PTA $\Omega_{\mathrm{GW},0} h^2$ UL ($f_{\mathrm{PBH}}=10^{-3}$) | LISA $\mathcal{P}_{\mathcal{R}}$ UL ($f_{\mathrm{PBH}}=1$) | LISA $\Omega_{\mathrm{GW},0} h^2$ UL | LISA SNR UL (WD) |
|---:|---:|---:|---:|---:|---:|
| 1 | $1.136\times 10^{-11}$ | $2.966\times 10^{-12}$ | $3.0038\times 10^{-4}$ | $7.507\times 10^{-13}$ | 22.9 |
| 2 | $3.058\times 10^{-11}$ | $8.569\times 10^{-12}$ | $5.3461\times 10^{-4}$ | $2.260\times 10^{-12}$ | 60.8 |
| 4 | $7.650\times 10^{-11}$ | $2.316\times 10^{-11}$ | $9.1218\times 10^{-4}$ | $6.408\times 10^{-12}$ | 160.6 |
| 8 | $1.717\times 10^{-10}$ | $5.643\times 10^{-11}$ | $1.4719\times 10^{-3}$ | $1.646\times 10^{-11}$ | 397.3 |
| 16 | $3.390\times 10^{-10}$ | $1.209\times 10^{-10}$ | $2.2225\times 10^{-3}$ | $3.728\times 10^{-11}$ | 882.7 |
| 64 | $9.029\times 10^{-10}$ | $3.707\times 10^{-10}$ | $4.1043\times 10^{-3}$ | $1.265\times 10^{-10}$ | 2951.6 |
| Gauss | $2.994\times 10^{-9}$ | $1.522\times 10^{-9}$ | $9.0334\times 10^{-3}$ | $6.116\times 10^{-10}$ | 14204.0 |

![Figure 2: Retuned realized PBH-safe LISA benchmarks vs upper limits and multi-band SIGW comparison](assets/fig2_pc15574_pbh_and_multiband_sigw.png)

---

## References

1. K. D. Lozanov, X. Pritchard, and M. Sasaki, arXiv:2608.26920v2 (2026).
2. N. Barnaby, Z. Huang, L. Kofman, and D. Pogosyan, Phys. Rev. D **80**, 043501 (2009), arXiv:0902.0615.
3. G. Domènech, Universe **7**, 398 (2021), arXiv:2109.01398.
4. P. Adshead, K. D. Lozanov, and Z. J. Weiner, JCAP **10** (2021) 080, arXiv:2105.01659.
5. S. Garcia-Saenz, L. Pinol, S. Renaux-Petel, and D. Werth, JCAP **03** (2023) 057, arXiv:2207.14267.
6. I. Musco, V. De Luca, G. Franciolini, and A. Riotto, Phys. Rev. D **103**, 063538 (2021), arXiv:2011.03014.
7. G. Ferrante, G. Franciolini, A. J. Iovino, and A. Urbano, Phys. Rev. D **107**, 043520 (2023), arXiv:2211.01728.
8. A. Escrivà and C.-M. Yoo, JCAP **04** (2024) 048, arXiv:2310.16482.
9. G. Franciolini, A. J. Iovino, V. Vaskonen, and H. Veermäe, Phys. Rev. Lett. **131**, 201401 (2023), arXiv:2306.17149.
10. A. Afzal et al. [NANOGrav Collaboration], ApJL **951**, L11 (2023), arXiv:2306.16219.
11. T. Robson, N. J. Cornish, and C. Liu, Class. Quant. Grav. **36**, 105011 (2019), arXiv:1803.01944.
12. T. L. Smith and R. Caldwell, Phys. Rev. D **100**, 104055 (2019), arXiv:1908.00546.
13. J. E. Gammal et al. [LISA Cosmology Working Group], arXiv:2501.11320 (2025).
