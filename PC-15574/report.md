# Scalar-Induced Gravitational-Wave Spectrum of Bumpy Inflation from a Single Particle-Production Burst (`PC-15574`)

**Problem ID:** OpenRSI Physics Commons `PC-15574` (incorporating post-challenge specification `#7700`)  
**Companion Solution:** [`PC-15575`](../PC-15575/) (*Quantum control of the large-coupling curvature enhancement in bumpy inflation*)  
**Verification Suite:** `verify_pc15574.py` — **12/12 checks passed (`EXIT=0`, 22.14 s)** (verbatim log in `check_output.txt`)

> **Academic Status & Defensive Scope Notice**
>
> - **Not a Peer-Reviewed Journal Paper**: This document is a research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` status is not equivalent to formal peer review or journal publication).
> - **Rigor Tiers**: The 105-pairing Wick contraction enumeration, the Minkowski Gaussian non-planar box spin-2 vanishing theorem, and the $\frac{16}{81}$ radiation-domination linear compaction factor are exact analytic/combinatorial results. The bare-model turnaround SIGW spectra, exact de Sitter mode integration, 3D momentum convolution, resonance-split $(t,s)$ planar box quadrature, paired-rotation Monte Carlo non-planar check, and $\chi^2_{N_\chi}$ Gamma-tail PBH/SNR tables are reproducible numerical evaluations.
> - **Explicit Separation of Bare Model vs. Modified Completion & Non-Claims**:
>   1. *Literal bare model (`arXiv:2608.26920v2`)*: Section 1 explicitly computes and verifies the full radiation-domination SIGW spectrum $\Omega_{\mathrm{GW},0} h^2(f)$ of the **literal bare** $\frac{1}{2}\lambda(\phi-\phi_\star)^2\chi^2$ burst at self-consistent $\alpha=1/6$ turnaround parameters for both PTA and LISA. We do **not** run a 3+1D nonlinear lattice simulation of the bare strongly coupled burst.
>   2. *Modified radiatively controlled completion*: Sections 2–3 analyze a **localized tachyonic-window $O(N_\chi)$ completion** ($m_\chi^2 = \lambda(\phi-\phi_\star)^2 - \mu_\chi^2$ at LISA-band $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$, motivated by `PC-15575`) to obtain a perturbatively controlled, non-Gaussian bilinear curvature source with exact de Sitter UV tail.
>   3. *PBH collapse approximation*: Section 3 applies spherical threshold compaction with Press–Schechter / regularized $\chi^2_{N_\chi}$ Gamma survival statistics across $\mathcal{C}_c \in [0.40, 0.59]$, **not** full 3D numerical-relativity peak theory.
> - **AI-Assisted Workflow Disclosure**: Derivations, auditing scripts, figure scripts, and prose were developed with AI research/coding assistance; every equation and table below was audited and reproduced verbatim by `verify_pc15574.py` (`check_output.txt`).

---

## Executive Summary

We determine the present-day scalar-induced gravitational-wave (SIGW) spectrum $\Omega_{\mathrm{GW},0} h^2(f)$ from a single inflationary particle-production burst, explicitly separating (i) the **literal bare** `arXiv:2608.26920v2` burst (computed directly at self-consistent PTA and LISA turnaround couplings) from (ii) a **radiatively controlled tachyonic-window $O(N_\chi)$ completion** (incorporating genuine 1-loop connected box trispectra and exact nonlinear compaction PBH bounds):

1. **Literal Bare-Model SIGW Spectrum (`arXiv:2608.26920v2`):** Using self-consistent $\alpha = 1/6$ turnaround couplings from the exact coupled mode ODE (`PC-15575`), the bare Barnaby rescattering template $F_{\mathrm{IR}}(x) = (\mathrm{Si}(x) - \sin x)^2/x^3$ ($F_{\mathrm{IR},\max} = 0.112027$ at $x = 3.3431$) generates a Gaussian RD SIGW template peaking at $\widehat{\Omega}_{\mathrm{GW,bare}}^{\mathrm{pk}} = 0.42871$ at $x_{\mathrm{GW}} = 3.5321$ (IR slope $\propto f^{2.090}$):
   - **PTA band** ($N_\star = 36.58$, $\phi_\star = 3.191\,M_{\mathrm{Pl}}$, $\lambda_{\mathrm{turn}} = 14.823$): $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 9.7209\times 10^{-5} \implies \Omega_{\mathrm{GW},0} h^2(f_{\mathrm{pk}}) = \mathbf{1.022\times 10^{-13}}$ (Gaussian; $\lesssim 2\times 10^{-13}$ allowing $\mathcal{O}(1)$ bilinear box factors). The causal linear ceiling ($\le 65.2\,\mathcal{P}_{\mathcal{R},\mathrm{SR}}$) contributes only $\le 4.614\times 10^{-20}$.
   - **LISA band** ($N_\star = 23.27$, $\phi_\star = 2.968\,M_{\mathrm{Pl}}$, $\lambda_{\mathrm{turn}} = 12.358$): $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 5.6505\times 10^{-5} \implies \Omega_{\mathrm{GW},0} h^2(f_{\mathrm{pk}}) = \mathbf{2.211\times 10^{-14}}$ (Gaussian; causal linear ceiling $\le 4.912\times 10^{-21}$).
   Both bands are completely unobservable (roughly $10^5\times$ below NANOGrav 15-yr and $>10^2\times$ below LISA sensitivity) and non-perturbative ($\Lambda_{\mathrm{LP}}/\mu_0 \approx 3.1\text{--}3.7$ in `PC-15575`).
2. **Tachyonic-Window Exact de Sitter UV Tail & 3D Convolution:** At LISA-band $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$ ($\lambda = 5\times 10^{-7}$, $M_{\mathrm{tach}} = 5.60$, half-width $\tau_w = 0.9952$, full width $2\tau_w = 1.9904$), exact de Sitter mode evolution yields an exponential UV tail $\vert\beta_p\vert^2 \propto e^{-1.904\,p}$ ($R^2 = 0.99355$ vs Minkowski Gaussian $R^2 = 0.95215$). Exact 3D momentum convolution shifts the curvature peak to $x_{\mathrm{pk}}^{\mathcal{R}} = 1.6242$, multiplies the peak by geometric factor $0.0974$ relative to the $k\to 0$ envelope, and gives causal IR scaling $k^{2.974}$.
3. **Calibrated Kohri–Terada Gaussian Baseline:** Flat-spectrum calibration gives $0.81462$ vs exact $0.8222$ ($0.92\%$ error). For the 3D-convolved de Sitter curvature shape, $\widehat{\Omega}_{\mathrm{GW}}^{(G)}(x)$ peaks at **$0.45322$** at **$x_{\mathrm{GW},\mathrm{pk}} = 1.7190$** (IR slope $f^{1.868}$).
4. **Exact 105-Pairing Wick Enumeration & Resonance-Split Planar Box:** Exact enumeration of all $7!! = 105$ pairings of 8 spectator legs across 4 normal-ordered bilinear vertices yields `60` valid contractions: `4` disconnected $k=0$ tadpoles + `8` disconnected Gaussian ($8N_\chi^2$) + `48` connected 4-cycles (**zero connected tadpoles!**), splitting into **`32` planar ($C$-type, weight $4/N_\chi$)** and **`16` non-planar ($Z$-type, weight $2/N_\chi$)**. Switching the planar 3D quadrature to resonance-split Kohri–Terada elliptic coordinates $(t, s)$ reduces the 3D-vs-KT mismatch to **`<= 0.001%` across all 12 frequencies in $[0.20, 9.00]$**, confirming a strong IR shoulder lift of **$+66.7\%/N_\chi$ to $+75.7\%/N_\chi$** at $x \in [0.20, 0.70]$ vs **$+6.53\%/N_\chi$** at $x = 1.75$.
5. **Exact Non-Planar Vanishing Theorem & Clean $+14.91\sigma$ de Sitter UV Revival:** For any Minkowski Gaussian $P_\chi(p) \propto e^{-\gamma p^2}$, the 4-vertex centroid variance $\sum_{r=1}^4 \vert\mathbf{a}_r - \bar{\mathbf{a}}\vert^2$ cancels $\mathbf{q}_1\cdot\mathbf{q}_3$ identically and is invariant under $\phi_3 \to \phi_3 + \pi/2$, while the spin-2 projection flips sign—forcing the non-planar box to vanish identically. Using the exact $2/N_\chi$ non-planar weight and properly normalized spin-2 factor, paired-rotation MC confirms Minkowski machine zero ($+1.75\times 10^{-17} \pm 1.08\times 10^{-17}$) and detects unambiguous positive de Sitter UV revivals: **$+8.561\times 10^{-4} \pm 5.74\times 10^{-5}$ ($+14.91\sigma$, $c_{\mathrm{box}}^{\mathrm{np}} = +5.25\%/N_\chi$)** at $x = 3.60$ and **$+4.114\times 10^{-5} \pm 3.61\times 10^{-6}$ ($+11.39\sigma$, $+10.24\%/N_\chi$)** at $x = 4.80$.
6. **Exact $\frac{16}{81}$ Nonlinear Compaction PBH Bounds (PTA No-Go vs. LISA Window):** With $\alpha_{\mathcal{C}} = 0.81849$ (at $r_m k_\star = 1.4834$), $\mathcal{C}_c = 0.50$, and the $\chi^2_{N_\chi}$ Gamma survival tail:
   - **PTA No-Go:** $\Omega_{\mathrm{GW},0} h^2 \le 1.096\times 10^{-11}$ ($N_\chi = 1$) to $1.714\times 10^{-10}$ ($N_\chi = 8$) at $f_{\mathrm{PBH}} = 1$ ($\ge 58\times$ below NANOGrav's $\sim 10^{-8}$ signal).
   - **LISA Asteroid-Mass Window ($f_\star = 3.0\,\mathrm{mHz}$):** $\Omega_{\mathrm{GW},0} h^2 = 7.316\times 10^{-13}$ to $1.661\times 10^{-11}$ with 4-yr LISA SNR (incl. Galactic WD confusion noise, Robson et al. 2019) of **21.8 ($N_\chi = 1$), 61.9 ($N_\chi = 2$), 170.3 ($N_\chi = 4$), 430.6 ($N_\chi = 8$)**, Type-II fraction $\le 8.30\times 10^{-14}$, remaining **SNR $= 6.4\text{--}125.7$** even at the conservative threshold $\mathcal{C}_c = 0.40$.

---

## 1. Literal Bare Lozanov–Pritchard–Sasaki Model: Full SIGW Spectrum

Before introducing any UV-controlled modification, we evaluate the SIGW spectrum of the **literal bare** potential $V_{\mathrm{int}} = \frac{1}{2}\lambda(\phi-\phi_\star)^2\chi^2$ on the $\alpha = 1/6$ T-model ($A_s = 2.2\times 10^{-9}$ at $N_{\mathrm{CMB}} = 55$), using self-consistent turnaround couplings $\lambda_{\mathrm{turn}}$ computed directly from the 60-mode coupled ODE in `verify_pc15574.py` Part 1 (matching `PC-15575` to $\le 0.002$):

| Band ($N_\star$) | $\phi_\star$ ($M_{\mathrm{Pl}}$) | $k_\star$ ($\mathrm{Mpc}^{-1}$) | $\lambda_{\mathrm{crit}}$ | Coupled $\lambda_{\mathrm{turn}}$ | Bare $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}}$ | Gaussian $\Omega_{\mathrm{GW},0} h^2(f_{\mathrm{pk}})$ | Causal-Linear Ceiling $\Omega_{\mathrm{GW},0} h^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **PTA (36.58)** | 3.191 | $5.0\times 10^6$ | 14.523 | 14.823 | $9.7209\times 10^{-5}$ | **$1.022\times 10^{-13}$** | $\le 4.614\times 10^{-20}$ |
| **LISA (23.27)** | 2.968 | $3.0\times 10^{12}$ | 12.138 | 12.358 | $5.6505\times 10^{-5}$ | **$2.211\times 10^{-14}$** | $\le 4.912\times 10^{-21}$ |

Here the bare Barnaby rescattering power shape is $S_{\mathrm{bare}}(x) = F_{\mathrm{IR}}(x)/F_{\mathrm{IR},\max}$, where $F_{\mathrm{IR}}(x) = (\mathrm{Si}(x) - \sin x)^2/x^3$ attains $F_{\mathrm{IR},\max} = 0.112027$ at $x = 3.3431$. Feeding $S_{\mathrm{bare}}$ through the exact radiation-domination Kohri–Terada kernel gives:
- Peak normalized amplitude: $\widehat{\Omega}_{\mathrm{GW,bare}}^{\mathrm{pk}} = 0.42871$ at $x_{\mathrm{GW}} = 3.5321$.
- Causal IR slope ($x \in [0.15, 0.60]$): $\widehat{\Omega}_{\mathrm{GW,bare}}(x) \propto x^{2.090}$.
- Radiation-epoch dilution factors: $c_g^{\mathrm{PTA}} = 0.6037$ ($g_* = 28.0$), $c_g^{\mathrm{LISA}} = 0.3865$ ($g_* = 106.75$), and $\Omega_{r,0} h^2 = 4.18\times 10^{-5}$.

Note that the bare rescattering channel is also bilinear in $\chi$ ($N_\chi = 1$), so connected 1-loop box contractions modify $\Omega_{\mathrm{GW},0} h^2$ by at most an $\mathcal{O}(1)$ factor ($\lesssim 2\times$), leaving the bare model unobservable in both PTA and LISA bands (and subject to the 1-loop RG/Hartree/2PI breakdown proved in `PC-15575`).

---

## 2. Radiatively Controlled Tachyonic-Window $O(N_\chi)$ Completion & 1-Loop Box Trispectrum

Motivated by `PC-15575` Section 4, we now analyze the perturbatively controlled completion $m_\chi^2(\phi) = \lambda(\phi-\phi_\star)^2 - \mu_\chi^2$ with $N_\chi$ identical real spectators at the LISA-band slow-roll amplitude $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$, $\lambda = 5\times 10^{-7}$, $M_{\mathrm{tach}} = 5.60$ ($\xi = 2.613$, half-width $\tau_w = 0.9952$, full width $2\tau_w = 1.9904$, $g_{\min} = 1 - 0.0928\,N_\chi/e \in [0.727, 0.966]$ for $N_\chi \in [1, 8]$).

The bilinear curvature perturbation is $\mathcal{R}_{\mathrm{resc}}(\mathbf{k}) = G_{\mathrm{resc}}(k)\sum_{a=1}^{N_\chi}\int\frac{d^3\ell}{(2\pi)^3}\chi_a(\boldsymbol{\ell})\chi_a(\mathbf{k}-\boldsymbol{\ell})$ with $G_{\mathrm{resc}}(x) \propto (\mathrm{Si}(x) - \sin x)/x^3$. Exact de Sitter mode evolution yields an **exponential UV tail** $\vert\beta_p\vert^2 \propto e^{-1.904\,p}$ ($R^2 = 0.99355$ vs Minkowski Gaussian $R^2 = 0.95215$). Exact 3D convolution places the scalar peak at $x_{\mathrm{pk}}^{\mathcal{R}} = 1.6242$, suppresses the peak by $0.0974$ relative to the $k\to 0$ envelope, and enforces causal IR scaling $k^{2.974}$.

### 2.1 Exact 105-Pairing Wick Enumeration

Enumerating all $7!! = 105$ pairings of the 8 spectator legs across the 4 normal-ordered vertices $V_0(\mathbf{q}_1)$, $V_1(\mathbf{k}-\mathbf{q}_1)$, $V_2(\mathbf{q}_3)$, $V_3(-\mathbf{k}-\mathbf{q}_3)$ yields (`verify_pc15574.py` Part 4a):

| Contraction Class | Multigraph Topology | Count ($N_\chi$ Scaling) | Weight Relative to Disconnected Gaussian |
|---|---|---:|---:|
| Disconnected self-loops (forbidden by $: \chi^2 :$) | Any vertex self-loop | 45 | — (excluded) |
| Disconnected $k=0$ tadpole | $((0,1),(0,1),(2,3),(2,3))$ | $4\,N_\chi^2$ | Drops identically for $k \neq 0$ |
| **Disconnected Gaussian** | $((0,2)^2,(1,3)^2)$ & $((0,3)^2,(1,2)^2)$ | **$8\,N_\chi^2$** | $1$ |
| **Connected Planar Box ($C$-type)** | $(0\text{-}1\text{-}2\text{-}3\text{-}0)$ & $(0\text{-}1\text{-}3\text{-}2\text{-}0)$ | **$32\,N_\chi$** | **$4/N_\chi$** |
| **Connected Non-Planar Box ($Z$-type)** | $(0\text{-}2\text{-}1\text{-}3\text{-}0)$ | **$16\,N_\chi$** | **$2/N_\chi$** |
| Connected reducible tadpoles | None exist for $: \chi^2 :$ | **0** | **0** |

The total normal-ordered count is $4 + 8 + 32 + 16 = 60$ (plus $45$ forbidden self-loops $= 105$).

### 2.2 Resonance-Split $(t, s)$ Planar 1-Loop Box Quadrature

Evaluating the 3D planar box integral in exact **resonance-split Kohri–Terada elliptic coordinates $(t, s)$** (splitting $t$ at the logarithmic resonance $t_{\mathrm{res}} = \sqrt{3} - 1$ with `30 + 30 + 24` Gauss–Legendre nodes in $t$ and `32` in $s$) eliminates quadrature error across the entire spectrum. All rows below come verbatim from `verify_pc15574.py` Part 4b:

| $x = f/f_\star$ | Gaussian $\widehat{\Omega}_{\mathrm{GW}}^{(G)}$ (KT) | Gaussian $\widehat{\Omega}_{\mathrm{GW}}^{(G)}$ (3D $t,s$) | Rel. Error | Planar Box $\widehat{\Omega}_{\mathrm{box}}^{\mathrm{pl}}$ ($N_\chi=1$) | Ratio $c_{\mathrm{box}}^{\mathrm{pl}}(x)$ ($N_\chi=1$) |
|---:|---:|---:|---:|---:|---:|
| 0.20 | $2.4843\times 10^{-2}$ | $2.4843\times 10^{-2}$ | `0.000%` | $1.6568\times 10^{-2}$ | **+0.6669** |
| 0.40 | $7.8737\times 10^{-2}$ | $7.8737\times 10^{-2}$ | `0.000%` | $5.8784\times 10^{-2}$ | **+0.7466** |
| 0.70 | $1.3287\times 10^{-1}$ | $1.3287\times 10^{-1}$ | `0.000%` | $1.0064\times 10^{-1}$ | **+0.7574** |
| 1.00 | $1.9239\times 10^{-1}$ | $1.9239\times 10^{-1}$ | `0.000%` | $8.4908\times 10^{-2}$ | +0.4413 |
| 1.50 | $4.0088\times 10^{-1}$ | $4.0088\times 10^{-1}$ | `0.000%` | $3.7359\times 10^{-2}$ | +0.0932 |
| **1.75** | **$4.5566\times 10^{-1}$** | **$4.5566\times 10^{-1}$** | **`0.000%`** | **$2.9759\times 10^{-2}$** | **+0.0653** |
| 2.00 | $4.2992\times 10^{-1}$ | $4.2992\times 10^{-1}$ | `0.000%` | $2.6725\times 10^{-2}$ | +0.0622 |
| 2.80 | $1.3519\times 10^{-1}$ | $1.3519\times 10^{-1}$ | `0.000%` | $1.1772\times 10^{-2}$ | +0.0871 |
| 3.60 | $1.6323\times 10^{-2}$ | $1.6323\times 10^{-2}$ | `0.000%` | $2.0003\times 10^{-3}$ | **+0.1225** |
| 4.80 | $4.0161\times 10^{-4}$ | $4.0161\times 10^{-4}$ | `0.000%` | $5.3165\times 10^{-5}$ | **+0.1324** |
| 6.50 | $2.8477\times 10^{-6}$ | $2.8477\times 10^{-6}$ | `0.000%` | $1.6372\times 10^{-7}$ | +0.0575 |
| 9.00 | $8.1296\times 10^{-10}$ | $8.1297\times 10^{-10}$ | `0.001%` | $2.9419\times 10^{-11}$ | +0.0362 |

The maximum relative error between the 3D quadrature and the calibrated Kohri–Terada benchmark across all 12 points is **`0.001%`**.

### 2.3 Exact Non-Planar Box Vanishing Theorem & Clean Paired-Rotation MC

**Theorem (Minkowski Gaussian Non-Planar Vanishing).** *In the non-planar 1-loop box integral with external $\mathbf{k} = (0,0,k)$ and vertices $\mathbf{a}_1 = \mathbf{0}$, $\mathbf{a}_2 = \mathbf{q}_1$, $\mathbf{a}_3 = \mathbf{q}_1 + \mathbf{q}_3$, $\mathbf{a}_4 = \mathbf{k} + \mathbf{q}_3$, shifting $\boldsymbol{\ell} = \mathbf{u} + \bar{\mathbf{a}}$ to the centroid $\bar{\mathbf{a}} = \frac{1}{2}\mathbf{q}_1 + \frac{1}{2}\mathbf{q}_3 + \frac{1}{4}\mathbf{k}$ gives*
$$\sum_{r=1}^4 \vert\boldsymbol{\ell} - \mathbf{a}_r\vert^2 = 4\vert\mathbf{u}\vert^2 + \vert\mathbf{q}_1\vert^2 + \vert\mathbf{q}_3\vert^2 + \frac{3}{4}\vert\mathbf{k}\vert^2 - \mathbf{k}\cdot\mathbf{q}_1 + \mathbf{k}\cdot\mathbf{q}_3.$$
*Because $\mathbf{q}_1\cdot\mathbf{q}_3$ cancels identically, any Gaussian spectrum $P_\chi(p) \propto e^{-\gamma p^2}$ is strictly invariant under $\phi_3 \to \phi_3 + \pi/2$, whereas the spin-2 projection $[(q_{1x}^2 - q_{1y}^2)(q_{3x}^2 - q_{3y}^2) + 4 q_{1x}q_{1y}q_{3x}q_{3y}]/k^4$ flips sign. Therefore, the non-planar box SIGW contribution vanishes identically for every Minkowski Gaussian burst.*

Using the **exact non-planar Wick weight $2/N_\chi$** (prefactor $2/6$, **not** $4/6$) and the **exact normalized spin-2 factor** above (removing the extra factor of $0.5$ present in earlier drafts), centroid-aligned antithetic paired-rotation Monte Carlo yields (`verify_pc15574.py` Part 5b):
- $x = 3.60$ Minkowski Gaussian (`200k` pairs): **$+1.75\times 10^{-17} \pm 1.08\times 10^{-17}$** (machine zero).
- $x = 3.60$ de Sitter exponential tail (`400k` pairs): **$+8.561\times 10^{-4} \pm 5.74\times 10^{-5}$ ($+14.91\sigma$, $c_{\mathrm{box}}^{\mathrm{np}} = +0.0525/N_\chi$)**.
- $x = 4.80$ de Sitter exponential tail (`200k` pairs): **$+4.114\times 10^{-5} \pm 3.61\times 10^{-6}$ ($+11.39\sigma$, $c_{\mathrm{box}}^{\mathrm{np}} = +0.1024/N_\chi$)**.

![Figure 1: Exact de Sitter exponential UV tail, 3D-convolved curvature power shape, and resonance-split connected 1-loop box ratios](assets/fig1_pc15574_desitter_and_box_trispectrum.png)

---

## 3. Exact $\frac{16}{81}$ Nonlinear Compaction PBH Bounds, PTA No-Go & LISA 4-yr SNR

In radiation domination, the nonlinear compaction function is $\mathcal{C}(r_m) = \mathcal{C}_l(r_m) - \frac{3}{8}\mathcal{C}_l(r_m)^2$, with linear compaction variance $\sigma_{\mathcal{C}_l}^2 = \alpha_{\mathcal{C}}\,\mathcal{P}_{\mathcal{R},\mathrm{pk}}$ where
$$\alpha_{\mathcal{C}} = \max_{r_m}\int\frac{dx}{x}\,\frac{16}{81}(x r_m)^4 W_{\mathrm{TH}}(x r_m)^2 W_{\mathrm{TH}}(x r_m/\sqrt{3})^2 S_{\mathcal{R}}(x) = \mathbf{0.81849} \quad (\text{at } r_m k_\star = 1.4834).$$
Using the exact Type-I threshold $\mathcal{C}_{l,c} = \frac{4}{3}(1 - \sqrt{1 - \frac{3}{2}\mathcal{C}_c})$ ($\mathcal{C}_c = 0.50$), the centered $\chi^2_{N_\chi}$ Gamma survival function $\beta(N_\chi) = Q\bigl(\frac{N_\chi}{2}, \frac{N_\chi + \sqrt{2N_\chi}\mathcal{C}_{l,c}/\sigma_{\mathcal{C}_l}}{2}\bigr)$, and the Robson, Cornish & Liu (2019, `arXiv:1803.01944`) sky-averaged LISA noise curve ($T_{\mathrm{eff}} = 3\,\mathrm{yr}$), `verify_pc15574.py` Part 6 yields (LISA benchmark: $f_\star = 3.0\,\mathrm{mHz}$, $k_{\mathcal{R}} = 3.152\times 10^{12}\,\mathrm{Mpc}^{-1}$, $M_H = 1.167\times 10^{-12}\,M_\odot$, $\beta_{\max} = 7.096\times 10^{-15}$; PTA benchmark: $k_{\mathcal{R}} = 5.0\times 10^6\,\mathrm{Mpc}^{-1}$, $M_H = 0.580\,M_\odot$, $\beta_{\max} = 3.579\times 10^{-9}$):

| $N_\chi$ | PTA $\mathcal{P}_{\mathcal{R}}(1)$ | PTA $\Omega_{\mathrm{GW},0} h^2(1)$ | PTA $\Omega_{\mathrm{GW},0} h^2(10^{-3})$ | LISA $\mathcal{P}_{\mathcal{R}}(1)$ | LISA $\Omega_{\mathrm{GW},0} h^2$ | SNR (incl. WD) | SNR (no WD) | Type-II Frac. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1** | $9.483\times 10^{-4}$ | $1.096\times 10^{-11}$ | $2.861\times 10^{-12}$ | $3.060\times 10^{-4}$ | **$7.316\times 10^{-13}$** | **21.8** | 23.5 | $8.30\times 10^{-14}$ |
| **2** | $1.595\times 10^{-3}$ | $3.007\times 10^{-11}$ | $8.425\times 10^{-12}$ | $5.445\times 10^{-4}$ | **$2.246\times 10^{-12}$** | **61.9** | 65.8 | $1.93\times 10^{-14}$ |
| **4** | $2.557\times 10^{-3}$ | $7.599\times 10^{-11}$ | $2.301\times 10^{-11}$ | $9.288\times 10^{-4}$ | **$6.434\times 10^{-12}$** | **170.3** | 179.5 | $2.71\times 10^{-15}$ |
| **8** | $3.856\times 10^{-3}$ | $1.714\times 10^{-10}$ | $5.635\times 10^{-11}$ | $1.498\times 10^{-3}$ | **$1.661\times 10^{-11}$** | **430.6** | 451.7 | $1.94\times 10^{-16}$ |
| 16 | $5.437\times 10^{-3}$ | $3.395\times 10^{-10}$ | $1.211\times 10^{-10}$ | $2.261\times 10^{-3}$ | $3.769\times 10^{-11}$ | 966.9 | 1011.9 | $6.28\times 10^{-18}$ |
| 64 | $8.895\times 10^{-3}$ | $9.059\times 10^{-10}$ | $3.720\times 10^{-10}$ | $4.172\times 10^{-3}$ | $1.279\times 10^{-10}$ | 3256.5 | 3402.0 | $6.20\times 10^{-22}$ |
| Gauss | $1.621\times 10^{-2}$ | $3.007\times 10^{-9}$ | $1.528\times 10^{-9}$ | $9.171\times 10^{-3}$ | $6.175\times 10^{-10}$ | 15677.7 | 16368.6 | $1.36\times 10^{-39}$ |

### 3.1 Compaction Threshold Robustness ($\mathcal{C}_c \in [0.40, 0.59]$)

| $N_\chi$ | $\mathcal{C}_c = 0.40$: LISA $\Omega_{\mathrm{GW},0} h^2$ (SNR) | $\mathcal{C}_c = 0.50$: LISA $\Omega_{\mathrm{GW},0} h^2$ (SNR) | $\mathcal{C}_c = 0.59$: LISA $\Omega_{\mathrm{GW},0} h^2$ (SNR) |
|---:|---:|---:|---:|
| 1 | $2.14\times 10^{-13}$ (6.4) | $7.32\times 10^{-13}$ (21.8) | $2.23\times 10^{-12}$ (66.5) |
| 2 | $6.56\times 10^{-13}$ (18.1) | $2.25\times 10^{-12}$ (61.9) | $6.86\times 10^{-12}$ (189.0) |
| 4 | $1.88\times 10^{-12}$ (49.7) | $6.43\times 10^{-12}$ (170.3) | $1.96\times 10^{-11}$ (519.9) |
| 8 | $4.85\times 10^{-12}$ (125.7) | $1.66\times 10^{-11}$ (430.6) | $5.07\times 10^{-11}$ (1314.3) |
| Gauss | $1.80\times 10^{-10}$ (4577.6) | $6.18\times 10^{-10}$ (15677.7) | $1.88\times 10^{-9}$ (47852.1) |

![Figure 2: Exact 16/81 compaction PBH bounds and multi-band SIGW comparison between bare turnaround and tachyonic O(N_chi) spectra](assets/fig2_pc15574_pbh_and_multiband_sigw.png)

---

## 4. Reproducibility and Verification

Every table and claim in this report is reproduced verbatim by `verify_pc15574.py` (`check_output.txt`: **12/12 PASS, 22.14 s, `EXIT=0`**), and both figures are reproduced by `generate_figures_pc15574.py`.

---

## References

1. K. D. Lozanov, X. Pritchard, and M. Sasaki, *Bumpy inflation from explosive particle production*, arXiv:2608.26920v2 (2026).
2. N. Barnaby, Z. Huang, L. Kofman, and D. Pogosyan, *Cosmological Fluctuations from Infra-Red Cascading During Inflation*, Phys. Rev. D **80**, 043501 (2009), arXiv:0902.0615, doi:10.1103/PhysRevD.80.043501.
3. G. Domènech, *Scalar induced gravitational waves review*, Universe **7**, 398 (2021), arXiv:2109.01398, doi:10.3390/universe7110398.
4. P. Adshead, K. D. Lozanov, and Z. J. Weiner, *Non-Gaussianity and the induced gravitational wave background*, JCAP **10** (2021) 080, arXiv:2105.01659, doi:10.1088/1475-7516/2021/10/080.
5. S. Garcia-Saenz, L. Pinol, S. Renaux-Petel, and D. Werth, *No-go Theorem for Scalar-Trispectrum-Induced Gravitational Waves*, JCAP **03** (2023) 057, arXiv:2207.14267, doi:10.1088/1475-7516/2023/03/057.
6. I. Musco, V. De Luca, G. Franciolini, and A. Riotto, *The Threshold for Primordial Black Hole Formation: a Simple Analytic Prescription*, Phys. Rev. D **103**, 063538 (2021), arXiv:2011.03014, doi:10.1103/PhysRevD.103.063538.
7. G. Ferrante, G. Franciolini, A. J. Iovino, and A. Urbano, *Primordial non-gaussianity up to all orders: theoretical aspects and implications for primordial black hole models*, Phys. Rev. D **107**, 043520 (2023), arXiv:2211.01728, doi:10.1103/PhysRevD.107.043520.
8. A. Escrivà and C.-M. Yoo, *Primordial Black Hole formation from overlapping cosmological fluctuations*, JCAP **04** (2024) 048, arXiv:2310.16482, doi:10.1088/1475-7516/2024/04/048.
9. G. Franciolini, A. J. Iovino, V. Vaskonen, and H. Veermäe, *The recent gravitational wave observation by pulsar timing arrays and primordial black holes: the importance of non-Gaussianities*, Phys. Rev. Lett. **131**, 201401 (2023), arXiv:2306.17149, doi:10.1103/PhysRevLett.131.201401.
10. A. Afzal et al. [NANOGrav Collaboration], *The NANOGrav 15-year Data Set: Search for Signals from New Physics*, Astrophys. J. Lett. **951**, L11 (2023), arXiv:2306.16219, doi:10.3847/2041-8213/acdc91.
11. T. Robson, N. J. Cornish, and C. Liu, *The construction and use of LISA sensitivity curves*, Class. Quant. Grav. **36**, 105011 (2019), arXiv:1803.01944, doi:10.1088/1361-6382/ab1101.
12. T. L. Smith and R. Caldwell, *LISA for Cosmologists: Calculating the Signal-to-Noise Ratio for Stochastic and Deterministic Sources*, Phys. Rev. D **100**, 104055 (2019), arXiv:1908.00546, doi:10.1103/PhysRevD.100.104055.
13. J. E. Gammal et al. [LISA Cosmology Working Group], *Reconstructing Primordial Curvature Perturbations via Scalar-Induced Gravitational Waves with LISA*, arXiv:2501.11320 (2025).
