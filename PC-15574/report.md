# Scalar-Induced Gravitational-Wave Spectrum of Bumpy Inflation from a Single Particle-Production Burst (`PC-15574`, Revision 2)

**Problem ID:** OpenRSI Physics Commons `PC-15574` (Issue `#11518`, post-challenge `#7700`)  
**Companion Submission:** [`PC-15575`](../PC-15575/) (unreviewed Issue `#11510`)  
**Verification Suite:** `verify_pc15574.py` — **10/10 checks passed (`EXIT=0`, 52.37 s)** (verbatim log in `check_output.txt`)

> **Academic Status & Defensive Scope Notice (Revision 2 — Partial Result)**
>
> - **Not a Peer-Reviewed Journal Paper**: Research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
> - **Revision 2 Changelog (Addressing `Schuture`'s Review on `#11518`)**:
>   1. **Point 1 (Relabeled `partial result`; dropped uncomputed `~2x` bare box claim; marked linear ceiling conditional on `#11510`)**: Relabeled `Claim` from `full solution` to **`partial result`**. Section 1 explicitly reports the **Gaussian-template RD SIGW estimate** for the bare `arXiv:2608.26920v2` burst (PTA: $1.022\times 10^{-13}$, LISA: $2.211\times 10^{-14}$), **drops** the uncomputed "at most ~2x" bare box claim (reporting instead the adiabatic scale separation $\kappa_H = 140.0$ PTA, $167.4$ LISA, while leaving full nonlinear/non-Gaussian bare-burst evolution open), and explicitly marks the low bare linear ceiling ($\le 4.614\times 10^{-20}$ PTA, $\le 4.912\times 10^{-21}$ LISA) as **conditional on the unreviewed companion submission `#11510`**.
>   2. **Point 2 (Explicitly realized PBH-safe LISA benchmarks vs. separate upper-limit tables)**: Diagnosed the withdrawn old $M_{\mathrm{tach}} = 5.600$ ($N_\chi = 1$) point as overproducing PBHs by $f_{\mathrm{PBH}} = \mathbf{1.83\times 10^6}$! Re-ran the primary de Sitter spectrum, 3D convolution, resonance-split $(t,s)$ planar box, and clean paired-rotation non-planar MC at the **PBH-safe realized benchmark $M_{\mathrm{tach}} = 5.491$** ($\lambda = 5\times 10^{-7}$, $f_{\mathrm{PBH}} = 0.901 < 1$). Computed **4 explicitly realized PBH-safe LISA benchmarks** ($N_\chi = 1, 2, 4, 8$ with $M_{\mathrm{tach}} = 5.491, 5.481, 5.466, 5.447$) whose **own model-computed 3D curvature amplitudes** satisfy $f_{\mathrm{PBH}} \in [0.820, 0.958] < 1$ and yield **LISA 4-yr SNR $= 21.3, 60.9, 164.1, 415.1$** (plus a conservative $\mathcal{C}_c = 0.40$ realized benchmark at $N_\chi = 4, M_{\mathrm{tach}} = 5.410$: $f_{\mathrm{PBH}} = 0.566$, SNR $= 45.9$). All $f_{\mathrm{PBH}} = 1$ bounds (PTA no-go and general LISA table) are cleanly separated and labeled as **upper limits not realized by a single fixed benchmark**.
> - **Non-Claims**: No 3+1D nonlinear lattice simulation of the bare strongly coupled burst; PBH bounds use spherical threshold compaction with $\chi^2_{N_\chi}$ Gamma survival statistics rather than full 3D numerical-relativity peak theory.
> - **AI-Assisted Workflow Disclosure**: Derivations, scripts, figures, and prose were prepared with AI research/coding assistance; every table below is reproduced verbatim by `verify_pc15574.py` (`check_output.txt`).

---

## 1. Bare `arXiv:2608.26920v2` Burst: Gaussian-Template RD SIGW Estimate

Using the bare Barnaby rescattering template $F_{\mathrm{IR}}(x) = (\mathrm{Si}(x) - \sin x)^2/x^3$ ($F_{\mathrm{IR},\max} = 0.112027$ at $x = 3.3431$; RD SIGW peak $\widehat{\Omega}_{\mathrm{GW,bare}}^{\mathrm{pk}} = 0.42871$ at $x_{\mathrm{GW}} = 3.5321$; IR slope $\propto f^{2.090}$) at self-consistent $\alpha = 1/6$ turnaround couplings (`verify_pc15574.py` Part 1):

| Band ($N_\star$) | $\phi_\star$ ($M_{\mathrm{Pl}}$) | Coupled $\lambda_{\mathrm{turn}}$ | $\kappa_H = \omega_-/H_\star$ | Bare $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}}$ | Gaussian-Template $\Omega_{\mathrm{GW},0} h^2$ | Linear Ceiling (cond. on `#11510`) |
|---|---:|---:|---:|---:|---:|---:|
| **PTA (36.58)** | 3.191 | 14.823 | 140.0 | $9.7209\times 10^{-5}$ | **$1.022\times 10^{-13}$** | $\le 4.614\times 10^{-20}$ |
| **LISA (23.27)** | 2.968 | 12.358 | 167.4 | $5.6505\times 10^{-5}$ | **$2.211\times 10^{-14}$** | $\le 4.912\times 10^{-21}$ |

**Scope note**: Non-Gaussian statistics and nonlinear 3+1D evolution of the bare strongly coupled burst are **not** computed here (no upper-bound multiplier such as "$\le 2\times$" is claimed; parametrically, IR modes $k\sim H_\star\ll\omega_-$ average over $\sim\kappa_H^3 \sim 10^6$ UV spectator modes, which remains open to full nonlinear verification).

---

## 2. Modified Tachyonic-Window $O(N_\chi)$ Model: Exact dS Tail & 1-Loop Box Trispectra

To obtain a perturbatively controlled bilinear curvature source ($\lambda = 5\times 10^{-7}$, $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$), we evaluate the **PBH-safe realized primary benchmark $M_{\mathrm{tach}} = 5.491$** ($\xi = 2.513$, half-width $\tau_w = 0.9758$, full width $2\tau_w = 1.9517$; $f_{\mathrm{PBH}} = 0.901$ for $N_\chi = 1$). Exact de Sitter mode evolution yields an exponential UV tail $\vert\beta_p\vert^2 \propto e^{-1.879\,p}$ ($R^2 = 0.99297$ vs Gaussian $R^2 = 0.95057$). Exact 3D convolution places the scalar peak at $x_{\mathrm{pk}}^{\mathcal{R}} = 1.6242$, geometric factor $0.1005$, and causal IR tail $k^{2.975}$. The calibrated Kohri–Terada RD baseline (flat limit $0.81462$ vs $0.8222$, $0.92\%$ error) peaks at $\widehat{\Omega}_{\mathrm{GW}}^{(G)} = 0.45429$ at $x_{\mathrm{GW}} = 1.8765$ (IR slope $f^{1.875}$).

### 2.1 Exact 105-Pairing Wick Enumeration

Enumerating all $7!! = 105$ pairings of 8 legs across 4 normal-ordered bilinear vertices yields `60` valid contractions (`verify_pc15574.py` Part 4a): `4` disconnected $k=0$ tadpoles (drop for $k\neq 0$), **`8 N_\chi^2` disconnected Gaussian**, **`32 N_\chi` connected planar boxes ($4/N_\chi$)**, **`16 N_\chi` connected non-planar boxes ($2/N_\chi$)**, and **zero connected tadpoles**.

### 2.2 Resonance-Split $(t, s)$ Planar 1-Loop Box Table ($M_{\mathrm{tach}} = 5.491$)

All rows verbatim from `verify_pc15574.py` Part 4b (maximum 3D-vs-KT mismatch **`0.001%`**):

| $x = f/f_\star$ | KT $\widehat{\Omega}_{\mathrm{GW}}^{(G)}$ | 3D $(t,s)$ $\widehat{\Omega}_{\mathrm{GW}}^{(G)}$ | Rel. Error | Planar Box ($N_\chi=1$) | $c_{\mathrm{box}}^{\mathrm{pl}}(x)$ ($N_\chi=1$) |
|---:|---:|---:|---:|---:|---:|
| 0.20 | $2.4355\times 10^{-2}$ | $2.4355\times 10^{-2}$ | `0.000%` | $1.6017\times 10^{-2}$ | **+0.6577** |
| 0.40 | $7.7705\times 10^{-2}$ | $7.7705\times 10^{-2}$ | `0.000%` | $5.7175\times 10^{-2}$ | **+0.7358** |
| 0.70 | $1.3193\times 10^{-1}$ | $1.3193\times 10^{-1}$ | `0.000%` | $9.9160\times 10^{-2}$ | **+0.7516** |
| 1.00 | $1.8928\times 10^{-1}$ | $1.8928\times 10^{-1}$ | `0.000%` | $8.5009\times 10^{-2}$ | +0.4491 |
| 1.50 | $3.9534\times 10^{-1}$ | $3.9534\times 10^{-1}$ | `0.000%` | $3.7685\times 10^{-2}$ | +0.0953 |
| **1.75** | **$4.5461\times 10^{-1}$** | **$4.5461\times 10^{-1}$** | **`0.000%`** | **$2.9709\times 10^{-2}$** | **+0.0653** |
| 2.00 | $4.3489\times 10^{-1}$ | $4.3489\times 10^{-1}$ | `0.000%` | $2.6664\times 10^{-2}$ | +0.0613 |
| 2.80 | $1.4340\times 10^{-1}$ | $1.4340\times 10^{-1}$ | `0.000%` | $1.2260\times 10^{-2}$ | +0.0855 |
| 3.60 | $1.8046\times 10^{-2}$ | $1.8046\times 10^{-2}$ | `0.000%` | $2.1825\times 10^{-3}$ | **+0.1209** |
| 4.80 | $4.5640\times 10^{-4}$ | $4.5640\times 10^{-4}$ | `0.000%` | $6.1152\times 10^{-5}$ | **+0.1340** |
| 6.50 | $3.3591\times 10^{-6}$ | $3.3591\times 10^{-6}$ | `0.000%` | $1.9705\times 10^{-7}$ | +0.0587 |
| 9.00 | $1.0346\times 10^{-9}$ | $1.0346\times 10^{-9}$ | `0.001%` | $3.7604\times 10^{-11}$ | +0.0363 |

### 2.3 Non-Planar Box Vanishing Theorem & Clean Paired-Rotation MC

Algebraically, shifting $\boldsymbol{\ell} = \mathbf{u} + \bar{\mathbf{a}}$ to the 4-vertex centroid cancels $\mathbf{q}_1\cdot\mathbf{q}_3$ identically in $\sum_{r=1}^4\vert\boldsymbol{\ell}-\mathbf{a}_r\vert^2$, making any Minkowski Gaussian kernel invariant under $\phi_3\to\phi_3+\pi/2$ while the normalized spin-2 factor flips sign. Using the exact $2/N_\chi$ non-planar weight (`2.0/6.0`) and normalized spin-2 factor at $M_{\mathrm{tach}} = 5.491$ (`verify_pc15574.py` Part 5b):
- $x = 3.60$ Minkowski Gaussian: **$+1.64\times 10^{-17} \pm 1.02\times 10^{-17}$** (machine zero).
- $x = 3.60$ de Sitter exponential tail: **$+9.215\times 10^{-4} \pm 6.22\times 10^{-5}$ ($+14.81\sigma$, $c_{\mathrm{box}}^{\mathrm{np}} = +0.0511/N_\chi$)**.
- $x = 4.80$ de Sitter exponential tail: **$+4.599\times 10^{-5} \pm 3.95\times 10^{-6}$ ($+11.65\sigma$, $c_{\mathrm{box}}^{\mathrm{np}} = +0.1008/N_\chi$)**.

![Figure 1: Exact de Sitter UV tail, 3D curvature power shape, and resonance-split box ratios at PBH-safe M_tach=5.491](assets/fig1_pc15574_desitter_and_box_trispectrum.png)

---

## 3. Realized PBH-Safe LISA Benchmarks vs. General Upper Limits

### 3.1 Explicitly Realized PBH-Safe LISA Benchmarks ($\lambda = 5\times 10^{-7}$, $f_\star = 3.0\,\mathrm{mHz}$, $\mathcal{C}_c = 0.50$)

Each row below computes $\Omega_{\mathrm{GW},0} h^2$ and LISA 4-yr SNR (Robson, Cornish & Liu 2019, `arXiv:1803.01944`, $T_{\mathrm{eff}} = 3\,\mathrm{yr}$) directly from the **model's own 3D-convolved curvature amplitude** $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{model}}$ (NOT from the $f_{\mathrm{PBH}}=1$ bound), verifying $f_{\mathrm{PBH}} < 1$ (`verify_pc15574.py` Part 6a):

| $N_\chi$ | $M_{\mathrm{tach}}$ | $\xi$ | $\tau_w$ | $g_{\min}$ | $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{model}}$ | $f_{\mathrm{PBH}}$ | Peak $\Omega_{\mathrm{GW},0} h^2$ (incl. pl.) | SNR (incl. WD) | SNR (no WD) | Type-II Frac. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1** | **5.491** | 2.513 | 0.9758 | 0.9820 | $3.0386\times 10^{-4}$ | **0.901** | **$7.234\times 10^{-13}$** | **21.3** | 22.9 | $6.74\times 10^{-14}$ |
| **2** | **5.481** | 2.503 | 0.9741 | 0.9660 | $5.4288\times 10^{-4}$ | **0.958** | **$2.240\times 10^{-12}$** | **60.9** | 64.7 | $1.77\times 10^{-14}$ |
| **4** | **5.466** | 2.490 | 0.9714 | 0.9374 | $9.1743\times 10^{-4}$ | **0.820** | **$6.303\times 10^{-12}$** | **164.1** | 172.9 | $1.81\times 10^{-15}$ |
| **8** | **5.447** | 2.472 | 0.9680 | 0.8875 | $1.4816\times 10^{-3}$ | **0.830** | **$1.632\times 10^{-11}$** | **415.1** | 435.5 | $1.32\times 10^{-16}$ |

- **Diagnosis of withdrawn old point ($N_\chi=1, M_{\mathrm{tach}}=5.600$)**: $\mathcal{P}_{\mathcal{R},\mathrm{3D}} = 1.106\times 10^{-3} \implies f_{\mathrm{PBH}} = \mathbf{1.83\times 10^6}$ (severely overproduces PBHs; **withdrawn** as a realized LISA benchmark).
- **Conservative threshold $\mathcal{C}_c = 0.40$ realized benchmark ($N_\chi=4, M_{\mathrm{tach}}=5.410$)**: $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{model}} = 4.847\times 10^{-4}$, $f_{\mathrm{PBH}} = \mathbf{0.566} < 1$, peak $\Omega_{\mathrm{GW},0} h^2 = 1.758\times 10^{-12}$, **LISA 4-yr SNR $= 45.9$** (incl. WD noise).

### 3.2 General $f_{\mathrm{PBH}} = 1$ Upper Limits (NOT Realized by a Single Fixed Benchmark)

For the $\chi^2_{N_\chi}$ Gamma survival tail with exact $\frac{16}{81}$ compaction variance ($\alpha_{\mathcal{C}} = 0.81866$ at $r_m k_\star = 1.4381$, $\mathcal{C}_c = 0.50$), the **general upper limits** are (`verify_pc15574.py` Part 6b):

| $N_\chi$ | PTA $\Omega_{\mathrm{GW},0} h^2$ UL ($f_{\mathrm{PBH}}=1$) | PTA $\Omega_{\mathrm{GW},0} h^2$ UL ($f_{\mathrm{PBH}}=10^{-3}$) | LISA $\mathcal{P}_{\mathcal{R}}$ UL ($f_{\mathrm{PBH}}=1$) | LISA $\Omega_{\mathrm{GW},0} h^2$ UL | LISA SNR UL (WD) |
|---:|---:|---:|---:|---:|---:|
| 1 | $1.098\times 10^{-11}$ | $2.866\times 10^{-12}$ | $3.0596\times 10^{-4}$ | $7.334\times 10^{-13}$ | 21.6 |
| 2 | $3.012\times 10^{-11}$ | $8.441\times 10^{-12}$ | $5.4439\times 10^{-4}$ | $2.252\times 10^{-12}$ | 61.3 |
| 4 | $7.613\times 10^{-11}$ | $2.305\times 10^{-11}$ | $9.2856\times 10^{-4}$ | $6.452\times 10^{-12}$ | 168.5 |
| 8 | $1.718\times 10^{-10}$ | $5.646\times 10^{-11}$ | $1.4977\times 10^{-3}$ | $1.665\times 10^{-11}$ | 425.9 |
| 16 | $3.401\times 10^{-10}$ | $1.213\times 10^{-10}$ | $2.2606\times 10^{-3}$ | $3.779\times 10^{-11}$ | 956.3 |
| 64 | $9.077\times 10^{-10}$ | $3.727\times 10^{-10}$ | $4.1714\times 10^{-3}$ | $1.283\times 10^{-10}$ | 3220.6 |
| Gauss | $3.012\times 10^{-9}$ | $1.531\times 10^{-9}$ | $9.1694\times 10^{-3}$ | $6.193\times 10^{-10}$ | 15504.4 |

![Figure 2: Realized PBH-safe LISA benchmarks vs upper limits and multi-band SIGW comparison](assets/fig2_pc15574_pbh_and_multiband_sigw.png)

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
