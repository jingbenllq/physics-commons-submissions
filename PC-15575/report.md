# Quantum Control of the Large-Coupling Curvature Enhancement in Bumpy Inflation (`PC-15575`, Revision 2)

**Problem ID:** OpenRSI Physics Commons `PC-15575` (Issue `#11510`, post-challenge `#7701`)  
**Target Reference:** K. D. Lozanov, X. Pritchard, and M. Sasaki, *Bumpy inflation from explosive particle production*, arXiv:2608.26920v2 (2026)  
**Verification Suite:** `verify_pc15575.py` — **11/11 checks passed (`EXIT=0`, 42.53 s)** (verbatim log in `check_output.txt`)

> **Academic Status & Defensive Scope Notice (Revision 2 — Partial Result)**
>
> - **Not a Peer-Reviewed Journal Paper**: This note is prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
> - **Revision 2 Changelog (Addressing `Schuture`'s Review on `#11510`)**:
>   1. **Point 1 (Printed `arXiv:2608.26920v2` potential & Eq. (S9))**: Added exact overflow-free `loggamma` evaluation of Eq. (S9) giving $I_{\mathrm{rad}}(0.005) = 83.638$ ($g^{3/2}\cdot 4\pi I_{\mathrm{rad}}(0.005) = 0.3716$) and integrated the printed $V_{\mathrm{int}}(\phi)$ ODE including differentiating through $\langle\chi^2\rangle(\phi)$. Confirmed $g_{\min}(612) = 0.9479$, $g_{\min}(990.2) = 0.9030$, and $\lambda_{\mathrm{printed}}(g=0.005) = 3822.8$ (matching the closed-form energy-barrier formula $3806.1$ to $0.4\%$). Explicitly narrowed the claim: this factor explains `#7701`'s $\lambda \approx 2508\text{--}4366$ and does **not** explain the paper's printed $\lambda = 612$.
>   2. **Point 2 (Multi-spectator $N_\chi$ scaling, CW renormalization dependence, and `partial result` claim)**: Narrowed the claim from `full solution` to **`partial result`**; scoped large-coupling ($\lambda \sim 14$) turnaround strictly to $N_\chi = \mathcal{O}(1)$ spectators, adding exact $N_\chi \in \{1, 4, 10, 30, 100\}$ scaling ($\lambda_{\mathrm{crit}} \propto N_\chi^{-4/5} = 0.3648$ at $N_\chi = 100$); explicitly computed the CMB Coleman–Weinberg crossover coupling $\lambda_{\mathrm{CW}} = 6.05\times 10^{-5}$ (at $[\ln(m_\chi^2/\mu^2)-1]=1$), acknowledging that CW scales as $\lambda^2$ and depends on the renormalization choice so it does **not** separate large from small $\lambda$.
>   3. **Point 3 (Controlled coupled real-time Hartree vs. open strong-coupling regime)**: Replaced the uncontrolled $\lambda \ge 30$ Hartree numbers with a **coupled real-time Hartree + inflaton 60-mode ODE strictly inside the controlled regime** ($\lambda \le 15.5$, $\Lambda_{\mathrm{LP}}/\mu_0 \ge 2.95$, $\Gamma_{\mathrm{2PI}}/H_\star \le 0.24$), computing exact Hartree-shifted $g_{\min}$, turnaround $\lambda_{\mathrm{turn}}^H = 15.268$ ($+0.703$ shift), causal linear peaks, and 1-loop rescattering amplitude. Explicitly explained why causal real-time screening ($n_H/n_0 = 0.9481$ at $\lambda = 14.565$) is milder than the static $q=0$ equilibrium upper bound ($e^{-\pi y} = 0.8613$), and explicitly marked **$\lambda \ge 30$ as open / outside EFT and Hartree control**.
> - **Non-Claims**: No 3+1D nonlinear lattice or full non-perturbative 2PI simulation for $\lambda \gtrsim 30$; the spatially flat gauge linear perturbation ODE omits $\delta\mathbf{v}_\chi$, $\delta N$, $\partial_i B$, and finite-duration burst terms; the tachyonic window (Section 4) is a modified completion, aligned with `PC-15574`'s PBH-safe realized benchmarks ($M_{\mathrm{tach}} = 5.447\text{--}5.491$).
> - **AI-Assisted Workflow Disclosure**: Derivations, scripts, figures, and prose were prepared with AI research/coding assistance; every number below is reproduced verbatim by `verify_pc15575.py` (`check_output.txt`).

---

## 1. Exact Continuous Backreaction, Multi-Spectator Scaling & Printed `arXiv:2608.26920v2` Potential

In reduced Planck units ($M_{\mathrm{Pl}} = 1$) on the $\alpha$-attractor T-model $V(\phi) = \frac{1}{2}m^2 M^2\tanh^2(\phi/M)$ ($M = \sqrt{6\alpha}$, $A_s = 2.2\times 10^{-9}$ at $N_{\mathrm{CMB}} = 55$), the bare interaction is $\mathcal{L}_{\mathrm{int}} = -\frac{1}{2}\lambda(\phi-\phi_\star)^2\sum_{a=1}^{N_\chi}\chi_a^2$. With $\Delta_{\mathcal{R},\mathrm{SR}} \equiv H_\star^2/(2\pi\vert\dot{\bar{\phi}}_0\vert)$, the continuous post-burst velocity ratio obeys
$$\frac{du}{d\tau} + 3(u - 1) = -3B\,e^{-3\tau} \implies g(\tau) = 1 - 3B\,\tau\,e^{-3\tau}, \qquad B \equiv \frac{N_\chi\,\lambda^{5/4}}{3(2\pi)^{7/2}\,\Delta_{\mathcal{R},\mathrm{SR}}^{1/2}},$$
with minimum $g_{\min}(\lambda) = 1 - B/e$ at $\Delta N_{\min} = \frac{1}{3}$ and turnaround threshold $\lambda_{\mathrm{crit}}(N_\chi) = [3(2\pi)^{7/2}e/N_\chi]^{4/5}\,\Delta_{\mathcal{R},\mathrm{SR}}^{2/5} \propto N_\chi^{-4/5}$.

### 1.1 Exact `arXiv:2608.26920v2` Eq. (S9) and Printed $V_{\mathrm{int}}(\phi)$ ODE

Evaluating Eq. (S9) via overflow-free `scipy.special.loggamma` gives $I_{\mathrm{rad}}(g) \equiv \int_0^\infty \kappa_+^2\vert\beta^+(\kappa_+)\vert^2\,d\kappa_+$ (`verify_pc15575.py` Part 1c):

| $g$ | $I_{\mathrm{rad}}(g)$ | $4\pi\,I_{\mathrm{rad}}(g)$ | $g^{3/2}\cdot 4\pi\,I_{\mathrm{rad}}(g)$ |
|---:|---:|---:|---:|
| 0.1000 | 0.8552 | 10.747 | 0.339838 |
| 0.0500 | 2.5845 | 32.478 | 0.363112 |
| 0.0100 | 29.5849 | 371.775 | 0.371775 |
| **0.0050** | **83.6380** | **1051.026** | **0.371594** |
| 0.0010 | 928.5302 | 11668.254 | 0.368983 |

Integrating the printed effective potential $V_{\mathrm{int}}(x)/\vert\dot{\bar{\phi}}_0\vert^2 = C_{\mathrm{bump}}\,x\,e^{-3x/g}$ with $C_{\mathrm{bump}} = \frac{3}{4}B_{\mathrm{true}}(\lambda)\,[g^{3/2}\cdot 4\pi I_{\mathrm{rad}}(g)]$ and **differentiating through $\langle\chi^2\rangle(\phi)$** gives the background equation
$$x'(\tau) = u(\tau), \qquad u'(\tau) + 3(u - 1) = -C_{\mathrm{bump}}\left(1 - \frac{3x}{g}\right)e^{-3x/g} \qquad (x > 0).$$
At $g = 0.005$, $\Delta_{\mathcal{R},\mathrm{SR}} = 3.0\times 10^{-5}$:
- $g_{\min}(\lambda = 612) = \mathbf{0.9479}$, $g_{\min}(\lambda = 990.2) = \mathbf{0.9030}$.
- Reaching $g_{\min} = 0.005$ requires **$\lambda_{\mathrm{printed}} = 3822.8$** ($3.861\times$ above $g^{-4/5}\lambda_{\mathrm{crit}} = 990.2$).
- **Closed-form energy-barrier derivation**: Neglecting Hubble friction over the compressed barrier width $\Delta x = g/3$, energy conservation $\frac{1}{2} \approx V_{\mathrm{int}}(g/3)/\vert\dot{\bar{\phi}}_0\vert^2 = C_{\mathrm{bump}}\frac{g}{3e}$ yields
  $$\lambda_{\mathrm{printed}}^{\mathrm{ana}}(g) = \left(\frac{2}{g^{3/2}\cdot 4\pi I_{\mathrm{rad}}(g)}\right)^{4/5} g^{-4/5}\,\lambda_{\mathrm{crit}} = 3.844\times 990.2 = \mathbf{3806.1}$$
  (matching the exact ODE `3822.8` to $0.4\%$). This accounts quantitatively for `#7701`'s $\lambda \approx 2508\text{--}4366$ range, and does **not** explain `arXiv:2608.26920v2`'s printed $\lambda = 612$.

### 1.2 $\alpha$-Attractor Scan ($N_\chi = 1$), CW Crossover & Multi-Spectator $N_\chi$ Scaling

All rows come verbatim from `verify_pc15575.py` Part 1a–b ($V_{\mathrm{CW}}'$ evaluated at the renormalization point $[\ln(m_\chi^2/\mu^2) - 1] = 1$):

| $\alpha$ | Band ($N_\star$) | $\phi_\star$ ($M_{\mathrm{Pl}}$) | $\Delta_{\mathcal{R},\mathrm{SR}}$ | $\lambda_{\mathrm{crit}}$ ($N_\chi=1$) | $V_{\mathrm{CW}}'(\phi_{\mathrm{CMB}})/\vert V'(\phi_{\mathrm{CMB}})\vert$ | $\lambda_{\mathrm{CW}=1}$ | $m_\chi(\phi_{\mathrm{CMB}})/H_{\mathrm{CMB}}$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| $0.001$ | PTA (36.58) | 0.445 | $3.120\times 10^{-5}$ | 14.512 | $5.774\times 10^{10}$ | $6.04\times 10^{-5}$ | $2.899\times 10^5$ |
| $1/6$ | PTA (36.58) | 3.191 | $3.127\times 10^{-5}$ | 14.523 | $5.758\times 10^{10}$ | $6.05\times 10^{-5}$ | $2.896\times 10^5$ |
| $100$ | PTA (36.58) | 11.725 | $3.134\times 10^{-5}$ | 14.536 | $4.597\times 10^{10}$ | $6.78\times 10^{-5}$ | $2.686\times 10^5$ |
| $0.001$ | LISA (23.27) | 0.427 | $1.986\times 10^{-5}$ | 12.112 | $3.772\times 10^{11}$ | $1.97\times 10^{-5}$ | $5.585\times 10^5$ |
| $1/6$ | LISA (23.27) | 2.968 | $1.997\times 10^{-5}$ | 12.138 | $3.747\times 10^{11}$ | $1.98\times 10^{-5}$ | $5.571\times 10^5$ |
| $100$ | LISA (23.27) | 9.510 | $2.009\times 10^{-5}$ | 12.168 | $2.317\times 10^{11}$ | $2.53\times 10^{-5}$ | $4.744\times 10^5$ |
| $1/6$ | Late (10.00) | 2.556 | $8.702\times 10^{-6}$ | 8.707 | $1.470\times 10^{12}$ | $7.18\times 10^{-6}$ | $9.286\times 10^5$ |
| $1/6$ | Early (50.00) | 3.346 | $4.266\times 10^{-5}$ | 16.445 | $9.459\times 10^{8}$ | $5.35\times 10^{-4}$ | $7.211\times 10^4$ |

*(Full 14-row scan including $\alpha = 0.01, 1, 10$ is archived in `check_output.txt`.)* Because $\lambda_{\mathrm{CW}=1} \sim 2\times 10^{-5}\text{--}6\times 10^{-5}$ (and scales with the renormalization point $\mu$), the CMB Coleman–Weinberg slope exceeds the tree slope far below $\lambda = 1$ and does **not** separate large from small $\lambda$.

**Multi-spectator $N_\chi$ scaling** (PTA, $\Delta_{\mathcal{R},\mathrm{SR}} = 3.127\times 10^{-5}$, exact $\frac{1}{4!}$-norm $O(N_\chi)$ RG):

| $N_\chi$ | $\lambda_{\mathrm{crit}}(N_\chi)$ | $\lambda_{\mathrm{crit}}/(16\pi^2)$ | $N_\chi\lambda_{\mathrm{crit}}/(16\pi^2)$ | $\Lambda_{\mathrm{LP}}/\mu_0$ |
|---:|---:|---:|---:|---:|
| 1 | 14.5234 | 0.0920 | 0.0920 | 3.17 |
| 4 | 4.7909 | 0.0303 | 0.1214 | 15.0 |
| 10 | 2.3018 | 0.0146 | 0.1458 | 62.8 |
| 30 | 0.9558 | 0.0061 | 0.1816 | 583 |
| 100 | **0.3648** | **0.0023** | 0.2310 | $1.62\times 10^4$ |

Thus, $\lambda_{\mathrm{crit}} \sim 14$ ($\lambda/(16\pi^2) \approx 0.09$) applies strictly to $N_\chi = \mathcal{O}(1)$; for large $N_\chi \gtrsim 30$, turnaround occurs at $\lambda_{\mathrm{crit}} < 1$ with a wide UV cutoff hierarchy ($\Lambda_{\mathrm{LP}}/\mu_0 \gtrsim 580$).

---

## 2. Continuous 70-Mode Bare ODE, Causal Saturation & Bare Rescattering

### 2.1 Coupled 70-Mode Bare ODE

Verifying the continuous coupled inflaton + 70-mode ODE (2nd-order adiabatic subtraction, exact finite-momentum tail, no step approximation, no $1/\vert\phi-\phi_\star\vert$ singularity) reproduces (`verify_pc15575.py` Part 2):

| Coupling $\lambda$ | Analytic $g_{\mathrm{ana}}=1-B/e$ | Coupled ODE $g_{\mathrm{ODE}}$ ($N_k=70$) | $\Delta N_{\min}$ (e-folds) | $I_{\mathrm{eff}}/\mathrm{LZ}$ |
|---:|---:|---:|---:|---:|
| 1.00 | 0.96399 | 0.96310 | 0.3372 | 1.0313 |
| 10.00 | 0.35968 | 0.36650 | 0.3325 | 0.9923 |
| 13.50 | 0.06822 | 0.08969 | 0.3335 | 0.9810 |
| 14.30 | $-0.00130$ | 0.02109 | 0.3358 | 0.9815 |
| 14.94 | $-0.05763$ | $-0.02931$ | 0.3356 | 0.9777 |
| 15.00 | $-0.06294$ | $-0.03408$ | 0.3353 | 0.9773 |
| 15.50 | $-0.10741$ | $-0.07599$ | 0.3360 | 0.9763 |

Exact bare turnaround ($g_{\mathrm{ODE}} = 0$): **$\lambda_{\mathrm{turn}} = 14.565$** (ref $\Delta_{\mathcal{R},\mathrm{SR}} = 3.0\times 10^{-5}$, $\Delta N_{\min} = 0.3342$, $I_{\mathrm{eff}}/\mathrm{LZ} = 0.9801$), **$\lambda_{\mathrm{turn}}^{\mathrm{PTA}} = 14.825$**, and **$\lambda_{\mathrm{turn}}^{\mathrm{LISA}} = 12.359$**.

### 2.2 Causal Non-Relativistic Drag Saturation (Spatially Flat Gauge)

At turnaround ($B = e$), the non-relativistic spectator fluid keeps $\epsilon_\chi(\tau=1/3)/\epsilon_{\mathrm{SR}} = 3 - e = 0.281718171541$ (exact) and $\min_\tau(\epsilon_H/\epsilon_{\mathrm{SR}}) = 0.18373$ (at $\tau = 0.5485$). Solving the spatially flat gauge linear drag ODE (omitting $\delta\mathbf{v}_\chi, \delta N, \partial_i B$, and finite-burst terms):

| $g_{\min}$ | $B = e(1-g_{\min})$ | Static $V_{\mathrm{eff}}$ | Fixed-$n_{\chi,\star}$ Peak | $k_{\mathrm{pk},0}$ | $+\delta n_{\chi,\star}$ Peak | $k_{\mathrm{pk},1}$ | IR ($k=0.05, +\delta n$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.500 | 1.3591 | $1.467\times 10^{1}$ | 2.5978 | 6.447 | 14.2882 | 4.594 | 1.00367 |
| 0.200 | 2.1746 | $3.779\times 10^{2}$ | 4.7313 | 6.093 | 39.9054 | 4.342 | 1.00587 |
| 0.100 | 2.4465 | $3.773\times 10^{3}$ | 5.7373 | 6.093 | 51.6876 | 4.104 | 1.00661 |
| 0.050 | 2.5824 | $3.458\times 10^{4}$ | 6.3397 | 5.759 | 58.2380 | 4.104 | 1.00697 |
| 0.010 | 2.6911 | $5.027\times 10^{6}$ | 6.8801 | 5.759 | 63.7613 | 4.104 | 1.00727 |
| 0.005 | 2.7047 | $4.121\times 10^{7}$ | 6.9494 | 5.759 | 64.4694 | 4.104 | 1.00731 |
| 0.000 | 2.7183 | singular | **7.0191** | 5.759 | **65.1814** | 4.104 | 1.00734 |

Static-$V_{\mathrm{eff}}$ scales as $3.080\,g_{\min}^{-3.102}$, whereas causal drag stays finite even at $g_{\min} = 0$. Bare 1-loop Schwinger–Keldysh rescattering ($F_{\mathrm{IR},\max} = 0.112027$ at $x_{\mathrm{pk}} = 3.3476$) gives $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 9.2338\times 10^{-5}$ (ref), $9.7234\times 10^{-5}$ (PTA), and $5.6520\times 10^{-5}$ (LISA).

![Figure 1: Bare vs Hartree coupled ODE, multi-spectator N_chi scaling, and causal saturation vs static V_eff artifact](assets/fig1_pc15575_coupling_and_saturation.png)

---

## 3. Part (b): Exact $\frac{1}{4!}$-Norm RG Cutoff & Coupled Real-Time Hartree Corrections

Using $\mathcal{L}_{\mathrm{int}} = -\frac{1}{2}\lambda(\phi-\phi_\star)^2\sum\chi_a^2 - \frac{1}{4!}\lambda_\chi(\sum\chi_a^2)^2 - \frac{1}{4!}\lambda_\phi\phi^4$, the exact 1-loop RG $\beta$-functions are
$$16\pi^2\beta_\lambda = 8\lambda^2 + \lambda\lambda_\phi + \frac{N_\chi + 2}{3}\lambda\lambda_\chi, \qquad 16\pi^2\beta_{\lambda_\chi} = 12\lambda^2 + \frac{N_\chi + 8}{3}\lambda_\chi^2, \qquad 16\pi^2\beta_{\lambda_\phi} = 12N_\chi\lambda^2 + 3\lambda_\phi^2,$$
passing the exact $O(N_\chi+1)$ symmetry check to `5.55e-17`. Together with the $\frac{1}{4!}$-norm 2PI sunset rate $\Gamma_{\mathrm{2PI}}/H_\star = [(\lambda_\chi^{\mathrm{RG}})^2/(256\pi)]\kappa_H/(2\pi)^3$, this cleanly separates the controlled regime from the open non-perturbative regime (`verify_pc15575.py` Part 5a):

| $\lambda$ | $\lambda_\chi^{\mathrm{RG}} = \frac{3\lambda^2}{4\pi^2}$ | $\Lambda_{\mathrm{LP}}/\mu_0$ | $\Gamma_{\mathrm{2PI}}/H_\star$ | Regime Classification |
|---:|---:|---:|---:|---|
| 1.000 | 0.076 | $1.935\times 10^7$ | $2.108\times 10^{-6}$ | CONTROLLED |
| 5.000 | 1.900 | 28.66 | $1.970\times 10^{-3}$ | CONTROLLED |
| 10.000 | 7.599 | 5.354 | $3.749\times 10^{-2}$ | CONTROLLED |
| 12.359 | 11.607 | 3.887 | $9.223\times 10^{-2}$ | CONTROLLED |
| 14.565 | 16.121 | 3.164 | $1.854\times 10^{-1}$ | CONTROLLED |
| 14.940 | 16.961 | 3.074 | $2.065\times 10^{-1}$ | CONTROLLED |
| 15.500 | 18.257 | 2.952 | $2.415\times 10^{-1}$ | CONTROLLED |
| 30.000 | 68.392 | 1.749 | 3.997 | **OPEN (non-perturbative)** |
| 100.000 | 759.909 | 1.183 | $6.667\times 10^2$ | **OPEN (non-perturbative)** |
| 612.000 | $2.846\times 10^4$ | 1.028 | $1.471\times 10^6$ | **OPEN (non-perturbative)** |

### 3.1 Coupled Real-Time Hartree + Inflaton 60-Mode ODE ($\lambda \le 15.5$)

Inside the controlled regime ($\lambda \le 15.5$, $\Lambda_{\mathrm{LP}}/\mu_0 \ge 2.95$, $\Gamma_{\mathrm{2PI}}/H_\star \le 0.24$), we couple $\Sigma(s) = \frac{1}{2}\lambda_\chi^{\mathrm{RG}} I_{\mathrm{part}}(s)$ directly into the inflaton + 60-mode crossing ODE (`verify_pc15575.py` Part 5b):

| $\lambda$ | Bare $g_{\min}^{\mathrm{bare}}$ | Hartree $g_{\min}^H$ | Shift $\Delta g_{\min}$ | Causal RT $n_H/n_0$ | Static $q=0$ Bound $e^{-\pi y}$ | $\mathcal{P}_{\mathcal{R}}^H/\mathcal{P}_{\mathcal{R}}^0$ |
|---:|---:|---:|---:|---:|---:|---:|
| 5.000 | $+0.73064$ | $+0.73243$ | $+0.00179$ | 0.9934 | 0.9777 | 0.9869 |
| 10.000 | $+0.36645$ | $+0.38355$ | $+0.01710$ | 0.9734 | 0.9232 | 0.9475 |
| 12.359 | $+0.18001$ | $+0.21186$ | $+0.03185$ | 0.9616 | 0.8919 | 0.9247 |
| **14.565** | **$-0.00009$** | **$+0.05236$** | **$+0.05245$** | **0.9481** | 0.8613 | **0.8989** |
| 14.940 | $-0.02939$ | $+0.02385$ | $+0.05324$ | 0.9483 | 0.8560 | 0.8993 |
| 15.500 | $-0.07607$ | $-0.01614$ | $+0.05993$ | 0.9443 | 0.8481 | 0.8917 |

- **Shifted turnaround coupling**: $\lambda_{\mathrm{turn}}^H = \mathbf{15.2679}$ (vs bare $14.5646$, shift $+0.7033$, $+4.8\%$).
- **Effect on curvature enhancement at bare turnaround ($\lambda = 14.565$, $g_{\min}^H = 0.05236$)**: fixed-$n_{\chi,\star}$ linear peak drops from `7.0191` to **`6.3086`**; $+\delta n_{\chi,\star}$ peak drops from `65.1814` to **`57.9200`**; 1-loop rescattering drops from `9.2338e-5` to **`8.2999e-5`** ($-10.1\%$).
- **Why causal RT screening is milder than the static $q=0$ bound**: $\Sigma(s)$ starts at $0$ before crossing and builds causally across the burst rather than acting as a constant mass gap at $q = 0$.
- **Strong-coupling regime ($\lambda \ge 30$)**: Because $\Lambda_{\mathrm{LP}}/\mu_0 \le 1.75$ and $\Gamma_{\mathrm{2PI}}/H_\star \ge 4.0$, neither the 1-loop Hartree truncation nor local EFT is controlled; quantitative predictions for $\lambda \ge 30$ are explicitly left **open**.

---

## 4. PBH-Safe Localized Tachyonic-Window Escape (Aligned with `PC-15574`)

Adding $m_\chi^2(\phi) = \lambda(\phi-\phi_\star)^2 - \mu_\chi^2$ ($\xi = M_{\mathrm{tach}}^2/12$, half-width $\tau_w = 2\pi\Delta_{\mathcal{R},\mathrm{SR}} M_{\mathrm{tach}}/\sqrt{\lambda}$, full duration $\Delta N_{\mathrm{full}} = 2\tau_w$) at LISA-band $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$ gives (`verify_pc15575.py` Part 6):

| $\lambda$ | $M_{\mathrm{tach}}$ | $\xi$ | $\tau_w$ | $\Delta N_{\mathrm{full}}$ | $\max\vert\beta_p\vert^2$ | $B$ ($N_\chi=1$) | $\mathcal{P}_{\mathcal{R}}^{\mathrm{env}}$ | $W_{\mathrm{err}}$ | Note |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $5.0\times 10^{-7}$ | 5.447 | 2.472 | 0.9680 | 1.9360 | $5.496\times 10^7$ | 0.03824 | $1.838\times 10^{-3}$ | $8.13\times 10^{-7}$ | PBH-safe $N_\chi=8$ (`PC-15574`) |
| $5.0\times 10^{-7}$ | 5.466 | 2.490 | 0.9714 | 1.9428 | $6.154\times 10^7$ | 0.04252 | $2.288\times 10^{-3}$ | $8.28\times 10^{-7}$ | PBH-safe $N_\chi=4$ (`PC-15574`) |
| $5.0\times 10^{-7}$ | 5.481 | 2.503 | 0.9741 | 1.9481 | $6.728\times 10^7$ | 0.04622 | $2.720\times 10^{-3}$ | $8.38\times 10^{-7}$ | PBH-safe $N_\chi=2$ (`PC-15574`) |
| **$5.0\times 10^{-7}$** | **5.491** | **2.513** | **0.9758** | **1.9517** | **$7.142\times 10^7$** | **0.04889** | **$3.053\times 10^{-3}$** | **$1.04\times 10^{-6}$** | **PBH-safe $N_\chi=1$ (`PC-15574`)** |
| $5.0\times 10^{-7}$ | 5.600 | 2.613 | 0.9952 | 1.9904 | $1.412\times 10^8$ | 0.09284 | $1.148\times 10^{-2}$ | $2.74\times 10^{-6}$ | Overproduces PBHs ($N_\chi=1$) |
| $1.0\times 10^{-6}$ | 6.200 | 3.203 | 0.7791 | 1.5582 | $9.498\times 10^6$ | 0.02092 | $2.598\times 10^{-4}$ | $3.13\times 10^{-7}$ | Scan |
| $1.0\times 10^{-5}$ | 9.500 | 7.521 | 0.3775 | 0.7550 | $1.028\times 10^5$ | 0.00617 | $2.893\times 10^{-6}$ | $3.91\times 10^{-8}$ | Scan |

Global stability on $\alpha = 1/6$ T-model ($\lambda = 5\times 10^{-7}$, $M_{\mathrm{tach}}^2 = 30.15$): $\lambda(\Delta\phi)^2/H_\star^2 = 1.286\times 10^4 \gg 30.15$ at $\phi_{\mathrm{CMB}}$ and $3.093\times 10^5 \gg 30.15$ at $\phi_{\mathrm{end}}$.

![Figure 2: Printed arXiv:2608.26920v2 V_int ODE, controlled Hartree screening vs open strong-coupling region, and PBH-safe tachyonic benchmark](assets/fig2_pc15575_quantum_control_and_escape.png)

---

## References

1. K. D. Lozanov, X. Pritchard, and M. Sasaki, *Bumpy inflation from explosive particle production*, arXiv:2608.26920v2 (2026).
2. N. Barnaby, Z. Huang, L. Kofman, and D. Pogosyan, Phys. Rev. D **80**, 043501 (2009), arXiv:0902.0615.
3. N. Barnaby and Z. Huang, Phys. Rev. D **80**, 126018 (2009), arXiv:0909.0751.
4. N. Barnaby, Phys. Rev. D **82**, 106009 (2010), arXiv:1006.4615.
5. A. E. Romano and M. Sasaki, Phys. Rev. D **78**, 103522 (2008), arXiv:0809.5142.
6. S. Enomoto, O. Fuksińska, and Z. Lalak, JHEP **03** (2015) 113, arXiv:1412.7442.
7. D. Frolovsky and S. V. Ketov, Phys. Rev. D **111**, 083533 (2025), arXiv:2502.00628.
8. G. Franciolini, A. J. Iovino, M. Taoso, and A. Urbano, Phys. Rev. D **109**, 123550 (2023), arXiv:2305.03491.
