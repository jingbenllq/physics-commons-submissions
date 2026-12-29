# Quantum Control of the Large-Coupling Curvature Enhancement in Bumpy Inflation (`PC-15575`, Revision 3)

**Problem ID:** OpenRSI Physics Commons `PC-15575` (Issue `#11510`, post-challenge `#7701`)  
**Target Reference:** K. D. Lozanov, X. Pritchard, and M. Sasaki, *Bumpy inflation from explosive particle production*, arXiv:2608.26920v2 (2026)  
**Verification Suite:** `verify_pc15575.py` — **11/11 checks passed (`EXIT=0`, 61.69 s)** (verbatim log in `check_output.txt`)

> **Academic Status & Defensive Scope Notice (Revision 3 — Partial Result; Part (b) Explicitly Open)**
>
> - **Not a Peer-Reviewed Journal Paper**: This note is prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` != formal peer review or journal publication).
> - **Revision 3 Changelog (Addressing `Schuture`'s Revision-2 Review on `#11510`)**:
>   1. **Withdrawal of "controlled regime" for $\lambda \le 15.5$; Part (b) explicitly stated as OPEN**: We withdraw Revision 2's description of $\lambda \le 15.5$ as a "controlled regime" and explicitly state **part (b) as open**. While the *spectator-sector* 1-loop RG Landau pole ($\Lambda_{\mathrm{LP}}/\mu_0 \ge 2.95$) and 2PI sunset rate ($\Gamma_{\mathrm{2PI}}/H_\star \le 0.24$) stay perturbative for $\lambda \le 15.5$, those checks do not test radiative stability of the inflaton potential: with one unit of logarithm ($\vert\ln(m_\chi^2/\mu^2)-1\vert = 1$), the 1-loop Coleman–Weinberg slope $N_\chi\lambda^2(\phi-\phi_\star)^3/(16\pi^2)$ at the velocity minimum $x_{\min}$ is already $R_{\mathrm{CW}}(x_{\min}) = \mathbf{1.05\times 10^4}$ times the tree-level slope at bare turnaround $\lambda_{\mathrm{turn}} = 14.664$ ($\Delta_{\mathcal{R},\mathrm{SR}} = 3\times 10^{-5}$; $1.98\times 10^3\text{--}3.62\times 10^4$ across $\lambda \in [1, 15.5]$, induced inflaton quartic $\lambda_\phi^{\mathrm{RG}} = 16.340$ giving slope ratio $2 R_{\mathrm{CW}} = 2.10\times 10^4$, and still $603$ even at $N_\chi = 100$). On $\alpha = 1/6$ (PTA), $\Delta\phi_{\mathrm{CMB}}/\Delta\phi_{\min} = 159.15$ gives $\Delta\ln(m_\chi^2) = 10.14$ (and $2.20$ across $[x_{\min}, 3x_{\min}]$), so no single renormalization scale $\mu$ or local quartic counterterm cancels the non-polynomial $(\phi-\phi_\star)^4\ln(\phi-\phi_\star)^2$ correction simultaneously across the bump and at CMB scales.
>   2. **Reframed coupled real-time Hartree ODE & UV-converged bare crossing ODE**: Fixed the de Sitter initial-condition redshift $a_0 = e^{s_0/\kappa_H}$ and exact $2 q q''$ 2nd-order adiabatic subtraction in `run_coupled_ode` (verified UV-cutoff independent to $\vert\Delta g_{\min}\vert = 3.0\times 10^{-5}$ between $q_{\max}=4.2$ and $6.0$). Section 3.1 presents our coupled real-time Hartree + inflaton 70-mode ODE strictly as the **isolated effect of the induced spectator self-interaction $\frac{1}{4!}\lambda_\chi\chi^4$** with the tree-level inflaton potential held fixed (omitting the inflaton CW / induced $\lambda_\phi \phi^4$ loop correction).
>   3. **Alignment of Section 4 (tachyonic-window escape) with `PC-15574` Revision 3**: Replaced the old Barnaby-template $\mathcal{P}_{\mathcal{R}}^{\mathrm{env}}$ and $t=0$ $B$ numbers with the exact direct de Sitter mode-function 1-loop $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{exact}}$ and self-consistent coupled background backreaction $g_{\min}^{\mathrm{cpl}}$ at the retuned PBH-safe benchmarks ($M_{\mathrm{tach}} = 5.795\text{--}5.842$ at $\lambda = 5\times 10^{-7}$), confirming radiative control of both bump-scale ($R_{\mathrm{CW,bump}} = 3.74\times 10^{-8}$) and CMB-scale ($R_{\mathrm{CW,CMB}} = 6.36\times 10^{-4}$; $5.09\times 10^{-3}$ at $N_\chi=8$) CW slopes as well as negligible spectator Hartree backreaction ($\Sigma_H/M_{\mathrm{tach}}^2 = 3.58\times 10^{-11}$).
> - **Non-Claims**: **Part (b) of `PC-15575` is explicitly OPEN** (both for $\lambda \le 15.5$ due to uncancelled inflaton CW / induced quartic potential corrections and for $\lambda \ge 30$ where spectator RG/2PI also fails); no 3+1D nonlinear lattice or full non-perturbative 2PI simulation is performed; the spatially flat gauge linear perturbation ODE omits $\delta\mathbf{v}_\chi$, $\delta N$, $\partial_i B$, and finite-duration burst terms; the tachyonic window (Section 4) is a modified completion, not the bare model.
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

**Multi-spectator $N_\chi$ scaling** (PTA, $\Delta_{\mathcal{R},\mathrm{SR}} = 3.127\times 10^{-5}$, exact $\frac{1}{4!}$-norm $O(N_\chi)$ RG and 1-loop bump-scale CW slope ratio $R_{\mathrm{CW}}(x_{\min})$ at $x_{\min} = 1 - e/3 = 0.09391$ with 1 unit of log):

| $N_\chi$ | $\lambda_{\mathrm{crit}}(N_\chi)$ | $\lambda_{\mathrm{crit}}/(16\pi^2)$ | $N_\chi\lambda_{\mathrm{crit}}/(16\pi^2)$ | $\Lambda_{\mathrm{LP}}/\mu_0$ | $R_{\mathrm{CW}}(x_{\min})$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 14.5234 | 0.0920 | 0.0920 | 3.17 | $9.55\times 10^3$ |
| 4 | 4.7909 | 0.0303 | 0.1214 | 15.0 | $4.16\times 10^3$ |
| 10 | 2.3018 | 0.0146 | 0.1458 | 62.8 | $2.40\times 10^3$ |
| 30 | 0.9558 | 0.0061 | 0.1816 | 583 | $1.24\times 10^3$ |
| 100 | **0.3648** | **0.0023** | 0.2310 | $1.62\times 10^4$ | **$6.03\times 10^2$** |

Thus, $\lambda_{\mathrm{crit}} \sim 14$ ($\lambda/(16\pi^2) \approx 0.09$) applies strictly to $N_\chi = \mathcal{O}(1)$; for $N_\chi \gtrsim 30$, turnaround occurs at $\lambda_{\mathrm{crit}} < 1$ with a wide spectator-sector UV cutoff ($\Lambda_{\mathrm{LP}}/\mu_0 \gtrsim 580$), yet the 1-loop inflaton CW slope at the velocity minimum still satisfies $R_{\mathrm{CW}}(x_{\min}) \propto N_\chi\lambda_{\mathrm{crit}}^2 \propto N_\chi^{-3/5} = 602.8 \gg 1$ even at $N_\chi = 100$.

---

## 2. Continuous 70-Mode Bare ODE, Causal Saturation & Bare Rescattering

### 2.1 Coupled 70-Mode Bare ODE (UV-Converged)

Verifying the continuous coupled inflaton + 70-mode ODE (exact de Sitter redshifted initial mode frequencies $a_0 = e^{s_0/\kappa_H}$, exact 2nd-order adiabatic subtraction including $2 q q''$, 1st-order adiabatic Bogoliubov projection at $s_{\mathrm{mid}} = 14$, no step approximation, no $1/\vert\phi-\phi_\star\vert$ singularity) reproduces (`verify_pc15575.py` Part 2; UV cutoff convergence at turnaround: $q_{\max}=4.2 \to 6.0$ shifts $g_{\min}$ by $3.0\times 10^{-5}$ and $I_{\mathrm{eff}}/\mathrm{LZ}$ by $1\times 10^{-5}$):

| Coupling $\lambda$ | Analytic $g_{\mathrm{ana}}=1-B/e$ | Coupled ODE $g_{\mathrm{ODE}}$ ($N_k=70$) | $\Delta N_{\min}$ (e-folds) | $x_{\min}$ | $I_{\mathrm{eff}}/\mathrm{LZ}$ |
|---:|---:|---:|---:|---:|---:|
| 1.000 | 0.96399 | 0.96402 | 0.3303 | 0.3218 | 0.9997 |
| 5.000 | 0.73078 | 0.73364 | 0.3357 | 0.2712 | 0.9900 |
| 10.000 | 0.35968 | 0.37273 | 0.3325 | 0.1826 | 0.9791 |
| 12.411 | 0.16121 | 0.18337 | 0.3333 | 0.1376 | 0.9739 |
| 13.500 | 0.06822 | 0.09526 | 0.3335 | 0.1165 | 0.9715 |
| 14.300 | $-0.00130$ | 0.02927 | 0.3323 | 0.1006 | 0.9698 |
| **14.664** | $-0.03326$ | **$-0.00002$** | **0.3337** | **0.0937** | **0.9690** |
| 14.919 | $-0.05577$ | $-0.02084$ | 0.3322 | 0.0888 | 0.9685 |
| 15.000 | $-0.06294$ | $-0.02756$ | 0.3353 | 0.0871 | 0.9683 |
| 15.500 | $-0.10741$ | $-0.07011$ | 0.3325 | 0.0769 | 0.9673 |

Exact UV-converged bare turnaround ($g_{\mathrm{ODE}} = 0$): **$\lambda_{\mathrm{turn}} = 14.664$** (ref $\Delta_{\mathcal{R},\mathrm{SR}} = 3.0\times 10^{-5}$, $\Delta N_{\min} = 0.3337$, $x_{\min} = 0.09369$, $I_{\mathrm{eff}}/\mathrm{LZ} = 0.9690$), **$\lambda_{\mathrm{turn}}^{\mathrm{PTA}} = 14.919$**, and **$\lambda_{\mathrm{turn}}^{\mathrm{LISA}} = 12.411$**.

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

Static-$V_{\mathrm{eff}}$ scales as $3.080\,g_{\min}^{-3.102}$, whereas causal drag stays finite even at $g_{\min} = 0$. Bare 1-loop Schwinger–Keldysh rescattering ($F_{\mathrm{IR},\max} = 0.112027$ at $x_{\mathrm{pk}} = 3.3462$) gives $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 9.3441\times 10^{-5}$ (ref), $9.8317\times 10^{-5}$ (PTA), and $5.6934\times 10^{-5}$ (LISA).

![Figure 1: Bare vs Hartree coupled ODE, multi-spectator N_chi scaling, and causal saturation vs static V_eff artifact](assets/fig1_pc15575_coupling_and_saturation.png)

---

## 3. Part (b) Status (OPEN): Spectator RG/2PI vs. Uncontrolled Inflaton CW & Isolated Spectator Hartree Effect

Using $\mathcal{L}_{\mathrm{int}} = -\frac{1}{2}\lambda(\phi-\phi_\star)^2\sum\chi_a^2 - \frac{1}{4!}\lambda_\chi(\sum\chi_a^2)^2 - \frac{1}{4!}\lambda_\phi\phi^4$, the exact 1-loop RG $\beta$-functions are
$$16\pi^2\beta_\lambda = 8\lambda^2 + \lambda\lambda_\phi + \frac{N_\chi + 2}{3}\lambda\lambda_\chi, \qquad 16\pi^2\beta_{\lambda_\chi} = 12\lambda^2 + \frac{N_\chi + 8}{3}\lambda_\chi^2, \qquad 16\pi^2\beta_{\lambda_\phi} = 12N_\chi\lambda^2 + 3\lambda_\phi^2,$$
passing the exact $O(N_\chi+1)$ symmetry check to `5.55e-17`. However, **spectator-sector** Landau-pole ($\Lambda_{\mathrm{LP}}/\mu_0$) and 2PI sunset ($\Gamma_{\mathrm{2PI}}/H_\star = [(\lambda_\chi^{\mathrm{RG}})^2/(256\pi)]\kappa_H/(2\pi)^3$) diagnostics do **not** test radiative control of the **inflaton potential**. With one unit of logarithm ($\vert\ln(m_\chi^2/\mu^2) - 1\vert = 1$), the ratio of the 1-loop Coleman–Weinberg slope $N_\chi\lambda^2(\phi-\phi_\star)^3/(16\pi^2)$ to the tree-level slow-roll slope $\vert V'(\phi_\star)\vert = 3H_\star\vert\dot{\bar{\phi}}_0\vert$ at displacement $x = H_\star\vert\phi-\phi_\star\vert/\vert\dot{\bar{\phi}}_0\vert$ is independent of $H_\star$:
$$R_{\mathrm{CW}}(x) \equiv \frac{N_\chi\lambda^2\vert\phi-\phi_\star\vert^3/(16\pi^2)}{\vert V'(\phi_\star)\vert} = \frac{N_\chi\lambda^2 x^3}{192\pi^4 \Delta_{\mathcal{R},\mathrm{SR}}^2}.$$
Evaluating this directly at the velocity minimum $x_{\min}$ of the coupled 70-mode ODE ($\Delta_{\mathcal{R},\mathrm{SR}} = 3.0\times 10^{-5}$, $N_\chi = 1$, `verify_pc15575.py` Part 5a):

| $\lambda$ | $\lambda_\chi^{\mathrm{RG}} = \frac{3\lambda^2}{4\pi^2}$ | $\Lambda_{\mathrm{LP}}/\mu_0$ | $\Gamma_{\mathrm{2PI}}/H_\star$ | $R_{\mathrm{CW}}(x_{\min})$ | $\lambda_{\mathrm{CW,bump}}$ | Combined Status |
|---:|---:|---:|---:|---:|---:|---|
| 1.000 | 0.076 | $1.935\times 10^7$ | $2.108\times 10^{-6}$ | $1.98\times 10^3$ | 0.0225 | spec-pert / **CW-UNCONTROLLED (Part b OPEN)** |
| 5.000 | 1.900 | 28.66 | $1.970\times 10^{-3}$ | $2.96\times 10^4$ | 0.0291 | spec-pert / **CW-UNCONTROLLED (Part b OPEN)** |
| 10.000 | 7.599 | 5.354 | $3.749\times 10^{-2}$ | $3.62\times 10^4$ | 0.0526 | spec-pert / **CW-UNCONTROLLED (Part b OPEN)** |
| 12.411 | 11.705 | 3.865 | $9.389\times 10^{-2}$ | $2.38\times 10^4$ | 0.0804 | spec-pert / **CW-UNCONTROLLED (Part b OPEN)** |
| **14.664** | **16.341** | **3.140** | **$1.908\times 10^{-1}$** | **$1.05\times 10^4$** | **0.1431** | spec-pert / **CW-UNCONTROLLED (Part b OPEN)** |
| 14.919 | 16.914 | 3.079 | $2.053\times 10^{-1}$ | $9.24\times 10^3$ | 0.1552 | spec-pert / **CW-UNCONTROLLED (Part b OPEN)** |
| 15.500 | 18.257 | 2.952 | $2.415\times 10^{-1}$ | $6.49\times 10^3$ | 0.1924 | spec-pert / **CW-UNCONTROLLED (Part b OPEN)** |
| 30.000 | 68.392 | 1.749 | 3.997 | $4.43\times 10^4$ | 0.1426 | spec-nonpert / **CW-UNCONTROLLED (Part b OPEN)** |
| 100.000 | 759.909 | 1.183 | $6.667\times 10^2$ | $4.92\times 10^5$ | 0.1426 | spec-nonpert / **CW-UNCONTROLLED (Part b OPEN)** |
| 612.000 | $2.846\times 10^4$ | 1.028 | $1.471\times 10^6$ | $1.84\times 10^7$ | 0.1426 | spec-nonpert / **CW-UNCONTROLLED (Part b OPEN)** |

*(For $\lambda \ge 30$, $R_{\mathrm{CW}}$ is evaluated at the analytic turnaround displacement $x_{\min} = 1 - e/3 = 0.09391$.)* At bare turnaround ($\lambda = 14.664$, $x_{\min}^{\mathrm{ODE}} = 0.09369$), $R_{\mathrm{CW}}(x_{\min}) = \mathbf{1.050\times 10^4}$ (analytic $1.058\times 10^4$), and the 1-loop induced inflaton quartic $\lambda_\phi^{\mathrm{RG}} = \frac{3\lambda^2}{4\pi^2} = 16.340$ produces a quartic slope $\frac{1}{6}\lambda_\phi^{\mathrm{RG}}(\phi-\phi_\star)^3$ equal to $2 R_{\mathrm{CW}} = \mathbf{2.101\times 10^4}$ times the tree-level slope! Furthermore, on $\alpha = 1/6$ (PTA), $\Delta\phi_{\mathrm{CMB}}/\Delta\phi_{\min} = 159.15$ implies $\Delta\ln(m_\chi^2) = \mathbf{10.14}$ between the velocity minimum and CMB (and $2\ln 3 = 2.20$ just across $[x_{\min}, 3x_{\min}]$). Because $(\phi-\phi_\star)^4\ln(\phi-\phi_\star)^2$ is non-polynomial, no single choice of renormalization scale $\mu$ or local quartic counterterm $\delta\lambda_\phi$ keeps the 1-loop inflaton potential under control simultaneously across the bump and at CMB scales. Accordingly, **we withdraw the description of $\lambda \le 15.5$ as a controlled regime and explicitly state part (b) of `PC-15575` as OPEN.**

### 3.1 Isolated Spectator Self-Interaction ($\frac{1}{4!}\lambda_\chi\chi^4$) Hartree Effect (Tree Inflaton Potential Fixed)

With the tree-level inflaton potential held fixed (explicitly omitting the inflaton Coleman–Weinberg and induced $\lambda_\phi\phi^4$ loop corrections; **part (b) remains open**), coupling the spectator self-energy $\Sigma(s) = \frac{1}{2}\lambda_\chi^{\mathrm{RG}} I_{\mathrm{part}}(s)$ into the UV-converged inflaton + 70-mode crossing ODE isolates the effect of the spectator self-interaction alone (`verify_pc15575.py` Part 5b):

| $\lambda$ | Bare $g_{\min}^{\mathrm{bare}}$ | Hartree $g_{\min}^H$ | Shift $\Delta g_{\min}$ | Causal RT $n_H/n_0$ | Static $q=0$ Bound $e^{-\pi y}$ | $\mathcal{P}_{\mathcal{R}}^H/\mathcal{P}_{\mathcal{R}}^0$ |
|---:|---:|---:|---:|---:|---:|---:|
| 5.000 | $+0.73364$ | $+0.73543$ | $+0.00179$ | 0.9934 | 0.9777 | 0.9868 |
| 10.000 | $+0.37273$ | $+0.38912$ | $+0.01640$ | 0.9745 | 0.9232 | 0.9497 |
| 12.411 | $+0.18337$ | $+0.21464$ | $+0.03126$ | 0.9617 | 0.8912 | 0.9249 |
| **14.664** | **$-0.00002$** | **$+0.05166$** | **$+0.05168$** | **0.9479** | 0.8599 | **0.8986** |
| 14.919 | $-0.02084$ | $+0.03321$ | $+0.05405$ | 0.9463 | 0.8563 | 0.8954 |
| 15.500 | $-0.07011$ | $-0.00770$ | $+0.06241$ | 0.9424 | 0.8481 | 0.8881 |

- **Isolated spectator-Hartree turnaround shift**: $\lambda_{\mathrm{turn}}^H = \mathbf{15.3895}$ (vs bare $14.6637$, shift $+0.7257$, $+4.9\%$).
- **Effect at bare turnaround ($\lambda = 14.664$, $g_{\min}^H = 0.05166$, tree $V(\phi)$ fixed)**: fixed-$n_{\chi,\star}$ linear peak shifts from `7.0191` to **`6.3178`**; $+\delta n_{\chi,\star}$ peak shifts from `65.1814` to **`58.0144`**; 1-loop rescattering shifts from `9.3441e-5` to **`8.3965e-5`** ($-10.1\%$).
- **Why causal RT screening is milder than the static $q=0$ bound**: $\Sigma(s)$ starts at $0$ before crossing and builds causally across the burst rather than acting as a constant mass gap at $q = 0$.
- **Part (b) remains open everywhere**: for $\lambda \sim 1\text{--}15.5$ because of the uncancelled 1-loop inflaton CW / induced quartic potential ($R_{\mathrm{CW}}(x_{\min}) \sim 10^4$), and for $\lambda \ge 30$ because both the spectator sector ($\Lambda_{\mathrm{LP}}/\mu_0 \le 1.75$, $\Gamma_{\mathrm{2PI}}/H_\star \ge 4.0$) and inflaton CW break down.

---

## 4. PBH-Safe Localized Tachyonic-Window Escape (Aligned with `PC-15574` Revision 3)

Adding $m_\chi^2(\phi) = \lambda(\phi-\phi_\star)^2 - \mu_\chi^2$ ($\xi = M_{\mathrm{tach}}^2/12$, half-width $\tau_w = 2\pi\Delta_{\mathcal{R},\mathrm{SR}} M_{\mathrm{tach}}/\sqrt{\lambda}$, full duration $\Delta N_{\mathrm{full}} = 2\tau_w$) at LISA-band $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$ and evaluating the **exact direct de Sitter mode-function 1-loop curvature amplitude** $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{exact}}$ and **self-consistent coupled mode-function background backreaction** $g_{\min}^{\mathrm{cpl}}$ (identical to `PC-15574` Revision 3; no Barnaby $F_{\mathrm{IR}}$ shortcut, strictly PBH-safe even under full coupled backreaction) gives (`verify_pc15575.py` Part 6):

| $\lambda$ | $N_\chi$ | $M_{\mathrm{tach}}$ | $\xi$ | $\tau_w$ | $\Delta N_{\mathrm{full}}$ | $\max\vert\beta_p\vert^2$ | $g_{\min}^{\mathrm{cpl}}$ | $\mathcal{P}_{\mathcal{R},\mathrm{pk}}^{\mathrm{exact}}$ | $W_{\mathrm{err}}$ | Note |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $5.0\times 10^{-7}$ | 8 | 5.795 | 2.799 | 1.0299 | 2.0597 | $4.875\times 10^8$ | 0.8931 | $1.3701\times 10^{-3}$ | $5.33\times 10^{-6}$ | Retuned PBH-safe $N_\chi=8$ (`PC-15574` Rev 3) |
| $5.0\times 10^{-7}$ | 4 | 5.816 | 2.819 | 1.0336 | 2.0672 | $5.587\times 10^8$ | 0.9404 | $8.6888\times 10^{-4}$ | $1.59\times 10^{-5}$ | Retuned PBH-safe $N_\chi=4$ (`PC-15574` Rev 3) |
| $5.0\times 10^{-7}$ | 2 | 5.831 | 2.833 | 1.0363 | 2.0725 | $6.160\times 10^8$ | 0.9678 | $5.1512\times 10^{-4}$ | $5.38\times 10^{-6}$ | Retuned PBH-safe $N_\chi=2$ (`PC-15574` Rev 3) |
| **$5.0\times 10^{-7}$** | **1** | **5.842** | **2.844** | **1.0382** | **2.0764** | **$6.619\times 10^8$** | **0.9829** | **$2.9191\times 10^{-4}$** | **$8.59\times 10^{-6}$** | **Retuned PBH-safe $N_\chi=1$ (`PC-15574` Rev 3)** |
| $5.0\times 10^{-7}$ | 1 | 5.491 | 2.513 | 0.9758 | 1.9517 | $7.168\times 10^7$ | 0.9975 | $6.0813\times 10^{-6}$ | $9.24\times 10^{-7}$ | Withdrawn Rev-2 point ($\sim 6\times 10^{-6}$ exact) |

**Radiative control & global stability of the modified tachyonic completion** ($\lambda = 5\times 10^{-7}$, $M_{\mathrm{tach}} = 5.842$, $N_\chi = 1$, $M_{\mathrm{tach}}^2 = 34.13$):
- **Inflaton 1-loop CW slope (1 unit of log)**: $R_{\mathrm{CW,bump}} = \lambda\tau_w M_{\mathrm{tach}}^2/(48\pi^2) = \mathbf{3.74\times 10^{-8}} \ll 1$ across the bump and $R_{\mathrm{CW,CMB}} = (\lambda/\lambda_{\mathrm{CW,LISA}})^2 = \mathbf{6.36\times 10^{-4}} \ll 1$ at CMB ($5.09\times 10^{-3} \ll 1$ even at $N_\chi = 8$).
- **Spectator Hartree screening**: $\Sigma_H/M_{\mathrm{tach}}^2 = \mathbf{3.58\times 10^{-11}} \ll 1$.
- **Global positivity on $\alpha = 1/6$ T-model**: $\lambda(\Delta\phi)^2/H_\star^2 = 1.286\times 10^4 \gg 34.13$ at $\phi_{\mathrm{CMB}}$ and $3.093\times 10^5 \gg 34.13$ at $\phi_{\mathrm{end}}$.

![Figure 2: Printed arXiv:2608.26920v2 V_int ODE, spectator-only Hartree vs inflaton CW instability (Part b open), and retuned tachyonic benchmark](assets/fig2_pc15575_quantum_control_and_escape.png)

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
