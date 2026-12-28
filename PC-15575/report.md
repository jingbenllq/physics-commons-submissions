# Quantum Control of the Large-Coupling Curvature Enhancement in Bumpy Inflation (`PC-15575`)

**Problem ID:** OpenRSI Physics Commons `PC-15575` (incorporating post-challenge specification `#7701`)  
**Target Reference:** K. D. Lozanov, X. Pritchard, and M. Sasaki, *Bumpy inflation from explosive particle production*, arXiv:2608.26920v2 (2026)  
**Verification Suite:** `verify_pc15575.py` — **15/15 checks passed (`EXIT=0`, 34.34 s)** (verbatim log in `check_output.txt`)

> **Academic Status & Defensive Scope Notice**
>
> - **Not a Peer-Reviewed Journal Paper**: This document is a research note prepared for OpenRSI Physics Commons (`Expert review` / `AI-checked` status is not equivalent to formal peer review or journal publication).
> - **Rigor Tiers**: Closed-form post-burst trajectories, $\epsilon_\chi(\tau=1/3)/\epsilon_{\mathrm{SR}} = 3 - e$, the `arXiv:2608.26920v2` Eqs. (28)–(29) clock-compression scaling, and the $\frac{1}{4!}$-normalized 1-loop RG $\beta$-functions are exact analytic derivations; the 70-mode coupled ODE, spatially flat gauge linear perturbation ODEs, algebraic/real-time $SU(1,1)$ Hartree–Bogoliubov solvers, 2PI sunset rate estimate, and de Sitter tachyonic mode ODEs are finite numerical calculations reproducing those equations.
> - **Non-Claims & Uncovered Boundaries**:
>   1. *No 3+1D nonlinear lattice simulation*: In the bare strongly coupled regime ($\lambda \gtrsim 15$, and especially $\lambda \sim 10^2\text{--}10^3$), this work does **not** perform full non-perturbative 3+1D classical-statistical or 2PI lattice evolution; Part (b) diagnoses breakdown using 1-loop RG running, consistent Hartree–Bogoliubov screening, and a parametric $2\to 2$ sunset thermalization rate estimate.
>   2. *Linear causal perturbation model scope*: Section 2.2 solves the spatially flat gauge inflaton perturbation equation sourced by the causal non-relativistic drag, including both fixed-$n_{\chi,\star}$ and local Landau–Zener rate perturbation $\delta n_{\chi,\star} = \frac{3}{2}(\delta\dot{\phi}(0^-)/\dot{\bar{\phi}}_0)n_{\chi,\star}$. It explicitly **omits** spectator peculiar-velocity perturbations $\delta\mathbf{v}_\chi$, metric lapse/shift perturbations ($\delta N, \partial_i B$), and finite-duration relativistic burst corrections, so it is a quantitative saturation diagnostic rather than an exact full two-fluid Einstein–Boltzmann solution.
>   3. *Tachyonic-window escape*: The localized tachyonic window in Section 4 is a minimal **modified** UV-controlled completion (not the literal bare $\frac{1}{2}\lambda(\phi-\phi_\star)^2\chi^2$ potential), verified at the LISA-band slow-roll amplitude $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$.
> - **AI-Assisted Workflow Disclosure**: Derivations, auditing scripts, figure scripts, and prose were developed with AI research/coding assistance; every equation and numerical table below was audited and reproduced verbatim by `verify_pc15575.py` (`check_output.txt`).

---

## Executive Summary

We resolve both parts of `PC-15575` from first principles by replacing the step-function and singular-variance approximations of `arXiv:2608.26920v2` with continuous real-time coupled inflaton–spectator mode equations, spatially flat gauge causal perturbation ODEs, exact $\frac{1}{4!}$-normalized 1-loop RG flow, consistent algebraic and unitary $SU(1,1)$ real-time Hartree–Bogoliubov dynamics, and exact de Sitter tachyonic mode evolution. All calculations work in reduced Planck units $M_{\mathrm{Pl}} = (8\pi G)^{-1/2} = 1$ on the canonical $\alpha$-attractor T-model $V(\phi) = \frac{1}{2}m^2 M^2\tanh^2(\phi/M)$ with $M = \sqrt{6\alpha}$ and Planck normalization $A_s = 2.2\times 10^{-9}$ at $N_{\mathrm{CMB}} = 55$.

1. **Exact Continuous $g(\lambda)$ and Diagnosis of the `arXiv:2608.26920v2` Eqs. (27)–(29) Clock-Compression Bug:** Continuous post-burst backreaction is controlled by a single dimensionless parameter
   $$B \equiv \frac{\lambda^{5/4}}{3(2\pi)^{7/2}\,\Delta_{\mathcal{R},\mathrm{SR}}^{1/2}}, \qquad g_{\min}(\lambda) \equiv \min_{\tau > 0}\frac{\dot{\bar{\phi}}(\tau)}{\dot{\bar{\phi}}_0} = 1 - \frac{B}{e}$$
   attained at $\Delta N_{\min} = \frac{1}{3}$ e-fold after crossing. Coupled real-time integration ($N_k = 70$ modes with 2nd-order adiabatic subtraction) yields exact turnaround ($g_{\min} = 0$) at $\lambda_{\mathrm{turn}} = 14.565$ ($\Delta N_{\min} = 0.3342$, $I_{\mathrm{eff}}/\mathrm{LZ} = 0.9801$) at the reference $\Delta_{\mathcal{R},\mathrm{SR}} = 3.0\times 10^{-5}$, $\lambda_{\mathrm{turn}}^{\mathrm{PTA}} = 14.825$ ($\Delta_{\mathcal{R},\mathrm{SR}} = 3.127\times 10^{-5}$), and $\lambda_{\mathrm{turn}}^{\mathrm{LISA}} = 12.359$ ($\Delta_{\mathcal{R},\mathrm{SR}} = 1.997\times 10^{-5}$)—not $\lambda = 612$ (`arXiv:2608.26920v2`) or $\lambda \approx 2508\text{--}4366$ (`#7701`). In `arXiv:2608.26920v2` Eqs. (28)–(29), replacing $a(t)^{-3}$ using the post-crossing clock $t - t_\star \approx (\phi_\star - \phi)/(g\,|\dot{\bar{\phi}}_{\star,-}|)$ compresses the field-space support by $g^1$, yielding $B_{\mathrm{comp}} = g\,B_{\mathrm{true}} \propto g\,\lambda^{5/4}$ and inflating the required coupling by $g^{-4/5} = 69.3145\times$ at $g = 5\times 10^{-3}$ ($\lambda_{\mathrm{crit}} = 14.285 \to 990.2$).
2. **Part (a) — Model-Independent Large-$\lambda$ Inevitability and CMB Loop Obstruction:** Because $\lambda_{\mathrm{crit}} = [3(2\pi)^{7/2}e]^{4/5}\Delta_{\mathcal{R},\mathrm{SR}}^{2/5}$ depends solely on $\Delta_{\mathcal{R},\mathrm{SR}}$, it is invariant across five decades in $\alpha \in [10^{-3}, 100]$: $\lambda_{\mathrm{crit}} \in [14.512, 14.536]$ (PTA, $N_\star = 36.58$) and $[12.112, 12.168]$ (LISA, $N_\star = 23.27$). Every point suffers an $\alpha$-independent 1-loop Coleman–Weinberg obstruction at the CMB scale: $V_{\mathrm{CW}}'(\phi_{\mathrm{CMB}})/|V'(\phi_{\mathrm{CMB}})| \in [4.597\times 10^{10}, 5.774\times 10^{10}]$ (PTA) and $[2.317\times 10^{11}, 3.772\times 10^{11}]$ (LISA), evaluated at the renormalization point where $[\ln(m_\chi^2/\mu^2) - 1] = 1$.
3. **Causal Non-Relativistic Drag Saturation (Spatially Flat Gauge):** At inflaton turnaround ($B = e$), the non-relativistic spectator fluid keeps $\epsilon_\chi(\tau = 1/3)/\epsilon_{\mathrm{SR}} = 3 - e = 0.28172$ (exact) and $\min_\tau(\epsilon_H/\epsilon_{\mathrm{SR}}) = 0.18373$ (at $\tau = 0.5485$). Unlike the fictitious static-$V_{\mathrm{eff}}$ divergence $3.080\,g_{\min}^{-3.102}$ ($4.121\times 10^7$ at $g_{\min} = 5\times 10^{-3}$, singular at $g_{\min} = 0$), the causal linear drag equation saturates at $7.0191\times\mathcal{P}_{\mathcal{R},\mathrm{SR}}$ (fixed $n_{\chi,\star}$) and **$65.1814\times\mathcal{P}_{\mathcal{R},\mathrm{SR}}$** (including the local Landau–Zener rate perturbation $\delta n_{\chi,\star} = \frac{3}{2}(\delta\dot{\phi}(0^-)/\dot{\bar{\phi}}_0)n_{\chi,\star}$). Bare 1-loop rescattering at exact turnaround reaches only $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 9.234\times 10^{-5}$ (ref, $\lambda_{\mathrm{turn}} = 14.565$), $9.723\times 10^{-5}$ (PTA), and $5.652\times 10^{-5}$ (LISA)—two orders of magnitude below the $\sim 10^{-2}$ PBH regime.
4. **Part (b) — Beyond-Mean-Field Quantum Breakdown for $\lambda \gg 1$ (Consistent $\frac{1}{4!}$ Normalization):**
   - *Exact 1-loop RG Landau pole* (passing $O(N_\chi+1)$ symmetry check to $5.55\times 10^{-17}$): $\Lambda_{\mathrm{LP}}/\mu_0 = 3.0742$ ($\lambda = 14.94$), $1.1827$ ($\lambda = 100$), $1.0278$ ($\lambda = 612$), and $1.0067$ ($\lambda = 2500$).
   - *Consistent $\frac{1}{4!}$ Hartree–Bogoliubov self-screening* (no ad hoc $+1.0$ regulator): $\lambda_\chi^{\mathrm{RG}} = 3\lambda^2/(4\pi^2)$ generates a positive mass gap suppressing particle production to $e^{-\pi y} = 0.8560$ ($\lambda = 14.94$; real-time $SU(1,1)$: $0.9545$), $0.6584$ ($\lambda = 30$; RT: $0.8702$), $0.2558$ ($\lambda = 100$; RT breaks into $\Sigma_{\max} = 1.026$), **$0.02562$ ($2.56\%$) at $\lambda = 612$**, and **$0.00294$ ($0.29\%$) at $\lambda = 2500$**.
   - *2PI sunset scattering rate*: $\Gamma_{\mathrm{2PI}}/H_\star = 0.207$ ($\lambda = 14.94$), $3.997$ ($\lambda = 30$), $666.7$ ($\lambda = 100$), and $1.471\times 10^6$ ($\lambda = 612$), invalidating coherent single-mode squeezing well before $\lambda \sim 100$.
5. **Constructive Perturbative Escape (Localized Tachyonic Window, LISA Band $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$):** Replacing the bare crossing with $m_\chi^2(\phi) = \lambda(\phi-\phi_\star)^2 - \mu_\chi^2$ ($\xi = M_{\mathrm{tach}}^2/12$) at $\lambda = 5\times 10^{-7}$, $M_{\mathrm{tach}} = 5.60$ ($\xi = 2.613$, half-width $\tau_w = 0.9952$, full tachyonic duration $\Delta N_{\mathrm{full}} = 1.9904$) produces $\max|\beta_p|^2 = 1.412\times 10^8$, $B = 0.0928 \ll e$, negligible CMB CW ratio ($6.358\times 10^{-4}$), global positivity at both $\phi_{\mathrm{CMB}}$ and $\phi_{\mathrm{end}}$ ($\lambda\Delta\phi^2/H_\star^2 \ge 1.286\times 10^4 \gg 31.36$), and rescattering envelope $\mathcal{P}_{\mathcal{R}}^{\mathrm{env}} = 1.148\times 10^{-2}$ (reduced to $\sim 1.1\times 10^{-3}$ after exact 3D convolution in `PC-15574`).

---

## 1. Exact Continuous Backreaction and Diagnosis of `arXiv:2608.26920v2` Eqs. (27)–(29)

Consider the bare bumpy-inflation Lagrangian of `arXiv:2608.26920v2`:
$$\mathcal{L} = -\frac{1}{2}(\partial\phi)^2 - V(\phi) - \frac{1}{2}(\partial\chi)^2 - \frac{1}{2}\lambda(\phi-\phi_\star)^2\chi^2, \qquad V(\phi) = \frac{1}{2}m^2 M^2\tanh^2\!\left(\frac{\phi}{M}\right), \quad M = \sqrt{6\alpha}.$$
Non-adiabaticity occurs over $\Delta t_{\mathrm{na}} \sim \omega_-^{-1} \equiv (\sqrt{\lambda}|\dot{\bar{\phi}}_0|)^{-1/2} \ll H_\star^{-1}$, with $\kappa_H \equiv \omega_-/H_\star = (\sqrt{\lambda}/(2\pi\Delta_{\mathcal{R},\mathrm{SR}}))^{1/2} \gg 1$ and $\Delta_{\mathcal{R},\mathrm{SR}} \equiv H_\star^2/(2\pi|\dot{\bar{\phi}}_0|)$. In dimensionless time $s \equiv \omega_-(t - t_\star)$ and rescaled field $q(s) \equiv (\bar{\phi}-\phi_\star)/(|\dot{\bar{\phi}}_0|/\omega_-)$ (so $g(s) = -q'(s)$), the exact coupled equations for the background and canonically rescaled modes $X_k = a^{3/2}\chi_k$ are
$$q''(s) + \frac{3}{\kappa_H}\bigl(q'(s) + 1\bigr) = -\lambda\,q(s)\,I_{\chi^2}(s), \qquad X_k''(s) + \left[\left(\frac{\tilde{k}}{a_{\mathrm{rel}}(s)}\right)^2 + q(s)^2 - \frac{9}{4\kappa_H^2}\right]X_k(s) = 0,$$
with $a_{\mathrm{rel}}(s) = e^{s/\kappa_H}$ and 2nd-order adiabatically subtracted variance $I_{\chi^2}(s)$.

### 1.1 Closed-Form Post-Burst Trajectory

Once $|q(s)| \gg 1$ ($\tau \equiv H_\star(t - t_\star) \gg \kappa_H^{-1}$), $\langle\chi^2\rangle_{\mathrm{ren}} = n_{\chi,\star} e^{-3\tau}/(\sqrt{\lambda}|\bar{\phi}-\phi_\star|)$ with Landau–Zener density $n_{\chi,\star} = \omega_-^3/(2\pi)^3$. The factor $|\bar{\phi}-\phi_\star|$ cancels identically in the drag force, reducing the post-burst velocity ratio $u(\tau) \equiv \dot{\bar{\phi}}(\tau)/\dot{\bar{\phi}}_0 = g(\tau)$ to
$$\frac{du}{d\tau} + 3(u - 1) = -3B\,e^{-3\tau}, \qquad B \equiv \frac{\sqrt{\lambda}\,n_{\chi,\star}}{3 H_\star |\dot{\bar{\phi}}_0|} = \frac{\lambda^{5/4}}{3(2\pi)^{7/2}\,\Delta_{\mathcal{R},\mathrm{SR}}^{1/2}}.$$
With $u(0) = 1$, its exact solution is
$$g(\tau) = 1 - 3B\,\tau\,e^{-3\tau}, \qquad x(\tau) \equiv \frac{\phi_\star - \bar{\phi}(\tau)}{|\dot{\bar{\phi}}_0|/H_\star} = \tau - \frac{B}{3}\bigl[1 - (1 + 3\tau)e^{-3\tau}\bigr].$$
Its unique minimum occurs at $\tau_{\min} = \Delta N_{\min} = \frac{1}{3}$:
$$g_{\min}(\lambda) = 1 - \frac{B(\lambda)}{e}, \qquad \lambda_{\mathrm{crit}} = \bigl[3(2\pi)^{7/2}e\bigr]^{4/5}\,\Delta_{\mathcal{R},\mathrm{SR}}^{2/5}.$$
At $\Delta_{\mathcal{R},\mathrm{SR}} = 3.0\times 10^{-5}$, $\lambda_{\mathrm{crit}} = 14.285$.

### 1.2 Coupled 70-Mode ODE Verification

All rows below are printed verbatim by `verify_pc15575.py` Part 2 (`N_k = 70` modes, 2nd-order adiabatic subtraction, exact finite-momentum adiabatic tail):

| Coupling $\lambda$ | Analytic $g_{\mathrm{ana}} = 1 - B/e$ | Coupled ODE $g_{\mathrm{ODE}}$ ($N_k = 70$) | Timing $\Delta N_{\min}$ (e-folds) | $I_{\mathrm{eff}}/\mathrm{LZ}$ |
|---:|---:|---:|---:|---:|
| 1.00 | 0.96399 | 0.96310 | 0.3372 | 1.0313 |
| 10.00 | 0.35968 | 0.36650 | 0.3325 | 0.9923 |
| 13.50 | 0.06822 | 0.08969 | 0.3335 | 0.9810 |
| 14.30 | $-0.00130$ | 0.02109 | 0.3358 | 0.9815 |
| 14.94 | $-0.05763$ | $-0.02931$ | 0.3356 | 0.9777 |
| 15.00 | $-0.06294$ | $-0.03408$ | 0.3353 | 0.9773 |
| 15.50 | $-0.10741$ | $-0.07599$ | 0.3360 | 0.9763 |

Root-finding $g_{\mathrm{ODE}}(\lambda_{\mathrm{turn}}) = 0$ yields:
- Reference ($\Delta_{\mathcal{R},\mathrm{SR}} = 3.000\times 10^{-5}$): **$\lambda_{\mathrm{turn}} = 14.565$** ($\Delta N_{\min} = 0.3342$, $I_{\mathrm{eff}}/\mathrm{LZ} = 0.9801$).
- PTA ($\alpha = 1/6, N_\star = 36.58, \Delta_{\mathcal{R},\mathrm{SR}} = 3.127\times 10^{-5}$): **$\lambda_{\mathrm{turn}}^{\mathrm{PTA}} = 14.825$**.
- LISA ($\alpha = 1/6, N_\star = 23.27, \Delta_{\mathcal{R},\mathrm{SR}} = 1.997\times 10^{-5}$): **$\lambda_{\mathrm{turn}}^{\mathrm{LISA}} = 12.359$**.

### 1.3 Root-Cause Analysis of `arXiv:2608.26920v2` Eqs. (27)–(29)

In `arXiv:2608.26920v2` Eq. (27), the post-crossing variance is evaluated as
$$\langle\hat{\chi}^2\rangle(t) = \frac{\int \frac{d^3k}{(2\pi)^3}\vert\beta^+_{\kappa_+(k)}\vert^2}{2 a^3(t)\,\vert z_+(t)\vert\,\lambda^{1/4}\vert\dot{\bar{\phi}}_{\star,-}\vert^{1/2}} \qquad (\phi < \phi_\star).$$
In Eqs. (28)–(29), the paper converts cosmic time to the inflaton field clock using the slowed post-crossing velocity $\vert\dot{\bar{\phi}}_{\star,+}\vert = g\,\vert\dot{\bar{\phi}}_{\star,-}\vert$:
$$t - t_\star \approx -\frac{\bar{\phi}(t) - \phi_\star}{\vert\dot{\bar{\phi}}_{\star,+}\vert} = \frac{\phi_\star - \bar{\phi}(t)}{g\,\vert\dot{\bar{\phi}}_{\star,-}\vert}, \qquad a(\phi) \approx a_\star\exp\!\left(-H_\star\frac{\phi - \phi_\star}{g\,\vert\dot{\bar{\phi}}_{\star,-}\vert}\right), \qquad z_+(\phi) \approx \lambda^{1/4}\frac{\phi_\star - \phi}{g^{1/2}\vert\dot{\bar{\phi}}_{\star,-}\vert^{1/2}}.$$
Because $a(\phi)^{-3} = \exp[-3H_\star(\phi_\star - \phi)/(g\vert\dot{\bar{\phi}}_{\star,-}\vert)]$, the exponential damping scale in $\phi$-space is compressed by **$g^1$** (not $g^{1/2}$). Integrating the effective drag work in $\phi$-space therefore suppresses the effective drag parameter by $g^1$:
$$B_{\mathrm{comp}}(\lambda, g) = g\,B_{\mathrm{true}}(\lambda) \propto g\,\lambda^{5/4}.$$
Setting $B_{\mathrm{comp}}(\lambda_{\mathrm{comp}}, g) = e$ gives
$$\lambda_{\mathrm{comp}}(g) = g^{-4/5}\,\lambda_{\mathrm{crit}}.$$
At $g = 5\times 10^{-3}$, the inflation factor is $(5\times 10^{-3})^{-4/5} = \mathbf{69.3145\times}$, shifting $\lambda_{\mathrm{crit}} = 14.285$ to $\lambda_{\mathrm{comp}} = 990.2$ (accounting for the $\mathcal{O}(10^3)$ scale of `arXiv:2608.26920v2` $\lambda = 612$ and `#7701` $\lambda \approx 2508\text{--}4366$ once order-unity normalization/step-matching factors are included).

---

## 2. Part (a): Model-Independent Large-$\lambda$ Inevitability, CMB Loop Obstruction, and Causal Drag Saturation

### 2.1 Five-Order-of-Magnitude $\alpha$-Attractor Scan

All rows below are printed verbatim by `verify_pc15575.py` Part 1 ($A_s = 2.2\times 10^{-9}$ at $N_{\mathrm{CMB}} = 55$, $V_{\mathrm{CW}}'$ evaluated at the renormalization point where $[\ln(m_\chi^2/\mu^2) - 1] = 1$):

| $\alpha$ | Band ($N_\star$) | $\phi_\star$ ($M_{\mathrm{Pl}}$) | $\Delta_{\mathcal{R},\mathrm{SR}}$ | $\lambda_{\mathrm{crit}}$ | $\lambda_{\mathrm{comp}}$ ($g=5\times 10^{-3}$) | $V_{\mathrm{CW}}'(\phi_{\mathrm{CMB}})/\vert V'(\phi_{\mathrm{CMB}})\vert$ | $m_\chi(\phi_{\mathrm{CMB}})/H_{\mathrm{CMB}}$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| $0.001$ | PTA (36.58) | 0.445 | $3.120\times 10^{-5}$ | 14.512 | 1005.9 | $5.774\times 10^{10}$ | $2.899\times 10^5$ |
| $0.01$ | PTA (36.58) | 1.125 | $3.122\times 10^{-5}$ | 14.514 | 1006.1 | $5.772\times 10^{10}$ | $2.899\times 10^5$ |
| $1/6$ | PTA (36.58) | 3.191 | $3.127\times 10^{-5}$ | 14.523 | 1006.7 | $5.758\times 10^{10}$ | $2.896\times 10^5$ |
| $1$ | PTA (36.58) | 5.647 | $3.131\times 10^{-5}$ | 14.531 | 1007.2 | $5.710\times 10^{10}$ | $2.888\times 10^5$ |
| $10$ | PTA (36.58) | 9.559 | $3.133\times 10^{-5}$ | 14.536 | 1007.5 | $5.364\times 10^{10}$ | $2.828\times 10^5$ |
| $100$ | PTA (36.58) | 11.725 | $3.134\times 10^{-5}$ | 14.536 | 1007.6 | $4.597\times 10^{10}$ | $2.686\times 10^5$ |
| $0.001$ | LISA (23.27) | 0.427 | $1.986\times 10^{-5}$ | 12.112 | 839.5 | $3.772\times 10^{11}$ | $5.585\times 10^5$ |
| $0.01$ | LISA (23.27) | 1.070 | $1.988\times 10^{-5}$ | 12.118 | 840.0 | $3.769\times 10^{11}$ | $5.583\times 10^5$ |
| $1/6$ | LISA (23.27) | 2.968 | $1.997\times 10^{-5}$ | 12.138 | 841.4 | $3.747\times 10^{11}$ | $5.571\times 10^5$ |
| $1$ | LISA (23.27) | 5.114 | $2.004\times 10^{-5}$ | 12.156 | 842.6 | $3.672\times 10^{11}$ | $5.532\times 10^5$ |
| $10$ | LISA (23.27) | 8.155 | $2.008\times 10^{-5}$ | 12.166 | 843.3 | $3.174\times 10^{11}$ | $5.269\times 10^5$ |
| $100$ | LISA (23.27) | 9.510 | $2.009\times 10^{-5}$ | 12.168 | 843.4 | $2.317\times 10^{11}$ | $4.744\times 10^5$ |
| $1/6$ | Late (10.00) | 2.556 | $8.702\times 10^{-6}$ | 8.707 | 603.5 | $1.470\times 10^{12}$ | $9.286\times 10^5$ |
| $1/6$ | Early (50.00) | 3.346 | $4.266\times 10^{-5}$ | 16.445 | 1139.9 | $9.459\times 10^{8}$ | $7.211\times 10^4$ |

The 1-loop Coleman–Weinberg potential induced by the heavy spectator is
$$V_{\mathrm{CW}}(\phi) = \frac{\lambda^2(\phi-\phi_\star)^4}{64\pi^2}\left[\ln\!\left(\frac{\lambda(\phi-\phi_\star)^2}{\mu^2}\right) - \frac{3}{2}\right], \qquad V_{\mathrm{CW}}'(\phi) = \frac{\lambda^2(\phi-\phi_\star)^3}{16\pi^2}\left[\ln\!\left(\frac{\lambda(\phi-\phi_\star)^2}{\mu^2}\right) - 1\right].$$
Setting the renormalization scale $\mu$ so that $[\ln(m_\chi^2/\mu^2) - 1] = 1$ (generic $\mathcal{O}(1)$ logarithm; note that the exact point $\ln = 1$ would instead give $V_{\mathrm{CW}}' = 0$), the loop slope overwhelms the tree-level $\alpha$-attractor slope by $>4.597\times 10^{10}$ (PTA) and $>2.317\times 10^{11}$ (LISA) across all $\alpha \in [10^{-3}, 100]$.

### 2.2 Causal Non-Relativistic Drag Saturation (Spatially Flat Gauge)

Consider a post-burst non-relativistic spectator fluid with $\rho_\chi(\tau) = \sqrt{\lambda}\vert\bar{\phi}(\tau) - \phi_\star\vert\,n_{\chi,\star} e^{-3\tau}$ and $P_\chi = 0$. The total Hubble slow-roll parameter satisfies $\epsilon_H/\epsilon_{\mathrm{SR}} = u(\tau)^2 + 3B e^{-3\tau}x(\tau)$. At exact turnaround ($B = e$, $u(1/3) = 0$):
$$\frac{\epsilon_\chi(\tau = 1/3)}{\epsilon_{\mathrm{SR}}} = 3 e\cdot e^{-1}\left[\frac{1}{3} - \frac{e}{3}(1 - 2e^{-1})\right] = 3 - e = 0.281718171541 > 0,$$
and the global minimum is $\min_\tau(\epsilon_H/\epsilon_{\mathrm{SR}}) = 0.18373$ (at $\tau = 0.5485$).

In spatially flat gauge, perturbing the causal drag force $F_{\mathrm{drag}}(t, \mathbf{x}) = \sqrt{\lambda}\,n_{\chi,\star}(\mathbf{x})\,e^{-3H_\star(t - t_\star(\mathbf{x}))}$ with $\delta t_\star(\mathbf{x}) = -\delta\phi(t_\star, \mathbf{x})/\dot{\bar{\phi}}_0$ yields
$$\delta\phi_k''(\tau) + 3\delta\phi_k'(\tau) + k^2 e^{-2\tau}\delta\phi_k(\tau) = \left[9B\,\delta\phi_k(0) - \frac{9}{2}B\,\delta\phi_k'(0^-)\right]e^{-3\tau},$$
with junction condition $\delta\phi_k'(0^+) = \delta\phi_k'(0^-) - 3B\,\delta\phi_k(0)$. Here:
- The first term ($+9B\,\delta\phi_k(0)$) is the crossing-time shift at fixed $n_{\chi,\star}$.
- The second term ($-\frac{9}{2}B\,\delta\phi_k'(0^-)$) is the local Landau–Zener rate perturbation $\delta n_{\chi,\star}/n_{\chi,\star} = \frac{3}{2}\,\delta\dot{\phi}(0^-)/\dot{\bar{\phi}}_0$ (since $n_{\chi,\star} \propto \omega_-^3 \propto \vert\dot{\bar{\phi}}\vert^{3/2}$).
- **Explicit model boundary:** This linear ODE omits spectator peculiar-velocity perturbations $\delta\mathbf{v}_\chi$, metric lapse/shift perturbations ($\delta N, \partial_i B$), and finite-duration relativistic burst corrections; it is **not** a complete two-fluid Einstein–Boltzmann calculation.

By contrast, replacing the causal fluid with a fictitious static potential $V_{\mathrm{eff}}(\phi)$ places $\delta\phi_k(\tau)/u(\tau)$ on the right-hand side, generating a spurious negative mass-squared diverging as $u(\tau) \to g_{\min} \to 0$. All numbers below come verbatim from `verify_pc15575.py` Part 3:

| $g_{\min}$ | $B = e(1-g_{\min})$ | Static $V_{\mathrm{eff}}$ Peak | Causal Fixed-$n_{\chi,\star}$ Peak | $k_{\mathrm{pk},0}$ | Causal $+\delta n_{\chi,\star}$ Peak | $k_{\mathrm{pk},1}$ | IR ($k=0.05$, $+\delta n$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.500 | 1.3591 | $1.467\times 10^{1}$ | 2.5978 | 6.447 | 14.2882 | 4.594 | 1.00367 |
| 0.200 | 2.1746 | $3.779\times 10^{2}$ | 4.7313 | 6.093 | 39.9054 | 4.342 | 1.00587 |
| 0.100 | 2.4465 | $3.773\times 10^{3}$ | 5.7373 | 6.093 | 51.6876 | 4.104 | 1.00661 |
| 0.050 | 2.5824 | $3.458\times 10^{4}$ | 6.3397 | 5.759 | 58.2380 | 4.104 | 1.00697 |
| 0.010 | 2.6911 | $5.027\times 10^{6}$ | 6.8801 | 5.759 | 63.7613 | 4.104 | 1.00727 |
| 0.005 | 2.7047 | $4.121\times 10^{7}$ | 6.9494 | 5.759 | 64.4694 | 4.104 | 1.00731 |
| 0.000 | 2.7183 | singular | **7.0191** | 5.759 | **65.1814** | 4.104 | 1.00734 |

Fitting the static-$V_{\mathrm{eff}}$ column for $g_{\min} \le 0.1$ yields $\mathcal{P}_{\mathrm{static}}/\mathcal{P}_{\mathrm{SR}} \sim 3.080\,g_{\min}^{-3.102}$, whereas including $\delta n_{\chi,\star}$ raises the causal peak by $9.3\times$ relative to fixed-$n_{\chi,\star}$ (from $7.0191$ to $65.1814$, UV check $k = 80 \to 1.0677$) while still remaining **six orders of magnitude below** the static artifact at $g_{\min} = 5\times 10^{-3}$ and finite at $g_{\min} = 0$.

### 2.3 Bare 1-Loop Schwinger–Keldysh Rescattering Ceiling

The genuine 1-loop rescattering channel ($\chi\chi \to \delta\phi$, Barnaby et al. 2009 [arXiv:0902.0615]; Barnaby & Huang 2009 [arXiv:0909.0751]) scales as
$$\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}}(x) = \frac{1 + 2^{-3/2}}{8\pi^5}\,\sqrt{2\pi\,\Delta_{\mathcal{R},\mathrm{SR}}}\,\lambda^{7/4}\,F_{\mathrm{IR}}(x), \qquad F_{\mathrm{IR}}(x) = \frac{(\mathrm{Si}(x) - \sin x)^2}{x^3},$$
with $F_{\mathrm{IR},\max} = 0.112027$ at $x_{\mathrm{pk}} = 3.3476$. Evaluating at exact coupled turnaround gives (`verify_pc15575.py` Part 4):
- Reference ($\Delta_{\mathcal{R},\mathrm{SR}} = 3.000\times 10^{-5}$, $\lambda_{\mathrm{turn}} = 14.565$): $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 9.2338\times 10^{-5}$ (at $\lambda = 14.940$: $9.6544\times 10^{-5}$).
- PTA ($\Delta_{\mathcal{R},\mathrm{SR}} = 3.127\times 10^{-5}$, $\lambda_{\mathrm{turn}} = 14.825$): $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 9.7234\times 10^{-5}$.
- LISA ($\Delta_{\mathcal{R},\mathrm{SR}} = 1.997\times 10^{-5}$, $\lambda_{\mathrm{turn}} = 12.359$): $\mathcal{P}_{\mathcal{R}}^{\mathrm{resc}} = 5.6520\times 10^{-5}$.

![Figure 1: Exact continuous coupling threshold, alpha-invariance, CMB loop obstruction, and causal saturation vs static V_eff artifact](assets/fig1_pc15575_coupling_and_saturation.png)

---

## 3. Part (b): Beyond-Mean-Field Quantum Breakdown ($\frac{1}{4!}$ Normalization)

We adopt the **single consistent $\frac{1}{4!}$ normalization** throughout Section 3:
$$\mathcal{L}_{\mathrm{int}} = -\frac{1}{2}\lambda(\phi-\phi_\star)^2\sum_{a=1}^{N_\chi}\chi_a^2 - \frac{1}{4!}\lambda_\chi\left(\sum_{a=1}^{N_\chi}\chi_a^2\right)^2 - \frac{1}{4!}\lambda_\phi\phi^4.$$

### 3.1 Exact 1-Loop RG Flow and Landau-Pole Collapse

The exact 1-loop RG $\beta$-functions in $\frac{1}{4!}$ normalization ($t \equiv \ln(\mu/\mu_0)$) are:
$$16\pi^2\beta_\lambda = 8\lambda^2 + \lambda\lambda_\phi + \frac{N_\chi + 2}{3}\lambda\lambda_\chi, \qquad 16\pi^2\beta_{\lambda_\chi} = 12\lambda^2 + \frac{N_\chi + 8}{3}\lambda_\chi^2, \qquad 16\pi^2\beta_{\lambda_\phi} = 12N_\chi\lambda^2 + 3\lambda_\phi^2.$$
As an exact symmetry check, at the $O(N_\chi+1)$-symmetric point $\lambda_\chi = \lambda_\phi = 6\lambda = \tilde{\lambda}$, all three equations collapse identically to $16\pi^2\beta_{\tilde{\lambda}} = \frac{N_\chi + 9}{3}\tilde{\lambda}^2$ (verified to `5.55e-17` for $N_\chi \in \{1, 4, 8\}$ in `verify_pc15575.py` Part 5a). Integrating from $\lambda_\chi(\mu_0) = \lambda_\phi(\mu_0) = 0$ for $N_\chi = 1$ gives:

| Bare $\lambda(\mu_0)$ | $\lambda_\chi^{\mathrm{RG}} = \frac{3\lambda^2}{4\pi^2}$ | Unitarity $t_{\mathrm{unit}}$ | Landau Pole $t_{\mathrm{pole}}$ | Cutoff Ratio $\Lambda_{\mathrm{LP}}/\mu_0$ |
|---:|---:|---:|---:|---:|
| $10^{-6}$ | $7.599\times 10^{-14}$ | $\infty$ | $\infty$ | $\infty$ |
| 1.00 | 0.07599 | 15.9347 | 16.77832 | $1.935\times 10^7$ |
| 5.00 | 1.900 | 2.6910 | 3.35566 | 28.66 |
| 10.00 | 7.599 | 1.0758 | 1.67783 | 5.354 |
| 12.70 | 12.26 | 0.7075 | 1.32113 | 3.748 |
| **14.94** | **16.96** | **0.5000** | **1.12304** | **3.074** |
| 30.00 | 68.39 | 0.0000 | 0.55927 | 1.749 |
| 100.00 | 759.9 | 0.0000 | 0.16778 | 1.183 |
| **612.00** | **$2.846\times 10^4$** | **0.0000** | **0.02741** | **1.028** |
| **2500.00** | **$4.749\times 10^5$** | **0.0000** | **0.00671** | **1.007** |
| 5000.00 | $1.900\times 10^6$ | 0.0000 | 0.00335 | 1.003 |

### 3.2 Consistent $\frac{1}{4!}$ Hartree–Bogoliubov Screening and 2PI Sunset Rate

In $\frac{1}{4!}$ normalization ($N_\chi = 1$), the self-consistent Hartree mass gap is $\Sigma(s) = \frac{1}{2}\lambda_\chi^{\mathrm{RG}} I_{\chi^2}(s)$. At the crossing point, the exact algebraic gap equation (with **no** ad hoc $+1.0$ regulator in the denominator) is
$$y = \frac{1}{2}\lambda_\chi^{\mathrm{RG}}\,I_{\mathrm{gap}}(y), \qquad I_{\mathrm{gap}}(y) = \frac{1}{2\pi^2}\int_0^\infty \frac{q^2\,e^{-\pi(q^2 + y)}}{\sqrt{q^2 + y}}\,dq, \qquad \frac{n_{\chi,\mathrm{Hartree}}}{n_{\chi,\mathrm{LZ}}} = e^{-\pi y}.$$
We cross-check this against a unitary $SU(1,1)$ midpoint real-time Hartree–Bogoliubov solver (preserving Wronskian normalization to $\le 6.1\times 10^{-15}$, normalized against $n_{\mathrm{free}}$ on the identical grid) and evaluate the $\frac{1}{4!}$-norm $2\to 2$ sunset scattering rate at $s = 4\omega_-^2$ ($\sigma_{2\to 2} = \frac{(\lambda_\chi^{\mathrm{RG}})^2}{32\pi s}\cdot\frac{1}{2}$ for identical final states):
$$\frac{\Gamma_{\mathrm{2PI}}}{H_\star} = \frac{(\lambda_\chi^{\mathrm{RG}})^2}{256\pi}\,\frac{\kappa_H}{(2\pi)^3}.$$
All rows below come verbatim from `verify_pc15575.py` Part 5b–d:

| $\lambda$ | Alg. Gap $y_{\mathrm{alg}}$ | Alg. $e^{-\pi y}$ | RT $SU(1,1)$ $\Sigma_{\max}$ | RT $n_H/n_0$ | RT Rel. Res. | Wronskian Err. | 2PI $\Gamma_{\mathrm{2PI}}/H_\star$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 0.0003 | 0.99904 | 0.00016 | 0.9997 | $1.55\times 10^{-4}$ | $5.6\times 10^{-15}$ | $2.108\times 10^{-6}$ |
| 5.00 | 0.0072 | 0.97770 | 0.00350 | 0.9937 | $1.73\times 10^{-4}$ | $6.0\times 10^{-15}$ | $1.970\times 10^{-3}$ |
| 10.00 | 0.0254 | 0.92324 | 0.01381 | 0.9773 | $1.59\times 10^{-4}$ | $5.3\times 10^{-15}$ | $3.749\times 10^{-2}$ |
| **14.94** | **0.0495** | **0.85599** | **0.03020** | **0.9545** | $1.47\times 10^{-4}$ | $5.3\times 10^{-15}$ | **0.2065** |
| 30.00 | 0.1330 | 0.65844 | 0.11199 | 0.8702 | $1.55\times 10^{-4}$ | $5.4\times 10^{-15}$ | **3.997** |
| 100.00 | 0.4340 | 0.25582 | 1.02587 | 0.9298* | $3.49\times 10^{-4}$ | $6.1\times 10^{-15}$ | **$6.667\times 10^2$** |
| **612.00** | **1.1665** | **0.02562** | div. | div. | — | — | **$1.471\times 10^6$** |
| **2500.00** | **1.8561** | **0.00294** | div. | div. | — | — | **$5.824\times 10^8$** |
| 5000.00 | 2.2172 | 0.00094 | div. | div. | — | — | $1.108\times 10^{10}$ |

*\*Note:* At $\lambda = 100$ ($\lambda_\chi^{\mathrm{RG}} = 759.9$), the real-time Hartree gap jumps to $\Sigma_{\max} = 1.026$, driving secondary non-adiabatic oscillation inside the 1-loop truncation precisely where both $\Gamma_{\mathrm{2PI}}/H_\star = 666.7$ and $\Lambda_{\mathrm{LP}}/\mu_0 = 1.183$ signal non-perturbative breakdown.

---

## 4. Constructive Perturbative Escape: Localized Tachyonic Window

Adding a localized tachyonic mass term $m_\chi^2(\phi) = \lambda(\phi - \phi_\star)^2 - \mu_\chi^2$ (equivalently $-\frac{1}{2}\xi R\chi^2$ with $M_{\mathrm{tach}} \equiv \mu_\chi/H_\star = \sqrt{12\xi}$) decouples burst strength from $\lambda$. Here we explicitly distinguish the **half-width** $\tau_w$ (where $m_\chi^2 = 0$ at $\tau = \pm\tau_w$) from the **full tachyonic duration** $\Delta N_{\mathrm{full}}$:
$$\tau_w \equiv \frac{2\pi\,\Delta_{\mathcal{R},\mathrm{SR}}\,M_{\mathrm{tach}}}{\sqrt{\lambda}}, \qquad \Delta N_{\mathrm{full}} = 2\tau_w = \frac{4\pi\,\Delta_{\mathcal{R},\mathrm{SR}}\,M_{\mathrm{tach}}}{\sqrt{\lambda}}.$$
Evaluated at the **LISA-band slow-roll amplitude** $\Delta_{\mathcal{R},\mathrm{SR}} = 2.0\times 10^{-5}$ ($N_\star = 23.27$ on the $\alpha = 1/6$ T-model), exact de Sitter mode integration yields (`verify_pc15575.py` Part 6):

| $\lambda$ | $M_{\mathrm{tach}}$ | $\xi$ | Half-width $\tau_w$ | Full $\Delta N_{\mathrm{full}}$ | $\max\vert\beta_p\vert^2$ | $n_\chi/H_\star^3$ | $B$ ($N_\chi = 1$) | $\mathcal{P}_{\mathcal{R}}^{\mathrm{env}}$ | Wronskian Err. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1.0\times 10^{-6}$ | 4.50 | 1.688 | 0.5655 | 1.1310 | $7.121\times 10^3$ | $5.349\times 10^2$ | $2.241\times 10^{-5}$ | $2.080\times 10^{-10}$ | $9.22\times 10^{-8}$ |
| $1.0\times 10^{-6}$ | 5.50 | 2.521 | 0.6912 | 1.3823 | $3.755\times 10^5$ | $2.307\times 10^4$ | $9.663\times 10^{-4}$ | $4.737\times 10^{-7}$ | $1.95\times 10^{-7}$ |
| $1.0\times 10^{-6}$ | 6.20 | 3.203 | 0.7791 | 1.5582 | $9.498\times 10^6$ | $4.994\times 10^5$ | $2.092\times 10^{-2}$ | $2.598\times 10^{-4}$ | $3.13\times 10^{-7}$ |
| $1.0\times 10^{-6}$ | 6.80 | 3.853 | 0.8545 | 1.7090 | $2.049\times 10^8$ | $9.339\times 10^6$ | $3.912\times 10^{-1}$ | $1.050\times 10^{-1}$ | $3.29\times 10^{-6}$ |
| $5.0\times 10^{-7}$ | 5.00 | 2.083 | 0.8886 | 1.7772 | $4.042\times 10^6$ | $1.117\times 10^5$ | $3.308\times 10^{-3}$ | $1.166\times 10^{-5}$ | $5.43\times 10^{-7}$ |
| **$5.0\times 10^{-7}$** | **5.60** | **2.613** | **0.9952** | **1.9904** | **$1.412\times 10^8$** | **$3.135\times 10^6$** | **$9.284\times 10^{-2}$** | **$1.148\times 10^{-2}$** | **$2.74\times 10^{-6}$** |
| $1.0\times 10^{-5}$ | 8.50 | 6.021 | 0.3378 | 0.6756 | $1.084\times 10^4$ | $5.119\times 10^3$ | $6.781\times 10^{-4}$ | $3.353\times 10^{-8}$ | $2.90\times 10^{-8}$ |
| $1.0\times 10^{-5}$ | 9.50 | 7.521 | 0.3775 | 0.7550 | $1.028\times 10^5$ | $4.659\times 10^4$ | $6.172\times 10^{-3}$ | $2.893\times 10^{-6}$ | $3.91\times 10^{-8}$ |

**Global stability verification** at the benchmark ($\lambda = 5\times 10^{-7}$, $M_{\mathrm{tach}}^2 = 31.36$, $\alpha = 1/6$ T-model):
- At $\phi_{\mathrm{CMB}} = 3.393\,M_{\mathrm{Pl}}$: $\lambda(\phi_{\mathrm{CMB}}-\phi_\star)^2/H_\star^2 = 1.286\times 10^4 \gg 31.36$ (and CMB CW slope ratio $= 6.358\times 10^{-4} \ll 1$).
- At $\phi_{\mathrm{end}} = 0.881\,M_{\mathrm{Pl}}$: $\lambda(\phi_\star - \phi_{\mathrm{end}})^2/H_\star^2 = 3.093\times 10^5 \gg 31.36$.

![Figure 2: Exact 4!-norm 1-loop RG Landau pole, Hartree screening & 2PI sunset rate, and localized tachyonic-window escape](assets/fig2_pc15575_quantum_control_and_escape.png)

---

## 5. Reproducibility and Verification

Every table and assertion in this report is reproduced verbatim by `verify_pc15575.py` (`check_output.txt`: **15/15 PASS, 34.34 s, `EXIT=0`**), and both figures are reproduced by `generate_figures_pc15575.py`.

---

## References

1. K. D. Lozanov, X. Pritchard, and M. Sasaki, *Bumpy inflation from explosive particle production*, arXiv:2608.26920v2 (2026).
2. N. Barnaby, Z. Huang, L. Kofman, and D. Pogosyan, *Cosmological Fluctuations from Infra-Red Cascading During Inflation*, Phys. Rev. D **80**, 043501 (2009), arXiv:0902.0615, doi:10.1103/PhysRevD.80.043501.
3. N. Barnaby and Z. Huang, *Particle Production During Inflation: Observational Constraints and Signatures*, Phys. Rev. D **80**, 126018 (2009), arXiv:0909.0751, doi:10.1103/PhysRevD.80.126018.
4. N. Barnaby, *On Features and Nongaussianity from Inflationary Particle Production*, Phys. Rev. D **82**, 106009 (2010), arXiv:1006.4615, doi:10.1103/PhysRevD.82.106009.
5. A. E. Romano and M. Sasaki, *Effects of particle production during inflation*, Phys. Rev. D **78**, 103522 (2008), arXiv:0809.5142, doi:10.1103/PhysRevD.78.103522.
6. S. Enomoto, O. Fuksińska, and Z. Lalak, *Influence of interactions on particle production induced by time-varying mass*, JHEP **03** (2015) 113, arXiv:1412.7442, doi:10.1007/JHEP03(2015)113.
7. J. J. M. Carrasco, R. Kallosh, and A. Linde, *$\alpha$-Attractors: Planck, LHC and Dark Energy*, arXiv:1506.01708 (2015); R. Kallosh and A. Linde, *Cosmological Attractors and Asymptotic Freedom of the Inflaton Field*, JCAP **06** (2016) 047, arXiv:1604.00444, doi:10.1088/1475-7516/2016/06/047.
8. D. Frolovsky and S. V. Ketov, *One-loop corrections to the E-type $\alpha$-attractor models of inflation*, Phys. Rev. D **111**, 083533 (2025), arXiv:2502.00628, doi:10.1103/PhysRevD.111.083533.
9. G. Franciolini, A. J. Iovino, M. Taoso, and A. Urbano, *One loop to rule them all: Perturbativity in the presence of ultra slow-roll dynamics*, Phys. Rev. D **109**, 123550 (2023), arXiv:2305.03491, doi:10.1103/PhysRevD.109.123550.
10. J. L. Cook and L. Sorbo, *Particle production during inflation and gravitational waves detectable by ground-based interferometers*, Phys. Rev. D **85**, 023534 (2011), arXiv:1109.0022, doi:10.1103/PhysRevD.85.023534.
