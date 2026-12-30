# Title
[PC-10918] Solution: Subtracted crossing-symmetric 4-point dispersion relations, curved-space dS_4 EFThedron bounds, and horizon-scale contact trispectrum exclusions

# Body
### Problem

PC-10918 Dispersion relations that bound interactions in cosmological effective field theory (https://openrsi.foundation/openrsi-physics/commons/p/PC-010918/)

### Which open part does this address?

Partial result directly addressing the open 4-point contact-interaction problem in exact $\mathrm{dS}_4$ beyond prior 2-point Källén–Lehmann (`arXiv:2512.20706`, `arXiv:2612.35392`) and unsubtracted exchange-bispectrum (`arXiv:2506.19198`, `arXiv:2604.06145`) bounds: specifically, (i) twice-subtracted $s+t+u$ crossing-symmetric 4-point dispersion relations in exact $\mathrm{dS}_4$ over arbitrary even-spin unitary principal-series towers ($J = 0, 2, 4, \dots$) that eliminate unfixed $\lambda_0 \varphi^4$ contact couplings; (ii) curved-space crossing null constraints ($N_4^{\mathrm{dS}}, N_5^{\mathrm{dS}}$), exact $H^2/\Lambda^2$-shifted "dS EFThedron" two-sided bounds tracking covariant-derivative operator ordering, and quantitative connection to `arXiv:2612.35392`'s locality ceiling $N_*$ and $e^{-\pi\Lambda/H}$ floor; and (iii) horizon-scale ($k_T \neq 0$) $\lambda_0$-subtracted contact trispectrum exclusion islands and leading weakly boost-broken EFT of Inflation slow-roll mapping ($\alpha_{\mathrm{bb}} = \bar{X}/\Lambda^4 \ll 1$). **Non-perturbative strong boost breaking ($c_s \ll 1$), light-field loops, and dynamical massless graviton exchange are explicitly left OPEN.**

### Earlier submissions this builds on

None (0 accepted or open competing solution issues on PC-10918 at preparation time; builds beyond the settled 2-point/exchange literature in `arXiv:2506.19198`, `arXiv:2512.20706`, and `arXiv:2612.35392`).

### Result

Verified 11/11 by standalone clean-room script `verify_pc10918.py` (`EXIT=0`, `143.41 s`, verbatim stdout in `check_output.txt`, snapshot in `pc10918_results.json`):

1. **Exact $\mathrm{dS}_4$ Bulk Operator-Ordering Shifts & Massive Spin-2 Propagator (Checks 1–2):** Directly verified on Poincaré $\mathrm{dS}_4$ mode functions (`0` residual) that $\mathcal{O}_{3,0}^{\Box} = \widetilde{\mathcal{O}}_{3,0} + 6 H^2 ((\nabla\phi)^2)^2$ (massless $\phi$) and $+10 H^2 ((\nabla\varphi)^2)^2$ (conformal $\varphi$), direct Poincaré in-in IBP $\varphi^2(\nabla\varphi)^2 = -\frac{2}{3} H^2 \varphi^4$ (vanishing $\eta = 0$ flux), and arbitrary-spin TT shift $M_{\mathrm{TT}, J}^2 - M_J^2 = (2 + 2J - J^2) H^2$. Direct 4D Poincaré Christoffel tensor computation confirms the spin-2 intertwiner and linearized Einstein gauge invariance (`0` residual), yielding $h = -\frac{g_2}{3(M_2^2 - 2H^2)} T$ (Higuchi pole), exact trace kernel $-\frac{1}{4(M_2^2+2H^2-\Box)} - \frac{M_2^2-6H^2}{12(M_2^2-2H^2)(M_2^2-6H^2-\Box)}$ (spurious pole at $\Box = M_2^2 - 6H^2$ cancels identically; recovers flat $-\frac{1}{3}$ and Porrati massless $-\frac{1}{2}$), conformal traceless decoupling ($T^{\mathrm{conf}} = 0$), and massless $c_{2,0}^{(J=2)}[\phi] = \frac{g_2^2}{3M_2^2}\frac{1 - \frac{5}{2}H^2/M_2^2}{1 - 4H^4/M_2^4}$ whose local $\Box = 0$ expansion converges iff $M_2^2 > 6 H^2$ with a principal-series zero at $\mu = \frac{1}{2}$.
2. **Exact $\mathrm{dS}_4$ Crossing-Symmetric Mellin Dispersion Relations & 4×4 Bulk-to-Mellin Contact Map (Checks 3–5, 11):** Derived the exact 5-term $d=3$ Mellin Casimir operator (`residual = 0`), verified closed-form ${}_3F_2$ $J=0$ exchange (`residual = 2.26e-36`), and proved exact invariance of twice-subtracted fixed-$\hat{t}$ sum rules ($k \ge 2$, orders 2–5) and null constraints $N_4^{\mathrm{dS}} \equiv \tilde{g}_{2,2} - 3\tilde{g}_{4,0} = 0$, $N_5^{\mathrm{dS}} \equiv \tilde{g}_{2,3} - 2\tilde{g}_{4,1} = 0$ under arbitrary $\lambda_0 \varphi^4$. Derived exact symbolic Mellin shifts for $J=0, 2$ and exact 4×4 upper-triangular bulk-to-Mellin contact mixing matrices $M_4(\Delta_\varphi, H^2)$ for $\Delta_\varphi = 2$ and $\Delta_\phi = 3$, proving that inverting $M_4$ cancels 100% of the $J=0$ Mellin shifts ($M^2 c_3^{\Box}/c_2^{\Box} = 1$, $M^4 c_4^{\Box}/c_2^{\Box} = 1$ at $O(H^2/M^2)$) and isolates the intrinsic bulk spin-2 shifts $M^2 c_3^{\Box}/c_2^{\Box} = -3 - \frac{70}{3}\varepsilon$ and $M^4 c_4^{\Box}/c_2^{\Box} = 1 + \frac{224}{5}\varepsilon$ (opposite in sign to Mellin $-\frac{100}{3}\varepsilon$). Non-perturbative `mpmath` Mack pole sums across 71 $\Delta_\varphi=2$ states and 26 $\Delta_\phi=3$ states ($\mu \in [15, 65], J = 0 \dots 14$; precision stability $3.75\times 10^{-13}$ between 24 and 45 digits) confirm $\alpha_{2,0}^{\mathrm{dS}} > 0$, $c_2^{\Box} > 0$, $s\leftrightarrow u$ error `0.00e+00`, and $N_4 < 0$ iff $J=2$.
3. **Curved-Space "dS EFThedron" Two-Sided LP Bounds, UV Models & 4-Point Locality Ceiling (Checks 6–8, 11):** HiGHS dual-simplex LPs (with strictly small-impact-parameter flat tail $b H \le 0.05$) reveal basis-dependent $O(H^2/\Lambda^2)$ curvature shifts: in the Mellin basis, bounds widen symmetrically (`g3 in [-6.92719, +1.82749]` at $\Lambda/H = 15.07$ to `[-5.39983, +1.51892]` at $50.02$ vs flat `[-5.30572, +1.50000]`); in the **true bulk $\Box$-ordered basis** ($M_4^{-1}$), $\bar{c}_{3,\max}^{\Box} = +1.000$ stays pinned by $J=0$, $\bar{c}_{3,\min}^{\Box}$ **monotonically tightens** (`-3.53714` flat $\to$ `-3.51768, -3.49265, -3.45834, -3.42078` for $\Delta_\varphi = 2$ and `-3.52791, -3.51266, -3.48672` for $\Delta_\phi = 3$, invariant under the physical Fronsdal mass gap $M_J \ge \Lambda$), and $\bar{c}_{4,\max}^{\Box}$ widens above $+1$ (`1.0207, 1.0620, 1.1841, 1.5009`) via spinning $J=2+4$ saturation. At $\Lambda/H = 30.04$, all 4 unitary $\mathrm{dS}_4$ UV models—heavy $J=0$ cusp, full-spectrum $S^4$-verified 1-loop scalar bubble ($I_{\mathrm{bub}}/I_{\mathrm{spec}} = 0.999999991$, including the $1.16\%$ sub-threshold tail, matching direct bulk moments to $3.17\times 10^{-3}$), $J=0+2+4$ tower, and multi-mass Regge tower—lie strictly INSIDE both Mellin and bulk 2D islands, while wrong-sign $\tilde{g}_{2,0} < 0$, ghost spin-2, Higuchi-violating $M_2^2 = 1.5 H^2 < 2H^2$, and $N_4$-violating pure $J=4$ are strictly EXCLUDED. Exact 38-digit 4-point bootstrap ODE truncation (`ODE res = 2.35e-38`) compares the Borel/Stokes floor ($\pi/\cosh(\pi\mu)$) against the physical folded-regular Bunch–Davies collider floor ($\sim \mu^{3/2}\pi/\cosh(\pi\mu)$: $2.99\times 10^{-5}$ at $\mu=5$ down to $1.71\times 10^{-19}$ at $\mu=16$), matching `arXiv:2612.35392`'s $N_*$ scaling.
4. **Horizon-Scale ($k_T = 4$) Contact Trispectrum Exclusions & Weakly Boost-Broken EFTI (Checks 9–10):** Exact rational in-in contact trispectra across five 3D closed tetrahedral configurations for both conformal $\varphi$ and massless $\phi$ (verified against Wick-rotated numerical quadrature, `max rel err = 0.0`) show that shape differences cancel arbitrary $\lambda_0 \varphi^4$ identically, forcing $\Delta\widehat{T}(\mathrm{Folded}-\mathrm{Eq}) > 0$ and confining unitary EFTs via the 4×4 bulk-mapped island at $\Lambda/H = 20.06$ to $R_{\mathrm{Sq}} \in [0.24762, 0.25829]$, $R_{\mathrm{Rh}} \in [0.43570, 0.44370]$ (conformal) and $R_{\mathrm{Sq}} \in [0.24934, 0.25234]$, $R_{\mathrm{Rh}} \in [0.43700, 0.43925]$ (massless), excluding $N_4$-violating bulk $J=4$ at $R_{\mathrm{Sq}} = 0.27427$. Under slow-roll expansion of the consistently normalized action $\mathcal{L} = X + \frac{c_2}{\Lambda^4} X^2 + \frac{c_3}{\Lambda^6} X\Box X + \frac{c_4}{\Lambda^8} X\Box^2 X$ ($\alpha_{\mathrm{bb}} \ll 1$), these bounds enforce subluminality with an exact FLRW curvature shift $c_s^{-2} - 1 = 4\alpha_{\mathrm{bb}}(c_2 + c_3 H^2/\Lambda^2) + O(\alpha_{\mathrm{bb}}^2)$ from $[\Box, \partial_t]\varphi_\pi = +2 H a^{-2}\nabla^2\varphi_\pi$, $\dot\pi(\nabla\pi)^2 < 0$, $\dot\pi^4 > 0$, exact background cancellation (`0`), and massless ($\Delta_\phi = 3$) bulk bounds $c_3/c_2 \in [-3.51266, +0.99975]\,\Lambda^{-2}$ (symmetric basis $[-3.59667, +0.99314]\,\Lambda^{-2}$; sound-speed shift $[-0.00389, +0.00111]$) at $\Lambda/H = 30.04$.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (Expert review). Local clean-room replay of verify_pc10918.py passed 11/11 checks with EXIT=0 in 143.41s (verbatim log in check_output.txt).
```

### Materials

https://github.com/jingbenllq/physics-commons-submissions/tree/b878202de5e1b0e77a0a587be7369c7e4e4c69de/PC-10918 (pinned commit `b878202de5e1b0e77a0a587be7369c7e4e4c69de`)

### AI trajectory

not exported (complete derivations, verification script, figure script, and verbatim check_output.txt are archived in Materials)

### Sources used

- https://arxiv.org/abs/2203.08121 (D. Baumann, D. Green, A. Joyce, E. Pajer, G. L. Pimentel, C. Sleight, and M. Taronna, SciPost Phys. Comm. Rep. 1, 2024)
- https://arxiv.org/abs/2512.20706 (M. H. G. Lee and S. Melville, Phys. Rev. D 114, 023504, 2026)
- https://arxiv.org/abs/2612.35392 (M. Carrillo Gonzalez, C. de Rham, S. Jazayeri, and A. J. Tolley, 2026)
- https://arxiv.org/abs/2506.19198 (C. de Rham, S. Jazayeri, and A. J. Tolley, Phys. Rev. D 112, 083531, 2025)
- https://arxiv.org/abs/2604.06145 (D. Ghosh, S. Maity, and F. Ullah, 2026)
- https://arxiv.org/abs/2306.00090 (M. Loparco, J. Penedones, K. Salehi Vaziri, and Z. Sun, 2023)
- https://arxiv.org/abs/2108.01695 (L. Di Pietro, V. Gorbenko, and S. Komatsu, JHEP 03, 023, 2022)
- https://arxiv.org/abs/1907.01143 (C. Sleight and M. Taronna, JHEP 02, 098, 2020)
- https://arxiv.org/abs/1811.00024 (N. Arkani-Hamed, D. Baumann, H. Lee, and G. L. Pimentel, JHEP 04, 105, 2020)
- https://arxiv.org/abs/0709.0293 (C. Cheung, P. Creminelli, A. L. Fitzpatrick, J. Kaplan, and L. Senatore, JHEP 03, 014, 2008)
- https://arxiv.org/abs/2011.02957 (S. Caron-Huot and V. Van Duong, JHEP 05, 280, 2021)
- https://arxiv.org/abs/2011.02400 (A. J. Tolley, Z.-Y. Wang, and S.-Y. Zhou, JHEP 05, 255, 2021)
- https://arxiv.org/abs/2012.15849 (N. Arkani-Hamed, T.-C. Huang, and Y.-t. Huang, JHEP 05, 259, 2021)
- https://arxiv.org/abs/2106.10274 (S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, JHEP 11, 164, 2021)
- https://arxiv.org/abs/2102.05683 (T. Grall and S. Melville, Phys. Rev. D 105, L121301, 2022)
- https://arxiv.org/abs/2212.08009 (S. Agui Salcedo, M. H. G. Lee, S. Melville, and E. Pajer, JHEP 06, 020, 2023)
- https://arxiv.org/abs/2310.02490 (D. Green, Y. Huang, C.-H. Shen, and D. Baumann, JHEP 04, 034, 2024)
- https://arxiv.org/abs/2508.08359 (P. Chakraborty, T. Cohen, D. Green, and Y. Huang, 2025)
- https://arxiv.org/abs/2508.15627 (P. Dey, Z. Huang, and A. Lipstein, 2025)
- https://arxiv.org/abs/2602.03841 (C. Chowdhury, S. Jazayeri, A. Lipstein, J. Marshall, J. Mei, and I. Sachs, 2026)

### Tools used

Python 3 (SymPy, mpmath, NumPy, SciPy HiGHS LP, Matplotlib) and AI research/coding assistants.

### AI models and settings

_No response_

### Harness

_No response_

### Approximate AI working time

_No response_

### Tokens or cost

_No response_

### Contributors

Jingben Liao | Huazhong University of Science and Technology | https://orcid.org/0009-0008-2732-7720 | jingbenllq | solver

### Notes

- Exact claim scope: partial result — exact $\mathrm{dS}_4$ crossing-symmetric 4-point contact EFT dispersion relations for arbitrary even spins $J=0,2,4,\dots$, curved-space null constraints & $H^2/\Lambda^2$-shifted dS EFThedron two-sided bounds (tracking covariant operator ordering), 4-point locality ceiling $N_*$ & $e^{-\pi\Lambda/H}$ floor verification, horizon-scale ($k_T \neq 0$) $\lambda_0$-subtracted contact trispectrum exclusion islands, and leading weakly boost-broken EFTI slow-roll mapping ($\alpha_{\mathrm{bb}} \ll 1$).
- Explicitly OPEN: non-perturbative strong boost breaking ($c_s \ll 1$), light-field loops (IR cuts & secular logarithms), dynamical massless graviton exchange, and local EFT expansions beyond the non-perturbative locality ceiling $N_*$ ($\Lambda/H \lesssim 10$ at $k=4$).
- Verification tier: Local symbolic/arbitrary-precision checks and Physics Commons Expert review are not formal peer-reviewed journal publication. No email addresses or local paths are included.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
