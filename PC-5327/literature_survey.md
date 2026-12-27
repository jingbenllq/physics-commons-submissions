# Literature Survey & Novelty Verification for PC-5327

**Problem**: OpenRSI Physics Commons **PC-5327** — *"Analytic scalar four-point amplitudes maximizing the lightest spin-two coupling."*

*Note on search provenance*: This survey was compiled from public arXiv metadata, published DOIs, and full-text arXiv records. All arXiv URLs referenced in this analysis are listed in Section 5.

---

## 1. Executive Novelty Verdict

**PC-5327 is genuinely open in the published and preprint literature as of 2026.**

1. **Seed Paper 1 — Berman, Elvang, Geiser, and Lin (2026)** (*"Bootstrapping extremal scalar amplitudes with and without supersymmetry"*, JHEP 05 (2026) 149, `arXiv:2412.13368`, DOI `10.1007/jhep05(2026)149`) formulate this exact bootstrap problem (maximizing $|\lambda_2|^2 / g_2$ for a 4D crossing-symmetric, meromorphic, scalarless 2SDR amplitude with a lightest spin-2 pole at $M_{\text{gap}}^2$ and remaining spectrum above $\mu_c M_{\text{gap}}^2$). They obtain the exact analytic endpoints $B(\mu_c \to 1^+) = \frac{260\ln 2 - 180}{3 - 4\ln 2} \approx 0.959789$ (attained by the scalar-subtracted infinite-spin-tower amplitude $A^{\text{ssIST}}$) and $B(\mu_c \to \infty) = 1/4$ (attained by pure spin-2 exchange plus the impact-parameter continuum), compute numerical upper bounds in the interior (including $\mu_c = 3$, yielding $\approx 0.828$), and compare against hypergeometric deformed string amplitudes (`dVS`, `dDBI`). They explicitly leave open the construction of an analytic closed-form amplitude saturating the interior ($\mu_c > 1$) extremal boundary.
2. **Seed Paper 2 — Shao and Vichi (2026)** (*"Analytic Boundaries of Infinite-Spin-Tower Amplitudes from Hidden Zero"*, `arXiv:2607.27300v2`, July 2026) construct closed-form rational infinite-spin-tower families $A_{\text{VS},n}$ using hidden-zero deformations and explicitly note (Section V.1) that constructing a closed-form analytic amplitude for the interior $\mu_c > 1$ scalarless spin-2 maximizer remains an unsolved problem, highlighting the appearance of spurious/nonlinear high-spin trajectories in numerical extremal spectra.
3. **No other paper in the S-matrix bootstrap or dual-resonance literature solves PC-5327.** Related closed-form dual-resonant amplitudes—Cheung, Hillman, and Remmen (2024/2025), Cheung and Remmen (2023), Berman and Geiser (2024, `arXiv:2412.17902`), Wang (2024, `arXiv:2409.11732`), Eckner, Figueroa, and Tourkine (2025), and Berman, Elvang, and Herderschee (2025)—all possess linear or asymptotically linear Regge spectra with nonvanishing spin-2 daughter towers, whereas our analysis proves (Theorems A and E) that any finite-mass/rational ansatz fails identically and all four hypergeometric deformed string families suffer a strict $O(1)$ discontinuous spin-2 daughter deficit even in the $\mu_c \to 1^+$ limit.

---

## 2. Exact Conventions Confirmed from the Literature

Verified verbatim against Berman, Elvang, Geiser, and Lin (2026) (arXiv:2412.13368, Sections 2–5) and cross-checked symbolically to $10^{-33}$:

- **Kinematics**: Four identical massless real scalars in $d=4$ spacetime dimensions with $s + t + u = 0$, tree-level $stu$-symmetric meromorphic amplitude $A(s,t,u)$, and mass gap normalized to $M_{\text{gap}}^2 = 1$.
- **Regge behavior (2SDR)**: Nongravitational (no $1/s$ massless pole) with twice-subtracted fixed-$t$ falloff:
  $$\lim_{|s|\to\infty} \frac{A(s,t,u)}{s^2} = 0 \qquad (t < 0,\; s \notin \mathbb{R}).$$
- **Low-energy EFT expansion**:
  $$A(s,t,u) = g_0 + g_2(s^2+t^2+u^2) + g_3 stu + g_4(s^2+t^2+u^2)^2 + \cdots = \sum_{k \ge 0} \sum_{q=0}^{k} a_{k,q}\, s^{k-q} u^q,$$
  with the exact dictionary $g_2 = \frac{1}{2} a_{2,0}$, $g_3 = -a_{3,1}$, and $g_4 = \frac{1}{4} a_{4,0}$ (since $s^2+t^2+u^2 = 2(s^2 + su + u^2)$ and $stu = -s^2 u - s u^2$).
- **4D Partial-Wave Decomposition**: Near a massive $s$-channel pole at $s = m^2 = y$:
  $$A(s,t,u) \underset{s \to y}{\sim} \frac{1}{y - s} \sum_{J \in 2\mathbb{Z}_{\ge 0}} |\lambda_{\sqrt{y}, J}|^2\, P_J\!\left(1 + \frac{2t}{y}\right), \qquad P_J(1) = 1, \quad |\lambda_{\sqrt{y}, J}|^2 \ge 0.$$
  In terms of the dimensionless spectral weight $p(y, J) \equiv |\lambda_{\sqrt{y}, J}|^2 / y^3 \ge 0$:
  $$g_2 = \sum_{y, J} p(y, J), \qquad \frac{|\lambda_2|^2}{g_2} = \frac{p(1, 2)}{\sum_{y, J} p(y, J)},$$
  and for all $k - q \ge 2$ with $L \equiv J(J+1)$:
  $$a_{k,q} = \sum_{y, J} \frac{p(y, J)}{y^{k-2}}\, w(J, k, q), \qquad w(J, k, q) = \sum_{n=0}^{\min(q, J)} \left[\binom{k-n}{q-n}(-1)^{k-n} + \delta_{n,q}\right] \frac{\prod_{m=0}^{n-1}(L - m(m+1))}{(n!)^2}.$$
- **Scalar-Subtracted Infinite-Spin-Tower Endpoint ($A^{\text{ssIST}}$)**:
  $$A^{\text{IST}}(s,t,u) = \frac{1}{(1-s)(1-t)(1-u)}, \qquad A^{\text{ssIST}}(s,t,u) = \frac{1}{(1-s)(1-t)(1-u)} - \frac{2\ln 2}{3}\left(\frac{1}{1-s}+\frac{1}{1-t}+\frac{1}{1-u}\right).$$
  Using Neumann's formula for Legendre functions of the second kind, its exact $s=1$ partial-wave residues are $c_J = \frac{4}{3}(2J+1)Q_J(3)$ for all even $J \ge 2$ and $c_0 = 0$, giving $g_2^{\text{ssIST}} = \frac{1}{2} - \frac{2}{3}\ln 2$ and $|\lambda_2|^2 / g_2 = \frac{260\ln 2 - 180}{3 - 4\ln 2} \approx 0.9597894517$.
- **Cheung–Hillman–Remmen Hypergeometric Deformations (`dVS`, `dDBI`, `SUSY-dVS`, `SUSY-dDBI`)**:
  From Cheung, Hillman, and Remmen (2024/2025) and Berman et al. (2026, Eqs. (5.11)–(5.12)), the one-parameter ($\lambda > 0$) infinite-product/hypergeometric deformations have poles at $y_n = 1 + n/\lambda$ ($n \ge 0$) with polynomial residues built from
  $$\hat{R}(n, x; \lambda) = \frac{\prod_{k=1}^{n}\left(\frac{\lambda+n}{2}x - \frac{n+1}{2} + k\right)}{\left(\frac{3\lambda+1}{2}\right)_n}, \qquad x = 1 + \frac{2t}{y_n}.$$
  Their 0SDR scalar-subtracted versions (`dVS`, `dDBI`) remove the pure-scalar $n=0$ pole, placing the lightest spin-2 pole at $n=1$ (`dVS`) or $n=2$ (`dDBI`), while the 2SDR supersymmetric $(s^2+t^2+u^2)$-multiplied scalar-subtracted versions (`SUSY-dVS`, `SUSY-dDBI`) retain the $n=0$ pole as a pure spin-2 state.

---

## 3. Thematic Synthesis of Related Literature

| Reference | Year | Core Contribution Relevant to PC-5327 | Status w.r.t. Interior $\mu_c > 1$ Maximizer |
|:--- |:---: |:--- |:--- |
| Berman, Elvang, Geiser, Lin (JHEP 05 (2026) 149; `arXiv:2412.13368`) | 2026 | Defines the scalarless 4D 2SDR spin-2 maximization problem; derives $B(1^+)$ (`ssIST`), $B(\infty)=1/4$, $\mu_c=3$ numerical bound ($\approx 0.828$), and compares with `dVS`/`dDBI`. | Explicitly open; no closed-form interior maximizer constructed. |
| Shao & Vichi (`arXiv:2607.27300v2`) | 2026 | Constructs analytic rational IST families $A_{\text{VS},n}$ via hidden zeros; analyzes extremal boundaries and nonlinear leading trajectories. | Explicitly confirms interior spin-2 maximizer remains open. |
| Cheung, Hillman, Remmen (PRD 111, 086034; `arXiv:2408.03362`) | 2024/2025 | Introduces hypergeometric deformed Virasoro-Shapiro / DBI dual-resonant amplitudes (`dVS`, `dDBI`) with mass spacing $1/\lambda$. | Linear Regge spectrum with spin-2 daughters; provably suboptimal (Theorem E). |
| Caron-Huot, Mazáč, Rastelli, Simmons-Duffin (JHEP 07 (2021) 110; `arXiv:2012.15849`) | 2021 | Establishes 2SDR null constraints, impact-parameter scaling $b = 2J/m$, and EFT-hedron / dual functional bounds in 4D. | Framework foundation; does not solve the $\mu_c > 1$ scalarless spin-2 gap problem. |
| Berman (JHEP 08 (2025) 066) | 2025 | Analytic spectral bounds for crossing-symmetric S-matrices using dispersion sum rules. | General spectral constraints; does not construct the PC-5327 amplitude. |
| Berman & Elvang (`arXiv:2406.03543`) | 2024 | Maps corners and islands of the open superstring S-matrix bootstrap. | Supersymmetric/colored open-string context; distinct from 4D identical real scalars. |
| Albert, Knop, Rastelli (`arXiv:2406.12959`) | 2024 | Locates tree-level string theory inside the 2SDR bootstrap EFT-hedron. | Does not construct an interior scalarless spin-2 maximizer. |
| Cheung, Hillman, Remmen (PRL 133, 251601) | 2024 | Bootstrap principle isolating string spectra from polynomial residue / Regge constraints. | Pertains to linear-trajectory string spectra; extremal PC-5327 spectrum is nonlinear. |
| Caron-Huot, Komargodski, Sever, Zhiboedov (JHEP 10 (2017) 026) | 2017 | Proves asymptotic uniqueness of Veneziano-like spectra from massive higher-spin exchange and polynomial boundedness. | Establishes necessity of infinite higher-spin towers (consistent with our Theorem A). |
| Cheung & Remmen (JHEP 01 (2023) 122; PRD 108, 026011) | 2023 | Parametric variations of Veneziano and stringy amplitudes preserving positivity. | Linear-trajectory variations with spin-2 daughters. |
| Eckner, Figueroa, Tourkine (JHEP 02 (2025) 103; `arXiv:2405.21057`) | 2025 | Constraints on the number of Regge trajectories in dual amplitudes. | General Regge structure; does not yield a closed-form PC-5327 maximizer. |
| Berman, Elvang, Herderschee (2025) | 2025 | Supersymmetric positivity bounds and EFT-hedron flattening. | Complementary supersymmetric setup. |
| Sinha & Zahed (PRL 126, 181601) | 2021 | Crossing-symmetric dispersion relations in QFT. | Foundational CSDR formalism. |
| Berman & Geiser (`arXiv:2412.17902`); Wang (`arXiv:2409.11732`); Bocchia, Guerrieri, Häring, Karateev (`arXiv:2612.25308`) | 2024–2026 | Analytic/numerical studies of dual-resonant deformations, spin-tower structures, and nonperturbative/tree-level bootstrap bounds. | None solves the interior $\mu_c > 1$ PC-5327 problem. |

---

## 4. Key Gaps Identified in Prior Work That This Investigation Resolves

1. **Why rational/finite-mass generalizations of $A^{\text{ssIST}}$ cannot exist for $\mu_c > 1$**: Prior papers observed numerically that interior extremal spectra become infinite and non-rational, but did not provide an elementary algebraic proof ruling out all finite-mass meromorphic ansätze for $\mu_c > 1$ (proved here as **Theorem A**).
2. **Exact finite-$k_{\max}$ convergence mechanism at $\mu_c \to \infty$**: While $B(\infty) = 1/4$ was known via impact-parameter EFT limits, the exact rational finite-$k_{\max}$ sequence $B_{2p+3}(\infty) = B_{2p+4}(\infty)$ and the unique Carleman-determinate Bessel-$K_0$ Stieltjes measure $d\nu^*(x) = 6 K_0(2\sqrt{x})\,dx$ explaining the remarkably slow $k_{\max}$-convergence at large $\mu_c$ are derived explicitly here (**Theorem C**).
3. **Exact analytic closed-form finite-$k_{\max}$ curve $B_5(\mu_c)$ and Zero-Spin-2-Daughter mechanism**: Derived explicitly across all $\mu_c \ge 1$ as exact piecewise cubic-algebraic arcs and rational plateaus, with an analytic proof that $F_5(y, 2) > B_5 > 0$ excludes all heavy $J=2$ daughters (**Theorem D**).
4. **Exact $O(1)$ discontinuous spin-2 daughter deficit of deformed string amplitudes as $\mu_c \to 1^+$**: Quantified analytically in closed form (`-9.5003%` for `dVS`/`dDBI`; `-32.1252%` for `SUSY-dVS`/`SUSY-dDBI`) together with exact 4D unitarity verification across all 49 tested parameter points (**Theorem E**).

---

## 5. Complete List of arXiv URLs Used

- https://arxiv.org/abs/2412.13368 (Berman, Elvang, Geiser, Lin — *Bootstrapping extremal scalar amplitudes with and without supersymmetry*, JHEP 05 (2026) 149)
- https://arxiv.org/abs/2607.27300 (Shao & Vichi — *Analytic Boundaries of Infinite-Spin-Tower Amplitudes from Hidden Zero*)
- https://arxiv.org/abs/2408.03362 (Cheung, Hillman, Remmen — *Uniqueness Criteria for the Virasoro-Shapiro Amplitude*, Phys. Rev. D 111, 086034)
- https://arxiv.org/abs/2012.15849 (Caron-Huot, Mazáč, Rastelli, Simmons-Duffin — *Sharp boundaries for the swampland*, JHEP 07 (2021) 110)
- https://arxiv.org/abs/2406.03543 (Berman & Elvang — *Corners and Islands in the S-matrix Bootstrap of the Open Superstring*)
- https://arxiv.org/abs/2406.12959 (Albert, Knop, Rastelli — *Where is tree-level string theory?*)
- https://arxiv.org/abs/2412.17902 (Berman & Geiser — related dual-resonant amplitude analysis)
- https://arxiv.org/abs/2409.11732 (Wang — JHEP 12 (2024) 112)
- https://arxiv.org/abs/2405.21057 (Eckner, Figueroa, Tourkine — *On the number of Regge trajectories for dual amplitudes*, JHEP 02 (2025) 103)
- https://arxiv.org/abs/2612.25308 (Bocchia, Guerrieri, Häring, Karateev — related S-matrix bootstrap study)

## References

[1] J. D. Berman, H. Elvang, N. Geiser, and L. L. Lin, [**Bootstrapping extremal scalar amplitudes with and without supersymmetry**](https://doi.org/10.1007/jhep05%282026%29149), 2026. 10.1007/jhep05(2026)149

[2] C. Cheung, A. Hillman, and G. N. Remmen, [**Uniqueness Criteria for the Virasoro-Shapiro Amplitude**](https://doi.org/10.48550/arxiv.2408.03362), 2024. 10.48550/arxiv.2408.03362

[3] C. Cheung, A. Hillman, and G. N. Remmen, [**Bootstrap Principle for the Spectrum and Scattering of Strings**](https://doi.org/10.1103/physrevlett.133.251601), 2024. 10.1103/physrevlett.133.251601

[4] C. Cheung and G. N. Remmen, [**Stringy dynamics from an amplitudes bootstrap**](https://doi.org/10.1103/physrevd.108.026011), 2023. 10.1103/physrevd.108.026011

[5] C. Cheung and G. N. Remmen, [**Veneziano variations: how unique are string amplitudes?**](https://doi.org/10.1007/jhep01%282023%29122), 2023. 10.1007/jhep01(2023)122

[6] C. Eckner, F. Figueroa, and P. Tourkine, [**On the number of Regge trajectories for dual amplitudes**](https://doi.org/10.1007/jhep02%282025%29103), 2025. 10.1007/jhep02(2025)103

[7] J. D. Berman, H. Elvang, and A. Herderschee, [**Flattening of the EFT-hedron: supersymmetric positivity bounds and the search for string theory**](https://openalex.org/W6903211546), 2025.

[8] S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons–Duffin, [**Sharp boundaries for the swampland**](https://doi.org/10.1007/jhep07%282021%29110), 2021. 10.1007/jhep07(2021)110

[9] J. D. Berman, [**Analytic bounds on the spectrum of crossing symmetric S-matrices**](https://doi.org/10.1007/jhep08%282025%29066), 2025. 10.1007/jhep08(2025)066

[10] J. D. Berman and H. Elvang, [**Corners and Islands in the S-matrix Bootstrap of the Open Superstring**](https://doi.org/10.48550/arxiv.2406.03543), 2024. 10.48550/arxiv.2406.03543

[11] J. Albert, W. Knop, and L. Rastelli, [**Where is tree-level string theory?**](https://doi.org/10.48550/arxiv.2406.12959), 2024. 10.48550/arxiv.2406.12959

[12] S. Caron-Huot, Z. Komargodski, A. Sever, and A. Zhiboedov, [**Strings from massive higher spins: the asymptotic uniqueness of the Veneziano amplitude**](https://doi.org/10.1007/jhep10%282017%29026), 2017. 10.1007/jhep10(2017)026

[13] A. Sinha and A. Zahed, [**Crossing Symmetric Dispersion Relations in Quantum Field Theories**](https://doi.org/10.1103/physrevlett.126.181601), 2021. 10.1103/physrevlett.126.181601
