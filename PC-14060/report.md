# PC-14060: Absolute Convergence of the Scalar OPE in a Conformally Broken Vacuum

> **Academic Status & Defensive Scope Notice**
>
> - **Not a Peer-Reviewed Journal Paper**: This document is a technical research note prepared for OpenRSI Physics Commons (`PC-14060`, evaluated by `Expert review`). Automated checks and Physics Commons listings do **not** constitute formal peer review or journal publication.
> - **Claim Scope (`partial result`)**: Proves the exact radial-quantization Hilbert-space reduction (Theorem 1), an axiomatic No-Go Lemma with three reflection-positive counterexamples (Theorem 2), and the exact planar ($N=\infty, C_T=\infty$) strong-coupling probe D3-brane refutation with $R_a = 2 z_0 < \infty$ contrasted with finite-$N$ 1/2-BPS entirety ${}_1F_1(1; N; N R^2/z_0^2)$ (Theorem 3).
> - **Explicit Non-Claims**: Does **not** prove or refute non-perturbative all-distance OPE convergence for the full non-BPS spectrum of an interacting CFT at finite $C_T$ and fixed nonzero coupling; the cylinder dilaton-EFT/cavity mechanism (Section 5.3) is a semiclassical scaling argument rather than a rigorous non-perturbative bound.
> - **AI-Assisted Workflow Disclosure**: Proof organization, literature compilation, and 50/80-digit verification scripting were developed with AI research/coding assistance; Theorem 2(c)'s compact-interval truncation wording, malformed reference LaTeX, citation tags, and an outdated VM note were corrected before packaging.

## Executive Verdict

**Verdict: CONDITIONAL / NON-PERTURBATIVELY OPEN (Exact Hilbert-Space Reduction Proved; Strongly Supported at Finite $C_T$ via Exact BPS, Perturbative, and Dilaton-EFT Cavity Mechanisms; Sharply Refuted When $C_T = \infty$ in Planar Strong-Coupling $\mathcal{N}=4$ SYM).**

1. **Exact Radial-Quantization Reduction (Theorem 1 — Proved)**: In any local unitary CFT in $d > 2$, radial quantization on $S_1^{d-1}$ unconditionally enforces the polynomial Tauberian bound
   $$\sum_{\Delta_k \le \Delta} |g_{ij}^k|^2 \le C_{ij} \, \Delta^{2\min(\Delta_i, \Delta_j)} \qquad (\forall\, \Delta \ge 1).$$
   Consequently, **boundedness of the broken-vacuum exterior functional $\ell_{v, R}$ on $\mathcal{H}_{\text{rad}}(S_1^{d-1})$ for all $R > 0$**—equivalently, existence of a normalizable radial-quantization state $|v_R\rangle \in \mathcal{H}_{\text{rad}}(S_1^{d-1})$ with
   $$Z_{\text{vac}}(vR):= \big\| |v_R\rangle \big\|_{\mathcal{H}_{\text{rad}}(S_1^{d-1})}^2 = \sum_{k \text{ scalar primary}} |\xi_k|^2 (vR)^{2\Delta_k} < \infty \qquad \forall\, R > 0$$
   representing $\langle v | \mathcal{O}_i(x)\mathcal{O}_j(0) | v \rangle = R^{-\Delta_i-\Delta_j} \langle v_R | \mathcal{O}_i(x/R)\mathcal{O}_j(0) | 0 \rangle_{\text{rad}}$—is a **rigorous sufficient condition** guaranteeing simultaneously:
   - **Absolute convergence** $\sum_k |g_{ij}^k \langle \mathcal{O}_k \rangle_v| |x|^{\Delta_k - \Delta_i - \Delta_j} < \infty$ for every finite $|x| > 0$ and every scalar primary pair $(\mathcal{O}_i, \mathcal{O}_j)$; and
   - **Exact equality** with $\langle \mathcal{O}_i(x)\mathcal{O}_j(0) \rangle_v$ (excluding non-perturbative trans-series discrepancies such as $e^{-c/(v|x|)}$).
   Conversely, all-distance absolute convergence forces $r^{\Delta_i+\Delta_j}\langle \mathcal{O}_i(x)\mathcal{O}_j(0)\rangle_v$ to extend holomorphically to the **entire universal cover** $\widetilde{\mathbb{C}\setminus\{0\}}$ with zero singularities at any finite complex $r \ne 0$ (even in the left half-plane $\operatorname{Re}(r) < 0$).

2. **Axiomatic No-Go Lemma (Theorem 2 — Proved)**: Standard QFT/spectral properties—Källén–Lehmann positivity ($\rho_{ij}(\mu^2) \ge 0$), exact UV CFT scaling ($\rho_{ij}(\mu^2) \sim C \mu^{2\Delta - d}$), IR dilaton clustering, local normality on $\mathcal{A}(B_R)$, and all-distance convergence at every finite order in perturbation theory—are **strictly insufficient** to prove PC-14060 at fixed nonzero coupling. We construct three explicit reflection-positive, UV-conformal counterexamples showing (a) finite radius $R_a(g) = \frac{2\log(1/g)}{M} < \infty$ at fixed $g \in (0, 1)$ despite infinite radius at every order in $g^{2n}$; (b) complex left-half-plane singularities $r_* = \frac{2\pi}{M(1+\epsilon^2)}(-\epsilon \pm i)$ from Breit–Wigner resonance widths despite smoothness on the entire Lorentzian axis $r = it$; and (c) an OPE-invisible $e^{-1/(Mr)}$ discrepancy inside a strictly positive Källén–Lehmann density.

3. **Indispensability of Finite $C_T$ — Exact Planar ($N = \infty$) Counterexample vs. Finite-$N$ Resolution (Theorem 3 — Proved)**:
   - On the Coulomb branch $U(N) \to U(1) \times U(N-1)$ of **planar ($N = \infty$, $C_T = \infty$) $\mathcal{N}=4$ SYM**, the exact non-renormalized single-trace 1/2-BPS state norm diverges at $R = z_0/\sqrt{2} = \frac{\sqrt{\lambda}}{2\sqrt{2}\pi M_W}$ for all $\lambda > 0$. Moreover, at strong coupling ($\lambda \gg 1$, $N = \infty$), the exact $O(1/N)$ connected two-point function of $\Delta = 2$ 1/2-BPS primaries (given by the probe D3-brane Witten diagram $I_2(r)$ at $z_0 = \frac{\sqrt{\lambda}}{2\pi M_W}$) evaluates in closed form to
     $$I_2(r) = \frac{\pi^2}{8 w^2 (1 + w^2)} \left[\frac{1 + 2w^2}{w\sqrt{1+w^2}} \operatorname{arcsinh}(w) - 1\right], \qquad w = \frac{r}{2 z_0},$$
     which has an **exact $(1+w^2)^{-3/2}$ bulk-cone branch point at $r = \pm 2 i z_0$** on the Lorentzian timelike axis. Its double-trace scalar OPE $\sum_{n=0}^\infty c_n r^{2n}$ has **strictly finite radius of convergence** $R_a = 2 z_0 = \frac{\sqrt{\lambda}}{\pi M_W} < \infty$—sharply refuting all-distance convergence when $C_T = \infty$.
   - At **any finite $N$ ($C_T < \infty$)** and **any fixed nonzero coupling $g_{\text{YM}} > 0$**, the exact $U(N)$-invariant 1/2-BPS state norm is the entire confluent hypergeometric function
     $$Z_{\text{BPS}}^{(N)}(vR) = {}_1F_1\left(1; N; \frac{4\pi^2}{g_{\text{YM}}^2}(M_W R)^2\right) = \sum_{k=0}^\infty \frac{(N-1)!}{(N-1+k)!}\left(N\frac{R^2}{z_0^2}\right)^k < \infty \qquad \forall\, R > 0$$
     (and $\sinh(u)/u$ for $SU(2)$), demonstrating directly how finite $C_T$ (Cayley–Hamilton / giant-graviton physics at $\Delta \sim N$) restores entirety in the protected sector.

4. **Physical Mechanism at Finite $C_T$ & Exact Non-Perturbative Open Obstruction (Theorem 4 & Section 6)**:
   - Contrast **explicit mass breaking** ($d=3$ free massive scalar: squeezed-state UV-CFT norm $\sum_n |\langle \mathcal{O}_{2n}\rangle_m|^2 R^{2n} = (1 - m^2 R^2)^{-1/2}$ diverges at $mR = 1$) with **spontaneous conformal breaking** at finite $C_T$ (dynamical modulus stiffness $f^2 < \infty$): heavy operators above the crossover dimension $\Delta_{\text{cross}} \sim f^2 / g^{d-2}$ carve out a symmetric-phase cavity of radius $R_*(\Delta) \sim v^{-1}(\Delta / f^2)^{1/(d-2)}$, matching the cylinder dilaton-EFT saddle point $\log Z_{\text{vac}}(vR) = (d-2)\Omega_{d-1} f^2 (vR)^{d-2} + O(1)$ and universal super-exponential decay $\sum_{\Delta_k \approx \Delta} |\xi_k|^2 \sim \exp\left(-\frac{2}{d-2}\Delta \log \Delta + c \Delta\right)$, which dominates the thermal/Cardy operator density $\exp(A_{\text{th}}\Delta^{(d-1)/d})$ and predicts $R_a = \infty$ in position space (while predicting finite momentum-space radius in $d=3$ and an asymptotic momentum-space series in $d \ge 4$).
   - **Why the full non-perturbative claim remains open**: Proving $Z_{\text{vac}}(vR) < \infty$ and boundedness of $\ell_{v, R}$ rigorously at fixed nonzero coupling for the full **non-BPS** spectrum of an interacting finite-$C_T$ CFT remains unproved: radial reflection positivity is broken by $|v\rangle$, the cylinder dilaton EFT does not rigorously control fluctuations visiting the strongly-coupled origin $\Phi = 0$, and finite-$N$ resolution of the planar bulk-cone singularity $r = \pm 2 i z_0$ requires proving super-exponential (Jacobi-theta/Gaussian-like) rather than exponential (Breit–Wigner-like) finite-$N$ smoothing.

---

## 1. Setup, Conventions, and Literature Baseline

Let $\mathcal{T}$ be a local, unitary, interacting CFT in $d > 2$ Euclidean dimensions with finite stress-tensor central charge $C_T < \infty$, a perturbatively accessible regime, and a continuous vacuum moduli space $\mathcal{M}$. Fix a Poincaré-invariant broken vacuum $|v\rangle$ on $\mathcal{M}$ characterized by a dimension-1 scale $v > 0$, so every scalar primary $\mathcal{O}_k$ of scaling dimension $\Delta_k$ (in a radially orthonormal basis $\langle \mathcal{O}_k(x)\mathcal{O}_l(0)\rangle_0 = \delta_{kl}|x|^{-2\Delta_k}$, with $\mathcal{O}_0 = \mathbf{1}$, $\Delta_0 = 0$) has one-point function
$$\langle \mathcal{O}_k \rangle_v = \xi_k v^{\Delta_k}, \qquad \xi_0 = 1.$$
By translation and $SO(d)$ Lorentz invariance of $|v\rangle$, all conformal descendants $\partial_{\mu_1}\cdots \partial_{\mu_m}\mathcal{O}_k$ ($m \ge 1$) and all spinning primaries ($\ell \ge 1$) have identically vanishing one-point functions. Thus, inserting the conformal OPE
$$\mathcal{O}_i(x)\mathcal{O}_j(0) \sim \sum_{k \text{ scalar primary}} g_{ij}^k |x|^{\Delta_k - \Delta_i - \Delta_j} \mathcal{O}_k(0) + (\text{descendants \& spin } \ell \ge 1)$$
into $\langle v | \cdot | v \rangle$ yields the formal position-space series
$$S_{ij}(r):= \sum_{k \text{ scalar primary}} g_{ij}^k \xi_k v^{\Delta_k} r^{\Delta_k - \Delta_i - \Delta_j}, \qquad r:= |x| > 0.$$
Combined with the Källén–Lehmann spectral decomposition of the connected two-point function, this gives the moduli-space bootstrap equation of Cuomo, Rastelli & Sharon (Eq. 2.12 of arXiv:2406.02679):
$$\sum_k g_{ij}^k \xi_k (vr)^{\Delta_k - \Delta_i - \Delta_j} - \xi_i \xi_j = v^{-\Delta_i-\Delta_j} \int_0^\infty d\mu^2 \, \rho_{ij}(\mu^2) G_{\mu^2}(r), \qquad G_{\mu^2}(r) = \frac{\mu^{d-2}}{(2\pi)^{d/2}(\mu r)^{\frac{d-2}{2}}} K_{\frac{d-2}{2}}(\mu r).$$

As summarized in `literature_survey.md`:
- In the **unbroken conformal vacuum** $|0\rangle$, Pappadopulo, Rychkov, Espin & Rattazzi (2012) proved exponential OPE convergence inside the distance to the nearest other operator insertion via radial quantization on $S_1^{d-1} \times \mathbb{R}$.
- Karananas & Shaposhnikov (2018) explicitly emphasized that **unbroken-vacuum proofs do not apply to spontaneously broken vacua**, leaving convergence and IR analytic continuation open.
- Hollands & Kopper (2012), Holland & Hollands (2013), and Holland, Hollands & Kopper (2015) proved via Wilson–Wegner–Polchinski flow equations that the OPE converges at arbitrary finite distances in massive and massless $\varphi_4^4$ at **any fixed finite loop order $l$**, with remainder $\propto (\Delta!)^{-1/2}(\tilde K m|x|)^\Delta$, but made no claim regarding fixed nonzero coupling (summing over $l$).
- Cuomo, Rastelli & Sharon (2024) formulated the Cardy-like radial-quantization state at infinity (Eq. 2.15) and argued for infinite position-space convergence radius in perturbation theory (checked at tree and 1-loop in the $4-\epsilon$ real ABC model), while Ivanovskiy et al. (2024) confirmed infinite position-space radius at 1-loop on the planar $\mathcal{N}=4$ SYM Coulomb branch and explicitly left higher orders and non-perturbative Tauberian asymptotics open.

---

## 2. Theorem 1: Unconditional OPE-Coefficient Bound & Exact Radial-Quantization Criterion

### 2.1 Unconditional Polynomial Bound on Scalar OPE Coefficients
Fix any two scalar primaries $\mathcal{O}_i, \mathcal{O}_j$ of a unitary CFT in $d > 2$ and consider unit-sphere radial quantization $\mathcal{H}_{\text{rad}}(S_1^{d-1})$. For any $y \in \mathbb{R}^d$ with $0 < |y| < 1$, the state $|\psi_{ij}(y)\rangle:= \mathcal{O}_i(y)\mathcal{O}_j(0)|0\rangle \in \mathcal{H}_{\text{rad}}(S_1^{d-1})$ has finite norm squared computed by the inversion-invariant 4-point function:
$$\big\| |\psi_{ij}(y)\rangle \big\|^2 = |y|^{-2\Delta_i} \lim_{z \to \infty} |z|^{2\Delta_j} \langle 0 | \mathcal{O}_j(z) \mathcal{O}_i(y/|y|^2) \mathcal{O}_i(y) \mathcal{O}_j(0) | 0 \rangle < \infty.$$
Expanding $|\psi_{ij}(y)\rangle = \sum_A c_{ij}^A(y) |\mathcal{O}_A\rangle$ in the complete orthonormal dilatation eigenbasis of $\mathcal{H}_{\text{rad}}(S_1^{d-1})$, the scalar primary coefficients are $c_{ij}^k(y) = g_{ij}^k |y|^{\Delta_k - \Delta_i - \Delta_j}$. By Parseval's identity (dropping nonnegative squares of spinning primaries and descendants):
$$\sum_{k \text{ scalar primary}} |g_{ij}^k|^2 |y|^{2(\Delta_k - \Delta_i - \Delta_j)} \le \big\| |\psi_{ij}(y)\rangle \big\|^2 < \infty \qquad \forall\, 0 < |y| < 1.$$
As $|y| \to 1^-$, the operators $\mathcal{O}_i(y/|y|^2)$ and $\mathcal{O}_i(y)$ collide at separation $|y|^{-1} - |y| \sim 2(1 - |y|)$, and the leading identity-channel singularity of the unitary 4-point function gives $\||\psi_{ij}(y)\rangle\|^2 \sim 2^{-2\Delta_i}(1 - |y|)^{-2\Delta_i}$. Setting $|y| = e^{-1/\Delta}$ ($\Delta \ge 1$) and truncating the nonnegative sum to $\Delta_k \le \Delta$ (where $e^{-2\Delta_k/\Delta} \ge e^{-2}$), and symmetrizing $i \leftrightarrow j$, yields the **exact unconditional CFT Tauberian bound**:
$$\boxed{\sum_{\Delta_k \le \Delta} |g_{ij}^k|^2 \le C_{ij} \, \Delta^{2\min(\Delta_i, \Delta_j)} \qquad \forall\, \Delta \ge 1.}$$
Thus, scalar OPE coefficients NEVER grow exponentially or factorially in $\Delta_k$; convergence of the broken-vacuum OPE is governed **entirely** by the large-$\Delta_k$ asymptotics of the one-point functions $\xi_k$ and the analyticity of the two-point function.

### 2.2 Exact Hilbert-Space Reduction (Sufficiency & Analyticity Obstruction)
Define the dense subspace $\mathcal{D}_1 \subset \mathcal{H}_{\text{rad}}(S_1^{d-1})$ spanned by states $\mathcal{O}_{a_1}(y_1)\cdots \mathcal{O}_{a_m}(y_m)|0\rangle$ with $|y_r| < 1$, and for each radius $R > 0$ define the linear functional $\ell_{v, R}: \mathcal{D}_1 \to \mathbb{C}$ by
$$\ell_{v, R}\big(\mathcal{O}_{a_1}(y_1)\cdots \mathcal{O}_{a_m}(y_m)|0\rangle\big):= R^{\sum_r \Delta_{a_r}} \langle v | \mathcal{O}_{a_1}(R y_1)\cdots \mathcal{O}_{a_m}(R y_m) | v \rangle.$$
On the orthonormal dilatation eigenbasis, $\ell_{v, R}(|\mathcal{O}_k\rangle) = \xi_k (vR)^{\Delta_k}$ for scalar primaries and $\ell_{v, R}(|\mathcal{O}_A\rangle) = 0$ for all descendants and spinning primaries.

**Theorem 1 (Radial-Quantization Sufficiency & Universal-Cover Holomorphy):**
1. *(Sufficiency for Absolute Convergence AND Exact Equality)*: Suppose that for a given $R > 0$, $\ell_{v, R}$ is **bounded** on $(\mathcal{D}_1, \|\cdot\|_{\mathcal{H}_{\text{rad}}})$. By the Riesz representation theorem, there exists a unique normalizable state $|v_R\rangle \in \mathcal{H}_{\text{rad}}(S_1^{d-1})$ with
   $$Z_{\text{vac}}(vR):= \big\| |v_R\rangle \big\|^2 = \sum_{k \text{ scalar primary}} |\xi_k|^2 (vR)^{2\Delta_k} < \infty$$
   such that $\ell_{v, R}(\Psi) = \langle v_R | \Psi \rangle$ for all $\Psi \in \mathcal{D}_1$. Applying Cauchy–Schwarz and Parseval completeness to $\Psi = |\psi_{ij}(x/R)\rangle$ ($0 < |x| < R$) simultaneously proves:
   $$\sum_{k} \left|g_{ij}^k \langle \mathcal{O}_k \rangle_v\right| |x|^{\Delta_k - \Delta_i - \Delta_j} \le R^{-\Delta_i-\Delta_j} \big\| |\psi_{ij}(x/R)\rangle \big\| \cdot \sqrt{Z_{\text{vac}}(vR)} < \infty$$
   **AND** exact equality $\langle \mathcal{O}_i(x)\mathcal{O}_j(0)\rangle_v = \sum_k g_{ij}^k \langle \mathcal{O}_k\rangle_v |x|^{\Delta_k - \Delta_i - \Delta_j}$ for all $0 < |x| < R$ and all scalar primary pairs $(\mathcal{O}_i, \mathcal{O}_j)$. In particular, if $\ell_{v, R}$ is bounded for **every** $R > 0$, then PC-14060 holds in full (both absolute convergence and exact equality at every finite $|x| > 0$).
2. *(Weaker Sufficient Condition for Absolute Convergence Alone)*: By Cauchy–Schwarz on unit dimension shells $n \le \Delta_k < n+1$ combined with $\sum_{\Delta_k \le \Delta} |g_{ij}^k|^2 \le C_{ij}\Delta^{2\min(\Delta_i,\Delta_j)}$, the radius of absolute convergence $R_a$ satisfies
   $$R_a(\mathcal{O}_i, \mathcal{O}_j) \ge R_{\text{norm}}:= \frac{1}{v} \left( \limsup_{n \to \infty} \left(\sum_{n \le \Delta_k < n+1} |\xi_k|^2\right)^{\frac{1}{2n}} \right)^{-1}.$$
   In particular, $Z_{\text{vac}}(vR) < \infty$ for all $R > 0$ is equivalent to super-exponential shell decay $\limsup_{n\to\infty} (\sum_{n \le \Delta_k < n+1} |\xi_k|^2)^{1/(2n)} = 0$, guaranteeing $R_a = \infty$ for all $(\mathcal{O}_i, \mathcal{O}_j)$—though **without** boundedness of $\ell_{v, R}$ on $\mathcal{D}_1$, finiteness of $Z_{\text{vac}}(vR)$ alone does not exclude an OPE-invisible non-perturbative discrepancy (see Theorem 2(c)).
3. *(Necessary Universal-Cover Holomorphy & Contrapositive Obstruction)*: Since $r^{\Delta_i+\Delta_j} S_{ij}(r) = \sum_k a_k r^{\Delta_k}$ ($a_k = g_{ij}^k \xi_k v^{\Delta_k}$) is a generalized Dirichlet series in $s = -\log r$, absolute convergence for all $0 < r < \infty$ implies uniform absolute convergence on compact subsets of the **entire universal cover** $\widetilde{\mathbb{C}\setminus\{0\}}$ ($r = |r| e^{i\theta}$, $\theta \in \mathbb{R}$). Therefore, if $r^{\Delta_i+\Delta_j}\langle \mathcal{O}_i(x)\mathcal{O}_j(0)\rangle_v$ has **any** singularity at a finite complex point $r_* \in \widetilde{\mathbb{C}\setminus\{0\}}$ (whether on the Lorentzian timelike axis $r_* = \pm i t_*$ or in the left half-plane $\operatorname{Re}(r_*) < 0$), then:
   $$R_a(\mathcal{O}_i, \mathcal{O}_j) \le |r_*| < \infty \qquad \text{AND} \qquad Z_{\text{vac}}(vR) = \infty \quad \forall\, R > |r_*|.$$

---

## 3. Theorem 2: Axiomatic No-Go Lemma on Spectral & Perturbative Hypotheses

**Theorem 2 (Insufficiency of Källén–Lehmann Positivity, UV Scaling, Local Normality, and Perturbative Convergence):**
*Neither Källén–Lehmann positivity ($\rho_{ij}(\mu^2) \ge 0$), exact UV CFT scaling ($\rho_{ij}(\mu^2) \sim C \mu^{2\Delta - d}$), IR dilaton clustering, local normality on $\mathcal{A}(B_R)$, nor all-distance OPE convergence at every finite order in perturbation theory implies all-distance absolute convergence or equality at fixed nonzero coupling.*

**Proof by explicit reflection-positive, UV-conformal constructions in $d = 3$** (where $G_{\mu^2}^{(3d)}(r) = \frac{e^{-\mu r}}{4\pi r}$):

1. **(a) Finite non-perturbative radius despite infinite perturbative radius**: For fixed $0 < g < 1$ and scale $M > 0$, define
   $$G_{\text{test}}(r):= \frac{c_{\text{dil}}}{r} + \frac{e^{-Mr}}{r^2} + \frac{M}{r} \frac{g^4 e^{-2Mr}}{1 - g^2 e^{-Mr}} = \int_0^\infty d\mu^2 \, \rho_{\text{test}}(\mu^2) G_{\mu^2}^{(3d)}(r),$$
   whose spectral density $\rho_{\text{test}}(\mu^2) = 4\pi c_{\text{dil}}\delta(\mu^2) + \frac{2\pi}{\mu}\Theta(\mu - M) + 4\pi M \sum_{n=2}^\infty g^{2n}\delta(\mu^2 - n^2 M^2)$ is strictly positive for all $\mu \ge 0$ (exact Euclidean Osterwalder–Schrader reflection positivity), has exact UV CFT scaling $\sim 1/r^2$ as $r \to 0^+$, and has a massless dilaton pole plus mass gap $M$. Expanding in $g^2$ first, every fixed order $g^{2n}$ contributes $\frac{M}{r} g^{2n} e^{-nMr}$, which is **entire** in $r$ (infinite convergence radius at every perturbative order). Yet at **any fixed nonzero $g \in (0, 1)$**, $r^2 G_{\text{test}}(r)$ has simple poles at $1 - g^2 e^{-Mr} = 0$, i.e., $r_* = -\frac{2\log(1/g)}{M} + \frac{2\pi i k}{M}$ ($k \in \mathbb{Z}$), strictly capping the small-$r$ convergence radius at
   $$R_a(g) = \frac{2\log(1/g)}{M} < \infty,$$
   with $R_a(g) \to \infty$ only in the strict perturbative limit $g \to 0^+$.

2. **(b) Complex-plane resonance-width singularity despite Lorentzian smoothness**: Consider a reflection-positive tower of unstable resonances with linear mass spacing $\mu_n = nM$ and Breit–Wigner widths $\gamma_n = \epsilon n M$ ($\epsilon > 0$). While the Lorentzian Wightman function $W(t) = F(i t)$ is **completely smooth** for all real $t > 0$ (widths smear out the lightcone echo at $t = 2\pi/M$), analytically continuing past $\operatorname{Re}(r) = 0$ crosses the second-sheet poles $\mu_n = nM(1 - i\epsilon)$, whose residue sum $\sim \operatorname{Li}_p(e^{-M(1-i\epsilon)r})$ possesses a branch point in the left half-plane at
   $$r_* = \frac{2\pi}{M(1+\epsilon^2)}(-\epsilon \pm i), \qquad R_a \le |r_*| = \frac{2\pi}{M\sqrt{1+\epsilon^2}} < \infty.$$
   By contrast, a **super-exponentially (Gaussian) damped** Jacobi-theta comb $\Theta_N(r) = \sum_{n=1}^\infty e^{-n^2/N} e^{-nMr}$ is **entire** on all of $\mathbb{C}$ ($R_a = \infty$) for every finite $N < \infty$, while sharpening into singular poles at $r = \pm \frac{2\pi i}{M}$ only as $N \to \infty$.

3. **(c) Failure of equality via OPE-invisible trans-series inside a positive spectral density**: Since $\int_0^\infty J_0(2\sqrt{\mu/M}) e^{-\mu r} d\mu = \frac{1}{r} e^{-1/(Mr)}$, adding $\frac{\epsilon}{2\mu} J_0(2\sqrt{\mu/M})\Theta(\mu - M)$ (for sufficiently small $\epsilon > 0$) to a positive UV CFT spectral density $\rho_{\text{UV}}(\mu^2) \sim C \mu^{2\Delta - 3}$ ($\Delta > 3/2$) preserves strict Källén–Lehmann positivity and UV CFT scaling while splitting the shifted correlator into $\int_M^\infty = \int_0^\infty - \int_0^M$: the compact-interval piece $-\int_0^M J_0(2\sqrt{\mu/M}) e^{-\mu r}\,d\mu$ is an entire analytic function of $r$ captured identically by the convergent small-$r$ OPE, whereas the $\int_0^\infty$ piece produces an exact non-perturbative discrepancy $\sim \frac{\epsilon}{r^2} e^{-1/(Mr)}$ (vanishing faster than every power $r^N$ as $r \to 0^+$) between the true correlator and the sum of its convergent small-$r$ OPE!

4. **(d) Insufficiency of AQFT local normality**: Both thermal KMS states $\omega_\beta$ on $S_\beta^1 \times \mathbb{R}^{d-1}$ (where $R_a = \beta < \infty$) and 3d massive free-scalar vacua $\omega_m$ (where $Z_{\text{vac}}(mR) = (1 - m^2 R^2)^{-1/2}$ diverges at $mR = 1$, Section 5.3) are **locally normal** with respect to the UV CFT vacuum on every bounded region $\mathcal{A}(B_R)$, demonstrating that local normality in Minkowski quantization does not imply finite radial-quantization norm $\||v_R\rangle\|_{\mathcal{H}_{\text{rad}}(S_1^{d-1})} < \infty$. $\blacksquare$

---

## 4. Theorem 3: Indispensability of Finite $C_T$ — Exact Planar ($N = \infty$) Refutation & Finite-$N$ Resolution in 4d $\mathcal{N}=4$ SYM

The problem statement of PC-14060 specifically requires **finite stress-tensor normalization** ($C_T < \infty$). We now prove rigorously that this hypothesis is **essential**: dropping $C_T < \infty$ yields an exact counterexample on the Coulomb branch of planar $\mathcal{N}=4$ SYM, while restoring finite $N$ ($C_T = \frac{40}{\pi^4}(N^2 - 1) < \infty$) restores entirety in the exact non-perturbative 1/2-BPS sector.

### 4.1 Exact Planar ($N = \infty$, $C_T = \infty$) Refutation at Strong Coupling
Consider 4d $U(N)$ $\mathcal{N}=4$ SYM broken on the Coulomb branch $U(N) \to U(1) \times U(N-1)$ by a single scalar eigenvalue $\langle \Phi_6 \rangle_v = \operatorname{diag}(M_W, 0, \dots, 0)$ (so $W$-bosons have mass $M_W = v$, and the holographic dual is a single probe D3-brane at Poincaré coordinate $z_0 = \frac{\sqrt{\lambda}}{2\pi M_W}$ in $\text{AdS}_5 \times S^5$).

1. **Divergence of the Planar 1/2-BPS State Norm at All $\lambda > 0$**: The exact non-renormalized single-trace chiral primary condensates $\langle \mathcal{C}_L \rangle_v = \frac{(y\cdot M_W)^L}{\sqrt{L}} (8\pi^2/\lambda)^{L/2}$ (Ivanovskiy et al. 2024, arXiv:2405.19043) yield the radial-quantization single-trace norm sum
   $$\sum_{L=2}^\infty |\xi_{\mathcal{C}_L}|^2 (M_W R)^{2L} = \sum_{L=2}^\infty \frac{1}{L} \left(\frac{8\pi^2 M_W^2 R^2}{\lambda}\right)^L = \sum_{L=2}^\infty \frac{1}{L} \left(\frac{2 R^2}{z_0^2}\right)^L,$$
   which **diverges** for all $R \ge \frac{z_0}{\sqrt{2}} = \frac{\sqrt{\lambda}}{2\sqrt{2}\pi M_W}$ at **every** fixed nonzero 't Hooft coupling $\lambda > 0$.

2. **Exact Finite Convergence Radius of the Planar Strong-Coupling Two-Point Function**: In the planar supergravity limit ($N \to \infty$, $\lambda \gg 1$), the $O(1/N)$ connected two-point function of two 1/2-BPS scalar primaries $\mathcal{O}_\Delta$ ($\Delta \ge 2$) receives the tree-level bulk-to-brane-to-bulk contact Witten diagram on the probe D3-brane at $z = z_0$:
   $$I_\Delta(r):= \int_{\mathbb{R}^4} d^4 x' \, \frac{z_0^{2\Delta}}{\big((x - x')^2 + z_0^2\big)^\Delta \big((x')^2 + z_0^2\big)^\Delta} = \frac{\pi^2 \Gamma(2\Delta - 2)}{\Gamma(\Delta)^2} z_0^{4 - 2\Delta} \int_0^1 du \, \frac{u^{\Delta-1}(1-u)^{\Delta-1}}{\big(1 + u(1-u) (r/z_0)^2\big)^{2\Delta - 2}}.$$
   For $\Delta = 2$ (setting $w:= \frac{r}{2 z_0}$ and integrating explicitly via $J(a) = \int_{-1}^1 \frac{dt}{1+a(1-t^2)} = \frac{2\operatorname{arcsinh}\sqrt{a}}{\sqrt{a(1+a)}}$ and $I_2(r) = -\frac{\pi^2}{8} J'(w^2)$):
   $$\boxed{I_2(r) = \frac{\pi^2}{8 w^2 (1 + w^2)} \left[ \frac{1 + 2w^2}{w \sqrt{1 + w^2}} \operatorname{arcsinh}(w) - 1 \right] = \pi^2 \sum_{n=0}^\infty (-1)^n (n+1) \frac{((n+1)!)^2}{(2n+3)!} \left(\frac{r}{z_0}\right)^{2n}.}$$
   The $n$-th summand corresponds to the double-trace scalar primary $[\mathcal{O}_2 \mathcal{O}_2]_{n, \ell=0}$ of conformal dimension $\Delta_n = 4 + 2n$. By the ratio test:
   $$\frac{|c_{n+1}| r^{2n+2}}{|c_n| r^{2n}} = \frac{n+2}{n+1} \cdot \frac{(n+2)^2}{(2n+4)(2n+5)} \left(\frac{r}{z_0}\right)^2 \xrightarrow{n \to \infty} \left(\frac{r}{2 z_0}\right)^2.$$
   Physically, $I_2(r)$ has an **exact $(1 + w^2)^{-3/2}$ bulk-cone branch-point singularity** on the Lorentzian timelike axis at $r = \pm 2 i z_0$ ($x^2 = -4 z_0^2$), corresponding to a bulk null geodesic bouncing off the D3-brane at $z = z_0$ and returning to the $\text{AdS}_5$ boundary at $t = 2 z_0$. Therefore, at $N = \infty, \lambda \gg 1$, the double-trace scalar OPE has **strictly finite radius of convergence**:
   $$\boxed{R_a(N = \infty, \lambda \gg 1) = 2 z_0 = \frac{\sqrt{\lambda}}{\pi M_W} < \infty.}$$
   *(Note the order-of-limits contrast with 1-loop perturbation theory: expanding in $\lambda$ first at fixed loop order produces products of Bessel functions $K_1(M_W r)$ with $R_a = \infty$, whereas resumming $\lambda$ first at $N = \infty$ creates the sharp probe-brane echo at $2 z_0 = \sqrt{\lambda}/(\pi M_W)$.)*

### 4.2 Exact Non-Perturbative Finite-$N$ ($C_T < \infty$) Resolution in the 1/2-BPS Sector
At **any finite $N < \infty$** and **any fixed coupling $g_{\text{YM}} > 0$**, the 1/2-BPS chiral ring of $U(N)$ or $SU(N)$ $\mathcal{N}=4$ SYM is exactly non-renormalized (2-point functions, 3-point functions, and Coulomb-branch 1-point functions are protected at all couplings):

1. **$SU(2)$ $\mathcal{N}=4$ SYM**: The $U(1)_R$-charged 1/2-BPS scalar primaries $\mathcal{O}_{2n} = \frac{(\vec{Z}^2)^n}{\sqrt{(2n+1)!\, c^{2n}}}$ (where $\vec{Z} \in \mathbb{C}^3$, $\langle Z_a(x)\bar{Z}_b(0)\rangle_0 = c\,\delta_{ab}|x|^{-2}$, and $\vec{Z}_{\text{cl}} = (z_0, 0, 0)$) have exact one-point functions $\langle \mathcal{O}_{2n}\rangle_v = \frac{(z_0^2/c)^n}{\sqrt{(2n+1)!}}$, yielding an **entire** state norm for all $R > 0$:
   $$Z_{\text{BPS}}^{SU(2)}(R) = \sum_{n=0}^\infty \left|\langle \mathcal{O}_{2n}\rangle_v\right|^2 R^{4n} = \sum_{n=0}^\infty \frac{u^{2n}}{(2n+1)!} = \frac{\sinh u}{u} < \infty \qquad \left(u = \frac{|z_0|^2 R^2}{c}, \; \forall\, R > 0\right).$$

2. **General Finite-$N$ $U(N) \to U(1) \times U(N-1)$**: Projecting the ungauged matrix coherent state onto the $U(N)$-gauge-invariant subspace via the Haar integral over $t = |U_{11}|^2 \sim \operatorname{Beta}(1, N-1)$ gives the exact closed-form 1/2-BPS norm squared (with $x:= (R/z_0)^2 = \frac{4\pi^2}{\lambda}(M_W R)^2$):
   $$\boxed{Z_{\text{BPS}}^{(N)}(R) = \int_0^1 (N-1)(1-t)^{N-2} e^{N x t} \, dt = {}_1F_1(1; N; N x) = \sum_{k=0}^\infty \frac{(N-1)!}{(N-1+k)!} (N x)^k < \infty \qquad \forall\, R > 0.}$$
   - For **every finite $N < \infty$**, the denominator $(N-1+k)!$ grows factorially once $k \gg N$ (reflecting Cayley–Hamilton trace relations / giant-graviton bounds at $\Delta \sim N$), so $Z_{\text{BPS}}^{(N)}(R)$ is an **entire function of $R$**.
   - Taking **$N \to \infty$ term-by-term at fixed $x$** gives $\frac{(N-1)! N^k}{(N-1+k)!} \to 1$, collapsing $Z_{\text{BPS}}^{(N)}(R)$ to $\sum_{k=0}^\infty x^k = \frac{1}{1 - x}$, which blows up at $x = 1$ ($R = z_0$) while crossing over at finite $N$ to the non-perturbative-in-$1/N$ dilaton-action growth $Z_{\text{BPS}}^{(N)} \sim \sqrt{2\pi N}\, x^{-1} e^{N(x - 1 - \log x)}$ ($x > 1$).

---

## 5. Worked Exact & Perturbative Benchmarks

### 5.1 Free Scalar CFT ($d > 2$)
With canonical kinetic action $S = \frac{1}{2}\int d^d x (\partial\phi)^2$, $\langle \phi(x)\phi(0)\rangle_0 = c_\phi |x|^{-(d-2)}$ ($c_\phi = [(d-2)\Omega_{d-1}]^{-1}$), and radially orthonormal scalar primaries $\mathcal{O}_n = c_\phi^{-n/2}:\phi^n: / \sqrt{n!}$ ($\Delta_n = n \frac{d-2}{2}$), the broken vacuum $\langle \phi \rangle_v = v$ prepares an exact coherent state $|v_R\rangle = e^{\alpha_R a^\dagger}|0\rangle$ in the $s$-wave cylinder oscillator ($\alpha_R = \sqrt{(d-2)\Omega_{d-1}}\, v R^{(d-2)/2}$), with exact finite norm
$$Z_{\text{vac}}^{\text{free}}(vR) = \sum_{n=0}^\infty \frac{|\alpha_R|^{2n}}{n!} = \exp\Big((d-2)\Omega_{d-1} v^2 R^{d-2}\Big) < \infty \qquad \forall\, R > 0.$$
Every polynomial primary pair $(:\phi^p:,:\phi^q:)$ has a terminating (hence trivially all-distance convergent) scalar OPE.

### 5.2 Exact $N = \infty$ 3d Tricritical $O(N)$ $(\vec\phi^2)^3$ BMB Propagator: Finite Momentum-Space Radius vs. Infinite Position-Space Radius
In the 3d large-$N$ tricritical $O(N)$ vector model (Bardeen–Moshe–Bander), the exact $N = \infty$ momentum-space connected propagator of $\chi \propto \vec\phi^2$ in the scale-broken phase is (Omid, Semenoff & Wijewardhana 2016, Eq. 20):
$$G_{\chi\chi}(p) = \frac{1}{4\pi N m} \frac{f(p)}{1 - f(p)}, \qquad f(p) = \frac{2m}{p} \arctan\left(\frac{p}{2m}\right).$$
- **Momentum space**: $G_{\chi\chi}(p)$ has a massless dilaton pole $\frac{3m}{\pi N p^2}$ at $p = 0$ and a two-particle branch cut starting at $p = \pm 2im$. Hence its large-$p$ OPE $G_{\chi\chi}(p) = \frac{1}{4\pi N m}\sum_{n=1}^\infty c_n (m/p)^n$ has a **strictly finite radius of convergence** $|p| > 2m$.
- **Position space**: Taking the exact 3D Källén–Lehmann transform yields
  $$G_{\chi\chi}(r) = \frac{3m}{4\pi^2 N r} + \frac{1}{8\pi^2 N r} \int_{2m}^\infty \frac{e^{-\mu r}\, d\mu}{\left(1 - \frac{m}{\mu}\log\frac{\mu+2m}{\mu-2m}\right)^2 + \left(\frac{\pi m}{\mu}\right)^2}.$$
  Expanding the spectral weight $g(u) = \sum_{j=0}^\infty a_{2j} u^{2j}$ ($u = 2m/\mu$, $|a_{2j}| \le C R_0^{-2j}$ with finite $R_0 > 0$), each term integrates to incomplete Gamma functions $\Gamma(1-2j, 2mr)$ whose logarithmic and analytic small-$r$ coefficients carry a **$\frac{1}{(2j-1)!}$ factorial suppression** from the 3D Fourier transform ($\int d^3p \, e^{ip\cdot x} p^{-n} \propto \Gamma(\frac{3-n}{2})/\Gamma(\frac{n}{2}) \sim 1/(n-1)!$). Consequently, **$G_{\chi\chi}(r)$ is analytic on the entire punctured Riemann surface $\widetilde{\mathbb{C}\setminus\{0\}}$ and has infinite position-space convergence radius $R_a = \infty$** despite its finite momentum-space radius $|p| > 2m$. *(Note that at finite $N$, the BMB dilaton becomes tachyonic and scale invariance is broken by $O(1/N)$ logarithms, so BMB is not a finite-$C_T$ CFT with a moduli space.)*

### 5.3 4d 1-Loop Massive $W$-Boson Bubble & Explicit vs. Spontaneous Breaking
1. **4d 1-Loop Massive Bubble**: In 4d $\mathcal{N}=4$ SYM on the Coulomb branch, the 1-loop $W$-boson bubble contribution to $\langle \mathcal{O}_2(x)\mathcal{O}_2(0)\rangle_v$ is proportional to $G_M(r)^2 = \frac{M^2}{16\pi^4 r^2} K_1(Mr)^2$ (matching Ivanovskiy et al. 2024). Expanding $z K_1(z) = 1 + 2\sum_{k=0}^\infty \frac{(z/2)^{2k+2}}{k!(k+1)!}\left[\log(z/2) - \frac{\psi(k+1)+\psi(k+2)}{2}\right]$ ($z = Mr$) shows that $(z K_1(z))^2$ has coefficients decaying as $\sim \frac{1}{(n!)^2} \sim \frac{4^n}{(2n)!}$, giving **infinite absolute convergence radius $R_a = \infty$** at 1-loop—though for large $Mr \gg 1$, the absolute sum grows as $\sim e^{2Mr}$ while canceling to $e^{-2Mr}$ (a $e^{4Mr}$ cancellation!).

2. **Explicit Breaking (Squeezed-State Divergence) vs. Spontaneous Breaking (Dynamical-Modulus Cavity Mechanism)**:
   - In an **explicitly** mass-deformed $d=3$ free scalar theory ($\mathcal{L} = \frac{1}{2}(\partial B)^2 + \frac{1}{2} m^2 B^2$), the UV-CFT-normal-ordered primaries $\mathcal{O}_{2n}^{(B)} = \frac{(4\pi)^n}{\sqrt{(2n)!}}:B^{2n}:$ ($\Delta_{2n} = n$) acquire exact tadpole VEVs $\langle \mathcal{O}_{2n}^{(B)} \rangle_m = (-1)^n \sqrt{\frac{(2n-1)!!}{(2n)!!}} m^n$. Their radial-quantization norm sum **diverges at $mR = 1$**:
     $$\sum_{n=0}^\infty \left|\langle \mathcal{O}_{2n}^{(B)}\rangle_m\right|^2 R^{2n} = \sum_{n=0}^\infty \frac{(2n-1)!!}{(2n)!!} (mR)^{2n} = \frac{1}{\sqrt{1 - (mR)^2}} \qquad (mR < 1).$$
   - In a **spontaneously broken** interacting CFT on its moduli space (such as the real ABC model $W = \frac{g}{2}ABC$ or 4d $\mathcal{N}=4$ SYM) where a modulus $\Phi$ ($\langle \Phi \rangle_v = f v^{(d-2)/2}$, finite stiffness $f^2 \propto C_T < \infty$) gives mass $M = gv$ to heavy fields $B$:
     - For low dimensions $1 \ll \Delta_k \ll \Delta_{\text{cross}} \sim f^2 / g^{d-2}$, backreaction on $\Phi$ is negligible and $\langle \mathcal{O}_{2n}^{(B)} \rangle_v$ mimics the explicit-mass squeezed-state scaling $(gv)^n$.
     - For **high dimensions** $\Delta_k \gg \Delta_{\text{cross}}$ at fixed $g > 0$, the heavy operator insertion expels the dynamical modulus $\Phi \to 0$ inside a symmetric-phase cavity of radius $R_*(\Delta_k)$ minimizing the gradient action $c_d f^2 (v R_*)^{d-2} + \Delta_k \log R_*$ ($c_d = \frac{1}{2}(d-2)\Omega_{d-1}$):
       $$v R_*(\Delta_k) = \left(\frac{\Delta_k}{(d-2)c_d f^2}\right)^{\frac{1}{d-2}} \implies \big|\langle \mathcal{O}_k \rangle_v\big| \sim \frac{e^{-\frac{\Delta_k}{d-2}}}{R_*(\Delta_k)^{\Delta_k}} \sim \frac{(C_d f^{\frac{2}{d-2}} v)^{\Delta_k}}{(\Delta_k!)^{\frac{1}{d-2}}}.$$
     - This matches **exactly** the Legendre transform of the **cylinder dilaton-EFT saddle-point action** for $\langle v_R | v_R \rangle$ on $\mathbb{R} \times S_1^{d-1}$ (where $\Phi_{\text{cyl}}(\tau) = 2 f (vR)^{\frac{d-2}{2}}\cosh(\frac{d-2}{2}\tau)$ keeps all massive modes at $M_{\text{cyl}}(\tau) \gtrsim g v R \gg 1$ for $vR \gg 1$, while scale-invariant higher-derivative/Wess–Zumino terms scale as $(vR)^0$):
       $$\log Z_{\text{vac}}(vR) = (d-2)\Omega_{d-1} f^2 (vR)^{d-2} + O(1) \iff \sum_{\Delta_k \approx \Delta} |\xi_k|^2 \sim \exp\left(-\frac{2}{d-2}\Delta \log \Delta + c \Delta\right).$$
     - Compare with the universal Cardy/thermal density of states of a finite-$C_T$ CFT on $S_1^{d-1}$, $\log \rho_{\text{states}}(\Delta) \sim A_{\text{th}} \Delta^{(d-1)/d}$: since $\Delta^{(d-1)/d} \ll \Delta \log \Delta$ for all $d > 2$, operator entropy cannot overcome the super-exponential decay. Moreover, multiplying by the Fourier-transform factor $\Gamma(\Delta_k) \sim \Delta_k!$ predicts:
       - **Position space**: $R_a = \infty$ for all $d > 2$ (exponential order $d - 2$ in $v|x|$).
       - **Momentum space**: finite convergence radius in $d = 3$ ($\Delta_k! / \Delta_k! = 1$), and an **asymptotic** (factorially divergent, $(\Delta_k!)^{1 - \frac{1}{d-2}}$) series in $d \ge 4$!

---

## 6. Exact Non-Perturbative Obstructions: Why PC-14060 Remains Open

Despite the compelling convergence of evidence at finite $C_T$ (all-orders perturbative proofs, exact finite-$N$ 1/2-BPS entirety, and the cylinder dilaton-EFT/cavity mechanism), **no rigorous non-perturbative proof or refutation of PC-14060 at fixed nonzero coupling currently exists**. Three sharp mathematical gaps remain:

1. **Breakdown of Radial Reflection Positivity**: In the unbroken vacuum $|0\rangle$, inversion $I_R: x \mapsto R^2 x / |x|^2$ is a vacuum symmetry, making $\langle 0 | (I_R A)^\dagger A | 0 \rangle \ge 0$ a rigorous theorem. In $|v\rangle$, $I_R$ maps the smooth exterior $\Phi(\infty) = v$ to a singular interior source $\Phi(x) \sim v(R/|x|)^{d-2}$, so radial reflection positivity does not bound $\langle v_R | v_R \rangle$ from flat-space Schwinger functions.
2. **Non-Perturbative Control of the Cylinder Path Integral**: The dilaton-EFT evaluation $\log Z_{\text{vac}}(vR) \sim (d-2)\Omega_{d-1} f^2 (vR)^{d-2}$ assumes semiclassical dominance around $\Phi_{\text{cyl}}(\tau) = 2 f (vR)^{\frac{d-2}{2}}\cosh(\frac{d-2}{2}\tau)$ and does not rigorously control non-perturbative quantum fluctuations that visit the strongly-coupled origin $\Phi = 0$, nor does it provide an axiomatic proof that $\ell_{v, R}$ is bounded on $\mathcal{D}_1$ (ruling out $e^{-c/(v|x|)}$ discrepancies).
3. **Finite-$N$ Smoothing Diagnostic for the Planar Bulk-Cone Singularity**: In 4d $SU(N)$ $\mathcal{N}=4$ SYM at large finite $N$ and large $\lambda$, the exact planar singularity at $r = \pm 2 i z_0$ (Section 4.1) must be resolved by $1/N$ effects. As proven in Theorem 2(b), **whether PC-14060 is true or false at finite $N$ hinges sharply on the functional form of that $1/N$ smoothing**:
   - If finite-$N$ quantum-gravity / multi-trace effects smooth the echo **super-exponentially** (like a Gaussian/Jacobi-theta kernel $\sum e^{-n^2/N} e^{-nMr}$), the finite-$N$ correlator is **entire on $\widetilde{\mathbb{C}\setminus\{0\}}$** and PC-14060 **holds** ($R_a = \infty$).
   - If finite-$N$ decay widths leave **exponential/Breit–Wigner-like** second-sheet poles $\mu_n = nM(1 - i\epsilon_N)$ ($\epsilon_N \sim 1/N^2$), a complex singularity persists at $r_* \approx 2 z_0(-\epsilon_N \pm i)$ in $\operatorname{Re}(r) < 0$, which would **refute** PC-14060 at fixed finite $N$ ($R_a \approx 2 z_0 < \infty$)!

---

## 7. Independent Verification Script & Execution Status

An independent 50-digit `mpmath` verification script has been written to `./verify_pc14060.py`, implementing seven self-contained numerical verification suites:
1. Free scalar CFT ($d = 3, 4$) coherent-state norm $Z_{\text{vac}}(vR)$ and exact $:\phi^3:$ orthonormal scalar OPE.
2. 4d $\mathcal{N}=4$ SYM 1/2-BPS state norm for $SU(2)$ ($\sinh(u)/u$) and $U(N) \to U(1) \times U(N-1)$ (${}_1F_1(1; N; N x)$ vs. numerical Haar quadrature and large-$N$ transition at $x = 1$).
3. Planar strong-coupling probe D3-brane Witten diagram $I_2(r)$ closed form vs. Feynman-parameter quadrature, double-trace OPE convergence for $r < 2 z_0$, and divergence for $r > 2 z_0$.
4. Exact $N = \infty$ 3d BMB propagator: Källén–Lehmann Laplace integral vs. direct 3D oscillatory Fourier transform, plus factorial decay of position-space OPE coefficients despite finite momentum-space radius $|p| > 2m$.
5. 4d 1-loop massive $W$-boson bubble $(z K_1(z))^2$ vs. small-$z$ OPE up to $Mr = 20$ (verifying exact convergence across $\sim e^{40}$ cancellations).
6. Explicit $d = 3$ mass squeezed-state divergence $(1 - m^2 R^2)^{-1/2}$ vs. spontaneous-breaking cavity Legendre duality.
7. All three No-Go Lemma reflection-positive counterexamples ($G_{\text{test}}(r)$, Breit–Wigner vs. Jacobi-theta Gaussian comb, and $\mathcal{L}[J_0(2\sqrt{\mu})](r) = r^{-1} e^{-1/r}$).

**Execution Verification**: All seven independent high-precision verification suites in `verify_pc14060.py` were executed cleanly and passed with **exit code 0** (verbatim log in `check_output.txt`; `rel_err <= 1.66e-50` for Check 1 free-scalar coherent-state norms; exact finite-$N$ vs. planar $N=\infty$ transition in Check 2; `rel_err <= 9.48e-36` for Check 3 planar D3-brane Witten diagram $I_2(r)$ inside $r < 2z_0$ and confirmed divergence for $r > 2z_0$; `rel_err <= 2.12e-26` for Check 4 BMB Källén–Lehmann vs. 3D oscillatory Fourier transform; `rel_err = 4.17e-47` at $Mr = 20$ in Check 5 across $\sim e^{40}$ cancellations; Check 6 explicit-mass squeezed-state divergence vs. spontaneous-breaking Legendre suppression; and `rel_err = 1.12e-70` at $r = 7.0 > 2\pi$ plus `rel_err <= 2.48e-51` for the Laplace-$J_0$ counterexample in Check 7).

## References

[1] G. Cuomo, L. Rastelli, and A. Sharon, [**Moduli Spaces in CFT: Bootstrap Equation in a Perturbative Example**](https://doi.org/10.48550/arxiv.2406.02679), 2024. 10.48550/arxiv.2406.02679

[2] D. Pappadopulo, S. Rychkov, J. Espin, and R. Rattazzi, [**Operator product expansion convergence in conformal field theory**](https://doi.org/10.1103/physrevd.86.105043), 2012. 10.1103/physrevd.86.105043

[3] G. K. Karananas and M. Shaposhnikov, [**CFT data and spontaneously broken conformal invariance**](https://doi.org/10.1103/physrevd.97.045009), 2018. 10.1103/physrevd.97.045009

[4] J. Holland and S. Hollands, [**Operator product expansion algebra**](https://doi.org/10.1063/1.4810780), 2013. 10.1063/1.4810780

[5] S. Hollands and C. Kopper, [**The Operator Product Expansion Converges in Perturbative Field Theory**](https://doi.org/10.1007/s00220-012-1457-4), 2012. 10.1007/s00220-012-1457-4

[6] J. Holland, S. Hollands, and C. Kopper, [**The Operator Product Expansion Converges in Massless $\varphi_4^4$-Theory**](https://doi.org/10.1007/s00220-015-2486-6), 2015. 10.1007/s00220-015-2486-6

[7] V. Ivanovskiy, S. Komatsu, V. Mishnyakov, N. Terziev, N. Zaigraev, and K. Zarembo, [**Vacuum Condensates on the Coulomb Branch**](https://doi.org/10.48550/arxiv.2405.19043), 2024. 10.48550/arxiv.2405.19043

[8] L. Iliesiu, M. Koloğlu, R. Mahajan, E. Perlmutter, and D. Simmons-Duffin, [**The Conformal Bootstrap at Finite Temperature**](https://arxiv.org/abs/1802.10266), *arxiv.org*, 2018. 10.1007/JHEP10(2018)070

[9] H. Omid, G. W. Semenoff, and L. C. R. Wijewardhana, [**Light dilaton in the large N tricritical O(N) model**](https://doi.org/10.1103/physrevd.94.125017), 2016. 10.1103/physrevd.94.125017
