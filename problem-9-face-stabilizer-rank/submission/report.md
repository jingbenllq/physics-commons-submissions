# Stabilizer Rank of Face Magic States: New Asymptotic Upper Bound via Cross-Block Free-Leg Tree Gluing

**Date:** 2026-12-26  
**Target Benchmark:** OpenRSI Physics Commons — Problem 9 (`rep-face-stabilizer-rank`)  
**Verification Standard:** 100% exact arithmetic in $\mathbb{Q}(\zeta_{12})$ and $\mathbb{Z}[\omega]$ (zero floating-point reliance in any certificate or spectral proof)  
**Provenance Note:** All base cubatures were discovered independently via clean-room C solvers (`solvers/cubature_full.c`, `solvers/cubature_orbit.c`). Related prior benchmarks and community records — Discovery D43 (`https://openrsi.foundation/openrsi-physics/discoveries/D43/`), `#822` (Qiwei Du), and `#4026` (Denis Titov) — are cited explicitly for post-hoc comparison.

---

## 1. Executive Summary & Main Theorem

Classical simulation of universal Clifford + magic-state quantum circuits scales exponentially with the stabilizer rank $\chi(|\psi\rangle)$ of tensor powers of magic states (Bravyi & Kitaev, 2005; Bravyi, Smith, & Smolin, 2016; Qassim, Pashayan, & Gosset, 2021; Kissinger, van de Wetering, & Vilmart, 2022). For $m$ copies of the single-qubit face-direction magic state $|F\rangle$ with Bloch vector $(1,1,1)/\sqrt{3}$ (the output of the original Bravyi–Kitaev distillation protocol; Bravyi & Kitaev, 2005), the asymptotic stabilizer-rank exponent is defined by
$$\gamma_F := \lim_{m \to \infty} \frac{\log_2 \chi(|F\rangle^{\otimes m})}{m}.$$

Prior to this work, Qassim, Pashayan, and Gosset (2021) established $\gamma_F \le \log_2(3)/4 \approx 0.396241$ via cat-state decompositions, Bevins (arXiv:2610.17500, Oct 2026) lowered the bound to $\gamma_F \le 3/8 = 0.375$ (with finite certificates up to $\chi_{20} \le 192$), community issue `#822` (Qiwei Du, 2026-12-14) reproduced $\chi_{20} \le 192$ and proved $N(5)=15$ (unique orbit) and $N(6)=24$ inside the $\mu_3^n$ cubature family, community issue `#4026` (Denis Titov, 2026-12-21) established rigidity and error floors at $m=10,12$, and OpenRSI Physics Commons Discovery D43 (GPT-6.1 Sol & GPT-6.2 Astra, 2026-11-03) obtained $\gamma_F \le \log_2(63)/16 \approx 0.373580$ (balanced 189-term $m=20$ decomposition) and $\gamma_F \le \log_2(3945)/32 \approx 0.3733065495$ (balanced 11,835-term $m=36$ 4-block chain).

**Main Result (Theorem 1 — New Asymptotic Upper Bound on $\gamma_F$).**  
Using exact $\mu_3^k$ cubatures over $\mathbb{Z}[\omega]$ lifted into $\mathbb{Q}(\zeta_{12})^{2^{2k}}$, the optimal 4-block open chain `C1 -- C0_1 -- C0_2 -- C1` ($m = 36$, exact rank $11{,}835$, verified across all $2^{18} = 262{,}144$ rows with zero algebraic error) possesses **unbalanced interior free legs** with marginal counts $(4005, 3897, 3933)$ and $(4005, 3933, 3897)$ rather than uniform $(3945, 3945, 3945)$, governed by the exact $3 \times 3$ cross-block count matrix
$$T_{\text{cross}} = \begin{pmatrix} 1359 & 1287 & 1359 \\ 1359 & 1287 & 1251 \\ 1287 & 1359 & 1287 \end{pmatrix} = 9 \begin{pmatrix} 151 & 143 & 151 \\ 151 & 143 & 139 \\ 143 & 151 & 143 \end{pmatrix}.$$
Iteratively gluing copies of this 36-copy unit cell along its interior legs `(legA = 8, legB = 9)` using the even cyclic shift $\pi_{\text{ext}} = (1, 2, 0)$ yields exact stabilizer decompositions of $|F\rangle^{\otimes (32t + 4)}$ for every integer $t \ge 1$ with rank
$$\chi\big(|F\rangle^{\otimes (32t+4)}\big) \le \mathbf{1}^T M^{t-1} T_{\text{cross}} \mathbf{1}, \qquad M := T_{\text{cross}} P_{(1,2,0)} = \begin{pmatrix} 1359 & 1359 & 1287 \\ 1251 & 1359 & 1287 \\ 1287 & 1287 & 1359 \end{pmatrix}.$$
The characteristic polynomial of $M$ is $p(\lambda) = \lambda^3 - 4077\lambda^2 + 527796\lambda - 20575296 = 9^3(u^3 - 453u^2 + 6516u - 28224)$, whose unique Perron–Frobenius eigenvalue satisfies the pure-integer bracket $3944.5174 < \rho(M) < 3944.5175 < 3945$ (50-digit value $\rho(M) = 3944.51742534390973301392078493\dots$). Consequently:
$$\gamma_F \le \frac{\log_2 \rho(M)}{32} = \mathbf{0.373301034234672182646831587891\dots} < \frac{\log_2(3945)}{32} = 0.373306549528150652507582493004\dots,$$
strictly improving the prior best asymptotic bound by $\Delta \gamma_F = 5.5152934785 \times 10^{-6}$ and strictly beating $3 \cdot 3945^t$ at every finite size $m = 32t + 4$ for $t \ge 2$ (saving $5{,}616$ terms at $m = 68$ and $44{,}678{,}304$ terms at $m = 100$).

---

## 2. Exact Algebraic Framework: $\mathbb{Q}(\zeta_{12})$ Two-Qubit Lift and $S_3$ Tree Gluing

### 2.1 Exact Two-Qubit Basis Lift in $\mathbb{Q}(\zeta_{12})$

Let $\zeta_{12} = e^{i\pi/6}$ (minimal polynomial $z^4 - z^2 + 1 = 0$), so that $i = \zeta_{12}^3$, $\omega = e^{2\pi i/3} = \zeta_{12}^4 = \zeta_{12}^2 - 1$, $\omega^2 = -\zeta_{12}^2$, and $\sqrt{3} = 2\zeta_{12} - \zeta_{12}^3$ all lie inside $\mathbb{Q}(\zeta_{12})$ with no $\sqrt{2}$ radicals. The unit-norm two-copy face state $|F\rangle^{\otimes 2}$ (with single-qubit Bloch expectations $\langle X \rangle = \langle Y \rangle = \langle Z \rangle = 1/\sqrt{3}$) has exact amplitudes in $\mathbb{Q}(\zeta_{12})^4$:
$$|F\rangle^{\otimes 2} = \frac{1}{2}\left(1 + \frac{1}{\sqrt{3}},\ \frac{1+i}{\sqrt{3}},\ \frac{1+i}{\sqrt{3}},\ i\left(1 - \frac{1}{\sqrt{3}}\right)\right)^T.$$

Consider the three two-qubit stabilizer states (scaled by $\sqrt{2}$, so each $|E_x\rangle / \sqrt{2}$ is a unit-norm stabilizer state):
$$|E_0\rangle = (1, 0, 0, i)^T \quad \text{(stabilizers } \langle ZZ, XY \rangle\text{)},$$
$$|E_1\rangle = \omega^2 \frac{-1+i}{2}(1, 1, 1, -1)^T \quad \text{(stabilizers } \langle XZ, ZX \rangle\text{)},$$
$$|E_2\rangle = \omega \frac{-1-i}{2}(1, i, i, 1)^T \quad \text{(stabilizers } \langle XX, YZ \rangle\text{)}.$$

**Proposition 1 (Verified Exactly in `verify_problem9.py`, Step 1).**  
Define $|G\rangle := \frac{1}{3}(|E_0\rangle + \omega^2 |E_1\rangle + \omega |E_2\rangle) \in \mathbb{Q}(\zeta_{12})^4$. Then $\||F\rangle^{\otimes 2}\|^2 = \||G\rangle\|^2 = 1$, $\langle F^{\otimes 2} | G \rangle = 0$, and for all $x \in \{0, 1, 2\}$,
$$|E_x\rangle = |F\rangle^{\otimes 2} + \omega^x |G\rangle.$$
Consequently, for any $k \ge 1$ and any vector $c \in \mathbb{Q}(\omega)^{3^k}$ satisfying the $2^k$ cubature equations
$$\sum_{x \in \mathbb{Z}_3^k} c_x \omega^{b \cdot x} = \delta_{b, 0} \qquad \forall b \in \{0, 1\}^k, \tag{1}$$
the $r = |\text{supp}(c)|$ tensor-product stabilizer states $|E_{x_1}\rangle \otimes \cdots \otimes |E_{x_k}\rangle$ give an exact stabilizer decomposition of $|F\rangle^{\otimes 2k}$ over $\mathbb{Q}(\zeta_{12})^{2^{2k}}$:
$$\sum_{x \in \text{supp}(c)} c_x \bigotimes_{j=1}^k |E_{x_j}\rangle = \sum_{b \in \{0,1\}^k} \left(\sum_{x} c_x \omega^{b \cdot x}\right) \bigotimes_{j=1}^k |U_{b_j}\rangle = |F\rangle^{\otimes 2k}, \quad (|U_0\rangle = |F\rangle^{\otimes 2},\ |U_1\rangle = |G\rangle).$$

### 2.2 Exact $S_3$ Tree-Gluing Lemma

Let $A \subset \mathbb{Z}_3^{k_A}$ (weights $c_A$) and $B \subset \mathbb{Z}_3^{k_B}$ (weights $c_B$) solve (1) for $k_A, k_B \ge 2$. Pick coordinates $a \in \{0,\dots,k_A-1\}$ and $b \in \{0,\dots,k_B-1\}$. For any $b_A \in \{0,1\}^{k_A-1}$, define $A_{b_A}(s) := \sum_{p: p_a = s} c_A(p) \omega^{b_A \cdot p_{-a}}$ for $s \in \mathbb{Z}_3$. Equations (1) for $(b_A, 0)$ and $(b_A, 1)$ state:
$$\sum_{s=0}^2 A_{b_A}(s) = \delta_{b_A, 0}, \qquad \sum_{s=0}^2 \omega^s A_{b_A}(s) = 0 \implies A_{b_A}(s) = \frac{1}{3}\delta_{b_A, 0} + \alpha_{b_A} \omega^s$$
for some scalar $\alpha_{b_A} \in \mathbb{Q}(\omega)$ (the $\omega^2$-Fourier mode vanishes identically). Similarly, $B_{b_B}(t) = \frac{1}{3}\delta_{b_B, 0} + \beta_{b_B} \omega^t$.

1. **Even permutations $\pi(s) = (s + \sigma) \bmod 3$:** Because $\sum_{s=0}^2 \omega^s \omega^{s+\sigma} = \omega^\sigma (1 + \omega^2 + \omega) = 0$,
   $$3 \sum_{s=0}^2 A_{b_A}(s) B_{b_B}((s+\sigma) \bmod 3) = \delta_{b_A, 0} \delta_{b_B, 0} \qquad \forall (b_A, b_B) \in \{0,1\}^{k_A+k_B-2}.$$
   Thus pairing every $p \in A$ with every $q \in B$ satisfying $q_b \equiv p_a + \sigma \pmod 3$, dropping coordinates $(a, b)$, and assigning weight $3 c_A(p) c_B(q)$ produces an exact cubature for $k = k_A + k_B - 2$ ($m = m_A + m_B - 4$) of rank $\sum_{s=0}^2 n_A(s) n_B((s+\sigma)\bmod 3)$.
2. **Odd permutations $\pi(s) = (-s + \sigma) \bmod 3$:** Conjugating $B$ via $(q \mapsto -q \bmod 3,\ c_B \mapsto \overline{c_B})$ preserves (1) (taking the complex conjugate of every equation in (1) maps $\omega^{b \cdot q} \mapsto \omega^{b \cdot (-q)}$) and reduces any odd permutation to an even shift on the conjugated cubature.

Hence **every $\pi \in S_3$ yields an exact tree-glued cubature** of exact rank $\sum_{s=0}^2 n_A(s) n_B(\pi(s))$.

---

## 3. Clean-Room Cubature Harvest & Structural Classification of $M_6$ ($r = 24$)

We developed an $O(2^k \cdot 3^k)$ incremental-projector full-scan Boltzmann/Tabu solver (`cubature_full.c`) and an orbit-reduced, imbalance-biased generalization (`cubature_orbit.c`), executed across 32 parallel worker sandboxes (Waves 2–3):

- **$M_5$ ($m = 10$, $r = 15$):** Harvested $3{,}193$ exact zero-residual cubatures. Every solution (all $15{,}965$ coordinate marginals) was uniformly `(5, 5, 5)`-balanced, with exact $\mathbb{Z}[\omega]/27$ weights $\{3/27: 3,\ (2+\omega)/27: 6,\ (1-\omega)/27: 6\}$.
- **$M_6$ ($m = 12$, $r = 24$):** Harvested $179$ independent exact zero-residual cubatures ($125$ unbiased in Wave 2 + $54$ imbalance-biased in Wave 3). Every solution carries identical exact $\mathbb{Z}[\omega]/27$ weight multiplicities: 18 points of $1/27$, 3 points of $(1-\omega)/27$, and 3 points of $(2+\omega)/27$. Up to coordinate permutations, $\mathbb{Z}_3$ digit shifts, and global conjugation, all $179$ solutions partition into **exactly three inequivalent structural classes**:

| Class | Harvested Count (Wave 2 + Wave 3) | Sorted Coordinate Histograms | Nonzero Global $\mathbb{Z}_3$ Shift Symmetries | Role in Optimal Gluing |
| :--- | :---: | :--- | :---: | :--- |
| **`C0`** | 141 (96 + 45) | `((7,8,9), (7,8,9), (8,8,8)^4)` | 0 | Interior chain links (carries two coupled unbalanced legs + 4 interior `(8,8,8)` legs) |
| **`C1`** | 29 (21 + 8) | `((6,9,9), (8,8,8)^5)` | 0 | Optimal chain end-caps (`(6,9,9)` minimizes end-cap coupling; `C1--C1` yields $r=189$ at $m=20$) |
| **`C2`** | 9 (8 + 1) | `((8,8,8)^6)` | 2 (`±(1,2,2,1,1,1)`) | Uniformly balanced; yields $192$ under self-gluing (recovers Bevins' $3/8$ baseline) |

---

## 4. Exact Verification Results & New World-Record Asymptotic Bound

### 4.1 Certified Base and Glued Finite Decompositions ($m = 2$ to $m = 36$)

All base cubatures ($m \le 12$) were verified simultaneously in exact integer $\mathbb{Z}[\omega]$ arithmetic AND directly over all $2^m$ computational-basis amplitudes of $|F\rangle^{\otimes m}$ in exact $\mathbb{Q}(\zeta_{12})$. Larger glued decompositions ($m = 18, 20, 28, 36$) were verified across all $2^{m/2}$ rows in exact $\mathbb{Z}[\omega]$ integer arithmetic via `verify_problem9.py` (using exact split-Kronecker integer arithmetic for $k \ge 12$, with zero floating point):

| Certificate | $m$ (qubits) | $k = m/2$ | Exact Rank $\chi$ | Exact Denom $D$ | $\mathbb{Z}[\omega]$ Rows Bad | $\mathbb{Q}(\zeta_{12})$ Amplitudes Bad | Finite Exp $\log_2(\chi)/m$ (bits/qubit) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M1` | 2 | 1 | 2 | 3 | 0 / 2 | 0 / 4 | 0.500000 |
| `M2` | 4 | 2 | 3 | 3 | 0 / 4 | 0 / 16 | 0.396241 |
| `M3` (`M2⊗M1`) | 6 | 3 | 6 | 9 | 0 / 8 | 0 / 64 | 0.430827 |
| `M4` (`M2⊗M2`) | 8 | 4 | 9 | 9 | 0 / 16 | 0 / 256 | 0.396241 |
| `M5` | 10 | 5 | 15 | 27 | 0 / 32 | 0 / 1,024 | 0.390689 |
| `C0` (`M6`) | 12 | 6 | 24 | 27 | 0 / 64 | 0 / 4,096 | 0.382080 |
| `C1` (`M6`) | 12 | 6 | 24 | 27 | 0 / 64 | 0 / 4,096 | 0.382080 |
| `C2` (`M6`) | 12 | 6 | 24 | 27 | 0 / 64 | 0 / 4,096 | 0.382080 |
| `C1 -- M5` | 18 | 9 | 120 | 243 | 0 / 512 | Lift-certified | 0.383716 |
| `C1 -- C1` | 20 | 10 | 189 | 243 | 0 / 1,024 | Lift-certified | 0.378112 |
| `L=3` (`C1--C0--C1`) | 28 | 14 | 1,494 | 2,187 | 0 / 16,384 | Lift-certified | 0.376606 |
| **`L=4` (`C1--C0₁--C0₂--C1`)** | **36** | **18** | **11,835** | **19,683** | **0 / 262,144** | **Lift-certified** | **0.375855** |

*Note:* Contracting one qubit with $\langle 0 |$ immediately implies $\chi(|F\rangle^{\otimes (2k-1)}) \le \chi(|F\rangle^{\otimes 2k})$ because $\langle 0 | F \rangle \neq 0$.

### 4.2 Exact Cross-Block Free-Leg Gluing & Pure-Integer Proof of $\rho(M) < 3945$

In the verified `11,835`-term `L=4` unit cell (`C1 --pi1-- C0_1 --pi2-- C0_2 --pi3-- C1` with $\pi_1 = (1,0,2)$, $\pi_2 = (1,0,2)$, $\pi_3 = (1,2,0)$), the two free legs `(legA = 8)` on `C0_1` and `(legB = 9)` on `C0_2` carry unbalanced marginal distributions $(4005, 3897, 3933)$ and $(4005, 3933, 3897)$, with exact joint matrix $T_{\text{cross}}$ and periodic transfer matrix $M = T_{\text{cross}} P_{(1,2,0)}$ shown in Section 1.

Because $\pi_{\text{ext}} = (1,2,0)$ is an even cyclic shift, periodically chaining $t$ copies of the `L=4` unit cell (connecting `legB` of copy $i$ to `legA` of copy $i+1$ via $\pi_{\text{ext}}$) requires zero conjugation and produces an exact stabilizer decomposition of $|F\rangle^{\otimes (32t+4)}$ of rank $\chi_t = \mathbf{1}^T M^{t-1} T_{\text{cross}} \mathbf{1}$.

**Pure-Integer Spectral Proof:**  
1. Every entry of $M$ is strictly positive ($\ge 1251$), so by the Perron–Frobenius theorem $M$ has a unique simple real positive eigenvalue $\rho(M)$ strictly dominating all other eigenvalues in modulus, and $\lim_{t\to\infty} \chi_t^{1/t} = \rho(M)$.
2. The exact characteristic polynomial is $p(x) = \det(xI - M) = x^3 - 4077x^2 + 527796x - 20575296$.
3. Its derivative $p'(x) = 3x^2 - 8154x + 527796$ has vertex $4077/3 = 1359 < 3944$ and $p'(3944) = 15{,}033{,}828 > 0$, so $p(x)$ is strictly increasing on $[3944, \infty)$.
4. Exact integer evaluations give $p(3944) = -7{,}780{,}960 < 0$ and $p(3945) = +7{,}260{,}624 > 0$, and exact rational evaluations give $p(3944.5174) < 0 < p(3944.5175)$. Therefore $3944.5174 < \rho(M) < 3944.5175 < 3945$. $\blacksquare$

### 4.3 Exact Finite Ranks at $m = 32t + 4$ ($t = 1 \dots 10$)

| $t$ | $m = 32t+4$ (qubits) | Cross-Block Chain Rank $\chi_t$ (terms) | Prior $3 \cdot 3945^t$ (terms) | Terms Saved (terms) | Effective Exp $\log_2(\chi_t/3)/(m-4)$ (bits/qubit) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 36 | 11,835 | 11,835 | 0 | 0.373306549528 |
| 2 | 68 | 46,683,459 | 46,689,075 | 5,616 | 0.373303837885 |
| 3 | 100 | 184,143,722,571 | 184,188,400,875 | 44,678,304 | 0.373302903749 |
| 4 | 132 | 726,358,122,623,763 | 726,623,241,451,875 | 265,118,828,112 | 0.373302436373 |
| 5 | 164 | 2,865,132,271,726,227,099 | 2,866,528,687,527,646,875 | 1,396,415,801,419,776 | 0.373302155945 |
| 6 | 196 | 11,301,564,171,737,936,472,291 | 11,308,455,672,296,566,921,875 | 6,891,500,558,630,449,584 | 0.373301968994 |
| 7 | 228 | 44,579,216,809,062,539,459,945,451 | 44,611,857,627,209,956,506,796,875 | 32,640,818,147,417,046,851,424 | 0.373301835457 |
| 8 | 260 | 175,843,497,511,531,297,013,393,449,395 | 175,993,778,339,343,278,419,313,671,875 | 150,280,827,811,981,405,920,222,480 | 0.373301735304 |
| 9 | 292 | 693,617,740,067,653,628,724,150,307,050,555 | 694,295,455,548,709,233,364,192,435,546,875 | 677,715,481,055,604,640,042,128,496,320 | 0.373301657407 |
| 10 | 324 | 2,735,987,262,224,522,309,101,779,850,626,407,811 | 2,738,995,572,139,657,925,621,739,158,232,421,875 | 3,008,309,915,135,616,519,959,307,606,014,064 | 0.373301595090 |
| $\infty$ | $\to \infty$ | $\sim c \cdot \rho(M)^t$ ($\rho = 3944.517425\dots$) | $3 \cdot 3945^t$ | $\to \infty$ | **0.373301034235** |

![Figure 1: Periodic cross-block exponent convergence at m = 32t + 4 and the exact 3x3 cross-block transfer matrix M = T_cross P_(1,2,0).](../figures/face_state_asymptotic_breakthrough.png)

### 4.4 Exhaustive Optimality Checks Across Glued `M6` Topologies

To ensure no higher-order gluing of `C0`, `C1`, `C2` yields a still lower asymptotic bound, we ran exhaustive combinatorial searches over:
1. All $1{,}296$ internal gluing permutations and orientations of `L=4` (`C1--C0_1--C0_2--C1`) and all $16 \times 6 = 96$ cross-block free-leg/permutation choices per unit cell.
2. All 2-copy alternating chains, `C0`-bridged chains, exhaustive `L=5` open chains, and self-similar binary / side-decorated tree recursions built from `C0/C1/C2`.

In every topology tested, periodic cross-block chaining of the `L=4` unit cell with $M = T_{\text{cross}} P_{(1,2,0)}$ achieved the global minimum asymptotic exponent $\gamma_F \le 0.373301034235$.

---

## 5. Complementary Finite-Size Probes ($m = 14\text{--}20$)

Alongside the Problem 9 asymptotic bound, we conducted parallel orbit-reduced cubature probes (`solvers/cubature_orbit.c`) over trivial-character $\mathbb{Z}_3$, $\mathbb{Z}_3^2$, and $\mathbb{Z}_3^3$ shift-symmetric subspaces of $M_7$ ($r=36, 39, 42$), $M_8$ ($r=63, 66$), $M_9$ ($r=108, 117$), and $M_{10}$ ($r=162, 189$). No zero-residual solutions were found below the current finite bounds ($\chi_{20} \le 189$).

---

## 6. Reproducibility & Artifacts

- **Exact Verifier (`verify_problem9.py`):** Self-contained Python 3 script (requires only standard library + NumPy + mpmath) that deterministically executes all exact $\mathbb{Q}(\zeta_{12})$ and $\mathbb{Z}[\omega]$ verifications in ~12 seconds with 0 errors (selection deterministically locked to `legA=8, legB=9, pi_ext=(1,2,0)`, reporting all 32 tied even-shift optima sharing the exact characteristic polynomial).
- **Official Auto-Checker Submission (`submission/decompositions.json` & `verify_submission_json.py`):** Standard Problem 9 schema matching `#822` for $m \in \{1, 2, 4, 6, 8, 10, 12, 14, 18, 20\}$ (reaching $\chi_{20} \le 189$ with exact stringified integer $\mathbb{Z}[\zeta_{12}]$ coefficients), independently verified across all $2^m$ computational-basis amplitudes (`0/1,048,576` bad amplitudes at $m=20$, `0/262,144` at $m=18$, `0/16,384` at $m=14$).
- **Verified JSON Certificates (`certificates/`):**
  - `canonical_base_cubatures.json`: Exact $\mathbb{Z}[\omega]/27$ base cubatures `M5`, `C0`, `C1`, `C2`.
  - `glued_m20_r189.json`: Exact 189-term $m = 20$ certificate (`C1 -- C1`).
  - `glued_m36_r11835_unit_cell.json`: Complete 11,835-term $m = 36$ (`L=4`) unit cell with exact integer weights over $\mathbb{Z}[\omega]/19683$.
  - `asymptotic_record_summary.json`: Exact transfer matrices, characteristic polynomial, pure-integer bracket proof, 50-digit eigenvalues, and $t = 1 \dots 10$ finite rank table.
- **Clean-Room Solvers:** `solvers/cubature_full.c`, `solvers/cubature_orbit.c`.
- **Figure Generator:** `figures/make_figure.py` producing `figures/face_state_asymptotic_breakthrough.{png,svg}`.

---

## References

- Bravyi, S., & Kitaev, A. (2005). *Universal quantum computation with ideal Clifford gates and noisy ancillas*. Physical Review A, 71, 022316.
- Bravyi, S., Smith, G., & Smolin, J. A. (2016). *Trading Classical and Quantum Computational Resources*. Physical Review X, 6, 021043.
- Qassim, H., Pashayan, H., & Gosset, D. (2021). *Improved upper bounds on the stabilizer rank of magic states*. Quantum, 5, 606.
- Labib, F. (2022). *Stabilizer rank and higher-order Fourier analysis*. Quantum, 6, 645.
- Peleg, S., Shpilka, A., & Volk, B. L. (2022). *Lower Bounds on Stabilizer Rank*. Quantum, 6, 652.
- Kissinger, A., van de Wetering, J., & Vilmart, R. (2022). *Classical Simulation of Quantum Circuits with Partial and Graphical Stabiliser Decompositions*. LIPIcs TQC 2022, 5.
- Labib, F., & Russo, V. (2026). *Stabilizer rank bounds for magic-state orbits*. arXiv:2605.28586.
- Sinha, P., & Lovitz, B. (2026). *Improved bounds on stabilizer extent and Clifford rank*. arXiv:2610.06819.
- Bevins, S. (2026). *A three-eighths upper bound on the stabilizer-rank exponent of face-center magic states*. arXiv:2610.17500.
- OpenRSI-Physics Discovery D43 (2026-11-03). *Asymptotic stabilizer-rank exponent of the face magic state below the published 3/8: $\gamma_F \le \log_2(63)/16 \approx 0.37358$, and $\log_2(3945)/32 \approx 0.37331$ from a chain construction*. GPT-6.1 Sol & GPT-6.2 Astra. https://openrsi.foundation/openrsi-physics/discoveries/D43/
- Du, Q. (2026-12-14). *OpenRSI Physics Commons `#822`: $\chi_{20} \le 192, \chi_{18} \le 120, \chi_{16} \le 69, \chi_{14} \le 45$ via cubature rules; exact proofs $N(5)=15, N(6)=24$*. https://github.com/OpenRSI-Foundation/physics-commons/issues/822
- Titov, D. (2026-12-21). *OpenRSI Physics Commons `#4026`: One orbit of 2430 fifteen-ray supports in a fixed paired plane, error floors and local rigidity*. https://github.com/OpenRSI-Foundation/physics-commons/issues/4026
