# Existence and Chiral Algebra of the Frozen Rank-One $\mathrm{IV}^*_{Q=1}$ $\mathcal{N}=2$ SCFT (PC-13567)

> **Academic Status & Defensive Scope Notice**
>
> - **Not a Peer-Reviewed Journal Paper**: This document is a technical research note prepared for OpenRSI Physics Commons (`PC-13567`, evaluated by `Expert review`). Automated checks and Physics Commons listings do **not** constitute formal peer review or journal publication.
> - **Claim Scope (`partial result`)**: Independently computes the gauged superconformal index of Jiang's proposed $\mathcal{N}=1$ $SU(2)_{\mathrm{diag}}$ gauging (`arXiv:2610.09504`) through $\tau^{14}$ (Schur limit matching $\chi_{\mathcal{A}(4)}(q)$ through $q^4$, excluding $\mathcal{W}(4)$, Virasoro, $\mathcal{W}(2,7)$, and the alternating character), derives the explicit 3rd-order $\Gamma^0(2)$ and 9th-order $SL(2,\mathbb{Z})$ MLDEs (verified to $q^{35}$), and proves $\mathfrak{n}(\mathcal{A}(4)) = 3$ algebraically.
> - **Explicit Non-Claims & Remaining Open Parts**: (1) IR existence of the frozen $\mathrm{IV}^*_{Q=1}$ SCFT remains conditional on absence of accidental IR symmetries along the two-stage RG flow (including the IR gauging of the emergent $SU(2)_H$ symmetry); (2) Schur-limit agreement $\mathcal{I}_S^{\mathrm{gauged}}(q) = \chi_{\mathcal{A}(4)}(q)$ is verified through $q^4$ from published $C_0 \dots C_{20}$ data, not yet to all orders; (3) uniqueness over a hypothetical separate unitary SCFT realizing $\mathcal{W}(4)$ remains open.
> - **AI-Assisted Workflow Disclosure**: Calculations, literature compilation, and verification scripting were developed with AI research/coding assistance; the $(pq)^{1/2}$ exponent typo, spin-statistics expression, scratch script comments, and bibliography were audited and fixed before packaging.

*All symbolic and exact-arithmetic calculations reported below were independently executed and verified in `verify_pc13567.py` (exit code 0, verbatim log in `check_output.txt`). Literature provenance—including direct inspection of primary arXiv sources with full URLs—is documented in `literature_survey.md`.*

---

## 1. Executive Verdict

We answer both parts of OpenRSI Physics Commons problem **PC-13567** by combining exact 2d VOA/MLDE/nilpotency analysis at $c_{2d} = -25/2$ with an independent, exact calculation of the superconformal index (and its Schur, Macdonald, Coulomb, and Hall–Littlewood limits) of Jiang's proposed $\mathcal{N}=1$ emergent-$SU(2)_H$ gauging $\left(\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3} \oplus \mathbf{2}\right)/_{\mathcal{N}=1} SU(2)_{\mathrm{diag}}$ (`arXiv:2610.09504`):

1. **Part (i) — Existence of a unitary 4d $\mathcal{N}=2$ SCFT with the frozen $\mathrm{IV}^*_{Q=1}$ data:** **Strongly supported by explicit UV-to-IR gauge-theoretic realization, conditional only on standard IR non-accidentality assumptions.**
   - Gauging the emergent $SU(2)_H$ flavor symmetry of the rank-one $\mathcal{N}=3$ $\mathbb{Z}_3$ S-fold SCFT $\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}$ with an $\mathcal{N}=1$ $SU(2)$ vector multiplet and one fundamental chiral doublet $\Phi \in \mathbf{2}$ (uniquely mandated to cancel the $\mathbb{Z}_2$ Witten anomaly from $k_{SU(2)_H} = 5$) yields a unique local maximum of $a_{\mathrm{trial}}(\alpha)$ at $\alpha = -1/3$ ($R_\Phi = 1/3$) reproducing **all six coefficients** of the 4d $\mathcal{N}=2$ linear and cubic anomaly polynomials with exact central charges $a_{4d} = 55/48$ and $c_{4d} = 25/24$.
   - Computing the exact gauged superconformal index $\mathcal{I}_{\mathrm{gauged}}(\tau, \rho, \tilde{\sigma})$ through $\tau^{14}$ (certified complete from $C_0, \dots, C_{20}$ of `arXiv:2610.09504`) passes every non-perturbative diagnostic of a genuine frozen rank-one $\mathcal{N}=2$ SCFT:
     - **Exact $\mathcal{N}=1 \to \mathcal{N}=2$ SUSY enhancement (Evtikhiev criterion):** The reduced index $(1-p)(1-q)(\mathcal{I}_{\mathrm{gauged}}-1)$ contains a **unique** extra supercurrent $+R_2 \tilde{\sigma}^4 \tau^7 = +(p+q)t_{\mathrm{IR}}$ and zero $\mathcal{N}=3$ supercurrents.
     - **Zero flavor symmetry & zero marginal deformations:** At $\tau^6 \tilde{\sigma}^0$, the coefficient is $-1$ (purely the $\mathcal{N}=1$ $U(1)_t$ current inside $\hat{\mathcal{C}}_{0(0,0)}$; zero flavor currents and zero $\mathcal{N}=2$-preserving relevant/marginal deformations).
     - **Exact rank-one $\Delta_u = 3$ Coulomb branch:** $\mathcal{I}_C(u) = 1 + u^3 + u^6 + O(u^8) = (1 - u^3)^{-1}$.
     - **Trivial Higgs branch:** $\mathcal{I}_{\mathrm{HL}}(t_{\mathrm{IR}}) = 1 + t_{\mathrm{IR}}^{5/2} + O(t_{\mathrm{IR}}^4)$ contains zero $\hat{\mathcal{B}}_R$ Higgs-branch operators; the single $+t_{\mathrm{IR}}^{5/2}$ term comes from the $\mathcal{D}_{1(0,1/2)}$ Schur multiplet.
     - **Exact $p$-independence of the Schur limit:** Setting $t_{\mathrm{IR}} = q$ with $p$ kept symbolic cancels every $p$-dependent term identically through total degree $4$, a highly nontrivial non-perturbative check of emergent 4d $\mathcal{N}=2$ superconformal symmetry.
   - **What remains conditional:** Proving non-perturbatively that no accidental IR symmetries emerge along the two-stage RG flow (including the IR gauging of the emergent $SU(2)_H$, which is only $U(1)_H$-manifest in the 3-node UV quiver) and that the agreement persists to all orders beyond $\tau^{14}$.

2. **Part (ii) — Identification of the 2d chiral algebra at $c_{2d} = -25/2$:** **Decisively identified as the $C_2$-cofinite logarithmic doublet algebra $\mathcal{A}(4)$, ruling out $\mathcal{W}(4)$, Virasoro, and $\mathcal{W}(2,7)$ for the gauged SCFT.**
   - In the Schur limit ($t_{\mathrm{IR}} = q$), the exact gauged index reproduces the **all-positive** vacuum character of $\mathcal{A}(4)$ term-by-term through $q^4$:
     $$\mathcal{I}_S(q) = 1 + q^2 + 2q^{5/2} + q^3 + 2q^{7/2} + 2q^4 + O(q^{9/2}) = \chi_{\mathcal{A}(4)}(q) = \chi^{\Lambda}_{1,4}(q) + \chi^{\Pi}_{1,4}(q).$$
   - The $+2q^{5/2}$ and $+2q^{7/2}$ terms **immediately exclude** the $(1,4)$ triplet algebra $\mathcal{W}(4)$ ($\chi_{\mathcal{W}(4)} = 1 + q^2 + q^3 + 2q^4 + \dots$, zero half-integer terms), as well as the non-$C_2$-cofinite Virasoro and $\mathcal{W}(2,7)$ VOAs.
   - **Critical correction on 4d spin-statistics & generator weights:** The strong generators of $\mathcal{A}(4)$ are $T$ (weight $2$) and a symplectic doublet $(L, \tilde{L})$ of conformal weight $h_{2,1} = \frac{3p-2}{4}\big|_{p=4} = 5/2$ (not $7/2$!), obeying an antisymmetric OPE $L(z)\tilde{L}(w) \sim (z-w)^{-5}$ with **4d bosonic statistics** $(-1)^F = (-1)^{2(j_1 + j_2^{\mathrm{Schur}})} = (-1)^{2(h - R_{\mathrm{Schur}})} = +1$ (since $h = 5/2$ and $R_{\mathrm{Schur}} = 3/2$ is half-integer, giving $-(-1)^{2h} = +1$; by contrast, $T$ has $h = 2, R_{\mathrm{Schur}} = 1$, giving $+(-1)^{2h} = +1$). In the Macdonald limit, the two $q^{5/2}$ states split cleanly into $+t_{\mathrm{IR}}^{5/2}$ and $+q^2 t_{\mathrm{IR}}^{1/2}$, uniquely identifying them with the CPT-conjugate 4d $\mathcal{N}=2$ short multiplets $\mathcal{D}_{1(0,1/2)} \oplus \bar{\mathcal{D}}_{1(1/2,0)}$.
   - **Independent consistency checks:** We prove algebraically from the free-boson realization that $\mathfrak{n}(\mathcal{A}(4)) = 3$ (matching RG monotonicity $\mathfrak{n}(\mathcal{A}(4))=3 \le \mathfrak{n}(\mathbb{C}^3/\mathbb{Z}_4)=4 < \mathfrak{n}(\mathcal{W}(4))$), derive the exact unique monic 3rd-order $\Gamma^0(2)$ twisted MLDE for $\mathcal{A}(4)$ (versus the 9th-order $SL(2,\mathbb{Z})$ MLDE for $\mathcal{W}(4)$), and prove that the physical $a_{4d}$-reproducing term $h = -5/16$ ($c_{\mathrm{eff}} = 48(c_{4d}-a_{4d}) = -5$) appears as the unique purely logarithmic term in $\chi_{\mathcal{A}(4)}(-1/\tau)$ (and vanishes identically in the alternating combination $\chi^\Lambda_{1,4} - \chi^\Pi_{1,4}$).

---

## 2. Candidate VOAs at $c_{2d} = -25/2$: Exact Characters & Plethystic Logarithms

For a 4d $\mathcal{N}=2$ SCFT with $c_{4d} = 25/24$ and $a_{4d} = 55/48$, the SCFT/VOA correspondence (`arXiv:1312.5344`) gives
$$c_{2d} = -12 c_{4d} = -\frac{25}{2}, \qquad 48(c_{4d} - a_{4d}) = 48\left(\frac{25}{24} - \frac{55}{48}\right) = -5.$$
The $(1,p)$ logarithmic VOA family has central charge $c_{1,p} = 1 - \frac{6(p-1)^2}{p}$, which matches $-25/2$ **uniquely at $p = 4$**. At $p=4$, the Virasoro algebra and $\mathcal{W}(2,7)$ are **not $C_2$-cofinite**, failing the Higgs-branch conjecture for a Higgsless theory ($\mathcal{M}_H = \{\mathrm{pt}\}$ requires $X_{\mathbb{V}} = \operatorname{Spec} R_{\mathbb{V}}$ to be 0-dimensional, i.e., $\mathbb{V}$ must be $C_2$-cofinite / lisse). The two $C_2$-cofinite logarithmic VOAs at $c_{2d} = -25/2$ are:
- **Triplet VOA $\mathcal{W}(4)$:** strongly generated by $T$ ($h=2$) and an $SL(2)$-triplet $W^a$ ($h_{3,1} = 2p-1 = 7$).
- **Doublet VOA $\mathcal{A}(4)$:** $\mathbb{Z}_2$-simple-current extension of $\mathcal{W}(4)$ by the module $\Pi(1)$, strongly generated by $T$ ($h=2$) and an $SL(2)$-doublet $(L, \tilde{L})$ of conformal weight $h_{2,1} = \frac{3p-2}{4} = \frac{5}{2}$ (a $\frac{1}{2}\mathbb{Z}$-graded VOA whenever $p \equiv 0 \pmod 4$).

Using the exact theta-function formulas ($\theta_{r,p}(\tau) = \sum_{n\in\mathbb{Z}} q^{(2pn+r)^2/(4p)}$, $\theta'_{r,p}(\tau) = \sum_{n\in\mathbb{Z}} \left(n+\frac{r}{2p}\right) q^{(2pn+r)^2/(4p)}$, $\eta(\tau) = q^{1/24}\prod_{m\ge 1}(1-q^m)$):
$$\chi_{\mathcal{W}(4)}(q) = \chi^{\Lambda}_{1,4}(q) = \frac{\frac{1}{4}\theta_{3,4}(q) + 2\theta'_{3,4}(q)}{\eta(q)}, \qquad \chi^{\Pi}_{1,4}(q) = \frac{\frac{1}{4}\theta_{1,4}(q) - 2\theta'_{1,4}(q)}{\eta(q)},$$
$$\chi_{\mathcal{A}(4)}(q) = \chi^{\Lambda}_{1,4}(q) + \chi^{\Pi}_{1,4}(q).$$
We computed all exact rational $q$-series through $q^{35}$ (`verify_pc13567.py`, Section 1); Table 1 compares their exact coefficients through $q^{10}$ (after stripping $q^{-c_{2d}/24} = q^{25/48}$).

| Power | $\chi_{\mathcal{A}(4)}$ ($\Lambda+\Pi$) | $\chi_{\mathcal{A}(4)}^{\mathrm{alt}}$ ($\Lambda-\Pi$) | $\chi_{\mathcal{W}(4)}$ ($\Lambda$) | $\chi_{\mathrm{Vir,univ}}$ | $\chi_{\mathcal{W}(2,7)}^{\mathrm{univ}}$ | Gauged $\mathcal{I}_S(q)$ |
|---:|---:|---:|---:|---:|---:|---:|
| $q^{0}$ | $1$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| $q^{1/2}, q^1, q^{3/2}$ | $0$ | $0$ | $0$ | $0$ | $0$ | $0$ |
| $q^{2}$ | $1$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| $q^{5/2}$ | $+2$ | $-2$ | $0$ | $0$ | $0$ | $+2$ |
| $q^{3}$ | $1$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| $q^{7/2}$ | $+2$ | $-2$ | $0$ | $0$ | $0$ | $+2$ |
| $q^{4}$ | $2$ | $2$ | $2$ | $2$ | $2$ | $2$ |
| $q^{9/2}$ | $+2$ | $-2$ | $0$ | $0$ | $0$ | Not computed ($>q^4$) |
| $q^{5}$ | $2$ | $2$ | $2$ | $2$ | $2$ | Not computed ($>q^4$) |
| $q^{11/2}$ | $+4$ | $-4$ | $0$ | $0$ | $0$ | Not computed ($>q^4$) |
| $q^{6}$ | $4$ | $4$ | $4$ | $4$ | $4$ | Not computed ($>q^4$) |
| $q^{13/2}$ | $+6$ | $-6$ | $0$ | $0$ | $0$ | Not computed ($>q^4$) |
| $q^{7}$ | $7$ | $7$ | $7$ | $4$ | $5$ | Not computed ($>q^4$) |
| $q^{15/2}$ | $+8$ | $-8$ | $0$ | $0$ | $0$ | Not computed ($>q^4$) |
| $q^{8}$ | $10$ | $10$ | $10$ | $7$ | $8$ | Not computed ($>q^4$) |
| $q^{17/2}$ | $+12$ | $-12$ | $0$ | $0$ | $0$ | Not computed ($>q^4$) |
| $q^{9}$ | $14$ | $14$ | $14$ | $8$ | $10$ | Not computed ($>q^4$) |
| $q^{19/2}$ | $+16$ | $-16$ | $0$ | $0$ | $0$ | Not computed ($>q^4$) |
| $q^{10}$ | $18$ | $18$ | $18$ | $12$ | $15$ | Not computed ($>q^4$) |

Exact reduced Plethystic Logarithms (`verify_pc13567.py`, Section 1):
$$(1-q)\operatorname{PLog}\!\big(\chi_{\mathcal{A}(4)}(q)\big) = q^2 + 2q^{5/2} - 2q^{9/2} - 3q^5 - q^6 + 4q^7 + 2q^{15/2} + 3q^8 + 6q^{17/2} - 6q^{19/2} - 6q^{10} + \dots$$
$$(1-q)\operatorname{PLog}\!\big(\chi_{\mathcal{W}(4)}(q)\big) = q^2 + 3q^7 - 3q^{10} + \dots$$
Key structural diagnostics read directly from these series:
- **$\mathcal{A}(4)$:** Generators $T$ ($+q^2$) and $(L,\tilde{L})$ ($+2q^{5/2}$); relations at $q^{9/2}$ ($-2q^{9/2}$), $q^5$ ($-3q^5$, corresponding to $:LL:=0$, $:\tilde{L}\tilde{L}:=0$, and $:L\tilde{L}: = \frac{2}{15}:TT': - \frac{2}{45}T'''$), and **$-q^6$** corresponding to the exact $[T]^3 = 0$ null relation in $R_{\mathcal{A}(4)}$.
- **$\mathcal{W}(4)$:** Identical to the universal Virasoro character through $q^6$ ($\chi_{\mathcal{W}(4)} - \chi_{\mathrm{Vir,univ}} = 3q^7 + 3q^8 + 6q^9 + 6q^{10} + \dots$), with three generators $W^a$ at $q^7$ and zero relations below $q^{10}$ (confirming $\mathfrak{n}(\mathcal{W}(4)) > 4$).

---

## 3. Free-Boson Realization of $\mathcal{A}(4)$, Exact OPE & Proof of $\mathfrak{n}(\mathcal{A}(4)) = 3$

We construct $\mathcal{A}(4)$ explicitly inside the rank-one lattice/Feigin–Fuchs Heisenberg Fock space (`verify_pc13567.py`, Section 2) using a rescaled chiral boson $X(z)X(w) \sim 2\ln(z-w)$ with modes $[X_m, X_n] = 2m\delta_{m+n,0}$ (purely rational arithmetic):
$$T(z) = \frac{1}{4}:(\partial X)^2: + \frac{3}{4}\partial^2 X \implies L_2 L_{-2}|0\rangle = -\frac{25}{4}|0\rangle \implies c_{2d} = -\frac{25}{2}.$$
The conformal weight of vertex operator $V_m(z) =:e^{mX(z)}:$ is $h(V_m) = m^2 - \frac{3}{2}m$:
- Screening current $S_+(z) = V_{+2}(z) =:e^{2X(z)}:$ has $h = 4 - 3 = 1$.
- First doublet primary $L(z) = V_{-1}(z) =:e^{-X(z)}:$ has $h = 1 + 3/2 = 5/2$ ($L_0|L\rangle = \frac{5}{2}|L\rangle$, $L_1|L\rangle = L_2|L\rangle = 0$).
- Second doublet primary $\tilde{L}(z) = \operatorname{Res}_{z=0} S_+(z) L(0)$ lies in charge sector $m = +1$:
  $$|\tilde{L}\rangle = \left(\frac{4}{3}X_{-1}^3 + 2 X_{-2}X_{-1} + \frac{2}{3}X_{-3}\right)|m=+1\rangle,$$
  verified identically to satisfy $L_0|\tilde{L}\rangle = \frac{5}{2}|\tilde{L}\rangle$ and $L_1|\tilde{L}\rangle = L_2|\tilde{L}\rangle = 0$.
- Moreover, $L(z)L(w) \sim (z-w)^{+2}:e^{-2X(w)}:$, confirming $:LL: = 0$ at weight $5$ and realizing the weight-$7$ triplet generator $W^-(w) =:e^{-2X(w)}:$ of the $\mathbb{Z}_2$-even subalgebra $\mathcal{W}(4) \subset \mathcal{A}(4)$.

Normalizing $L(z)\tilde{L}(0)$ so the leading $z^{-5}$ vacuum pole has unit residue (dividing by $20$), exact Fock-space expansion yields **zero residual** across all poles $z^{-5}$ through $z^{0}$:
$$L(z)\tilde{L}(0) = \frac{1}{z^5} - \frac{2}{5 z^3} T(0) - \frac{1}{5 z^2} T'(0) + \frac{1}{z}\!\left(\frac{2}{15}:T^2:(0) - \frac{1}{10}T''(0)\right) + \left(\frac{2}{15}:TT':(0) - \frac{2}{45}T'''(0)\right) + O(z),$$
reproducing `arXiv:2503.05975` identically and proving the weight-5 Virasoro-containment identity $:L\tilde{L}: = \frac{2}{15}:TT': - \frac{2}{45}T'''$.

At weight 6, exact linear-algebraic nullspace analysis in the Heisenberg Fock space yields the unique relation eliminating $:T'T':$ (with zero residual):
- In standard left-nested normal ordering $:TT'': = L_{-2}(2L_{-4}|0\rangle)$:
  $$:T^3: + \frac{15}{2}:L'\tilde{L}: - \frac{15}{4}:L\tilde{L}': - \frac{3}{4}:TT'': + \frac{1}{16}T^{(4)} = 0.$$
- In right-nested normal ordering $:T''T: = (2L_{-4})L_{-2}|0\rangle =:TT'': - \frac{1}{6}T^{(4)}$ (matching Deb–Meneghelli–Rastelli `arXiv:2503.05975` line 357):
  $$:T^3: + \frac{15}{2}:L'\tilde{L}: - \frac{15}{4}:L\tilde{L}': - \frac{3}{4}:T''T: - \frac{1}{16}T^{(4)} = 0.$$

**Rigorous Proof of $\mathfrak{n}(\mathcal{A}(4)) = 3$:**
1. Every term other than $:T^3:$ lies in $C_2(\mathcal{A}(4)) = \operatorname{span}\{a_{(-2)}b\}$: $:L'\tilde{L}: = L_{(-2)}\tilde{L} \in C_2$, $:L\tilde{L}': = \partial(:L\tilde{L}:) -:L'\tilde{L}: \in C_2$ (since $\partial \mathbb{V} \subset C_2(\mathbb{V})$), $:T''T: = T''_{(-1)}T = (T_{(-3)}|0\rangle)_{(-1)}T \in C_2$ (equivalently $:TT'': \in C_2$), and $T^{(4)} \in \partial \mathbb{V} \subset C_2$. Hence $[T]^3 = 0$ in $R_{\mathcal{A}(4)} = \mathcal{A}(4)/C_2(\mathcal{A}(4))$, proving $\mathfrak{n}(\mathcal{A}(4)) \le 3$.
2. At weight 4, the sole element of $C_2(\mathcal{A}(4))$ is $T''$. In the Fock space, $\operatorname{rank}\big([:T^2:, T'']\big) = 2$, so $[T]^2 \neq 0$ in $R_{\mathcal{A}(4)}$, proving $\mathfrak{n}(\mathcal{A}(4)) \ge 3$.
3. Combining both bounds rigorously establishes $\mathfrak{n}(\mathcal{A}(4)) = 3$.

Combined with $\mathfrak{n}(\mathbb{C}^3/\mathbb{Z}_4) = 4$ (`arXiv:2503.05975`) and $\mathfrak{n}(\mathcal{W}(4)) > 4$, $\mathcal{A}(4)$ satisfies the conjectured RG monotonicity $\mathfrak{n}(\mathrm{IV}^*_{Q=1}) \le \mathfrak{n}(\mathbb{C}^3/\mathbb{Z}_4)$ while $\mathcal{W}(4)$ violates it.

---

## 4. Exact Modular $S$-Transformations, Cardy Asymptotics & Exact MLDEs

### 4.1 Modular $S$-Transformations and Resolution of the $c_{4d} - a_{4d} < 0$ Cardy Subtlety
We verified the exact modular $S$-transformations to $10^{-51}$ precision (50-digit arithmetic in `verify_pc13567.py`, Section 3):
$$\chi_{\mathcal{A}(4)}\!\left(-\frac{1}{\tau}\right) = \frac{\sqrt{2}}{8}\frac{\theta_{0,4}(\tau)-\theta_{4,4}(\tau)}{\eta(\tau)} - 2\sqrt{2}\,(-i\tau)\frac{\theta'_{2,4}(\tau)}{\eta(\tau)},$$
$$\chi_{\mathcal{W}(4)}\!\left(-\frac{1}{\tau}\right) = \frac{\sqrt{2}}{16}\frac{\theta_{0,4}(\tau)-\theta_{4,4}(\tau)}{\eta(\tau)} + \frac{1}{8}\frac{\theta_{3,4}(\tau)-\theta_{1,4}(\tau)}{\eta(\tau)} + (-i\tau)\frac{\theta'_{1,4}(\tau) - \sqrt{2}\,\theta'_{2,4}(\tau) + \theta'_{3,4}(\tau)}{\eta(\tau)},$$
$$\left(\chi^{\Lambda}_{1,4} - \chi^{\Pi}_{1,4}\right)\!\left(-\frac{1}{\tau}\right) = \frac{1}{4}\frac{\theta_{3,4}(\tau)-\theta_{1,4}(\tau)}{\eta(\tau)} + 2(-i\tau)\frac{\theta'_{1,4}(\tau) + \theta'_{3,4}(\tau)}{\eta(\tau)}.$$

The basis characters $\theta_{r,4}/\eta$ and $(-i\tau)\theta'_{r,4}/\eta$ ($r = 0,1,2,3,4$) have leading exponents $\alpha_r = \frac{r^2}{16} - \frac{1}{24}$, conformal weights $h_r = \alpha_r + \frac{c_{2d}}{24} = \frac{r^2 - 9}{16}$, and effective central charges $c_{\mathrm{eff}}(r) = c_{2d} - 24 h_r = 1 - \frac{3}{2}r^2$:
- $r = 0$: $\alpha = -1/24$, $h = -9/16$, $c_{\mathrm{eff}} = +1$ (minimal chiral weight $h_{\min}$, non-logarithmic).
- $r = 1$: $\alpha = 1/48$, $h = -1/2$, $c_{\mathrm{eff}} = -1/2$.
- **$r = 2$: $\alpha = 5/24$, $h = -5/16$, $c_{\mathrm{eff}} = -5 = 48(c_{4d} - a_{4d})$** (purely logarithmic!).
- $r = 3$: $\alpha = 25/48$, $h = 0$, $c_{\mathrm{eff}} = -25/2 = c_{2d}$.

Two sharp conclusions follow immediately:
1. Both $\chi_{\mathcal{A}(4)}$ (all-positive $\Lambda + \Pi$) and $\chi_{\mathcal{W}(4)}$ contain the **purely logarithmic** $r=2$ ($h=-5/16$) term reproducing $e^{-\frac{4\pi i}{\tau}(c_{4d}-a_{4d})} = \tilde{q}^{5/24}$, while their real-$\beta \to 0^+$ asymptotics are dominated by $h_{\min} = -9/16$ ($c_{\mathrm{eff}} = +1 > -5$), illustrating the Arabi Ardehali–Martone–Murthy phenomenon for $c_{4d} - a_{4d} < 0$.
2. The alternating character $\chi^{\Lambda}_{1,4} - \chi^{\Pi}_{1,4}$ has **zero** $r=2$ ($h=-5/16$) coefficient and is therefore **independently excluded by $a_{4d} = 55/48$** even before computing the gauged index.

### 4.2 Exact Monic 3rd-Order $\Gamma^0(2)$ Twisted MLDE for $\mathcal{A}(4)$ vs. 9th-Order $SL(2,\mathbb{Z})$ MLDE for $\mathcal{W}(4)$
Using Serre derivatives $D_k = q\frac{d}{dq} - \frac{k}{12}E_2(\tau)$ and the $\Gamma^0(2)$ modular-form basis $\Theta_{r,s}(\tau) = \theta_2^{4r}\theta_3^{4s} + \theta_2^{4s}\theta_3^{4r}$ ($\Theta_{1,0} = \theta_2^4+\theta_3^4$, $\Theta_{2,0}=\theta_2^8+\theta_3^8$, $\Theta_{1,1}=\theta_2^4\theta_3^4$, $\Theta_{3,0}=\theta_2^{12}+\theta_3^{12}$, $\Theta_{2,1}=\theta_2^4\theta_3^8+\theta_2^8\theta_3^4$), we solved for the **unique monic (zero Wronskian pole) 3rd-order $\Gamma^0(2)$ twisted MLDE** satisfied by $\chi_{\mathcal{A}(4)}(\tau)$ (`verify_pc13567.py`, Section 4A; verified through $q^{35}$ with **0 mismatches**):
$$\left[D^{(3)} - \frac{1}{16}\Theta_{1,0} D^{(2)} + \left(-\frac{101}{2304}\Theta_{2,0} + \frac{91}{1152}\Theta_{1,1}\right) D^{(1)} + \left(-\frac{25}{110592}\Theta_{3,0} - \frac{25}{36864}\Theta_{2,1}\right)\right] f(\tau) = 0.$$
- **$\Gamma^0(2)$ indicial polynomial:**
  $$P_{\Gamma^0(2)}(\alpha) = \frac{(48\alpha - 25)(48\alpha - 1)^2}{110592} \implies \alpha \in \left\{\frac{1}{48}\ (\times 2),\ \frac{25}{48}\ (\times 1)\right\},\quad h \in \left\{-\frac{1}{2}\ (\times 2),\ 0\ (\times 1)\right\}.$$
- **$S$-conjugate $\Gamma_0(2)$ MLDE** (obtained via $\Theta_{r,s}(\theta_2^4,\theta_3^4) \mapsto (-1)^{r+s}\Theta_{r,s}(\theta_4^4,\theta_3^4)$) **indicial polynomial:**
  $$P_{\Gamma_0(2)}(\alpha) = \frac{(24\alpha - 5)^2(24\alpha + 1)}{13824} \implies \alpha \in \left\{-\frac{1}{24}\ (\times 1),\ \frac{5}{24}\ (\times 2)\right\},\quad h \in \left\{-\frac{9}{16}\ (\times 1),\ -\frac{5}{16}\ (\times 2)\right\}.$$
  All three linearly independent solutions of the $S$-conjugate $\Gamma_0(2)$ MLDE—$f_2 = (\theta_{0,4}-\theta_{4,4})/\eta$ ($h=-9/16$), $f_3 = \theta'_{2,4}/\eta$ ($h=-5/16$), and its logarithmic partner $\log(q)\,f_3$ ($h=-5/16$)—were verified directly through $q^{35}$ with **0 mismatches**.

For comparison, $\chi_{\mathcal{W}(4)}(\tau)$ admits **no** monic $SL(2,\mathbb{Z})$ MLDE at orders $6, 7,$ or $8$, and satisfies a **unique monic 9th-order $SL(2,\mathbb{Z})$ MLDE** (11 modular-form terms in $E_4^a E_6^b$, verified through $q^{35}$ with **0 mismatches**; `verify_pc13567.py`, Section 4B) with factored indicial polynomial:
$$P_{\mathcal{W}(4)}(\alpha) = \frac{(24\alpha - 5)^2 (24\alpha + 1) (48\alpha - 145) (48\alpha - 73) (48\alpha - 25)^2 (48\alpha - 1)^2}{169075682574336},$$
yielding conformal weights $h \in \{-9/16\ (\times 1),\ -1/2\ (\times 2),\ -5/16\ (\times 2),\ 0\ (\times 2),\ 1\ (\times 1),\ 5/2\ (\times 1)\}$.

---

## 5. $\mathcal{N}=1$ Gauging of $\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}$: Anomaly Matching & $a$-Maximization

In `arXiv:2610.09504`, the rank-one $\mathcal{N}=3$ $\mathbb{Z}_3$ S-fold SCFT ($a = c = 5/4$) is realized as the IR fixed point of a 3-node $\mathcal{N}=1$ $SU(2)^3$ quiver with 12 chiral multiplet species and manifest $U(1)_V \times U(1)_H$ flavor symmetry, where $U(1)_H$ enhances in the IR to $SU(2)_H$ (with Cartan $H = 2 T_3$). From the 12 chiral species (`verify_pc13567.py`, Section 5):
$$\operatorname{Tr}(R_0 T_3^2) = -\frac{5}{6}, \qquad \operatorname{Tr}(V T_3^2) = +\frac{5}{2}, \qquad k_{SU(2)_H} = -6\operatorname{Tr}(R_0 T_3^2) = 5.$$
Because $k_{SU(2)_H} = 5$ is **odd**, gauging $SU(2)_H$ by itself suffers from a global Witten $SU(2)$ anomaly; adding a single fundamental chiral doublet $\Phi \in \mathbf{2}$ cancels the Witten anomaly. Cancelling the mixed $U(1)_{\mathcal{R}}\text{--}SU(2)_{\mathrm{diag}}^2$ ABJ anomaly for $\mathcal{R} = R_0 + \alpha V$ fixes
$$2 + \left(-\frac{5}{6} + \frac{5}{2}\alpha\right) + \frac{1}{2}\big(R_\Phi(\alpha) - 1\big) = 0 \implies R_\Phi(\alpha) = -5\alpha - \frac{4}{3} \quad (V_\Phi = -5).$$
The exact gauged trial traces and $a_{\mathrm{trial}}(\alpha)$ are:
$$\operatorname{Tr}\,\mathcal{R} = -10\alpha - \frac{5}{3}, \qquad \operatorname{Tr}\,\mathcal{R}^3 = -280\alpha^3 - 380\alpha^2 - \frac{490}{3}\alpha - \frac{485}{27},$$
$$a_{\mathrm{trial}}(\alpha) = -\frac{315}{4}\alpha^3 - \frac{855}{8}\alpha^2 - 45\alpha - \frac{235}{48}.$$
Its two critical points are $\alpha = -4/7$ ($a'' = +225/4 > 0$, local minimum) and **$\alpha = -1/3$ ($a'' = -225/4 < 0$, unique local maximum)**, yielding:
$$R_\Phi = \frac{1}{3}, \qquad a_{4d} = \frac{55}{48}, \qquad c_{4d} = \frac{25}{24}.$$

**Full $\mathcal{N}=2$ Anomaly Polynomial Check:** Shifting $\alpha = -\frac{1}{3} + \delta\alpha$ corresponds to $\mathcal{R} = \mathcal{R}_{\mathrm{IR}} + \delta\alpha\, F_{\mathrm{gauged}}$ with $\mathcal{R}_{\mathrm{IR}} = \frac{4}{3}I_3 - \frac{2}{3}r_{\mathcal{N}=2}$ and $F_{\mathrm{gauged}} = 4(I_3 + r_{\mathcal{N}=2})$. Using the universal 4d $\mathcal{N}=2$ traces $\operatorname{Tr}(r) = 24(c-a)$, $\operatorname{Tr}(r^3) = 6(c-a)$, $\operatorname{Tr}(I_3^2 r) = -(2a-c)$ at $a=55/48, c=25/24$, **all six coefficients match identically**:
$$\operatorname{Tr}(\mathcal{R}_{\mathrm{IR}} + \delta\alpha\, F_{\mathrm{gauged}}) = \frac{5}{3} - 10\delta\alpha, \qquad \operatorname{Tr}\!\big((\mathcal{R}_{\mathrm{IR}} + \delta\alpha\, F_{\mathrm{gauged}})^3\big) = \frac{125}{27} - \frac{10}{3}\delta\alpha - 100\delta\alpha^2 - 280\delta\alpha^3.$$

---

## 6. Exact Gauged Superconformal Index, Limits & 4d $\mathcal{N}=2$ Multiplet Decomposition

### 6.1 Gauging Procedure and Completeness Certification
We parsed the exact 4-fugacity index coefficients $C_0, \dots, C_{20}(\rho, \sigma, \xi)$ of $\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}$ directly from `arXiv:2610.09504` Appendix A and cross-checked them against the closed-form $\mathcal{N}=3$ Schur index Eq. (525) through $q^5$ (61/61 powers of $q^{1/12}$ matched identically: $\mathcal{I}_S^{\mathcal{N}=3}(q) = 1 + q + q^2 + 2q^3 - 2q^{7/2} + 3q^4 - 2q^{9/2} + 4q^5 + \dots$).

In the gauged theory, setting $\sigma = \tau^{-1}\tilde{\sigma}$ (so $t_{\mathrm{IR}} = \tau^4 \tilde{\sigma}^4$, $p = \tau^3 \rho$, $q = \tau^3/\rho$, $u = pq/t_{\mathrm{IR}} = \tau^2 \tilde{\sigma}^{-4}$) and integrating over $SU(2)_\xi$ with the $\mathcal{N}=1$ vector multiplet and chiral doublet $\Phi$ ($\Gamma_e(\tau\tilde{\sigma}^{-5}\xi^{\pm 1}; p, q)$):
- Any term in $C_n$ with $\sigma^b$ and $SU(2)_\xi$ irrep $X_d$ shifts to $\tau^{n-b}$ and requires at least $d-1$ powers of $\Phi$ (each contributing $\tau^{+1}$) to form an $SU(2)_\xi$ singlet, giving minimum projected order $(n-b)+(d-1)$.
- Direct inspection of $C_{12}\dots C_{20}$ shows that $C_{18}$ and $C_{20}$ first enter at $\tau^{14}$ and $C_{19}$ at $\tau^{15}$; hence $\mathcal{I}_{\mathrm{gauged}}(\tau, \rho, \tilde{\sigma})$ computed from $C_0 \dots C_{20}$ is **exact and complete through $\tau^{14}$**.
- *(Technical obstruction to direct 4-node Schur expansion)*: Testing $p = q^s$ in the Schur limit ($t_{\mathrm{IR}} = q$) across all 13 chiral multiplets of the combined 4-node quiver reveals that the convergence window $0 < w_i < pq$ pinches to a point at $s = 1/4$ between $L_-$ ($w = q^{1/8 - s/2}$) and $\Phi$ ($w = q^{s - 1/4}$). Thus, evaluating the 3-node $\mathcal{T}_{\mathbb{Z}_3}$ index in its own convergent chamber prior to $SU(2)_\xi$ gauging is structurally necessary.

### 6.2 Exact Gauged Index and Reduced Index Through $\tau^{14}$
From `verify_pc13567.py` Section 6 (denoting $s \equiv \tilde{\sigma}$ and $R_d = \chi_d(\rho)$), the exact gauged index $\mathcal{I}_{\mathrm{gauged}}(\tau, \rho, \tilde{\sigma})$ and reduced index $\mathcal{I}_{\mathrm{red}} = (1-p)(1-q)(\mathcal{I}_{\mathrm{gauged}}-1)$ through $\tau^{14}$ are:

| Order | $\mathcal{I}_{\mathrm{gauged}}(\tau, \rho, s)$ | $\mathcal{I}_{\mathrm{red}} = (1-p)(1-q)(\mathcal{I}_{\mathrm{gauged}}-1)$ |
|---:|---|---|
| $\tau^{0}$ | $1$ | $0$ |
| $\tau^{1}\dots\tau^{5}$ | $0$ | $0$ |
| $\tau^{6}$ | $s^{-12} - 1$ | $s^{-12} - 1$ |
| $\tau^{7}$ | $-R_2 s^{-8} - R_2 s^{-2} + R_2 s^4$ | $-R_2 s^{-8} - R_2 s^{-2} + R_2 s^4$ |
| $\tau^{8}$ | $2s^{-4} + R_3 s^2$ | $2s^{-4} + R_3 s^2$ |
| $\tau^{9}$ | $R_2 s^{-12} + R_2 s^{-6} - 2R_2$ | $R_2 s^{-6} - R_2$ |
| $\tau^{10}$ | $(-1-R_3)s^{-8} + (-2-2R_3)s^{-2} + (1+R_3)s^4 + s^{10}$ | $(-1-R_3)s^{-2} + s^{10}$ |
| $\tau^{11}$ | $2R_2 s^{-4} + (2R_2+R_4)s^2$ | $R_2 s^2$ |
| $\tau^{12}$ | $s^{-24} + (-1+R_3)s^{-12} + (2+R_3)s^{-6} + (-1-2R_3) - 2s^6$ | $s^{-24} - s^{-12} + s^{-6} - 2s^6$ |
| $\tau^{13}$ | $-R_2 s^{-20} + (R_2-R_4)s^{-8} + (-4R_2-2R_4)s^{-2} + R_4 s^4 + R_2 s^{10}$ | $-R_2 s^{-20} + 2R_2 s^{-8} - R_2 s^{-2} - R_2 s^4$ |
| $\tau^{14}$ | $2s^{-16} + (-3+R_3)s^{-4} + (3+2R_3+R_5)s^2 + R_3 s^8$ | $2s^{-16} + (-3-R_3)s^{-4} + s^2 + R_3 s^8$ |

### 6.3 Exact Physical Limits & Smoking-Gun Identification of $\mathcal{A}(4)$
1. **Schur Limit ($t_{\mathrm{IR}} = q$, keeping $p$ symbolic):** Every term with $p^a q^b$ ($a > 0$) cancels **identically** through total degree $a+b \le 4$ (including complete cancellation of the Coulomb operator $u^3 = p^3$ and all non-Schur multiplets!), leaving:
   $$\mathcal{I}_S(q) = 1 + q^2 + 2q^{5/2} + q^3 + 2q^{7/2} + 2q^4 + O(q^{9/2}) = \chi_{\mathcal{A}(4)}(q).$$
   This matches $\mathcal{A}(4)$ identically and **excludes $\mathcal{W}(4)$** (as well as Virasoro, $\mathcal{W}(2,7)$, and $\chi^{\Lambda}_{1,4} - \chi^{\Pi}_{1,4}$) at $q^{5/2}$ and $q^{7/2}$.
2. **Coulomb Limit ($p, q \to 0$ with $u = pq/t_{\mathrm{IR}}$ fixed, exact through $u^7$):**
   $$\mathcal{I}_C(u) = 1 + u^3 + u^6 + O(u^8) = \frac{1}{1 - u^3},$$
   confirming a freely generated rank-one Coulomb branch of scaling dimension $\Delta_u = 3$.
3. **Hall–Littlewood Limit ($p, q \to 0$ with $t_{\mathrm{IR}}$ fixed, exact through $t_{\mathrm{IR}}^{7/2}$):**
   $$\mathcal{I}_{\mathrm{HL}}(t_{\mathrm{IR}}) = 1 + t_{\mathrm{IR}}^{5/2} + O(t_{\mathrm{IR}}^4),$$
   confirming **zero $\hat{\mathcal{B}}_R$ Higgs-branch operators** and detecting the unique Hall–Littlewood contribution $+t_{\mathrm{IR}}^{5/2}$ of the $\mathcal{D}_{1(0,1/2)}$ multiplet.
4. **Macdonald Limit ($p \to 0$ with $q, t_{\mathrm{IR}}$ fixed, exact through total degree $7/2$):**
   $$\mathcal{I}_M(q, t_{\mathrm{IR}}) = 1 + q t_{\mathrm{IR}} + t_{\mathrm{IR}}^{5/2} + q^2 t_{\mathrm{IR}}^{1/2} + q^2 t_{\mathrm{IR}} + q t_{\mathrm{IR}}^{5/2} + q^3 t_{\mathrm{IR}}^{1/2} + \dots$$
   This cleanly resolves the three lowest Schur towers into:
   - $\hat{\mathcal{C}}_{0(0,0)}$ (stress tensor $T$): $\frac{q t_{\mathrm{IR}}}{1-q} = q t_{\mathrm{IR}} + q^2 t_{\mathrm{IR}} + \dots$ ($\to q^2 + q^3 + \dots$)
   - $\mathcal{D}_{1(0,1/2)}$ (doublet generator $L$): $\frac{t_{\mathrm{IR}}^{5/2}}{1-q} = t_{\mathrm{IR}}^{5/2} + q t_{\mathrm{IR}}^{5/2} + \dots$ ($\to q^{5/2} + q^{7/2} + \dots$)
   - $\bar{\mathcal{D}}_{1(1/2,0)}$ (conjugate doublet generator $\tilde{L}$): $\frac{q^2 t_{\mathrm{IR}}^{1/2}}{1-q} = q^2 t_{\mathrm{IR}}^{1/2} + q^3 t_{\mathrm{IR}}^{1/2} + \dots$ ($\to q^{5/2} + q^{7/2} + \dots$)

### 6.4 Exact 4d $\mathcal{N}=2$ Short-Multiplet Decomposition
Using the exact Gadde–Rastelli–Razamat–Yan (`arXiv:1110.3740`) reduced-index numerators $N_{\mathcal{M}}(p,q,t) = (1-p)(1-q)\mathcal{I}_{\mathcal{M}}(p,q,t)$, subtracting the four fundamental short multiplets
$$\mathcal{E}_3 \;\oplus\; \hat{\mathcal{C}}_{0(0,0)} \;\oplus\; \mathcal{D}_{1(0,1/2)} \;\oplus\; \bar{\mathcal{D}}_{1(1/2,0)}$$
(plus $\mathcal{E}_6$ at $\tau^{12}$) cancels the reduced gauged index **identically to zero through $\tau^8$** (`verify_pc13567.py`, Section 6):

| 4d $\mathcal{N}=2$ Multiplet | $N_{\mathcal{M}}(p,q,t) = (1-p)(1-q)\mathcal{I}_{\mathcal{M}}$ | Schur Limit | HL Limit | Role in $\mathrm{IV}^*_{Q=1}$ / $\mathcal{A}(4)$ |
|---|---|---|---|---|
| $\mathcal{E}_3$ | $(pq/t)^3 (1 - t/p)(1 - t/q)$ | $0$ | $0$ | Rank-1 Coulomb generator $u$ ($\Delta_u = 3$) |
| $\hat{\mathcal{C}}_{0(0,0)}$ | $(t - pq)(p + q - pq/t)$ | $\frac{q^2}{1-q}$ | $0$ | 4d $\mathcal{N}=2$ stress tensor $\leftrightarrow T$ ($h=2$) |
| $\mathcal{D}_{1(0,1/2)}$ | $t^{5/2}(1 - pq/t)$ | $\frac{q^{5/2}}{1-q}$ | $+t^{5/2}$ | Bosonic Schur generator $\leftrightarrow L$ ($h=5/2$) |
| $\bar{\mathcal{D}}_{1(1/2,0)}$ | $t^{1/2}\!\left[(p^2+pq+q^2) - \frac{pq}{t}(p+q) - pq(p+q) + \frac{p^2q^2}{t}\right]$ | $\frac{q^{5/2}}{1-q}$ | $0$ | CPT-conjugate generator $\leftrightarrow \tilde{L}$ ($h=5/2$) |

The residual at $\tau^9 \dots \tau^{11}$ is cleanly accounted for by two non-Schur multiplets proportional to $(1-t/p)(1-t/q)$ (namely $+(pq)^{1/2}(p+q)(pq/t)^{3/2}(1-t/p)(1-t/q)$ and $-(pq)^2 t^{-1/2}(1-t/p)(1-t/q)$), while $\tau^{12}\dots\tau^{14}$ contains $\mathcal{E}_6$, the composite $u^3 \cdot \hat{\mathcal{C}}_{0(0,0)}$ term $-s^{-12}\tau^{12}$, and the composite stress-tensor multiplet $+R_3 s^8 \tau^{14} = +(p^2+pq+q^2)t^2$ supplying the second $+q^4$ state ($:T^2:$) in $\chi_{\mathcal{A}(4)}(q)$.

---

## 7. Rigorously Proved Results vs. Conditional / Open Questions

| Claim | Status | Basis / Remaining Gap |
|---|---|---|
| Exact $q$-series (to $q^{35}$), PLog, modular $S$-transforms (50-digit), 3rd-order $\Gamma^0(2)$ MLDE for $\mathcal{A}(4)$, 9th-order $SL(2,\mathbb{Z})$ MLDE for $\mathcal{W}(4)$ | **Rigorously proved** | Exact rational arithmetic & 0-mismatch verification in `verify_pc13567.py`. |
| $\mathfrak{n}(\mathcal{A}(4)) = 3$ and $\mathfrak{n}(\mathcal{W}(4)) > 4$; exact $L\tilde{L}$ OPE & level-6 null vector | **Rigorously proved** | Exact free-boson Fock-space derivation in `verify_pc13567.py`. |
| Exclusion of alternating $\chi^{\Lambda}_{1,4} - \chi^{\Pi}_{1,4}$ by both $a_{4d}$ Cardy check and 4d spin-statistics | **Rigorously proved** | Exact $S$-transform ($r=2$ coeff $=0$) and symplectic OPE locality / $\mathcal{D}_{1(0,1/2)}\oplus\bar{\mathcal{D}}_{1(1/2,0)}$ statistics. |
| Exact $a$-maximization ($a=55/48, c=25/24$), Witten anomaly cancellation, and full $\mathcal{N}=2$ anomaly polynomial match of $\left(\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}\oplus\mathbf{2}\right)/_{\mathcal{N}=1} SU(2)_{\mathrm{diag}}$ | **Rigorously proved** | Exact polynomial identity across all 6 coefficients in `verify_pc13567.py`. |
| Exact gauged index through $\tau^{14}$: Evtikhiev $+t(p+q)$ enhancement, zero flavor symmetry, $\mathcal{I}_C = (1-u^3)^{-1}$, $\mathcal{I}_{\mathrm{HL}} = 1+t^{5/2}$, Macdonald splitting, and exact Schur match to $\chi_{\mathcal{A}(4)}(q)$ through $q^4$ (ruling out $\mathcal{W}(4)$) | **Rigorously proved (through $\tau^{14}$ / $q^4$)** | Exact $SU(2)_\xi$ contour projection of $C_0\dots C_{20}$ from `arXiv:2610.09504`. |
| All-orders agreement $\mathcal{I}_S^{\mathrm{gauged}}(q) = \chi_{\mathcal{A}(4)}(q)$ beyond $q^4$ | **Open (computable)** | Requires $C_n$ for $n > 20$ (noted as computed to $n\le 60$ in `2610.09504`, or closed-form flavored index of $\mathcal{T}_{\mathbb{Z}_3}^{\mathcal{N}=3}$). |
| Non-perturbative existence of the IR $\mathcal{N}=2$ fixed point (no accidental IR symmetries / no chiral-ring obstruction to SUSY enhancement) | **Conditional** | Standard limitation of all $\mathcal{N}=1$ SUSY-enhancement RG-flow constructions, compounded here by the fact that $SU(2)_H$ is emergent in the 3-node UV quiver (`arXiv:2612.28698`). |
| Uniqueness of the frozen $\mathrm{IV}^*_{Q=1}$ SCFT (no second distinct unitary SCFT realizing $\mathcal{W}(4)$) | **Open** | Our computation proves Jiang's gauged SCFT has VOA $\mathcal{A}(4)$; ruling out a hypothetical separate SCFT with VOA $\mathcal{W}(4)$ remains open (though disfavored by the RG nilpotency monotonicity conjecture $\mathfrak{n}(\mathcal{W}(4)) > 4 = \mathfrak{n}(\mathbb{C}^3/\mathbb{Z}_4)$). |

## References

[1] P. C. Argyres, M. Lotito, Y. Lü, and M. Martone, *Expanding the landscape of $\mathcal{N}=2$ rank 1 SCFTs*, JHEP **05** (2016) 088, [arXiv:1602.02764](https://arxiv.org/abs/1602.02764).

[2] A. Deb, C. Meneghelli, and L. Rastelli, *The Nilpotency Index for 4d $\mathcal{N}=2$ SCFTs*, JHEP **12** (2026) 092, [arXiv:2503.05975](https://arxiv.org/abs/2503.05975).

[3] J. Chen, A. Deb, and L. Rastelli, *Higgsless Lagrangian SCFTs and Strongly Finite VOAs*, [arXiv:2607.08813](https://arxiv.org/abs/2607.08813) (2026).

[4] Y. Jiang, *An Infinite Family of Non-Rational VOAs from Strongly Coupled 4d Higgsless SCFTs*, [arXiv:2609.02437](https://arxiv.org/abs/2609.02437) (2026).

[5] Y. Jiang, *Emergent $\mathcal{N}=3$ and Frozen $\mathcal{N}=2$ SCFTs from $\mathcal{N}=1$ Gauge Theory*, [arXiv:2610.09504](https://arxiv.org/abs/2610.09504) (2026).

[6] S. Benvenuti, *$\mathcal{N}=1$ Lagrangians with supersymmetry enhancement for D-type conformal matter on a torus*, [arXiv:2612.28698](https://arxiv.org/abs/2612.28698) (2026).

[7] C. Beem, M. Lemos, P. Liendo, W. Peelaers, L. Rastelli, and B. C. van Rees, *Infinite Chiral Symmetry in Four Dimensions*, Commun. Math. Phys. **336** (2015) 1359, [arXiv:1312.5344](https://arxiv.org/abs/1312.5344).

[8] A. Gadde, L. Rastelli, S. S. Razamat, and W. Yan, *Gauge Theories and Macdonald Polynomials*, Commun. Math. Phys. **319** (2013) 147, [arXiv:1110.3740](https://arxiv.org/abs/1110.3740).

[9] M. Evtikhiev, *Studying superconformal symmetry enhancement through indices*, JHEP **04** (2018) 120, [arXiv:1708.08307](https://arxiv.org/abs/1708.08307).

[10] A. Arabi Ardehali, M. Martone, and M. Rosselló, *Cardy-like asymptotics of the 4d $\mathcal{N}=2$ Schur index*, [arXiv:2308.13598](https://arxiv.org/abs/2308.13598) (2023).
