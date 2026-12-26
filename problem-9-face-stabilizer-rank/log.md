# Clean-Room Provenance & Derivation Log — Problem 9 (`rep-face-stabilizer-rank`)

**Date:** 2026-12-26  
**Protocol:** Independent first-principles derivation via clean-room C solvers and exact arithmetic certification, with explicit post-hoc comparison against published OpenRSI Physics Commons records (`D43`, `#822`, and `#4026`).

## Chronological Summary

1. **Problem Formulation & Exact $\mathbb{Q}(\zeta_{12})$ Two-Qubit Lift**
   - Constructed the exact rank-2 orbit of two-qubit stabilizer states $\{|E_0\rangle, |E_1\rangle, |E_2\rangle\} \subset \mathbb{Q}(\zeta_{12})^4$ stabilized by $\langle ZZ, XY \rangle$, $\langle XZ, ZX \rangle$, and $\langle XX, YZ \rangle$, satisfying $|E_x\rangle = |F\rangle^{\otimes 2} + \omega^x |G\rangle$ with exact unit normalization and orthogonality ($\langle F^{\otimes 2}|G\rangle = 0$) and single-qubit Bloch vector $(1,1,1)/\sqrt{3}$.
   - Established exact equivalence between $\mu_3^k$ cubatures ($M_k c = e_0$ over $\mathbb{Z}[\omega]$) and exact stabilizer decompositions of $|F\rangle^{\otimes 2k}$ over $\mathbb{Q}(\zeta_{12})^{2^{2k}}$.

2. **Exact $S_3$ Tree-Gluing Lemma**
   - Proved via 3-point discrete Fourier analysis that any two $\mu_3$ cubatures glued on one coordinate via any even shift $\pi(s) = (s + \sigma) \bmod 3$ (or any odd reflection via global conjugation $q \mapsto -q \bmod 3$, $c \mapsto \overline{c}$) yield an exact glued cubature of size $\sum_{s \in \mathbb{Z}_3} n_A(s) n_B(\pi(s))$.

3. **Clean-Room Cubature Discovery & Structural Classification**
   - Implemented an $O(2^k \cdot 3^k)$ incremental-projector full-scan Boltzmann/Tabu solver (`solvers/cubature_full.c`) and an orbit-reduced, imbalance-biased extension (`solvers/cubature_orbit.c`).
   - Harvested 3,193 exact 15-term $M_5$ cubatures (100% uniformly `(5,5,5)`-balanced) and 179 exact 24-term $M_6$ cubatures (125 unbiased + 54 imbalance-biased).
   - Classified all 179 $M_6$ ($r=24$) solutions into exactly three inequivalent classes: `C0` (`((7,8,9)^2, (8,8,8)^4)`), `C1` (`((6,9,9), (8,8,8)^5)`), and `C2` (`((8,8,8)^6)`).

4. **Discovery of Cross-Block Free-Leg Imbalance & New Asymptotic Record**
   - Constructed the optimal 4-block open chain `L=4`: `C1 -- C0_1 -- C0_2 -- C1` ($m=36$, exact rank $11{,}835$).
   - Discovered that while the outer `C1` free legs are uniformly `(3945, 3945, 3945)`, the interior `C0_1` and `C0_2` free legs inherit unbalanced histograms `(4005, 3897, 3933)` and `(4005, 3933, 3897)` with exact cross-block transfer matrix $T_{\text{cross}}$.
   - Exhaustively searched all 1,296 internal gluing orientations/permutations of `L=4`, all 2-copy alternating chains, `C0`-bridged chains, `L=5` chains, and binary/side-decorated trees, confirming that periodic cross-block chaining with even cyclic shift $\pi_{\text{ext}} = (1,2,0)$ achieves the unique optimum $\rho(T_{\text{cross}} P_{(1,2,0)}) = 3944.5174253439\dots < 3945$ and $\gamma_F \le \log_2(\rho)/32 = 0.37330103423467218\dots$.

5. **Deterministic Exact Certification & Official Auto-Checker Packaging (2026-12-26)**
   - Fixed floating-point tie-breaking in `verify_problem9.py` to deterministically select `(legA=8, legB=9, pi_ext=(1,2,0))` (verifying that all 32 tied even-shift optima share the exact same characteristic polynomial). Re-ran cleanly in 11.88 s (`check_output.txt`, 0 errors).
   - Built and exact-verified `submission/decompositions.json` (`verify_submission_json.py --build`, 11.54 s, `submission_check_output.txt`) in exact `int64` $\mathbb{Z}[\zeta_{12}]$ arithmetic across all $2^m$ computational-basis amplitudes for $m \in \{2, 4, 6, 8, 10, 12, 14, 18, 20\}$ (`0/1,048,576` bad amplitudes at $m=20, r=189$).
   - Independently cross-checked: (a) SymPy symbolic identity $|E_x\rangle = |F\rangle^{\otimes 2} + \omega^x |G\rangle$ and $\lvert F^{\otimes 2}\rangle\langle F^{\otimes 2}\rvert = \rho_F^{\otimes 2}$; (b) direct random complex product-state inner products on full $2^{20}$- and $2^{36}$-dimensional Hilbert spaces (`max_rel_err <= 2.3e-13`); (c) exact big-integer transfer-contraction verification of periodic chains for $t=2,3,4,5$ ($m=68,100,132,164$) against $b=0$ and 20 adversarial nonzero bitmasks (`bad=0` for all $t$).
   - Regenerated `figures/face_state_asymptotic_breakthrough.{png,svg}` via `figures/make_figure.py` with clean math subscripts.
