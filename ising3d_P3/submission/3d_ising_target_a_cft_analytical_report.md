# 三维伊辛 CFT 解析结构、隐藏不变量与世界面拓扑形变综合研究报告（Target A / Phase 12）

**研究对象**：三维临界伊辛共形场论（3D Ising CFT，$d=3$）与三维简单立方伊辛晶格的严格解析结构、跨框架不变量及精确障碍
**核心支撑代码与数据集**：
- 阶段 A1（极端泛函与连续维度同伦）：`scripts/exp12a_extremal_functional_d_interp.py`、`data/exp12a_extremal_functional_d_interp.json`
- 阶段 A2（模糊球隐藏代数与非高斯性归因）：`scripts/exp12b_fuzzy_sphere_hidden_algebra.py`、`data/exp12b_fuzzy_sphere_hidden_algebra.json`
- 阶段 A3（三维伊辛世界面欧拉特征形变与 Distler 符号抵消）：`scripts/exp12c_worldsheet_gs_euler_phase.py`、`data/exp12c_worldsheet_gs_euler_phase.json`
- Lean 4.14.0 零公理形式化库：`lean4/Ising3D/Theorem14_CFTFuzzyEulerInvariants.lean`（独立 `ising3d_P3/submission/lean4/` 包共 3 个模块：`Cyclotomic8`、`Theorem11`、`Theorem14`，14 次 `#print axioms` 校验通过，含 `Theorem14` 全部 9 条，0 个 `sorryAx`，详见 `check_output.txt`；父仓库总库 10 个模块 72 次校验记录于 `data/exp12_lean4_verification_log.txt`）

---

## 执行摘要与核心结论

在 **Target A（Phase 12）** 中，我们将研究焦点从前期的晶格可解性不可行定理（`Theorem6`–`Theorem13`）推进至 **3D Ising CFT（$d=3$）本身的解析结构、隐藏代数骨架与弦世界面非微扰形变**，并在纯标准库 **Lean 4.14.0** 中完成了对三阶段核心精确代数/组合不变量的形式化机器证明：

1. **阶段 A1（固定伊辛锚点 $\Lambda=9,11,13$ 与连续维度同伦 $d \in [2.00, 3.95], \Lambda=11$ 严格区分）**：
   - **固定伊辛锚点（表 1）**：在 $d=2$（$\Delta_\sigma = 1/8$）处，随 $\Lambda = 9 \to 11 \to 13$，BPZ 级-2 零态缺损单调下降为 $\mathcal{D}_{\mathrm{BPZ}} = 9.7030\times 10^{-4} \to 3.4677\times 10^{-4} \to 1.4143\times 10^{-4}$，$\ell=0$ 洛伦兹反演减法标度差为 $\Delta\Delta_{\ell=0} = 2.607878 \to 2.603231 \to 2.600567$；而在 $d=3$（$\Delta_\sigma = 0.518148806$）处，$\mathcal{D}_{\mathrm{BPZ}}$ 稳定在 $0.176287 \to 0.177514 \to 0.180059$，$\Delta\Delta_{\ell=0} = 0.616095 \to 0.610304 \to 0.602242$。
   - **连续维度同伦（表 2a 与表 2b，$\Lambda=11, \ell_{\max}=12$）**：沿文献伊辛参考曲线 $\Delta_\sigma^{\mathrm{Ising}}(d)$（表 2a），$\mathcal{D}_{\mathrm{BPZ}}$ 从 $d=2.00$ 的 $3.4768\times 10^{-4}$ 平滑增至 $d=3.00$ 的 $0.177718$ 与 $d=3.95$ 的 $0.260804$，$\Delta\Delta_{\ell=0}$ 从 $2.603233$（$d=2.00$）单调下降至 $0.609388$（$d=3.00$）与 $0.027537$（$d=3.95$），与 $1 - C_T/C_T^{\mathrm{free}}$ 的皮尔逊相关系数为 $r = 0.991227$（与 $\eta$ 的相关系数为 $r = 0.995608$）。我们同时完整保留单关联 $\Lambda=11$ 局域最小 $C_T$ 扫描序列（表 2b）以量化选点规则敏感性：有限 $\Lambda=11$ 下最小 $C_T$ 点偏离伊辛理论（$d=2.00$ 落于边界 $\Delta_\sigma=0.105, \Delta_\varepsilon=0.779544$，$d=3.00$ 偏移至 $\Delta_\sigma=0.526600, \Delta_\varepsilon=1.471298$），使 $\mathcal{D}_{\mathrm{BPZ}}(d=2.00)$ 抬升至 $0.048980$、$\Delta\Delta_{\ell=0}$ 变为 $2.039405$（$d=2.00$）与 $0.672737$（$d=3.00$），皮尔逊相关性 $r(\Delta\Delta_{\ell=0}, 1-C_T/C_T^{\mathrm{free}})$ 降至 $0.971001$。

2. **阶段 A2（模糊球 $S^2 \times \mathbb{R}$ 隐藏 $s$-波磁振子选择定则与跨框架非高斯性归因）**：
   - 对 $N_m = 4, 6, 8, 10$（$h_c^* = 3.15, V_0 = 4.75, V_1 = 1.0$）模糊球模型执行精确对角化（ED），发现极化积态 $|X_+\rangle$ 与精确临界基态 $|\Omega\rangle$ 的重叠平方 $|\langle \Omega | X_+ \rangle|^2$ 在 $N_m=10$（偶宇称 $L_z=0$ 维数 $5476$）仍高达 $0.849512$，且轨道纠缠熵极低（$S_{\mathrm{vN}}(\Omega) = 0.130745 \to 0.308544$）。
   - **模糊球极化重叠与有限尺度效应**：上述 $s$-波磁振子选择定则来自 $m_{\mathrm{rel}}=0$（$J=2s$）单重态 Haldane 赝势的泡利不相容与 $SU(2)$ 自旋旋转不变性（Lean 4 `Theorem14B` 在两自旋 $4\times 4$ 单重态投影算符及抽象 `swapMagnon` 位交换层面予以证明，而非完整的二次量子化 Haldane 哈密顿量；$N_m=6$ 多体 ED 验证 Frobenius 残差为 `0.0`）。需诚实说明：临界基态重叠 $|\langle\Omega|X_+\rangle|^2$ 随尺寸单调下降（$0.956183\to 0.919028\to 0.883502\to 0.849512$），属于有限尺寸临界效应（预计在热力学极限 $N_m\to\infty$ 处趋零），主要解释可计算尺度 $N_m\le 10$ 下的低秩骨架。
   - **A1 $\leftrightarrow$ A2 跨框架非高斯性归因（网格范数占比 vs. 单点分解）**：在 $(z,\bar{z})\in[0.15, 0.50]^2$ 的 $8\times 8$ 欧氏网格（64 点，$\Lambda=13$）上，将各通道非高斯偏离 $\delta g_c$ 定义为相互作用共形块与对应广义自由场（GFF）块之差（即 $\delta g_\varepsilon = g_\varepsilon^{\mathrm{Ising}} - g_{2\Delta_\sigma,\ell=0}^{\mathrm{GFF}}$），则 $\varepsilon$ 通道 $\ell^2$ 范数占各通道 $\ell^2$ 范数总和的比例为 $\|\delta g_\varepsilon\|_2 / \sum_c \|\delta g_c\|_2 = 3.780212 / 3.805000 = 99.3485\%$。另在单一交叉对称点 $z=\bar{z}=1/2$ 处，$g_{\mathrm{A1}}(1/2) = 1.767167$、$g_{\mathrm{GFF}}(1/2) = 2.487577$（总偏离 $\delta g_{\mathrm{NG}}(1/2) = -0.720410$），其中标量通道相对于 GFF 标量块之差为 $\delta g_\varepsilon(1/2) = -0.724985$（占 $\delta g_{\mathrm{NG}}(1/2)$ 的 $100.64\%$，并由应力张量差值 $\delta g_T(1/2) = +0.005684$ 等部分抵消），而模糊球四点函数 $g_{\mathrm{FS}}(1/2)$ 随 $N_m=4\to 10$ 单调趋近于 $g_{\mathrm{A1}}(1/2)$（$1.664119 \to 1.727038$）。

3. **阶段 A3（三维伊辛世界面弦欧拉特征形变、Distler $g_s=-1$ 符号抵消与二维相图）**：
   - 构造局部欧拉特征形变 $H = 2\beta A + \phi \chi$（弦耦合 $g_s = e^\phi$），对比分支点（`BP`）与无自交叉对称（`NT_sym`）两种世界面剖分协议。
   - **组合精确不变量与奇偶分离见证**：在 Lean 4 `Theorem14` 中穷举证明了简单立方晶格顶点 256 种邻域构型的**一致最大顶点数定理**（`cube_uniform_max_vertex_theorem`）与**唯一多数派符号定理**（`cube_unique_majority_sign_theorem`）。两组显式周期见证分别验证了分支点修正与奇偶分离：在 Lean 4 的 $4\times 4\times 4$ 晶格上，`witnessBranchRect4` 给出 $(A,E,B,\chi_{\mathrm{naive}},\chi_{\mathrm{BP}},\chi_{\mathrm{NT}_+})=(24,48,3,5,2,2)$，`witnessOddChiBridge4` 给出 $(34,68,0,7,7,2)$（$\chi_{\mathrm{BP}}=7$ vs $\chi_{\mathrm{NT}_+}=2$）；在 Python `exp12c` 的 $6\times 6\times 6$ 晶格控制中，`single_branch_point_rectification` 给出 $N_{\mathrm{branch}}=1,\chi_{\mathrm{naive}}=3\to\chi_{\mathrm{BP}}=2$，`balanced_bridge_odd_chi_witness` 给出 $A=32,E_{\mathrm{base}}=64,N_{\mathrm{branch}}=0,V_{\max}=35$（$\chi_{\mathrm{BP}}=3$ vs $\chi_{\mathrm{NT}_+}=2$）。
   - **精确转移矩阵与 Distler 符号抵消**：在 $3\times 3\times\infty$ 精确转移矩阵上，`NT_+` 协议奇 $\chi$ 权重严格恒为零（$\le 4.44\times 10^{-16}$），而 `BP` 协议在高温 $\beta=0.05$ 时奇 $\chi$ 占比高达 $29.201\%$（$3^3$）与 $37.924\%$（$3^2\times 4$）；引入 Distler 符号 $g_s=-1$ 后，配分函数发生剧烈相消（$|Z_3(-1)/Z_3(+1)| = 0.415981$），导致畴壁表面张力 $\sigma_{\mathrm{DW}}$ 从 $0.309557$ 骤降至 $0.063111$（$4.90\times$ 塌缩），而在 3D 伊辛临界点 $\beta_c = 0.221655$ 处奇 $\chi$ 降至 $4.849\%$（$3^3$）。
   - **$L=6,8$ 二维 $(\beta,\phi)$ 相图**：$L=6$ Monte Carlo 63 点相图扫描显示，施加无自交叉约束将强耦合反铁磁填充相（`SW_Packed_Neel`）从 `BP` 的 $10/63$ 格点（$\beta \le 0.18$）大幅收缩至 `NT_sym` 的 $7/63$ 格点（$\beta \le 0.06$），并在 $L=8$ 上引发强烈的弱耦合（$\beta=0,\phi=-1.4$）拓扑迟滞（`NT_sym` 交错磁化迟滞差 $0.7500$ vs `BP` $0.00059$）。

![图 1：三维伊辛 CFT 解析结构四联图（阶段 A1–A3）。(a) 阶段 A1 沿伊辛参考曲线 $\Delta_\sigma^{\mathrm{Ising}}(d)$（$\Lambda=11$）的 BPZ 二级零态缺损 $\mathcal{D}_{\mathrm{BPZ}}$、中心荷偏离 $1-C_T/C_T^{\mathrm{free}}$ 与 $\ell=0$ 减法标度差 $\Delta\Delta_{\ell=0}$ 的协同演化（$r=0.991$），对照最小 $C_T$ 扫描与独立标记的 $d=2,\Lambda=13$ 锚点（$1.41\times 10^{-4}$），内嵌 $\Lambda=13$ 交叉残差闭合与 $[0.15,0.50]^2$ 网格 $\varepsilon$ 通道差值范数占比 $99.35\%$；(b) 阶段 A2 模糊球（$N_m=4,6,8,10, h_c^*=3.15$）$N_-\le 2$ 子空间维数占比从 $90.0\%$ 降至 $2.67\%$ 时仍保持 $\mathcal{F}^2\ge 0.9852$ 的基态保真度与低纠缠熵 $S_{\mathrm{vN}}$；(c) 阶段 A3 精确 $3\times 3\times\infty$ 世界面下 `BP` 奇欧拉示性数权重、Distler $g_s=-1$ 符号抵消率与畴壁张力塌缩，内嵌 $3^3$ 复费希尔零点轨迹；(d) $L=6$ Monte Carlo 二维 $(\beta,\phi)$ 相图对比 `BP` 与 `NT_sym` 相界收缩及精确 $\langle\chi\rangle=0$ 轮廓线。](assets/exp12_target_a_cft_analytical_framework.png)

---

## 一、阶段 A1：极端泛函零点、连续维度同伦 $d \in [2,4]$ 与洛伦兹反演障碍

### 1.1 高阶固定伊辛锚点（$\Lambda = 9, 11, 13$）与 $d=2$ Virasoro 零态闭合

在单关联 $\langle\sigma\sigma\sigma\sigma\rangle$ 交叉对称极端泛函（EFM）框架下，我们在展开阶数 $\Lambda = 9, 11, 13$（对应自举导数维数 $n_{\mathrm{deriv}} = 15, 21, 28$）下对比了固定伊辛锚点 $d=2$（$\Delta_\sigma = 1/8, \ell_{\max}=12$）与 $d=3$（$\Delta_\sigma = 0.518148806$，$\Lambda=9,11$ 取 $\ell_{\max}=14$，$\Lambda=13$ 取 $\ell_{\max}=20$）的极端谱重构、BPZ 级-2 零态缺损 $\mathcal{D}_{\mathrm{BPZ}}$ 以及直接锚点处的 $\ell=0$ 洛伦兹反演减法标度差 $\Delta\Delta_{\ell=0}$（表 1）。

| $\Lambda$ | $d$ | $n_{\mathrm{deriv}}$ | $\Delta_\sigma$ | $\Delta_\varepsilon$ 上界 | $\lambda_{\sigma\sigma\varepsilon}$ | $C_T/C_T^{\mathrm{free}}$ | $\mathcal{D}_{\mathrm{BPZ}}$ | $\Delta\Delta_{\ell=0}$ ($\mathrm{EFM}-\mathrm{inv}$) | $\delta p_{\ell=0}^{\mathrm{sub}}$ | 交叉相对残差 |
|---|---|---|---|---|---|---|---|---|---|---|
| Lambda9 | 2 | 15 | 0.125000000 | 1.002839 | 0.499367 | 0.498253 | 9.703015e-04 | 2.607878 | +0.253566 | 1.091e-05 |
| Lambda9 | 3 | 15 | 0.518148806 | 1.423741 | 1.046839 | 0.946053 | 1.762865e-01 | 0.616095 | -1.499380 | 3.515e-08 |
| Lambda11 | 2 | 21 | 0.125000000 | 1.001297 | 0.499760 | 0.499814 | 3.467716e-04 | 2.603231 | +0.251683 | 7.828e-08 |
| Lambda11 | 3 | 21 | 0.518148806 | 1.420485 | 1.048485 | 0.946978 | 1.775138e-01 | 0.610304 | -1.502565 | 2.487e-07 |
| Lambda13 | 2 | 28 | 0.125000000 | 1.000462 | 0.499905 | 0.499815 | 1.414306e-04 | 2.600567 | +0.250591 | 1.987e-08 |
| Lambda13 | 3 | 28 | 0.518148806 | 1.415718 | 1.052073 | 0.957418 | 1.800589e-01 | 0.602242 | -1.505505 | 1.741e-05 |

**物理诊断（锚点与同伦严格分离）**：
- 需明确指出：$d=2$ 处的 $\mathcal{D}_{\mathrm{BPZ}} = 1.4143\times 10^{-4}$ 严格来自 **$\Lambda=13$ 固定伊辛锚点**（$\Delta_\sigma = 1/8$），较 $\Lambda=9$ 衰减近一个数量级（$\Lambda=11$ 锚点处为 $3.4677\times 10^{-4}$），且 $\Lambda=13$ 极端谱在 $(\Delta=3,\ell=2)$ Kac 零态处泛函响应 $\alpha_{\cos} = 5.0454\times 10^{-3}$，再现了 $\mathcal{M}_{4,3}$ 极小模型的空态解耦机制。
- 反之，在 $d=3$ 处，$\mathcal{D}_{\mathrm{BPZ}}$ 随 $\Lambda$ 增加稳定在 $0.176\text{–}0.180$，表明 $d=3$ 缺乏类似 2D 的有限维级-2 共形零态封闭方程。需说明：Lean 4 `Theorem14.bpz_level2_null_curve_and_d3_non_closure` 形式化的是基础代数分离不等式（任意满足幺正界 $\Delta_\sigma\ge 1/2$ 的 $d=3$ 标量代入 2D BPZ 级-2 关系均给出 $\Delta_\varepsilon^{\mathrm{BPZ}}=(8\Delta_\sigma+2)/3\ge 2$，严格高于 $\Delta_\varepsilon\le 3/2$ 至少 $1/2$），而非高维自举非闭合的完整分析定理；上述相关性亦属受控数值诊断而非带闭式误差界的解析推导。

### 1.2 连续维度同伦 $d \in [2.00, 3.95]$（$\Lambda=11, \ell_{\max}=12$）：伊辛参考曲线与最小 $C_T$ 扫描对照

在 $\Lambda=11$（统一自旋截断 $\ell_{\max}=12$）下，我们并行计算了两条连续维度序列，以将真正的伊辛理论演化与单关联最小 $C_T$ 选点偏移清晰区分：
- **表 2a（主序列：伊辛参考曲线 $\Delta_\sigma^{\mathrm{Ising}}(d)$）**：沿文献伊辛参考曲线取值（$d=2.00$ 为精确 $1/8$；$d=2.25,2.50,2.75$ 取自 Cappelli–Maffi–Okuda [20]；$d=3.00$ 取 3D 伊辛锚点 [5]；$d=3.25,3.50,3.75$ 取自 Bonanno 等 [21]，延续 El-Showk 等 [19]；$d=3.95$ 取 3 圈 $4-\varepsilon$ 展开 $\Delta_\sigma=(d-2)/2 + \frac{1}{2}(\varepsilon^2/54 + 109\varepsilon^3/5832)$）。
- **表 2b（对比序列：单关联局域最小 $C_T$ 扫描点）**：完整保留 $\Lambda=11$ 下的最小 $C_T$ 扫描结果，并明确标注其在有限 $\Lambda=11$ 下偏离伊辛理论（如 $d=2.00$ 触及扫描边界 $\Delta_\sigma=0.105, \Delta_\varepsilon=0.779544$，$d=3.00$ 偏移至 $0.526600, 1.471298$）。

**表 2a：沿伊辛参考曲线 $\Delta_\sigma^{\mathrm{Ising}}(d)$ 的 $\Lambda=11$（$\ell_{\max}=12$）连续维度同伦数据。**

| $d$ | $\Delta_\sigma^{\mathrm{Ising}}$ | $\Delta_\varepsilon^{\mathrm{bound}}$ | $\lambda_{\sigma\sigma\varepsilon}$ | $C_T/C_T^{\mathrm{free}}$ | $\mathcal{D}_{\mathrm{BPZ}}$ | $\Delta\Delta_{\ell=0}$ ($\mathrm{EFM}-\mathrm{inv}$) | $\delta p_{\ell=0}^{\mathrm{sub}}$ | Thomae 误差 | 参考来源 |
|---|---|---|---|---|---|---|---|---|---|
| 2.00 | 0.1250000 | 1.001298 | 0.499760 | 0.499809 | 3.4768e-04 | 2.603233 | +0.251684 | 0.000e+00 | 精确 2D 伊辛 |
| 2.25 | 0.2082200 | 1.081752 | 0.652199 | 0.676347 | 4.9272e-02 | 1.685584 | +0.687796 | 0.000e+00 | CMO 2019 [20] |
| 2.50 | 0.3034100 | 1.181113 | 0.794617 | 0.805034 | 9.6510e-02 | 1.187075 | +2.390482 | 0.000e+00 | CMO 2019 [20] |
| 2.75 | 0.4074700 | 1.294886 | 0.926668 | 0.889916 | 1.3953e-01 | 0.856772 | -5.747869 | 2.156e-16 | CMO 2019 [20] |
| 3.00 | 0.5181488 | 1.419968 | 1.048758 | 0.947252 | 1.7772e-01 | 0.609388 | -1.503049 | 1.387e-16 | 3D 锚点 [5] |
| 3.25 | 0.6338830 | 1.554604 | 1.158270 | 0.974937 | 2.0906e-01 | 0.410126 | -0.796037 | 0.000e+00 | BCKOW 2023 [21] |
| 3.50 | 0.7533980 | 1.697772 | 1.255587 | 0.990367 | 2.3392e-01 | 0.246068 | -0.443272 | 0.000e+00 | BCKOW 2023 [21] |
| 3.75 | 0.8757175 | 1.848954 | 1.339119 | 0.996640 | 2.5182e-01 | 0.112296 | -0.204568 | 2.124e-16 | BCKOW 2023 [21] |
| 3.95 | 0.9750243 | 1.976469 | 1.394612 | 0.997738 | 2.6080e-01 | 0.027537 | -0.054537 | 1.744e-16 | 3 圈 $4-\varepsilon$ |

*（自旋截断说明：表 2a 统一采用 $\ell_{\max}=12$ 与二分容差 $10^{-6}$；$d=2.00$ 处与表 1 $\Lambda=11$ 锚点吻合至 $2\times 10^{-6}$；$d=3.00$ 处因 $\ell_{\max}=12$ 对比锚点 $\ell_{\max}=14$ 产生 $9.2\times 10^{-4}$ 的 $\Delta\Delta_{\ell=0}$ 差异，$0.609388$ vs $0.610304$。）*

**表 2b：选点规则对照——$\Lambda=11$（$\ell_{\max}=12$）局域最小 $C_T$ 扫描点（有限截断下偏离伊辛理论）。**

| $d$ | $\Delta_\sigma^{\min C_T}$ | $\Delta_\varepsilon^{\min C_T}$ | $\lambda_{\sigma\sigma\varepsilon}^{\min C_T}$ | $C_T/C_T^{\mathrm{free}}$ | $\mathcal{D}_{\mathrm{BPZ}}^{\min C_T}$ | $\Delta\Delta_{\ell=0}^{\min C_T}$ | $\delta p_{\ell=0}^{\mathrm{sub}}$ | 相对伊辛曲线偏移 $\delta\Delta\Delta_{\ell=0}$ |
|---|---|---|---|---|---|---|---|---|
| 2.00 | 0.105000 | 0.779544 | 0.490487 | 0.491716 | 0.048980 | 2.039405 | -0.095016 | -0.563828 |
| 2.25 | 0.204333 | 1.057174 | 0.651049 | 0.672603 | 0.053686 | 1.651274 | +0.601833 | -0.034310 |
| 2.50 | 0.304000 | 1.183999 | 0.794582 | 0.804926 | 0.095937 | 1.190502 | +2.447832 | +0.003427 |
| 2.75 | 0.408333 | 1.299921 | 0.925849 | 0.889358 | 0.138307 | 0.863291 | -5.443179 | +0.006519 |
| 3.00 | 0.526600 | 1.471298 | 1.034991 | 0.936664 | 0.163854 | 0.672737 | -1.369298 | +0.063349 |
| 3.25 | 0.636667 | 1.579001 | 1.148593 | 0.973269 | 0.201520 | 0.441655 | -0.798663 | +0.031529 |
| 3.50 | 0.756400 | 1.733524 | 1.237941 | 0.988803 | 0.222072 | 0.290899 | -0.475320 | +0.044832 |
| 3.75 | 0.877000 | 1.876538 | 1.322778 | 0.995932 | 0.242056 | 0.144899 | -0.243787 | +0.032603 |
| 3.95 | 0.975033 | 1.977753 | 1.393478 | 0.997023 | 0.260230 | 0.028910 | -0.057641 | +0.001373 |

**核心发现**：
1. 尽管自旋 $\ell \ge 2$ 领头扭度轨道由洛伦兹反演高度解析控制，但自旋 $\ell=0$ 标量扇区因 Regge 截距 $\ell_0 > 0$ 而无法仅凭双不连续性 $\mathrm{dDisc}$ 直接闭合：沿伊辛参考曲线（表 2a），$C_T/C_T^{\mathrm{free}}$ 单调趋近 $1$（$0.997738$ at $d=3.95$），$\Delta\Delta_{\ell=0}$ 随 $d$ 单调下降（$2.6032 \to 0.6094 \to 0.0275$），与中心荷偏离 $1 - C_T/C_T^{\mathrm{free}}$ 的皮尔逊相关系数为 $r = 0.991227$（与 $\eta$ 为 $r = 0.995608$），而改用局域最小 $C_T$ 扫描（表 2b）时 $\Delta\Delta_{\ell=0}$ 在 $d=2.00$ 偏移 $-0.5638$、在 $d=3.00$ 偏移 $+0.0633$，且 $r(\Delta\Delta_{\ell=0}, 1-C_T/C_T^{\mathrm{free}})$ 降至 $0.971001$（$r(\Delta\Delta_{\ell=0}, \eta) = 0.995065$；同时 Thomae 交叉核恒等式误差全程 $\le 2.156\times 10^{-16}$，交叉残差全程 $\le 1.40\times 10^{-5}$）。
2. 硬校验基准（`hard_verification_controls`）：Casimir 微分算符 PDE 残差跨 $d\in\{2.0,2.5,3.0,3.5,4.0\}$（$\ell=0,2,4$）全部 $\le 9.464\times 10^{-16}$；$d=2$ 精确伊辛块重构得 $\lambda_{\sigma\sigma\varepsilon} = 0.500000000002$（误差 $2.04\times 10^{-12}$）、$C_T/C_T^{\mathrm{free}} = 0.5000000010$（误差 $1.05\times 10^{-9}$）；$d=4$ 自由标量块重构得 $\lambda_{\phi\phi\phi^2} = 1.4142135625$（误差 $1.44\times 10^{-10}$）。

---

## 二、阶段 A2：模糊球（$S^2 \times \mathbb{R}$）隐藏 $s$-波磁振子代数与 A1 $\leftrightarrow$ A2 跨框架归因

### 2.1 $[H_{V_0}, N_-] = 0$ 选择定则与极化态高重叠的精确解析解释

模糊球正则化（最低朗道能级半填充 $N_e = N_m$）能以仅十余个轨道高精度再现 3D Ising CFT 谱。前期数值中长期存在一个令人困惑的现象：相互作用临界基态 $|\Omega\rangle$（在双极化参考基 $X_\pm$ 下，$h_c^* = 3.15$）与平凡全极化积态 $|X_+\rangle$ 的重叠始终高于 $0.8$。

我们在 $N_m = 4, 6, 8, 10$ 上执行的精确对角化与算符代数分解（表 3、表 4）给出了这一现象的**严格代数根源**：
1. 将双体 Haldane 赝势分解为 $H_{V_0} + H_{V_1}$（$V_0 = 4.75, V_1 = 1.0$），定义全局极化反向磁振子数算符 $N_-$（测量自旋沿 $X_-$ 方向的激发数）。在 $N_m=6$ 下直接检验 Frobenius 范数得到 $\|[H_{V_0}, N_-]\|_F = 0.0$ 与 $\|H_{V_0}|X_+\rangle\| = 0.0$（而 $H_{V_1}$ 明显破坏该守恒律：$\|[H_{V_1}, N_-]\|_F = 24.4048$，$\|H_{V_1}|X_+\rangle\| = 9.4868$）。
2. Lean 4 `Theorem14` 在两自旋 $4\times 4$ 单重态投影算符以及任意 $N_m$ 抽象 Fock 态磁振子位交换（`swapMagnon`）层面证明了 `su2_singlet_projector_commutes_with_Nx_and_annihilates_polarized`、`arbitrary_Nm_swave_magnon_conservation` 与 `arbitrary_Nm_polarized_Xplus_annihilated`（而非完整的二次量子化 Haldane 哈密顿量）：由泡利不相容与 $SU(2)$ 自旋不变性，主强项 $H_{V_0}$ 严格守恒 $N_-$ 且零化参考积态 $|X_+\rangle$，使得在有限尺度（$N_m\le 10$）下横向场 $-h N_x$ 与 $H_{V_0}$ 共同钉扎出一个低秩 $s$-波磁振子骨架（同时须指出 $|\langle\Omega|X_+\rangle|^2$ 随 $N_m$ 单调衰减，预计在 $N_m\to\infty$ 处趋零）。
3. 如表 3 所示，随 $N_m$ 从 $4$ 增至 $10$（$L_z=0$ 偶宇称全 Hilbert 空间维数从 $10$ 暴增至 $5476$），$N_- \le 2$ 子空间维数占比从 $90.00\%$ 剧降至 **$2.67\%$（$146/5476$）**，但临界基态 $|\Omega\rangle$ 在该子空间内的投影保真度平方仍高达 **$\mathcal{F}^2 = 0.985168$**，冯·诺依曼轨道纠缠熵仅 $S_{\mathrm{vN}}(\Omega) = 0.308544$（远低于均匀极大熵 $\ln 532 \approx 6.28$）。

| $N_m$ | $\dim_{\text{even}}(L_z=0)$ | $\vert\langle\Omega\vert X_+\rangle\vert^2$ | $N_-\le 2$ 维数占比 | $N_-\le 2$ 保真度 $\mathcal{F}^2$ | $S_{\mathrm{vN}}(\Omega)$ | $\Delta_\sigma^{\mathrm{FS}}$ | $\Delta_\varepsilon^{\mathrm{FS}}$ | $\lambda_{\sigma\sigma\varepsilon}^{\mathrm{FS}}$ | $g_{\mathrm{FS}}(1/2)$ |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 10 | 0.956183 | 90.00% (9/10) | 0.999685 | 0.130745 | 0.528342 | 1.379369 | 0.960323 | 1.664119 |
| 6 | 60 | 0.919028 | 50.00% (30/60) | 0.997350 | 0.199640 | 0.519481 | 1.381415 | 0.993838 | 1.700579 |
| 8 | 536 | 0.883502 | 13.62% (73/536) | 0.992452 | 0.257651 | 0.519488 | 1.392101 | 1.009589 | 1.717446 |
| 10 | 5476 | 0.849512 | 2.67% (146/5476) | 0.985168 | 0.308544 | 0.519734 | 1.398758 | 1.018527 | 1.727038 |

### 2.2 共形生成元 $(P_\mu, K_\mu)$ 闭合度与 A1 $\leftrightarrow$ A2 跨框架非高斯性归因

构造模糊球红外共形生成元 $P_\mu, K_\mu$ 并评估其作用在 $|\Omega\rangle, |\sigma\rangle, |\varepsilon\rangle$ 上的态空间闭合度（表 4）：

| $N_m$ | 真空泄漏比 $\Vert K\Omega\Vert$ | $\sigma\to\partial\sigma$ 捕获率 | $\varepsilon\to\partial\varepsilon$ 捕获率 | 最高 $L_z=0$ $L^2$ 残差 |
|---|---|---|---|---|
| 4 | 0.043163 | 0.998957 | 1.000000 | 6.619e-14 |
| 6 | 0.050608 | 0.997728 | 0.998946 | 3.293e-13 |
| 8 | 0.055183 | 0.997089 | 0.998421 | 5.045e-11 |
| 10 | 0.058266 | 0.996684 | 0.998195 | 5.724e-10 |

可见随体积增大，一级后代捕获率 $\sigma\to\partial\sigma$（$0.9967$）与 $\varepsilon\to\partial\varepsilon$（$0.9982$）保持在 $99.6\%$ 以上（$SO(3)$ 应力张量多重态在 $N_m=6$ 下简并劈裂仅 $1.95\times 10^{-14}$），表明低能空间已在小尺度上形成稳健的共形表示闭环。

将阶段 A2 直接提取的 OPE 数据与阶段 A1 $\Lambda=13$ 自举极值四点函数 $g_{\mathrm{A1}}(z,\bar{z})$ 交叉对比（`a1_a2_cross_framework_closure`）：
- **非高斯性分通道分解（$8\times 8$ 网格范数占比 vs. 单点 $z=\bar{z}=1/2$）**：代码在 $(z,\bar{z})\in[0.15, 0.50]^2$ 的 $8\times 8$ 均匀欧氏网格（64 点）上将每个通道的非高斯偏离定义为相互作用共形块与对应广义自由场（GFF）块之差（即 $\delta g_\varepsilon = g_\varepsilon^{\mathrm{Ising}} - g_{2\Delta_\sigma,\ell=0}^{\mathrm{GFF}}$，$\delta g_T = g_T^{\mathrm{Ising}} - g_{2\Delta_\sigma+2,\ell=2}^{\mathrm{GFF}}$，$\delta g_{C_4} = g_{C_4}^{\mathrm{Ising}} - g_{2\Delta_\sigma+4,\ell=4}^{\mathrm{GFF}}$ 等）。**$99.3485\%$** 为 $\varepsilon$ 通道差值在该 $8\times 8$ 网格上的 $\ell^2$ 范数除以各通道 $\ell^2$ 范数之和：$\|\delta g_\varepsilon\|_2 / \sum_c \|\delta g_c\|_2 = 3.780212 / 3.805000 = 99.3485\%$（作为参照，总偏离网格范数 $\|\delta g_{\mathrm{NG}}\|_2 = 3.766825$），其次为应力张量 $T_{\mu\nu}$（$0.017400$，$0.4573\%$）、次领头标量 $\varepsilon'$（$0.001490$，$0.0392\%$）、$C_4$（$0.000668$，$0.0175\%$）与高自旋残余（$0.005230$，$0.1374\%$）。另在单一交叉对称点 $z = \bar{z} = 1/2$ 处，$g_{\mathrm{A1}}(1/2) = 1.767167$、$g_{\mathrm{GFF}}(1/2) = 2.487577$，总非高斯偏离为 $\delta g_{\mathrm{NG}}(1/2) = -0.720410$，其中 $\varepsilon$ 通道相对于 GFF 标量块的差值为 $\delta g_\varepsilon(1/2) = 0.670061 - 1.395046 = -0.724985$（为总偏离的 $100.635\%$），被反号应力张量差值 $\delta g_T(1/2) = +0.005684$（$-0.789\%$）以及 $\delta g_{\varepsilon'}(1/2)=+0.000698$、$\delta g_{C_4}(1/2)=+0.000310$、$\delta g_{\mathrm{rest}}(1/2)=-0.002117$ 部分抵消。
- **顺序交叉闭合残差（$\Lambda=13$）**：仅保留 $I+\varepsilon$ 时交叉残差为 $0.321331$，依次加入 $T$（$0.025949$）、$C_4$（$0.004527$）、$\varepsilon'$（$0.001737$）直至全部极值算符（$0.000360$），残差下降近三个数量级。
- **A2 $\to$ A1 收敛桥**：随 $N_m=4 \to 10$，模糊球 $(\Delta_\varepsilon^{\mathrm{FS}}, \lambda_{\sigma\sigma\varepsilon}^{\mathrm{FS}})$ 相对精确基准的绝对误差分别单调降至 $0.03326 \to 0.01387$ 与 $0.09153 \to 0.03333$，$\Delta_\sigma^{\mathrm{FS}}$ 误差由 $N_m=4$ 的 $0.01019$ 骤降至 $N_m=6,8,10$ 的 $0.00133, 0.00134, 0.00158$，而直接估算的四点交叉比 $g_{\mathrm{FS}}(1/2)$ 从 $1.664119$ 单调趋近于 $g_{\mathrm{A1}}(1/2) = 1.767167$。

---

## 三、阶段 A3：三维伊辛世界面弦欧拉特征形变、Distler 符号抵消与二维相图

### 3.1 两种局部欧拉特征协议与 256 构型精确组合定理

参照 Iqbal–McGreevy 提出的弱耦合三维伊辛世界面弦方案，我们在简单立方晶格上构造局部欧拉特征密度形变哈密顿量 $H = 2\beta A + \phi \chi$（对应弦耦合 $g_s = e^\phi$），其中局部顶点处的自相交接触由**分支点修正协议**（`BP`）与**无自交叉对称剖分协议**（`NT_sym` / `NT_+`）分别界定。

我们在 `exp12c` 中验证并通过 Lean 4 `Theorem14` 穷举证明了三正方晶格共享同一格点的 8 个立方体共 $2^8 = 256$ 种自旋占据构型的组合恒等式：
1. `cube_uniform_max_vertex_theorem`（一致最大顶点数定理）与 `cube_unique_majority_sign_theorem`（唯一多数派符号定理）：精确刻画了单格点拓扑分支数与局域对偶面配对的奇偶性。
2. `lattice_4x4x4_branch_rectification_and_odd_chi_witness`（Lean 4，$4\times 4\times 4$ 周期环面）：形式化验证了单自旋球面 `witnessSphere4` $(A,E,B,\chi_{\mathrm{naive}},\chi_{\mathrm{BP}},\chi_{\mathrm{NT}_+})=(6,12,0,2,2,2)$、分支点修正见证 `witnessBranchRect4` $(24,48,3,5,2,2)$（$B=3$ 将奇 $\chi_{\mathrm{naive}}=5$ 修正为偶 $\chi_{\mathrm{BP}}=2$）以及无分支点奇欧拉见证 `witnessOddChiBridge4` $(34,68,0,7,7,2)$（$\chi_{\mathrm{BP}}=7$ 为奇而 $\chi_{\mathrm{NT}_+}=2$ 为偶）。另需区分 Python `exp12c`（$6\times 6\times 6$ 周期立方体）中的独立控制见证：`single_branch_point_rectification`（$A=24,E_{\mathrm{base}}=48,N_{\mathrm{branch}}=1,\chi_{\mathrm{naive}}=3\to\chi_{\mathrm{BP}}=2$）与 `balanced_bridge_odd_chi_witness`（$A=32,E_{\mathrm{base}}=64,N_{\mathrm{branch}}=0,V_{\max}=35,\chi_{\mathrm{BP}}=3$ vs $\chi_{\mathrm{NT}_+}=2$）。
3. 硬拓扑校验（`hard_verification_controls`）：真空（$\chi=0$）、单球面 $S^2$（$\chi=2$）、双分离球面（$\chi=4$）、光滑环面 $T^2$（$\chi=0$）、亏格-2 曲面（$\chi=-2$）以及三维棋盘反铁磁态（$\chi/N_{\mathrm{site}} = 1.000$）在两种协议下均严格精确匹配，$\phi=0$ 处 $3\times 3\times 3$ 与 $3\times 3\times 4$ 配分函数相对标准 3D 伊辛模型误差 $\le 1.132\times 10^{-14}$。

### 3.2 精确 $3\times 3\times \infty$ 转移矩阵、Distler $g_s=-1$ 符号抵消与复零点

在周期 $3\times 3\times\infty$ 转移矩阵与 $3\times 3\times L_z$ 有限柱体上直接计算 $g_s = +1$ 与 Distler $g_s = -1$（对奇数欧拉示性数赋予 $-1$ 符号权重）的物理行为（表 5）：

| $\beta$ | $\vert Z_3(-1)/Z_3(+1)\vert$ | $\vert Z_4(-1)/Z_4(+1)\vert$ | BP 奇 $\chi$ ($3^3$) | BP 奇 $\chi$ ($3^2\times 4$) | $\Delta f_{\mathrm{sign}}$ | $\sigma_{\mathrm{DW}}(g_s=+1)$ | $\sigma_{\mathrm{DW}}(g_s=-1)$ | $\mathrm{NT}_+$ 奇 $\chi$ |
|---|---|---|---|---|---|---|---|---|
| 0.050000 | 0.415981 | 0.241519 | 29.201% | 37.924% | 0.043168 | 0.309557 | 0.063111 | 4.44e-16 |
| 0.100000 | 0.523238 | 0.354773 | 23.838% | 32.261% | 0.031277 | 0.206808 | 0.072116 | 0.00e+00 |
| 0.150000 | 0.667673 | 0.521518 | 16.616% | 23.924% | 0.020081 | 0.133405 | 0.071950 | 0.00e+00 |
| 0.200000 | 0.837262 | 0.749275 | 8.137% | 12.536% | 0.009936 | 0.072352 | 0.052811 | -1.11e-16 |
| 0.221655 | 0.903028 | 0.850521 | 4.849% | 7.474% | 0.006220 | 0.050118 | 0.039658 | 1.67e-16 |
| 0.250000 | 0.962226 | 0.945855 | 1.889% | 2.707% | 0.002631 | 0.027281 | 0.023362 | -3.33e-16 |
| 0.300000 | 0.996272 | 0.995989 | 0.186% | 0.201% | 0.000282 | 0.007041 | 0.006632 | 1.11e-16 |
| 0.350000 | 0.999763 | 0.999803 | 0.012% | 0.010% | 0.000020 | 0.001675 | 0.001645 | -2.22e-16 |
| 0.400000 | 0.999987 | 0.999990 | 0.001% | 0.000% | 0.000001 | 0.000437 | 0.000434 | 1.11e-16 |

**物理洞察**：
1. **费米子弦符号屏蔽的尺度与温区衰减**：在强耦合高温区（$\beta=0.05$），`BP` 世界面的奇欧拉示性数占比高达 $29.201\%$（$3^3$）与 $37.924\%$（$3^2\times 4$），引发高达 $58.4\%$ 的配分函数相消（$|Z_3(-1)/Z_3(+1)| = 0.415981$），使畴壁张力 $\sigma_{\mathrm{DW}}$ 从 $0.309557$ 塌缩 $4.90\times$ 至 $0.063111$。但在 3D 伊辛临界点 $\beta_c = 0.221655$ 处，奇 $\chi$ 占比仍保留 $4.849\%$（$3^3$）与 $7.474\%$（$3^2\times 4$），提示三维世界面中非零奇拓扑分支权重随体积与温度变化，从而无法通过简单单参数费米化彻底消除。
2. **复温度费希尔零点与胀子 $g_s$ 零点**：在 $3^3$ 晶格上，$\phi=0$ 领头费希尔零点位于 $\beta = 0.242831 + 0.171327 i$；施加 Distler 符号 $g_s=-1$（`BP`）后，零点略微外移至 $\beta = 0.243252 + 0.179388 i$（残差 $\le 2.42\times 10^{-16}$）；而在 $\beta=0$ 处纯胀子 $g_s$ 平面的领头零点位于 $g_s = 0.246736 + 0.405977 i$（$|g_s| = 0.475074$）。

### 3.3 $L=6,8$ 热力学二维 $(\beta,\phi)$ 相图与拓扑迟滞

在 $L=6$ 立方晶格（$7 \times 9 = 63$ 格点网格，$\beta \in [0, 0.35], \phi \in [-1.5, 0.5]$）的 Monte Carlo 模拟与 $L=4,6,8$ 标度对比中：
- **拓扑 $\langle \chi \rangle = 0$ 零点迁移**：在 $\phi=0$ 处，`BP` 协议的 $\langle \chi \rangle = 0$ 过零点随尺寸 $L=4\to 6\to 8$ 从 $\beta = 0.1780 \to 0.2015 \to 0.2083$ 趋近临界区；而 `NT_sym` 协议下过零点位于 $\beta = 0.2171 \to 0.2266 \to 0.2300$（略高于 $\beta_c$），与 $3\times 3\times\infty$ 精确转移矩阵零点（`BP` $\beta_{\chi=0}=0.1647$、`NT_sym` $\beta_{\chi=0}=0.2267$）高度一致。
- **二维相界重构**：在 `BP` 协议下，63 个格点划分为铁磁相 `FM`（32 点，$\beta \in [0.12, 0.35]$）、顺磁相 `PM`（21 点，$\beta \in [0, 0.2217], \phi \ge -0.65$）及强耦合填充反铁磁相 `SW_Packed_Neel`（10 点，$\beta \in [0, 0.18], \phi \le -0.65$）。切换到 `NT_sym` 协议后，无自交叉几何阻碍了紧致反铁磁表面堆积，使 `SW_Packed_Neel` 相区域缩水 $30\%$（仅余 $7$ 点且完全退缩至 $\beta \le 0.06$），`PM` 增至 $23$ 点、`FM` 增至 $33$ 点。
- **$L=8$ 强拓扑迟滞**：在强负胀子区（$\phi = -1.4, g_s \approx 0.2466$），分别由全极化铁磁（FM）与棋盘反铁磁（Néel）初态出发退火：`BP` 在 $\beta=0$ 与 $\beta=\beta_c$ 处的交错磁化迟滞差仅 $5.94\times 10^{-4}$ 与 $0.01628$；而 `NT_sym` 因局部无交叉势垒急剧升高，分别爆发出 $0.7500$（$\beta=0$）与 $0.9732$（$\beta=\beta_c$）的一级拓扑亚稳态迟滞。

---

## 四、Lean 4.14.0 零公理形式化证明库清单（`Theorem14`）

`lean4/Ising3D/Theorem14_CFTFuzzyEulerInvariants.lean` 基于纯 Lean 4.14.0 标准库（无 Mathlib，无 `sorryAx`）新增了 21 条定理/引理声明，并通过独立 `ising3d_P3/submission/lean4/Ising3D.lean` 中 14 条 `#print axioms` 核验（含 `Theorem14` 全部 9 条与 `Theorem11` 5 条，见 `check_output.txt`；父仓库合并总库 72 条核验日志见 `data/exp12_lean4_verification_log.txt`，仅依赖 `propext`、`Quot.sound`、`Classical.choice`）：

1. **世界面欧拉特征组合与分支点定理**：
   - `cube_uniform_max_vertex_theorem`、`cube_unique_majority_sign_theorem`、`cube_balanced_tie_and_z2_duality`（穷举证明简单立方格点 256 种 8-邻域构型的最大顶点数、唯一多数派符号与 $\mathbb{Z}_2$ 对偶性）
   - `lattice_4x4x4_branch_rectification_and_odd_chi_witness`（$4\times 4\times 4$ 晶格分支点拓扑修正与奇偶 $\chi$ 分离见证）
2. **模糊球两自旋单重态投影与抽象 Fock 磁振子守恒定理**：
   - `su2_singlet_projector_commutes_with_Nx_and_annihilates_polarized`（$4\times 4$ 两自旋单重态投影算符层面）
   - `arbitrary_Nm_swave_magnon_conservation`（在任意 $N_m$ 抽象 Fock 态磁振子位交换 `swapMagnon` 层面证明 `magnonCount` 守恒；并未在 Lean 内形式化完整二次量子化 Haldane 哈密顿量）
   - `arbitrary_Nm_polarized_Xplus_annihilated`（在任意 $N_m$ 抽象 Fock 态模型层面证明全极化态 $|X_+\rangle$ 不含有效单重态配对通道；$N_m=6$ 多体 ED 另直接验证 $\|H_{V_0}|X_+\rangle\|_2 = 0.0$）
3. **共形引导 Ward 恒等式与 BPZ 非闭合定理**：
   - `diagonal_stress_tensor_ward_identity_and_free_benchmarks`
   - `bpz_level2_null_curve_and_d3_non_closure`（基础代数分离不等式：任意 $\Delta_\sigma\ge 1/2$ 代入 2D BPZ 级-2 曲线给出 $\Delta_\varepsilon^{\mathrm{BPZ}}\ge 2$，严格高于 $\Delta_\varepsilon\le 3/2$）

---

## 五、方法学边界与局限性说明

1. **单关联与截断尺度**：阶段 A1 连续维度同伦计算在 $\Lambda=11$ 单关联 $\langle\sigma\sigma\sigma\sigma\rangle$ 极端泛函下完成（$\Lambda=13$ 用于 $d=2,3$ 锚点基准验证），未纳入混合 $(\sigma,\varepsilon,T_{\mu\nu})$ 关联子联合引导岛；经验相关性（伊辛参考曲线 $r=0.991227$、最小 $C_T$ 扫描 $r=0.971001$）属于受控数值诊断而非带闭式误差界的解析界。
2. **有限尺度模糊球与世界面体积**：阶段 A2 精确对角化覆盖 $N_m \in \{4,6,8,10\}$，其中 $|\langle\Omega|X_+\rangle|^2$ 随 $N_m$ 单调衰减且预期在 $N_m\to\infty$ 趋零，提取的 $(\Delta_\sigma^{\mathrm{FS}}, \Delta_\varepsilon^{\mathrm{FS}}, \lambda_{\sigma\sigma\varepsilon}^{\mathrm{FS}})$ 仍含有限尺度 $1/N_m$ 修正；$[H_{V_0},N_-]=0$ 为泡利不相容与 $SU(2)$ 自旋单重态对称性的直接推论；阶段 A3 转移矩阵在 $3\times 3\times \infty$、MC 在 $L=4,6,8$ 尺度下研究形变晶格世界面模型，其连续极限 CFT 谱含义仍待开放研究。
3. **验证可复现性**：所有报告数值均由本地确定性脚本生成并保存于 JSON，所有 Lean 4 定理均在无任何自定义公理与 `sorryAx` 下通过编译检查。

---

## 参考文献（References）

1. Li, W. (2024). Easy bootstrap for the 3D Ising model: a hybrid approach of the lightcone bootstrap and error minimization methods. *Journal of High Energy Physics*, 2024(07), 047. `DOI: 10.1007/jhep07(2024)047`
2. Poland, D., & Simmons-Duffin, D. (2022). Snowmass White Paper: The Numerical Conformal Bootstrap. `DOI: 10.48550/arxiv.2203.08117`
3. Viswanathan, G. M., Portillo, M. A. G., Raposo, E. P., & da Luz, M. G. E. (2022). What Does It Take to Solve the 3D Ising Model? Minimal Necessary Conditions for a Valid Solution. *Entropy*, 24(11), 1665. `DOI: 10.3390/e24111665`
4. Läuchli, A. M., Herviou, L., Wilhelm, P. H., & Rychkov, S. (2025). Exact Diagonalization, Matrix Product States and Conformal Perturbation Theory Study of a 3D Ising Fuzzy Sphere Model. `DOI: 10.48550/arxiv.2504.00842`
5. Chang, C.-H., Dommes, V., Erramilli, R. S., Homrich, A., Kravchuk, P., Liu, A., Mitchell, M. S., Poland, D., & Simmons-Duffin, D. (2025). Bootstrapping the 3d Ising Stress Tensor. *Journal of High Energy Physics*, 2025(03), 136 (`arXiv:2411.15300`). `DOI: 10.1007/JHEP03(2025)136`
6. Poland, D., Prilepina, V., & Tadić, P. (2025). Mixed five-point correlators in the 3d Ising model. `DOI: 10.48550/arxiv.2507.01223`
7. Iqbal, N., & McGreevy, J. (2020). Toward a 3d Ising model with a weakly-coupled string theory dual. *SciPost Physics*, 9(2), 019. `DOI: 10.21468/SciPostPhys.9.2.019`
8. Cho, M., Gabai, B., Lin, Y.-H., Rodriguez, V. A., Sandor, J., & Yin, X. (2022). Bootstrapping the Ising Model on the Lattice. `DOI: 10.48550/arxiv.2206.12538`
9. El-Showk, S., Paulos, M. F., Poland, D., Rychkov, S., Simmons-Duffin, D., & Vichi, A. (2014). Solving the 3d Ising Model with the Conformal Bootstrap II. c-Minimization and Precise Critical Exponents. *Journal of Statistical Physics*, 157, 869–914. `DOI: 10.1007/s10955-014-1042-7`
10. Zhu, W., Han, C., Huffman, E., Hofmann, J. S., & He, Y.-C. (2023). Uncovering Conformal Symmetry in the 3D Ising Transition: State-Operator Correspondence from a Quantum Fuzzy Sphere Regularization. *Physical Review X*, 13(2), 021009. `DOI: 10.1103/PhysRevX.13.021009`
11. Hu, L., He, Y.-C., & Zhu, W. (2023). Operator Product Expansion Coefficients of the 3D Ising Criticality via Quantum Fuzzy Spheres. *Physical Review Letters*, 131(3), 031601. `DOI: 10.1103/PhysRevLett.131.031601`
12. Rychkov, S., Simmons-Duffin, D., & Zan, B. (2017). Non-gaussianity of the critical 3d Ising model. *SciPost Physics*, 2(1), 001. `DOI: 10.21468/SciPostPhys.2.1.001`
13. Caron-Huot, S. (2017). Analyticity in Spin in Conformal Theories. *Journal of High Energy Physics*, 2017(09), 078. `DOI: 10.1007/JHEP09(2017)078`
14. Rychkov, S. (2025). Conformal bootstrap: From Polyakov to our times. *International Journal of Modern Physics A*, 40(34), 2530021. `DOI: 10.1142/s0217751x25300212`
15. Chen, Y.-A. (2020). Exact bosonization in arbitrary dimensions. *Physical Review Research*, 2(3), 033527. `DOI: 10.1103/physrevresearch.2.033527`
16. Aizenman, M. (2025). Geometric Analysis of Ising Models, Part III. *Mathematical Physics, Analysis and Geometry*, 28, 32 (`arXiv:2509.02850`). `DOI: 10.1007/s11040-025-09528-w`
17. Viswanathan, G. M. (2023). A fermionic path integral for exact enumeration of polygons on the simple cubic lattice. `DOI: 10.48550/arxiv.2305.17046`
18. Caron-Huot, S., Gobeil, Y., & Zahraee, Z. (2023). The leading trajectory in the 2+1D Ising CFT. *Journal of High Energy Physics*, 2023(02), 190. `DOI: 10.1007/jhep02(2023)190`
19. El-Showk, S., Paulos, M., Poland, D., Rychkov, S., Simmons-Duffin, D., & Vichi, A. (2014). Conformal Field Theories in Fractional Dimensions. *Physical Review Letters*, 112(14), 141601 (`arXiv:1309.5089`). `DOI: 10.1103/PhysRevLett.112.141601`
20. Cappelli, A., Maffi, L., & Okuda, S. (2019). Critical Ising model in varying dimension by conformal bootstrap. *Journal of High Energy Physics*, 2019(01), 161 (`arXiv:1811.07751`). `DOI: 10.1007/JHEP01(2019)161`
21. Bonanno, C., Cappelli, A., Kompaniets, M., Okuda, S., & Wiese, K. J. (2023). Benchmarking the Ising universality class in $3 \le d < 4$ dimensions. *SciPost Physics*, 14(5), 135 (`arXiv:2210.03051`). `DOI: 10.21468/SciPostPhys.14.5.135`
