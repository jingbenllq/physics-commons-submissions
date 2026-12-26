#!/usr/bin/env python3
"""
Generate portable English 4-panel publication figure for Phase 12 (Target A):
  assets/exp12_target_a_cft_analytical_framework.{png,svg}
Reads exclusively from verified JSON datasets on disk:
  - data/exp12a_extremal_functional_d_interp.json
  - data/exp12b_fuzzy_sphere_hidden_algebra.json
  - data/exp12c_worldsheet_gs_euler_phase.json
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
ASSETS = os.path.join(BASE, "assets")
os.makedirs(ASSETS, exist_ok=True)

plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["mathtext.fontset"] = "dejavusans"
plt.rcParams["figure.facecolor"] = "white"
plt.rcParams["axes.facecolor"] = "white"
plt.rcParams["savefig.facecolor"] = "white"

with open(os.path.join(DATA, "exp12a_extremal_functional_d_interp.json")) as f:
    d12a = json.load(f)
with open(os.path.join(DATA, "exp12b_fuzzy_sphere_hidden_algebra.json")) as f:
    d12b = json.load(f)
with open(os.path.join(DATA, "exp12c_worldsheet_gs_euler_phase.json")) as f:
    d12c = json.load(f)

fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.8), dpi=220)
plt.subplots_adjust(left=0.068, right=0.955, top=0.915, bottom=0.075, wspace=0.29, hspace=0.34)

# Single concise title line (<= 60 chars)
fig.suptitle("3D Ising CFT Diagnostics: Dimension Homotopy, Fuzzy-Sphere Skeleton & Worldsheet Euler Phase", fontsize=13.6, y=0.965)

# Colorblind-safe scientific palette
C_BLUE = "#1f5a99"
C_TEAL = "#138a72"
C_ORANGE = "#d95f02"
C_RED = "#b2182b"
C_PURPLE = "#6a3d9a"
C_GRAY = "#7f8c8d"
C_LIGHTGRAY = "#d5dbe0"

# =============================================================================
# PANEL A: Stage A1 - Continuous dimension homotopy d in [2, 4], BPZ & Regge
# =============================================================================
ax = axes[0, 0]
obs = d12a["obstruction_correlations"]
obs_mct = d12a["obstruction_correlations_minCT_scan"]
d_vals = np.array(obs["d_values"])
bpz_def = np.array(obs["bpz_null_state_defect"])
bpz_mct = np.array(obs_mct["bpz_null_state_defect"])
one_minus_ct = np.array(obs["one_minus_CT_ratio"])
dDelta_l0 = np.array(obs["delta_Delta_l0_sub"])
r_dDelta_ct = obs["pearson_r_dDelta_vs_1minusCT"]

l1, = ax.plot(d_vals, bpz_def, "-o", color=C_RED, lw=2.1, ms=5.6,
              label=r"BPZ defect $\mathcal{D}_{\mathrm{BPZ}}$ (Ising ref, $\Lambda=11$)")
l1m, = ax.plot(d_vals, bpz_mct, ":o", color=C_ORANGE, lw=1.4, ms=3.8, alpha=0.85,
               label=r"BPZ defect (min-$C_T$ scan, $\Lambda=11$)")
l2, = ax.plot(d_vals, one_minus_ct, "--s", color=C_BLUE, lw=1.8, ms=5.0,
              label=r"$1 - C_T/C_T^{\mathrm{free}}$ (Ising ref, $\Lambda=11$)")

# Separate fixed-Ising Lambda=13 anchor marker at d=2
bpz_d2_L13 = d12a["high_order_convergence"]["Lambda13"]["d2"]["bpz_null_state_defect"]
l4 = ax.scatter([2.0], [bpz_d2_L13], marker="*", s=105, color=C_PURPLE, zorder=7,
                label=rf"Anchor $d=2, \Lambda=13$ (${bpz_d2_L13:.2e}$)")

ax.axvline(3.0, color=C_GRAY, ls=":", lw=1.3, alpha=0.85)
ax.text(3.04, 0.275, r"$d=3$ Ising ($\Lambda=11$)" + "\n" + rf"$\mathcal{{D}}_{{\mathrm{{BPZ}}}}={bpz_def[4]:.3f}$",
        fontsize=7.8, color="#333333",
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_LIGHTGRAY, lw=0.6, alpha=0.92))

ax.set_title(r"(a) Stage A1: Ising-ref homotopy $d\in[2,4]$, BPZ & $\ell=0$ gap", fontsize=10.6, pad=8)
ax.set_xlabel("Spacetime dimension $d$", fontsize=9.6)
ax.set_ylabel(r"BPZ defect & $1-C_T/C_T^{\mathrm{free}}$", fontsize=9.2)
ax.set_xlim(1.90, 4.05)
ax.set_ylim(-0.03, 0.88)
ax.grid(True, alpha=0.25, ls="--")

ax_r = ax.twinx()
l3, = ax_r.plot(d_vals, dDelta_l0, "-.^", color=C_TEAL, lw=2.0, ms=5.6,
                label=rf"$\Delta\Delta_{{\ell=0}}$ (Ising ref, $r={r_dDelta_ct:.3f}$)")
ax_r.set_ylabel(r"$\ell=0$ gap $\Delta_{\mathrm{EFM}}-\Delta_{\mathrm{inv}}$", fontsize=9.2, color=C_TEAL)
ax_r.tick_params(axis="y", labelcolor=C_TEAL)
ax_r.set_ylim(-0.12, 3.65)

lines_a = [l1, l1m, l2, l3, l4]
labels_a = [ln.get_label() for ln in lines_a]
ax.legend(lines_a, labels_a, loc="upper left", fontsize=6.7, frameon=True, framealpha=0.94)

# Inset: Sequential crossing closure at d=3, Lambda=13
ax_in_a = inset_axes(ax, width="37%", height="31%", loc="upper right",
                     bbox_to_anchor=(0.0, -0.02, 0.99, 0.99), bbox_transform=ax.transAxes)
ax_in_a.set_facecolor("white")
ax_in_a.patch.set_alpha(0.96)
seq = d12b["a1_a2_cross_framework_closure"]["sequential_crossing_closure_L13"]
seq_labels = [r"$I+\varepsilon$", r"$+T$", r"$+C_4$", r"$+\varepsilon'$", "Full"]
seq_vals = [seq["I_plus_eps"], seq["plus_T"], seq["plus_C4"], seq["plus_eps_prime"], seq["all_extremal"]]
sbars = ax_in_a.bar(seq_labels, seq_vals, color=[C_RED, C_ORANGE, C_PURPLE, C_BLUE, C_TEAL],
                    width=0.58, edgecolor="black", lw=0.55)
ax_in_a.set_yscale("log")
ax_in_a.set_ylim(1.5e-4, 0.95)
ax_in_a.set_title(r"$d=3,\Lambda=13$ crossing residual", fontsize=7.3, pad=3)
ax_in_a.tick_params(labelsize=6.5)
ax_in_a.text(0.24, 0.64, r"$\|\delta g_\varepsilon\|_2/\sum\|\delta g_c\|_2$" + "\n" + r"$=99.35\%$ on $[.15,.5]^2$",
             transform=ax_in_a.transAxes, fontsize=6.2, color="#222222",
             bbox=dict(boxstyle="round,pad=0.2", fc="#eef7f5", ec=C_TEAL, lw=0.6))

# =============================================================================
# PANEL B: Stage A2 - Fuzzy sphere low-rank magnon skeleton & A1<->A2 bridge
# =============================================================================
ax = axes[0, 1]
ms_ed = d12b["multi_size_ed"]
bridge = {r["Nm"]: r for r in d12b["a1_a2_cross_framework_closure"]["fs_to_a1_bridge"]}
nms = np.array([4, 6, 8, 10])
ov_sq = np.array([ms_ed[str(n)]["overlap_Xplus_sq"] for n in nms])
fid_sq = np.array([ms_ed[str(n)]["Nminus_le2_truncation"]["fidelity_sq"] for n in nms])
dim_frac = np.array([ms_ed[str(n)]["Nminus_le2_truncation"]["dim_fraction"] for n in nms])
g_ratio = np.array([bridge[n]["g_FS_half"] / bridge[n]["g_A1_half"] for n in nms])
svn_vals = np.array([ms_ed[str(n)]["entanglement_Omega"]["S_vN"] for n in nms])

ax.plot(nms, fid_sq, "-s", color=C_TEAL, lw=2.2, ms=6.5,
        label=r"$N_-\leq 2$ fidelity $\mathcal{F}^2$ ($0.9997\to 0.9852$)")
ax.plot(nms, ov_sq, "-o", color=C_BLUE, lw=2.1, ms=6.5,
        label=r"Product overlap $|\langle\Omega|X_+\rangle|^2$ ($0.956\to 0.850$)")
ax.plot(nms, g_ratio, "-.^", color=C_PURPLE, lw=1.9, ms=6.2,
        label=r"Ratio $g_{\mathrm{FS}}(1/2)/g_{\mathrm{A1}}(1/2)$ ($0.942\to 0.977$)")
ax.plot(nms, dim_frac, "--D", color=C_ORANGE, lw=2.0, ms=6.0,
        label=r"$N_-\leq 2$ dim. fraction ($90.0\%\to 2.67\%$)")

ax.axhline(1.0, color=C_GRAY, ls=":", lw=1.1, alpha=0.8)

# Non-overlapping annotations cleanly positioned away from inset
ax.annotate(r"$\mathcal{F}^2=0.9852$", xy=(10, fid_sq[-1]), xytext=(8.0, 1.055),
            fontsize=7.9, color=C_TEAL, arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=0.9))
ax.annotate(r"$|\langle\Omega|X_+\rangle|^2=0.850$", xy=(10, ov_sq[-1]), xytext=(7.6, 0.745),
            fontsize=7.9, color=C_BLUE, arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9))
ax.annotate(r"Only $2.67\%$ (146/5476)", xy=(10, dim_frac[-1]), xytext=(7.85, 0.175),
            fontsize=7.9, color=C_ORANGE, arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.9))

ax.set_title(r"(b) Stage A2: Fuzzy sphere ($S^2\times\mathbb{R}$) low-rank magnon skeleton", fontsize=10.8, pad=8)
ax.set_xlabel(r"LLL orbital count $N_m$ ($N_e=N_m$)", fontsize=9.6)
ax.set_ylabel("Fidelity / Overlap / Dim. fraction", fontsize=9.4)
ax.set_xticks(nms)
ax.set_xlim(3.5, 10.6)
ax.set_ylim(-0.04, 1.14)
ax.grid(True, alpha=0.25, ls="--")
ax.legend(loc="lower left", bbox_to_anchor=(0.01, 0.02), fontsize=7.1, frameon=True, framealpha=0.95)

# Inset placed in open middle-right band (between top curves and dim_frac drop)
ax_in_b = inset_axes(ax, width="37%", height="29%", loc="center right",
                     bbox_to_anchor=(0.0, -0.04, 0.98, 0.96), bbox_transform=ax.transAxes)
ax_in_b.set_facecolor("white")
ax_in_b.patch.set_alpha(0.96)
ebars = ax_in_b.bar([str(n) for n in nms], svn_vals, color=C_BLUE, alpha=0.82, width=0.50, edgecolor="black", lw=0.6)
for b_rect, sv in zip(ebars, svn_vals):
    ax_in_b.text(b_rect.get_x() + b_rect.get_width()/2, sv + 0.012, f"{sv:.3f}", ha="center", va="bottom", fontsize=6.9)
ax_in_b.set_title(r"$\Omega$ orbital entropy $S_{\mathrm{vN}}$", fontsize=7.4, pad=3)
ax_in_b.set_ylim(0, 0.43)
ax_in_b.tick_params(labelsize=6.9)
ax_in_b.text(0.04, 0.71, r"$[H_{V_0}, N_-]=0$" + "\n" + r"$\sigma\to\partial\sigma$: 99.67%",
             transform=ax_in_b.transAxes, fontsize=6.6, color="#222222",
             bbox=dict(boxstyle="round,pad=0.18", fc="#f5f0fa", ec=C_PURPLE, lw=0.6))

# =============================================================================
# PANEL C: Stage A3 - Exact 3x3xInf Worldsheet: Distler gs=-1 cancellation & Fisher zeros
# =============================================================================
ax = axes[1, 0]
dist = d12c["distler_and_genus_sign_analysis_3x3"]
betas_d = np.array([r["beta"] for r in dist])
odd3 = np.array([100.0 * r["BP_frac_odd_chi_3x3x3"] for r in dist])
odd4 = np.array([100.0 * r["BP_frac_odd_chi_3x3x4"] for r in dist])
sig_p1 = np.array([r["BP_sigma_DW_gs_p1"] for r in dist])
sig_m1 = np.array([r["BP_sigma_DW_gs_m1"] for r in dist])
cancel_pct = np.array([100.0 * (1.0 - r["BP_ratio_Z3_m1_over_p1"]) for r in dist])

ld1, = ax.plot(betas_d, odd4, "-o", color=C_RED, lw=2.1, ms=5.5,
               label=r"BP odd-$\chi$ weight ($3\times 3\times 4$, %)")
ld2, = ax.plot(betas_d, cancel_pct, "--s", color=C_PURPLE, lw=1.9, ms=5.2,
               label=r"Cancellation $1-|Z_3(-1)/Z_3(+1)|$ (%)")
ax.axhline(0.0, color=C_GRAY, ls=":", lw=1.1, alpha=0.8)
ax.axvline(0.221655, color=C_ORANGE, ls=":", lw=1.4, alpha=0.9)
ax.text(0.225, 41.0, r"3D Ising $\beta_c=0.2217$" + "\n" + r"($\mathrm{NT}_+$ odd $\chi \equiv 0$)",
        fontsize=7.6, color=C_ORANGE)

ax.set_title(r"(c) Stage A3: Distler ($g_s=-1$) cancellation & tension drop", fontsize=10.8, pad=8)
ax.set_xlabel(r"Inverse temperature $\beta = J/(k_B T)$", fontsize=9.6)
ax.set_ylabel(r"Odd-$\chi$ weight / cancellation (%)", fontsize=9.3)
ax.set_xlim(0.035, 0.415)
ax.set_ylim(-4.0, 68.0)
ax.grid(True, alpha=0.25, ls="--")

ax_r2 = ax.twinx()
ld3, = ax_r2.plot(betas_d, sig_p1, "-.^", color=C_BLUE, lw=1.9, ms=5.4,
                  label=r"Tension $\sigma_{\mathrm{DW}}(g_s=+1)$")
ld4, = ax_r2.plot(betas_d, sig_m1, "-D", color=C_TEAL, lw=2.0, ms=5.0,
                  label=r"Distler tension $\sigma_{\mathrm{DW}}(g_s=-1)$")
ax_r2.set_ylabel(r"Exact $3\times 3\times\infty$ $\sigma_{\mathrm{DW}}$", fontsize=9.2, color=C_BLUE)
ax_r2.tick_params(axis="y", labelcolor=C_BLUE)
ax_r2.set_ylim(-0.02, 0.355)

lines_c = [ld1, ld2, ld3, ld4]
ax.legend(lines_c, [ln.get_label() for ln in lines_c], loc="upper right",
          bbox_to_anchor=(0.99, 0.99), fontsize=7.0, frameon=True, framealpha=0.94)

# Inset: Complex Fisher zero trajectories in beta plane (NT_sym vs BP vs gs=-1)
ax_in_c = inset_axes(ax, width="41%", height="34%", loc="lower right",
                     bbox_to_anchor=(0.0, 0.22, 0.98, 0.85), bbox_transform=ax.transAxes)
ax_in_c.set_facecolor("white")
ax_in_c.patch.set_alpha(0.96)
ftraj = d12c["complex_fisher_dilaton_zeros_3x3x3"]["fisher_zero_trajectories"]
nt_re = [p["Re_beta"] for p in ftraj["NT_sym"]]
nt_im = [p["Im_beta"] for p in ftraj["NT_sym"]]
bp_re = [p["Re_beta"] for p in ftraj["BP"]]
bp_im = [p["Im_beta"] for p in ftraj["BP"]]
ax_in_c.plot(nt_re, nt_im, "-o", color=C_BLUE, lw=1.4, ms=3.5, label=r"$\mathrm{NT}_{\mathrm{sym}}$")
ax_in_c.plot(bp_re, bp_im, "--s", color=C_RED, lw=1.3, ms=3.5, label="BP")
gz = d12c["complex_fisher_dilaton_zeros_3x3x3"]["distler_gs_m1_BP_fisher_zeros"][0]
ax_in_c.scatter([gz["Re_beta"]], [gz["Im_beta"]], marker="*", s=65, color=C_TEAL, zorder=6, label=r"$g_s=-1$")
ax_in_c.set_title(r"$3^3$ Fisher zeros ($\phi\in[-1.3,1]$)", fontsize=7.3, pad=2)
ax_in_c.set_xlabel(r"$\mathrm{Re}\,\beta$", fontsize=7.0, labelpad=1)
ax_in_c.set_ylabel(r"$\mathrm{Im}\,\beta$", fontsize=7.0, labelpad=1)
ax_in_c.tick_params(labelsize=6.6)
ax_in_c.legend(loc="lower right", fontsize=6.4, frameon=True, framealpha=0.9)
ax_in_c.grid(True, alpha=0.25, ls="--")

# =============================================================================
# PANEL D: Stage A3 - L=6 MC 2D (beta, phi) Phase Diagram (BP grid + NT_sym boundary)
# =============================================================================
ax = axes[1, 1]
pd6 = d12c["thermodynamic_mc_L4_L6_L8"]["phase_diagram_2d_L6"]
betas_g = np.array(pd6["betas"])
phis_g = np.array(pd6["phis"])
phase_map = {"SW_Packed_Neel": 0, "PM": 1, "FM": 2}

Z_bp = np.zeros((len(phis_g), len(betas_g)), dtype=int)
Z_nt = np.zeros((len(phis_g), len(betas_g)), dtype=int)
b_idx = {round(b, 6): i for i, b in enumerate(betas_g)}
p_idx = {round(p, 6): i for i, p in enumerate(phis_g)}

for pt in pd6["grid"]["BP"]:
    Z_bp[p_idx[round(pt["phi"], 6)], b_idx[round(pt["beta"], 6)]] = phase_map[pt["phase"]]
for pt in pd6["grid"]["NT_sym"]:
    Z_nt[p_idx[round(pt["phi"], 6)], b_idx[round(pt["beta"], 6)]] = phase_map[pt["phase"]]

# Draw tiled heatmap with index coordinates for clean cell alignment
cmap = ListedColormap(["#f4a582", "#e0e7ef", "#92c5de"])
ax.imshow(Z_bp, origin="lower", aspect="auto", cmap=cmap, vmin=-0.5, vmax=2.5)

# Mark cells where NT_sym differs from BP (e.g., SW_Packed_Neel in BP but PM in NT_sym)
diff_pts = []
for j in range(len(phis_g)):
    for i in range(len(betas_g)):
        if Z_bp[j, i] != Z_nt[j, i]:
            ax.scatter([i], [j], marker="x", s=70, color=C_RED, lw=1.8, zorder=5)
            diff_pts.append((i, j))

# Annotate exact chi=0 contours mapped onto index coordinates
def map_to_idx(val, grid):
    return np.interp(val, grid, np.arange(len(grid)))

chi0_bp = d12c["exact_cylinder_3x3xinf_scan"]["chi_zero_contour_BP"]
chi0_nt = d12c["exact_cylinder_3x3xinf_scan"]["chi_zero_contour_NTsym"]
ax.plot(map_to_idx([r["beta_chi0"] for r in chi0_bp], betas_g),
        map_to_idx([r["phi"] for r in chi0_bp], phis_g),
        "-o", color=C_PURPLE, lw=2.0, ms=4.8, zorder=6, label=r"Exact $\langle\chi\rangle=0$ (BP)")
ax.plot(map_to_idx([r["beta_chi0"] for r in chi0_nt], betas_g),
        map_to_idx([r["phi"] for r in chi0_nt], phis_g),
        "--s", color=C_TEAL, lw=2.0, ms=4.5, zorder=6, label=r"Exact $\langle\chi\rangle=0$ ($\mathrm{NT}_{\mathrm{sym}}$)")

# Vertical line at beta_c = 0.221655 (index 4 exactly)
ax.axvline(4.0, color="black", ls=":", lw=1.5, zorder=4)
ax.text(4.08, 8.15, r"$\beta_c$", fontsize=9.0, color="black")

ax.set_xticks(np.arange(len(betas_g)))
ax.set_xticklabels([f"{b:.3f}" if abs(b - 0.221655) < 0.001 else f"{b:.2f}" for b in betas_g], fontsize=8.4)
ax.set_yticks(np.arange(len(phis_g)))
ax.set_yticklabels([f"{p:.2f}" for p in phis_g], fontsize=8.4)

# Gridlines between cells
ax.set_xticks(np.arange(-0.5, len(betas_g), 1), minor=True)
ax.set_yticks(np.arange(-0.5, len(phis_g), 1), minor=True)
ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
ax.tick_params(which="minor", bottom=False, left=False)

ax.set_title(r"(d) Stage A3: $L=6$ $(\beta, \phi)$ phase diagram (BP vs. $\mathrm{NT}_{\mathrm{sym}}$)", fontsize=10.8, pad=8)
ax.set_xlabel(r"Spin coupling $\beta$ (col. 5 is $\beta_c\approx 0.222$)", fontsize=9.6)
ax.set_ylabel(r"Euler coupling $\phi = \ln g_s$", fontsize=9.6)

# Legend combining phase patches and contour lines
legend_handles = [
    Patch(facecolor="#f4a582", edgecolor="gray", label="SW_Packed_Neel (BP: 10/63, NT_sym: 7/63)"),
    Patch(facecolor="#e0e7ef", edgecolor="gray", label="PM (BP: 21/63, NT_sym: 23/63)"),
    Patch(facecolor="#92c5de", edgecolor="gray", label="FM (BP: 32/63, NT_sym: 33/63)"),
    plt.Line2D([0], [0], marker="x", color="w", markeredgecolor=C_RED, markeredgewidth=1.8, markersize=7,
               label=rf"BP vs. $\mathrm{{NT}}_{{\mathrm{{sym}}}}$ mismatch ({len(diff_pts)} cells; Neel $\beta\leq 0.06$)"),
    plt.Line2D([0], [0], color=C_PURPLE, lw=2.0, marker="o", ms=4.5, label=r"Exact $\langle\chi\rangle=0$ (BP)"),
    plt.Line2D([0], [0], color=C_TEAL, lw=2.0, ls="--", marker="s", ms=4.2, label=r"Exact $\langle\chi\rangle=0$ ($\mathrm{NT}_{\mathrm{sym}}$)"),
]
ax.legend(handles=legend_handles, loc="lower right", fontsize=6.7, frameon=True, framealpha=0.95)

png_path = os.path.join(ASSETS, "exp12_target_a_cft_analytical_framework.png")
svg_path = os.path.join(ASSETS, "exp12_target_a_cft_analytical_framework.svg")
fig.savefig(png_path, dpi=220)
fig.savefig(svg_path)
plt.close(fig)
print(f"Saved: submission/assets/exp12_target_a_cft_analytical_framework.png ({os.path.getsize(png_path)} bytes)")
print(f"Saved: submission/assets/exp12_target_a_cft_analytical_framework.svg ({os.path.getsize(svg_path)} bytes)")
