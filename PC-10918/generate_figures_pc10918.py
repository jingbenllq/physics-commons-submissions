"""
Reproducible Publication Figure Generator for OpenRSI Physics Commons PC-10918.
Generates two 3-panel 300 DPI figures (PNG + vector SVG) in assets/:
  1) assets/fig1_ds4_efthedron_and_locality.{png,svg}
  2) assets/fig2_trispectrum_and_efti_bounds.{png,svg}

All numerical data, islands, UV benchmarks, trispectrum templates, and EFTI bands
are loaded directly from `pc10918_results.json` emitted by `verify_pc10918.py`
(zero hardcoded curve data; strictly English labels; APS/SciencePlots palette).
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import json
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

# APS / SciencePlots standard palette
COL_BLUE = "#0072BD"     # Royal Blue
COL_GREEN = "#009E73"    # Emerald Green
COL_RED = "#D95319"      # Crimson Orange-Red
COL_AMBER = "#E69F00"    # Amber
COL_PURPLE = "#7E2F8E"   # Deep Violet
COL_SLATE = "#334155"    # Dark Slate

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.titlesize": 11.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.3,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9.4,
    "ytick.labelsize": 9.4,
    "axes.linewidth": 1.0,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})

ROOT_DIR = pathlib.Path(__file__).resolve().parent
OUT_DIR = ROOT_DIR / "assets"
OUT_DIR.mkdir(parents=True, exist_ok=True)
SNAP_PATH = ROOT_DIR / "pc10918_results.json"


def make_fig1(snap):
    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.3), constrained_layout=True)

    # --- Panel (a): TRUE Bulk Box-Ordered dS_4 EFThedron Islands (6x6 M6 Bulk-to-Mellin Inverted) ---
    ax = axes[0]
    ef = snap["efhedron_d2"]
    poly_flat = np.array(ef["poly_b_flat"])
    poly_30 = np.array(ef["poly_b_30"])
    poly_20 = np.array(ef["poly_b_20"])
    poly_15 = np.array(ef["poly_b_15"])

    ax.add_patch(Polygon(poly_15, closed=True, facecolor=COL_AMBER, alpha=0.10, edgecolor=COL_AMBER, lw=1.4, ls="-.",
                         label=r"Bulk $\mathrm{dS}_4$: $\Lambda/H = 15.07$"))
    ax.add_patch(Polygon(poly_20, closed=True, facecolor=COL_RED, alpha=0.12, edgecolor=COL_RED, lw=1.7,
                         label=r"Bulk $\mathrm{dS}_4$: $\Lambda/H = 20.06$"))
    ax.add_patch(Polygon(poly_30, closed=True, facecolor=COL_BLUE, alpha=0.18, edgecolor=COL_BLUE, lw=2.0,
                         label=r"Bulk $\mathrm{dS}_4$: $\Lambda/H = 30.04$"))
    ax.add_patch(Polygon(poly_flat, closed=True, facecolor="none", edgecolor=COL_GREEN, lw=1.8, ls="--",
                         label=r"Flat space ($H/\Lambda \to 0$)"))

    uv = snap["uv_mu30"]["bulk"]
    ax.scatter(*uv["uv1"], s=58, color=COL_BLUE, edgecolor="black", zorder=6, marker="o",
               label=r"UV1: $J=0$ cusp (pinned $+1$)")
    ax.scatter(*uv["uv2"], s=58, color=COL_GREEN, edgecolor="black", zorder=6, marker="s",
               label=r"UV2: Full $S^4$ 1-loop bubble")
    ax.scatter(*uv["uv3"], s=66, color=COL_AMBER, edgecolor="black", zorder=6, marker="^",
               label=r"UV3: $J=0,2,4$ tower")
    ax.scatter(*uv["uv4"], s=64, color=COL_PURPLE, edgecolor="black", zorder=6, marker="D",
               label=r"UV4: Multi-mass Regge")
    ax.scatter(*uv["ghost"], s=85, color=COL_RED, zorder=7, marker="X", lw=1.0,
               label=r"Ghost $J=2$ (excluded)")

    ax.set_xlabel(r"Bulk $\bar{c}_3^{\nabla^2} \equiv \Lambda^2 c_3^{\nabla^2} / c_2^{\nabla^2}$")
    ax.set_ylabel(r"Bulk $\bar{c}_4^{\nabla^2} \equiv \Lambda^4 c_4^{\nabla^2} / c_2^{\nabla^2}$")
    ax.set_title(r"(a) Sampled-Spectrum Bulk $\mathrm{dS}_4$ EFThedron ($\Delta_\varphi=2$, $M_6^{-1}$)")
    ax.set_xlim(-3.78, 3.85)
    ax.set_ylim(-0.08, 1.62)
    ax.grid(True)
    ax.legend(loc="upper right", frameon=True, framealpha=0.95, ncol=1, fontsize=6.6,
              borderpad=0.35, labelspacing=0.26, handlelength=1.8)

    # Non-overlapping inset in empty lower-right corner (x > 1.35, clear of UV2 at x=0.57):
    ax_in = ax.inset_axes([0.69, 0.08, 0.29, 0.34])
    pm_15 = np.array(ef["poly_m_15"])
    pm_fl = np.array(ef["poly_m_flat"])
    ax_in.add_patch(Polygon(pm_15, closed=True, facecolor=COL_RED, alpha=0.14, edgecolor=COL_RED, lw=1.2))
    ax_in.add_patch(Polygon(pm_fl, closed=True, facecolor="none", edgecolor=COL_GREEN, lw=1.1, ls="--"))
    ax_in.set_title(r"Mellin $(\bar{g}_3,\bar{g}_4)$, $\Lambda/H=15$", fontsize=7.0, pad=2)
    ax_in.set_xlim(-7.3, 2.2)
    ax_in.set_ylim(-0.05, 1.85)
    ax_in.tick_params(labelsize=6.4)
    ax_in.grid(True, alpha=0.25)

    # --- Panel (b): Exact Bulk dS_4 Fierz-Pauli Spin-2 Curvature Shift & Thresholds ---
    ax = axes[1]
    x_grid = np.linspace(2.12, 24.0, 500)
    ratio_phi = (x_grid * (2.0 * x_grid - 5.0)) / (2.0 * (x_grid - 2.0) * (x_grid + 2.0))
    ratio_conf = x_grid / (x_grid + 2.0)

    ax.axvspan(0.0, 2.0, color=COL_RED, alpha=0.14, label=r"Higuchi ghost ($M_2^2 < 2H^2$)")
    ax.axvspan(2.0, 6.0, color=COL_AMBER, alpha=0.10, label=r"Non-local $\nabla^2=0$ trace ($2 < M_2^2/H^2 < 6$)")
    ax.axvline(2.0, color=COL_RED, ls="-", lw=1.4)
    ax.axvline(6.0, color=COL_SLATE, ls="--", lw=1.3, label=r"Local EFT threshold ($M_2^2 = 6H^2$)")
    ax.axhline(1.0, color=COL_GREEN, ls="--", lw=1.5, label="Flat-space Fierz-Pauli limit")
    ax.axhline(0.0, color="black", ls=":", lw=0.9)

    ax.plot(x_grid, ratio_phi, color=COL_RED, lw=2.2,
            label=r"Massless $\phi$ ($T \neq 0$): $\frac{1 - \frac{5}{2}H^2/M_2^2}{1 - 4 H^4/M_2^4}$")
    ax.plot(x_grid, ratio_conf, color=COL_BLUE, lw=2.0,
            label=r"Conformal $\varphi$ ($T=0$): $(1 + 2 H^2/M_2^2)^{-1}$")
    ax.scatter([2.5], [0.0], color=COL_RED, edgecolor="black", s=50, zorder=6)
    ax.annotate(r"Zero at $\mu=\frac{1}{2}$" + "\n" + r"($M_2^2=\frac{5}{2}H^2$)",
                xy=(2.5, 0.0), xytext=(6.8, -0.26),
                arrowprops=dict(arrowstyle="->", color=COL_RED, lw=1.2),
                fontsize=8.2, color=COL_RED, fontweight="bold")

    ax.set_xlabel(r"$M_2^2 / H^2$")
    ax.set_ylabel(r"$c_{2,0}^{(J=2)}(\mathrm{dS}_4)\;/\;c_{2,0}^{(J=2)}(\mathrm{flat})$")
    ax.set_title(r"(b) Exact Bulk $\mathrm{dS}_4$ Fierz-Pauli Spin-2 Thresholds")
    ax.set_xlim(0.0, 24.0)
    ax.set_ylim(-1.1, 1.25)
    ax.grid(True)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4)

    # --- Panel (c): 4-Point Locality Ceiling N_*, Stokes Floor & Physical BD Collider Floor ---
    ax = axes[2]
    loc = snap["locality"]
    palette = {"5": COL_RED, "8": COL_AMBER, "12": COL_BLUE, "16": COL_GREEN}
    for mu_s in ["5", "8", "12", "16"]:
        col = palette[mu_s]
        d = loc[mu_s]
        ns = np.array(d["n"])
        ep = np.array(d["errs_part"])
        ebd = np.array(d["errs_bd"])
        mask = ep < 1e3
        ax.semilogy(ns[mask], ep[mask], "-o", ms=3.2, lw=1.6, color=col,
                    label=rf"$\mu={mu_s}$ ($N_{{*\,[2612]}}={d['N_star']:.1f}$)")
        mask_bd = ebd < 1e3
        ax.semilogy(ns[mask_bd], ebd[mask_bd], "--", lw=1.25, color=col, alpha=0.82)
        ax.axhline(d["boltz"], color=col, ls=":", lw=1.0, alpha=0.75)

    ax.text(14.5, 1.8e-5, r"Solid: Stokes ($\hat{F}_{\mathrm{part}}$)" + "\n" + r"Dashed: Phys BD ($\hat{F}_{\mathrm{BD}}$)" + "\n" + r"Dotted: $\pi/\cosh(\pi\mu)$",
            fontsize=7.8, color=COL_SLATE,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=COL_SLATE, alpha=0.90))
    ax.set_xlabel(r"Derivative EFT Truncation Order $N$ (in $(\nabla^2 / M^2)^N$)")
    ax.set_ylabel(r"Relative Error $|\hat{F}_{\mathrm{EFT}}^{(N)} - \hat{F}| / |\hat{F}|$")
    ax.set_title(r"(c) 4-Point Locality Ceiling & Collider Floor ($u = 1/\sqrt{3}$)")
    ax.set_xlim(0, 30)
    ax.set_ylim(1e-23, 1e2)
    ax.grid(True, which="major")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8)

    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"fig1_ds4_efthedron_and_locality.{ext}", dpi=300)
    plt.close(fig)



def make_fig2(snap):
    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.3), constrained_layout=True)

    # --- Panel (a): Exact lambda_0-Subtracted Horizon-Scale Contact Trispectrum Shapes (from JSON!) ---
    ax = axes[0]
    tr = snap["trispectrum"]
    dSc = tr["dS_conf"]
    cfg_keys = ["Squashed", "PlanarSquare", "Rhombus60", "Folded"]
    cfg_labels = ["Squashed", "Planar\nSquare", "Rhombus\n($60^\\circ$)", "Collinear\nFolded"]
    dS0 = np.array([dSc["0"][k] for k in cfg_keys])
    dS1 = np.array([dSc["1"][k] for k in cfg_keys])
    dS2 = np.array([dSc["2"][k] for k in cfg_keys])

    x_pos = np.arange(len(cfg_labels))
    w = 0.25
    ax.bar(x_pos - w, dS0 / dS0[-1], width=w, color=COL_BLUE, edgecolor="black", lw=0.7,
           label=r"$\mathcal{O}_{2,0}$ (4-deriv, $\Delta S_{\mathrm{Fold}}=+\frac{1}{4}$)")
    ax.bar(x_pos, dS1 / dS1[-1], width=w, color=COL_GREEN, edgecolor="black", lw=0.7,
           label=r"$\mathcal{O}_{3,0}^{\nabla^2}$ (6-deriv, $\Delta S_{\mathrm{Fold}}=+\frac{9}{8}$)")
    ax.bar(x_pos + w, dS2 / dS2[-1], width=w, color=COL_RED, edgecolor="black", lw=0.7,
           label=r"$\mathcal{O}_{4,0}^{\nabla^2}$ (8-deriv, $\Delta S_{\mathrm{Fold}}=+\frac{119}{12}$)")
    ax.axhline(0.0, color="black", lw=0.9)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(cfg_labels)
    ax.set_ylabel(r"Normalized Shape Ratio $\Delta S_n(\mathcal{C}-\mathrm{Eq})\;/\;\Delta S_n(\mathrm{Fold}-\mathrm{Eq})$")
    ax.set_title(r"(a) Exact $\lambda_0$-Subtracted Trispectrum Templates ($k_T=4$)")
    ax.set_ylim(-0.18, 1.15)
    ax.grid(True, axis="y")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.9)

    # --- Panel (b): TRUE 6x6 (12-deriv) Bulk-Mapped 2D Horizon-Scale Contact Trispectrum Island ---
    ax = axes[1]
    sh20 = np.array(tr["ortho_b20"])
    sh30 = np.array(tr["ortho_b30"])
    uv_pts = np.array(tr["ortho_uv30"])
    bad_pt = np.array(tr["ortho_bad30"])

    ax.add_patch(Polygon(sh20, closed=True, facecolor=COL_RED, alpha=0.14, edgecolor=COL_RED, lw=1.7,
                         label=r"Bulk UV-allowed ($\Lambda/H=20.06$)"))
    ax.add_patch(Polygon(sh30, closed=True, facecolor=COL_BLUE, alpha=0.22, edgecolor=COL_BLUE, lw=2.0,
                         label=r"Bulk UV-allowed ($\Lambda/H=30.04$)"))
    ax.scatter([0.0], [0.0], s=85, marker="*", color=COL_GREEN, edgecolor="black", zorder=7,
               label=r"Leading $\mathcal{O}_{2,0}$ ($0, 0$)")
    ax.scatter(uv_pts[:, 0], uv_pts[:, 1], s=46, color=COL_BLUE, edgecolor="black", zorder=6,
               label=r"UV1-UV4 ($\Lambda/H=30.04$)")
    ax.scatter([bad_pt[0]], [bad_pt[1]], s=95, marker="X", color=COL_RED, zorder=7,
               label=r"$N_4$-violating bulk $J=4$ ($\Lambda/H=30$)")

    ax.axhline(0.0, color="black", ls=":", lw=0.8)
    ax.axvline(0.0, color="black", ls=":", lw=0.8)
    ax.set_xlabel(r"$(R_{\mathrm{Sq}} - 0.25) \times 10^{3}$")
    ax.set_ylabel(r"$R_{\perp} \equiv [(R_{\mathrm{Rh}} - 0.4375) - \frac{3}{4}(R_{\mathrm{Sq}} - 0.25)] \times 10^{4}$")
    ax.set_title(r"(b) Sampled-Spectrum Horizon Trispectrum Island ($k_T=4$, $M_6^{-1}$)")
    ax.set_xlim(-3.0, 15.6)
    ax.set_ylim(-0.36, 0.028)
    ax.grid(True)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.3)

    # --- Panel (c): Weakly Boost-Broken EFTI Bounds (TRUE Massless Delta_phi=3 Bulk vs Symmetric vs Naive Mellin) ---
    ax = axes[2]
    d3 = snap["efhedron_d3"]
    flat_b = snap["efhedron_d2"]["flat_bulk"]
    mus_d3 = [50.0, 30.0, 20.0]
    eps_d3 = [0.0] + [1.0 / (m**2 + 2.25) for m in mus_d3]
    c3_bulk_lo = [flat_b["x3_min"]] + [d3["bulk_n4"][str(m)]["x3_min"] for m in mus_d3]
    c3_bulk_hi = [flat_b["x3_max"]] + [d3["bulk_n4"][str(m)]["x3_max"] for m in mus_d3]
    # Symmetric-contracted basis c3_sym = c3 / (1 + 6 * eps * c3) for massless phi (kappa = 6):
    c3_sym_lo = [v / (1.0 + 6.0 * e * v) for v, e in zip(c3_bulk_lo, eps_d3)]
    c3_sym_hi = [v / (1.0 + 6.0 * e * v) for v, e in zip(c3_bulk_hi, eps_d3)]
    # Naive flat-dict Mellin (2/3 g3) for contrast (showing why M6^{-1} matters!):
    c3_mel_lo = [flat_b["x3_min"]] + [(2.0 / 3.0) * d3["mellin_n4"][str(m)]["x3_min"] for m in mus_d3]
    c3_mel_hi = [flat_b["x3_max"]] + [(2.0 / 3.0) * d3["mellin_n4"][str(m)]["x3_max"] for m in mus_d3]

    eps_arr = np.array(eps_d3) * 1e3
    ax.fill_between(eps_arr, c3_bulk_lo, c3_bulk_hi, color=COL_BLUE, alpha=0.18,
                    label=r"Bulk $X\nabla^2 X$ band ($\Delta_\phi=3$)")
    ax.plot(eps_arr, c3_bulk_hi, "-o", color=COL_BLUE, lw=2.0, ms=4.5, label=r"Bulk $\nabla^2$-ordered (pinned $+1$)")
    ax.plot(eps_arr, c3_bulk_lo, "-o", color=COL_BLUE, lw=2.0, ms=4.5)
    ax.plot(eps_arr, c3_sym_lo, "--s", color=COL_PURPLE, lw=1.7, ms=4.0, label=r"Symmetric basis ($\kappa=6$ shift)")
    ax.plot(eps_arr, c3_sym_hi, "--s", color=COL_PURPLE, lw=1.7, ms=4.0)
    ax.plot(eps_arr, c3_mel_lo, ":^", color=COL_RED, lw=1.5, ms=4.0, alpha=0.85, label=r"Naive Mellin $\frac{2}{3}\bar{g}_3$ (uninverted)")
    ax.plot(eps_arr, c3_mel_hi, ":^", color=COL_RED, lw=1.5, ms=4.0, alpha=0.85)
    ax.axhline(1.0, color=COL_GREEN, ls="--", lw=1.1, alpha=0.8)
    ax.axhline(flat_b["x3_min"], color=COL_GREEN, ls="--", lw=1.1, alpha=0.8)

    ax.set_xlabel(r"Curvature Expansion Parameter $(H / \Lambda)^2 \times 10^{3}$")
    ax.set_ylabel(r"Massless EFTI Coupling Ratio $\Lambda^2 c_3 / c_2$")
    ax.set_title(r"(c) Weakly Boost-Broken EFTI ($\Delta_\phi=3$, $\alpha_{\mathrm{bb}} \ll 1$)")
    ax.set_xlim(-0.15, 2.75)
    ax.set_ylim(-4.75, 1.55)
    ax.grid(True)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.54), frameon=True, framealpha=0.93, fontsize=7.2)

    # Inset: subluminal slow-roll sound speed c_s^2(alpha_bb) with strong boost-breaking OPEN region shaded:
    ax_in = ax.inset_axes([0.55, 0.34, 0.42, 0.35])
    al = np.linspace(0.0, 0.25, 200)
    cs2 = (1.0 + 2.0 * al) / (1.0 + 6.0 * al)
    ax_in.plot(al, cs2, color=COL_BLUE, lw=1.8)
    ax_in.axhline(1.0, color=COL_RED, ls=":", lw=1.0)
    ax_in.axvspan(0.10, 0.25, color=COL_SLATE, alpha=0.18)
    ax_in.text(0.175, 0.85, "Strong BB\n(OPEN)", ha="center", va="center", fontsize=6.7, color=COL_SLATE, fontweight="bold")
    ax_in.set_xlabel(r"$\alpha_{\mathrm{bb}} = \bar{X}/\Lambda^4$", fontsize=7.2, labelpad=1)
    ax_in.set_ylabel(r"$c_s^2$", fontsize=7.4, labelpad=1)
    ax_in.set_xlim(0.0, 0.25)
    ax_in.set_ylim(0.55, 1.05)
    ax_in.tick_params(labelsize=6.9)
    ax_in.grid(True, alpha=0.25)

    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"fig2_trispectrum_and_efti_bounds.{ext}", dpi=300)
    plt.close(fig)


def main():
    if not SNAP_PATH.exists():
        raise FileNotFoundError(f"Run verify_pc10918.py first to generate {SNAP_PATH}")
    snap = json.loads(SNAP_PATH.read_text(encoding="utf-8"))
    make_fig1(snap)
    make_fig2(snap)
    print(f"Saved 300 DPI PNG + vector SVG figures to {OUT_DIR} directly from {SNAP_PATH.name}")


if __name__ == "__main__":
    main()
