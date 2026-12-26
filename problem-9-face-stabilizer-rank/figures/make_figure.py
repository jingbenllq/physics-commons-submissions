#!/usr/bin/env python3
"""
Regenerate figures/face_state_asymptotic_breakthrough.{png,svg}
from certificates/asymptotic_record_summary.json with clean math typography.
"""

import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SUMMARY_PATH = os.path.join(ROOT, "certificates", "asymptotic_record_summary.json")


def main():
    with open(SUMMARY_PATH, "r", encoding="utf-8") as f:
        s = json.load(f)

    table = s["finite_table"]
    m_vals = [row["m"] for row in table]
    eff_offsets = [(row["eff_exp"] - 0.373300) * 1e6 for row in table]
    gamma_new = (float(s["gamma_F_new_50dps"]) - 0.373300) * 1e6
    gamma_old = (float(s["gamma_F_prior_astra_50dps"]) - 0.373300) * 1e6
    delta_gamma = float(s["delta_gamma_F"]) * 1e6
    rho_val = float(s["rho_50dps"])

    M = np.array(s["M_chain"], dtype=int)
    histA = s["gluing_spec"]["histA"]
    # Column sums of M = T_cross * P_(1,2,0)
    col_sums = M.sum(axis=0).tolist()

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "mathtext.fontset": "dejavusans",
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.7), gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.patch.set_facecolor("white")

    # Panel A: Periodic cross-block exponent convergence
    ax1.axhline(gamma_old, color="#B22222", linestyle="--", linewidth=1.8,
                label=r"Prior balanced bound: $\log_2(3945)/32$")
    ax1.axhline(gamma_new, color="#1F618D", linestyle=":", linewidth=1.8,
                label=r"New asymptotic limit: $\log_2(\rho)/32$")
    ax1.fill_between(m_vals, eff_offsets, gamma_old, color="#5DADE2", alpha=0.18)
    ax1.plot(m_vals, eff_offsets, color="#154360", marker="o", markersize=5.2, linewidth=2.1,
             label=r"Cross-block chain: $\log_2(\chi_m/3)/(m-4)$")

    ax1.set_xticks(m_vals)
    ax1.set_xlim(24, 336)
    ax1.set_ylim(0.0, 7.6)
    ax1.grid(True, linestyle="--", linewidth=0.5, alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    ax1.set_title("A. Periodic Cross-Block Exponent Convergence", fontsize=11.5, fontweight="bold", pad=10)
    ax1.set_xlabel(r"Number of face magic states $m = 32t + 4$ (qubits)", fontsize=10, labelpad=6)
    ax1.set_ylabel(r"Exponent offset $(\gamma - 0.373300) \times 10^6$ (bits/qubit)", fontsize=10, labelpad=6)

    # Annotations
    ax1.annotate("t=1, m=36\n11,835 terms (tie)",
                 xy=(36, eff_offsets[0]), xytext=(46, 6.95),
                 fontsize=8.2, color="#333333",
                 arrowprops=dict(arrowstyle="->", color="#555555", lw=0.8))
    ax1.annotate("t=2, m=68\n−5,616 terms saved",
                 xy=(68, eff_offsets[1]), xytext=(96, 4.95),
                 fontsize=8.2, fontweight="bold", color="#154360",
                 arrowprops=dict(arrowstyle="->", color="#154360", lw=0.9))
    ax1.annotate("t=3, m=100\n−44.68M terms saved",
                 xy=(100, eff_offsets[2]), xytext=(110, 3.65),
                 fontsize=8.2, color="#1F618D",
                 arrowprops=dict(arrowstyle="->", color="#1F618D", lw=0.8))

    bbox_text = rf"$\Delta\gamma_F = {delta_gamma:.3f} \times 10^{{-6}}$" + "\n" + rf"($\rho = {rho_val:.4f} < 3945$)"
    ax1.text(248, 5.15, bbox_text, fontsize=9.0, ha="center", va="center",
             color="#154360", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#EBF5FB", edgecolor="#2E86C1", linewidth=1.0))

    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1, frameon=False, fontsize=8.8)

    # Panel B: Cross-block transfer matrix heatmap
    im = ax2.imshow(M, cmap="Blues", vmin=1220, vmax=1380, aspect="auto")
    ax2.set_title(r"B. Cross-Block Transfer Matrix $M = T_{\mathrm{cross}}\,P_{(1,2,0)}$",
                  fontsize=11.5, fontweight="bold", pad=10)
    ax2.set_xticks([0, 1, 2])
    ax2.set_yticks([0, 1, 2])
    ax2.set_xticklabels([rf"$\pi(\mathrm{{legB}})={j}$" + f"\n(col {col_sums[j]:,d})" for j in range(3)], fontsize=8.8)
    ax2.set_yticklabels([f"legA = {i}\n(sum {histA[i]:,d})" for i in range(3)], fontsize=8.8)
    ax2.set_xlabel(r"Glued target digit $\pi_{(1,2,0)}(\mathrm{legB})$ on copy $t+1$ (mod 3)", fontsize=9.8, labelpad=8)
    ax2.set_ylabel(r"Source interior legA on copy $t$ (mod 3)", fontsize=9.8, labelpad=6)

    for i in range(3):
        for j in range(3):
            val = M[i, j]
            q = val // 9
            txt_color = "white" if val >= 1340 else "#111111"
            ax2.text(j, i, f"{val:,d}\n(9 × {q})", ha="center", va="center",
                     color=txt_color, fontsize=9.5, fontweight="bold")

    cbar = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cbar.set_label("Joint term count in L=4 unit cell (terms)", fontsize=9.2)

    plt.tight_layout()
    plt.subplots_adjust(bottom=0.24, wspace=0.28)

    png_path = os.path.join(HERE, "face_state_asymptotic_breakthrough.png")
    svg_path = os.path.join(HERE, "face_state_asymptotic_breakthrough.svg")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(svg_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {png_path} and {svg_path}")


if __name__ == "__main__":
    main()
