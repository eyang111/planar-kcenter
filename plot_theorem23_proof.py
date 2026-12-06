"""Appendix figure: Theorem 2 (AM single-center cover) and Theorem 3
(Gonzalez >= 4 centers for R < d < sqrt(2)R) proof geometry, styled to match
the consensus paper figures (sans-serif, exact plot_labels.py colors).
Writes results/plots/theorem23_proof.{png,pdf}.
"""
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import numpy as np
from plot_labels import color as pl_color

C_W = pl_color("CLUSTERFUCKS-W")
C_CEN = pl_color("centroid")
C_AM_BIO = pl_color("CLUSTERFUCKS-AM-bio")
C_TRAP = pl_color("Hopper+LS")

BLK = "#000000"
DARK = "#222222"
GRAY = "#666666"
FAINT = "#efefef"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "font.size": 7.5,
    "axes.titlesize": 7.8,
    "axes.titleweight": "normal",
    "text.color": BLK,
    "legend.frameon": True,
    "legend.edgecolor": "#888888",
    "legend.facecolor": "white",
    "legend.framealpha": 0.96,
    "legend.fancybox": False,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def main():
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(6.5, 2.22), dpi=240,
        gridspec_kw={"width_ratios": [1.05, 1.05], "wspace": 0.14},
    )
    fig.subplots_adjust(left=0.02, right=0.98, top=0.87, bottom=0.17)

    # -------------------------------------------------------------------------
    # (a) Theorem 2 (AM single-center cover, exact d = 1.24, R = 1.0 -> G = 0.24)
    # -------------------------------------------------------------------------
    R, d_val = 1.0, 1.24
    g_rad = d_val - R
    ax1.add_patch(Circle((0, 0), R, facecolor="white", edgecolor=BLK, lw=0.9, zorder=1))

    h = 0.20
    ys = np.linspace(-math.sqrt(R**2 - (-R + h)**2), math.sqrt(R**2 - (-R + h)**2), 80)
    xs = -np.sqrt(R**2 - ys**2)
    ax1.fill(
        np.concatenate([xs, np.full_like(ys, -R + h)[::-1]]),
        np.concatenate([ys, ys[::-1]]),
        facecolor=FAINT, edgecolor=GRAY, lw=0.7, zorder=2,
    )

    p = np.array([-0.90, 0.0])
    q = np.array([p[0] + d_val, 0.0])  # +0.34
    q_rad = 0.22
    c_hit = np.array([0.16, 0.0])

    ax1.add_patch(Circle((0, 0), g_rad, facecolor=to_rgba(C_W, 0.14), edgecolor=C_W, lw=0.9, ls="--", zorder=3))
    ax1.add_patch(Circle(q, q_rad, facecolor=to_rgba(C_CEN, 0.10), edgecolor=C_CEN, lw=0.9, zorder=4))

    ax1.scatter([p[0]], [p[1]], s=20, color=BLK, zorder=7)
    ax1.annotate("", xy=(q[0] - 0.04, 0.0), xytext=(p[0] + 0.04, 0.0),
                 arrowprops=dict(arrowstyle="->", color=BLK, lw=0.8))
    ax1.text(-0.48, 0.11, "$+d$", fontsize=6.8, color=BLK, ha="center", va="bottom")

    ax1.scatter([q[0]], [q[1]], s=18, marker="+", color=C_CEN, lw=1.05, zorder=7)
    ax1.scatter([c_hit[0]], [c_hit[1]], s=38, marker="*", color=C_W, zorder=8)

    # Clean non-overlapping proof callouts
    ax1.annotate(
        "left cap $S$", xy=(-0.92, 0.34), xytext=(-1.30, 0.56),
        fontsize=6.5, color=DARK, ha="right", va="center",
        arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.6),
    )
    ax1.annotate(
        "good disk $G$ ($d{-}R$)", xy=(-0.05, 0.24), xytext=(-0.42, 1.12),
        fontsize=6.4, color=C_W, ha="center", va="bottom",
        arrowprops=dict(arrowstyle="->", color=C_W, lw=0.65),
    )
    ax1.annotate(
        "$c \\in G \\cap Q$", xy=(0.17, 0.06), xytext=(0.92, 1.04),
        fontsize=6.4, color=C_W, ha="left", va="bottom",
        arrowprops=dict(arrowstyle="->", color=C_W, lw=0.65),
    )
    ax1.annotate(
        "ball $Q = B(q, \\delta)$", xy=(q[0] + q_rad + 0.02, 0.0), xytext=(1.15, 0.0),
        fontsize=6.4, color=C_CEN, ha="left", va="center",
        arrowprops=dict(arrowstyle="->", color=C_CEN, lw=0.65),
    )
    ax1.text(p[0], -0.20, "$p$", fontsize=7.0, color=BLK, ha="center", va="top")
    ax1.text(q[0] + 0.02, -0.32, "$q$", fontsize=7.0, color=C_CEN, ha="center", va="top")

    ax1.set_xlim(-2.15, 2.35)
    ax1.set_ylim(-1.14, 1.38)
    ax1.set_aspect("equal", adjustable="box")
    ax1.axis("off")
    ax1.set_title("(a) Theorem 2 (AM single-center cover)", fontsize=7.8, pad=8)

    # -------------------------------------------------------------------------
    # (b) Theorem 3 (Gonzalez >= 4 centers, R < d < sqrt(2)*R)
    # -------------------------------------------------------------------------
    d3 = 1.24  # R = 1.0 < 1.24 < 1.414 = sqrt(2)*R
    clip_disk = Circle((0, 0), R, transform=ax2.transData)
    ax2.add_patch(Circle((0, 0), R, facecolor="white", edgecolor=BLK, lw=0.9, zorder=1))

    # Shaded coverage of c1=(-R, 0) and c2=(R, 0), clipped cleanly inside B(0, R)
    for cx in (-R, R):
        cov_fill = Circle((cx, 0.0), d3, facecolor=to_rgba(C_TRAP, 0.08), edgecolor="none", zorder=2)
        ax2.add_patch(cov_fill)
        cov_fill.set_clip_path(clip_disk)
        cov_edge = Circle((cx, 0.0), d3, facecolor="none", edgecolor=C_TRAP, lw=0.75, ls="--", alpha=0.85, zorder=3)
        ax2.add_patch(cov_edge)
        cov_edge.set_clip_path(clip_disk)

    # Re-stroke outer disk rim cleanly on top
    ax2.add_patch(Circle((0, 0), R, facecolor="none", edgecolor=BLK, lw=0.9, zorder=4))

    # Rim picks c1, c2
    ax2.scatter([-R, R], [0.0, 0.0], s=22, color=C_TRAP, zorder=7)
    ax2.text(-R - 0.14, 0.0, "$c_1$", fontsize=7.0, color=C_TRAP, ha="right", va="center")
    ax2.text(R + 0.14, 0.0, "$c_2$", fontsize=7.0, color=C_TRAP, ha="left", va="center")

    # Uncovered poles a = (0, R) and b = (0, -R)
    ax2.scatter([0.0, 0.0], [R, -R], s=26, facecolor="white", edgecolor=C_TRAP, lw=1.1, zorder=8)
    ax2.text(0.08, R + 0.10, "$a = (0, R)$", fontsize=6.6, color=BLK, ha="left", va="bottom")
    ax2.text(0.08, -R - 0.12, "$b = (0, -R)$", fontsize=6.6, color=BLK, ha="left", va="top")

    # Chord c1 -> a of length sqrt(2)*R > d
    ax2.plot([-R, 0.0], [0.0, R], color=C_TRAP, lw=0.95, zorder=5)
    ax2.text(-0.42, 0.42, "$\\sqrt{2}R > d$", fontsize=6.2, color=C_TRAP,
             ha="center", va="center", rotation=45)

    # Uncovered third pick c3 in upper crescent (y >= sqrt(d^2 - R^2) = 0.733 -> pick y = 0.84)
    c3 = np.array([0.0, 0.84])
    ax2.scatter([c3[0]], [c3[1]], s=22, marker="s", color=BLK, zorder=8)
    ax2.text(0.14, c3[1] - 0.03, "$c_3$", fontsize=6.9, color=BLK, ha="left", va="center")

    # Right bracket showing ||c3 - b|| = R + y >= R + sqrt(d^2 - R^2) > d
    x_br = 1.48
    ax2.plot([c3[0] + 0.36, x_br + 0.05], [c3[1], c3[1]], color=GRAY, lw=0.5, ls=":")
    ax2.plot([0.12, x_br + 0.05], [-R, -R], color=GRAY, lw=0.5, ls=":")
    ax2.annotate("", xy=(x_br, c3[1]), xytext=(x_br, -R),
                 arrowprops=dict(arrowstyle="<->", color=BLK, lw=0.75))
    ax2.text(x_br + 0.12, 0.5 * (c3[1] - R), "$\\|c_3 - b\\| > d$", fontsize=6.6,
             color=BLK, ha="left", va="center")

    ax2.set_xlim(-1.45, 2.55)
    ax2.set_ylim(-1.26, 1.32)
    ax2.set_aspect("equal", adjustable="box")
    ax2.axis("off")
    ax2.set_title("(b) Theorem 3 (Gonzalez $\\geq 4$ centers, $R < d < \\sqrt{2}R$)", fontsize=7.8, pad=8)

    # Classic thin framed bottom legend matching consensus figures
    handles = [
        Line2D([0], [0], marker="*", color="w", markerfacecolor=C_W, markersize=6.8, label="AM hit $c \\in G \\cap Q$"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_TRAP, markersize=4.8, label="rim picks $c_1, c_2$"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="w", markeredgecolor=C_TRAP,
               markeredgewidth=1.0, markersize=4.8, label="uncovered poles $a, b$"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=BLK, markersize=4.4, label="3rd pick $c_3$"),
    ]
    leg = fig.legend(
        handles=handles, loc="lower center", bbox_to_anchor=(0.50, 0.01),
        ncol=4, fontsize=6.4, frameon=True, handletextpad=0.35, columnspacing=1.0, borderpad=0.32,
    )
    leg.get_frame().set_linewidth(0.55)

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"theorem23_proof.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Wrote results/plots/theorem23_proof.{png,pdf}")


if __name__ == "__main__":
    main()
