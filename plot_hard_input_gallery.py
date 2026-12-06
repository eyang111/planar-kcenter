"""Figure: 1x4 geometric gallery of Theorem 2 and our three hard-input constructions.
  (a) Thm. 2 (AM cover): exact G = d - R geometry
  (b) rho-slack planted disk + clutter (alpha = 0.5)
  (c) Double-star barrier (OPT = 2 vs. uncovered-only >= 5)
  (d) Planar peanut-tripod (OPT = 2 vs. strict 2-for-1 local optimum = 3)
Writes results/plots/hard_input_gallery.{png,pdf}.
"""
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Circle
import numpy as np
from plot_labels import color as pl_color

C_W = pl_color("CLUSTERFUCKS-W")
C_CEN = pl_color("centroid")
C_TRAP = pl_color("Hopper+LS")
C_CLUT = pl_color("CLUSTERFUCKS-W11")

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
    "axes.titlesize": 7.5,
    "axes.titleweight": "normal",
    "text.color": BLK,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def main():
    fig, axes = plt.subplots(
        1, 4, figsize=(7.0, 2.02), dpi=240,
        gridspec_kw={"width_ratios": [1.05, 1.15, 1.02, 1.00], "wspace": 0.14},
    )
    fig.subplots_adjust(left=0.01, right=0.99, top=0.84, bottom=0.05)

    # (a) Theorem 2: AM single-center cover (exact d = 1.24, R = 1.0 -> G = 0.24)
    ax = axes[0]
    R, d_val = 1.0, 1.24
    g_rad = d_val - R
    ax.add_patch(Circle((0, 0), R, facecolor="white", edgecolor=BLK, lw=0.85, zorder=1))
    h = 0.20
    ys = np.linspace(-math.sqrt(R**2 - (-R + h)**2), math.sqrt(R**2 - (-R + h)**2), 80)
    xs = -np.sqrt(R**2 - ys**2)
    ax.fill(
        np.concatenate([xs, np.full_like(ys, -R + h)[::-1]]),
        np.concatenate([ys, ys[::-1]]),
        facecolor=FAINT, edgecolor=GRAY, lw=0.65, zorder=2,
    )

    p = np.array([-0.90, 0.0])
    q = np.array([p[0] + d_val, 0.0])
    q_rad = 0.22
    c_hit = np.array([0.16, 0.0])

    ax.add_patch(Circle((0, 0), g_rad, facecolor=to_rgba(C_W, 0.14), edgecolor=C_W, lw=0.85, ls="--", zorder=3))
    ax.add_patch(Circle(q, q_rad, facecolor=to_rgba(C_CEN, 0.10), edgecolor=C_CEN, lw=0.85, zorder=4))

    ax.scatter([p[0]], [p[1]], s=18, color=BLK, zorder=7)
    ax.annotate("", xy=(q[0] - 0.04, 0.0), xytext=(p[0] + 0.04, 0.0),
                arrowprops=dict(arrowstyle="->", color=BLK, lw=0.75))
    ax.text(-0.52, 0.11, "$+d$", fontsize=6.7, color=BLK, ha="center", va="bottom")

    ax.scatter([q[0]], [q[1]], s=16, marker="+", color=C_CEN, lw=1.0, zorder=7)
    ax.scatter([c_hit[0]], [c_hit[1]], s=34, marker="*", color=C_W, zorder=8)

    ax.text(-0.92, -0.22, "$p$", fontsize=7.0, color=BLK, ha="center", va="top")
    ax.text(-1.10, 0.42, "$S$", fontsize=7.0, color=GRAY, ha="right", va="center")
    ax.text(-0.02, 0.34, "$G$", fontsize=7.2, color=C_W, ha="center", va="bottom")
    ax.text(0.0, -0.34, "$d{-}R$", fontsize=6.2, color=C_W, ha="center", va="top")
    ax.text(0.48, 0.30, "$Q$", fontsize=7.2, color=C_CEN, ha="left", va="bottom")
    ax.text(0.42, -0.30, "$q$", fontsize=6.9, color=C_CEN, ha="center", va="top")
    ax.text(0.20, 0.23, "$c$", fontsize=6.6, color=C_W, ha="center", va="bottom")

    ax.set_xlim(-1.32, 1.18)
    ax.set_ylim(-1.18, 1.18)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(a) Thm. 2 (AM cover)", fontsize=7.5, pad=4)

    # (b) rho-slack planted disk + clutter
    ax = axes[1]
    rng = np.random.default_rng(19)
    rho, alpha, gamma = 0.20, 0.50, 0.75
    Rb = 1.0 - rho
    c1, c2 = np.array([0.0, 0.0]), np.array([2.10, 0.14])
    for idx, (c, phi) in enumerate([(c1, math.radians(32)), (c2, math.radians(205))]):
        a_s = rng.uniform(0, 2 * math.pi, 90)
        r_s = Rb * np.sqrt(rng.random(90))
        pts_s = c + np.column_stack([r_s * np.cos(a_s), r_s * np.sin(a_s)])
        b_anc = c + gamma * Rb * np.array([math.cos(phi), math.sin(phi)])
        a_c = rng.uniform(0, 2 * math.pi, 70)
        r_c = (0.12 * Rb) * np.sqrt(rng.random(70))
        pts_c = b_anc + np.column_stack([r_c * np.cos(a_c), r_c * np.sin(a_c)])
        ax.scatter(pts_s[:, 0], pts_s[:, 1], s=3.0, color="#aaaaaa", alpha=0.55, zorder=2)
        ax.scatter(pts_c[:, 0], pts_c[:, 1], s=3.6, color=C_CLUT, alpha=0.72, zorder=3)
        ax.add_patch(Circle(c, Rb, fill=False, ec=GRAY, lw=0.75, ls=":", zorder=2))
        ax.add_patch(Circle(c, rho, fc=to_rgba(C_W, 0.18), ec=C_W, lw=0.95, zorder=4))
        w = pts_s[np.argmin(np.linalg.norm(pts_s - c, axis=1))]
        ax.scatter([w[0]], [w[1]], s=28, color=C_W, marker="*", zorder=6)
        if idx == 0:
            w1 = w
            mu = c + alpha * gamma * Rb * np.array([math.cos(phi), math.sin(phi)])
            ax.scatter([mu[0]], [mu[1]], s=20, color=C_CEN, marker="s", zorder=7)
            ax.text(mu[0] - 0.10, mu[1] + 0.16, "$\\mu$", fontsize=7.0, color=C_CEN, ha="right", va="bottom")
            ax.text(-0.08, -0.42, "$\\rho d$", fontsize=6.4, color=C_W, ha="center", va="top")
        else:
            w2 = w
    ax.annotate("", xy=w2, xytext=w1, arrowprops=dict(arrowstyle="<->", color=BLK, lw=0.7, ls="--"))
    ax.text(1.06, -0.44, "$> 2d$", ha="center", va="top", fontsize=6.6, color=BLK)
    ax.text(0.75, 0.88, "clutter", ha="center", va="bottom", fontsize=6.3, color=C_CLUT)
    ax.set_xlim(-0.98, 3.05)
    ax.set_ylim(-1.60, 1.75)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(b) $\\rho$-slack disk ($\\alpha = 0.5$)", fontsize=7.5, pad=4)

    # (c) Double-star barrier (OPT = 2 vs. uncovered-only >= 5)
    ax = axes[2]
    h1, h2 = np.array([-0.45, 0.0]), np.array([0.45, 0.0])
    l_pts = [h1 + 0.98 * np.array([math.cos(a), math.sin(a)]) for a in np.deg2rad([148, 212, 84, 276])]
    r_pts = [h2 + 0.98 * np.array([math.cos(a), math.sin(a)]) for a in np.deg2rad([32, -32, 96, -96])]

    ax.add_patch(Circle(h1, 1.0, facecolor=to_rgba(C_W, 0.10), edgecolor=C_W, lw=0.9, zorder=1))
    ax.add_patch(Circle(h2, 1.0, facecolor="none", edgecolor=GRAY, lw=0.75, ls="--", zorder=1))
    for pt in l_pts:
        ax.scatter([pt[0]], [pt[1]], s=13, color=BLK, zorder=4)
    for pt in r_pts:
        ax.add_patch(Circle(pt, 0.10, facecolor="white", edgecolor=C_TRAP, lw=1.05, zorder=5))

    ax.add_patch(Circle(h1, 0.13, facecolor="white", edgecolor=C_W, lw=0.9, zorder=5))
    ax.scatter([h1[0]], [h1[1]], s=34, marker="*", color=C_W, zorder=6)
    ax.scatter([h2[0]], [h2[1]], s=18, marker="x", color=C_TRAP, lw=1.25, zorder=6)

    ax.text(h1[0] - 0.22, 0.18, "$h_1$", fontsize=7.0, color=C_W, ha="right", va="bottom")
    ax.text(h2[0] + 0.16, 0.18, "$h_2$", fontsize=7.0, color=C_TRAP, ha="left", va="bottom")
    ax.annotate("", xy=(h2[0] - 0.08, 0.0), xytext=(h1[0] + 0.14, 0.0),
                arrowprops=dict(arrowstyle="<->", color=BLK, lw=0.65))
    ax.text(0.02, -0.15, "$0.90d$", fontsize=6.4, ha="center", va="top", color=BLK)

    y_bot = -1.22
    ax.plot([l_pts[1][0], l_pts[1][0]], [l_pts[1][1] - 0.06, y_bot], color=GRAY, lw=0.45, ls=":")
    ax.plot([r_pts[1][0], r_pts[1][0]], [r_pts[1][1] - 0.11, y_bot], color=GRAY, lw=0.45, ls=":")
    ax.annotate("", xy=(r_pts[1][0], y_bot), xytext=(l_pts[1][0], y_bot),
                arrowprops=dict(arrowstyle="<->", color=BLK, lw=0.65))
    ax.text(0.0, y_bot - 0.20, "$> 2d$", fontsize=6.6, color=BLK, ha="center")

    ax.set_xlim(-1.62, 1.66)
    ax.set_ylim(-1.62, 1.48)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(c) Double-star (uncov. $\\geq 5$)", fontsize=7.5, pad=4)

    # (d) Planar peanut-tripod (OPT = 2 vs. strict 2-for-1 trap = 3)
    ax = axes[3]
    c1, c2 = np.array([0.0, 0.90]), np.array([0.0, -0.90])
    s1, s2, s3 = np.array([-0.40, 0.0]), np.array([0.50, 1.20]), np.array([0.50, -1.20])
    p_pt, b_pt = np.array([-0.95, 0.70]), np.array([-0.95, -0.70])
    t1_pt, d1_pt = np.array([0.10, 1.85]), np.array([0.10, -1.85])
    t2_pt, d2_pt = np.array([0.95, 0.70]), np.array([0.95, -0.70])

    for c in (c1, c2):
        ax.add_patch(Circle(c, 1.0, facecolor=to_rgba(C_W, 0.08), edgecolor=C_W, lw=0.8, zorder=1))
    ax.add_patch(Circle(s1, 1.0, facecolor=to_rgba(C_TRAP, 0.08), edgecolor=C_TRAP, lw=0.85, ls="--", zorder=2))

    for pt, sz in [(p_pt, 30), (b_pt, 30), (t1_pt, 14), (d1_pt, 14), (t2_pt, 14), (d2_pt, 14)]:
        ax.scatter([pt[0]], [pt[1]], s=sz, color=DARK, edgecolor="white", lw=0.4, zorder=5)

    ax.scatter([c1[0], c2[0]], [c1[1], c2[1]], s=34, marker="*", color=C_W, zorder=7)
    ax.text(c1[0] - 0.04, c1[1] + 0.24, "$c_1^*$", fontsize=6.7, color=C_W, ha="center", va="bottom")
    ax.text(c2[0] - 0.04, c2[1] - 0.26, "$c_2^*$", fontsize=6.7, color=C_W, ha="center", va="top")

    for s, lbl, dx, dy, ha, va in [
        (s1, "$s_1$", 0.0, -0.22, "center", "top"),
        (s2, "$s_2$", 0.0, -0.20, "center", "top"),
        (s3, "$s_3$", 0.0, 0.20, "center", "bottom"),
    ]:
        ax.scatter([s[0]], [s[1]], s=20, marker="s", color=C_TRAP, edgecolor="white", lw=0.4, zorder=7)
        ax.text(s[0] + dx, s[1] + dy, lbl, fontsize=6.7, color=C_TRAP, ha=ha, va=va)

    ax.text(p_pt[0] - 0.20, p_pt[1] + 0.08, "$p$", fontsize=6.8, color=BLK, ha="right", va="center")
    ax.text(b_pt[0] - 0.20, b_pt[1] - 0.08, "$b$", fontsize=6.8, color=BLK, ha="right", va="center")
    ax.text(t1_pt[0] + 0.20, t1_pt[1] + 0.04, "$t_1$", fontsize=6.8, color=BLK, ha="left", va="center")
    ax.text(d1_pt[0] + 0.20, d1_pt[1] - 0.04, "$d_1$", fontsize=6.8, color=BLK, ha="left", va="center")

    ax.annotate("", xy=t1_pt - np.array([0.06, 0.14]), xytext=b_pt + np.array([0.05, 0.14]),
                arrowprops=dict(arrowstyle="<->", color=C_TRAP, lw=0.75), zorder=6)
    ax.text(-0.78, 0.16, "$2.76d$", fontsize=5.9, color=C_TRAP, ha="center", va="center", rotation=67)

    x_br = 1.46
    ax.plot([0.52, x_br + 0.04], [1.85, 1.85], color=GRAY, lw=0.45, ls=":")
    ax.plot([0.52, x_br + 0.04], [-1.85, -1.85], color=GRAY, lw=0.45, ls=":")
    ax.annotate("", xy=(x_br, 1.85), xytext=(x_br, -1.85),
                arrowprops=dict(arrowstyle="<->", color=C_TRAP, lw=0.7))
    ax.text(x_br + 0.24, 0.0, "$3.70d$", fontsize=6.4, color=C_TRAP, ha="center", va="center", rotation=90)

    ax.set_xlim(-1.62, 1.98)
    ax.set_ylim(-2.18, 2.18)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(d) Peanut-tripod (trap $= 3$)", fontsize=7.5, pad=4)

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"hard_input_gallery.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Wrote results/plots/hard_input_gallery.{png,pdf}")


if __name__ == "__main__":
    main()
