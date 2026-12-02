"""Figure 1: Slim 1x4 geometric gallery of our four certified hard-input constructions.
  A. Exponential Disks (OPT = m, Hopper >= 4m - 3)
  B. Rho-Slack Planted Disk + Clutter (guaranteed core B(c, rho*d) & >2d witness pair)
  C. Double-Star Barrier (OPT = 2 vs. independent domination i(G) = 5)
  D. 2D Peanut-Tripod (OPT = 2 vs. strict 2-for-1 local optimum = 3, private witnesses > 2d)
Writes results/plots/hard_input_gallery.{png,pdf}.
"""
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from plot_labels import algorithm_legend, color, scatter_algorithm

C_OPT = color("CLUSTERFUCKS-W")
C_CENTROID = color("centroid")
C_CLUTTER = color("CLUSTERFUCKS-W11")
C_TRAP = color("Hopper+LS")

plt.rcParams.update({
    "font.size": 8.0,
    "axes.titlesize": 8.8,
    "axes.labelsize": 7.6,
    "xtick.labelsize": 7.0,
    "ytick.labelsize": 7.0,
    "legend.fontsize": 6.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.spines.left": False,
    "axes.spines.bottom": False,
})


def _clean_frame(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_aspect("equal", adjustable="box")


def draw_panel_a_expdisks(ax):
    rng = np.random.default_rng(7)
    R = 1.0 / 1.2
    xs = [0.0, 5.0 * R, 15.0 * R]
    for idx, x0 in enumerate(xs):
        ang = rng.uniform(0, 2 * math.pi, 130)
        rad = R * np.sqrt(rng.random(130))
        ax.scatter(x0 + rad * np.cos(ang), rad * np.sin(ang), s=4.5, color="#94a3b8", alpha=0.55, zorder=2)
        ax.add_patch(Circle((x0, 0.0), 1.0, fill=False, ec=C_OPT, lw=1.4, ls="-", zorder=3))
        ax.scatter([x0], [0.0], s=38, color=C_OPT, marker="*", zorder=5,
                   label="OPT = 1/disk" if idx == 0 else None)
    all_hx, all_hy = [], []
    for idx, x0 in enumerate(xs):
        hits = [(x0 - R, 0.0), (x0 + R, 0.0), (x0, R), (x0, -R)] if idx < 2 else [(x0, 0.0)]
        for xh, yh in hits:
            all_hx.append(xh)
            all_hy.append(yh)
    scatter_algorithm(ax, all_hx, all_hy, "hopper", size=9.5, zorder=6, label="Farthest-first hits")
    ax.annotate("", xy=(xs[1] - R, 1.35), xytext=(xs[0] + R, 1.35),
                arrowprops=dict(arrowstyle="<->", color="#334155", lw=0.95))
    ax.text(0.5 * (xs[0] + xs[1]), 1.52, "5R", ha="center", va="bottom", fontsize=7.5, color="#334155")
    ax.annotate("", xy=(xs[2] - R, 1.35), xytext=(xs[1] + R, 1.35),
                arrowprops=dict(arrowstyle="<->", color="#334155", lw=0.95))
    ax.text(0.5 * (xs[1] + xs[2]), 1.52, "10R (exp. gap)", ha="center", va="bottom", fontsize=7.5, color="#334155")
    _clean_frame(ax)
    ax.set_xlim(-1.4, 13.9)
    ax.set_ylim(-4.6, 4.6)
    ax.set_title("A. Exponential Disks\n(OPT = m, Hopper >= 4m - 3)", fontweight="bold")
    algorithm_legend(ax, sort=False, loc="lower center", ncol=2, frameon=True, framealpha=0.94,
                     handletextpad=0.35, columnspacing=0.8)


def draw_panel_b_rho_planted(ax):
    rng = np.random.default_rng(19)
    rho, alpha, gamma = 0.20, 0.50, 0.75
    R = 1.0 - rho
    c1 = np.array([0.0, 0.0])
    c2 = np.array([2.12, 0.18])
    for idx, (c, phi) in enumerate([(c1, math.radians(32)), (c2, math.radians(205))]):
        a_s = rng.uniform(0, 2 * math.pi, 140)
        r_s = R * np.sqrt(rng.random(140))
        pts_s = c + np.column_stack([r_s * np.cos(a_s), r_s * np.sin(a_s)])
        b_anc = c + gamma * R * np.array([math.cos(phi), math.sin(phi)])
        a_c = rng.uniform(0, 2 * math.pi, 120)
        r_c = (0.12 * R) * np.sqrt(rng.random(120))
        pts_c = b_anc + np.column_stack([r_c * np.cos(a_c), r_c * np.sin(a_c)])
        ax.scatter(pts_s[:, 0], pts_s[:, 1], s=4.5, color="#94a3b8", alpha=0.50, zorder=2)
        ax.scatter(pts_c[:, 0], pts_c[:, 1], s=5.5, color=C_CLUTTER, alpha=0.72, zorder=3,
                   label="Clutter (alpha=0.5)" if idx == 0 else None)
        ax.add_patch(Circle(c, R, fill=False, ec="#64748b", lw=0.95, ls=":", zorder=2))
        ax.add_patch(Circle(c, rho, fc="#dcfce7", ec=C_OPT, lw=1.35, alpha=0.55, zorder=4,
                            label="Core B(c, rho d)" if idx == 0 else None))
        dists = np.linalg.norm(pts_s - c, axis=1)
        w = pts_s[np.argmin(dists)]
        ax.scatter([w[0]], [w[1]], s=38, color=C_OPT, marker="*", zorder=6,
                   label="Witness (pair > 2d)" if idx == 0 else None)
        if idx == 0:
            w1 = w
            mu = c + alpha * gamma * R * np.array([math.cos(phi), math.sin(phi)])
            ax.scatter([mu[0]], [mu[1]], s=28, color=C_CENTROID, marker="s", zorder=7,
                       label="Mean mu (exits core)")
        else:
            w2 = w
    ax.annotate("", xy=w2, xytext=w1, arrowprops=dict(arrowstyle="<->", color=C_OPT, lw=1.1, ls="--"))
    ax.text(1.06, -0.05, "||w1 - w2|| > 2d", ha="center", va="top", fontsize=7.2, color=C_OPT, fontweight="bold")
    _clean_frame(ax)
    ax.set_xlim(-1.02, 3.12)
    ax.set_ylim(-1.68, 1.38)
    ax.set_title("B. Rho-Slack Planted Disk\n(rho = 0.20, certified OPT = k*)", fontweight="bold")
    ax.legend(loc="lower center", ncol=2, frameon=True, framealpha=0.94,
              handletextpad=0.3, columnspacing=0.65, fontsize=6.1)


def draw_panel_c_doublestar(ax):
    rng = np.random.default_rng(11)
    h1 = np.array([0.0, 0.0])
    h2 = np.array([0.90, 0.0])
    leaves_r = [np.array([0.90 + 0.98 * math.cos(math.radians(a)), 0.98 * math.sin(math.radians(a))])
                for a in (-96, -32, 32, 96)]
    leaves_l = [np.array([-0.98 * math.cos(math.radians(a)), 0.98 * math.sin(math.radians(a))])
                for a in (-96, -32, 32, 96)]
    for idx, h in enumerate([h1, h2]):
        ax.add_patch(Circle(h, 1.0, fc="#dbeafe", ec=C_CENTROID, lw=1.25, ls="--", alpha=0.22, zorder=1))
        ax.scatter([h[0]], [h[1]], s=54, color=C_CENTROID, marker="*", zorder=6,
                   label="OPT = 2 hubs" if idx == 0 else None)
    ax.plot([h1[0], h2[0]], [h1[1], h2[1]], color=C_CENTROID, lw=1.45, zorder=4)
    ax.text(0.45, 0.12, "0.90d", ha="center", va="bottom", fontsize=7.2, color=C_CENTROID, fontweight="bold")
    for lf in leaves_l:
        pts = lf + 0.03 * rng.standard_normal((12, 2))
        ax.scatter(pts[:, 0], pts[:, 1], s=6.5, color="#64748b", zorder=3)
    for idx, lf in enumerate(leaves_r):
        pts = lf + 0.03 * rng.standard_normal((12, 2))
        ax.scatter(pts[:, 0], pts[:, 1], s=6.5, color=C_TRAP, zorder=4)
        ax.scatter([lf[0]], [lf[1]], s=38, facecolors="none", edgecolors=C_TRAP, lw=1.45, zorder=6,
                   label="MIS trap = 5" if idx == 0 else None)
    ax.scatter([h1[0]], [h1[1]], s=60, facecolors="none", edgecolors=C_TRAP, lw=1.45, zorder=7)
    _clean_frame(ax)
    ax.set_xlim(-1.35, 2.25)
    ax.set_ylim(-1.72, 1.28)
    ax.set_title("C. Double-Star Barrier\n(OPT = 2 vs. MIS i(G) = 5)", fontweight="bold")
    ax.legend(loc="lower center", ncol=2, frameon=True, framealpha=0.94,
              handletextpad=0.35, columnspacing=0.8)


def draw_panel_d_tripod(ax):
    c1 = np.array([0.0, 0.90])
    c2 = np.array([0.0, -0.90])
    s1 = np.array([-0.40, 0.0])
    s2 = np.array([0.50, 1.20])
    s3 = np.array([0.50, -1.20])
    p = np.array([-0.95, 0.70])
    b = np.array([-0.95, -0.70])
    t1 = np.array([0.10, 1.85])
    t2 = np.array([0.95, 0.70])
    d1 = np.array([0.10, -1.85])
    d2 = np.array([0.95, -0.70])

    for idx, c in enumerate([c1, c2]):
        ax.add_patch(Circle(c, 1.0, fc="#dcfce7", ec=C_OPT, lw=1.25, ls="--", alpha=0.24, zorder=1))
        ax.scatter([c[0]], [c[1]], s=54, color=C_OPT, marker="*", zorder=6,
                   label="OPT = {c1*, c2*}" if idx == 0 else None)
    for idx, s in enumerate([s1, s2, s3]):
        ax.add_patch(Circle(s, 1.0, fill=False, ec=C_TRAP, lw=1.15, ls=":", alpha=0.88, zorder=2))
        ax.scatter([s[0]], [s[1]], s=38, color=C_TRAP, marker="s", zorder=7,
                   label="2-for-1 opt {s1,s2,s3}" if idx == 0 else None)
    for pt, sz, lbl, dx, dy in [
        (p, 46, "p", -0.26, 0.04),
        (b, 46, "b", -0.26, -0.08),
        (t1, 20, "t1", 0.12, 0.06),
        (t2, 20, "t2", 0.12, 0.02),
        (d1, 20, "d1", -0.34, -0.04),
        (d2, 20, "d2", 0.12, -0.08),
    ]:
        ax.scatter([pt[0]], [pt[1]], s=sz, color="#1f2937", zorder=5)
        ax.text(pt[0] + dx, pt[1] + dy, lbl, fontsize=7.0, color="#111827", fontweight="bold")
    ax.annotate("", xy=t1, xytext=b, arrowprops=dict(arrowstyle="<->", color=C_TRAP, lw=1.0, ls="-."))
    ax.text(-0.56, 0.65, "2.76d", fontsize=6.8, color=C_TRAP, rotation=66, ha="center", fontweight="bold")
    ax.annotate("", xy=t1, xytext=d1, arrowprops=dict(arrowstyle="<->", color="#7c2d12", lw=0.95, ls="--"))
    ax.text(0.22, 0.0, "3.70d", fontsize=6.8, color="#7c2d12", ha="left", va="center", fontweight="bold")
    _clean_frame(ax)
    ax.set_xlim(-1.75, 1.95)
    ax.set_ylim(-2.95, 2.30)
    ax.set_title("D. 2D Peanut-Tripod\n(OPT = 2 vs. 2-for-1 opt = 3)", fontweight="bold")
    ax.legend(loc="lower center", ncol=1, frameon=True, framealpha=0.94, handletextpad=0.35, fontsize=6.1)


def main():
    fig, axes = plt.subplots(1, 4, figsize=(14.4, 3.45),
                             gridspec_kw={"width_ratios": [1.15, 1.05, 1.0, 0.82]},
                             layout="constrained")
    draw_panel_a_expdisks(axes[0])
    draw_panel_b_rho_planted(axes[1])
    draw_panel_c_doublestar(axes[2])
    draw_panel_d_tripod(axes[3])
    for ax in axes:
        ax.set_anchor("N")

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"hard_input_gallery.{ext}", dpi=240 if ext == "png" else None)
    plt.close(fig)
    print("Saved 1x4 results/plots/hard_input_gallery.{png,pdf}")


if __name__ == "__main__":
    main()
