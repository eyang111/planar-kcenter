"""Figure 1: Four-panel geometric gallery of certified hard-input constructions.
  A. Exponential Disks (4m-3 lower bound for Gonzalez / Hopper)
  B. Rho-Slack Planted Disk + Clutter (guaranteed core B(c, rho*d) & >2d witness packing)
  C. F5A Double-Star Separation Trap (OPT = 2 vs. independent domination i(G) = 5)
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
    "font.size": 8.6,
    "axes.titlesize": 9.6,
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def draw_panel_a_expdisks(ax):
    rng = np.random.default_rng(7)
    R = 1.0 / 1.2  # d = 1.0, R = 0.833
    xs = [0.0, 5.0 * R, 15.0 * R]
    for idx, x0 in enumerate(xs):
        ang = rng.uniform(0, 2 * math.pi, 140)
        rad = R * np.sqrt(rng.random(140))
        ax.scatter(x0 + rad * np.cos(ang), rad * np.sin(ang), s=6, color="#94a3b8", alpha=0.55, zorder=2)
        ax.add_patch(Circle((x0, 0.0), 1.0, fill=False, ec=C_OPT, lw=1.6, ls="-", zorder=3))
        ax.scatter([x0], [0.0], s=42, color=C_OPT, marker="*", zorder=5,
                   label="OPT = 1 center/disk" if idx == 0 else None)
    # Show Gonzalez / Hopper picks on the first two disks (boundary hits forcing 3-4 centers/disk)
    all_hx, all_hy = [], []
    for idx, x0 in enumerate(xs):
        hits = [(x0 - R, 0.0), (x0 + R, 0.0), (x0, R), (x0, -R)] if idx < 2 else [(x0, 0.0)]
        for xh, yh in hits:
            all_hx.append(xh)
            all_hy.append(yh)
    scatter_algorithm(ax, all_hx, all_hy, "hopper", size=10.5, zorder=6, label="Hopper boundary hits")
    ax.annotate("", xy=(xs[1] - R, 1.35), xytext=(xs[0] + R, 1.35),
                arrowprops=dict(arrowstyle="<->", color="#334155", lw=1.0))
    ax.text(0.5 * (xs[0] + xs[1]), 1.48, "5R", ha="center", va="bottom", fontsize=7.8, color="#334155")
    ax.annotate("", xy=(xs[2] - R, 1.35), xytext=(xs[1] + R, 1.35),
                arrowprops=dict(arrowstyle="<->", color="#334155", lw=1.0))
    ax.text(0.5 * (xs[1] + xs[2]), 1.48, "10R (exponential gap)", ha="center", va="bottom", fontsize=7.8, color="#334155")
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.6, 14.2)
    ax.set_ylim(-3.2, 3.2)
    ax.set_xlabel("x (units of d)")
    ax.set_ylabel("y (units of d)")
    ax.set_title("A. Exponential Disks (OPT = m, Hopper >= 4m - 3)", fontweight="bold")
    algorithm_legend(ax, sort=False, loc="lower right", frameon=True, framealpha=0.93)


def draw_panel_b_rho_planted(ax):
    rng = np.random.default_rng(19)
    rho, alpha, gamma = 0.20, 0.50, 0.75
    R = 1.0 - rho  # 0.80
    c1 = np.array([0.0, 0.0])
    c2 = np.array([2.12, 0.22])
    for idx, (c, phi) in enumerate([(c1, math.radians(32)), (c2, math.radians(205))]):
        # Signal points
        a_s = rng.uniform(0, 2 * math.pi, 160)
        r_s = R * np.sqrt(rng.random(160))
        pts_s = c + np.column_stack([r_s * np.cos(a_s), r_s * np.sin(a_s)])
        # Clutter blob at gamma * R
        b_anc = c + gamma * R * np.array([math.cos(phi), math.sin(phi)])
        a_c = rng.uniform(0, 2 * math.pi, 140)
        r_c = (0.12 * R) * np.sqrt(rng.random(140))
        pts_c = b_anc + np.column_stack([r_c * np.cos(a_c), r_c * np.sin(a_c)])
        ax.scatter(pts_s[:, 0], pts_s[:, 1], s=6, color="#94a3b8", alpha=0.50, zorder=2,
                   label="Uniform signal (R=(1-rho)d)" if idx == 0 else None)
        ax.scatter(pts_c[:, 0], pts_c[:, 1], s=7, color=C_CLUTTER, alpha=0.70, zorder=3,
                   label="Directional clutter (alpha=0.5)" if idx == 0 else None)
        ax.add_patch(Circle(c, R, fill=False, ec="#64748b", lw=1.0, ls=":", zorder=2))
        ax.add_patch(Circle(c, rho, fc="#dcfce7", ec=C_OPT, lw=1.5, alpha=0.55, zorder=4,
                            label="Guaranteed core B(c, rho*d)" if idx == 0 else None))
        # Closest random witness point inside core
        dists = np.linalg.norm(pts_s - c, axis=1)
        w = pts_s[np.argmin(dists)]
        ax.scatter([w[0]], [w[1]], s=46, color=C_OPT, marker="*", zorder=6,
                   label="Certified witness (pair > 2d)" if idx == 0 else None)
        if idx == 0:
            w1 = w
            mu = c + alpha * gamma * R * np.array([math.cos(phi), math.sin(phi)])
            ax.scatter([mu[0]], [mu[1]], s=34, color=C_CENTROID, marker="s", zorder=7,
                       label="Disk mean mu (exits core)")
        else:
            w2 = w
    ax.annotate("", xy=w2, xytext=w1, arrowprops=dict(arrowstyle="<->", color=C_OPT, lw=1.2, ls="--"))
    ax.text(1.06, -0.05, "||w1 - w2|| > 2d", ha="center", va="top", fontsize=7.6, color=C_OPT, fontweight="bold")
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.05, 3.18)
    ax.set_ylim(-1.22, 1.32)
    ax.set_xlabel("x (units of d)")
    ax.set_ylabel("y (units of d)")
    ax.set_title("B. Rho-Slack Planted Disk (rho = 0.20, OPT = k*)", fontweight="bold")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=6.6)


def draw_panel_c_doublestar(ax):
    rng = np.random.default_rng(11)
    h1 = np.array([0.0, 0.0])
    h2 = np.array([0.90, 0.0])
    leaves_r = [np.array([0.90 + 0.98 * math.cos(math.radians(a)), 0.98 * math.sin(math.radians(a))])
                for a in (-96, -32, 32, 96)]
    leaves_l = [np.array([-0.98 * math.cos(math.radians(a)), 0.98 * math.sin(math.radians(a))])
                for a in (-96, -32, 32, 96)]

    # Draw optimal 2-disk cover (h1, h2)
    for idx, h in enumerate([h1, h2]):
        ax.add_patch(Circle(h, 1.0, fc="#dbeafe", ec=C_CENTROID, lw=1.4, ls="--", alpha=0.22, zorder=1))
        ax.scatter([h[0]], [h[1]], s=65, color=C_CENTROID, marker="*", zorder=6,
                   label="OPT = 2 adjacent hubs" if idx == 0 else None)
    ax.plot([h1[0], h2[0]], [h1[1], h2[1]], color=C_CENTROID, lw=1.6, zorder=4)
    ax.text(0.45, 0.12, "0.90d", ha="center", va="bottom", fontsize=7.5, color=C_CENTROID, fontweight="bold")

    # Draw leaves and highlight 1+4 = 5 MIS trap (picking h1 blocks h2, forcing all 4 right leaves!)
    for idx, lf in enumerate(leaves_l):
        pts = lf + 0.03 * rng.standard_normal((12, 2))
        ax.scatter(pts[:, 0], pts[:, 1], s=8, color="#64748b", zorder=3)
    for idx, lf in enumerate(leaves_r):
        pts = lf + 0.03 * rng.standard_normal((12, 2))
        ax.scatter(pts[:, 0], pts[:, 1], s=8, color=C_TRAP, zorder=4)
        ax.scatter([lf[0]], [lf[1]], s=46, facecolors="none", edgecolors=C_TRAP, lw=1.6, zorder=6,
                   label="MIS trap: h1 + 4 right leaves = 5" if idx == 0 else None)
    ax.scatter([h1[0]], [h1[1]], s=72, facecolors="none", edgecolors=C_TRAP, lw=1.6, zorder=7)
    ax.text(0.45, -1.32, "Any independent dominating set needs >= 5 centers\n(i(G) / OPT = 2.5x; 2-for-1 LS & greedySC recover 2)",
            ha="center", va="top", fontsize=7.2, color="#7f1d1d",
            bbox=dict(boxstyle="round,pad=0.22", fc="#fef2f2", ec="#fca5a5"))
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.45, 2.35)
    ax.set_ylim(-1.75, 1.28)
    ax.set_xlabel("x (units of d)")
    ax.set_ylabel("y (units of d)")
    ax.set_title("C. F5A Double-Star Barrier (OPT = 2, i(G) = 5)", fontweight="bold")
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=6.8)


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

    # Optimal pair disks (green dashed)
    for idx, c in enumerate([c1, c2]):
        ax.add_patch(Circle(c, 1.0, fc="#dcfce7", ec=C_OPT, lw=1.4, ls="--", alpha=0.24, zorder=1))
        ax.scatter([c[0]], [c[1]], s=65, color=C_OPT, marker="*", zorder=6,
                   label="OPT = {c1*, c2*} (size 2)" if idx == 0 else None)

    # Trapped triple disks (red-coral dotted)
    for idx, s in enumerate([s1, s2, s3]):
        ax.add_patch(Circle(s, 1.0, fill=False, ec=C_TRAP, lw=1.2, ls=":", alpha=0.85, zorder=2))
        ax.scatter([s[0]], [s[1]], s=46, color=C_TRAP, marker="s", zorder=7,
                   label="Strict 2-for-1 local opt {s1,s2,s3}" if idx == 0 else None)

    # Demand blobs
    for pt, sz, lbl, dx, dy in [
        (p, 58, "p (30)", -0.60, 0.04),
        (b, 58, "b (30)", -0.60, -0.10),
        (t1, 24, "t1", 0.09, 0.08),
        (t2, 24, "t2", 0.09, 0.04),
        (d1, 24, "d1", -0.34, -0.04),
        (d2, 24, "d2", 0.09, -0.08),
    ]:
        ax.scatter([pt[0]], [pt[1]], s=sz, color="#1f2937", zorder=5)
        ax.text(pt[0] + dx, pt[1] + dy, lbl, fontsize=7.2, color="#111827", fontweight="bold")

    # Private-witness separation arrows (> 2d proves NO single disk can merge any pair!)
    ax.annotate("", xy=t1, xytext=b, arrowprops=dict(arrowstyle="<->", color="#b91c1c", lw=1.1, ls="-."))
    ax.text(-0.56, 0.62, "2.76d > 2d", fontsize=7.0, color="#b91c1c", rotation=66, ha="center", fontweight="bold")
    ax.annotate("", xy=t1, xytext=d1, arrowprops=dict(arrowstyle="<->", color="#7c2d12", lw=1.0, ls="--"))
    ax.text(0.24, 0.0, "3.70d\n> 2d", fontsize=7.0, color="#7c2d12", ha="left", va="center", fontweight="bold")

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.85, 2.15)
    ax.set_ylim(-2.55, 2.35)
    ax.set_xlabel("x (units of d)")
    ax.set_ylabel("y (units of d)")
    ax.set_title("D. 2D Peanut-Tripod (W+LS, centroid+LS stuck at 1.50x)", fontweight="bold")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=6.6)


def main():
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), layout="constrained")
    draw_panel_a_expdisks(axes[0, 0])
    draw_panel_b_rho_planted(axes[0, 1])
    draw_panel_c_doublestar(axes[1, 0])
    draw_panel_d_tripod(axes[1, 1])

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"hard_input_gallery.{ext}", dpi=240 if ext == "png" else None)
    plt.close(fig)
    print("Saved results/plots/hard_input_gallery.{png,pdf}")


if __name__ == "__main__":
    main()
