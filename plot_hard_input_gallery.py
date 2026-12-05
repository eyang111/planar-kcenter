"""Figure 1: 2x2 geometric gallery of our four certified hard-input constructions.
  A. Exponential Disks (OPT = m, Hopper >= 4m - 3 w.h.p.)
  B. Rho-Slack Planted Disk + Clutter (guaranteed core B(c, rho*d) & >2d witness pair)
  C. Double-Star Barrier (OPT = 2 vs. independent cover >= 5)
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
    "font.size": 9.4,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.9,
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
    R = 1.0 / 1.2  # d = 1.2 R, so R < d < sqrt(2)*R
    xs = [0.0, 5.0 * R, 15.0 * R]
    for idx, x0 in enumerate(xs):
        ang = rng.uniform(0, 2 * math.pi, 130)
        rad = R * np.sqrt(rng.random(130))
        ax.scatter(x0 + rad * np.cos(ang), rad * np.sin(ang), s=4.5, color="#94a3b8", alpha=0.55, zorder=2)
        # Disk of radius R (actual support of sampled points)
        ax.add_patch(Circle((x0, 0.0), R, fill=False, ec="#475569", lw=1.0, ls="-", zorder=3,
                            label="Disk (radius $R$)" if idx == 0 else None))
        # Schematic OPT d-cover disk (radius d = 1.0)
        ax.add_patch(Circle((x0, 0.0), 1.0, fill=False, ec=C_OPT, lw=1.2, ls="--", alpha=0.85, zorder=3))
        ax.scatter([x0], [0.0], s=42, color=C_OPT, marker="*", zorder=5,
                   label="Schematic OPT ($d$-disk)" if idx == 0 else None)
    all_hx, all_hy = [], []
    for idx, x0 in enumerate(xs):
        # First two disks: 4 schematic rim hits; initial disk: 1 hit inside the 0.2R good core (0.172R < 0.2R)
        # so at d = 1.2R the opposite rim is 1.172R < d away while keeping the OPT star at (x0, 0) visible
        hits = [(x0 - R, 0.0), (x0 + R, 0.0), (x0, R), (x0, -R)] if idx < 2 else [(x0 + 0.14 * R, 0.10 * R)]
        for xh, yh in hits:
            all_hx.append(xh)
            all_hy.append(yh)
    scatter_algorithm(ax, all_hx, all_hy, "hopper", size=9.5, zorder=6, label="Schematic FF hits")
    ax.annotate("", xy=(xs[1], 1.25), xytext=(xs[0], 1.25),
                arrowprops=dict(arrowstyle="<->", color="#334155", lw=1.0))
    ax.text(0.5 * (xs[0] + xs[1]), 1.42, "$5R$ (center-to-center)", ha="center", va="bottom",
            fontsize=7.6, color="#334155")
    ax.annotate("", xy=(xs[2], 1.25), xytext=(xs[1], 1.25),
                arrowprops=dict(arrowstyle="<->", color="#334155", lw=1.0))
    ax.text(0.5 * (xs[1] + xs[2]), 1.42, "$10R$ (exp. gap)", ha="center", va="bottom",
            fontsize=7.6, color="#334155")
    _clean_frame(ax)
    ax.set_xlim(-1.4, 13.9)
    ax.set_ylim(-3.4, 2.75)
    ax.set_title(r"A. Exponential Disks ($R < d < \sqrt{2}R$)" + "\n" +
                 r"($\mathrm{OPT}=m$, Hopper $\geq 4m-3$ w.h.p.)", fontweight="bold", pad=5)
    algorithm_legend(ax, sort=False, loc="lower center", ncol=2, frameon=True, framealpha=0.95,
                     handletextpad=0.35, columnspacing=0.65, fontsize=7.6)


def draw_panel_b_rho_planted(ax):
    rng = np.random.default_rng(19)
    rho, alpha, gamma = 0.20, 0.50, 0.75
    R = 1.0 - rho
    c1 = np.array([0.0, 0.0])
    c2 = np.array([2.12, 0.18])
    for idx, (c, phi) in enumerate([(c1, math.radians(32)), (c2, math.radians(205))]):
        a_s = rng.uniform(0, 2 * math.pi, 130)
        r_s = R * np.sqrt(rng.random(130))
        pts_s = c + np.column_stack([r_s * np.cos(a_s), r_s * np.sin(a_s)])
        b_anc = c + gamma * R * np.array([math.cos(phi), math.sin(phi)])
        a_c = rng.uniform(0, 2 * math.pi, 130)
        r_c = (0.12 * R) * np.sqrt(rng.random(130))
        pts_c = b_anc + np.column_stack([r_c * np.cos(a_c), r_c * np.sin(a_c)])
        ax.scatter(pts_s[:, 0], pts_s[:, 1], s=4.5, color="#94a3b8", alpha=0.50, zorder=2)
        ax.scatter(pts_c[:, 0], pts_c[:, 1], s=5.5, color=C_CLUTTER, alpha=0.72, zorder=3,
                   label=r"Clutter ($\alpha=0.5$)" if idx == 0 else None)
        ax.add_patch(Circle(c, R, fill=False, ec="#64748b", lw=1.0, ls=":", zorder=2))
        ax.add_patch(Circle(c, rho, fc="#dcfce7", ec=C_OPT, lw=1.35, alpha=0.55, zorder=4,
                            label=r"Core $B(c,\rho d)$" if idx == 0 else None))
        dists = np.linalg.norm(pts_s - c, axis=1)
        w = pts_s[np.argmin(dists)]
        ax.scatter([w[0]], [w[1]], s=46, color=C_OPT, marker="*", zorder=6,
                   label=r"Witness ($>2d$)" if idx == 0 else None)
        if idx == 0:
            w1 = w
            mu = c + alpha * gamma * R * np.array([math.cos(phi), math.sin(phi)])
            ax.scatter([mu[0]], [mu[1]], s=30, color=C_CENTROID, marker="s", zorder=7,
                       label=r"Mean $\mu$ (exits core)")
        else:
            w2 = w
    ax.annotate("", xy=w2, xytext=w1, arrowprops=dict(arrowstyle="<->", color=C_OPT, lw=1.15, ls="--"))
    ax.text(1.06, -0.34, r"$\|w_1 - w_2\| > 2d$", ha="center", va="top", fontsize=7.9,
            color=C_OPT, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))
    _clean_frame(ax)
    ax.set_xlim(-1.02, 3.12)
    ax.set_ylim(-1.62, 1.25)
    ax.set_title(r"B. $\rho$-Slack Planted Disk" + "\n" +
                 r"($\rho = 0.20$, certified $\mathrm{OPT} = k^*$)", fontweight="bold", pad=5)
    ax.legend(loc="lower center", ncol=2, frameon=True, framealpha=0.95,
              handletextpad=0.25, columnspacing=0.65, labelspacing=0.24, fontsize=7.2)


def draw_panel_c_doublestar(ax):
    rng = np.random.default_rng(11)
    h1 = np.array([0.0, 0.0])
    h2 = np.array([0.90, 0.0])
    leaves_r = [np.array([0.90 + 0.98 * math.cos(math.radians(a)), 0.98 * math.sin(math.radians(a))])
                for a in (-96, -32, 32, 96)]
    leaves_l = [np.array([-0.98 * math.cos(math.radians(a)), 0.98 * math.sin(math.radians(a))])
                for a in (-96, -32, 32, 96)]

    # Hub d-disks: shade h1's active disk strongly to show it covers h2; keep h2's missed OPT disk subtle
    ax.add_patch(Circle(h1, 1.0, fc="#dbeafe", ec=C_CENTROID, lw=1.35, ls="-", alpha=0.34, zorder=1))
    ax.add_patch(Circle(h1, 1.0, fill=False, ec=C_CENTROID, lw=1.25, ls="-", alpha=0.82, zorder=2))
    ax.add_patch(Circle(h2, 1.0, fill=False, ec=C_CENTROID, lw=1.0, ls="--", alpha=0.48, zorder=1))

    # Spoke lines make the double-star topology immediate
    for lf in leaves_l:
        ax.plot([h1[0], lf[0]], [h1[1], lf[1]], color="#64748b", lw=0.85, alpha=0.45, zorder=2)
    for lf in leaves_r:
        ax.plot([h2[0], lf[0]], [h2[1], lf[1]], color=C_TRAP, lw=0.85, ls=":", alpha=0.52, zorder=2)

    # Optimal hubs h1 (picked) and h2 (covered & blocked by h1)
    ax.scatter([h1[0], h2[0]], [h1[1], h2[1]], s=62, color=C_CENTROID, marker="*", zorder=6,
               label=r"$\mathrm{OPT} = 2$ hubs ($h_1, h_2$)")
    # Red cross over h2 to show it is blocked once h1 is picked
    ax.scatter([h2[0]], [h2[1]], s=84, color=C_TRAP, marker="x", lw=1.7, zorder=8)

    # Distance arrow between hubs showing 0.90d < d
    ax.annotate("", xy=(h2[0] - 0.10, 0.0), xytext=(h1[0] + 0.12, 0.0),
                arrowprops=dict(arrowstyle="<->", color=C_CENTROID, lw=1.25), zorder=5)
    ax.text(0.45, 0.14, r"$0.90d < d$", ha="center", va="bottom", fontsize=7.7,
            color=C_CENTROID, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.82))
    ax.text(h1[0] - 0.22, 0.0, r"$h_1$", ha="right", va="center", fontsize=8.2,
            color=C_CENTROID, fontweight="bold", zorder=8)
    ax.text(h2[0] + 0.20, 0.0, "$h_2$\nblocked", ha="left", va="center", fontsize=7.3,
            color=C_TRAP, fontweight="bold", linespacing=0.95, zorder=8,
            bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.92))

    # Match actual benchmark generator: bounded jitter radius <= 0.008d so every leaf lies inside its hub's d-disk
    max_err = 0.0
    for lf, hub in [(p, h1) for p in leaves_l] + [(p, h2) for p in leaves_r]:
        ang = rng.uniform(0, 2 * math.pi, 12)
        rad = 0.008 * np.sqrt(rng.random(12))
        pts = lf + np.column_stack([rad * np.cos(ang), rad * np.sin(ang)])
        d_to_hub = np.linalg.norm(pts - hub, axis=1).max()
        max_err = max(max_err, float(d_to_hub))
        assert d_to_hub <= 1.0, f"Leaf escaped hub disk: {d_to_hub}"
        is_right = np.allclose(hub, h2)
        ax.scatter(pts[:, 0], pts[:, 1], s=8.0, color=C_TRAP if is_right else "#475569", zorder=4 if is_right else 3)

    # Uncovered-only solution: h1 + all 4 stranded right leaves = 5 centers
    for idx, lf in enumerate(leaves_r):
        ax.scatter([lf[0]], [lf[1]], s=62, facecolors="none", edgecolors=C_TRAP, lw=1.55, zorder=7,
                   label=r"Uncovered-only $= 5$ ($h_1$ + 4 leaves)" if idx == 0 else None)
    ax.scatter([h1[0]], [h1[1]], s=96, facecolors="none", edgecolors=C_TRAP, lw=1.6, zorder=7)
    _clean_frame(ax)
    ax.set_xlim(-1.24, 2.14)
    ax.set_ylim(-1.72, 1.22)
    ax.set_title(r"C. Double-Star Barrier" + "\n" +
                 r"($\mathrm{OPT} = 2$ vs. indep. cover $\geq 5$)", fontweight="bold", pad=5)
    ax.legend(loc="lower center", ncol=1, frameon=True, framealpha=0.95,
              handletextpad=0.32, labelspacing=0.24, fontsize=7.3)
    print(f"Panel C verified: max leaf-to-hub distance = {max_err:.5f}d <= 1.00000d")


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

    # Soft shaded OPT "peanut" disks
    for idx, c in enumerate([c1, c2]):
        ax.add_patch(Circle(c, 1.0, fc="#dcfce7", ec="none", alpha=0.38, zorder=1))
        ax.add_patch(Circle(c, 1.0, fill=False, ec=C_OPT, lw=1.15, ls="--", alpha=0.80, zorder=2))
        ax.scatter([c[0]], [c[1]], s=62, color=C_OPT, marker="*", zorder=7,
                   label=r"$\mathrm{OPT} = \{c_1^*, c_2^*\}$" if idx == 0 else None)

    # Decoy disks: emphasize s1 (the trap covering p, b, c1*, c2*) and keep s2, s3 light
    ax.add_patch(Circle(s1, 1.0, fc="#fee2e2", ec="none", alpha=0.18, zorder=1))
    ax.add_patch(Circle(s1, 1.0, fill=False, ec=C_TRAP, lw=1.25, ls=":", alpha=0.92, zorder=3))
    for s in (s2, s3):
        ax.add_patch(Circle(s, 1.0, fill=False, ec=C_TRAP, lw=0.95, ls=":", alpha=0.58, zorder=2))
    for idx, s in enumerate([s1, s2, s3]):
        ax.scatter([s[0]], [s[1]], s=40, color=C_TRAP, marker="s", zorder=8,
                   label=r"2-for-1 trap $\{s_1, s_2, s_3\}$" if idx == 0 else None)

    # Direct center labels (positioned in open interior space, off circle rims)
    for pt, lbl, dx, dy, ha, col in [
        (c1, r"$c_1^*$", -0.15, 0.19, "right", C_OPT),
        (c2, r"$c_2^*$", -0.15, -0.19, "right", C_OPT),
        (s1, r"$s_1$", 0.19, 0.0, "left", C_TRAP),
        (s2, r"$s_2$", 0.19, 0.06, "left", C_TRAP),
        (s3, r"$s_3$", 0.19, -0.06, "left", C_TRAP),
    ]:
        ax.text(pt[0] + dx, pt[1] + dy, lbl, fontsize=7.9, color=col,
                fontweight="bold", ha=ha, va="center", zorder=9,
                bbox=dict(boxstyle="round,pad=0.04", fc="white", ec="none", alpha=0.82))

    # Witness blobs: bold dark dots for the 4 key private witnesses, subtle slate for right mirrors t2, d2
    for pt, sz, lbl, dx, dy, ha, va, col, fsz in [
        (p, 48, "$p$", -0.15, 0.08, "right", "center", "#111827", 8.0),
        (b, 48, "$b$", -0.15, -0.08, "right", "center", "#111827", 8.0),
        (t1, 28, "$t_1$", 0.0, 0.16, "center", "bottom", "#111827", 8.0),
        (d1, 28, "$d_1$", 0.0, -0.18, "center", "top", "#111827", 8.0),
        (t2, 16, "$t_2$", 0.14, -0.02, "left", "center", "#64748b", 7.1),
        (d2, 16, "$d_2$", 0.14, 0.02, "left", "center", "#64748b", 7.1),
    ]:
        ax.scatter([pt[0]], [pt[1]], s=sz, color=col, zorder=6)
        ax.text(pt[0] + dx, pt[1] + dy, lbl, fontsize=fsz, color=col,
                fontweight="bold" if col == "#111827" else "normal",
                ha=ha, va=va, zorder=9,
                bbox=dict(boxstyle="round,pad=0.04", fc="white", ec="none", alpha=0.84))

    # Zero-crossing exterior witness-pair annotations (> 2d)
    # 1) b <-> t1 = 2.76d curving cleanly outside p and s1's left rim
    ax.annotate("", xy=(t1[0] - 0.14, t1[1] - 0.01), xytext=(b[0] - 0.14, b[1] + 0.02),
                arrowprops=dict(arrowstyle="<->", color=C_TRAP, lw=1.05, ls="-.",
                                connectionstyle="arc3,rad=-0.74"), zorder=5)
    ax.text(-1.82, 1.06, "$2.76d$", fontsize=7.5, color=C_TRAP, ha="center", va="center",
            fontweight="bold", zorder=10,
            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.92))

    # 2) t1 <-> d1 = 3.70d via clean right-side dimension bracket outside all circles
    x_br = 1.68
    ax.plot([t1[0] + 0.18, x_br], [t1[1], t1[1]], color="#7c2d12", lw=0.75, ls=":", alpha=0.65, zorder=4)
    ax.plot([d1[0] + 0.18, x_br], [d1[1], d1[1]], color="#7c2d12", lw=0.75, ls=":", alpha=0.65, zorder=4)
    ax.annotate("", xy=(x_br, t1[1]), xytext=(x_br, d1[1]),
                arrowprops=dict(arrowstyle="<->", color="#7c2d12", lw=1.0, ls="--"), zorder=5)
    ax.text(x_br, 0.0, "$3.70d$", fontsize=7.5, color="#7c2d12", ha="center", va="center",
            fontweight="bold", zorder=10,
            bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.92))

    _clean_frame(ax)
    ax.set_xlim(-2.34, 2.38)
    ax.set_ylim(-3.24, 2.40)
    ax.set_title(r"D. 2D Peanut-Tripod" + "\n" +
                 r"($\mathrm{OPT} = 2$ vs. 2-for-1 opt $= 3$)", fontweight="bold", pad=5)
    ax.legend(loc="lower center", ncol=1, frameon=True, framealpha=0.95,
              handletextpad=0.32, labelspacing=0.24, fontsize=7.3)


def main():
    fig, axes = plt.subplots(
        1, 4, figsize=(11.8, 3.12),
        gridspec_kw={"width_ratios": [1.22, 1.02, 1.04, 1.10]},
        layout="constrained",
    )
    fig.get_layout_engine().set(w_pad=0.06, h_pad=0.04, wspace=0.04)
    draw_panel_a_expdisks(axes[0])
    draw_panel_b_rho_planted(axes[1])
    draw_panel_c_doublestar(axes[2])
    draw_panel_d_tripod(axes[3])
    for ax in axes.flat:
        ax.set_anchor("N")

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"hard_input_gallery.{ext}", dpi=240 if ext == "png" else None)
    plt.close(fig)
    print("Saved 1x4 results/plots/hard_input_gallery.{png,pdf}")


if __name__ == "__main__":
    main()
