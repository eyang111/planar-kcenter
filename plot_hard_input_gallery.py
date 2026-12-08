"""Figure 2: 1x4 visual proof gallery for Section 3.
  (a) W Core-Hit Proof (Thm. 1): cluster disk (1-rho)d, feasible core rho*d,
      leftmost p, core point u, nearest probe q within eta*d, snapped center c in core.
  (b) Gonzalez Rim Trap (Thm. 2): opposite rim picks c1, c2 leave poles a, b uncovered
      for d < sqrt(2)R; third pick c3 still leaves b outside distance d.
  (c) Double-star barrier (Prop. 2a): OPT = 2 vs. uncovered-only >= 5.
  (d) Planar peanut-tripod (Prop. 2b): OPT = 2 vs. strict 2-for-1 trap = 3.
Writes overleaf_story/figures/hard_input_gallery.{png,pdf}.
"""
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Circle, Rectangle
import numpy as np

C_W = "#008E66"
C_CEN = "#0072B2"
C_TRAP = "#C65343"
C_AM = "#D33682"
C_CLUT = "#E66C00"

BLK = "#000000"
DARK = "#222222"
GRAY = "#555555"
FAINT = "#f0f0f0"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "font.size": 8.8,
    "axes.titlesize": 9.2,
    "axes.titleweight": "normal",
    "text.color": BLK,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def main():
    fig, axes = plt.subplots(
        1, 4, figsize=(7.6, 2.38), dpi=240,
        gridspec_kw={"width_ratios": [1.08, 1.06, 1.02, 1.04], "wspace": 0.14},
    )
    fig.subplots_adjust(left=0.01, right=0.99, top=0.85, bottom=0.04)

    # ------------------------------------------------------------------
    # (a) W Core-Hit Proof (Thm. 1) -- 7-variable simplified version
    # ------------------------------------------------------------------
    ax = axes[0]
    eta_f = 0.165
    R_cl = 1.0 - 2.0 * eta_f  # 0.67 (scaled visually)
    d_sc = 1.54
    R_vis = R_cl * d_sc       # ~1.03
    core_vis = 2.0 * eta_f * d_sc  # ~0.51

    u = np.array([0.0, 0.0])
    p = np.array([-0.92, -0.22])
    q = np.array([0.18, 0.16])   # dist from u ~ 0.24 <= eta*d
    c = np.array([0.38, 0.04])   # dist from q ~ 0.23 <= eta*d, dist from u ~ 0.38 <= 2*eta*d

    # Outer cluster disk B(u, (1-2*eta)d)
    ax.add_patch(Circle(u, R_vis, facecolor="white", edgecolor=BLK, lw=0.95, zorder=1))
    # Snapped-center disk B(u, 2*eta*d)
    ax.add_patch(Circle(u, core_vis, facecolor=to_rgba(C_W, 0.15), edgecolor=C_W, lw=1.0, ls="--", zorder=2))
    # Ball around q of radius ||q - u|| showing snap guarantee
    ax.add_patch(Circle(q, np.linalg.norm(q - u), facecolor=to_rgba(C_CEN, 0.10), edgecolor=C_CEN, lw=0.85, ls=":", zorder=3))

    # Arbitrary clutter inside outer disk
    rng = np.random.default_rng(42)
    ang = rng.uniform(-0.85, 0.95, 22)
    rad = R_vis * np.sqrt(rng.uniform(0.36, 0.92, 22))
    clut = np.column_stack([rad * np.cos(ang), rad * np.sin(ang)])
    clut = clut[clut[:, 0] > p[0] + 0.08]
    ax.scatter(clut[:, 0], clut[:, 1], s=7.0, color="#bcbcbc", zorder=2)

    # Step segments: u -> q -> c
    ax.plot([u[0], q[0]], [u[1], q[1]], color=C_CEN, lw=1.1, zorder=5)
    ax.plot([q[0], c[0]], [q[1], c[1]], color=C_W, lw=1.1, zorder=5)

    # Key points
    ax.scatter([p[0]], [p[1]], s=28, color=BLK, zorder=7)
    ax.scatter([u[0]], [u[1]], s=26, color=DARK, zorder=7)
    ax.scatter([q[0]], [q[1]], s=30, marker="+", color=C_CEN, lw=1.4, zorder=8)
    ax.scatter([c[0]], [c[1]], s=46, marker="*", color=C_W, zorder=9)

    # Radius indicator for (1-2*eta)d
    ax.annotate("", xy=(-0.54, 0.87), xytext=(0.0, 0.0),
                arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.8), zorder=4)
    ax.text(-0.56, 0.94, "$(1{-}2\\eta)d$", fontsize=8.0, color=GRAY, ha="right", va="bottom")

    # Labels
    ax.text(p[0] - 0.10, p[1] - 0.05, "$p$", fontsize=9.0, color=BLK, ha="right", va="top")
    ax.text(u[0] - 0.08, u[1] - 0.08, "$u$", fontsize=9.0, color=DARK, ha="right", va="top")
    ax.text(q[0] + 0.02, q[1] + 0.12, "$q$", fontsize=8.8, color=C_CEN, ha="center", va="bottom")
    ax.text(c[0] + 0.06, c[1] - 0.10, "$c$", fontsize=9.2, color=C_W, ha="left", va="top", fontweight="bold")
    ax.text(0.0, -core_vis - 0.09, "$\\leq 2\\eta d$", fontsize=8.1, color=C_W, ha="center", va="top")
    ax.annotate("$\\leq\\eta d$", xy=(q[0] + 0.17, q[1] + 0.17), xytext=(0.64, 0.86),
                fontsize=7.9, color=C_CEN, ha="left", va="bottom",
                arrowprops=dict(arrowstyle="-", color=C_CEN, lw=0.65, ls=":"))

    ax.set_xlim(-1.26, 1.24)
    ax.set_ylim(-1.20, 1.20)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(a) W Optimality (Thm. 1)", fontsize=9.2, pad=5)

    # ------------------------------------------------------------------
    # (b) Gonzalez Rim Trap (Thm. 2)
    # ------------------------------------------------------------------
    ax = axes[1]
    R = 1.0
    d_g = 1.20 * R
    c1 = np.array([-R, 0.0])
    c2 = np.array([R, 0.0])
    pole_a = np.array([0.0, R])
    pole_b = np.array([0.0, -R])
    # y_min = sqrt(d^2 - R^2) = sqrt(0.44) = 0.6633
    y_min = math.sqrt(d_g**2 - R**2)
    c3 = np.array([0.0, 0.84])  # inside disk and uncovered by c1, c2

    disk_clip = Circle((0, 0), R, transform=ax.transData)
    # Disk background
    ax.add_patch(Circle((0, 0), R, facecolor=to_rgba(C_TRAP, 0.13), edgecolor=BLK, lw=0.95, zorder=1))
    # Covered disks B(c1, d) and B(c2, d), clipped to the cluster disk so uncovered lenses pop!
    for ctr in (c1, c2):
        cov = Circle(ctr, d_g, facecolor="white", edgecolor="none", zorder=2)
        cov.set_clip_path(disk_clip)
        ax.add_patch(cov)
        arc = Circle(ctr, d_g, facecolor="none", edgecolor=GRAY, lw=0.85, ls="--", zorder=3)
        arc.set_clip_path(disk_clip)
        ax.add_patch(arc)
    # Re-draw crisp outer rim on top
    ax.add_patch(Circle((0, 0), R, facecolor="none", edgecolor=BLK, lw=0.95, zorder=4))

    # Horizontal guide at y = sqrt(d^2 - R^2)
    x_int = math.sqrt(max(0.0, R**2 - y_min**2))
    ax.plot([-x_int, x_int], [y_min, y_min], color=GRAY, lw=0.65, ls=":", zorder=4)

    # Distance arrow from c3 to b showing ||c3 - b|| > d
    ax.annotate("", xy=pole_b + np.array([0.0, 0.08]), xytext=c3 - np.array([0.0, 0.08]),
                arrowprops=dict(arrowstyle="<->", color=C_TRAP, lw=1.05), zorder=6)
    ax.text(0.32, 0.02, "$> d$", fontsize=8.6, color=C_TRAP, ha="left", va="center", fontweight="bold",
            bbox=dict(boxstyle="square,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85), zorder=7)

    # Centers c1, c2, c3 and poles a, b
    ax.scatter([c1[0], c2[0]], [c1[1], c2[1]], s=30, color=BLK, zorder=7)
    ax.scatter([c3[0]], [c3[1]], s=34, marker="s", color=C_TRAP, edgecolor="white", lw=0.4, zorder=8)
    ax.scatter([pole_a[0], pole_b[0]], [pole_a[1], pole_b[1]], s=26, facecolor="white", edgecolor=C_TRAP, lw=1.1, zorder=7)

    ax.text(c1[0] - 0.10, 0.0, "$c_1$", fontsize=8.8, color=BLK, ha="right", va="center")
    ax.text(c2[0] + 0.10, 0.0, "$c_2$", fontsize=8.8, color=BLK, ha="left", va="center")
    ax.text(c3[0] + 0.14, c3[1] - 0.06, "$c_3$", fontsize=8.8, color=C_TRAP, ha="left", va="center", fontweight="bold")
    ax.text(pole_a[0] - 0.14, pole_a[1] + 0.07, "$a$", fontsize=8.8, color=C_TRAP, ha="right", va="bottom")
    ax.text(pole_b[0], pole_b[1] - 0.12, "$b$ (uncov.)", fontsize=8.2, color=C_TRAP, ha="center", va="top")

    ax.set_xlim(-1.38, 1.38)
    ax.set_ylim(-1.34, 1.30)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(b) Gonzalez Rim Picks (Thm. 2)", fontsize=9.2, pad=5)

    # ------------------------------------------------------------------
    # (c) Double-star barrier (Prop. 2a)
    # ------------------------------------------------------------------
    ax = axes[2]
    h1, h2 = np.array([-0.45, 0.0]), np.array([0.45, 0.0])
    l_pts = [h1 + 0.98 * np.array([math.cos(a), math.sin(a)]) for a in np.deg2rad([148, 212, 84, 276])]
    r_pts = [h2 + 0.98 * np.array([math.cos(a), math.sin(a)]) for a in np.deg2rad([32, -32, 96, -96])]

    ax.add_patch(Circle(h1, 1.0, facecolor=to_rgba(C_W, 0.10), edgecolor=C_W, lw=1.0, zorder=1))
    ax.add_patch(Circle(h2, 1.0, facecolor="none", edgecolor=GRAY, lw=0.85, ls="--", zorder=1))
    for pt in l_pts:
        ax.scatter([pt[0]], [pt[1]], s=18, color=BLK, zorder=4)
    for pt in r_pts:
        ax.add_patch(Circle(pt, 0.11, facecolor="white", edgecolor=C_TRAP, lw=1.15, zorder=5))

    ax.add_patch(Circle(h1, 0.14, facecolor="white", edgecolor=C_W, lw=1.0, zorder=5))
    ax.scatter([h1[0]], [h1[1]], s=44, marker="*", color=C_W, zorder=6)
    ax.scatter([h2[0]], [h2[1]], s=24, marker="x", color=C_TRAP, lw=1.4, zorder=6)

    ax.text(h1[0] - 0.22, 0.18, "$h_1$", fontsize=8.8, color=C_W, ha="right", va="bottom", fontweight="bold")
    ax.text(h2[0] + 0.16, 0.18, "$h_2$", fontsize=8.8, color=C_TRAP, ha="left", va="bottom")
    ax.annotate("", xy=(h2[0] - 0.09, 0.0), xytext=(h1[0] + 0.16, 0.0),
                arrowprops=dict(arrowstyle="<->", color=BLK, lw=0.8))
    ax.text(0.02, -0.17, "$0.90d$", fontsize=8.0, ha="center", va="top", color=BLK)

    y_bot = -1.24
    ax.plot([l_pts[1][0], l_pts[1][0]], [l_pts[1][1] - 0.07, y_bot], color=GRAY, lw=0.55, ls=":")
    ax.plot([r_pts[1][0], r_pts[1][0]], [r_pts[1][1] - 0.12, y_bot], color=GRAY, lw=0.55, ls=":")
    ax.annotate("", xy=(r_pts[1][0], y_bot), xytext=(l_pts[1][0], y_bot),
                arrowprops=dict(arrowstyle="<->", color=BLK, lw=0.8))
    ax.text(0.0, y_bot - 0.28, "$> 2d$", fontsize=8.2, color=BLK, ha="center")

    ax.set_xlim(-1.66, 1.68)
    ax.set_ylim(-1.68, 1.48)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(c) Double-Star", fontsize=9.2, pad=5)

    # ------------------------------------------------------------------
    # (d) Planar peanut-tripod (Prop. 2b)
    # ------------------------------------------------------------------
    ax = axes[3]
    c1, c2 = np.array([0.0, 0.90]), np.array([0.0, -0.90])
    s1, s2, s3 = np.array([-0.40, 0.0]), np.array([0.50, 1.20]), np.array([0.50, -1.20])
    p_pt, b_pt = np.array([-0.95, 0.70]), np.array([-0.95, -0.70])
    t1_pt, d1_pt = np.array([0.10, 1.85]), np.array([0.10, -1.85])
    t2_pt, d2_pt = np.array([0.95, 0.70]), np.array([0.95, -0.70])

    for c in (c1, c2):
        ax.add_patch(Circle(c, 1.0, facecolor=to_rgba(C_W, 0.09), edgecolor=C_W, lw=0.9, zorder=1))
    ax.add_patch(Circle(s1, 1.0, facecolor=to_rgba(C_TRAP, 0.09), edgecolor=C_TRAP, lw=0.95, ls="--", zorder=2))

    for pt, sz in [(p_pt, 36), (b_pt, 36), (t1_pt, 18), (d1_pt, 18)]:
        ax.scatter([pt[0]], [pt[1]], s=sz, color=DARK, edgecolor="white", lw=0.45, zorder=5)

    ax.scatter([c1[0], c2[0]], [c1[1], c2[1]], s=42, marker="*", color=C_W, zorder=7)
    ax.text(c1[0] + 0.16, c1[1] + 0.16, "$c_1^*$", fontsize=8.4, color=C_W, ha="left", va="bottom", fontweight="bold")
    ax.text(c2[0] - 0.06, c2[1] - 0.27, "$c_2^*$", fontsize=8.4, color=C_W, ha="center", va="top", fontweight="bold")

    for s, lbl, dx, dy, ha, va in [
        (s1, "$s_1$", 0.0, -0.24, "center", "top"),
        (s2, "$s_2$", 0.08, -0.22, "center", "top"),
        (s3, "$s_3$", 0.08, 0.22, "center", "bottom"),
    ]:
        ax.scatter([s[0]], [s[1]], s=26, marker="s", color=C_TRAP, edgecolor="white", lw=0.45, zorder=7)
        ax.text(s[0] + dx, s[1] + dy, lbl, fontsize=8.4, color=C_TRAP, ha=ha, va=va, fontweight="bold")

    ax.text(p_pt[0] - 0.20, p_pt[1] + 0.06, "$w_1$", fontsize=8.6, color=BLK, ha="right", va="center")
    ax.text(b_pt[0] - 0.20, b_pt[1] - 0.06, "$w_2$", fontsize=8.6, color=BLK, ha="right", va="center")
    ax.text(t1_pt[0] + 0.20, t1_pt[1] + 0.04, "$t_1$", fontsize=8.6, color=BLK, ha="left", va="center")
    ax.text(d1_pt[0] + 0.20, d1_pt[1] - 0.04, "$t_2$", fontsize=8.6, color=BLK, ha="left", va="center")

    ax.annotate("", xy=t1_pt - np.array([0.07, 0.16]), xytext=b_pt + np.array([0.06, 0.16]),
                arrowprops=dict(arrowstyle="<->", color=C_TRAP, lw=0.85), zorder=6)
    ax.text(-0.98, 0.14, "$2.76d$", fontsize=7.6, color=C_TRAP, ha="center", va="center", rotation=67,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.82), zorder=7)

    x_br = 1.48
    ax.plot([0.56, x_br + 0.05], [1.85, 1.85], color=GRAY, lw=0.55, ls=":")
    ax.plot([0.56, x_br + 0.05], [-1.85, -1.85], color=GRAY, lw=0.55, ls=":")
    ax.annotate("", xy=(x_br, 1.85), xytext=(x_br, -1.85),
                arrowprops=dict(arrowstyle="<->", color=C_TRAP, lw=0.85))
    ax.text(x_br + 0.30, 0.0, "$3.70d$", fontsize=8.0, color=C_TRAP, ha="center", va="center", rotation=90)

    ax.set_xlim(-1.66, 2.08)
    ax.set_ylim(-2.22, 2.22)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    ax.set_title("(d) Peanut-Tripod", fontsize=9.2, pad=5)

    out_dir = Path(__file__).resolve().parent / "results" / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"hard_input_gallery.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_dir}/hard_input_gallery.{{png,pdf}}")


if __name__ == "__main__":
    main()
