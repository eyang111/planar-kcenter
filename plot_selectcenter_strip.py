"""Figure: 4-panel SelectCenter geometry strip replacing Algorithm 1.
Runs the actual selection rules (L, AM / AM-bio, W with exact 63 farthest-first
probes ported from algorithms.cpp, and centroid) on the plotted points.
Writes results/plots/selectcenter_strip.{png,pdf}.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.patches import Circle, Rectangle, Wedge
import numpy as np
from plot_labels import color as pl_color

C_W = pl_color("CLUSTERFUCKS-W")
C_CEN = pl_color("centroid")
C_AM = pl_color("CLUSTERFUCKS-AM")
C_AM_BIO = pl_color("CLUSTERFUCKS-AM-bio")
C_L = pl_color("CLUSTERFUCKS-L")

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
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def exact_w_targets(K: int = 63) -> np.ndarray:
    """Exact port of clusterfucksWTargets(K) from algorithms.cpp."""
    pool = np.array(
        [[i / 40.0, j / 40.0]
         for i in range(0, 41)
         for j in range(-40, 41)
         if i * i + j * j <= 1600],
        dtype=float,
    )
    targets = [np.array([0.6, 0.0])]
    nearest = np.sum((pool - targets[0]) ** 2, axis=1)
    while len(targets) < K:
        idx = int(np.argmax(nearest))
        targets.append(pool[idx])
        d2 = np.sum((pool - targets[-1]) ** 2, axis=1)
        nearest = np.minimum(nearest, d2)
    return np.array(targets)


def main():
    fig, axes = plt.subplots(1, 4, figsize=(7.0, 1.92), dpi=240)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.84, bottom=0.14, wspace=0.12)

    rng = np.random.default_rng(11)
    pts_right = np.column_stack([rng.uniform(0.12, 1.85, 42), rng.uniform(-1.02, 1.02, 42)])
    p = np.array([0.0, 0.0])
    P = np.vstack([p[None, :], pts_right])
    d = 1.0

    # (a) L: leftmost uncovered in B(q, d/2), q = (1, 0)
    q_L = np.array([1.0, 0.0])
    in_L = np.where(np.linalg.norm(P - q_L, axis=1) <= 0.5 * d)[0]
    c_L = P[in_L[np.argmin(P[in_L, 0])]]

    # (b) AM: max coverage in B(q, delta), q = (1, 0), delta = 0.28; AM-bio at (2/3, 0)
    q_AM = np.array([1.0, 0.0])
    delta = 0.28
    in_AM = np.where(np.linalg.norm(P - q_AM, axis=1) <= delta)[0]
    cov_counts = [np.sum(np.linalg.norm(P - P[i], axis=1) <= d) for i in in_AM]
    c_AM = P[in_AM[int(np.argmax(cov_counts))]]
    q_bio = np.array([2.0 / 3.0, 0.0])

    # (c) W: exact 63 farthest-first targets snapped to nearest point in B(p, d)
    targets_W = exact_w_targets(63)
    in_bd = np.where(np.linalg.norm(P - p, axis=1) <= d)[0]
    cands_W = {in_bd[int(np.argmin(np.linalg.norm(P[in_bd] - t, axis=1)))] for t in targets_W}
    best_score, c_W = -1.0, p
    for j in sorted(cands_W):
        covered_mask = np.linalg.norm(P - P[j], axis=1) <= d
        xs_cov = np.clip(P[covered_mask, 0], 0.0, 2.0 * d)
        score = float(np.sum(1.0 + 8.0 * np.maximum(0.0, 1.0 - xs_cov / d)))
        if score > best_score:
            best_score, c_W = score, P[j]

    # (d) Centroid: mean mu in B(p, 1.5d), nearest point c in B(p, d)
    in_15 = np.where(np.linalg.norm(P - p, axis=1) <= 1.5 * d)[0]
    mu = P[in_15].mean(axis=0)
    c_cen = P[in_bd[int(np.argmin(np.linalg.norm(P[in_bd] - mu, axis=1)))]]

    def base(ax, title, sub):
        ax.add_patch(Rectangle((-0.55, -1.20), 0.55, 2.40, facecolor=FAINT, edgecolor="none", zorder=0))
        ax.axvline(0.0, color=DARK, lw=0.65, ls="--", zorder=1)
        ax.add_patch(Circle(p, 1.0, fill=False, edgecolor=GRAY, lw=0.7, ls=":", zorder=1))
        ax.scatter(pts_right[:, 0], pts_right[:, 1], s=7.0, color="#b0b0b0", zorder=2)
        ax.scatter([0.0], [0.0], s=22, color=BLK, zorder=6)
        ax.text(-0.13, 0.0, "$p$", fontsize=7.6, color=BLK, ha="right", va="center")
        ax.set_xlim(-0.52, 1.98)
        ax.set_ylim(-1.18, 1.18)
        ax.set_aspect("equal")
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#888888")
            sp.set_linewidth(0.55)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=7.8, pad=4)
        ax.text(0.5, -0.12, sub, transform=ax.transAxes, ha="center", fontsize=6.5, color=DARK)

    # (a) L
    ax = axes[0]
    base(ax, "(a) Right-Shift (L)", "leftmost in $B(q, d/2)$")
    ax.add_patch(Circle(q_L, 0.5, facecolor=to_rgba(C_L, 0.14), edgecolor=C_L, lw=0.85, zorder=3))
    ax.annotate("", xy=(0.94, 0.0), xytext=(0.07, 0.0), arrowprops=dict(arrowstyle="->", color=BLK, lw=0.75))
    ax.text(0.32, -0.18, "$+d$", fontsize=6.8, color=BLK, ha="center", va="top")
    ax.scatter([q_L[0]], [q_L[1]], s=18, marker="+", color=BLK, lw=1.0, zorder=6)
    ax.text(q_L[0] + 0.08, -0.16, "$q$", fontsize=7.2, color=BLK, ha="left", va="top")
    ax.scatter([c_L[0]], [c_L[1]], s=28, marker="^", color=C_L, edgecolor=BLK, lw=0.4, zorder=7)
    ax.text(
        c_L[0] + 0.12, c_L[1] + 0.12 if c_L[1] >= 0 else c_L[1] - 0.14, "$c$", fontsize=7.3,
        color=C_L, ha="left", va="bottom" if c_L[1] >= 0 else "top", fontweight="bold",
    )
    ax.text(0.18, 0.96, "$d$", fontsize=6.7, color=GRAY, ha="left")

    # (b) AM (+ exact 2d/3 AM-bio target)
    ax = axes[1]
    base(ax, "(b) Adaptive (AM)", "max cover in $B(q, \\delta)$")
    ax.add_patch(Circle(q_AM, delta, facecolor=to_rgba(C_AM, 0.12), edgecolor=C_AM, lw=0.85, zorder=3))
    ax.add_patch(Circle(q_bio, 0.16, facecolor=to_rgba(C_AM_BIO, 0.14), edgecolor=C_AM_BIO, lw=0.8, ls="--", zorder=3))
    ax.scatter([q_AM[0]], [q_AM[1]], s=18, marker="+", color=BLK, lw=1.0, zorder=6)
    ax.text(q_AM[0] + 0.10, -0.42, "$q$ ($+d$)", fontsize=6.4, color=BLK, ha="center", va="top")
    ax.scatter([c_AM[0]], [c_AM[1]], s=28, marker="^", color=C_AM, edgecolor=BLK, lw=0.4, zorder=7)
    ax.text(c_AM[0] + 0.11, c_AM[1] + 0.10, "$c$", fontsize=7.3,
            color=C_AM, ha="left", va="bottom", fontweight="bold")
    ax.text(q_AM[0] + delta + 0.08, 0.0, "$\\delta$", fontsize=7.0, color=C_AM, ha="left", va="center")
    ax.text(q_bio[0] - 0.04, 0.34, "$+2d/3$\n(AM-bio)", fontsize=5.8, color=C_AM_BIO,
            ha="center", va="bottom", linespacing=1.05)

    # (c) W
    ax = axes[2]
    base(ax, "(c) Weighted (W)", "63 fixed probes, left-weighted")
    half_clip = Wedge(p, 1.0, -90, 90, transform=ax.transData)
    grad_x = np.linspace(1.0, 0.0, 128)[None, :]
    grad_cmap = LinearSegmentedColormap.from_list("w_fade", [(1, 1, 1, 0.0), (*to_rgba(C_W)[:3], 0.16)])
    im = ax.imshow(grad_x, extent=(0.0, 1.0, -1.0, 1.0), origin="lower", aspect="auto", cmap=grad_cmap, zorder=1)
    im.set_clip_path(half_clip)
    ax.add_patch(Wedge(p, 1.0, -90, 90, fill=False, edgecolor=C_W, lw=0.8, ls="--", zorder=3))
    ax.scatter(targets_W[:, 0], targets_W[:, 1], s=2.4, color=C_W, alpha=0.65, linewidths=0, zorder=4)
    ax.scatter([c_W[0]], [c_W[1]], s=28, marker="^", color=C_W, edgecolor=BLK, lw=0.4, zorder=7)
    ax.text(c_W[0] - 0.12, c_W[1] + 0.12, "$c$", fontsize=7.3, color=C_W, ha="right", va="bottom", fontweight="bold")

    # (d) Centroid
    ax = axes[3]
    base(ax, "(d) Centroid", "nearest in $B(p, d)$ to $\\mu$")
    c15 = Circle(p, 1.50, facecolor=to_rgba(C_CEN, 0.07), edgecolor=C_CEN, lw=0.75, ls="--", zorder=2)
    ax.add_patch(c15)
    c15.set_clip_path(Rectangle((0.0, -1.18), 1.98, 2.36, transform=ax.transData))
    ax.scatter([mu[0]], [mu[1]], s=26, marker="x", color=C_CEN, lw=1.25, zorder=6)
    ax.text(mu[0] - 0.10, mu[1] - 0.14, "$\\mu$", fontsize=7.5, color=C_CEN, ha="right", va="top")
    ax.scatter([c_cen[0]], [c_cen[1]], s=26, marker="s", color=C_CEN, edgecolor=BLK, lw=0.4, zorder=7)
    ax.text(c_cen[0] + 0.04, c_cen[1] + 0.14, "$c$", fontsize=7.3, color=C_CEN, ha="left", va="bottom", fontweight="bold")
    ax.text(1.56, -0.86, "$1.5d$", fontsize=6.7, color=C_CEN, ha="center")

    out_dir = Path("results/plots")
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"selectcenter_strip.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Wrote results/plots/selectcenter_strip.{png,pdf}")


if __name__ == "__main__":
    main()
