"""Plot 2D-to-50D high-dimensional generalization results from results/highd_*.csv."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from plot_labels import color, display_name, line_style_kwargs, ordered_legend

PLOTS = Path("results/plots")
PLOTS.mkdir(parents=True, exist_ok=True)

def main():
    fd = pd.read_csv("results/highd_fixed_d.csv")
    bio = pd.read_csv("results/highd_bio_pca.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.5), constrained_layout=True)

    # Panel A: Real single-cell PCA (pbmc3k_pca target_k=128) centers / Hopper vs D
    ax = axes[0, 0]
    sub = fd[(fd.dataset == "pbmc3k_pca") & (fd.target_k == 128)]
    algs_a = ["treehopper", "hopper", "CLUSTERFUCKS-L-pc", "random", "centroid-pc", "centroid-pc-best4"]
    for alg in algs_a:
        g = sub[sub.algorithm == alg].groupby("D")["ratio_to_hopper"].mean()
        ax.plot(g.index, g.values, linewidth=2.0, label=display_name(alg), **line_style_kwargs(alg))
    ax.axhline(1.0, color=color("Hopper"), linestyle=":", linewidth=1.0, alpha=0.6)
    ax.set_xscale("log")
    ax.set_xticks([2, 5, 10, 20, 30, 50], ["2", "5", "10", "20", "30", "50"])
    ax.minorticks_off()
    ax.set_xlabel("PCA dimension D")
    ax.set_ylabel("Centers / Hopper (lower is better)")
    ax.set_title("A. Real PBMC 3k PCA (n = 2,638, Hopper k = 128)", fontsize=10.5)
    ax.set_ylim(0.55, 1.48)
    ax.grid(alpha=0.25)

    # Panel B: Synthetic D-D geometry (centroid-pc vs Hopper across 3 distributions)
    ax = axes[0, 1]
    styles_syn = [
        ("clustered", "-", "clustered (20 Gaussians): centroid-pc"),
        ("uniform", "--", "uniform [0,1]^D: centroid-pc"),
        ("manifold", "-.", "3D manifold in R^D: centroid-pc"),
    ]
    for shape, ls, lbl in styles_syn:
        g = fd[(fd.dataset == shape) & (fd.algorithm == "centroid-pc")].groupby("D")["ratio_to_hopper"].mean()
        style = line_style_kwargs("centroid-pc")
        style["linestyle"] = ls  # Distinguish datasets within this algorithm.
        ax.plot(g.index, g.values, linewidth=2.1, label=lbl, **style)
    # Also show CLUSTERFUCKS-L-pc on manifold & clustered for contrast
    g_lm = fd[(fd.dataset == "manifold") & (fd.algorithm == "CLUSTERFUCKS-L-pc")].groupby("D")["ratio_to_hopper"].mean()
    ax.plot(g_lm.index, g_lm.values, linewidth=1.8, **line_style_kwargs("CLUSTERFUCKS-L-pc"),
            label="3D manifold in R^D: CLUSTERFUCKS-L-pc")
    ax.axhline(1.0, color=color("Hopper"), linestyle=":", linewidth=1.2, alpha=0.8, label="Hopper (= 1.0)")
    ax.set_xscale("log")
    ax.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
    ax.minorticks_off()
    ax.set_xlabel("Ambient dimension D")
    ax.set_ylabel("Centers / Hopper (lower is better)")
    ax.set_title("B. Synthetic R^D (n = 10,000, 3 seeds, k = 100)", fontsize=10.5)
    ax.set_ylim(0.15, 1.56)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper left", framealpha=0.92)

    # Panel C: Runtime tradeoff vs D on synthetic uniform (n=10,000) and PBMC 3k (k=128)
    ax = axes[1, 0]
    sub_u = fd[fd.dataset == "uniform"]
    for alg in ["hopper", "treehopper", "CLUSTERFUCKS-L-pc", "centroid-pc", "centroid-pc-best4"]:
        g = sub_u[sub_u.algorithm == alg].groupby("D")["median_ms"].mean()
        ax.plot(g.index, g.values, linewidth=2.0, label=display_name(alg), **line_style_kwargs(alg))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
    ax.minorticks_off()
    ax.set_xlabel("Ambient dimension D")
    ax.set_ylabel("Median fixed-d runtime (ms)")
    ax.set_title("C. Runtime scaling in R^D (uniform n = 10,000, k = 100)", fontsize=10.5)
    ax.grid(alpha=0.25, which="both")

    # Panel D: PBMC 3k PCA biological label transfer (k = 64, 10 splits)
    ax = axes[1, 1]
    sub_b = bio[bio.budget == 64]
    ceil = bio[bio.algorithm == "all-train-1nn"].groupby("D")["macro_recall"].mean()
    ax.plot(ceil.index, ceil.values, color="#333333", linestyle="--", linewidth=1.4, label="Full-train 1-NN ceiling")
    for alg in ["hopper", "treehopper", "CLUSTERFUCKS-L-pc", "centroid-pc", "centroid-pc-best4", "uniform-sample"]:
        g = sub_b[sub_b.algorithm == alg].groupby("D")["macro_recall"].mean()
        ax.plot(g.index, g.values, linewidth=2.0, label=display_name(alg), **line_style_kwargs(alg))
    ax.set_xscale("log")
    ax.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
    ax.minorticks_off()
    ax.set_xlabel("PCA dimension D")
    ax.set_ylabel("Held-out 1-NN macro recall")
    ax.set_title("D. PBMC 3k PCA label transfer (k = 64, 10 splits)", fontsize=10.5)
    ax.set_ylim(0.55, 0.96)
    ax.grid(alpha=0.25)
    ax.legend(*ordered_legend(*ax.get_legend_handles_labels()), fontsize=7.6, loc="lower center", ncol=2, framealpha=0.92)

    # Shared legend for Panels A & C at top
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(*ordered_legend(handles, labels), loc="outside upper center", ncol=6, fontsize=8.3, frameon=False)

    for ext in ("png", "pdf"):
        fig.savefig(PLOTS / f"highd.{ext}", dpi=170)
    plt.close(fig)
    print("Wrote results/plots/highd.png and results/plots/highd.pdf")


if __name__ == "__main__":
    main()
