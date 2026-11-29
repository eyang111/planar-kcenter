import csv
from plot_labels import AM_COLORS, AM_MARKERS
import re
from pathlib import Path
import matplotlib.pyplot as plt

RESULTS_DIR = Path("results")
PLOTS_DIR = RESULTS_DIR / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)


def get_parameters(filename):
    name = filename.stem

    match = re.search(r"disks_R([0-9]+(?:\.[0-9]+)?)_results", name)
    if match:
        return "R", float(match.group(1))

    match = re.search(r"gaussian_sigma([0-9]+(?:\.[0-9]+)?)_results", name)
    if match:
        return "sigma", float(match.group(1))

    return None, None


def add_reference_lines(ax, param, value):
    if param == "R":
        ax.axvline(
            value,
            color="gray",
            linestyle="--",
            alpha=0.7,
            label=f"d = R = {value:g}"
        )

        ax.axvline(
            2 * value,
            color="gray",
            linestyle=":",
            alpha=0.7,
            label=f"d = 2R = {2 * value:g}"
        )

    elif param == "sigma":
        r95 = 2.45 * value

        ax.axvline(
            r95,
            color="gray",
            linestyle="--",
            alpha=0.7,
            label=f"d ≈ 2.45σ = {r95:.3f} (95% radius)"
        )


def plot_results(filename):
    with filename.open(newline="") as f:
        n = int(f.readline().strip().split("=")[1])
        reader = csv.DictReader(f)
        columns = reader.fieldnames or []
        data = list(reader)

    if "d" not in columns or not data:
        return

    data.sort(key=lambda row: float(row["d"]))
    d = [float(row["d"]) for row in data]

    param, value = get_parameters(filename)

    title = (
        filename.stem
        .replace("_results", "")
        .replace("_", " ")
        .title()
    )

    if param == "R":
        title += f" (R = {value:g}, n = {n})"
    elif param == "sigma":
        title += f" (σ = {value:g}, n = {n})"
    else:
        title += f" (n = {n})"

    plots = [
        ("_clusters", "Average number of clusters", "Clustering quality"),
        ("_ms", "Average runtime (ms)", "Runtime"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(11, 5.5))

    for ax, (suffix, ylabel, plot_title) in zip(axes, plots):
        algorithms = [
            col for col in columns
            if col.endswith(suffix)
        ]

        for col in algorithms:
            values = [float(row[col]) for row in data]
            name = col.removesuffix(suffix)

            ax.plot(
                d,
                values,
                "-",
                marker=AM_MARKERS.get(name, "o"),
                color=AM_COLORS.get(name),
                markersize=5,
                linewidth=1.8,
                alpha=0.7,
                label=name
            )

        add_reference_lines(ax, param, value)

        ax.set_xlabel("Coverage radius d")
        ax.set_ylabel(ylabel)
        ax.set_title(plot_title)
        ax.grid(True, alpha=0.3)

        # Uncomment if runtime differences are too large.
        # if suffix == "_ms":
        #     ax.set_yscale("log")

    fig.suptitle(title, fontsize=16)

    # One shared legend for both subplots.
    handles, labels = axes[0].get_legend_handles_labels()

    fig.legend(
        handles,
        labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.01),
        ncol=4,
        fontsize=10
    )

    fig.tight_layout(rect=[0, 0.15, 1, 1])

    output_file = PLOTS_DIR / f"{filename.stem}.png"
    fig.savefig(output_file, dpi=200)
    plt.close(fig)

    print(f"Saved {output_file}")


for filename in sorted(RESULTS_DIR.glob("*_results.csv")):
    plot_results(filename)
