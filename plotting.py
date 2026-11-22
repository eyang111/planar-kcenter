import csv
import re
from pathlib import Path
import matplotlib.pyplot as plt

RESULTS_DIR = Path("results")
PLOTS_DIR = RESULTS_DIR / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)


def get_parameters(filename):
    name = filename.stem

    match = re.search(
        r"disks_R([0-9]+(?:\.[0-9]+)?)_results", name
    )
    if match:
        return "R", float(match.group(1))

    match = re.search(
        r"gaussian_sigma([0-9]+(?:\.[0-9]+)?)_results",
        name
    )
    if match:
        return "sigma", float(match.group(1))

    return None, None


def add_reference_lines(param, value):
    if param == "R":
        plt.axvline(
            value,
            color="gray",
            linestyle="--",
            label=f"d = R = {value:g}"
        )

        plt.axvline(
            2 * value,
            color="gray",
            linestyle=":",
            label=f"d = 2R = {2 * value:g}"
        )

    elif param == "sigma":
        r95 = 2.45 * value

        plt.axvline(
            r95,
            color="gray",
            linestyle="--",
            label=f"d ≈ 2.45σ = {r95:.3f} (95% radius)"
        )


def plot_results(filename):
    with open(filename, newline="") as f:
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
        title += f" (R = {value:g})"
    elif param == "sigma":
        title += f" (σ = {value:g})"

    plots = [
        (
            "_clusters",
            "Average number of clusters",
            "Clustering Quality",
            "clusters"
        ),
        (
            "_ms",
            "Average runtime (ms)",
            "Runtime",
            "runtime"
        )
    ]

    for suffix, ylabel, plot_title, output in plots:
        algorithms = [
            col for col in columns
            if col.endswith(suffix)
        ]

        if not algorithms:
            continue

        plt.figure(figsize=(8, 5))

        for col in algorithms:
            values = [float(row[col]) for row in data]
            name = (
                col.removesuffix(suffix)
                .replace("_", " ")
                .title()
            )

            plt.plot(d, values, "o-", label=name)

        add_reference_lines(param, value)

        plt.xlabel("Coverage radius d")
        plt.ylabel(ylabel)
        plt.title(f"{plot_title}: {title}")
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.tight_layout()

        output_file = (
            PLOTS_DIR / f"{filename.stem}_{output}.png"
        )

        plt.savefig(output_file, dpi=200)
        plt.close()

        print(f"Saved {output_file}")


for filename in sorted(RESULTS_DIR.glob("*.csv")):
    plot_results(filename)
