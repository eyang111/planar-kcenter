"""Fill missing adaptive planar panel settings with the existing suite binary."""
import argparse
import hashlib
import json
import subprocess
from copy import deepcopy
from pathlib import Path

import pandas as pd

from plot_labels import PLANAR_COMPARISON_METHODS as METHODS
from plot_labels import read_csv

ROOT = Path(__file__).resolve().parent


def run_panel(config, labeled, work, datasets, algorithms, radii, budgets):
    config = deepcopy(config)
    config["suite"]["bio_panel"].update(
        datasets=datasets, algorithms=list(algorithms), radii=radii, budgets=budgets,
    )
    work.mkdir(parents=True, exist_ok=True)
    request = config | {"input_sha256": {
        dataset: hashlib.sha256((labeled / f"{dataset}_labels.csv").read_bytes()).hexdigest()
        for dataset in datasets
    }}
    config_path = work / "config.json"
    if config_path.exists() and json.loads(config_path.read_text()) != request:
        raise ValueError(f"Inputs or settings changed in {work}")
    config_path.write_text(json.dumps(request, indent=2) + "\n")
    binary = ROOT / "build/suite"
    runs = work / "runs/am_comparison_runs.csv"
    expected = len(datasets) * len(algorithms) * (len(radii) + len(budgets)) * config["suite"]["bio_panel"]["splits"]
    if not runs.exists() or len(read_csv(runs)) != expected:
        subprocess.run([binary, "bio-panel-adaptive", labeled, "runs"], cwd=work, check=True)
    subprocess.run([binary, "bio-panel-inputs", labeled, "inputs"], cwd=work, check=True)
    return read_csv(runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("labeled", type=lambda p: Path(p).resolve())
    parser.add_argument("work", type=Path)
    parser.add_argument("datasets", nargs="+")
    parser.add_argument("--gonzalez-only", action="store_true")
    parser.add_argument("--budgets", type=int, nargs="+", help="matched budgets for a finer sweep")
    args = parser.parse_args()
    config = json.loads((ROOT / "config.json").read_text())
    panel = config["suite"]["bio_panel"]
    if args.gonzalez_only or args.budgets is None:
        fixed = run_panel(config, args.labeled, args.work / "fixed", args.datasets,
                          ("farthest",) if args.gonzalez_only else (*METHODS, "farthest"),
                          panel["radii"], [])
        fixed.to_csv(args.work / "fixed_radius.csv", index=False)
    if not args.gonzalez_only:
        budgets = args.budgets or panel["budgets"]
        matched = run_panel(config, args.labeled, args.work / "adaptive", args.datasets, METHODS, [], budgets)
        matched.to_csv(args.work / "adaptive.csv", index=False)


if __name__ == "__main__":
    main()
