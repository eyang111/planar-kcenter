"""Run the planar suites on the authors' SCAtlasHCL UMAP as a separate cohort."""
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd

from plot_labels import read_csv
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from report_bio_scvalue import evaluate

ROOT = Path(__file__).resolve().parent
DATASET = "scatlashcl_umap"
BUDGETS = [8, 16, 32, 42, 64, 128]


def run_suites(work, scvalue_source):
    config = json.loads((ROOT / "config.json").read_text())
    suite = config["suite"]
    suite.update(shapes=[], sizes=[], files=[f"data/{DATASET}.csv"])
    panel = suite["bio_panel"]
    panel.update(datasets=[DATASET], budgets=BUDGETS)
    work.mkdir(parents=True, exist_ok=True)
    if not (work / "data").exists():
        (work / "data").symlink_to(ROOT / "data", target_is_directory=True)
    if (work / "data").resolve() != (ROOT / "data").resolve():
        raise ValueError("Work directory data does not point to the project's data directory")
    config_path = work / "config.json"
    if config_path.exists() and json.loads(config_path.read_text()) != config:
        raise ValueError("Benchmark configuration changed. Use a fresh work directory.")
    config_path.write_text(json.dumps(config))

    fingerprint_path = work / "input_hashes.json"
    fingerprints = {
        name: hashlib.sha256((ROOT / "data" / name).read_bytes()).hexdigest()
        for name in (f"{DATASET}.csv", f"{DATASET}_labels.csv")
    }
    if fingerprint_path.exists() and json.loads(fingerprint_path.read_text()) != fingerprints:
        raise ValueError("Benchmark input changed. Use a fresh work directory.")
    fingerprint_path.write_text(json.dumps(fingerprints, indent=2) + "\n")

    binary = ROOT / "build/suite"
    geometry = work / "results/suite.csv"
    if not geometry.exists():
        subprocess.run([binary, "main"], cwd=work, check=True)
    for protocol, mode in (("optimized", "bio-panel"), ("adaptive", "bio-panel-adaptive")):
        runs = work / protocol / "am_comparison_runs.csv"
        expected = panel["splits"] * len(panel["algorithms"]) * (len(panel["radii"]) + len(BUDGETS))
        if not runs.exists() or len(read_csv(runs)) != expected:
            subprocess.run([binary, mode, "data", protocol], cwd=work, check=True)

    if not (work / "inputs" / f"{DATASET}.json").exists():
        subprocess.run([binary, "bio-panel-inputs", "data", "inputs"], cwd=work, check=True)
    if scvalue_source:
        subprocess.run(
            [sys.executable, ROOT / "bio_scvalue.py", "inputs", "--source", scvalue_source,
             "--out", "scvalue", "--repeats", str(panel["timing_repeats"]),
             "--budgets", *map(str, BUDGETS)], cwd=work, check=True)
    return int(panel["timing_repeats"])


def uniform_runs(train_indices, repeats):
    for split, indices in enumerate(train_indices):
        for budget in BUDGETS:
            def construct():
                return np.random.default_rng(20260 + split).choice(indices, budget, replace=False)

            selected = construct()
            times = []
            for _ in range(repeats):
                start = perf_counter()
                repeated = construct()
                times.append(1000 * (perf_counter() - start))
                if not np.array_equal(repeated, selected):
                    raise ValueError("Uniform sample changed on timing repeat")
            yield dict(dataset=DATASET, split=split, algorithm="uniform-sample", regime="matched-k",
                       d=0, budget=budget, k=budget, median_ms=np.median(times),
                       representative_indices="|".join(map(str, selected)))


def score_runs(work, output, repeats):
    data = json.loads((work / "inputs" / f"{DATASET}.json").read_text())
    points, labels = np.asarray(data["coordinates"]), np.asarray(data["labels"])
    train = np.asarray(data["train_indices"])
    rare = np.argsort(np.bincount(labels), kind="stable")[:2]
    sources = []
    for protocol in ("optimized", "adaptive"):
        source = read_csv(work / protocol / "am_comparison_runs.csv")
        if protocol == "adaptive":
            source = source[source.regime.eq("matched-k")]
        sources.append(source.assign(protocol=protocol))
    sources.append(pd.DataFrame(uniform_runs(train, repeats)).assign(protocol="native"))
    scvalue = work / "scvalue" / f"{DATASET}_sketches.csv"
    if scvalue.exists():
        source = read_csv(scvalue)
        expected = {(split, budget) for split in range(len(train)) for budget in BUDGETS}
        if len(source) != len(expected) or set(zip(source.split, source.budget)) != expected:
            raise ValueError("Incomplete scValue runs. Resume with --scvalue-source.")
        shutil.copyfile(scvalue, output / "scvalue_sketches.csv")
        sources.append(source[source.status.eq("ok")].assign(d=0, protocol="native"))

    runs = pd.concat(sources, ignore_index=True)
    keys = ["protocol", "split", "regime", "d", "budget", "algorithm"]
    if runs.duplicated(keys).any():
        raise ValueError("Duplicate benchmark run")
    scores = []
    cache = {}
    for row in runs.itertuples():
        selected = np.fromstring(row.representative_indices, dtype=int, sep="|")
        if len(selected) != row.k or (row.budget and row.k != row.budget):
            raise ValueError(f"Wrong sketch size for {row.algorithm}, split {row.split}")
        key = (row.split, row.representative_indices)
        if key not in cache:
            cache[key] = evaluate(points, labels, train[row.split], selected)
        hd, recall, accuracy, gini, counts, _, _ = cache[key]
        if row.protocol != "native":
            np.testing.assert_allclose([hd, recall, accuracy],
                                       [row.hausdorff_distance, row.macro_recall, row.accuracy],
                                       rtol=0, atol=2e-12)
        scores.append(dict(hausdorff_distance=hd, macro_recall=recall, accuracy=accuracy, gini=gini,
                           lines_represented=np.count_nonzero(counts), rare_preservation=(counts[rare] > 0).mean()))
    for metric, values in pd.DataFrame(scores).items():
        runs[metric] = values
    runs.to_csv(output / "bio_runs.csv", index=False)
    metrics = ["k", "native_k", "hausdorff_distance", "macro_recall", "accuracy",
               "gini", "lines_represented", "rare_preservation", "median_ms"]
    runs.groupby(["protocol", "regime", "d", "budget", "algorithm"], as_index=False)[metrics].mean().to_csv(
        output / "bio_summary.csv", index=False)

    # Skip each point itself, including when repeated portal coordinates tie in the tree.
    _, neighbors = cKDTree(points).query(points, k=11)
    nonself = neighbors != np.arange(len(points))[:, None]
    first_ten = nonself & (np.cumsum(nonself, axis=1) <= 10)
    purity = ((labels[neighbors] == labels[:, None]) & first_ten).sum(axis=1) / 10

    geometry = []
    for i, name in enumerate(data["types"]):
        line = points[labels == i]
        other = points[labels != i]
        distances = cdist(line, line)
        nearest_other, _ = cKDTree(other).query(line)
        geometry.append(dict(cell_line=name, cells=len(line), diameter=distances.max(),
                             one_center_radius=distances.max(axis=1).min(),
                             nearest_other_gap=nearest_other.min(),
                             same_line_10nn=purity[labels == i].mean()))
    pd.DataFrame(geometry).to_csv(output / "cell_line_geometry.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--scvalue-source", type=Path, help="checkout of the official scValue source")
    parser.add_argument("--out", type=Path, default=ROOT / "results/scatlashcl")
    args = parser.parse_args()
    work = args.work_dir.resolve()
    source = args.scvalue_source.resolve() if args.scvalue_source else None
    if not all((ROOT / "data" / file).is_file() for file in (f"{DATASET}.csv", f"{DATASET}_labels.csv")):
        parser.error("Run python fetch_data.py --scatlashcl first")
    repeats = run_suites(work, source)
    args.out.mkdir(parents=True, exist_ok=True)
    geometry = read_csv(work / "results/suite.csv")
    if not geometry.dataset.eq(DATASET).all() or set(geometry.d) != {0.03, 0.06, 0.12}:
        raise ValueError("Incomplete SCAtlasHCL geometry runs")
    shutil.copyfile(work / "results/suite.csv", args.out / "geometry.csv")
    score_runs(work, args.out, repeats)


if __name__ == "__main__":
    main()
