"""Run the official planar scValue selector on exported panel training splits."""
import argparse
import contextlib
import io
import json
from pathlib import Path
import sys
from time import perf_counter

from anndata import AnnData
import numpy as np
import pandas as pd


def fit_sketch(selector, coordinates, labels, budget, seed):
    data = AnnData(coordinates.copy(), obs=pd.DataFrame({"cell_type": labels}, index=np.arange(len(labels)).astype(str)))
    model = selector(data, sketch_size=budget, use_rep="X", cell_type_key="cell_type",
                     n_trees=100, type_weighting="inv_cv", strategy="FB", seed=seed)
    return model.value().obs_names.to_numpy(dtype=int)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--source", type=Path, required=True, help="checkout of the official scValue repository")
    parser.add_argument("--out", type=Path, default=Path("results/bio_panel/scvalue"))
    parser.add_argument("--budgets", type=int, nargs="+", default=[32, 64, 128])
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    sys.path.insert(0, str(args.source.resolve()))
    from scvalue import SCValue

    args.out.mkdir(parents=True, exist_ok=True)
    panel = json.loads(Path("config.json").read_text())["suite"]["bio_panel"]
    for dataset in panel["datasets"]:
        out = args.out / f"{dataset}_sketches.csv"
        completed = pd.read_csv(out) if out.exists() else None
        done = set(zip(completed.split, completed.budget)) if completed is not None else set()
        data = json.loads((args.inputs / f"{dataset}.json").read_text())
        coords = np.asarray(data["coordinates"])
        labels = np.asarray(data["types"])[data["labels"]]
        for split, original in enumerate(data["train_indices"]):
            original = np.asarray(original)
            train, train_labels = coords[original], labels[original]
            for k in args.budgets:
                if (split, k) in done:
                    continue
                if k not in range(1, len(train)+1):
                    raise ValueError(f"Invalid k={k} for {dataset} split {split}")
                with contextlib.redirect_stdout(io.StringIO()):
                    picked = fit_sketch(SCValue, train, train_labels, k, 20260 + split)
                    times = []
                    status = "ok"
                    if len(picked) != k or len(np.unique(picked)) != k:
                        status = f"unsupported: returned {len(picked)} rows, {len(np.unique(picked))} distinct"
                    else:
                        for _ in range(args.repeats):
                            start = perf_counter()
                            repeated = fit_sketch(SCValue, train, train_labels, k, 20260 + split)
                            times.append(1000 * (perf_counter() - start))
                            if not np.array_equal(repeated, picked):
                                raise ValueError(f"Nondeterministic scValue selection for {dataset} split {split} k={k}")
                if (picked < 0).any() or (picked >= len(original)).any():
                    raise ValueError("scValue returned an index outside the training set")
                pd.DataFrame([dict(dataset=dataset, split=split, algorithm="scValue", regime="matched-k",
                                   budget=k, k=len(picked), status=status,
                                   median_ms=np.median(times) if times else np.nan,
                                   runtimes_ms="|".join(map(str, times)),
                                   representative_indices="|".join(map(str, original[picked])))]).to_csv(
                    out, mode="a", header=not out.exists(), index=False)
                print(dataset, split, k, status, flush=True)


if __name__ == "__main__":
    main()
