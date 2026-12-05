"""Extend highd's fixed-budget biological comparison on shared PCA coordinates."""
import argparse
import contextlib
from io import StringIO
import json
from pathlib import Path
from shutil import copyfileobj
import subprocess
import sys
import tarfile
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import perf_counter

import anndata
import numpy as np
import pandas as pd
from scipy.io import mmread
from sklearn.decomposition import PCA

from bio_scvalue import fit_sketch


DIMENSIONS = {"pbmc3k_pca": (2, 5, 10, 20, 30, 50), "pbmc68k_pca": (2, 5, 10)}
BUDGETS = (32, 64, 128)
SMALL_50D_BUDGET = 16
MATCHED_DIMENSIONS = (2, 5, 10, 20, 50)
KEYS = ["protocol", "dataset", "D", "split", "budget", "algorithm"]
COLUMNS = KEYS + ["training_size", "native_k", "hausdorff", "macro_recall", "accuracy",
                  "rare_kept", "median_ms", "measurement_source", "status"]
SCVALUE_SEED = 20260


def normalize_counts(counts):
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if (totals <= 0).any():
        raise ValueError("Cannot normalize an empty expression profile")
    expression = counts.multiply(10000 / totals[:, None]).tocsr()
    expression.data = np.log1p(expression.data)
    return expression


def load_pbmc3k(path, protocol):
    data = anndata.read_h5ad(path)
    # Match the precision of Alexander's existing PCA export.
    prepared = np.asarray(data.obsm["X_pca"])
    coordinates = np.asarray([float(f"{value:.8g}") for value in prepared.ravel()]).reshape(prepared.shape)
    expression = None
    if protocol == "inductive":
        # The supplied .raw matrix stores log1p counts before PCA gene selection.
        counts = data.raw.X.astype(np.float64)
        counts.data = np.rint(np.expm1(counts.data))
        expression = normalize_counts(counts)
    return coordinates, data.obs["louvain"].to_numpy(), expression


def load_pbmc68k(archive, annotations):
    with tarfile.open(archive) as file:
        pca = pd.read_csv(file.extractfile("analysis_csv/pca/projection.csv"), dtype=str)
    barcodes = pca.iloc[:, 0].to_numpy()
    labels = pd.read_csv(annotations).set_index("barcode").celltype
    if not labels.index.is_unique or len(set(barcodes)) != len(barcodes) or not pd.Index(barcodes).isin(labels.index).all():
        raise ValueError("PBMC68k PCA barcodes do not match the cell-type annotation file")
    return pca.iloc[:, 1:].to_numpy(dtype=np.float64), labels.loc[barcodes].to_numpy(), barcodes


def load_pbmc68k_expression(archive, barcodes):
    with tarfile.open(archive) as file:
        members = {Path(member.name).name: member for member in file.getmembers() if member.isfile()}
        reference = pd.read_csv(file.extractfile(members["barcodes.tsv"]), sep="\t", header=None)[0]
        indices = pd.Index(reference).get_indexer(barcodes)
        if (indices < 0).any():
            # The published expression matrix can omit the single-library suffix.
            original = pd.Index(reference.str.removesuffix("-1"))
            indices = original.get_indexer(pd.Index(barcodes).str.removesuffix("-1"))
        if (indices < 0).any() or len(set(indices)) != len(indices):
            raise ValueError("Counts archive does not contain the requested PCA cohort")
        matrix = mmread(file.extractfile(members["matrix.mtx"])).tocsc()[:, indices].T.tocsr().astype(np.float64)
    return normalize_counts(matrix)


def coordinates_for_split(prepared, expression, train, dimensions, protocol):
    if protocol == "transductive":
        return prepared
    if expression is None:
        raise ValueError("Inductive PCA requires original expression values")
    # Fit one PCA basis per split. Every dimension uses a prefix of this basis.
    model = PCA(n_components=max(dimensions), svd_solver="arpack", random_state=42)
    model.fit(expression[train])
    return model.transform(expression)


def normalize_prefix(coordinates, dimension, fit_rows):
    prefix = coordinates[:, :dimension]
    reference = prefix if fit_rows is None else prefix[fit_rows]
    minimum = reference.min(axis=0)
    span = (reference.max(axis=0) - minimum).max()
    if not np.isfinite(prefix).all() or span <= 0:
        raise ValueError("Invalid PCA coordinates")
    return (prefix - minimum) / span


def scvalue_sketch(selector, coordinates, labels, k, seed, repeats):
    with contextlib.redirect_stdout(StringIO()):
        centers = fit_sketch(selector, coordinates, labels, k, seed)
        distinct = len(np.unique(centers))
        if len(centers) != k or distinct != k:
            return None, None, f"unsupported: returned {len(centers)} rows, {distinct} distinct"
        if ((centers < 0) | (centers >= len(coordinates))).any():
            raise ValueError("scValue returned an out-of-range training index")
        times = []
        for _ in range(repeats):
            start = perf_counter()
            repeated = fit_sketch(selector, coordinates, labels, k, seed)
            times.append(1000 * (perf_counter() - start))
            if not np.array_equal(centers, repeated):
                raise ValueError("scValue changed its sketch on a timing repeat")
    return centers.tolist(), float(np.median(times)), "ok"


def benchmark(args, selector):
    if args.dataset == "pbmc3k_pca":
        prepared, names, expression = load_pbmc3k(args.pbmc3k, args.protocol)
    else:
        prepared, names, barcodes = load_pbmc68k(args.pbmc68k_analysis, args.pbmc68k_labels)
        expression = (load_pbmc68k_expression(args.pbmc68k_counts, barcodes)
                      if args.protocol == "inductive" else None)
    labels, classes = pd.factorize(names, sort=False)
    rare = np.argsort(np.bincount(labels), kind="stable")[:2].tolist()
    dimensions = args.dimensions or DIMENSIONS[args.dataset]
    if not set(dimensions).issubset(DIMENSIONS[args.dataset]):
        raise ValueError("Requested dimension is outside the benchmark configuration")
    splits = args.splits or (10 if args.dataset == "pbmc3k_pca" else 5)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    completed = pd.read_csv(args.out) if args.out.exists() else None
    done = set(map(tuple, completed[KEYS].to_numpy())) if completed is not None else set()
    legacy = pd.read_csv("results/highd_bio_pca.csv")
    legacy = legacy[legacy.budget.isin(BUDGETS)]
    reuse_legacy = not args.fresh and args.protocol == "transductive" and args.dataset == "pbmc3k_pca"
    geometric_methods = set(legacy.algorithm)
    if not geometric_methods:
        raise ValueError("Missing saved PBMC3k results")

    with TemporaryDirectory(prefix="highd-bio-") as folder:
        job_path = Path(folder) / "job.json"
        job_path.write_text(json.dumps(dict(labels=labels.tolist(), classes=len(classes), splits=splits)))
        split_indices = json.loads(subprocess.check_output([args.binary, "bio-splits", job_path], text=True))
        for split, indices in enumerate(split_indices):
            train = np.asarray(indices["train"])
            budgets = list(dict.fromkeys([*BUDGETS, len(train) // 10]))
            pending = [dimension for dimension in dimensions if not all(
                (args.protocol, args.dataset, dimension, split, k, name) in done
                for k in budgets for name in geometric_methods | {"scValue"})]
            if not pending:
                continue
            pca = coordinates_for_split(prepared, expression, train, DIMENSIONS[args.dataset], args.protocol)
            for dimension in pending:
                points = normalize_prefix(pca, dimension, train if args.protocol == "inductive" else None)
                jobs, saved_rows, unsupported_rows = [], [], []
                for k in budgets:
                    prefix = (args.protocol, args.dataset, dimension, split, k)
                    if all((*prefix, name) in done for name in [*geometric_methods, "scValue"]):
                        continue
                    old = legacy[(legacy.D == dimension) & (legacy.split == split) & (legacy.budget == k)]
                    use_saved = reuse_legacy and set(old.algorithm) == geometric_methods
                    job = {"k": k, "run_geometric": not use_saved}
                    if use_saved:
                        saved_rows.append(old.assign(measurement_source="alexander_saved"))
                    if (*prefix, "scValue") not in done:
                        centers, runtime, status = scvalue_sketch(
                            selector, points[train], names[train], k, SCVALUE_SEED + split, args.repeats)
                        if centers is None:
                            unsupported_rows.append(dict(budget=k, algorithm="scValue", status=status))
                        else:
                            job.update(scvalue_centers=centers, scvalue_ms=runtime)
                    jobs.append(job)
                if not jobs:
                    continue
                job_path.write_text(json.dumps(dict(
                    coordinates=points.ravel().tolist(), dimension=dimension, labels=labels.tolist(),
                    classes=len(classes), rare=rare, **indices, split=split, repeats=args.repeats, budgets=jobs)))
                output = subprocess.check_output([args.binary, "bio-prepared", job_path], text=True)
                measured = pd.read_csv(StringIO(output)).assign(measurement_source="extension")
                sections = [measured, *saved_rows]
                if unsupported_rows:
                    sections.append(pd.DataFrame(unsupported_rows).assign(measurement_source="extension"))
                rows = pd.concat(sections, ignore_index=True).assign(
                    protocol=args.protocol, dataset=args.dataset, D=dimension, split=split,
                    training_size=len(train))
                rows["status"] = rows.get("status", pd.Series(index=rows.index, dtype=str)).fillna("ok")
                rows = rows.loc[[tuple(row) not in done for row in rows[KEYS].to_numpy()]]
                rows.reindex(columns=COLUMNS).to_csv(args.out, mode="a", header=not args.out.exists(), index=False)
                done.update(map(tuple, rows[KEYS].to_numpy()))
                print(args.protocol, args.dataset, f"D={dimension}", f"split={split}", flush=True)


def append_matched_results(args):
    pc_methods = subprocess.check_output([args.binary, "bio-pc-variants"], text=True).splitlines()
    geometric_methods = []
    if args.small_50d:
        legacy = pd.read_csv("results/highd_bio_pca.csv")
        geometric_methods = legacy.loc[legacy.budget.isin(BUDGETS), "algorithm"].unique().tolist()
    methods = [*pc_methods, *geometric_methods, "scValue"] if args.small_50d else pc_methods
    previous = pd.read_csv(args.out)
    if list(previous.columns) != COLUMNS or previous.duplicated(KEYS).any():
        raise ValueError("Combined benchmark CSV has a different schema or duplicate keys")
    existing = previous[previous.algorithm.isin(methods)]
    metrics = ["native_k", "hausdorff", "macro_recall", "accuracy", "rare_kept", "median_ms"]
    if (not existing.status.eq("ok").all() or not np.isfinite(existing[metrics]).all().all()
            or not existing.native_k.between(1, existing.budget).all()):
        raise ValueError("Found an invalid saved PC variant result")
    done = set(map(tuple, existing[KEYS].to_numpy()))
    dimensions = (50,) if args.small_50d else args.dimensions or MATCHED_DIMENSIONS
    budgets = (SMALL_50D_BUDGET,) if args.small_50d else BUDGETS
    splits = args.splits or 10
    if not set(dimensions).issubset(MATCHED_DIMENSIONS) or splits > 10:
        raise ValueError("PC variants use the original matched PBMC3k settings")
    pending = {}
    for split in range(splits):
        for dimension in dimensions:
            jobs = []
            for k in budgets:
                missing = [name for name in methods
                           if (args.protocol, args.dataset, dimension, split, k, name) not in done]
                if missing:
                    jobs.append((k, missing))
            if jobs:
                pending[split, dimension] = jobs
    count = sum(len(missing) for jobs in pending.values() for _, missing in jobs)
    print(f"{count} missing {'50D k=16' if args.small_50d else 'PC variant'} configurations", flush=True)
    if args.count_only or not pending:
        return

    if args.small_50d:
        sys.path.insert(0, str(args.source.resolve()))
        from scvalue import SCValue

    pca, names, _ = load_pbmc3k(args.pbmc3k, args.protocol)
    labels, classes = pd.factorize(names, sort=False)
    rare = np.argsort(np.bincount(labels), kind="stable")[:2].tolist()
    with TemporaryDirectory(prefix="highd-bio-") as folder:
        job_path = Path(folder) / "job.json"
        job_path.write_text(json.dumps(dict(labels=labels.tolist(), classes=len(classes), splits=splits)))
        split_indices = json.loads(subprocess.check_output([args.binary, "bio-splits", job_path], text=True))
        for (split, dimension), jobs in pending.items():
            points = normalize_prefix(pca, dimension, None)
            indices = split_indices[split]
            train = indices["train"]
            budget_jobs = []
            for k, missing in jobs:
                job = dict(k=k, pc_variants=[name for name in missing if name in pc_methods],
                           geometric_methods=[name for name in missing if name in geometric_methods])
                if "scValue" in missing:
                    centers, runtime, status = scvalue_sketch(
                        SCValue, points[train], names[train], k, SCVALUE_SEED + split, args.repeats)
                    if status != "ok":
                        raise ValueError(f"scValue at split={split}, k={k}: {status}")
                    job.update(scvalue_centers=centers, scvalue_ms=runtime)
                budget_jobs.append(job)
            job_path.write_text(json.dumps(dict(
                coordinates=points.ravel().tolist(), dimension=dimension, labels=labels.tolist(),
                classes=len(classes), rare=rare, **indices, split=split, repeats=args.repeats,
                budgets=budget_jobs)))
            output = subprocess.check_output([args.binary, "bio-prepared", job_path], text=True)
            rows = pd.read_csv(StringIO(output)).assign(
                protocol=args.protocol, dataset=args.dataset, D=dimension, split=split,
                training_size=len(train), measurement_source="small_50d" if args.small_50d else "pc_variants",
                status="ok")
            expected = {(k, name) for k, missing in jobs for name in missing}
            actual = list(rows[["budget", "algorithm"]].itertuples(index=False, name=None))
            if len(actual) != len(expected) or set(actual) != expected:
                raise ValueError(f"Invalid benchmark keys at split={split}, D={dimension}")
            if not np.isfinite(rows[metrics]).all().all() or not rows.native_k.between(1, rows.budget).all():
                raise ValueError(f"Invalid benchmark metrics at split={split}, D={dimension}")

            # Commit each batch atomically while preserving every original CSV byte.
            with NamedTemporaryFile(dir=args.out.parent, delete=False) as saved:
                temporary = Path(saved.name)
                try:
                    with args.out.open("rb") as previous_csv:
                        copyfileobj(previous_csv, saved)
                    saved.write(rows[COLUMNS].to_csv(index=False, header=False).encode())
                    saved.flush()
                    temporary.chmod(args.out.stat().st_mode & 0o777)
                    temporary.replace(args.out)
                finally:
                    temporary.unlink(missing_ok=True)
            print(f"PBMC3k D={dimension} split={split}: saved {len(rows)} rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", choices=DIMENSIONS, required=True)
    parser.add_argument("--protocol", choices=["transductive", "inductive"], default="transductive")
    parser.add_argument("--source", type=Path, help="official scValue checkout")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--binary", type=Path, default=Path("build/highd"))
    parser.add_argument("--pbmc3k", type=Path)
    parser.add_argument("--pbmc68k-analysis", type=Path)
    parser.add_argument("--pbmc68k-labels", type=Path)
    parser.add_argument("--pbmc68k-counts", type=Path)
    parser.add_argument("--splits", type=int)
    parser.add_argument("--dimensions", type=int, nargs="+")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--fresh", action="store_true", help="measure PBMC3k instead of reusing legacy rows")
    parser.add_argument("--pc-variants", action="store_true", help="append only new PC variants on matched PBMC3k")
    parser.add_argument("--small-50d", action="store_true", help="append missing PBMC3k 50D k=16 rows")
    parser.add_argument("--count-only", action="store_true", help="count configurations without running them")
    args = parser.parse_args()
    if args.repeats < 1 or (args.splits is not None and args.splits < 1):
        parser.error("splits and repeats must be positive")
    if args.dataset == "pbmc3k_pca" and not args.pbmc3k and not args.count_only:
        parser.error("--pbmc3k is required")
    if args.small_50d:
        if args.pc_variants or args.dimensions or (not args.source and not args.count_only):
            parser.error("--small-50d fixes the dimension and methods and requires --source when running")
    if args.pc_variants or args.small_50d:
        if args.dataset != "pbmc3k_pca" or args.protocol != "transductive" or args.fresh:
            parser.error("--pc-variants requires the saved transductive PBMC3k benchmark")
        append_matched_results(args)
        return
    if args.count_only or not args.source:
        parser.error("--count-only requires --pc-variants or --small-50d. Other runs require --source")
    if args.dataset == "pbmc68k_pca":
        if not args.pbmc68k_analysis or not args.pbmc68k_labels:
            parser.error("--pbmc68k-analysis and --pbmc68k-labels are required")
        if args.protocol == "inductive" and not args.pbmc68k_counts:
            parser.error("--pbmc68k-counts is required for inductive PCA")
    sys.path.insert(0, str(args.source.resolve()))
    from scvalue import SCValue
    benchmark(args, SCValue)


if __name__ == "__main__":
    main()
