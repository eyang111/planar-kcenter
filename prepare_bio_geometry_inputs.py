"""Export the expanded biological cohorts as labeled planar benchmark inputs."""
import argparse
from collections import OrderedDict
from io import RawIOBase
from pathlib import Path
import re
from time import sleep

import numpy as np
import pandas as pd


def export(name, barcodes, coordinates, labels, output):
    if len(set(barcodes)) != len(barcodes) or not np.isfinite(coordinates).all():
        raise ValueError(f"Invalid coordinates or repeated barcode in {name}")
    if coordinates.shape != (len(barcodes), 2) or pd.isna(labels).any():
        raise ValueError(f"Invalid label or embedding shape in {name}")
    frame = pd.DataFrame(dict(barcode=barcodes, x=coordinates[:, 0],
                              y=coordinates[:, 1], celltype=labels))
    frame.to_csv(output / f"{name}_labels.csv", index=False)
    frame[["x", "y"]].to_csv(output / f"{name}.csv", header=False, index=False)
    print(f"{name}: {len(frame):,} cells, {frame.celltype.nunique()} labels", flush=True)


def umap(features):
    from umap import UMAP

    return UMAP(n_components=2, n_neighbors=15, min_dist=0.5, random_state=42,
                n_jobs=1).fit_transform(features)


def macparland(source, output):
    from sklearn.decomposition import PCA

    # GEO supplies processed expression values. Keep their existing normalization.
    matrix = source / "macparland_counts.csv.gz"
    columns = pd.read_csv(matrix, nrows=0).columns
    cells = columns[1:]
    gene_variance = np.empty(0)
    values = np.empty((0, len(cells)), dtype=np.float32)
    for chunk in pd.read_csv(matrix, usecols=cells, dtype=np.float32, chunksize=256):
        expression = chunk.to_numpy()
        gene_variance = np.r_[gene_variance, expression.var(axis=1)]
        values = np.concatenate([values, expression])
        highest = np.argsort(gene_variance, kind="stable")[-2000:]
        gene_variance, values = gene_variance[highest], values[highest]
    labels = pd.read_csv(source / "macparland_labels.tsv.gz", sep="\t").set_index("CellName")
    if set(cells) != set(labels.index):
        raise ValueError("MacParland expression/annotation IDs differ")
    pcs = PCA(n_components=30, svd_solver="randomized", random_state=42).fit_transform(values.T)
    export("macparland_umap", cells, umap(pcs), labels.loc[cells, "CellType"].to_numpy(), output)


def published(source, output):
    import anndata

    for name, file, label in (
        ("scgpt_pancreas_umap", "scgpt_test.h5ad", "Celltype"),
        ("endocrinogenesis_umap", "endocrinogenesis.h5ad", "clusters"),
    ):
        path = source / file
        if not path.exists():
            continue
        adata = anndata.read_h5ad(path, backed="r")
        export(name, adata.obs_names, adata.obsm["X_umap"], adata.obs[label].to_numpy(), output)
        adata.file.close()


class RemoteFile(RawIOBase):
    def __init__(self, url):
        self.url = url
        self.position = 0
        import requests

        self.session = requests.Session()
        with self.session.get(url, headers={"Range":"bytes=0-0"}, timeout=30, stream=True) as reply:
            if reply.status_code != 206:
                raise IOError(f"Range unavailable: {reply.status_code}")
            self.size = int(reply.headers["Content-Range"].split("/")[-1])
        self.cache = OrderedDict()
        self.received = 0

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = (0, self.position, self.size)[whence] + offset
        return self.position

    def readinto(self, buffer):
        data = self.read(len(buffer))
        buffer[:len(data)] = data
        return len(data)

    def read(self, size=-1):
        end = min(self.position + size, self.size) if size >= 0 else self.size
        result = bytearray()
        block_size = 1024 * 1024
        while self.position < end:
            start = self.position // block_size * block_size
            if start not in self.cache:
                limit = min(start + block_size, self.size) - 1
                for delay in (0, 5, 15):
                    sleep(delay)
                    reply = self.session.get(self.url, headers={"Range":f"bytes={start}-{limit}"}, timeout=30)
                    if reply.status_code not in (429, 500, 502, 503, 504):
                        break
                expected = f"bytes {start}-{limit}/"
                if (reply.status_code != 206 or not reply.headers.get("Content-Range", "").startswith(expected)
                        or len(reply.content) != limit - start + 1):
                    raise IOError(f"Unexpected range response {reply.status_code} {reply.headers.get('Content-Range')}")
                self.cache[start] = reply.content
                self.received += len(reply.content)
                if len(self.cache) > 48:
                    self.cache.popitem(last=False)
            self.cache.move_to_end(start)
            data = self.cache[start]
            length = min(end - self.position, len(data) - (self.position - start))
            result.extend(data[self.position-start:self.position-start+length])
            self.position += length
        return bytes(result)

def extract_zenodo(name, output):
    """Fetch only label fields and one representation, never the expression matrix."""
    import h5py

    url = f"https://zenodo.org/api/records/3966234/files/{name}.scran.h5ad/content"
    remote = RemoteFile(url)
    partial = output.with_suffix(".partial.h5")
    with h5py.File(remote, "r") as original, h5py.File(partial, "w") as small:
        obs = original["obs"]
        target_obs = small.create_group("obs")
        categories = target_obs.create_group("__categories")
        for field in ("index", "label", "phenoid"):
            if field in obs:
                original.copy(obs[field], target_obs)
                if field in obs["__categories"]:
                    original.copy(obs["__categories"][field], categories)

        embeddings = original["obsm"]
        if "X_umap" in embeddings:
            key = "X_umap"
        else:
            ranks = []
            for key in embeddings:
                params = re.search(r"n_pcs=(\d+)\.n_tops=(\d+)$", key)
                if params and "ercc=0" in key:
                    pcs, features = map(int, params.groups())
                    ranks.append((abs(pcs - 32), abs(features - 2000), "sum_factor=1" not in key,
                                  "assay=logcounts" not in key, key))
            key = min(ranks)[-1]
        original.copy(embeddings[key], small.create_group("obsm"))
    partial.replace(output)
    print(f"{name}: {remote.received:,} bytes retrieved", flush=True)
    remote.session.close()


def zenodo(source, output, fetch=False):
    import h5py

    for name, label in (("Zhengmix4uneq", "phenoid"), ("Zhengmix8uneq", "label"),
                        ("sc_celseq2", "label"), ("sc_celseq2_5cl", "label")):
        path = source / f"{name}.h5"
        if not path.exists() and fetch:
            extract_zenodo(name, path)
        with h5py.File(path) as data:
            coordinates = data["obsm"]
            key, = coordinates.keys()
            values = coordinates[key][:]
            if values.shape[1] != 2 or "umap" not in key.lower():
                values = umap(values)
            obs = data["obs"]
            codes = obs[label][:]
            if np.any(codes < 0):
                raise ValueError(f"Unlabeled cells in {name}")
            labels = obs["__categories"][label].asstr()[:][codes]
            export(f"{name.lower()}_umap", obs["index"].asstr()[:], values, labels, output)
            print(f"  source representation {key}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("group", choices=("macparland", "published", "zenodo"))
    parser.add_argument("--fetch-zenodo", action="store_true", help="retrieve only the necessary H5AD byte ranges")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.group == "zenodo":
        if args.fetch_zenodo:
            args.source.mkdir(parents=True, exist_ok=True)
        zenodo(args.source, args.output, args.fetch_zenodo)
    elif args.group == "macparland":
        macparland(args.source, args.output)
    else:
        published(args.source, args.output)


if __name__ == "__main__":
    main()
