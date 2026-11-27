"""Download the real point sets (and single-cell reference labels) into data/.

usa13509: TSPLIB, 13,509 US cities (Gaar and Sinnl report exact k-center optima on it).
pla85900: TSPLIB, 85,900-point VLSI layout.
pbmc3k_umap: 2D UMAP embedding of 2,638 blood cells + 8 reference cell types
  (10x Genomics PBMC 3k, cellxgene); needs `pip install anndata`.
pbmc68k_tsne: 10x Genomics' t-SNE of the fresh 68k PBMC dataset (40,000 cells
  in their analysis files).
zheng68k_tsne: Zheng et al. (2017) 68,579-cell PBMC t-SNE + 11 annotated cell types
  (10XGenomics/single-cell-3prime-paper), used as a held-out biological benchmark.
"""
import csv, io, tarfile, urllib.request
from pathlib import Path

DATA = Path("data")
DATA.mkdir(exist_ok=True)

def tsplib(name):
    url = f"https://raw.githubusercontent.com/mastqe/tsplib/master/{name}.tsp"  # TSPLIB mirror
    text = urllib.request.urlopen(url).read().decode()
    lines = text.split("NODE_COORD_SECTION")[1].split("EOF")[0].split("\n")
    with open(DATA / f"{name}.csv", "w") as f:
        for line in lines:
            parts = line.split()
            if len(parts) == 3:
                f.write(f"{parts[1]},{parts[2]}\n")

def pbmc68k():
    url = ("https://cf.10xgenomics.com/samples/cell-exp/1.1.0/fresh_68k_pbmc_donor_a/"
           "fresh_68k_pbmc_donor_a_analysis.tar.gz")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    tar = tarfile.open(fileobj=io.BytesIO(urllib.request.urlopen(req).read()))
    rows = tar.extractfile("analysis_csv/tsne/projection.csv").read().decode().splitlines()[1:]
    with open(DATA / "pbmc68k_tsne.csv", "w") as f:
        for row in rows:
            _, x, y = row.split(",")
            f.write(f"{x},{y}\n")
    pca_rows = tar.extractfile("analysis_csv/pca/projection.csv").read().decode().splitlines()[1:]
    with open(DATA / "pbmc68k_pca10.csv", "w") as f:
        for row in pca_rows:
            parts = row.split(",")
            f.write(",".join(parts[1:]) + "\n")

def pbmc3k():
    import anndata
    url = "https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad"
    path = DATA / "pbmc3k.h5ad"
    path.write_bytes(urllib.request.urlopen(url).read())
    ad = anndata.read_h5ad(path)
    umap = ad.obsm["X_umap"]
    pca = ad.obsm["X_pca"]
    barcodes = list(ad.obs_names)
    labels = list(ad.obs["louvain"].astype(str))
    with open(DATA / "pbmc3k_umap.csv", "w") as f, open(DATA / "pbmc3k_umap_labels.csv", "w", newline="") as fl:
        w = csv.writer(fl)
        w.writerow(["barcode", "x", "y", "celltype"])
        for bc, (x, y), lab in zip(barcodes, umap, labels):
            f.write(f"{x},{y}\n")
            w.writerow([bc, f"{x:.8g}", f"{y:.8g}", lab])
    with open(DATA / "pbmc3k_pca50_labels.csv", "w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["barcode", "celltype"] + [f"pc{i}" for i in range(pca.shape[1])])
        for bc, row, lab in zip(barcodes, pca, labels):
            w.writerow([bc, lab] + [f"{v:.8g}" for v in row])
    path.unlink()

def zheng68k():
    url = ("https://raw.githubusercontent.com/10XGenomics/single-cell-3prime-paper/master/"
           "pbmc68k_analysis/68k_pbmc_barcodes_annotation.tsv")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    lines = urllib.request.urlopen(req).read().decode().splitlines()
    with open(DATA / "zheng68k_tsne.csv", "w") as f, open(DATA / "zheng68k_tsne_labels.csv", "w", newline="") as fl:
        w = csv.writer(fl)
        w.writerow(["barcode", "x", "y", "celltype"])
        for line in lines[1:]:
            x, y, bc, lab = line.split("\t")
            f.write(f"{x},{y}\n")
            w.writerow([bc, x, y, lab])

if __name__ == "__main__":
    for name in ("usa13509", "pla85900", "brd14051", "d15112", "d18512", "rl11849"):
        tsplib(name)
    pbmc3k()
    pbmc68k()
    zheng68k()
