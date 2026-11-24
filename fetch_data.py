"""Download the real point sets into data/ as x,y CSV files.

usa13509: TSPLIB, 13,509 US cities (Gaar and Sinnl report exact k-center optima on it).
pla85900: TSPLIB, 85,900-point VLSI layout.
pbmc3k_umap: 2D UMAP embedding of 2,638 blood cells (10x Genomics PBMC 3k,
as shipped with cellxgene); needs `pip install anndata`.
pbmc68k_tsne: 10x Genomics' t-SNE of the fresh 68k PBMC dataset (40,000 cells
in their analysis files).
"""
import io, tarfile, urllib.request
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

def pbmc3k():
    import anndata
    url = "https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad"
    path = DATA / "pbmc3k.h5ad"
    path.write_bytes(urllib.request.urlopen(url).read())
    umap = anndata.read_h5ad(path).obsm["X_umap"]
    with open(DATA / "pbmc3k_umap.csv", "w") as f:
        for x, y in umap:
            f.write(f"{x},{y}\n")
    path.unlink()

if __name__ == "__main__":
    tsplib("usa13509")
    tsplib("pla85900")
    pbmc3k()
    pbmc68k()
