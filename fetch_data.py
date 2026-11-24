"""Download the real point sets into data/ as x,y CSV files.

usa13509: TSPLIB, 13,509 US cities (Gaar and Sinnl report exact k-center optima on it).
pbmc3k_umap: 2D UMAP embedding of 2,700 blood cells (10x Genomics PBMC 3k,
as shipped with cellxgene); needs `pip install anndata`.
"""
import urllib.request
from pathlib import Path

DATA = Path("data")
DATA.mkdir(exist_ok=True)

def usa13509():
    url = "https://raw.githubusercontent.com/mastqe/tsplib/master/usa13509.tsp"  # TSPLIB mirror
    text = urllib.request.urlopen(url).read().decode()
    lines = text.split("NODE_COORD_SECTION")[1].split("EOF")[0].split("\n")
    with open(DATA / "usa13509.csv", "w") as f:
        for line in lines:
            parts = line.split()
            if len(parts) == 3:
                f.write(f"{parts[1]},{parts[2]}\n")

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
    usa13509()
    pbmc3k()
