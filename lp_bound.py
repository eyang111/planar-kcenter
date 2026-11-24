"""Lower bounds for the number of centers at radius d.

For each dataset dumped by `suite` (results/datasets/*.csv) and each d in
config.json, solve the set-cover LP (centers chosen from the input points) and,
within a short time limit, the integer program. LP <= OPT; the ILP is OPT when
it finishes. Writes results/lp.csv.
"""
import csv, json, re
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

cfg = json.load(open("config.json"))["suite"]
rows = []
for path in sorted(Path("results/datasets").glob("*.csv")):
    name, n, seed = re.match(r"(.+)_n(\d+)_s(\d+)", path.stem).groups()
    if int(seed) >= 3:   # three seeds per shape are enough for the bound
        continue
    pts = np.loadtxt(path, delimiter=",")
    tree = cKDTree(pts)
    for d in cfg["d"]:
        pairs = tree.query_pairs(d, output_type="ndarray")
        i = np.concatenate([pairs[:, 0], pairs[:, 1], np.arange(len(pts))])
        j = np.concatenate([pairs[:, 1], pairs[:, 0], np.arange(len(pts))])
        A = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(pts), len(pts))).tocsr()
        c = np.ones(len(pts))
        lp = linprog(c, A_ub=-A, b_ub=-np.ones(len(pts)), bounds=(0, 1), method="highs").fun
        ilp = milp(c, constraints=LinearConstraint(A, lb=1), integrality=np.ones(len(pts)),
                   bounds=Bounds(0, 1), options={"time_limit": 10})
        opt = round(ilp.fun) if ilp.status == 0 else ""
        rows.append([name, n, seed, d, f"{lp:.3f}", opt])
        print(name, n, seed, d, round(lp, 2), opt, flush=True)

with open("results/lp.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["dataset", "n", "seed", "d", "lp", "opt"])
    w.writerows(rows)
