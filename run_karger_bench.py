"""Comprehensive multi-seed bake-off across 7 Karger-grade hard-input families.

Families tested (all d = 1.0 unless noted, exact HiGHS ILP or closed-form OPT):
  F1: Overlapping planted cover + ambient uniform background clutter (s x beta)
  F2: Smoothed analysis (OPT-preserving Arm C & raw Arm R sigma-sweep on 4 adversaries)
  F3: Extreme multi-scale Zipf-tailed hierarchical clusters (Zipf exponent x radius band)
  F4: Non-convex curved filaments (3-arm spiral + bridges, MST+15% roads, 1D Renyi line)
  F5: Structural separation trap (Double-Star i(G)=2.5*OPT) & LP-gap Triangle (LP=0.75*OPT)
  F6: Feige-Kilian monotone adversary (OPT=16 fixed; directional + uniform + adaptive bait)
  F7: Closed-form domination lattices (20x20 grid d=1.2 OPT=92; king's d=1.7 OPT=49; rotated)

Writes results/paper/karger_bakeoff.csv and prints per-family summary tables.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import minimum_spanning_tree

DRIVER = Path("build/karger_bench_driver")
OUT_CSV = Path("results/paper/karger_bakeoff.csv")


def seed_for(key: str) -> int:
    return int(hashlib.blake2b(key.encode(), digest_size=4).hexdigest(), 16)


def solve_lp_ilp(pts: np.ndarray, d: float, time_limit: float = 30.0,
                 compute_i_opt: bool = False, skip_ilp: bool = False):
    n = len(pts)
    tree = cKDTree(pts)
    pairs = tree.query_pairs(d, output_type="ndarray")
    if len(pairs) > 0:
        row = np.concatenate([pairs[:, 0], pairs[:, 1], np.arange(n)])
        col = np.concatenate([pairs[:, 1], pairs[:, 0], np.arange(n)])
    else:
        row = np.arange(n)
        col = np.arange(n)
    A = coo_matrix((np.ones(len(row)), (row, col)), shape=(n, n)).tocsr()
    c = np.ones(n)
    t0 = time.perf_counter()
    lp_res = linprog(c, A_ub=-A, b_ub=-np.ones(n), bounds=(0, 1), method="highs")
    lp_val = float(lp_res.fun) if lp_res.success else float("nan")
    opt_val = None
    status = -1
    if not skip_ilp:
        ilp_res = milp(c, constraints=LinearConstraint(A, lb=1.0),
                       integrality=np.ones(n), bounds=Bounds(0, 1),
                       options={"time_limit": time_limit})
        status = int(ilp_res.status)
        if ilp_res.status == 0:
            opt_val = int(round(ilp_res.fun))
    i_opt = None
    if compute_i_opt and len(pairs) > 0:
        # Independent dominating set: x_u + x_v <= 1 for all edges (u, v)
        m_e = len(pairs)
        erow = np.concatenate([np.arange(m_e), np.arange(m_e)])
        ecol = np.concatenate([pairs[:, 0], pairs[:, 1]])
        E = coo_matrix((np.ones(2 * m_e), (erow, ecol)), shape=(m_e, n)).tocsr()
        res_i = milp(c, constraints=[LinearConstraint(A, lb=1.0), LinearConstraint(E, ub=1.0)],
                     integrality=np.ones(n), bounds=Bounds(0, 1),
                     options={"time_limit": time_limit})
        if res_i.status == 0:
            i_opt = int(round(res_i.fun))
    secs = time.perf_counter() - t0
    return lp_val, opt_val, i_opt, status, secs


def run_driver(pts: np.ndarray, d: float, trial: int) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as tf:
        path = tf.name
        np.savetxt(tf, pts, delimiter=",", fmt="%.12g")
    try:
        proc = subprocess.run([str(DRIVER), path, f"{d:.12g}", str(trial)],
                              capture_output=True, text=True, check=True)
        return json.loads(proc.stdout)
    finally:
        os.unlink(path)


# -------------------- Generators (all in units of d = 1.0) --------------------

def hex_centers(rows: int, cols: int, s: float, jitter: float, rng: np.random.Generator) -> np.ndarray:
    dy = s * math.sqrt(3.0) * 0.5
    pts = []
    for r in range(rows):
        for c in range(cols):
            x = (c + (0.5 if r % 2 else 0.0)) * s + rng.uniform(-jitter, jitter)
            y = r * dy + rng.uniform(-jitter, jitter)
            pts.append((x, y))
    arr = np.array(pts, dtype=float)
    arr -= arr.mean(axis=0)
    th = rng.uniform(0.0, 2.0 * math.pi)
    rot = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    return arr @ rot.T


def gen_f1_overlap_clutter(s: float, beta: float, rim_frac: float,
                           base_rng: np.random.Generator, clut_rng: np.random.Generator,
                           n: int = 1600, k_star: int = 16):
    side = int(round(math.sqrt(k_star)))
    centers = hex_centers(side, side, s, jitter=0.05, rng=base_rng)
    n_bg = int(round(beta * n))
    n_sig = n - n_bg
    per = n_sig // k_star
    pts = []
    for i in range(k_star):
        c = centers[i]
        pts.append(c)
        # 3 core points inside B(c, 0.15) so planted cover isn't a zero-measure needle
        for _ in range(3):
            r = 0.15 * math.sqrt(base_rng.random())
            a = base_rng.uniform(0, 2 * math.pi)
            pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
        rem = per - 4
        n_rim = int(round(rim_frac * rem))
        n_body = rem - n_rim
        for _ in range(n_body):
            r = 0.85 * math.sqrt(base_rng.random())
            a = base_rng.uniform(0, 2 * math.pi)
            pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
        for _ in range(n_rim):
            r = 0.85 * (0.85 + 0.15 * clut_rng.random())
            a = clut_rng.uniform(0, 2 * math.pi)
            pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
    if n_bg > 0:
        lo = centers.min(axis=0) - 1.0
        hi = centers.max(axis=0) + 1.0
        bg = clut_rng.uniform(lo, hi, size=(n_bg, 2))
        pts.extend(bg)
    arr = np.array(pts, dtype=float)
    clut_rng.shuffle(arr)
    exact_opt = k_star if (s > 2.15 and beta == 0.0) else None
    return arr, exact_opt


def gen_f2_base(base: str, rng: np.random.Generator):
    """Returns (pts, assigned_planted_centers_per_pt, pinned_mask, opt0).
    Uses the exact paper_experiments.cpp D1/D2/D3 coordinates so sigma=0 reproduces
    the claimed adversary ratios (3x on B2_decoy, 2x on B3_leftbait, 5x on B4_pentagon),
    and pins exact planted centers so Arm C strictly preserves OPT across all sigma.
    """
    pts, owners, pinned = [], [], []
    if base == "B1_expdisks":
        m, per, R = 5, 300, 1.0 / 1.2
        xs = [0.0]
        for i in range(m - 1):
            xs.append(xs[-1] + 5.0 * R * (2 ** i))
        for x0 in xs:
            c = np.array([x0, 0.0])
            pts.append(c); owners.append(c); pinned.append(True)
            for _ in range(per - 1):
                r = R * math.sqrt(rng.random())
                a = rng.uniform(0, 2 * math.pi)
                pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
                owners.append(c); pinned.append(False)
        return np.array(pts), np.array(owners), np.array(pinned, dtype=bool), m
    if base == "B2_decoy":
        # Exact D1 centroid decoy4 gadget (paper_experiments.cpp:708-722), rho=3.0, G=9 -> OPT=9, centroid=27 (3.0x)
        G = 9
        for g in range(G):
            o = np.array([(g % 3) * 4.5, (g // 3) * 4.5])
            hub = o + np.array([0.50, 0.00])
            # Pin exact planted hub so Arm C strictly preserves OPT = 9
            pts.append(hub); owners.append(hub); pinned.append(True)
            sites = [
                (o + np.array([0.00,  0.00]), 16),  # anchor p
                (hub,                         15),  # hub cluster
                (o + np.array([0.50,  0.94]), 16),  # top wing
                (o + np.array([0.50, -0.94]), 16),  # bottom wing
                (o + np.array([0.95,  0.00]),  7),  # c_bad trap candidate
                (o + np.array([1.42,  0.00]), 96),  # heavy decoy lobe (rho = 3.0)
            ]
            for pos, cnt in sites:
                for _ in range(cnt):
                    r = 0.012 * math.sqrt(rng.random())
                    a = rng.uniform(0, 2 * math.pi)
                    cand = pos + np.array([r * math.cos(a), r * math.sin(a)])
                    if np.linalg.norm(cand - hub) <= 0.995:
                        pts.append(cand); owners.append(hub); pinned.append(False)
        return np.array(pts), np.array(owners), np.array(pinned, dtype=bool), G
    if base == "B3_leftbait":
        # Exact D2 CLUSTERFUCKS-W lambda=8 left-bait gadget (paper_experiments.cpp:756-767),
        # G=16, m_bait=12 (ratio=0.40) -> OPT=32, CLUSTERFUCKS-W=64 (2.0x)
        G = 16
        for g in range(G):
            o = np.array([(g % 4) * 5.5, (g // 4) * 5.5])
            c_right = o + np.array([0.95, 0.00])
            c_bait = o + np.array([0.05, 0.95])
            # Pin exact planted centers (c_right, c_bait) so Arm C strictly preserves OPT = 32
            pts.append(c_right); owners.append(c_right); pinned.append(True)
            pts.append(c_bait);  owners.append(c_bait);  pinned.append(True)
            # Anchor p=(0,0) owned by c_right (dist 0.95)
            pts.append(o); owners.append(c_right); pinned.append(False)
            for _ in range(10):
                for base_p in (np.array([1.92, 0.00]), np.array([1.20, 0.92]), np.array([1.20, -0.92])):
                    cand = o + base_p + np.array([0.01 * rng.random(), 0.01 * (rng.random() - 0.5)])
                    pts.append(cand); owners.append(c_right); pinned.append(False)
            for _ in range(12):
                cand = c_bait + np.array([0.01 * rng.random(), 0.01 * (rng.random() - 0.5)])
                pts.append(cand); owners.append(c_bait); pinned.append(False)
        return np.array(pts), np.array(owners), np.array(pinned, dtype=bool), 2 * G
    if base == "B4_pentagon":
        # Exact D3 Marathe 5x pentagon weighted-rim gadget (paper_experiments.cpp:821-830),
        # G=16 -> OPT=16, centroid=80 (5.0x)
        G = 16
        for g in range(G):
            o = np.array([(g % 4) * 4.5, (g // 4) * 4.5])
            pts.append(o); owners.append(o); pinned.append(True)
            for k in range(5):
                ang = math.pi + 2.0 * math.pi * k / 5.0
                v = o + 0.95 * np.array([math.cos(ang), math.sin(ang)])
                for _ in range(25):
                    dx = 0.02 * (rng.random() - 0.5)
                    dy = 0.02 * (rng.random() - 0.5)
                    cand = v + np.array([dx, dy])
                    if np.linalg.norm(cand - o) <= 0.995:
                        pts.append(cand); owners.append(o); pinned.append(False)
        return np.array(pts), np.array(owners), np.array(pinned, dtype=bool), G
    raise ValueError(base)


def gen_f2_smoothed(base: str, arm: str, sigma: float,
                    base_rng: np.random.Generator, noise_rng: np.random.Generator):
    pts, owners, pinned, opt0 = gen_f2_base(base, base_rng)
    if sigma > 0.0:
        if arm == "raw":
            pts = pts + noise_rng.normal(0.0, sigma, size=pts.shape)
        elif arm == "opt_preserving":
            out = pts.copy()
            for i in range(len(pts)):
                if pinned[i]:
                    continue  # strictly keep planted center(s) fixed -> OPT <= opt0
                for _ in range(64):
                    cand = pts[i] + noise_rng.normal(0.0, sigma, size=2)
                    if np.linalg.norm(cand - owners[i]) <= 0.995:
                        out[i] = cand
                        break
            pts = out
        else:
            raise ValueError(arm)
    noise_rng.shuffle(pts)
    return pts, opt0


def gen_f3_zipf_hier(zipf_a: float, r_lo: float, r_hi: float, rng: np.random.Generator, n: int = 1600):
    K = 35
    ranks = np.arange(1, K + 1, dtype=float)
    w = ranks ** (-zipf_a)
    w /= w.sum()
    counts = np.maximum(2, rng.multinomial(n - 2 * K, w) + 2)
    radii = np.exp(rng.uniform(math.log(r_lo), math.log(r_hi), size=K))
    radii.sort()  # heaviest clusters are smallest/densest
    centers = rng.uniform(0.0, 28.0, size=(K, 2))
    pts = []
    for i in range(K):
        n_sub = 2 + int(rng.poisson(1.5))
        sub_w = rng.dirichlet(np.full(n_sub, 0.5))
        sub_counts = rng.multinomial(int(counts[i]), sub_w)
        for j in range(n_sub):
            sc = int(sub_counts[j])
            if sc == 0:
                continue
            sr = radii[i] * rng.uniform(0.35, 0.75)
            off_r = 0.65 * radii[i] * math.sqrt(rng.random())
            off_a = rng.uniform(0, 2 * math.pi)
            sub_c = centers[i] + np.array([off_r * math.cos(off_a), off_r * math.sin(off_a)])
            ang = rng.uniform(0, 2 * math.pi, size=sc)
            rad = sr * np.sqrt(rng.random(sc))
            pts.append(sub_c + np.column_stack([rad * np.cos(ang), rad * np.sin(ang)]))
    arr = np.vstack(pts)
    rng.shuffle(arr)
    return arr


def gen_f4_filament(kind: str, width: float, deg: float, rng: np.random.Generator):
    pts = []
    if kind == "spiral":
        n_arm = 650
        b = 2.5 * 3.0 / (2.0 * math.pi)
        for arm in range(3):
            base_a = 2.0 * math.pi * arm / 3.0
            ts = np.linspace(0.2, 4.0 * math.pi, n_arm)
            for t in ts:
                r = 1.0 + b * t + rng.uniform(-width, width)
                a = base_a + t
                pts.append((r * math.cos(a), r * math.sin(a)))
        # 6 radial bridges across voids
        for _ in range(6):
            a = rng.uniform(0, 2 * math.pi)
            r0 = rng.uniform(3.0, 11.0)
            for s in np.linspace(r0, r0 + 2.5, 14):
                pts.append((s * math.cos(a) + rng.normal(0, 0.05), s * math.sin(a) + rng.normal(0, 0.05)))
    elif kind == "roads":
        K = 35
        towns = rng.uniform(0.0, 24.0, size=(K, 2))
        D = np.linalg.norm(towns[:, None, :] - towns[None, :, :], axis=2)
        mst = minimum_spanning_tree(D).toarray()
        edges = [(i, j) for i in range(K) for j in range(K) if mst[i, j] > 0]
        # Add shortest 12% non-MST edges
        cand = sorted([(D[i, j], i, j) for i in range(K) for j in range(i + 1, K)
                       if mst[i, j] == 0 and mst[j, i] == 0])
        edges.extend([(i, j) for _, i, j in cand[:max(3, int(0.12 * len(edges)))]])
        lengths = np.array([D[i, j] for i, j in edges])
        n_road = 1200
        road_counts = rng.multinomial(n_road, lengths / lengths.sum())
        for (i, j), cnt in zip(edges, road_counts):
            if cnt == 0:
                continue
            p0, p1 = towns[i], towns[j]
            v = p1 - p0
            perp = np.array([-v[1], v[0]]) / (np.linalg.norm(v) + 1e-12)
            ts = rng.uniform(0, 1, size=int(cnt))
            off = rng.uniform(-width, width, size=int(cnt))
            seg = p0 + ts[:, None] * v + off[:, None] * perp
            pts.extend(seg)
        # Town disks
        w = np.arange(1, K + 1, dtype=float) ** (-1.2)
        w /= w.sum()
        tc = rng.multinomial(600, w)
        for i, cnt in enumerate(tc):
            ang = rng.uniform(0, 2 * math.pi, size=int(cnt))
            rad = 0.6 * np.sqrt(rng.random(int(cnt)))
            pts.extend(towns[i] + np.column_stack([rad * np.cos(ang), rad * np.sin(ang)]))
    elif kind == "renyi_line":
        # width encodes density per d here: 5, 20, or 80 pts/d on a 25d straight line
        dens = int(round(width))
        L = 25.0
        n_pts = int(dens * L)
        xs = rng.uniform(0.0, L, size=n_pts)
        ys = rng.uniform(-0.02, 0.02, size=n_pts)
        pts = np.column_stack([xs, ys])
    else:
        raise ValueError(kind)
    arr = np.array(pts, dtype=float)
    if deg != 0.0:
        th = math.radians(deg)
        rot = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        arr = arr @ rot.T
    rng.shuffle(arr)
    return arr


def gen_f5_gadget(kind: str, ratio_hl: float, bg_frac: float, rng: np.random.Generator):
    pts = []
    if kind == "5A_doublestar":
        G = 30  # OPT = 60, i(G) = 150 (= 2.5 * OPT)
        m_l = 4
        m_h = max(1, int(round(m_l * ratio_hl)))
        for g in range(G):
            ox, oy = (g % 6) * 5.2, (g // 6) * 5.2
            o = np.array([ox, oy])
            h1 = o
            h2 = o + np.array([0.90, 0.0])
            th_rot = rng.uniform(0, 2 * math.pi)
            R = np.array([[math.cos(th_rot), -math.sin(th_rot)], [math.sin(th_rot), math.cos(th_rot)]])
            def add_blob(p_local, cnt):
                c = o + R @ p_local
                for _ in range(cnt):
                    r = 0.008 * math.sqrt(rng.random())
                    a = rng.uniform(0, 2 * math.pi)
                    pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
            add_blob(np.array([0.0, 0.0]), m_h)
            add_blob(np.array([0.90, 0.0]), m_h)
            for deg in (-96, -32, 32, 96):
                rad = math.radians(deg)
                add_blob(np.array([0.90 + 0.98 * math.cos(rad), 0.98 * math.sin(rad)]), m_l)
                add_blob(np.array([-0.98 * math.cos(rad), 0.98 * math.sin(rad)]), m_l)
        exact_opt = 2 * G if bg_frac == 0.0 else None
        exact_i = 5 * G if bg_frac == 0.0 else None
    elif kind == "5B_triangle":
        G = 30  # OPT = 60, LP = 45 (LP/OPT = 0.750 identically)
        m_mid = 6
        m_cor = max(2, int(round(m_mid * ratio_hl)))
        side = 1.90
        h = side * math.sqrt(3.0) * 0.5
        raw_verts = [np.array([0.0, 0.0]), np.array([side, 0.0]), np.array([0.5 * side, h])]
        centroid = sum(raw_verts) / 3.0
        verts = [v - centroid for v in raw_verts]  # max radius ~1.097 around (0,0)
        mids = [0.5 * (verts[0] + verts[1]), 0.5 * (verts[1] + verts[2]), 0.5 * (verts[2] + verts[0])]
        for g in range(G):
            # Spacing 6.0 -> min inter-gadget gap >= 6.0 - 2*(1.10 + 0.01) = 3.78 > 2d (strictly isolated!)
            o = np.array([(g % 6) * 6.0, (g // 6) * 6.0])
            th_rot = rng.uniform(0, 2 * math.pi)
            R = np.array([[math.cos(th_rot), -math.sin(th_rot)], [math.sin(th_rot), math.cos(th_rot)]])
            for v in verts:
                c = o + R @ v
                for _ in range(m_cor):
                    r = 0.008 * math.sqrt(rng.random())
                    a = rng.uniform(0, 2 * math.pi)
                    pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
            for m in mids:
                c = o + R @ m
                for _ in range(m_mid):
                    r = 0.008 * math.sqrt(rng.random())
                    a = rng.uniform(0, 2 * math.pi)
                    pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
        exact_opt = None  # certify with HiGHS ILP (~0.02s) so OPT=60 & LP/OPT=0.750 are solver-verified
        exact_i = None
    else:
        raise ValueError(kind)
    arr = np.array(pts, dtype=float)
    if bg_frac > 0.0:
        n_bg = int(round(bg_frac * len(arr)))
        lo, hi = arr.min(axis=0) - 0.5, arr.max(axis=0) + 0.5
        arr = np.vstack([arr, rng.uniform(lo, hi, size=(n_bg, 2))])
    rng.shuffle(arr)
    return arr, exact_opt, exact_i


def gen_f6_monotone(adv_kind: str, rng: np.random.Generator, k_star: int = 16):
    # Clean planted base with s=2.25 (> 2) -> OPT=16 certified by >2d center packing!
    centers = hex_centers(4, 4, s=2.25, jitter=0.04, rng=rng)
    pts = []
    for c in centers:
        pts.append(c)
        for _ in range(3):
            r = 0.15 * math.sqrt(rng.random())
            a = rng.uniform(0, 2 * math.pi)
            pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
        for _ in range(96):
            r = 0.85 * math.sqrt(rng.random())
            a = rng.uniform(0, 2 * math.pi)
            pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
    # Add 25 points per disk STRICTLY inside B(c, 0.85d) -> OPT stays EXACTLY 16!
    for c in centers:
        if adv_kind == "base":
            continue
        if adv_kind == "A0_core":
            for _ in range(25):
                r = 0.08 * math.sqrt(rng.random())
                a = rng.uniform(0, 2 * math.pi)
                pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
        elif adv_kind in ("A1_left", "A1_right", "A1_up", "A1_rand"):
            ang_map = {"A1_left": math.pi, "A1_right": 0.0, "A1_up": 0.5 * math.pi}
            phi = ang_map[adv_kind] if adv_kind in ang_map else rng.uniform(0, 2 * math.pi)
            anchor = c + 0.68 * np.array([math.cos(phi), math.sin(phi)])
            for _ in range(25):
                r = 0.085 * math.sqrt(rng.random())
                a = rng.uniform(0, 2 * math.pi)
                pts.append(anchor + np.array([r * math.cos(a), r * math.sin(a)]))
        elif adv_kind == "A2_uniform":
            for _ in range(25):
                r = 0.85 * math.sqrt(rng.random())
                a = rng.uniform(0, 2 * math.pi)
                pts.append(c + np.array([r * math.cos(a), r * math.sin(a)]))
        else:
            raise ValueError(adv_kind)
    arr = np.array(pts, dtype=float)
    rng.shuffle(arr)
    return arr, k_star


def gen_f7_lattice(d_val: float, deg: float, jitter: float,
                   base_rng: np.random.Generator, shuf_rng: np.random.Generator, m: int = 20):
    xs, ys = np.meshgrid(np.arange(m, dtype=float), np.arange(m, dtype=float))
    arr = np.column_stack([xs.ravel(), ys.ravel()])
    if jitter > 0.0:
        arr = arr + base_rng.uniform(-jitter, jitter, size=arr.shape)
    if deg != 0.0:
        th = math.radians(deg)
        rot = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        arr = arr @ rot.T
    shuf_rng.shuffle(arr)
    # Closed-form OPT: grid graph (d=1.2) -> floor((m+2)^2/5)-4 = 92; king's (d=1.7) -> ceil(m/3)^2 = 49
    exact_opt = ((m + 2) ** 2 // 5 - 4) if d_val < 1.4 else (math.ceil(m / 3) ** 2)
    return arr, exact_opt


def eval_job(job: dict) -> list:
    fam = job["family"]
    setting = job["setting"]
    trial = job["trial"]
    d = job["d"]
    seed = seed_for(f"{fam}:{setting}:t{trial}")
    rng = np.random.default_rng(seed)

    exact_opt = None
    exact_i = None
    compute_i = False
    skip_ilp = False
    tl = 30.0

    if fam == "F1_overlap":
        base_rng = np.random.default_rng(seed_for(f"F1_base:s={job['s']}:t{trial}"))
        pts, exact_opt = gen_f1_overlap_clutter(job["s"], job["beta"], job["rim"], base_rng, rng)
        tl = 90.0
        if exact_opt is not None:
            skip_ilp = True
    elif fam == "F2_smoothed":
        base_rng = np.random.default_rng(seed_for(f"F2_base:{job['base']}:t{trial}"))
        pts, _ = gen_f2_smoothed(job["base"], job["arm"], job["sigma"], base_rng, rng)
    elif fam == "F3_zipf":
        pts = gen_f3_zipf_hier(job["a"], job["r_lo"], job["r_hi"], rng)
    elif fam == "F4_filament":
        pts = gen_f4_filament(job["kind"], job["width"], job["deg"], rng)
    elif fam == "F5_trap":
        pts, exact_opt, exact_i = gen_f5_gadget(job["kind"], job["ratio_hl"], job["bg"], rng)
        # Always solver-certify F5A (including exact i_opt=150 at bg=0) and F5B (OPT=60, LP=45) via HiGHS ILP
        skip_ilp = False
        compute_i = (job["kind"] == "5A_doublestar")
    elif fam == "F6_monotone":
        pts, exact_opt = gen_f6_monotone(job["adv"], rng)
        skip_ilp = True
    elif fam == "F7_lattice":
        base_rng = np.random.default_rng(seed_for(f"F7_base:d={d}:t{trial}"))
        pts, exact_opt = gen_f7_lattice(d, job["deg"], job["jitter"], base_rng, rng)
        # Solver-certify F7 closed-form OPT (92 grid / 49 king) directly via HiGHS ILP (~0.02s on n=400)
        skip_ilp = False
    else:
        raise ValueError(fam)

    lp_val, ilp_opt, ilp_i, status, ilp_secs = solve_lp_ilp(
        pts, d, time_limit=tl, compute_i_opt=compute_i, skip_ilp=skip_ilp
    )
    if exact_opt is not None and ilp_opt is not None and ilp_opt != exact_opt:
        raise RuntimeError(f"Solver OPT {ilp_opt} != analytical {exact_opt} on {fam}:{setting}:t{trial}")
    if exact_i is not None and ilp_i is not None and ilp_i != exact_i:
        raise RuntimeError(f"Solver i(G) {ilp_i} != analytical {exact_i} on {fam}:{setting}:t{trial}")
    opt = ilp_opt if ilp_opt is not None else exact_opt
    i_opt = ilp_i if ilp_i is not None else exact_i
    alg_res = run_driver(pts, d, trial)

    rows = []
    for alg, rec in alg_res.items():
        c = rec["centers"]
        ratio = (c / opt) if (opt and opt > 0) else ""
        rows.append([
            fam, setting, trial, seed, len(pts), d,
            f"{lp_val:.4f}", opt if opt is not None else "", i_opt if i_opt is not None else "",
            status, f"{ilp_secs:.3f}", alg, c, f"{ratio:.6f}" if ratio != "" else "", f"{rec['ms']:.4f}"
        ])
    return rows


def build_jobs(trials: int = 10) -> list:
    jobs = []
    # F1: Overlap sweep (beta=0) + Ambient clutter sweep (s=2.2, s=1.6)
    for s in (2.2, 1.9, 1.6, 1.4, 1.2):
        for t in range(trials):
            jobs.append({"family": "F1_overlap", "setting": f"s={s}_b=0_rim=0", "trial": t, "d": 1.0, "s": s, "beta": 0.0, "rim": 0.0})
    for s in (2.2, 1.6):
        for beta in (0.05, 0.10, 0.20):
            for t in range(trials):
                jobs.append({"family": "F1_overlap", "setting": f"s={s}_b={beta}_rim=0", "trial": t, "d": 1.0, "s": s, "beta": beta, "rim": 0.0})
    for s in (2.2, 1.6):
        for t in range(trials):
            jobs.append({"family": "F1_overlap", "setting": f"s={s}_b=0.1_rim=0.5", "trial": t, "d": 1.0, "s": s, "beta": 0.10, "rim": 0.5})

    # F2: Smoothed adversaries (Arm C opt-preserving across all 4 bases; Arm R on B1 & B3)
    for base in ("B1_expdisks", "B2_decoy", "B3_leftbait", "B4_pentagon"):
        for sigma in (0.0, 0.01, 0.03, 0.07, 0.15):
            for t in range(trials):
                jobs.append({"family": "F2_smoothed", "setting": f"{base}_C_sig={sigma}", "trial": t, "d": 1.0, "base": base, "arm": "opt_preserving", "sigma": sigma})
    for base in ("B1_expdisks", "B3_leftbait"):
        for sigma in (0.01, 0.03, 0.10):
            for t in range(trials):
                jobs.append({"family": "F2_smoothed", "setting": f"{base}_R_sig={sigma}", "trial": t, "d": 1.0, "base": base, "arm": "raw", "sigma": sigma})

    # F3: Zipf hierarchical clusters
    for a in (0.0, 1.2, 2.0):
        for bname, r_lo, r_hi in (("sub", 0.3, 1.0), ("crit", 1.0, 1.6), ("wide", 1.6, 4.0)):
            for t in range(trials):
                jobs.append({"family": "F3_zipf", "setting": f"a={a}_{bname}", "trial": t, "d": 1.0, "a": a, "r_lo": r_lo, "r_hi": r_hi})

    # F4: Curved filaments, roads, rotation, Renyi line
    for kind in ("spiral", "roads"):
        for w in (0.05, 0.35, 0.70):
            for t in range(trials):
                jobs.append({"family": "F4_filament", "setting": f"{kind}_w={w}_deg=0", "trial": t, "d": 1.0, "kind": kind, "width": w, "deg": 0.0})
    for deg in (22.5, 45.0, 67.5):
        for t in range(trials):
            jobs.append({"family": "F4_filament", "setting": f"roads_w=0.05_deg={deg}", "trial": t, "d": 1.0, "kind": "roads", "width": 0.05, "deg": deg})
    for dens in (5, 20, 80):
        for t in range(trials):
            jobs.append({"family": "F4_filament", "setting": f"renyi_dens={dens}", "trial": t, "d": 1.0, "kind": "renyi_line", "width": float(dens), "deg": 0.0})

    # F5: Separation trap (5A) and LP gap (5B)
    for ratio_hl in (0.5, 2.0):
        for bg in (0.0, 0.02):
            for t in range(trials):
                jobs.append({"family": "F5_trap", "setting": f"5A_hl={ratio_hl}_bg={bg}", "trial": t, "d": 1.0, "kind": "5A_doublestar", "ratio_hl": ratio_hl, "bg": bg})
    for ratio_hl in (1.0, 4.0):
        for t in range(trials):
            jobs.append({"family": "F5_trap", "setting": f"5B_cm={ratio_hl}", "trial": t, "d": 1.0, "kind": "5B_triangle", "ratio_hl": ratio_hl, "bg": 0.0})

    # F6: Monotone adversary (exact OPT = 16)
    for adv in ("base", "A0_core", "A1_left", "A1_right", "A1_up", "A1_rand", "A2_uniform"):
        for t in range(trials):
            jobs.append({"family": "F6_monotone", "setting": adv, "trial": t, "d": 1.0, "adv": adv})

    # F7: Closed-form domination lattices (20x20 grid d=1.2 & king's d=1.7)
    for d_val, lname in ((1.2, "grid"), (1.7, "king")):
        for deg in (0.0, 15.0, 30.0, 45.0):
            for t in range(trials):
                jobs.append({"family": "F7_lattice", "setting": f"{lname}_deg={deg}_jit=0.05", "trial": t, "d": d_val, "deg": deg, "jitter": 0.05})
    return jobs


def main():
    import sys
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    only_fams = None
    if len(sys.argv) == 3 and sys.argv[1] == "--families":
        only_fams = set(sys.argv[2].split(","))

    jobs = build_jobs(trials=10)
    if only_fams is not None:
        jobs = [j for j in jobs if j["family"] in only_fams]
    print(f"Running {len(jobs)} certified Karger hard-input instances...", flush=True)
    t0 = time.perf_counter()
    new_rows = []
    workers = max(1, min(8, (os.cpu_count() or 4) - 2))
    done = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(eval_job, j) for j in jobs]
        for fut in as_completed(futs):
            new_rows.extend(fut.result())
            done += 1
            if done % 60 == 0 or done == len(jobs):
                print(f"  completed {done}/{len(jobs)} ({time.perf_counter() - t0:.1f}s)", flush=True)

    header = ["family", "setting", "trial", "seed", "n", "d", "lp", "opt", "i_opt",
              "ilp_status", "ilp_secs", "algorithm", "centers", "ratio_to_opt", "ms"]
    all_rows = []
    if only_fams is not None and OUT_CSV.exists():
        with open(OUT_CSV, "r", newline="") as f:
            r = csv.reader(f)
            next(r, None)
            for row in r:
                if row and row[0] not in only_fams:
                    all_rows.append(row)
    all_rows.extend(new_rows)
    all_rows.sort(key=lambda r: (r[0], r[1], int(r[2]), r[11]))
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(all_rows)
    print(f"Wrote {len(all_rows)} rows to {OUT_CSV} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
