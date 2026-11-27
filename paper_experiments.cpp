// Targeted implementation-paper experiments addressing:
//   A. Kershner covering constant + Theorem 2 measured cell visits & fitted timing models
//   B. Mutually exclusive phase breakdown + Hopper vs grid-farthest bookkeeping overhead
//   C. Output-preserving strip-vs-grid rotation crossover, vertical-line Theta(nk) adversary,
//      and frozen O(1) backend selector evaluation on held-out geometries
//   D. Continuous decoy4 reversal, targeted CLUSTERFUCKS-W adversary (shortlist vs score oracle),
//      and unit-disk-graph MIS 5x packing gadget check
//   E. Untouched TSPLIB validation (brd14051, d15112, d18512, rl11849), 2-for-1 local-search
//      LP/ILP gap closure, fair hopper-best4, fixed-k Gonzalez top-up attribution, and
//      Theorem 3 exact margin threshold test with hypergeometric uniform-sampling baseline.
#include "algorithms.h"
#include "grid.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using namespace std;
using Clock = chrono::steady_clock;
static double ms(Clock::time_point t) { return chrono::duration<double, milli>(Clock::now() - t).count(); }

static uint32_t seedFor(const string& key) {
    uint32_t h = 2166136261u;
    for (unsigned char c : key) h = (h ^ c) * 16777619u;
    return h;
}

static void normalizePts(vector<Point>& pts) {
    if (pts.empty()) return;
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
    for (auto& p : pts) { x0 = min(x0, p.x); x1 = max(x1, p.x); y0 = min(y0, p.y); y1 = max(y1, p.y); }
    double s = max(x1 - x0, y1 - y0);
    if (s <= 0) return;
    for (auto& p : pts) { p.x = (p.x - x0) / s; p.y = (p.y - y0) / s; }
}

static vector<Point> loadCsv(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("cannot open " + path);
    vector<Point> pts;
    string line;
    while (getline(f, line)) {
        if (line.empty()) continue;
        auto c = line.find(',');
        if (c == string::npos) continue;
        pts.push_back({stod(line.substr(0, c)), stod(line.substr(c + 1))});
    }
    normalizePts(pts);
    return pts;
}

struct LabeledPts {
    vector<Point> pts;
    vector<int> labels;
    vector<string> names;
};

static LabeledPts loadLabeledCsv(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("cannot open " + path);
    LabeledPts out;
    string line;
    getline(f, line);
    map<string, int> ids;
    while (getline(f, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        string bc, xs, ys, lab;
        getline(ss, bc, ','); getline(ss, xs, ','); getline(ss, ys, ','); getline(ss, lab);
        if (!lab.empty() && lab.back() == '\r') lab.pop_back();
        if (!ids.count(lab)) { ids[lab] = (int)out.names.size(); out.names.push_back(lab); }
        out.pts.push_back({stod(xs), stod(ys)});
        out.labels.push_back(ids[lab]);
    }
    normalizePts(out.pts);
    return out;
}

static vector<Point> rotatePts(const vector<Point>& pts, double deg) {
    double a = deg * 3.14159265358979323846 / 180.0;
    double c = cos(a), s = sin(a);
    vector<Point> out;
    out.reserve(pts.size());
    for (auto& p : pts) out.push_back({c * p.x - s * p.y, s * p.x + c * p.y});
    return out;
}

// Fair 4-start Gonzalez/Hopper control (4 evenly spaced starts: 0, n/4, n/2, 3n/4).
static Result hopperBest4R(const vector<Point>& pts, double d) {
    int n = (int)pts.size();
    Result best;
    long long tot = 0;
    for (int r = 0; r < 4; ++r) {
        int s = (int)((long long)r * n / 4);
        Result cur = farthestFirstHopperR(pts, d, nullptr, s);
        tot += cur.dists;
        if (r == 0 || cur.centers.size() < best.centers.size()) best = std::move(cur);
    }
    best.dists = tot;
    return best;
}

// 4-orientation wrapper matching suite.cpp best4.
template <class Fn>
static Result best4R(const vector<Point>& pts, double d, Fn&& fn) {
    Result best;
    vector<Point> q = pts;
    long long tot = 0;
    for (int r = 0; r < 4; ++r) {
        Result cur = fn(q, d);
        tot += cur.dists;
        if (r == 0 || cur.centers.size() < best.centers.size()) best = std::move(cur);
        for (auto& p : q) p = {-p.y, p.x};
    }
    best.dists = tot;
    return best;
}

static double medianOf(vector<double> v) {
    sort(v.begin(), v.end());
    return (v[(v.size() - 1) / 2] + v[v.size() / 2]) / 2.0;
}

// Exact suite.cpp dataset generator (verbatim from suite.cpp so LP/ILP instances match bit-for-bit).
static vector<Point> suiteGrid9(double spacing, double start) {
    vector<Point> c;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) c.push_back({start + spacing * i, start + spacing * j});
    return c;
}

static vector<Point> suiteMixture(int n, mt19937& rng) {
    vector<Point> c;
    vector<double> w, s;
    for (int k = 0; k < 12; ++k) {
        c.push_back({0.1 + 0.8 * uniform01(rng), 0.1 + 0.8 * uniform01(rng)});
        w.push_back(0.2 + 3 * uniform01(rng));
        s.push_back(0.01 + 0.05 * uniform01(rng));
    }
    return generateMixture(n, c, w, s, rng);
}

static vector<Point> makeSuiteShape(const string& shape, int n, int seed) {
    if (shape == "pbmc3k_umap") return loadCsv("data/pbmc3k_umap.csv");
    if (shape == "usa13509") return loadCsv("data/usa13509.csv");
    mt19937 rng(1000003 * seed + n);
    auto grid = suiteGrid9(0.3, 0.2);
    const double PI = acos(-1.0);
    if (shape == "uniform") return generateUniform(n, rng);
    if (shape == "disks") return generateUniformDisks(n, grid, 0.08, rng);
    if (shape == "touching") return generateUniformDisks(n, suiteGrid9(0.16, 0.34), 0.08, rng);
    if (shape == "mixed-radii") return generateDisksMixedRadii(n, grid, {0.04, 0.06, 0.08, 0.10, 0.05, 0.07, 0.09, 0.03, 0.08}, rng);
    if (shape == "ellipses") return generateEllipses(n, grid, 0.10, 0.04, {0.0, 0.8, 1.6, 2.4, 0.4, 1.2, 2.0, 2.8, 0.6}, rng);
    if (shape == "gaussian") return generateGaussianClusters(n, grid, 0.04, rng);
    if (shape == "mixture") return suiteMixture(n, rng);
    if (shape == "outliers") {
        auto pts = suiteMixture(n - n / 10, rng);
        for (auto& p : generateUniform(n / 10, rng)) pts.push_back(p);
        return pts;
    }
    if (shape == "rings") {
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            Point c = grid[i % 9];
            double t = 2 * PI * uniform01(rng), r = 0.12 + 0.01 * normal01(rng);
            pts.push_back({c.x + r * cos(t), c.y + r * sin(t)});
        }
        return pts;
    }
    if (shape == "spirals") {
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            double u = uniform01(rng), t = 4 * PI * u + (i % 2) * PI, r = 0.05 + 0.4 * u;
            pts.push_back({0.5 + r * cos(t) + 0.005 * normal01(rng), 0.5 + r * sin(t) + 0.005 * normal01(rng)});
        }
        return pts;
    }
    if (shape == "decoy") {
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            Point c = grid[i % 9];
            if (uniform01(rng) < 0.3) {
                double t = 2 * PI * uniform01(rng), r = 0.05 * sqrt(uniform01(rng));
                pts.push_back({c.x + r * cos(t), c.y + r * sin(t)});
            } else {
                pts.push_back({c.x + 0.06 + 0.008 * normal01(rng), c.y + 0.008 * normal01(rng)});
            }
        }
        return pts;
    }
    if (shape == "ring-trap") {
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            Point c = grid[i % 9];
            double t = 2 * PI * uniform01(rng), r = 0.063 + 0.002 * normal01(rng);
            pts.push_back({c.x + r * cos(t), c.y + r * sin(t)});
        }
        return pts;
    }
    if (shape == "decoy4") {
        vector<Point> pts;
        double dx[4] = {1, -1, 0, 0}, dy[4] = {0, 0, 1, -1};
        for (int i = 0; i < n; ++i) {
            Point c = grid[i % 9];
            if (uniform01(rng) < 0.3) {
                double t = 2 * PI * uniform01(rng), r = 0.04 * sqrt(uniform01(rng));
                pts.push_back({c.x + r * cos(t), c.y + r * sin(t)});
            } else {
                int k = uniformInt(0, 3, rng);
                pts.push_back({c.x + 0.085 * dx[k] + 0.006 * normal01(rng), c.y + 0.085 * dy[k] + 0.006 * normal01(rng)});
            }
        }
        return pts;
    }
    throw runtime_error("unknown suite shape: " + shape);
}

// ----------------------------------------------------------------- Experiment A
static void runKershnerAndPacking() {
    cout << "[A] Kershner constant & Theorem 2 packing visits..." << endl;
    ofstream f("results/paper/kershner_packing.csv");
    f << setprecision(8)
      << "n,d,seed,algorithm,centers,kd2,dists_per_pt,max_cell_visits,mean_cell_visits,median_ms\n";

    for (int n : {10000, 30000, 100000, 300000}) {
        int nSeeds = n <= 30000 ? 3 : 1;
        int reps = n <= 30000 ? 5 : 3;
        for (int seed = 0; seed < nSeeds; ++seed) {
            mt19937 drng(seedFor("kershner:" + to_string(n) + ":" + to_string(seed)));
            auto pts = generateUniform(n, drng);
            for (double d : {0.06, 0.03, 0.015}) {
                auto logAlg = [&](const string& alg, bool checkSep, auto&& runClean, auto&& runDiag) {
                    DiagStats ds;
                    Result ref = runDiag(&ds);
                    if (!verifyCover(pts, ref.centers, d, checkSep))
                        throw runtime_error("INVALID cover in Kershner: " + alg);
                    vector<double> times;
                    for (int r = 0; r < reps; ++r) {
                        auto t0 = Clock::now();
                        runClean();
                        times.push_back(ms(t0));
                    }
                    double k = (double)ref.centers.size();
                    f << n << ',' << d << ',' << seed << ',' << alg << ',' << ref.centers.size() << ','
                      << (k * d * d) << ',' << (double)ref.dists / n << ','
                      << ds.maxCellVisits << ',' << ds.meanCellVisits << ',' << medianOf(times) << '\n';
                };

                logAlg("random", true,
                       [&] { mt19937 r(seedFor("kr:" + to_string(n) + ":" + to_string(seed))); return randomGreedyR(pts, d, r); },
                       [&](DiagStats*) { mt19937 r(seedFor("kr:" + to_string(n) + ":" + to_string(seed))); return randomGreedyR(pts, d, r); });
                logAlg("hopper", true,
                       [&] { return farthestFirstHopperR(pts, d); },
                       [&](DiagStats* ds) { return farthestFirstHopperR(pts, d, ds); });
                if ((double)n * n * d * d <= 1.2e8) {
                    logAlg("maxcov", true,
                           [&] { return gridMaxCoverageR(pts, d, false); },
                           [&](DiagStats*) { return gridMaxCoverageR(pts, d, false); });
                }
                logAlg("CLUSTERFUCKS-L", true,
                       [&] { return shiftSweepR(pts, d, 0.5 * d, false, false, 1.0); },
                       [&](DiagStats* ds) { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash, ds); });
                Result cHashRef;
                logAlg("centroid", true,
                       [&] { return sweepCentroidGridR(pts, d); },
                       [&](DiagStats* ds) { cHashRef = sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash, ds); return cHashRef; });
                logAlg("centroid-tree", true,
                       [&] { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree); },
                       [&](DiagStats* ds) {
                           auto r = sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree, ds);
                           if (r.centers != cHashRef.centers) throw runtime_error("centroid Tree != Hash!");
                           return r;
                       });
                Result wHashRef;
                logAlg("CLUSTERFUCKS-W", true,
                       [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); },
                       [&](DiagStats* ds) { wHashRef = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash, {}, ds); return wHashRef; });
                logAlg("CLUSTERFUCKS-W-tree", true,
                       [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree); },
                       [&](DiagStats* ds) {
                           auto r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree, {}, ds);
                           if (r.centers != wHashRef.centers) throw runtime_error("W Tree != Hash!");
                           return r;
                       });
                if (n <= 30000) {
                    logAlg("centroid+LS", false,
                           [&] { Result r = sweepCentroidGridR(pts, d); r.centers = localSearch2to1(pts, std::move(r.centers), d); return r; },
                           [&](DiagStats*) { Result r = sweepCentroidGridR(pts, d); r.centers = localSearch2to1(pts, std::move(r.centers), d); return r; });
                    logAlg("CLUSTERFUCKS-W+LS", false,
                           [&] { Result r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); r.centers = localSearch2to1(pts, std::move(r.centers), d); return r; },
                           [&](DiagStats*) { Result r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); r.centers = localSearch2to1(pts, std::move(r.centers), d); return r; });
                }
            }
        }
    }
}

// ----------------------------------------------------------------- Experiment B
static void runPhaseAndHopper() {
    cout << "[B] Mutually exclusive phase breakdown & Hopper overhead..." << endl;
    ofstream fp("results/paper/phase_breakdown.csv");
    fp << setprecision(8)
       << "dataset,n,d,algorithm,centers,clean_ms,sort_ms,grid_build_ms,enum_ms,score_ms,mark_ms,"
          "dists_per_pt,entries_per_pt,skipped_per_pt,max_cell_visits,mean_cell_visits\n";
    ofstream fh("results/paper/hopper_overhead.csv");
    fh << setprecision(8)
       << "dataset,n,d,algorithm,centers,clean_ms,dists_per_pt,point_dists_per_pt,center_checks_per_pt,"
          "heap_pushes_per_pt,heap_pops_per_pt,cell_moves_per_pt,entries_per_pt,grid_build_ms\n";

    mt19937 urng(seedFor("phase:uniform100k"));
    vector<pair<string, vector<Point>>> sets = {
        {"uniform100k", generateUniform(100000, urng)},
        {"pla85900", loadCsv("data/pla85900.csv")},
        {"pbmc68k_tsne", loadCsv("data/pbmc68k_tsne.csv")},
        {"zheng68k_tsne", loadCsv("data/zheng68k_tsne.csv")},
    };
    for (const auto& entry : sets) {
        const string& dsName = entry.first;
        const vector<Point>& pts = entry.second;
        int n = (int)pts.size();
        for (double d : {0.06, 0.015}) {
            auto logPhase = [&](const string& alg, auto&& runClean, auto&& runDiag) {
                DiagStats ds;
                Result ref = runDiag(&ds);
                vector<double> times;
                for (int r = 0; r < 5; ++r) { auto t0 = Clock::now(); runClean(); times.push_back(ms(t0)); }
                fp << dsName << ',' << n << ',' << d << ',' << alg << ',' << ref.centers.size() << ','
                   << medianOf(times) << ',' << ds.sortMs << ',' << ds.gridBuildMs << ','
                   << ds.enumMs << ',' << ds.scoreMs << ',' << ds.markMs << ','
                   << (double)ref.dists / n << ',' << (double)ds.entriesScanned / n << ','
                   << (double)ds.coveredSkipped / n << ',' << ds.maxCellVisits << ',' << ds.meanCellVisits << '\n';
            };
            logPhase("centroid-hash",
                     [&] { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash); },
                     [&](DiagStats* ds) { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash, ds); });
            logPhase("centroid-tree",
                     [&] { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree); },
                     [&](DiagStats* ds) { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree, ds); });
            logPhase("centroid-strip",
                     [&] { return sweepCentroidR(pts, d, 1.5); },
                     [&](DiagStats* ds) { return sweepCentroidR(pts, d, 1.5, ds); });
            logPhase("CLUSTERFUCKS-W-hash",
                     [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); },
                     [&](DiagStats* ds) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash, {}, ds); });
            logPhase("CLUSTERFUCKS-W-tree",
                     [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree); },
                     [&](DiagStats* ds) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree, {}, ds); });
            logPhase("CLUSTERFUCKS-L-grid",
                     [&] { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash); },
                     [&](DiagStats* ds) { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash, ds); });

            auto logHop = [&](const string& alg, auto&& runClean, auto&& runDiag) {
                DiagStats ds;
                Result ref = runDiag(&ds);
                vector<double> times;
                for (int r = 0; r < 5; ++r) { auto t0 = Clock::now(); runClean(); times.push_back(ms(t0)); }
                fh << dsName << ',' << n << ',' << d << ',' << alg << ',' << ref.centers.size() << ','
                   << medianOf(times) << ',' << (double)ref.dists / n << ','
                   << (double)ds.pointDists / n << ',' << (double)ds.centerChecks / n << ','
                   << (double)ds.heapPushes / n << ',' << (double)ds.heapPops / n << ','
                   << (double)ds.cellMoves / n << ',' << (double)ds.entriesScanned / n << ','
                   << ds.gridBuildMs << '\n';
            };
            logHop("hopper",
                   [&] { return farthestFirstHopperR(pts, d); },
                   [&](DiagStats* ds) { return farthestFirstHopperR(pts, d, ds); });
            logHop("farthest-grid",
                   [&] { return farthestFirstGridR(pts, d); },
                   [&](DiagStats* ds) { return farthestFirstGridR(pts, d, ds); });
            logHop("farthest-scan",
                   [&] { return farthestFirstR(pts, d); },
                   [&](DiagStats* ds) {
                       auto r = farthestFirstR(pts, d);
                       ds->pointDists = r.dists;
                       ds->entriesScanned = r.dists;
                       return r;
                   });
        }
    }
}

// ----------------------------------------------------------------- Experiment C
static void runCrossoverAndSelector() {
    cout << "[C] Strip-vs-grid rotation crossover, vertical adversary, & frozen selector..." << endl;
    ofstream fc("results/paper/strip_grid_crossover.csv");
    fc << setprecision(8)
       << "angle_deg,n,d,centers,strip_ms,grid_ms,auto_ms,auto_chose_grid,"
          "strip_entries_per_pt,grid_entries_per_pt,strip_skipped_per_pt,grid_skipped_per_pt,"
          "strip_dists_per_pt,grid_dists_per_pt,grid_build_ms\n";

    int n = 40000;
    double d = 0.03;
    mt19937 rng(seedFor("thin:40k"));
    vector<Point> base(n);
    for (int i = 0; i < n; ++i) base[i] = {uniform01(rng), uniform01(rng) / 30.0};

    for (double deg : {0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 75.0, 80.0, 85.0, 90.0}) {
        auto pts = rotatePts(base, deg);
        DiagStats dsStrip, dsGrid;
        auto rStrip = sweepCentroidR(pts, d, 1.5, &dsStrip);
        auto rGrid = sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash, &dsGrid);
        bool choseGrid = false;
        auto rAuto = sweepCentroidAutoR(pts, d, 1.5, &choseGrid);
        if (rStrip.centers != rGrid.centers || rAuto.centers != rGrid.centers)
            throw runtime_error("Strip/Grid/Auto mismatch at angle " + to_string(deg));
        vector<double> ts, tg, ta;
        for (int r = 0; r < 7; ++r) {
            auto t0 = Clock::now(); sweepCentroidR(pts, d, 1.5); ts.push_back(ms(t0));
            auto t1 = Clock::now(); sweepCentroidGridR(pts, d, 1.5); tg.push_back(ms(t1));
            auto t2 = Clock::now(); sweepCentroidAutoR(pts, d, 1.5); ta.push_back(ms(t2));
        }
        fc << deg << ',' << n << ',' << d << ',' << rGrid.centers.size() << ','
           << medianOf(ts) << ',' << medianOf(tg) << ',' << medianOf(ta) << ',' << (choseGrid ? 1 : 0) << ','
           << (double)dsStrip.entriesScanned / n << ',' << (double)dsGrid.entriesScanned / n << ','
           << (double)dsStrip.coveredSkipped / n << ',' << (double)dsGrid.coveredSkipped / n << ','
           << (double)rStrip.dists / n << ',' << (double)rGrid.dists / n << ',' << dsGrid.gridBuildMs << '\n';
    }

    // Vertical-line Theta(nk) runtime adversary for CLUSTERFUCKS-L & centroid
    ofstream fv("results/paper/vertical_adversary.csv");
    fv << setprecision(8)
       << "n,d,centers_L,L_strip_ms,L_grid_ms,centers_C,C_strip_ms,C_grid_ms\n";
    for (int nv : {2000, 5000, 10000, 20000, 40000}) {
        double dv = 0.01;
        mt19937 vrng(seedFor("vert:" + to_string(nv)));
        vector<Point> vpts(nv);
        for (int i = 0; i < nv; ++i) vpts[i] = {1e-4 * uniform01(vrng), uniform01(vrng)};
        auto rLs = shiftSweepR(vpts, dv, 0.5 * dv, false, false, 1.0);
        auto rLg = shiftSweepGridLR(vpts, dv, 0.5 * dv, 1.0, WGrid::Hash);
        auto rCs = sweepCentroidR(vpts, dv, 1.5);
        auto rCg = sweepCentroidGridR(vpts, dv, 1.5);
        if (rLs.centers != rLg.centers) throw runtime_error("L strip != grid on vertical adversary!");
        if (rCs.centers != rCg.centers) throw runtime_error("C strip != grid on vertical adversary!");
        vector<double> tls, tlg, tcs, tcg;
        for (int r = 0; r < 5; ++r) {
            auto t0 = Clock::now(); shiftSweepR(vpts, dv, 0.5 * dv, false, false, 1.0); tls.push_back(ms(t0));
            auto t1 = Clock::now(); shiftSweepGridLR(vpts, dv, 0.5 * dv, 1.0, WGrid::Hash); tlg.push_back(ms(t1));
            auto t2 = Clock::now(); sweepCentroidR(vpts, dv, 1.5); tcs.push_back(ms(t2));
            auto t3 = Clock::now(); sweepCentroidGridR(vpts, dv, 1.5); tcg.push_back(ms(t3));
        }
        fv << nv << ',' << dv << ',' << rLg.centers.size() << ',' << medianOf(tls) << ',' << medianOf(tlg)
           << ',' << rCg.centers.size() << ',' << medianOf(tcs) << ',' << medianOf(tcg) << '\n';
    }

    // Frozen selector held-out evaluation across diverse synthetic + untouched real geometries
    ofstream fs("results/paper/selector_eval.csv");
    fs << setprecision(8)
       << "instance,n,d,strip_ms,grid_ms,auto_ms,oracle_ms,chose_grid,oracle_is_grid,excess_pct\n";
    auto makeElong = [&](int m, double aspect, double deg, int seed) {
        mt19937 r(seedFor("sel:" + to_string(m) + ":" + to_string((int)aspect) + ":" + to_string((int)deg) + ":" + to_string(seed)));
        vector<Point> p(m);
        for (int i = 0; i < m; ++i) p[i] = {uniform01(r), uniform01(r) / aspect};
        return rotatePts(p, deg);
    };
    mt19937 ur2(seedFor("sel:uni50k"));
    vector<tuple<string, vector<Point>, double>> evalSets = {
        {"thin50_deg0", makeElong(30000, 50.0, 0.0, 1), 0.03},
        {"thin20_deg0", makeElong(30000, 20.0, 0.0, 2), 0.03},
        {"thin20_deg12", makeElong(30000, 20.0, 12.0, 3), 0.03},
        {"thin20_deg35", makeElong(30000, 20.0, 35.0, 4), 0.03},
        {"thin20_deg90", makeElong(30000, 20.0, 90.0, 5), 0.03},
        {"aspect5_deg0", makeElong(30000, 5.0, 0.0, 6), 0.03},
        {"uniform50k", generateUniform(50000, ur2), 0.04},
        {"usa13509", loadCsv("data/usa13509.csv"), 0.04},
        {"pla85900", loadCsv("data/pla85900.csv"), 0.04},
        {"pbmc68k_tsne", loadCsv("data/pbmc68k_tsne.csv"), 0.04},
        {"brd14051", loadCsv("data/brd14051.csv"), 0.04},
        {"d15112", loadCsv("data/d15112.csv"), 0.04},
        {"d18512", loadCsv("data/d18512.csv"), 0.04},
        {"rl11849", loadCsv("data/rl11849.csv"), 0.04},
    };
    for (auto& [name, pts, rad] : evalSets) {
        bool cg = false;
        auto ra = sweepCentroidAutoR(pts, rad, 1.5, &cg);
        auto rg = sweepCentroidGridR(pts, rad, 1.5);
        if (ra.centers != rg.centers) throw runtime_error("selector mismatch on " + name);
        vector<double> ts, tg, ta;
        for (int r = 0; r < 7; ++r) {
            auto t0 = Clock::now(); sweepCentroidR(pts, rad, 1.5); ts.push_back(ms(t0));
            auto t1 = Clock::now(); sweepCentroidGridR(pts, rad, 1.5); tg.push_back(ms(t1));
            auto t2 = Clock::now(); sweepCentroidAutoR(pts, rad, 1.5); ta.push_back(ms(t2));
        }
        double msS = medianOf(ts), msG = medianOf(tg), msA = medianOf(ta);
        double orc = min(msS, msG);
        fs << name << ',' << pts.size() << ',' << rad << ',' << msS << ',' << msG << ',' << msA << ','
           << orc << ',' << (cg ? 1 : 0) << ',' << (msG < msS ? 1 : 0) << ','
           << 100.0 * (msA - orc) / orc << '\n';
    }
}

// ----------------------------------------------------------------- Experiment D
// All-local-candidates oracle for CLUSTERFUCKS-W (evaluates EVERY uncovered point in B(p, d),
// rather than only the K=63 target shortlist) to separate shortlist omission from lambda bias.
static Result clusterfucksWOracle(const vector<Point>& pts, double d, double lambda) {
    Result res;
    int n = (int)pts.size();
    if (n == 0) return res;
    double d2 = d * d;
    Grid grid(pts, d);
    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int a, int b) {
        return tie(pts[a].x, pts[a].y, a) < tie(pts[b].x, pts[b].y, b);
    });
    auto less = [&](int i, int j) { return tie(pts[i].x, pts[i].y, i) < tie(pts[j].x, pts[j].y, j); };
    vector<char> covered(n, 0);
    vector<int> nearby, cands;
    vector<double> weights;
    int left = n, first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        nearby.clear(); cands.clear(); weights.clear();
        grid.near(pts[p], 2, [&](int i) {
            if (covered[i]) return;
            double dx = (pts[i].x - pts[p].x) / d, dy = (pts[i].y - pts[p].y) / d;
            if (dx * dx + dy * dy > 4.0 + 1e-12) return;
            nearby.push_back(i);
            weights.push_back(1.0 + lambda * max(0.0, 1.0 - dx));
            if (dist2(pts[i], pts[p]) <= d2) cands.push_back(i);
        });
        int center = p;
        double bestScore = -1.0;
        for (int i : cands) {
            double sc = 0.0;
            for (size_t j = 0; j < nearby.size(); ++j)
                if (dist2(pts[i], pts[nearby[j]]) <= d2) sc += weights[j];
            if (sc > bestScore + 1e-12 || (fabs(sc - bestScore) <= 1e-12 && less(i, center))) {
                bestScore = sc; center = i;
            }
        }
        res.centers.push_back(center);
        for (int j : nearby)
            if (dist2(pts[center], pts[j]) <= d2) { covered[j] = 1; --left; }
    }
    return res;
}

static void runAdversaries() {
    cout << "[D] Continuous decoy4 sweep, CLUSTERFUCKS-W adversary, & MIS packing check..." << endl;
    // D1: Continuous decoy4 sweep (vary decoy lobe mass ratio rho at fixed n=9000, d=0.10)
    // Each of 9 disjoint gadgets has 2-disk OPT: hub h=(0.50d, 0) covers anchor p=(0,0) and
    // both wings w_pm=(0.50d, ±0.95d); a second disk covers decoy lobe D=(1.42d, 0).
    // Trap candidate c_bad=(0.95d, 0) covers p and D, but misses both w_+ and w_- (dist=1.05d > d),
    // forcing 3 disks instead of 2 once decoy mass rho pulls centroid's mu past 0.725d.
    ofstream fd("results/paper/adversary_decoy.csv");
    fd << setprecision(6)
       << "rho,n,d,maxcov,centroid,CLUSTERFUCKS-W,CLUSTERFUCKS-L,hopper,centroid_vs_maxcov,W_vs_maxcov\n";
    int nDec = 9000;
    double dDec = 0.08;
    for (double rho : {0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0}) {
        mt19937 rng(seedFor("decoy_sweep:" + to_string((int)(rho * 100))));
        vector<Point> pts;
        pts.reserve(nDec);
        double wCore = 1.0, wWing = 1.0, wBad = 0.4, wDecoy = 2.0 * rho;
        double wTot = wCore + 1.0 + 2.0 * wWing + wBad + wDecoy;
        for (int i = 0; i < nDec; ++i) {
            int g = i % 9;
            double gx = 0.12 + 0.30 * (g % 3), gy = 0.14 + 0.30 * (g / 3);
            double u = uniform01(rng) * wTot;
            double dx = 0, dy = 0;
            if (u < wCore) { dx = 0.0; dy = 0.0; }
            else if (u < wCore + 1.0) { dx = 0.50 * dDec; dy = 0.0; }
            else if (u < wCore + 1.0 + wWing) { dx = 0.50 * dDec; dy = 0.94 * dDec; }
            else if (u < wCore + 1.0 + 2.0 * wWing) { dx = 0.50 * dDec; dy = -0.94 * dDec; }
            else if (u < wCore + 1.0 + 2.0 * wWing + wBad) { dx = 0.95 * dDec; dy = 0.0; }
            else { dx = 1.42 * dDec; dy = 0.0; }
            double a = 6.28318530717958647692 * uniform01(rng), r = 0.015 * dDec * sqrt(uniform01(rng));
            pts.push_back({gx + dx + r * cos(a), gy + dy + r * sin(a)});
        }
        int mc = (int)gridMaxCoverageR(pts, dDec, false).centers.size();
        int ct = (int)sweepCentroidGridR(pts, dDec).centers.size();
        int cw = (int)clusterfucksWR(pts, dDec, 63, 8.0, WGrid::Hash).centers.size();
        int cl = (int)shiftSweepR(pts, dDec, 0.5 * dDec, false, false, 1.0).centers.size();
        int ch = (int)farthestFirstHopperR(pts, dDec).centers.size();
        fd << rho << ',' << nDec << ',' << dDec << ',' << mc << ',' << ct << ',' << cw << ','
           << cl << ',' << ch << ',' << (double)ct / mc << ',' << (double)cw / mc << '\n';
    }

    // D2: Targeted adversary breaking CLUSTERFUCKS-W via lambda=8 left-weighting.
    // Each of 16 disjoint gadgets has 2-disk OPT:
    //   - c_right=(0.95d, 0) covers anchor p=(0,0), right lobe R=(1.92d, 0), and wings
    //     U_pm=(1.20d, ±0.92d) (dist=0.953d <= d; pairwise dists among R, U_+, U_- are all > 1.15d).
    //   - Left bait B=(0.05d, 0.95d) needs a second disk (OPT = 2 disks/gadget = 32 total).
    // Because R and U_pm have dx > 1.0 (weight 1.0 each) while B has dx = 0.05 (weight 1 + 8*0.95 = 8.6),
    // once bait_ratio = |B| / |R+U+U| exceeds ~0.12, lambda=8 picks B first and leaves R, U_+, U_-
    // all uncovered and > d apart -> 4 disks/gadget (64 total = 2.0x OPT & 2.0x maxcov)!
    ofstream fw("results/paper/adversary_w.csv");
    fw << setprecision(6)
       << "bait_ratio,n,d,maxcov,W_K63_L8,W_K63_L0,W_oracle_L8,W_oracle_L0,centroid,W_plus_LS\n";
    double dW = 0.05;
    for (double ratio : {0.03, 0.06, 0.10, 0.15, 0.25, 0.40, 0.65}) {
        mt19937 rng(seedFor("adv_w:" + to_string((int)(ratio * 100))));
        vector<Point> pts;
        int G = 16;
        for (int g = 0; g < G; ++g) {
            double gx = 0.05 + 0.23 * (g % 4), gy = 0.08 + 0.23 * (g / 4);
            pts.push_back({gx, gy});                        // anchor p
            pts.push_back({gx + 0.95 * dW, gy});            // hub c_right
            for (int k = 0; k < 10; ++k) {
                pts.push_back({gx + 1.92 * dW + 0.01 * dW * uniform01(rng), gy + 0.01 * dW * (uniform01(rng) - 0.5)});
                pts.push_back({gx + 1.20 * dW + 0.01 * dW * uniform01(rng), gy + 0.92 * dW + 0.01 * dW * (uniform01(rng) - 0.5)});
                pts.push_back({gx + 1.20 * dW + 0.01 * dW * uniform01(rng), gy - 0.92 * dW + 0.01 * dW * (uniform01(rng) - 0.5)});
            }
            int mBait = max(1, (int)round(30.0 * ratio));
            for (int k = 0; k < mBait; ++k)
                pts.push_back({gx + 0.05 * dW + 0.01 * dW * uniform01(rng), gy + 0.95 * dW + 0.01 * dW * (uniform01(rng) - 0.5)});
        }
        int mc = (int)gridMaxCoverageR(pts, dW, false).centers.size();
        auto rW8 = clusterfucksWR(pts, dW, 63, 8.0, WGrid::Hash);
        int w8 = (int)rW8.centers.size();
        int w0 = (int)clusterfucksWR(pts, dW, 63, 0.0, WGrid::Hash).centers.size();
        int ow8 = (int)clusterfucksWOracle(pts, dW, 8.0).centers.size();
        int ow0 = (int)clusterfucksWOracle(pts, dW, 0.0).centers.size();
        int ct = (int)sweepCentroidGridR(pts, dW).centers.size();
        int wls = (int)localSearch2to1(pts, rW8.centers, dW).size();
        fw << ratio << ',' << pts.size() << ',' << dW << ',' << mc << ',' << w8 << ',' << w0 << ','
           << ow8 << ',' << ow0 << ',' << ct << ',' << wls << '\n';
    }

    // D3: Unit-disk-graph MIS 5x packing check: single optimal disk B((0,0), d) with 5 pentagon
    // vertices at radius 0.92d (pairwise dist = 2*0.92*sin(36 deg) = 1.0815d > d) plus hub at (0,0).
    // OPT(d) = 1 (the hub at (0,0)). Can a sweep be forced to take 4 or 5 centers?
    ofstream fm("results/paper/mis_packing_check.csv");
    fm << "gadget,opt_d,random_max,hopper,CLUSTERFUCKS-L,centroid,CLUSTERFUCKS-W,centroid_LS\n";
    double dM = 1.0;
    auto runMisGadget = [&](const string& name, const vector<Point>& gpts) {
        int rMax = 0;
        for (int s = 0; s < 50; ++s) {
            mt19937 r(seedFor("mis:" + name + ":" + to_string(s)));
            rMax = max(rMax, (int)randomGreedyR(gpts, dM, r).centers.size());
        }
        int hop = (int)farthestFirstHopperR(gpts, dM).centers.size();
        int cl = (int)shiftSweepR(gpts, dM, 0.5 * dM, false, false, 1.0).centers.size();
        auto rC = sweepCentroidGridR(gpts, dM);
        int cw = (int)clusterfucksWR(gpts, dM, 63, 8.0, WGrid::Hash).centers.size();
        int cls = (int)localSearch2to1(gpts, rC.centers, dM).size();
        fm << name << ",1," << rMax << ',' << hop << ',' << cl << ',' << rC.centers.size() << ',' << cw << ',' << cls << '\n';
    };
    {
        // Bare 5-pentagon + hub (OPT = 1): all 5 vertices are > d apart.
        vector<Point> p5 = {{0.0, 0.0}};
        for (int k = 0; k < 5; ++k) {
            double a = 3.14159265358979323846 + k * 2.0 * 3.14159265358979323846 / 5.0;
            p5.push_back({0.95 * cos(a), 0.95 * sin(a)});
        }
        runMisGadget("pentagon_bare", p5);

        // Pentagon + heavy exterior decoys just outside each vertex (still covered by OPT=1?
        // No, keep all points strictly inside B((0,0), 1.0) so OPT(d) = 1!).
        // Cluster 25 points at each of the 5 vertices at radius 0.96, plus 1 hub at (0,0).
        vector<Point> p5w = {{0.0, 0.0}};
        mt19937 r(42);
        for (int k = 0; k < 5; ++k) {
            double a = 3.14159265358979323846 + k * 2.0 * 3.14159265358979323846 / 5.0;
            for (int j = 0; j < 25; ++j) {
                double rx = 0.95 * cos(a) + 0.02 * (uniform01(r) - 0.5);
                double ry = 0.95 * sin(a) + 0.02 * (uniform01(r) - 0.5);
                if (rx * rx + ry * ry <= 0.999) p5w.push_back({rx, ry});
            }
        }
        runMisGadget("pentagon_weighted_rim", p5w);
    }
}

// ----------------------------------------------------------------- Experiment E
static void runValidationLocalSearchAndAttribution() {
    cout << "[E1] Untouched TSPLIB validation (brd14051, d15112, d18512, rl11849)..." << endl;
    ofstream fv("results/paper/untouched_validation.csv");
    fv << setprecision(8)
       << "dataset,n,d,algorithm,centers,dists_per_pt,median_ms\n";
    for (const string& ds : {"brd14051", "d15112", "d18512", "rl11849"}) {
        auto pts = loadCsv("data/" + ds + ".csv");
        int n = (int)pts.size();
        for (double d : {0.03, 0.06, 0.12}) {
            auto run = [&](const string& alg, bool checkSep, auto&& fn) {
                Result ref = fn();
                if (!verifyCover(pts, ref.centers, d, checkSep))
                    throw runtime_error("INVALID untouched cover: " + ds + " " + alg);
                vector<double> times;
                int reps = (alg.find("best4") != string::npos || alg == "maxcov") ? 3 : 5;
                for (int r = 0; r < reps; ++r) { auto t0 = Clock::now(); fn(); times.push_back(ms(t0)); }
                fv << ds << ',' << n << ',' << d << ',' << alg << ',' << ref.centers.size() << ','
                   << (double)ref.dists / n << ',' << medianOf(times) << '\n';
            };
            run("random", true, [&] { mt19937 r(seedFor("uv:" + ds + ":" + to_string(d))); return randomGreedyR(pts, d, r); });
            run("hopper", true, [&] { return farthestFirstHopperR(pts, d); });
            run("hopper-best4", true, [&] { return hopperBest4R(pts, d); });
            if ((double)n * n * d * d <= 1.2e8)
                run("maxcov", true, [&] { return gridMaxCoverageR(pts, d, false); });
            run("CLUSTERFUCKS-L", true, [&] { return shiftSweepR(pts, d, 0.5 * d, false, false, 1.0); });
            run("centroid", true, [&] { return sweepCentroidGridR(pts, d); });
            run("centroid-best4", true, [&] { return best4R(pts, d, [](const auto& p, double rad) { return sweepCentroidGridR(p, rad); }); });
            run("centroid+LS", false, [&] {
                Result r = sweepCentroidGridR(pts, d);
                r.centers = localSearch2to1(pts, std::move(r.centers), d);
                return r;
            });
            run("CLUSTERFUCKS-W", true, [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); });
            run("CLUSTERFUCKS-W-best4", true, [&] { return best4R(pts, d, [](const auto& p, double rad) { return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash); }); });
            run("CLUSTERFUCKS-W+LS", false, [&] {
                Result r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash);
                r.centers = localSearch2to1(pts, std::move(r.centers), d);
                return r;
            });
        }
    }

    cout << "[E2] 2-for-1 local search & fair hopper-best4 on all 237 LP / 202 ILP instances..." << endl;
    ifstream flp("results/lp.csv");
    ofstream fls("results/paper/local_search_lp.csv");
    fls << setprecision(8)
        << "dataset,n,seed,d,lp,opt,algorithm,centers,lp_ratio,opt_ratio,swaps,ms\n";
    string line;
    getline(flp, line);  // header: dataset,n,seed,d,lp,opt,ms
    while (getline(flp, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        stringstream ss(line);
        string ds, ns, seeds, dsStr, lpStr, optStr;
        getline(ss, ds, ','); getline(ss, ns, ','); getline(ss, seeds, ',');
        getline(ss, dsStr, ','); getline(ss, lpStr, ','); getline(ss, optStr);
        while (!optStr.empty() && (optStr.back() == '\r' || optStr.back() == ' ')) optStr.pop_back();
        int n = stoi(ns), seed = stoi(seeds);
        double d = stod(dsStr), lp = stod(lpStr);
        bool hasOpt = !optStr.empty();
        double opt = hasOpt ? stod(optStr) : 0.0;
        auto pts = makeSuiteShape(ds, n, seed);

        auto logLP = [&](const string& alg, bool checkSep, auto&& fn) {
            int swaps = 0;
            auto t0 = Clock::now();
            auto ctrs = fn(&swaps);
            double el = ms(t0);
            if (!verifyCover(pts, ctrs, d, checkSep))
                throw runtime_error("INVALID LP cover: " + ds + " " + alg);
            if ((double)ctrs.size() < lp - 1e-3 || (hasOpt && (double)ctrs.size() < opt - 1e-6))
                throw runtime_error("IMPOSSIBLE LP/OPT ratio < 1: " + ds + " " + alg);
            fls << ds << ',' << n << ',' << seed << ',' << d << ',' << lp << ',' << (hasOpt ? optStr : "") << ','
                << alg << ',' << ctrs.size() << ',' << (double)ctrs.size() / lp << ','
                << (hasOpt ? to_string((double)ctrs.size() / opt) : "") << ',' << swaps << ',' << el << '\n';
        };
        logLP("hopper", true, [&](int*) { return farthestFirstHopperR(pts, d).centers; });
        logLP("hopper-best4", true, [&](int*) { return hopperBest4R(pts, d).centers; });
        auto cBase = sweepCentroidGridR(pts, d).centers;
        logLP("centroid", true, [&](int*) { return sweepCentroidGridR(pts, d).centers; });
        logLP("centroid+LS", false, [&](int* sw) { return localSearch2to1(pts, sweepCentroidGridR(pts, d).centers, d, sw); });
        logLP("centroid-best4", true, [&](int*) { return best4R(pts, d, [](const auto& p, double rad) { return sweepCentroidGridR(p, rad); }).centers; });
        logLP("centroid-best4+LS", false, [&](int* sw) {
            auto c = best4R(pts, d, [](const auto& p, double rad) { return sweepCentroidGridR(p, rad); }).centers;
            return localSearch2to1(pts, std::move(c), d, sw);
        });
        logLP("CLUSTERFUCKS-W", true, [&](int*) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers; });
        logLP("CLUSTERFUCKS-W+LS", false, [&](int* sw) { return localSearch2to1(pts, clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers, d, sw); });
        logLP("CLUSTERFUCKS-W-best4", true, [&](int*) { return best4R(pts, d, [](const auto& p, double rad) { return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash); }).centers; });
        logLP("CLUSTERFUCKS-W-best4+LS", false, [&](int* sw) {
            auto c = best4R(pts, d, [](const auto& p, double rad) { return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash); }).centers;
            return localSearch2to1(pts, std::move(c), d, sw);
        });
    }

    cout << "[E3] Fixed-k Gonzalez top-up attribution & Theorem 3 rare-type margin threshold..." << endl;
    ofstream ft("results/paper/topup_attribution.csv");
    ft << setprecision(8)
       << "dataset,split,budget,protocol,algorithm,native_k,added_k,radius_before_topup,radius_after_topup,macro_recall,median_ms\n";
    ofstream fr("results/paper/rare_threshold.csv");
    fr << setprecision(8)
       << "dataset,celltype,count,margin_rT,d,d_over_rT,algorithm,k_mean,preservation_rate,hypergeom_pred\n";

    auto eval1NN = [](const vector<Point>& tr, const vector<int>& trL,
                      const vector<Point>& te, const vector<int>& teL,
                      const vector<int>& ctrs, int nC) {
        vector<int> tot(nC, 0), hit(nC, 0);
        for (size_t i = 0; i < te.size(); ++i) {
            double best = 1e300; int bc = ctrs[0];
            for (int c : ctrs) { double e = dist2(te[i], tr[c]); if (e < best) { best = e; bc = c; } }
            ++tot[teL[i]];
            if (trL[bc] == teL[i]) ++hit[teL[i]];
        }
        double s = 0; int a = 0;
        for (int c = 0; c < nC; ++c) if (tot[c]) { s += (double)hit[c] / tot[c]; ++a; }
        return a ? s / a : 0.0;
    };

    // Hypergeometric probability that a uniform sample of size k without replacement hits a class of size m:
    // 1 - C(n - m, k) / C(n, k) = 1 - prod_{j=0}^{k-1} (n - m - j) / (n - j).
    auto hyperHit = [](int n, int m, int k) {
        if (k >= n - m + 1) return 1.0;
        double miss = 1.0;
        for (int j = 0; j < k; ++j) miss *= (double)(n - m - j) / (double)(n - j);
        return 1.0 - miss;
    };

    for (const auto& dsEntry : vector<pair<string, string>>{
             {"pbmc3k_umap", "data/pbmc3k_umap_labels.csv"},
             {"zheng68k_tsne", "data/zheng68k_tsne_labels.csv"}}) {
        const string& dsName = dsEntry.first;
        const string& path = dsEntry.second;
        auto data = loadLabeledCsv(path);
        int nAll = (int)data.pts.size(), nC = (int)data.names.size();

        // Top-up attribution over 5 stratified splits
        for (int split = 0; split < 5; ++split) {
            vector<vector<int>> byC(nC);
            for (int i = 0; i < nAll; ++i) byC[data.labels[i]].push_back(i);
            mt19937 srng(20260 + split);
            vector<int> trIdx, teIdx;
            for (auto& v : byC) {
                for (int i = (int)v.size() - 1; i > 0; --i) swap(v[i], v[uniformInt(0, i, srng)]);
                int tr = max(1, (int)floor(0.8 * v.size()));
                trIdx.insert(trIdx.end(), v.begin(), v.begin() + tr);
                teIdx.insert(teIdx.end(), v.begin() + tr, v.end());
            }
            mt19937 orng(78439 + split);
            for (int i = (int)trIdx.size() - 1; i > 0; --i) swap(trIdx[i], trIdx[uniformInt(0, i, orng)]);
            vector<Point> trP, teP; vector<int> trL, teL;
            for (int i : trIdx) { trP.push_back(data.pts[i]); trL.push_back(data.labels[i]); }
            for (int i : teIdx) { teP.push_back(data.pts[i]); teL.push_back(data.labels[i]); }

            auto runCoarse = [&](auto&& fn, int budget) {
                SweepWorkspace ws;
                vector<int> best;
                for (double d : {0.03, 0.06, 0.12}) {
                    auto c = fn(trP, d, SweepTrial{&ws, nullptr, budget, true}).centers;
                    if ((int)c.size() <= budget && c.size() > best.size()) best = std::move(c);
                }
                if (best.empty()) best = fn(trP, sqrt(2.0) + 1e-12, SweepTrial{&ws, nullptr, 0, true}).centers;
                return best;
            };
            auto runAdaptive = [&](auto&& fn, int budget) {
                SweepWorkspace ws;
                double lo = 0, hi = 0, d = 0.06;
                vector<int> best;
                auto tryD = [&](double rad) { return fn(trP, rad, SweepTrial{&ws, nullptr, budget, true}).centers; };
                auto c = tryD(d);
                if ((int)c.size() <= budget) {
                    best = std::move(c); hi = d;
                    while (d > 1e-4) {
                        d *= 0.5; c = tryD(d);
                        if ((int)c.size() <= budget) { best = std::move(c); hi = d; }
                        else { lo = d; break; }
                    }
                } else {
                    lo = d;
                    while (d < 1.5) {
                        d *= 2.0; c = tryD(d);
                        if ((int)c.size() <= budget) { best = std::move(c); hi = d; break; }
                        lo = d;
                    }
                }
                if (best.empty()) best = fn(trP, sqrt(2.0) + 1e-12, SweepTrial{&ws, nullptr, 0, true}).centers;
                else if (lo > 0 && (int)best.size() < budget) {
                    for (int s = 0; s < 3 && (int)best.size() < budget; ++s) {
                        double mid = sqrt(lo * hi); c = tryD(mid);
                        if ((int)c.size() <= budget) { best = std::move(c); hi = mid; }
                        else lo = mid;
                    }
                }
                return best;
            };

            for (int budget : {32, 64, 128}) {
                auto logAttr = [&](const string& proto, const string& alg, vector<int> nativeCtrs, double medMs) {
                    int nk = (int)nativeCtrs.size();
                    vector<int> origBefore;
                    for (int c : nativeCtrs) origBefore.push_back(trIdx[c]);
                    double rBefore = coverRadius(data.pts, origBefore);
                    vector<int> filled = nativeCtrs;
                    topUpIncremental(trP, filled, budget);
                    vector<int> origAfter;
                    for (int c : filled) origAfter.push_back(trIdx[c]);
                    double rAfter = coverRadius(data.pts, origAfter);
                    double rec = eval1NN(trP, trL, teP, teL, filled, nC);
                    ft << dsName << ',' << split << ',' << budget << ',' << proto << ',' << alg << ','
                       << nk << ',' << (budget - nk) << ',' << rBefore << ',' << rAfter << ',' << rec << ',' << medMs << '\n';
                };
                // Pure native Hopper
                {
                    vector<double> ts;
                    for (int r = 0; r < 3; ++r) { auto t0 = Clock::now(); hopperK(trP, budget); ts.push_back(ms(t0)); }
                    logAttr("native", "hopper", hopperK(trP, budget).centers, medianOf(ts));
                }
                auto runMethod = [&](const string& alg, auto&& fn) {
                    // Coarse
                    auto cC = runCoarse(fn, budget);
                    vector<double> tc;
                    for (int r = 0; r < 3; ++r) { auto t0 = Clock::now(); auto x = runCoarse(fn, budget); topUpIncremental(trP, x, budget); tc.push_back(ms(t0)); }
                    logAttr("coarse", alg, cC, medianOf(tc));
                    // Matched-native_k random + Gonzalez top-up control!
                    {
                        mt19937 rrng(seedFor("randctrl:" + dsName + ":" + to_string(split) + ":" + alg + ":" + to_string(budget)));
                        vector<int> perm(trP.size()); iota(perm.begin(), perm.end(), 0);
                        int nk = (int)cC.size();
                        for (int i = 0; i < nk; ++i) swap(perm[i], perm[uniformInt(i, (int)trP.size() - 1, rrng)]);
                        perm.resize(nk);
                        logAttr("coarse-rand-ctrl", alg + "-rand-seed", perm, 0.0);
                    }
                    // Adaptive
                    auto cA = runAdaptive(fn, budget);
                    vector<double> ta;
                    for (int r = 0; r < 3; ++r) { auto t0 = Clock::now(); auto x = runAdaptive(fn, budget); topUpIncremental(trP, x, budget); ta.push_back(ms(t0)); }
                    logAttr("adaptive", alg, cA, medianOf(ta));
                };
                runMethod("CLUSTERFUCKS-L", [](const auto& p, double rad, SweepTrial tr) {
                    return shiftSweepR(p, rad, 0.5 * rad, false, false, 1.0, tr);
                });
                runMethod("CLUSTERFUCKS-AM", [](const auto& p, double rad, SweepTrial tr) {
                    return clusterfucksAMR(p, rad, 2.0, 2.0 / 3.0, tr);
                });
                runMethod("centroid", [](const auto& p, double rad, SweepTrial tr) {
                    return sweepCentroidGridR(p, rad, 1.5, tr, WGrid::Hash);
                });
                runMethod("CLUSTERFUCKS-W", [](const auto& p, double rad, SweepTrial tr) {
                    return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash, tr);
                });
            }
        }

        // Theorem 3 rare-type margin threshold test (deepest interior margin r_T per cell type)
        vector<int> counts(nC, 0);
        vector<double> rT(nC, 0.0);
        for (int i = 0; i < nAll; ++i) ++counts[data.labels[i]];
        // Use a grid to compute exact nearest-other-type distance for every point in rare/all types.
        Grid gAll(data.pts, 0.05);
        for (int i = 0; i < nAll; ++i) {
            int yi = data.labels[i];
            double bestOther = 1e300;
            for (int ring = 1; ring <= 12 && bestOther == 1e300; ++ring) {
                gAll.near(data.pts[i], ring, [&](int j) {
                    if (data.labels[j] != yi) bestOther = min(bestOther, dist2(data.pts[i], data.pts[j]));
                });
            }
            if (bestOther == 1e300) {
                for (int j = 0; j < nAll; ++j)
                    if (data.labels[j] != yi) bestOther = min(bestOther, dist2(data.pts[i], data.pts[j]));
            }
            rT[yi] = max(rT[yi], sqrt(bestOther));
        }

        vector<double> dGrid = (dsName == "pbmc3k_umap")
            ? vector<double>{0.02, 0.04, 0.06, 0.09, 0.12, 0.16, 0.20, 0.25, 0.32}
            : vector<double>{0.015, 0.025, 0.04, 0.06, 0.09, 0.12, 0.18, 0.25};
        for (double d : dGrid) {
            auto cCent = sweepCentroidGridR(data.pts, d).centers;
            auto cW = clusterfucksWR(data.pts, d, 63, 8.0, WGrid::Hash).centers;
            auto cHop = farthestFirstHopperR(data.pts, d).centers;
            int kRef = (int)cCent.size();
            auto logType = [&](const string& alg, const vector<int>& ctrs, int trials) {
                for (int c = 0; c < nC; ++c) {
                    if (rT[c] <= 1e-6) continue;
                    double rate = 0.0;
                    if (trials == 1) {
                        for (int idx : ctrs) if (data.labels[idx] == c) { rate = 1.0; break; }
                    } else {
                        int hits = 0;
                        mt19937 r(seedFor("uth:" + dsName + ":" + to_string(c) + ":" + to_string(d)));
                        vector<int> perm(nAll); iota(perm.begin(), perm.end(), 0);
                        for (int t = 0; t < trials; ++t) {
                            bool ok = false;
                            for (int i = 0; i < kRef; ++i) {
                                int j = uniformInt(i, nAll - 1, r);
                                swap(perm[i], perm[j]);
                                if (data.labels[perm[i]] == c) ok = true;
                            }
                            if (ok) ++hits;
                        }
                        rate = (double)hits / trials;
                    }
                    fr << dsName << ',' << data.names[c] << ',' << counts[c] << ',' << rT[c] << ','
                       << d << ',' << d / rT[c] << ',' << alg << ','
                       << (trials == 1 ? (int)ctrs.size() : kRef) << ','
                       << rate << ',' << hyperHit(nAll, counts[c], kRef) << '\n';
                }
            };
            logType("centroid", cCent, 1);
            logType("CLUSTERFUCKS-W", cW, 1);
            logType("hopper", cHop, 1);
            logType("uniform-sample", {}, 200);
        }
    }
}

int main() {
    filesystem::create_directories("results/paper");
    prepareCLUSTERFUCKS_W(63);
    runKershnerAndPacking();
    runPhaseAndHopper();
    runCrossoverAndSelector();
    runAdversaries();
    runValidationLocalSearchAndAttribution();
    cout << "All paper experiments completed successfully!\n";
    return 0;
}
