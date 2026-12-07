// Targeted implementation-paper experiments addressing:
//   A. Kershner covering constant + Theorem 2 measured cell visits & fitted timing models
//   B. Mutually exclusive phase breakdown + Hopper vs grid-farthest bookkeeping overhead
//   C. Output-preserving strip-vs-grid rotation crossover, vertical-line Theta(nk) adversary,
//      and heuristic O(1) backend selector evaluation across 14 synthetic and real geometries
//   D. Continuous decoy4 reversal, targeted CLUSTERFUCKS-W adversary (shortlist vs score oracle),
//      and unit-disk-graph MIS 5x packing gadget check
//   E. Untouched TSPLIB validation (brd14051, d15112, d18512, rl11849), 2-for-1 local-search
//      LP/ILP gap closure, fair hopper-best4, fixed-k Gonzalez top-up attribution, and
//      Theorem 3 exact margin threshold test with hypergeometric uniform-sampling baseline.
#include "algorithms.h"
#include "algorithm_registry.h"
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
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using namespace std;
using Clock = chrono::steady_clock;
static double ms(Clock::time_point t) { return chrono::duration<double, milli>(Clock::now() - t).count(); }

static ofstream openOut(const string& path) {
    ofstream f(path);
    if (!f) throw runtime_error("cannot open output file: " + path);
    f.exceptions(ofstream::failbit | ofstream::badbit);
    return f;
}

static double iqrOf(vector<double> v) {
    sort(v.begin(), v.end());
    auto q = [&](double p) {
        double idx = p * (double)(v.size() - 1);
        size_t lo = (size_t)floor(idx), hi = (size_t)ceil(idx);
        return v[lo] + (idx - (double)lo) * (v[hi] - v[lo]);
    };
    return q(0.75) - q(0.25);
}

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
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        auto c = line.find(',');
        if (c == string::npos)
            throw runtime_error("malformed CSV row without comma in " + path + ": " + line);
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

// ----------------------------------------------------------------- Boundary & regression checks
static void runSanityChecks() {
    vector<Point> sample = {{0.0, 0.0}, {0.5, 0.0}};
    auto expectThrow = [](auto&& fn, const string& label) {
        bool threw = false;
        try { fn(); } catch (const invalid_argument&) { threw = true; }
        if (!threw) throw runtime_error("expected invalid_argument for: " + label);
    };
    double nanVal = numeric_limits<double>::quiet_NaN();
    double infVal = numeric_limits<double>::infinity();
    expectThrow([&] { Grid g(sample, 0.0); }, "Grid d=0");
    expectThrow([&] { Grid g(sample, -0.5); }, "Grid d<0");
    expectThrow([&] { Grid g(sample, nanVal); }, "Grid d=NaN");
    expectThrow([&] { shiftSweepGridLR(sample, 0.0, 0.5); }, "shiftSweepGridLR d=0");
    expectThrow([&] { shiftSweepGridLR(sample, 0.5, -0.1); }, "shiftSweepGridLR delta<0");
    expectThrow([&] { sweepCentroidGridR(sample, 0.0); }, "sweepCentroidGridR d=0");
    expectThrow([&] { sweepCentroidGridR(sample, 0.5, 0.5); }, "sweepCentroidGridR gather<1");
    expectThrow([&] { sweepCentroidGridR(sample, 0.5, infVal); }, "sweepCentroidGridR gather=inf");
    expectThrow([&] { sweepCentroidAutoR(sample, 0.0); }, "sweepCentroidAutoR d=0");
    expectThrow([&] { localSearch2to1(sample, {0}, 0.0); }, "localSearch2to1 d=0");
    expectThrow([&] { farthestFirstGridR(sample, -1.0); }, "farthestFirstGridR d<0");

    // Empty inputs return 0 centers cleanly.
    vector<Point> empty;
    if (!sweepCentroidGridR(empty, 0.1).centers.empty() ||
        !shiftSweepGridLR(empty, 0.1, 0.05).centers.empty() ||
        !sweepCentroidAutoR(empty, 0.1).centers.empty() ||
        !localSearch2to1(empty, {}, 0.1).empty())
        throw runtime_error("empty input sanity check failed");

    // Floating-point tie-break regression: strip (sorted sum) and grid (cell sum)
    // break this exact tie differently (0 vs 1) while both produce valid 1-covers.
    vector<Point> tiePts = {{0.3, 0.0}, {0.1, 0.0}, {0.3, 0.0}, {0.1, 0.0}};
    auto rStrip = sweepCentroidR(tiePts, 1.0);
    auto rGrid = sweepCentroidGridR(tiePts, 1.0);
    if (rStrip.centers.size() != 1 || rGrid.centers.size() != 1 ||
        rStrip.centers[0] != 0 || rGrid.centers[0] != 1 ||
        !verifyCover(tiePts, rStrip.centers, 1.0, true) ||
        !verifyCover(tiePts, rGrid.centers, 1.0, true))
        throw runtime_error("tie-break regression failed");
}

// ----------------------------------------------------------------- Experiment A
static void runKershnerAndPacking() {
    cout << "[A] Kershner constant & Theorem 2 packing visits..." << endl;
    ofstream f = openOut("results/paper/kershner_packing.csv");
    f << setprecision(8)
      << "n,d,seed,algorithm,centers,kd2,dists_per_pt,max_cell_visits,mean_cell_visits,median_ms\n";

    for (int n : {10000, 30000, 100000, 300000}) {
        int nSeedsMax = (n <= 100000) ? 3 : 1;
        int reps = n <= 30000 ? 5 : 3;
        vector<double> dList = (n == 300000)
            ? vector<double>{0.06, 0.04, 0.03, 0.02, 0.015}
            : vector<double>{0.06, 0.03, 0.015};
        for (int seed = 0; seed < nSeedsMax; ++seed) {
            mt19937 drng(seedFor("kershner:" + to_string(n) + ":" + to_string(seed)));
            auto pts = generateUniform(n, drng);
            for (double d : dList) {
                if (n == 100000 && seed > 0 && fabs(d - 0.03) > 1e-9) continue;
                auto logAlg = [&](const string& alg, bool checkSep, bool hasVisits, auto&& runClean, auto&& runDiag) {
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
                      << (k * d * d) << ',' << (double)ref.dists / n << ',';
                    if (hasVisits) f << ds.maxCellVisits << ',' << ds.meanCellVisits;
                    else f << ',';
                    f << ',' << medianOf(times) << '\n';
                };

                logAlg("random", true, false,
                       [&] { mt19937 r(seedFor("kr:" + to_string(n) + ":" + to_string(seed))); return randomGreedyR(pts, d, r); },
                       [&](DiagStats*) { mt19937 r(seedFor("kr:" + to_string(n) + ":" + to_string(seed))); return randomGreedyR(pts, d, r); });
                logAlg("hopper", true, false,
                       [&] { return farthestFirstHopperR(pts, d); },
                       [&](DiagStats* ds) { return farthestFirstHopperR(pts, d, ds); });
                if ((double)n * n * d * d <= 1.2e8) {
                    logAlg("maxcov", true, false,
                           [&] { return gridMaxCoverageR(pts, d, false); },
                           [&](DiagStats*) { return gridMaxCoverageR(pts, d, false); });
                }
                // Time and count CLUSTERFUCKS-L on the same grid-backed implementation.
                logAlg("CLUSTERFUCKS-L", true, true,
                       [&] { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash); },
                       [&](DiagStats* ds) { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash, ds); });
                Result cHashRef;
                logAlg("centroid", true, true,
                       [&] { return sweepCentroidGridR(pts, d); },
                       [&](DiagStats* ds) { cHashRef = sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash, ds); return cHashRef; });
                logAlg("centroid-tree", true, true,
                       [&] { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree); },
                       [&](DiagStats* ds) {
                           auto r = sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree, ds);
                           if (r.centers != cHashRef.centers) throw runtime_error("centroid Tree != Hash!");
                           return r;
                       });
                Result wHashRef;
                logAlg("CLUSTERFUCKS-W", true, true,
                       [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); },
                       [&](DiagStats* ds) { wHashRef = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash, {}, ds); return wHashRef; });
                logAlg("CLUSTERFUCKS-W-tree", true, true,
                       [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree); },
                       [&](DiagStats* ds) {
                           auto r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree, {}, ds);
                           if (r.centers != wHashRef.centers) throw runtime_error("W Tree != Hash!");
                           return r;
                       });
                if (n <= 30000) {
                    logAlg("centroid+LS", false, false,
                           [&] {
                               Result r = sweepCentroidGridR(pts, d);
                               long long lsd = 0;
                               r.centers = localSearch2to1(pts, std::move(r.centers), d, nullptr, &lsd);
                               r.dists += lsd;
                               return r;
                           },
                           [&](DiagStats*) {
                               Result r = sweepCentroidGridR(pts, d);
                               long long lsd = 0;
                               r.centers = localSearch2to1(pts, std::move(r.centers), d, nullptr, &lsd);
                               r.dists += lsd;
                               return r;
                           });
                    logAlg("CLUSTERFUCKS-W+LS", false, false,
                           [&] {
                               Result r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash);
                               long long lsd = 0;
                               r.centers = localSearch2to1(pts, std::move(r.centers), d, nullptr, &lsd);
                               r.dists += lsd;
                               return r;
                           },
                           [&](DiagStats*) {
                               Result r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash);
                               long long lsd = 0;
                               r.centers = localSearch2to1(pts, std::move(r.centers), d, nullptr, &lsd);
                               r.dists += lsd;
                               return r;
                           });
                }
            }
        }
    }
}

// ----------------------------------------------------------------- Experiment B
static void runPhaseAndHopper() {
    cout << "[B] Mutually exclusive phase breakdown & Hopper overhead..." << endl;
    ofstream fp = openOut("results/paper/phase_breakdown.csv");
    fp << setprecision(8)
       << "dataset,n,d,algorithm,centers,clean_ms,phase_sum_ms,sort_ms,grid_build_ms,enum_ms,score_ms,mark_ms,"
          "dists_per_pt,entries_per_pt,skipped_per_pt,max_cell_visits,mean_cell_visits\n";
    ofstream fh = openOut("results/paper/hopper_overhead.csv");
    fh << setprecision(8)
       << "dataset,n,d,algorithm,centers,clean_ms,dists_per_pt,point_dists_per_pt,center_checks_per_pt,"
          "heap_pushes_per_pt,heap_pops_per_pt,cell_moves_per_pt,entries_per_pt,grid_build_ms\n";

    // Match suite.cpp's exact uniform 100k seed (100000) so distance counts compare on the exact same points.
    mt19937 urng(100000);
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
            auto logPhase = [&](const string& alg, bool hasVisits, auto&& runClean, auto&& runDiag) {
                DiagStats ds;
                Result ref = runDiag(&ds);
                if (!verifyCover(pts, ref.centers, d, true))
                    throw runtime_error("INVALID cover in phase breakdown: " + dsName + " " + alg);
                vector<double> times;
                for (int r = 0; r < 5; ++r) { auto t0 = Clock::now(); runClean(); times.push_back(ms(t0)); }
                double phaseSum = ds.sortMs + ds.gridBuildMs + ds.enumMs + ds.scoreMs + ds.markMs;
                fp << dsName << ',' << n << ',' << d << ',' << alg << ',' << ref.centers.size() << ','
                   << medianOf(times) << ',' << phaseSum << ',' << ds.sortMs << ',' << ds.gridBuildMs << ','
                   << ds.enumMs << ',' << ds.scoreMs << ',' << ds.markMs << ','
                   << (double)ref.dists / n << ',' << (double)ds.entriesScanned / n << ','
                   << (double)ds.coveredSkipped / n << ',';
                if (hasVisits) fp << ds.maxCellVisits << ',' << ds.meanCellVisits;
                else fp << ',';
                fp << '\n';
            };
            logPhase("centroid-hash", true,
                     [&] { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash); },
                     [&](DiagStats* ds) { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash, ds); });
            logPhase("centroid-tree", true,
                     [&] { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree); },
                     [&](DiagStats* ds) { return sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Tree, ds); });
            logPhase("centroid-strip", false,
                     [&] { return sweepCentroidR(pts, d, 1.5); },
                     [&](DiagStats* ds) { return sweepCentroidR(pts, d, 1.5, ds); });
            logPhase("CLUSTERFUCKS-W-hash", true,
                     [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); },
                     [&](DiagStats* ds) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash, {}, ds); });
            logPhase("CLUSTERFUCKS-W-tree", true,
                     [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree); },
                     [&](DiagStats* ds) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Tree, {}, ds); });
            logPhase("CLUSTERFUCKS-L-grid", true,
                     [&] { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash); },
                     [&](DiagStats* ds) { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash, ds); });

            auto logHop = [&](const string& alg, auto&& runClean, auto&& runDiag) {
                DiagStats ds;
                Result ref = runDiag(&ds);
                if (!verifyCover(pts, ref.centers, d, true))
                    throw runtime_error("INVALID cover in hopper overhead: " + dsName + " " + alg);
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
    cout << "[C] Strip-vs-grid rotation crossover, vertical adversary, & heuristic selector..." << endl;
    ofstream fc = openOut("results/paper/strip_grid_crossover.csv");
    fc << setprecision(8)
       << "angle_deg,n,d,centers,strip_ms,grid_ms,auto_ms,auto_chose_grid,"
          "strip_entries_per_pt,grid_entries_per_pt,strip_skipped_per_pt,grid_skipped_per_pt,"
          "strip_dists_per_pt,grid_dists_per_pt,grid_build_ms\n";

    int n = 40000;
    double d = 0.03;
    mt19937 rng(seedFor("thin:40k"));
    vector<Point> base(n);
    for (int i = 0; i < n; ++i) base[i] = {uniform01(rng), uniform01(rng) / 30.0};

    // Counterbalanced 3-way timing: 1 shared warm-up + 9 repetitions cycling through
    // all 3 cyclic orders (0,1,2), (1,2,0), (2,0,1) three times.
    auto time3Balanced = [&](auto&& f0, auto&& f1, auto&& f2,
                             vector<double>& t0v, vector<double>& t1v, vector<double>& t2v) {
        f0(); f1(); f2();  // shared warm-up
        const int orders[3][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}};
        for (int rep = 0; rep < 9; ++rep) {
            for (int k = 0; k < 3; ++k) {
                int w = orders[rep % 3][k];
                auto ts = Clock::now();
                if (w == 0) { f0(); t0v.push_back(ms(ts)); }
                else if (w == 1) { f1(); t1v.push_back(ms(ts)); }
                else { f2(); t2v.push_back(ms(ts)); }
            }
        }
    };

    for (double deg : {0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 75.0, 80.0, 85.0, 90.0}) {
        auto pts = rotatePts(base, deg);
        DiagStats dsStrip, dsGrid;
        auto rStrip = sweepCentroidR(pts, d, 1.5, &dsStrip);
        auto rGrid = sweepCentroidGridR(pts, d, 1.5, {}, WGrid::Hash, &dsGrid);
        bool choseGrid = false;
        auto rAuto = sweepCentroidAutoR(pts, d, 1.5, &choseGrid);
        if (!verifyCover(pts, rGrid.centers, d, true) ||
            rStrip.centers != rGrid.centers || rAuto.centers != rGrid.centers)
            throw runtime_error("Strip/Grid/Auto mismatch at angle " + to_string(deg));
        vector<double> ts, tg, ta;
        time3Balanced([&] { sweepCentroidR(pts, d, 1.5); },
                      [&] { sweepCentroidGridR(pts, d, 1.5); },
                      [&] { sweepCentroidAutoR(pts, d, 1.5); }, ts, tg, ta);
        fc << deg << ',' << n << ',' << d << ',' << rGrid.centers.size() << ','
           << medianOf(ts) << ',' << medianOf(tg) << ',' << medianOf(ta) << ',' << (choseGrid ? 1 : 0) << ','
           << (double)dsStrip.entriesScanned / n << ',' << (double)dsGrid.entriesScanned / n << ','
           << (double)dsStrip.coveredSkipped / n << ',' << (double)dsGrid.coveredSkipped / n << ','
           << (double)rStrip.dists / n << ',' << (double)rGrid.dists / n << ',' << dsGrid.gridBuildMs << '\n';
    }

    // Vertical-line Theta(nk) runtime adversary for CLUSTERFUCKS-L & centroid:
    // Hold n = 20,000 fixed and sweep d across ~77x range in k (13 to ~1,000) so strip's
    // linear-in-k Theta(nk) blowup separates directly from grid's flat O(n log n) scaling.
    ofstream fv = openOut("results/paper/vertical_adversary.csv");
    fv << setprecision(8)
       << "n,d,centers_L,L_strip_ms,L_grid_ms,centers_C,C_strip_ms,C_grid_ms\n";
    int nv = 20000;
    mt19937 vrng(seedFor("vert_k:20000"));
    vector<Point> vpts(nv);
    for (int i = 0; i < nv; ++i) vpts[i] = {1e-5 * uniform01(vrng), uniform01(vrng)};
    for (double dv : {0.06, 0.03, 0.015, 0.008, 0.004, 0.002, 0.001, 0.0007}) {
        auto rLs = shiftSweepR(vpts, dv, 0.5 * dv, false, false, 1.0);
        auto rLg = shiftSweepGridLR(vpts, dv, 0.5 * dv, 1.0, WGrid::Hash);
        auto rCs = sweepCentroidR(vpts, dv, 1.5);
        auto rCg = sweepCentroidGridR(vpts, dv, 1.5);
        if (!verifyCover(vpts, rLg.centers, dv, true) || rLs.centers != rLg.centers)
            throw runtime_error("L strip != grid on vertical adversary!");
        if (!verifyCover(vpts, rCg.centers, dv, true) || rCs.centers != rCg.centers)
            throw runtime_error("C strip != grid on vertical adversary!");
        vector<double> tls, tlg, tcs, tcg;
        for (int rep = 0; rep < 8; ++rep) {
            for (int k = 0; k < 4; ++k) {
                int w = (rep + k) % 4;
                auto ts = Clock::now();
                if (w == 0) { shiftSweepR(vpts, dv, 0.5 * dv, false, false, 1.0); tls.push_back(ms(ts)); }
                else if (w == 1) { shiftSweepGridLR(vpts, dv, 0.5 * dv, 1.0, WGrid::Hash); tlg.push_back(ms(ts)); }
                else if (w == 2) { sweepCentroidR(vpts, dv, 1.5); tcs.push_back(ms(ts)); }
                else { sweepCentroidGridR(vpts, dv, 1.5); tcg.push_back(ms(ts)); }
            }
        }
        fv << nv << ',' << dv << ',' << rLg.centers.size() << ',' << medianOf(tls) << ',' << medianOf(tlg)
           << ',' << rCg.centers.size() << ',' << medianOf(tcs) << ',' << medianOf(tcg) << '\n';
    }

    // Heuristic selector evaluation across 14 synthetic and real geometries
    ofstream fs = openOut("results/paper/selector_eval.csv");
    fs << setprecision(8)
       << "instance,n,d,strip_centers,grid_centers,strip_ms,grid_ms,auto_ms,oracle_ms,"
          "strip_iqr_ms,grid_iqr_ms,auto_iqr_ms,chose_grid,oracle_is_grid,excess_pct,same_count,all3_exact_match\n";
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
    for (const auto& entry : evalSets) {
        const string& name = get<0>(entry);
        const vector<Point>& pts = get<1>(entry);
        double rad = get<2>(entry);
        bool cg = false;
        auto rs = sweepCentroidR(pts, rad, 1.5);
        auto rg = sweepCentroidGridR(pts, rad, 1.5);
        auto ra = sweepCentroidAutoR(pts, rad, 1.5, &cg);
        if (!verifyCover(pts, rs.centers, rad, true) || !verifyCover(pts, rg.centers, rad, true) ||
            !verifyCover(pts, ra.centers, rad, true))
            throw runtime_error("INVALID cover in selector_eval on " + name);
        if (ra.centers != (cg ? rg.centers : rs.centers))
            throw runtime_error("selector did not match chosen backend on " + name);
        bool sameCount = (rs.centers.size() == rg.centers.size());
        bool all3 = (rs.centers == rg.centers && ra.centers == rg.centers);
        vector<double> ts, tg, ta;
        time3Balanced([&] { sweepCentroidR(pts, rad, 1.5); },
                      [&] { sweepCentroidGridR(pts, rad, 1.5); },
                      [&] { sweepCentroidAutoR(pts, rad, 1.5); }, ts, tg, ta);
        double msS = medianOf(ts), msG = medianOf(tg), msA = medianOf(ta);
        double orc = min(msS, msG);
        fs << name << ',' << pts.size() << ',' << rad << ',' << rs.centers.size() << ',' << rg.centers.size() << ','
           << msS << ',' << msG << ',' << msA << ',' << orc << ','
           << iqrOf(ts) << ',' << iqrOf(tg) << ',' << iqrOf(ta) << ','
           << (cg ? 1 : 0) << ',' << (msG < msS ? 1 : 0) << ','
           << 100.0 * (msA - orc) / orc << ',' << (sameCount ? 1 : 0) << ',' << (all3 ? 1 : 0) << '\n';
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
    // D1: Continuous decoy4 sweep (vary decoy lobe mass ratio rho at fixed n=9000, d=0.08).
    // Each of 9 disjoint gadgets has 1-disk OPT = 9 total: hub h=(0.50d, 0) covers anchor
    // p=(0,0), both wings w_pm=(0.50d, ±0.94d), bad candidate c_bad=(0.95d, 0), and decoy
    // lobe D=(1.42d, 0) (dist 0.92d <= d). Once decoy mass rho pulls centroid's mu past 0.725d,
    // centroid picks c_bad=(0.95d, 0), which misses both wings (dist=1.042d > d, 1.88d apart)
    // and forces 3 disks per gadget (27 total = 3.0x OPT).
    ofstream fd = openOut("results/paper/adversary_decoy.csv");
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
        auto rMc = gridMaxCoverageR(pts, dDec, false);
        auto rCt = sweepCentroidGridR(pts, dDec);
        auto rCw = clusterfucksWR(pts, dDec, 63, 8.0, WGrid::Hash);
        auto rCl = shiftSweepR(pts, dDec, 0.5 * dDec, false, false, 1.0);
        auto rCh = farthestFirstHopperR(pts, dDec);
        if (!verifyCover(pts, rMc.centers, dDec, true) || !verifyCover(pts, rCt.centers, dDec, true) ||
            !verifyCover(pts, rCw.centers, dDec, true) || !verifyCover(pts, rCl.centers, dDec, true) ||
            !verifyCover(pts, rCh.centers, dDec, true))
            throw runtime_error("INVALID cover in decoy sweep");
        int mc = (int)rMc.centers.size(), ct = (int)rCt.centers.size(), cw = (int)rCw.centers.size(),
            cl = (int)rCl.centers.size(), ch = (int)rCh.centers.size();
        fd << rho << ',' << nDec << ',' << dDec << ',' << mc << ',' << ct << ',' << cw << ','
           << cl << ',' << ch << ',' << (double)ct / mc << ',' << (double)cw / mc << '\n';
    }

    // D2: Targeted adversary breaking CLUSTERFUCKS-W via lambda=8 left-weighting.
    // Each of 16 disjoint gadgets has 2-disk OPT (32 total):
    //   - c_right=(0.95d, 0) covers anchor p=(0,0), right lobe R=(1.92d, 0), and wings
    //     U_pm=(1.20d, ±0.92d) (dist=0.953d <= d; pairwise dists among R, U_+, U_- are all > 1.15d).
    //   - Left bait B=(0.05d, 0.95d) needs a second disk (OPT = 2 disks/gadget = 32 total).
    // Because R and U_pm have dx > 1.0 (weight 1.0 each) while B has dx = 0.05 (weight 1 + 8*0.95 = 8.6),
    // once m_bait / 30 exceeds ~0.12 (first hit at m_bait = 5, actual_ratio = 5/30 = 0.167), lambda=8
    // picks B first and leaves R, U_+, U_- all uncovered and > d apart -> 4 disks/gadget (64 = 2.0x OPT).
    ofstream fw = openOut("results/paper/adversary_w.csv");
    fw << setprecision(6)
       << "bait_ratio,m_bait,actual_ratio,n,d,maxcov,W_K63_L8,W_K63_L0,W_oracle_L8,W_oracle_L0,centroid,W_plus_LS\n";
    double dW = 0.05;
    for (double ratio : {0.03, 0.06, 0.10, 0.15, 0.25, 0.40, 0.65}) {
        mt19937 rng(seedFor("adv_w:" + to_string((int)(ratio * 100))));
        vector<Point> pts;
        int G = 16;
        int mBait = max(1, (int)round(30.0 * ratio));
        for (int g = 0; g < G; ++g) {
            double gx = 0.05 + 0.23 * (g % 4), gy = 0.08 + 0.23 * (g / 4);
            pts.push_back({gx, gy});                        // anchor p
            pts.push_back({gx + 0.95 * dW, gy});            // hub c_right
            for (int k = 0; k < 10; ++k) {
                pts.push_back({gx + 1.92 * dW + 0.01 * dW * uniform01(rng), gy + 0.01 * dW * (uniform01(rng) - 0.5)});
                pts.push_back({gx + 1.20 * dW + 0.01 * dW * uniform01(rng), gy + 0.92 * dW + 0.01 * dW * (uniform01(rng) - 0.5)});
                pts.push_back({gx + 1.20 * dW + 0.01 * dW * uniform01(rng), gy - 0.92 * dW + 0.01 * dW * (uniform01(rng) - 0.5)});
            }
            for (int k = 0; k < mBait; ++k)
                pts.push_back({gx + 0.05 * dW + 0.01 * dW * uniform01(rng), gy + 0.95 * dW + 0.01 * dW * (uniform01(rng) - 0.5)});
        }
        auto rMc = gridMaxCoverageR(pts, dW, false);
        auto rW8 = clusterfucksWR(pts, dW, 63, 8.0, WGrid::Hash);
        auto rW0 = clusterfucksWR(pts, dW, 63, 0.0, WGrid::Hash);
        auto rO8 = clusterfucksWOracle(pts, dW, 8.0);
        auto rO0 = clusterfucksWOracle(pts, dW, 0.0);
        auto rCt = sweepCentroidGridR(pts, dW);
        auto cWls = localSearch2to1(pts, rW8.centers, dW);
        if (!verifyCover(pts, rMc.centers, dW, true) || !verifyCover(pts, rW8.centers, dW, true) ||
            !verifyCover(pts, rW0.centers, dW, true) || !verifyCover(pts, rO8.centers, dW, true) ||
            !verifyCover(pts, rO0.centers, dW, true) || !verifyCover(pts, rCt.centers, dW, true) ||
            !verifyCover(pts, cWls, dW, false))
            throw runtime_error("INVALID cover in W adversary");
        fw << ratio << ',' << mBait << ',' << ((double)mBait / 30.0) << ',' << pts.size() << ',' << dW << ','
           << rMc.centers.size() << ',' << rW8.centers.size() << ',' << rW0.centers.size() << ','
           << rO8.centers.size() << ',' << rO0.centers.size() << ',' << rCt.centers.size() << ',' << cWls.size() << '\n';
    }

    // D3: Unit-disk-graph MIS 5x packing check (OPT(d) = 1).
    ofstream fm = openOut("results/paper/mis_packing_check.csv");
    fm << "gadget,opt_d,random_max,hopper,CLUSTERFUCKS-L,centroid,CLUSTERFUCKS-W,centroid_LS\n";
    double dM = 1.0;
    auto runMisGadget = [&](const string& name, const vector<Point>& gpts) {
        int rMax = 0;
        for (int s = 0; s < 50; ++s) {
            mt19937 r(seedFor("mis:" + name + ":" + to_string(s)));
            auto rr = randomGreedyR(gpts, dM, r);
            if (!verifyCover(gpts, rr.centers, dM, true)) throw runtime_error("INVALID MIS random");
            rMax = max(rMax, (int)rr.centers.size());
        }
        auto rH = farthestFirstHopperR(gpts, dM);
        auto rL = shiftSweepR(gpts, dM, 0.5 * dM, false, false, 1.0);
        auto rC = sweepCentroidGridR(gpts, dM);
        auto rW = clusterfucksWR(gpts, dM, 63, 8.0, WGrid::Hash);
        auto cCls = localSearch2to1(gpts, rC.centers, dM);
        if (!verifyCover(gpts, rH.centers, dM, true) || !verifyCover(gpts, rL.centers, dM, true) ||
            !verifyCover(gpts, rC.centers, dM, true) || !verifyCover(gpts, rW.centers, dM, true) ||
            !verifyCover(gpts, cCls, dM, false))
            throw runtime_error("INVALID cover in MIS gadget: " + name);
        fm << name << ",1," << rMax << ',' << rH.centers.size() << ',' << rL.centers.size() << ','
           << rC.centers.size() << ',' << rW.centers.size() << ',' << cCls.size() << '\n';
    };
    {
        constexpr double pentagonRadius = 0.95;
        // Bare 5-pentagon + hub (OPT = 1): all 5 vertices are > d apart.
        vector<Point> p5 = {{0.0, 0.0}};
        for (int k = 0; k < 5; ++k) {
            double a = 3.14159265358979323846 + k * 2.0 * 3.14159265358979323846 / 5.0;
            p5.push_back({pentagonRadius * cos(a), pentagonRadius * sin(a)});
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
                double rx = pentagonRadius * cos(a) + 0.02 * (uniform01(r) - 0.5);
                double ry = pentagonRadius * sin(a) + 0.02 * (uniform01(r) - 0.5);
                if (rx * rx + ry * ry <= 0.999) p5w.push_back({rx, ry});
            }
        }
        runMisGadget("pentagon_weighted_rim", p5w);
    }

    // D4: Lambda & K ablation for CLUSTERFUCKS-W vs centroid across sparse/dense uniform & real data.
    // Diagnoses why W beats centroid at low density / sparse real data yet loses at high uniform density.
    ofstream fl = openOut("results/paper/lambda_ablation.csv");
    fl << setprecision(6)
       << "dataset,n,d,nd2,algorithm,K,lambda,centers,kd2,vs_centroid_pct\n";
    mt19937 r10(seedFor("kershner:10000:0")), r100(100000), r300(seedFor("kershner:300000:0"));
    vector<tuple<string, vector<Point>, double>> abSets = {
        {"uniform_10k", generateUniform(10000, r10), 0.03},
        {"uniform_100k", generateUniform(100000, r100), 0.06},
        {"uniform_300k", generateUniform(300000, r300), 0.03},
        {"pla85900", loadCsv("data/pla85900.csv"), 0.06},
        {"pbmc68k_tsne", loadCsv("data/pbmc68k_tsne.csv"), 0.06},
    };
    for (const auto& entry : abSets) {
        const string& ds = get<0>(entry);
        const vector<Point>& pts = get<1>(entry);
        double rad = get<2>(entry);
        int n = (int)pts.size();
        double nd2 = (double)n * rad * rad;
        auto rC = sweepCentroidGridR(pts, rad);
        if (!verifyCover(pts, rC.centers, rad, true))
            throw runtime_error("INVALID cover in lambda ablation: centroid " + ds);
        double cBase = (double)rC.centers.size();
        fl << ds << ',' << n << ',' << rad << ',' << nd2 << ",centroid,0,0,"
           << rC.centers.size() << ',' << (cBase * rad * rad) << ",0.0\n";
        for (int K : {11, 63, 191}) {
            vector<double> lams = (K == 63) ? vector<double>{0.0, 2.0, 4.0, 8.0, 16.0}
                                            : vector<double>{0.0, 8.0};
            for (double lam : lams) {
                auto rW = clusterfucksWR(pts, rad, K, lam, WGrid::Hash);
                if (!verifyCover(pts, rW.centers, rad, true))
                    throw runtime_error("INVALID cover in lambda ablation: W " + ds);
                double kc = (double)rW.centers.size();
                fl << ds << ',' << n << ',' << rad << ',' << nd2 << ",CLUSTERFUCKS-W," << K << ',' << lam << ','
                   << rW.centers.size() << ',' << (kc * rad * rad) << ','
                   << (100.0 * (kc - cBase) / cBase) << '\n';
            }
        }
    }
}

// ----------------------------------------------------------------- Experiment E
static void runValidationAndLocalSearch() {
    cout << "[E1] Untouched TSPLIB validation (brd14051, d15112, d18512, rl11849)..." << endl;
    ofstream fv = openOut("results/paper/untouched_validation.csv");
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
                long long lsd = 0;
                r.centers = localSearch2to1(pts, std::move(r.centers), d, nullptr, &lsd);
                r.dists += lsd;
                return r;
            });
            run("CLUSTERFUCKS-W", true, [&] { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash); });
            run("CLUSTERFUCKS-W-best4", true, [&] { return best4R(pts, d, [](const auto& p, double rad) { return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash); }); });
            run("CLUSTERFUCKS-W+LS", false, [&] {
                Result r = clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash);
                long long lsd = 0;
                r.centers = localSearch2to1(pts, std::move(r.centers), d, nullptr, &lsd);
                r.dists += lsd;
                return r;
            });
        }
    }

    cout << "[E2] 2-for-1 local search & fair hopper-best4 on all 237 LP / 202 ILP instances..." << endl;
    ifstream flp("results/lp.csv");
    if (!flp) throw runtime_error("cannot open results/lp.csv");
    ofstream fls = openOut("results/paper/local_search_lp.csv");
    fls << setprecision(8)
        << "dataset,n,seed,d,lp,opt,algorithm,centers,lp_ratio,opt_ratio,swaps,ms\n";
    string line;
    getline(flp, line);  // header: dataset,n,seed,d,lp,opt
    set<tuple<string, int, int, long long>> seenKeys;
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
        long long dKey = (long long)llround(d * 1e9);
        if (!seenKeys.insert({ds, n, seed, dKey}).second)
            throw runtime_error("duplicate numeric key in results/lp.csv: " + ds);
        auto pts = makeSuiteShape(ds, n, seed);

        struct LpSpec {
            string name;
            bool checkSep;
            function<vector<int>(int*)> fn;
        };
        vector<LpSpec> specs = {
            {"hopper", true, [&](int*) { return farthestFirstHopperR(pts, d).centers; }},
            {"hopper-best4", true, [&](int*) { return hopperBest4R(pts, d).centers; }},
            {"maxcov", true, [&](int*) { return gridMaxCoverageR(pts, d, false).centers; }},
            {"CLUSTERFUCKS-L", true, [&](int*) { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash).centers; }},
            {"centroid", true, [&](int*) { return sweepCentroidGridR(pts, d).centers; }},
            {"centroid+LS", false, [&](int* sw) { return localSearch2to1(pts, sweepCentroidGridR(pts, d).centers, d, sw); }},
            {"centroid-best4", true, [&](int*) { return best4R(pts, d, [](const auto& p, double rad) { return sweepCentroidGridR(p, rad); }).centers; }},
            {"centroid-best4+LS", false, [&](int* sw) {
                auto c = best4R(pts, d, [](const auto& p, double rad) { return sweepCentroidGridR(p, rad); }).centers;
                return localSearch2to1(pts, std::move(c), d, sw);
            }},
            {"CLUSTERFUCKS-W", true, [&](int*) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers; }},
            {"CLUSTERFUCKS-W+LS", false, [&](int* sw) { return localSearch2to1(pts, clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers, d, sw); }},
            {"CLUSTERFUCKS-W-best4", true, [&](int*) { return best4R(pts, d, [](const auto& p, double rad) { return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash); }).centers; }},
            {"CLUSTERFUCKS-W-best4+LS", false, [&](int* sw) {
                auto c = best4R(pts, d, [](const auto& p, double rad) { return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash); }).centers;
                return localSearch2to1(pts, std::move(c), d, sw);
            }},
        };
        // Shared warm-up + 3 cyclic counterbalanced repetitions across all 12 methods.
        size_t M = specs.size();
        vector<vector<int>> refCtrs(M);
        vector<int> refSwaps(M, 0);
        vector<vector<double>> times(M);
        for (size_t i = 0; i < M; ++i) {
            refCtrs[i] = specs[i].fn(&refSwaps[i]);
            if (!verifyCover(pts, refCtrs[i], d, specs[i].checkSep))
                throw runtime_error("INVALID LP cover: " + ds + " " + specs[i].name);
            if ((double)refCtrs[i].size() < lp - 1e-3 || (hasOpt && (double)refCtrs[i].size() < opt - 1e-6))
                throw runtime_error("IMPOSSIBLE LP/OPT ratio < 1: " + ds + " " + specs[i].name);
        }
        for (int rep = 0; rep < 3; ++rep) {
            for (size_t k = 0; k < M; ++k) {
                size_t idx = (k + (size_t)(rep * 4)) % M;
                int tmpSw = 0;
                auto t0 = Clock::now();
                specs[idx].fn(&tmpSw);
                times[idx].push_back(ms(t0));
            }
        }
        for (size_t i = 0; i < M; ++i) {
            fls << ds << ',' << n << ',' << seed << ',' << d << ',' << lp << ',' << (hasOpt ? optStr : "") << ','
                << specs[i].name << ',' << refCtrs[i].size() << ',' << (double)refCtrs[i].size() / lp << ','
                << (hasOpt ? to_string((double)refCtrs[i].size() / opt) : "") << ',' << refSwaps[i] << ','
                << medianOf(times[i]) << '\n';
        }
    }
    if (seenKeys.size() != 237)
        throw runtime_error("Expected 237 unique LP instances, got " + to_string(seenKeys.size()));
}

static void runAttribution(bool amOnly = false) {
    cout << "[E3] Fixed-k Gonzalez top-up attribution & Theorem 3 rare-type margin threshold..." << endl;
    ofstream ft = openOut("results/paper/topup_attribution.csv");
    ft << setprecision(8)
       << "dataset,split,budget,protocol,algorithm,native_k,added_k,radius_before_topup,radius_after_topup,macro_recall,median_ms\n";
    ofstream fr;
    if (!amOnly) {
        fr = openOut("results/paper/rare_threshold.csv");
        fr << setprecision(8)
           << "dataset,celltype,count,margin_rT,d,d_over_rT,algorithm,k_mean,preservation_rate,hypergeom_pred\n";
    }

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
                auto logAttr = [&](const string& proto, const string& alg, vector<int> nativeCtrs, double medMs, bool hasMs) {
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
                       << nk << ',' << (budget - nk) << ',' << rBefore << ',' << rAfter << ',' << rec << ',';
                    if (hasMs) ft << medMs;
                    ft << '\n';
                };
                auto sampleRandPrefix = [&](const string& tag, int nk) {
                    mt19937 rrng(seedFor(tag));
                    vector<int> perm(trP.size()); iota(perm.begin(), perm.end(), 0);
                    for (int i = 0; i < nk; ++i) swap(perm[i], perm[uniformInt(i, (int)trP.size() - 1, rrng)]);
                    perm.resize(nk);
                    return perm;
                };
                // Pure native Hopper
                if (!amOnly) {
                    vector<double> ts;
                    for (int r = 0; r < 3; ++r) { auto t0 = Clock::now(); hopperK(trP, budget); ts.push_back(ms(t0)); }
                    logAttr("native", "hopper", hopperK(trP, budget).centers, medianOf(ts), true);
                }
                auto runMethod = [&](const string& alg, auto&& fn) {
                    const string seedName = alg == AM_BIO ? AM : alg;
                    // Coarse + matched-native_k random control
                    auto cC = runCoarse(fn, budget);
                    vector<double> tc;
                    for (int r = 0; r < 3; ++r) { auto t0 = Clock::now(); auto x = runCoarse(fn, budget); topUpIncremental(trP, x, budget); tc.push_back(ms(t0)); }
                    logAttr("coarse", alg, cC, medianOf(tc), true);
                    logAttr("coarse-rand-ctrl", alg + "-rand-seed",
                            sampleRandPrefix("randctrl:c:" + dsName + ":" + to_string(split) + ":" + seedName + ":" + to_string(budget), (int)cC.size()),
                            0.0, false);
                    // Adaptive + matched-native_k random control
                    auto cA = runAdaptive(fn, budget);
                    vector<double> ta;
                    for (int r = 0; r < 3; ++r) { auto t0 = Clock::now(); auto x = runAdaptive(fn, budget); topUpIncremental(trP, x, budget); ta.push_back(ms(t0)); }
                    logAttr("adaptive", alg, cA, medianOf(ta), true);
                    logAttr("adaptive-rand-ctrl", alg + "-rand-seed",
                            sampleRandPrefix("randctrl:a:" + dsName + ":" + to_string(split) + ":" + seedName + ":" + to_string(budget), (int)cA.size()),
                            0.0, false);
                };
                runMethod(AM, [](const auto& p, double rad, SweepTrial tr) {
                    return clusterfucksAMR(p, rad, AMVariant::Geometric, 2.0, tr);
                });
                if (amOnly) continue;
                runMethod("CLUSTERFUCKS-L", [](const auto& p, double rad, SweepTrial tr) {
                    return shiftSweepR(p, rad, 0.5 * rad, false, false, 1.0, tr);
                });
                runMethod(AM_BIO, [](const auto& p, double rad, SweepTrial tr) {
                    return clusterfucksAMR(p, rad, AMVariant::Biological, 2.0, tr);
                });
                runMethod("centroid", [](const auto& p, double rad, SweepTrial tr) {
                    return sweepCentroidGridR(p, rad, 1.5, tr, WGrid::Hash);
                });
                runMethod("CLUSTERFUCKS-W", [](const auto& p, double rad, SweepTrial tr) {
                    return clusterfucksWR(p, rad, 63, 8.0, WGrid::Hash, tr);
                });
            }
        }

        // Theorem 3 rare-type margin threshold test (exact deepest interior margin r_T per cell type)
        if (amOnly) continue;
        vector<int> counts(nC, 0);
        vector<double> rT(nC, 0.0);
        for (int i = 0; i < nAll; ++i) ++counts[data.labels[i]];
        // Exact nearest-other-type distance: every point outside the (2*ring+1)x(2*ring+1)
        // grid block around p's cell lies strictly farther than ring * cellSize from p, so
        // bestOther <= (ring * h)^2 certifies exact optimality (exhaustive fallback otherwise).
        const double hCell = 0.05;
        Grid gAll(data.pts, hCell);
        for (int i = 0; i < nAll; ++i) {
            int yi = data.labels[i];
            double bestOther = 1e300;
            bool certified = false;
            for (int ring = 1; ring <= 24; ++ring) {
                gAll.near(data.pts[i], ring, [&](int j) {
                    if (data.labels[j] != yi) bestOther = min(bestOther, dist2(data.pts[i], data.pts[j]));
                });
                double safeBound = ring * hCell;
                if (bestOther <= safeBound * safeBound) { certified = true; break; }
            }
            if (!certified) {
                for (int j = 0; j < nAll; ++j)
                    if (data.labels[j] != yi) bestOther = min(bestOther, dist2(data.pts[i], data.pts[j]));
            }
            rT[yi] = max(rT[yi], sqrt(bestOther));
        }
        // Self-check exact r_T against O(n^2) brute force on pbmc3k_umap.
        if (nAll <= 5000) {
            vector<double> exactRT(nC, 0.0);
            for (int i = 0; i < nAll; ++i) {
                double best = 1e300;
                for (int j = 0; j < nAll; ++j)
                    if (data.labels[j] != data.labels[i]) best = min(best, dist2(data.pts[i], data.pts[j]));
                exactRT[data.labels[i]] = max(exactRT[data.labels[i]], sqrt(best));
            }
            for (int c = 0; c < nC; ++c) {
                if (fabs(rT[c] - exactRT[c]) > 1e-12)
                    throw runtime_error("Exact r_T mismatch on " + dsName + " " + data.names[c]);
            }
        }

        vector<double> dGrid = (dsName == "pbmc3k_umap")
            ? vector<double>{0.02, 0.04, 0.06, 0.09, 0.12, 0.16, 0.20, 0.25, 0.32}
            : vector<double>{0.015, 0.025, 0.04, 0.06, 0.09, 0.12, 0.18, 0.25};
        for (double d : dGrid) {
            auto cCent = sweepCentroidGridR(data.pts, d).centers;
            auto cW = clusterfucksWR(data.pts, d, 63, 8.0, WGrid::Hash).centers;
            auto cHop = farthestFirstHopperR(data.pts, d).centers;
            if (!verifyCover(data.pts, cCent, d, true) || !verifyCover(data.pts, cW, d, true) ||
                !verifyCover(data.pts, cHop, d, true))
                throw runtime_error("INVALID cover in rare_threshold: " + dsName);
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

static vector<Point> exponentialDiskCenters(int m, double R) {
    vector<Point> disks = {{0, 0}};
    for (int i = 1; i < m; ++i) disks.push_back({disks.back().x + ldexp(5 * R, i - 1), 0});
    return disks;
}

static uint32_t exponentialDiskSeed(int m, int perDisk, int trial) {
    return seedFor("exponential-disks:" + to_string(m) + ":" + to_string(perDisk) + ":" + to_string(trial));
}

static void writeExponentialDiskExample(const string& output, const vector<Point>& disks,
                                        const vector<Point>& points, double R, double d, uint32_t seed,
                                        const vector<int>& gonzalez, const vector<int>& am,
                                        const vector<int>& amBio) {
    auto example = openOut(output + "/exponential_disks_example.csv");
    example << setprecision(17) << "disk,x,y,disk_x,R,d,gonzalez_order,am_order,am_bio_order,seed\n";
    vector<int> gOrder(points.size()), amOrder(points.size()), amBioOrder(points.size());
    for (size_t k = 0; k < gonzalez.size(); ++k) gOrder[gonzalez[k]] = (int)k + 1;
    for (size_t k = 0; k < am.size(); ++k) amOrder[am[k]] = (int)k + 1;
    for (size_t k = 0; k < amBio.size(); ++k) amBioOrder[amBio[k]] = (int)k + 1;
    for (size_t i = 0; i < points.size(); ++i) {
        size_t disk = i % disks.size();
        example << disk << ',' << points[i].x << ',' << points[i].y << ',' << disks[disk].x
                << ',' << R << ',' << d << ',' << gOrder[i] << ',' << amOrder[i] << ',' << amBioOrder[i] << ',' << seed << '\n';
    }
}

static void runExponentialDisks(const string& output, int trials, bool exampleOnly) {
    filesystem::create_directories(output);
    const double R = 0.08;
    const vector<pair<string, function<Result(const vector<Point>&, double)>>> methods = {
        {"Gonzalez", farthestFirstR},
        {"Hopper", [](const auto& points, double d) { return farthestFirstHopperR(points, d); }},
        {AM, [](const auto& points, double d) { return clusterfucksAMR(points, d); }},
        {AM_BIO, [](const auto& points, double d) { return clusterfucksAMR(points, d, AMVariant::Biological); }},
        {"centroid", [](const auto& points, double d) { return sweepCentroidGridR(points, d); }},
        {"CLUSTERFUCKS-W", [](const auto& points, double d) { return clusterfucksWR(points, d); }},
    };
    if (exampleOnly) {
        const int exampleDisks = 5, examplePerDisk = 20000;
        const double d = 1.2 * R;
        const auto disks = exponentialDiskCenters(exampleDisks, R);
        const auto seed = exponentialDiskSeed(exampleDisks, examplePerDisk, 0);
        mt19937 rng(seed);
        const auto points = generateUniformDisks(exampleDisks * examplePerDisk, disks, R, rng);
        const auto gonzalez = methods[0].second(points, d);
        const auto am = methods[2].second(points, d);
        const auto amBio = methods[3].second(points, d);
        if (!verifyCover(points, gonzalez.centers, d) || !verifyCover(points, am.centers, d) ||
            !verifyCover(points, amBio.centers, d))
            throw runtime_error("Invalid exponential-disks example cover");
        vector<int> gCounts(exampleDisks), amCounts(exampleDisks);
        for (int index : gonzalez.centers) ++gCounts[index % exampleDisks];
        for (int index : am.centers) ++amCounts[index % exampleDisks];
        if (gCounts != vector<int>(exampleDisks, 4) || amCounts != vector<int>(exampleDisks, 1))
            throw runtime_error("Exponential-disks example did not reproduce the selected per-disk counts");
        writeExponentialDiskExample(output, disks, points, R, d, seed, gonzalez.centers, am.centers, amBio.centers);
        cout << "exponential-disks example: seed=" << seed << ", AM=" << am.centers.size()
             << ", Gonzalez=" << gonzalez.centers.size() << '\n';
        return;
    }
    const string path = output + "/exponential_disks.csv";
    const string header = "m,R,d_ratio,d,points_per_disk,trial,seed,algorithm,centers,ms,opt_certified,"
                          "ratio_to_opt,proposed_bound,meets_bound,centers_by_disk,grid_cells,grid_x_span";
    set<tuple<int, double, int, int, string>> completed;
    const bool append = filesystem::exists(path) && filesystem::file_size(path) > 0;
    if (append) {
        ifstream previous(path);
        string line;
        if (!getline(previous, line) || line != header)
            throw runtime_error("Unexpected header in " + path);
        while (getline(previous, line)) {
            istringstream row(line);
            array<string, 17> fields;
            for (auto& field : fields)
                if (!getline(row, field, ',')) throw runtime_error("Incomplete row in " + path);
            if (!completed.emplace(stoi(fields[0]), stod(fields[2]), stoi(fields[4]),
                                   stoi(fields[5]), fields[7]).second)
                throw runtime_error("Duplicate result in " + path);
        }
        if (!previous.eof()) throw runtime_error("Cannot read " + path);
    }
    ofstream results(path, ios::app);
    results.exceptions(ofstream::failbit | ofstream::badbit);
    results << setprecision(17);
    if (!append) results << header << '\n';

    const vector<double> ratios = {1.05, 1.1, 1.2, 1.3, 1.4, 1.45, 1.5, 1.75, 1.9};
    int added = 0;
    for (int m : {2, 5, 10}) {
        const auto disks = exponentialDiskCenters(m, R);
        for (int perDisk : {100, 500, 1000, 5000, 20000}) {
            int before = added;
            for (int trial = 0; trial < trials; ++trial) {
                map<double, vector<char>> pending;
                for (double ratio : ratios) {
                    vector<char> missing;
                    for (const auto& method : methods)
                        missing.push_back(!completed.count({m, ratio, perDisk, trial, method.first}));
                    if (any_of(missing.begin(), missing.end(), [](char value) { return value; }))
                        pending.emplace(ratio, std::move(missing));
                }
                if (pending.empty()) continue;
                uint32_t seed = exponentialDiskSeed(m, perDisk, trial);
                mt19937 rng(seed);
                const auto points = generateUniformDisks(m * perDisk, disks, R, rng);
                // The existing generator assigns point i to disk i % m.
                vector<int> nearest(m);
                iota(nearest.begin(), nearest.end(), 0);
                for (int i = m; i < (int)points.size(); ++i) {
                    int disk = i % m;
                    if (dist2(points[i], disks[disk]) < dist2(points[nearest[disk]], disks[disk]))
                        nearest[disk] = i;
                }
                for (const auto& [ratio, missing] : pending) {
                    double d = ratio * R, d2 = d * d;
                    int bound = ratio < sqrt(2.0) ? 4 * m - 3 : 2 * m - 1;
                    bool certified = true;
                    // Cross-disk points are at least 3R apart, so an input center covers only its own disk.
                    // Find a witness for each disk, using the closest-to-midpoint sample first.
                    for (int disk = 0; disk < m && certified; ++disk) {
                        auto coversDisk = [&](int center) {
                            for (int i = disk; i < (int)points.size(); i += m)
                                if (dist2(points[center], points[i]) > d2) return false;
                            return true;
                        };
                        if (dist2(points[nearest[disk]], disks[disk]) <= (d - R) * (d - R) ||
                            coversDisk(nearest[disk])) continue;
                        certified = false;
                        for (int i = disk; i < (int)points.size() && !certified; i += m)
                            if (i != nearest[disk]) certified = coversDisk(i);
                    }
                    Grid grid(points, d);
                    long long gridSpan = grid.cx(disks.back().x + R) - grid.cx(-R) + 1;
                    vector<Result> sketches(methods.size());
                    vector<double> times(methods.size());
                    for (size_t step = 0; step < methods.size(); ++step) {
                        size_t method = (step + trial) % methods.size();
                        if (!missing[method]) continue;
                        const auto start = Clock::now();
                        sketches[method] = methods[method].second(points, d);
                        times[method] = ms(start);
                    }
                    if (missing[0] && missing[1] && sketches[0].centers != sketches[1].centers)
                        throw runtime_error("Hopper and Gonzalez disagree on exponential-disks");
                    for (size_t method = 0; method < methods.size(); ++method) {
                        if (!missing[method]) continue;
                        const auto& centers = sketches[method].centers;
                        if (!verifyCover(points, centers, d))
                            throw runtime_error("Invalid exponential-disks cover for " + methods[method].first);
                        vector<int> counts(m);
                        for (int i : centers) ++counts[i % m];
                        results << m << ',' << R << ',' << ratio << ',' << d << ',' << perDisk << ','
                                << trial << ',' << seed << ',' << methods[method].first << ','
                                << centers.size() << ',' << times[method] << ',' << certified << ',';
                        if (certified) results << (double)centers.size() / m;
                        results << ',' << bound << ',';
                        if (method < 2) results << (centers.size() >= (size_t)bound);
                        results << ',';
                        for (int i = 0; i < m; ++i) {
                            if (i > 0) results << '|';
                            results << counts[i];
                        }
                        results << ',' << grid.cells.size() << ',' << gridSpan << '\n';
                        ++added;
                    }
                }
            }
            results.flush();
            cout << "exponential-disks: m=" << m << ", points per disk=" << perDisk
                 << ", added " << added - before << " rows" << endl;
        }
    }
}

static vector<Point> plantedHexCenters(int rows, int cols, double d, double spacingRatio,
                                       double jitterRatio, mt19937& rng) {
    constexpr double kPi = 3.14159265358979323846;
    const double s = spacingRatio * d;
    const double dy = s * sqrt(3.0) * 0.5;
    uniform_real_distribution<double> angleDist(0.0, 2.0 * kPi);
    uniform_real_distribution<double> jitDist(-jitterRatio * d, jitterRatio * d);
    vector<Point> raw;
    raw.reserve((size_t)(rows * cols));
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            double x = (c + (r % 2 ? 0.5 : 0.0)) * s + jitDist(rng);
            double y = r * dy + jitDist(rng);
            raw.push_back({x, y});
        }
    }
    double cx = 0.0, cy = 0.0;
    for (const auto& p : raw) { cx += p.x; cy += p.y; }
    cx /= (double)raw.size();
    cy /= (double)raw.size();
    double theta = angleDist(rng);
    double ct = cos(theta), st = sin(theta);
    vector<Point> out;
    out.reserve(raw.size());
    for (const auto& p : raw) {
        double dx = p.x - cx, dy0 = p.y - cy;
        out.push_back({ct * dx - st * dy0, st * dx + ct * dy0});
    }
    return out;
}

struct PlantedClutterInstance {
    vector<Point> points;
    vector<Point> plantedCenters;
    vector<int> plantedIndices;
    vector<int> pointDisk;
    vector<int> pointKind; // 0 = planted center, 1 = core signal, 2 = clutter
    double minCenterDist = 0.0;
};

static PlantedClutterInstance generatePlantedClutter(const string& regime, int kStar, int perDisk,
                                                     double d, double alpha, uint32_t seed) {
    constexpr double kPi = 3.14159265358979323846;
    mt19937 rng(seed);
    int side = (int)llround(sqrt((double)kStar));
    if (side * side != kStar) throw invalid_argument("kStar must be a perfect square");
    double spacingRatio = (regime == "rim_bridge") ? 2.08 : 2.10;
    double jitterRatio = 0.02;
    auto centers = plantedHexCenters(side, side, d, spacingRatio, jitterRatio, rng);

    // Precompute nearest lattice neighbors (within 2.35d) for inter-disk bridges
    vector<vector<int>> neighbors(kStar);
    double minDist = 1e300;
    for (int i = 0; i < kStar; ++i) {
        for (int j = i + 1; j < kStar; ++j) {
            double dist = sqrt(dist2(centers[i], centers[j]));
            minDist = min(minDist, dist);
            if (dist <= 2.35 * d) {
                neighbors[i].push_back(j);
                neighbors[j].push_back(i);
            }
        }
    }
    if (minDist <= 2.0 * d + 1e-6)
        throw runtime_error("Planted centers violate > 2d packing certificate");

    uniform_real_distribution<double> u01(0.0, 1.0);
    uniform_real_distribution<double> uAngle(0.0, 2.0 * kPi);
    uniform_real_distribution<double> uBridgeSpread(-22.0 * kPi / 180.0, 22.0 * kPi / 180.0);

    // Precompute two asymmetric off-center clutter blob anchors per disk for skew_decoy
    vector<array<Point, 2>> blobAnchors(kStar);
    for (int i = 0; i < kStar; ++i) {
        double a1 = uAngle(rng);
        double delta = (70.0 + 70.0 * u01(rng)) * kPi / 180.0;
        double a2 = a1 + (u01(rng) < 0.5 ? delta : -delta);
        blobAnchors[i][0] = {centers[i].x + 0.76 * d * cos(a1), centers[i].y + 0.76 * d * sin(a1)};
        blobAnchors[i][1] = {centers[i].x + 0.76 * d * cos(a2), centers[i].y + 0.76 * d * sin(a2)};
    }

    struct RawPt { Point pt; int disk; int kind; };
    vector<RawPt> raw;
    raw.reserve((size_t)(kStar * perDisk));

    const int nNonCenter = perDisk - 1;
    const int nSignal = (int)llround((1.0 - alpha) * nNonCenter);
    const int nClutter = nNonCenter - nSignal;
    const double maxR = 0.99 * d;

    for (int i = 0; i < kStar; ++i) {
        raw.push_back({centers[i], i, 0});
        for (int s = 0; s < nSignal; ++s) {
            double r = 0.55 * d * sqrt(u01(rng));
            double ang = uAngle(rng);
            raw.push_back({{centers[i].x + r * cos(ang), centers[i].y + r * sin(ang)}, i, 1});
        }
        for (int c = 0; c < nClutter; ++c) {
            Point pt{};
            if (regime == "rim_bridge") {
                if (!neighbors[i].empty() && (c % 2 == 0)) {
                    int nb = neighbors[i][rng() % neighbors[i].size()];
                    double baseAng = atan2(centers[nb].y - centers[i].y, centers[nb].x - centers[i].x);
                    double ang = baseAng + uBridgeSpread(rng);
                    double r = d * (0.85 + 0.14 * pow(u01(rng), 1.0 / 3.0));
                    pt = {centers[i].x + r * cos(ang), centers[i].y + r * sin(ang)};
                } else {
                    double ang = uAngle(rng);
                    double r = d * (0.82 + 0.17 * pow(u01(rng), 1.0 / 3.0));
                    pt = {centers[i].x + r * cos(ang), centers[i].y + r * sin(ang)};
                }
            } else if (regime == "skew_decoy") {
                if (u01(rng) < 0.75) {
                    const Point& anchor = (u01(rng) < 0.65) ? blobAnchors[i][0] : blobAnchors[i][1];
                    for (;;) {
                        double r = 0.22 * d * sqrt(u01(rng));
                        double ang = uAngle(rng);
                        Point cand{anchor.x + r * cos(ang), anchor.y + r * sin(ang)};
                        if (dist2(cand, centers[i]) <= maxR * maxR) {
                            pt = cand;
                            break;
                        }
                    }
                } else {
                    double ang = uAngle(rng);
                    double r = d * (0.88 + 0.11 * u01(rng));
                    pt = {centers[i].x + r * cos(ang), centers[i].y + r * sin(ang)};
                }
            } else {
                throw invalid_argument("Unknown planted-clutter regime: " + regime);
            }
            raw.push_back({pt, i, 2});
        }
    }

    // Shuffle so index 0 (Hopper/Gonzalez start) is a uniform random point
    shuffle(raw.begin(), raw.end(), rng);

    PlantedClutterInstance inst;
    inst.plantedCenters = std::move(centers);
    inst.minCenterDist = minDist;
    inst.points.reserve(raw.size());
    inst.pointDisk.reserve(raw.size());
    inst.pointKind.reserve(raw.size());
    for (int idx = 0; idx < (int)raw.size(); ++idx) {
        inst.points.push_back(raw[idx].pt);
        inst.pointDisk.push_back(raw[idx].disk);
        inst.pointKind.push_back(raw[idx].kind);
        if (raw[idx].kind == 0) inst.plantedIndices.push_back(idx);
    }
    if ((int)inst.plantedIndices.size() != kStar || !verifyCover(inst.points, inst.plantedIndices, d))
        throw runtime_error("Planted solution failed exact d-cover certification");
    return inst;
}

static void runPlantedClutter(const string& output, int trials) {
    filesystem::create_directories(output);
    const int kStar = 25;
    const int perDisk = 400; // n = 10,000
    const double d = 0.08;
    const vector<string> regimes = {"rim_bridge", "skew_decoy"};
    const vector<double> alphas = {0.0, 0.2, 0.4, 0.6, 0.8, 0.95};

    const vector<pair<string, function<Result(const vector<Point>&, double)>>> methods = {
        {"hopper", [](const auto& pts, double r) { return farthestFirstHopperR(pts, r); }},
        {"maxcov", [](const auto& pts, double r) { return gridMaxCoverageR(pts, r, false); }},
        {"CLUSTERFUCKS-L", [](const auto& pts, double r) { return shiftSweepGridLR(pts, r, 0.5 * r, 1.0, WGrid::Hash); }},
        {AM, [](const auto& pts, double r) { return clusterfucksAMR(pts, r); }},
        {AM_BIO, [](const auto& pts, double r) { return clusterfucksAMR(pts, r, AMVariant::Biological); }},
        {"centroid", [](const auto& pts, double r) { return sweepCentroidGridR(pts, r); }},
        {"centroid+LS", [](const auto& pts, double r) {
            Result res = sweepCentroidGridR(pts, r);
            res.centers = localSearch2to1(pts, std::move(res.centers), r);
            return res;
        }},
        {"CLUSTERFUCKS-W", [](const auto& pts, double r) { return clusterfucksWR(pts, r, 63, 8.0, WGrid::Hash); }},
        {"CLUSTERFUCKS-W+LS", [](const auto& pts, double r) {
            Result res = clusterfucksWR(pts, r, 63, 8.0, WGrid::Hash);
            res.centers = localSearch2to1(pts, std::move(res.centers), r);
            return res;
        }},
    };

    ofstream out = openOut(output + "/planted_clutter.csv");
    out << setprecision(12)
        << "regime,alpha,k_opt,n,d,trial,seed,min_center_dist_over_d,algorithm,centers,ratio_to_opt,ms\n";

    ofstream exPts = openOut(output + "/planted_clutter_example_pts.csv");
    exPts << setprecision(12) << "regime,alpha,x,y,disk,kind\n";
    ofstream exCenters = openOut(output + "/planted_clutter_example_centers.csv");
    exCenters << setprecision(12) << "regime,alpha,algorithm,x,y\n";

    for (const string& regime : regimes) {
        for (double alpha : alphas) {
            for (int trial = 0; trial < trials; ++trial) {
                uint32_t seed = seedFor("planted:" + regime + ":a" + to_string((int)llround(alpha * 100)) + ":t" + to_string(trial));
                auto inst = generatePlantedClutter(regime, kStar, perDisk, d, alpha, seed);
                vector<Result> resList(methods.size());
                vector<double> times(methods.size());
                for (size_t step = 0; step < methods.size(); ++step) {
                    size_t m = (step + (size_t)trial) % methods.size();
                    auto t0 = Clock::now();
                    resList[m] = methods[m].second(inst.points, d);
                    times[m] = ms(t0);
                }
                for (size_t m = 0; m < methods.size(); ++m) {
                    bool checkSep = methods[m].first.find("+LS") == string::npos;
                    if (!verifyCover(inst.points, resList[m].centers, d, checkSep))
                        throw runtime_error("Invalid planted-clutter cover for " + methods[m].first);
                    if ((int)resList[m].centers.size() < kStar)
                        throw runtime_error("Cover smaller than certified OPT for " + methods[m].first);
                    out << regime << ',' << alpha << ',' << kStar << ',' << inst.points.size() << ',' << d << ','
                        << trial << ',' << seed << ',' << (inst.minCenterDist / d) << ','
                        << methods[m].first << ',' << resList[m].centers.size() << ','
                        << ((double)resList[m].centers.size() / kStar) << ',' << times[m] << '\n';
                }
                if (trial == 0 && (alpha == 0.0 || alpha == 0.8)) {
                    for (size_t i = 0; i < inst.points.size(); ++i) {
                        exPts << regime << ',' << alpha << ',' << inst.points[i].x << ',' << inst.points[i].y
                              << ',' << inst.pointDisk[i] << ',' << inst.pointKind[i] << '\n';
                    }
                    for (const auto& pc : inst.plantedCenters)
                        exCenters << regime << ',' << alpha << ",OPT," << pc.x << ',' << pc.y << '\n';
                    for (size_t m : {size_t(0), size_t(3), size_t(5), size_t(8)}) {
                        for (int idx : resList[m].centers)
                            exCenters << regime << ',' << alpha << ',' << methods[m].first << ','
                                      << inst.points[idx].x << ',' << inst.points[idx].y << '\n';
                    }
                }
            }
            cout << "planted-clutter: regime=" << regime << ", alpha=" << alpha << " (" << trials << " trials)\n";
        }
    }
}

static void runLS3for2();

static void runLSControls() {
    filesystem::create_directories("results/paper");
    cout << "[LS-Controls] Running full 16-method causal LS matrix on 237 LP/202 ILP + 4 untouched TSPLIB + 3-for-2 LS adversary...\n";

    // 1. 237 LP / 202 ILP instances
    ifstream flp("results/lp.csv");
    if (!flp) throw runtime_error("cannot open results/lp.csv");
    ofstream fls = openOut("results/paper/ls_controls_lp.csv");
    fls << setprecision(8)
        << "dataset,n,seed,d,lp,opt,algorithm,centers,lp_ratio,opt_ratio,swaps,ms\n";
    string line;
    getline(flp, line);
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
        uint32_t rseed = seedFor("lsc:" + ds + ":" + ns + ":" + seeds + ":" + dsStr);

        struct Spec { string name; bool checkSep; function<vector<int>(int*)> fn; };
        vector<Spec> specs = {
            {"random", true, [&](int*) { mt19937 r(rseed); return randomGreedyR(pts, d, r).centers; }},
            {"random+LS", false, [&](int* sw) { mt19937 r(rseed); return localSearch2to1(pts, randomGreedyR(pts, d, r).centers, d, sw); }},
            {"hopper", true, [&](int*) { return farthestFirstHopperR(pts, d).centers; }},
            {"hopper+LS", false, [&](int* sw) { return localSearch2to1(pts, farthestFirstHopperR(pts, d).centers, d, sw); }},
            {"maxcov", true, [&](int*) { return gridMaxCoverageR(pts, d, false).centers; }},
            {"maxcov+LS", false, [&](int* sw) { return localSearch2to1(pts, gridMaxCoverageR(pts, d, false).centers, d, sw); }},
            {"greedySC", false, [&](int*) { return gridMaxCoverageR(pts, d, true).centers; }},
            {"greedySC+LS", false, [&](int* sw) { return localSearch2to1(pts, gridMaxCoverageR(pts, d, true).centers, d, sw); }},
            {"CLUSTERFUCKS-L", true, [&](int*) { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash).centers; }},
            {"CLUSTERFUCKS-L+LS", false, [&](int* sw) { return localSearch2to1(pts, shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash).centers, d, sw); }},
            {AM, true, [&](int*) { return clusterfucksAMR(pts, d).centers; }},
            {string(AM) + "+LS", false, [&](int* sw) { return localSearch2to1(pts, clusterfucksAMR(pts, d).centers, d, sw); }},
            {"centroid", true, [&](int*) { return sweepCentroidGridR(pts, d).centers; }},
            {"centroid+LS", false, [&](int* sw) { return localSearch2to1(pts, sweepCentroidGridR(pts, d).centers, d, sw); }},
            {"CLUSTERFUCKS-W", true, [&](int*) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers; }},
            {"CLUSTERFUCKS-W+LS", false, [&](int* sw) { return localSearch2to1(pts, clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers, d, sw); }},
        };
        for (size_t step = 0; step < specs.size(); ++step) {
            size_t idx = (step + (size_t)seed) % specs.size();
            int swaps = 0;
            auto t0 = Clock::now();
            auto c = specs[idx].fn(&swaps);
            double elapsed = ms(t0);
            if (!verifyCover(pts, c, d, specs[idx].checkSep))
                throw runtime_error("INVALID LS-control cover: " + ds + " " + specs[idx].name);
            fls << ds << ',' << n << ',' << seed << ',' << d << ',' << lp << ',';
            if (hasOpt) fls << opt;
            fls << ',' << specs[idx].name << ',' << c.size() << ',' << ((double)c.size() / lp) << ',';
            if (hasOpt) fls << ((double)c.size() / opt);
            fls << ',' << swaps << ',' << elapsed << '\n';
        }
    }

    // 2. 4 untouched TSPLIB maps x 3 radii
    ofstream ft = openOut("results/paper/ls_controls_tsplib.csv");
    ft << setprecision(8) << "dataset,n,d,algorithm,centers,swaps,ms\n";
    for (const string& ds : {"brd14051", "d15112", "d18512", "rl11849"}) {
        auto pts = loadCsv("data/" + ds + ".csv");
        int n = (int)pts.size();
        for (double d : {0.03, 0.06, 0.12}) {
            uint32_t rseed = seedFor("lsc-tsp:" + ds + ":" + to_string(d));
            struct Spec { string name; bool checkSep; bool heavy; function<vector<int>(int*)> fn; };
            vector<Spec> specs = {
                {"random", true, false, [&](int*) { mt19937 r(rseed); return randomGreedyR(pts, d, r).centers; }},
                {"random+LS", false, false, [&](int* sw) { mt19937 r(rseed); return localSearch2to1(pts, randomGreedyR(pts, d, r).centers, d, sw); }},
                {"hopper", true, false, [&](int*) { return farthestFirstHopperR(pts, d).centers; }},
                {"hopper+LS", false, false, [&](int* sw) { return localSearch2to1(pts, farthestFirstHopperR(pts, d).centers, d, sw); }},
                {"maxcov", true, true, [&](int*) { return gridMaxCoverageR(pts, d, false).centers; }},
                {"maxcov+LS", false, true, [&](int* sw) { return localSearch2to1(pts, gridMaxCoverageR(pts, d, false).centers, d, sw); }},
                {"greedySC", false, true, [&](int*) { return gridMaxCoverageR(pts, d, true).centers; }},
                {"greedySC+LS", false, true, [&](int* sw) { return localSearch2to1(pts, gridMaxCoverageR(pts, d, true).centers, d, sw); }},
                {"CLUSTERFUCKS-L", true, false, [&](int*) { return shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash).centers; }},
                {"CLUSTERFUCKS-L+LS", false, false, [&](int* sw) { return localSearch2to1(pts, shiftSweepGridLR(pts, d, 0.5 * d, 1.0, WGrid::Hash).centers, d, sw); }},
                {AM, true, false, [&](int*) { return clusterfucksAMR(pts, d).centers; }},
                {string(AM) + "+LS", false, false, [&](int* sw) { return localSearch2to1(pts, clusterfucksAMR(pts, d).centers, d, sw); }},
                {"centroid", true, false, [&](int*) { return sweepCentroidGridR(pts, d).centers; }},
                {"centroid+LS", false, false, [&](int* sw) { return localSearch2to1(pts, sweepCentroidGridR(pts, d).centers, d, sw); }},
                {"CLUSTERFUCKS-W", true, false, [&](int*) { return clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers; }},
                {"CLUSTERFUCKS-W+LS", false, false, [&](int* sw) { return localSearch2to1(pts, clusterfucksWR(pts, d, 63, 8.0, WGrid::Hash).centers, d, sw); }},
            };
            for (const auto& sp : specs) {
                if (sp.heavy && (double)n * n * d * d > 1.2e8) continue;
                int swaps = 0;
                auto t0 = Clock::now();
                auto c = sp.fn(&swaps);
                double elapsed = ms(t0);
                if (!verifyCover(pts, c, d, sp.checkSep))
                    throw runtime_error("INVALID TSPLIB LS-control cover: " + ds + " " + sp.name);
                ft << ds << ',' << n << ',' << d << ',' << sp.name << ',' << c.size() << ',' << swaps << ',' << elapsed << '\n';
            }
        }
    }

    // 3. 3-for-2 local-optimum adversaries (G = 20 disjoint gadgets, exact OPT = 40, strict 2-for-1 local opt = 60 = 1.5x)
    runLS3for2();
    cout << "[LS-Controls] Done!\n";
}

static void runLS3for2() {
    filesystem::create_directories("results/paper");
    //    (a) 1D chain: traps Hopper+LS and trapped_MIS+LS; W sweeps right through it (1.0x).
    //    (b) 2D peanut-tripod: traps independent-set sweeps (CLUSTERFUCKS-W+LS, centroid+LS, maxcov+LS) at 1.50x (0 swaps),
    //        while greedySC+LS (20 swaps), hopper+LS (58 swaps), CLUSTERFUCKS-L, and CLUSTERFUCKS-AM reach 1.00x.
    ofstream fa = openOut("results/paper/ls_3for2_adversary.csv");
    fa << setprecision(8) << "gadget,gadgets,opt,algorithm,centers,ratio_to_opt,swaps\n";
    const int G = 20;
    const double d = 1.0;
    mt19937 rng(seedFor("ls-3for2-chain"));
    uniform_real_distribution<double> u01(0.0, 1.0), uAng(0.0, 2.0 * 3.14159265358979323846);
    auto eval3for2 = [&](const string& gname, const vector<Point>& aPts,
                         const vector<int>& optCenters, const vector<int>& trappedCenters) {
        if (!verifyCover(aPts, optCenters, d, false) || !verifyCover(aPts, trappedCenters, d, true))
            throw runtime_error("3-for-2 certificate failed for " + gname);
        int trappedSwaps = 0;
        auto trappedAfterLS = localSearch2to1(aPts, trappedCenters, d, &trappedSwaps);
        if ((int)trappedAfterLS.size() != 3 * G || trappedSwaps != 0)
            throw runtime_error("3-for-2 trapped cover was NOT a strict 2-for-1 local optimum for " + gname);
        fa << gname << ',' << G << ',' << (2 * G) << ",trapped_MIS+LS," << trappedAfterLS.size() << ','
           << ((double)trappedAfterLS.size() / (2 * G)) << ',' << trappedSwaps << '\n';
        uint32_t rseed = seedFor("ls-3for2:" + gname);
        struct ASpec { string name; bool checkSep; function<vector<int>(int*)> fn; };
        vector<ASpec> aSpecs = {
            {"random", true, [&](int*) { mt19937 r(rseed); return randomGreedyR(aPts, d, r).centers; }},
            {"random+LS", false, [&](int* sw) { mt19937 r(rseed); return localSearch2to1(aPts, randomGreedyR(aPts, d, r).centers, d, sw); }},
            {"hopper", true, [&](int*) { return farthestFirstHopperR(aPts, d).centers; }},
            {"hopper+LS", false, [&](int* sw) { return localSearch2to1(aPts, farthestFirstHopperR(aPts, d).centers, d, sw); }},
            {"maxcov", true, [&](int*) { return gridMaxCoverageR(aPts, d, false).centers; }},
            {"maxcov+LS", false, [&](int* sw) { return localSearch2to1(aPts, gridMaxCoverageR(aPts, d, false).centers, d, sw); }},
            {"greedySC", false, [&](int*) { return gridMaxCoverageR(aPts, d, true).centers; }},
            {"greedySC+LS", false, [&](int* sw) { return localSearch2to1(aPts, gridMaxCoverageR(aPts, d, true).centers, d, sw); }},
            {"CLUSTERFUCKS-L", true, [&](int*) { return shiftSweepGridLR(aPts, d, 0.5 * d, 1.0, WGrid::Hash).centers; }},
            {"CLUSTERFUCKS-L+LS", false, [&](int* sw) { return localSearch2to1(aPts, shiftSweepGridLR(aPts, d, 0.5 * d, 1.0, WGrid::Hash).centers, d, sw); }},
            {AM, true, [&](int*) { return clusterfucksAMR(aPts, d).centers; }},
            {string(AM) + "+LS", false, [&](int* sw) { return localSearch2to1(aPts, clusterfucksAMR(aPts, d).centers, d, sw); }},
            {"centroid", true, [&](int*) { return sweepCentroidGridR(aPts, d).centers; }},
            {"centroid+LS", false, [&](int* sw) { return localSearch2to1(aPts, sweepCentroidGridR(aPts, d).centers, d, sw); }},
            {"CLUSTERFUCKS-W", true, [&](int*) { return clusterfucksWR(aPts, d, 63, 8.0, WGrid::Hash).centers; }},
            {"CLUSTERFUCKS-W+LS", false, [&](int* sw) { return localSearch2to1(aPts, clusterfucksWR(aPts, d, 63, 8.0, WGrid::Hash).centers, d, sw); }},
        };
        for (const auto& sp : aSpecs) {
            int swaps = 0;
            auto c = sp.fn(&swaps);
            if (!verifyCover(aPts, c, d, sp.checkSep))
                throw runtime_error("INVALID 3-for-2 cover: " + gname + " " + sp.name);
            fa << gname << ',' << G << ',' << (2 * G) << ',' << sp.name << ',' << c.size() << ','
               << ((double)c.size() / (2 * G)) << ',' << swaps << '\n';
        }
    };
    {
        vector<Point> aPts;
        vector<int> optCenters, trappedCenters;
        for (int g = 0; g < G; ++g) {
            double ox = (g % 5) * 7.0, oy = (g / 5) * 4.0;
            optCenters.push_back((int)aPts.size()); aPts.push_back({ox + 1.00, oy});
            optCenters.push_back((int)aPts.size()); aPts.push_back({ox + 2.90, oy});
            trappedCenters.push_back((int)aPts.size()); aPts.push_back({ox + 0.40, oy});
            trappedCenters.push_back((int)aPts.size()); aPts.push_back({ox + 1.95, oy});
            trappedCenters.push_back((int)aPts.size()); aPts.push_back({ox + 3.50, oy});
            auto addBlob = [&](double x, double y, int cnt) {
                for (int k = 0; k < cnt; ++k) {
                    double r = 0.004 * sqrt(u01(rng)), a = uAng(rng);
                    aPts.push_back({ox + x + r * cos(a), oy + y + r * sin(a)});
                }
            };
            addBlob(0.02, 0.0, 6);
            addBlob(0.40, 0.0, 10);
            addBlob(1.45, 0.0, 10);
            addBlob(1.95, 0.0, 40);
            addBlob(2.45, 0.0, 10);
            addBlob(3.50, 0.0, 10);
            addBlob(3.88, 0.0, 6);
        }
        eval3for2("chain_1d", aPts, optCenters, trappedCenters);
    }
    {
        // 2D Peanut-Tripod: OPT = {c1*=(0, +0.90), c2*=(0, -0.90)} covers every point.
        // Trapped strict 2-for-1 local optimum = {s1=(-0.40, 0), s2=(+0.50, +1.20), s3=(+0.50, -1.20)}:
        // s1 covers heavy left-frontier blobs at p=(-0.95, +0.70) and b=(-0.95, -0.70), beating c1* and c2*
        // under W, maxcov, greedySC, and centroid; afterwards U(s1) contains {p,b}, U(s2) contains t1=(0.10,1.85),
        // U(s3) contains d1=(0.10,-1.85), and pairwise max distances are 2.76, 2.76, 3.70 > 2d.
        vector<Point> pPts;
        vector<int> optCenters, trappedCenters;
        for (int g = 0; g < G; ++g) {
            double ox = (g % 5) * 6.0, oy = (g / 5) * 7.0;
            optCenters.push_back((int)pPts.size()); pPts.push_back({ox + 0.00, oy + 0.90});
            optCenters.push_back((int)pPts.size()); pPts.push_back({ox + 0.00, oy - 0.90});
            trappedCenters.push_back((int)pPts.size()); pPts.push_back({ox - 0.40, oy + 0.00});
            trappedCenters.push_back((int)pPts.size()); pPts.push_back({ox + 0.50, oy + 1.20});
            trappedCenters.push_back((int)pPts.size()); pPts.push_back({ox + 0.50, oy - 1.20});
            auto addBlob = [&](double x, double y, int cnt) {
                for (int k = 0; k < cnt; ++k) {
                    double r = 0.004 * sqrt(u01(rng)), a = uAng(rng);
                    pPts.push_back({ox + x + r * cos(a), oy + y + r * sin(a)});
                }
            };
            // Leftmost anchor slightly left at (-0.95, +0.70); twin left-bottom bait at (-0.95, -0.70)
            // Plus small mass near s1=(-0.40, 0) so centroid of B(p, d) also lands inside s1's basin!
            addBlob(-0.95, +0.70, 30);
            addBlob(-0.95, -0.70, 30);
            addBlob(-0.40,  0.00, 18);
            addBlob(+0.10, +1.85, 5);
            addBlob(+0.95, +0.70, 5);
            addBlob(+0.10, -1.85, 5);
            addBlob(+0.95, -0.70, 5);
        }
        eval3for2("peanut_tripod_2d", pPts, optCenters, trappedCenters);
    }
    cout << "[LS-3for2] Done!\n";
}

// ----------------------------------------------------------------- Experiment G
// Rho-slack x clutter planted cover benchmark (non-needle feasible ball B(c_i*, rho*d),
// exact analytical centroid threshold alpha*(rho) = min(1, rho / (0.75*(1-rho))),
// plus n=100k & n=250k robust-OPT scale test with NO special center points inserted).
struct RhoPlantedInstance {
    vector<Point> points;
    vector<int> witnessIdx;
    double minWitnessDist = 0.0;
    double meanFeasibleCount = 0.0;
    bool robustNoPlant = false;
};

static RhoPlantedInstance generateRhoPlanted(const string& regime, int kStar, int perDisk,
                                             double d, double rho, double alpha,
                                             uint32_t baseSeed, uint32_t clutterSeed,
                                             bool omitPlantedPoint) {
    constexpr double kPi = 3.14159265358979323846;
    mt19937 rngBase(baseSeed), rngClut(clutterSeed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    uniform_real_distribution<double> uAng(0.0, 2.0 * kPi);
    uniform_real_distribution<double> uJit(-0.015 * d, 0.015 * d);

    int side = (int)ceil(sqrt((double)kStar));
    double s = (omitPlantedPoint ? 2.22 : 2.12) * d;
    double dy = s * sqrt(3.0) * 0.5;
    vector<Point> centers;
    centers.reserve(kStar);
    for (int r = 0; r < side && (int)centers.size() < kStar; ++r) {
        for (int c = 0; c < side && (int)centers.size() < kStar; ++c) {
            double x = (c + (r % 2 ? 0.5 : 0.0)) * s + uJit(rngBase);
            double y = r * dy + uJit(rngBase);
            centers.push_back({x, y});
        }
    }
    // Global random rotation (paired per trial)
    double rotAng = uAng(rngBase);
    double cs = cos(rotAng), sn = sin(rotAng);
    for (auto& c : centers) {
        double nx = cs * c.x - sn * c.y;
        double ny = sn * c.x + cs * c.y;
        c = {nx, ny};
    }

    // Neighbor adjacency for bridge_rim
    vector<vector<int>> neighbors(kStar);
    for (int i = 0; i < kStar; ++i) {
        for (int j = i + 1; j < kStar; ++j) {
            double dist = sqrt(dist2(centers[i], centers[j]));
            if (dist <= 2.35 * d) {
                neighbors[i].push_back(j);
                neighbors[j].push_back(i);
            }
        }
    }
    // Per-disk clutter direction u_i (paired across rho, alpha per trial)
    vector<double> clutAngle(kStar);
    for (int i = 0; i < kStar; ++i) {
        if (regime == "bridge_rim" && !neighbors[i].empty()) {
            int nb = neighbors[i][rngBase() % neighbors[i].size()];
            clutAngle[i] = atan2(centers[nb].y - centers[i].y, centers[nb].x - centers[i].x);
        } else {
            clutAngle[i] = uAng(rngBase);
        }
    }

    const double R = (1.0 - rho) * d;
    const double gamma = (regime == "bridge_rim") ? 0.85 : 0.75;
    const double blobR = 0.12 * R;
    const double feasR = rho * d;
    const double witnessCap = min(0.03 * d, 0.95 * feasR);

    struct RawP { Point p; int disk; };
    vector<RawP> raw;
    raw.reserve((size_t)kStar * perDisk);

    int nClutter = (int)llround(alpha * (perDisk - (omitPlantedPoint ? 0 : 1)));
    int nSignal = perDisk - nClutter - (omitPlantedPoint ? 0 : 1);

    for (int i = 0; i < kStar; ++i) {
        const Point& c = centers[i];
        if (!omitPlantedPoint) {
            // Random feasible witness inside B(c, witnessCap) (not exact needle)
            double wr = witnessCap * sqrt(u01(rngClut));
            double wa = uAng(rngClut);
            raw.push_back({{c.x + wr * cos(wa), c.y + wr * sin(wa)}, i});
        }
        for (int sIdx = 0; sIdx < nSignal; ++sIdx) {
            double r = R * sqrt(u01(rngClut));
            double a = uAng(rngClut);
            raw.push_back({{c.x + r * cos(a), c.y + r * sin(a)}, i});
        }
        Point anchor{c.x + gamma * R * cos(clutAngle[i]), c.y + gamma * R * sin(clutAngle[i])};
        for (int k = 0; k < nClutter; ++k) {
            for (;;) {
                double r = blobR * sqrt(u01(rngClut));
                double a = uAng(rngClut);
                Point cand{anchor.x + r * cos(a), anchor.y + r * sin(a)};
                if (dist2(cand, c) <= R * R) {
                    raw.push_back({cand, i});
                    break;
                }
            }
        }
    }
    shuffle(raw.begin(), raw.end(), rngClut);

    RhoPlantedInstance inst;
    inst.robustNoPlant = omitPlantedPoint;
    inst.points.reserve(raw.size());
    vector<int> bestIdx(kStar, -1);
    vector<double> bestD2(kStar, 1e300);
    long long feasTotal = 0;
    for (int idx = 0; idx < (int)raw.size(); ++idx) {
        inst.points.push_back(raw[idx].p);
        int dk = raw[idx].disk;
        double d2c = dist2(raw[idx].p, centers[dk]);
        if (d2c <= feasR * feasR) ++feasTotal;
        if (d2c < bestD2[dk]) {
            bestD2[dk] = d2c;
            bestIdx[dk] = idx;
        }
    }
    inst.meanFeasibleCount = (double)feasTotal / (double)kStar;
    inst.witnessIdx = bestIdx;
    double minW = 1e300;
    for (int i = 0; i < kStar; ++i) {
        if (bestIdx[i] < 0) throw runtime_error("Empty disk in rho-planted");
        for (int j = i + 1; j < kStar; ++j)
            minW = min(minW, sqrt(dist2(inst.points[bestIdx[i]], inst.points[bestIdx[j]])));
    }
    inst.minWitnessDist = minW;
    if (minW <= 2.0 * d + 1e-9)
        throw runtime_error("Rho-planted witness packing violated > 2d: " + to_string(minW / d));
    if (!verifyCover(inst.points, inst.witnessIdx, d, false))
        throw runtime_error("Rho-planted witness cover failed exact certification!");
    return inst;
}

static void runRhoPlanted(bool scaleOnly = false) {
    filesystem::create_directories("results/paper");
    struct MSpec { string name; bool checkSep; function<vector<int>(const vector<Point>&, double)> fn; };
    const double d = 1.0;
    if (!scaleOnly) {
    cout << "[Rho-Planted] Part A: (rho x alpha) phase diagram (n=10k, k*=25, 8 paired trials)...\n";
    ofstream fp = openOut("results/paper/rho_planted_phase.csv");
    fp << setprecision(8)
       << "regime,rho,alpha,alpha_star_centroid,k_opt,n,d,trial,mean_feasible_pts,min_witness_over_d,"
          "algorithm,centers,ratio_to_opt,ms\n";

    const int kStar = 25, perDisk = 400; // n = 10,000
    const vector<string> regimes = {"skew_blob", "bridge_rim"};
    const vector<double> rhos = {0.02, 0.05, 0.10, 0.20, 0.30, 0.40};
    const vector<double> alphas = {0.00, 0.10, 0.20, 0.35, 0.50, 0.70, 0.90};
    const int trials = 8;

    for (const string& regime : regimes) {
        double gamma = (regime == "bridge_rim") ? 0.85 : 0.75;
        for (double rho : rhos) {
            double alphaStar = min(1.0, rho / (gamma * (1.0 - rho)));
            for (double alpha : alphas) {
                for (int t = 0; t < trials; ++t) {
                    uint32_t bSeed = seedFor("rho_base:" + regime + ":t" + to_string(t));
                    uint32_t cSeed = seedFor("rho_clut:" + regime + ":r" + to_string((int)llround(rho * 100)) +
                                             ":a" + to_string((int)llround(alpha * 100)) + ":t" + to_string(t));
                    auto inst = generateRhoPlanted(regime, kStar, perDisk, d, rho, alpha, bSeed, cSeed, false);
                    // Compute each base initialization once, then apply 2-for-1 LS to reuse work cleanly
                    auto emit = [&](const string& name, bool checkSep, const vector<int>& c, double elapsed) {
                        if (!verifyCover(inst.points, c, d, checkSep))
                            throw runtime_error("INVALID rho-planted cover: " + name);
                        if ((int)c.size() < kStar)
                            throw runtime_error("Cover below certified OPT in rho-planted: " + name);
                        fp << regime << ',' << rho << ',' << alpha << ',' << alphaStar << ','
                           << kStar << ',' << inst.points.size() << ',' << d << ',' << t << ','
                           << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                           << name << ',' << c.size() << ',' << ((double)c.size() / kStar) << ',' << elapsed << '\n';
                    };
                    auto runWithLS = [&](const string& baseName, auto&& fn) {
                        auto t0 = Clock::now();
                        auto c = fn();
                        double msBase = ms(t0);
                        emit(baseName, baseName != "greedySC", c, msBase);
                        auto t1 = Clock::now();
                        auto cLS = localSearch2to1(inst.points, c, d);
                        double msLS = msBase + ms(t1);
                        emit(baseName + "+LS", false, cLS, msLS);
                    };
                    auto runOnly = [&](const string& name, auto&& fn) {
                        auto t0 = Clock::now();
                        auto c = fn();
                        emit(name, true, c, ms(t0));
                    };
                    runOnly("hopper", [&] { return farthestFirstHopperR(inst.points, d).centers; });
                    runWithLS("maxcov", [&] { return gridMaxCoverageR(inst.points, d, false).centers; });
                    runWithLS("greedySC", [&] { return gridMaxCoverageR(inst.points, d, true).centers; });
                    runOnly("CLUSTERFUCKS-L", [&] { return shiftSweepGridLR(inst.points, d, 0.5 * d, 1.0, WGrid::Hash).centers; });
                    runOnly(AM, [&] { return clusterfucksAMR(inst.points, d).centers; });
                    runWithLS("centroid", [&] { return sweepCentroidGridR(inst.points, d).centers; });
                    runWithLS("CLUSTERFUCKS-W", [&] { return clusterfucksWR(inst.points, d, 63, 8.0, WGrid::Hash).centers; });
                }
            }
            cout << "  regime=" << regime << " rho=" << rho << " (alpha*=" << alphaStar << ") done\n";
        }
    }
    fp.close();
    }

    // Part B: Large-scale ROBUST-OPT certification (ZERO planted center inserted! n=100k k*=100 and n=250k k*=250)
    cout << "[Rho-Planted] Part B: Large-scale robust-OPT certification (n=100k & n=250k, zero planted points)...\n";
    ofstream fs = openOut("results/paper/rho_planted_scale.csv");
    fs << setprecision(8)
       << "regime,n,k_opt,rho,alpha,robust_no_plant,trial,mean_feasible_pts,min_witness_over_d,"
          "algorithm,centers,ratio_to_opt,ms\n";
    vector<MSpec> scaleMethods = {
        {"hopper", true, [](const auto& p, double r) { return farthestFirstHopperR(p, r).centers; }},
        {"CLUSTERFUCKS-L", true, [](const auto& p, double r) { return shiftSweepGridLR(p, r, 0.5 * r, 1.0, WGrid::Hash).centers; }},
        {AM, true, [](const auto& p, double r) { return clusterfucksAMR(p, r).centers; }},
        {"centroid", true, [](const auto& p, double r) { return sweepCentroidGridR(p, r).centers; }},
        {"centroid+LS", false, [](const auto& p, double r) { return localSearch2to1(p, sweepCentroidGridR(p, r).centers, r); }},
        {"CLUSTERFUCKS-W", true, [](const auto& p, double r) { return clusterfucksWR(p, r, 63, 8.0, WGrid::Hash).centers; }},
        {"CLUSTERFUCKS-W+LS", false, [](const auto& p, double r) { return localSearch2to1(p, clusterfucksWR(p, r, 63, 8.0, WGrid::Hash).centers, r); }},
    };
    for (int kS : {100, 250}) {
        int pd = 1000; // n = 100,000 and 250,000
        for (const string& regime : {"skew_blob", "bridge_rim"}) {
            for (double rho : {0.12, 0.20, 0.30}) {
                double alpha = 0.50;
                for (int t = 0; t < 5; ++t) {
                    uint32_t bSeed = seedFor("rho_scale_base:" + regime + ":k" + to_string(kS) + ":t" + to_string(t));
                    uint32_t cSeed = seedFor("rho_scale_clut:" + regime + ":k" + to_string(kS) +
                                             ":r" + to_string((int)llround(rho * 100)) + ":t" + to_string(t));
                    // omitPlantedPoint = true -> PURE RANDOM POINTS, ZERO SPECIAL PLANTED CENTER!
                    auto inst = generateRhoPlanted(regime, kS, pd, d, rho, alpha, bSeed, cSeed, true);
                    for (const auto& m : scaleMethods) {
                        auto t0 = Clock::now();
                        auto c = m.fn(inst.points, d);
                        double elapsed = ms(t0);
                        if (!verifyCover(inst.points, c, d, m.checkSep))
                            throw runtime_error("INVALID scale rho-planted cover: " + m.name);
                        if ((int)c.size() < kS)
                            throw runtime_error("Scale cover below certified OPT: " + m.name);
                        fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                           << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                           << m.name << ',' << c.size() << ',' << ((double)c.size() / kS) << ',' << elapsed << '\n';
                    }
                    // Also benchmark maxcov/maxcov+LS (3 trials) and greedySC/greedySC+LS (2 trials) at n=100k
                    if (kS == 100 && t < 3) {
                        auto t0 = Clock::now();
                        auto c = gridMaxCoverageR(inst.points, d, false).centers;
                        double msMc = ms(t0);
                        if (!verifyCover(inst.points, c, d, true))
                            throw runtime_error("INVALID scale maxcov cover");
                        fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                           << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                           << "maxcov," << c.size() << ',' << ((double)c.size() / kS) << ',' << msMc << '\n';
                        auto t1 = Clock::now();
                        auto cLS = localSearch2to1(inst.points, c, d);
                        double msMcLS = msMc + ms(t1);
                        if (!verifyCover(inst.points, cLS, d, false))
                            throw runtime_error("INVALID scale maxcov+LS cover");
                        fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                           << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                           << "maxcov+LS," << cLS.size() << ',' << ((double)cLS.size() / kS) << ',' << msMcLS << '\n';
                    }
                    if (kS == 100 && t < 2) {
                        auto t0 = Clock::now();
                        auto c = gridMaxCoverageR(inst.points, d, true).centers;
                        double msGsc = ms(t0);
                        if (!verifyCover(inst.points, c, d, false))
                            throw runtime_error("INVALID scale greedySC cover");
                        fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                           << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                           << "greedySC," << c.size() << ',' << ((double)c.size() / kS) << ',' << msGsc << '\n';
                        auto t1 = Clock::now();
                        auto cLS = localSearch2to1(inst.points, c, d);
                        double msGscLS = msGsc + ms(t1);
                        if (!verifyCover(inst.points, cLS, d, false))
                            throw runtime_error("INVALID scale greedySC+LS cover");
                        fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                           << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                           << "greedySC+LS," << cLS.size() << ',' << ((double)cLS.size() / kS) << ',' << msGscLS << '\n';
                    }
                }
            }
        }
        cout << "  scale n=" << (kS * pd) << " (k*=" << kS << ") certified robust-OPT done!\n";
    }
    cout << "[Rho-Planted] Done!\n";
}

// Append random, random+LS, and hopper+LS controls on the exact same n=100k & 250k instances
static void runRhoScaleExtra() {
    cout << "[Rho-Planted] Appending random, random+LS, and hopper+LS controls at n=100k & 250k...\n";
    ofstream fs("results/paper/rho_planted_scale.csv", ios::app);
    fs << setprecision(8);
    const double d = 1.0;
    for (int kS : {100, 250}) {
        int pd = 1000;
        for (const string& regime : {"skew_blob", "bridge_rim"}) {
            for (double rho : {0.12, 0.20, 0.30}) {
                double alpha = 0.50;
                for (int t = 0; t < 5; ++t) {
                    uint32_t bSeed = seedFor("rho_scale_base:" + regime + ":k" + to_string(kS) + ":t" + to_string(t));
                    uint32_t cSeed = seedFor("rho_scale_clut:" + regime + ":k" + to_string(kS) +
                                             ":r" + to_string((int)llround(rho * 100)) + ":t" + to_string(t));
                    uint32_t rSeed = seedFor("rho_scale_rand:" + regime + ":k" + to_string(kS) +
                                             ":r" + to_string((int)llround(rho * 100)) + ":t" + to_string(t));
                    auto inst = generateRhoPlanted(regime, kS, pd, d, rho, alpha, bSeed, cSeed, true);
                    auto emit = [&](const string& name, bool checkSep, const vector<int>& c, double elapsed) {
                        if (!verifyCover(inst.points, c, d, checkSep))
                            throw runtime_error("INVALID scale extra cover: " + name);
                        if ((int)c.size() < kS)
                            throw runtime_error("Scale extra cover below OPT: " + name);
                        fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                           << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                           << name << ',' << c.size() << ',' << ((double)c.size() / kS) << ',' << elapsed << '\n';
                    };
                    {
                        auto t0 = Clock::now();
                        mt19937 r(rSeed);
                        auto c = randomGreedyR(inst.points, d, r).centers;
                        double msBase = ms(t0);
                        emit("random", true, c, msBase);
                        auto t1 = Clock::now();
                        auto cLS = localSearch2to1(inst.points, c, d);
                        emit("random+LS", false, cLS, msBase + ms(t1));
                    }
                    {
                        auto t0 = Clock::now();
                        auto c = farthestFirstHopperR(inst.points, d).centers;
                        double msBase = ms(t0);
                        auto t1 = Clock::now();
                        auto cLS = localSearch2to1(inst.points, c, d);
                        emit("hopper+LS", false, cLS, msBase + ms(t1));
                    }
                }
            }
        }
        cout << "  extra controls n=" << (kS * pd) << " done!\n";
    }
}

// Append greedySC and greedySC+LS on the exact same n=250k instances (2 trials per cell)
static void runRhoScaleGreedy250k() {
    cout << "[Rho-Planted] Running greedySC & greedySC+LS at n=250k (2 trials/cell)...\n";
    ofstream fs("results/paper/rho_planted_scale.csv", ios::app);
    fs << setprecision(8);
    const double d = 1.0;
    const int kS = 250, pd = 1000;
    const double alpha = 0.50;
    for (const string& regime : {"skew_blob", "bridge_rim"}) {
        for (double rho : {0.12, 0.20, 0.30}) {
            for (int t = 0; t < 2; ++t) {
                uint32_t bSeed = seedFor("rho_scale_base:" + regime + ":k" + to_string(kS) + ":t" + to_string(t));
                uint32_t cSeed = seedFor("rho_scale_clut:" + regime + ":k" + to_string(kS) +
                                         ":r" + to_string((int)llround(rho * 100)) + ":t" + to_string(t));
                auto inst = generateRhoPlanted(regime, kS, pd, d, rho, alpha, bSeed, cSeed, true);
                auto t0 = Clock::now();
                auto c = gridMaxCoverageR(inst.points, d, true).centers;
                double msGsc = ms(t0);
                if (!verifyCover(inst.points, c, d, false))
                    throw runtime_error("INVALID scale 250k greedySC cover");
                if ((int)c.size() < kS)
                    throw runtime_error("Scale 250k greedySC below certified OPT");
                fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                   << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                   << "greedySC," << c.size() << ',' << ((double)c.size() / kS) << ',' << msGsc << '\n';
                auto t1 = Clock::now();
                auto cLS = localSearch2to1(inst.points, c, d);
                double msGscLS = msGsc + ms(t1);
                if (!verifyCover(inst.points, cLS, d, false))
                    throw runtime_error("INVALID scale 250k greedySC+LS cover");
                if ((int)cLS.size() < kS)
                    throw runtime_error("Scale 250k greedySC+LS below certified OPT");
                fs << regime << ',' << inst.points.size() << ',' << kS << ',' << rho << ',' << alpha
                   << ",1," << t << ',' << inst.meanFeasibleCount << ',' << (inst.minWitnessDist / d) << ','
                   << "greedySC+LS," << cLS.size() << ',' << ((double)cLS.size() / kS) << ',' << msGscLS << '\n';
                fs.flush();
                cout << "  " << regime << " rho=" << rho << " t=" << t
                     << " gSC=" << c.size() << " gSC+LS=" << cLS.size()
                     << " (" << ((double)cLS.size() / kS) << "x) in " << (msGscLS / 1000.0) << "s\n" << flush;
            }
        }
    }
    cout << "[Rho-Planted] n=250k greedySC+LS done!\n";
}

int main(int argc, char** argv) {
    if (argc == 2 && string(argv[1]) == "rho-scale-greedy250k") {
        runRhoScaleGreedy250k();
        return 0;
    }
    if (argc == 2 && string(argv[1]) == "rho-scale-extra") {
        runRhoScaleExtra();
        return 0;
    }
    if (argc == 2 && (string(argv[1]) == "rho-planted" || string(argv[1]) == "rho-planted-scale")) {
        prepareCLUSTERFUCKS_W(63);
        runRhoPlanted(string(argv[1]) == "rho-planted-scale");
        return 0;
    }
    if (argc == 2 && string(argv[1]) == "ls-3for2") {
        prepareCLUSTERFUCKS_W(63);
        runLS3for2();
        return 0;
    }
    if (argc == 2 && string(argv[1]) == "ls-controls") {
        prepareCLUSTERFUCKS_W(63);
        runLSControls();
        return 0;
    }
    if (argc == 2 && string(argv[1]) == "am-attribution") {
        filesystem::create_directories("results/paper");
        runAttribution(true);
        return 0;
    }
    if (argc >= 2 && string(argv[1]) == "planted-clutter") {
        if (argc > 4)
            throw invalid_argument("Usage: paper_experiments planted-clutter [output_dir [trials]]");
        int trials = argc == 4 ? stoi(argv[3]) : 20;
        if (trials < 1) throw invalid_argument("trials must be positive");
        prepareCLUSTERFUCKS_W(63);
        runPlantedClutter(argc >= 3 ? argv[2] : "results/paper", trials);
        return 0;
    }
    if (argc > 1) {
        bool exampleOnly = string(argv[1]) == "exponential-disks-example";
        if (exampleOnly ? argc > 3 : string(argv[1]) != "exponential-disks" || argc > 4)
            throw invalid_argument("Usage: paper_experiments [exponential-disks [output_dir [trials]] | "
                                   "exponential-disks-example [output_dir]]");
        int trials = argc == 4 ? stoi(argv[3]) : 30;
        if (trials < 1) throw invalid_argument("trials must be positive");
        if (!exampleOnly) prepareCLUSTERFUCKS_W(63);
        runExponentialDisks(argc >= 3 ? argv[2] : "results/paper", trials, exampleOnly);
        return 0;
    }
    filesystem::create_directories("results/paper");
    prepareCLUSTERFUCKS_W(63);
    runSanityChecks();
    runKershnerAndPacking();
    runPhaseAndHopper();
    runCrossoverAndSelector();
    runAdversaries();
    runValidationAndLocalSearch();
    runAttribution();
    cout << "All paper experiments completed successfully!\n";
    return 0;
}
