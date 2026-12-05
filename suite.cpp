// Experiment driver. Usage: ./build/suite <mode>, modes:
//   main       all algorithms x all datasets at fixed d   -> results/suite.csv
//   radius     fixed k, every dataset                      -> results/radius.csv
//   certified  fixed k on usa13509 vs published optima     -> results/certified.csv
//   rotation   rotate inputs through 12 angles              -> results/rotation.csv
//   delta      sweep offset delta = ratio * d               -> results/delta.csv
//   timing     repeated timing up to n = 300k               -> results/timing.csv
//   placements chosen centers for the pictures              -> results/placements/*.csv
// Settings live in config.json under "suite".
#include "algorithm_registry.h"
#include "grid.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <nlohmann/json.hpp>
#include <numeric>
#include <sstream>
#include <sys/resource.h>
using namespace std;

using Algo = function<Result(const vector<Point>&, double)>;
nlohmann::json cfg;
mt19937 algRng(1);
vector<string> onlyAlgos;
bool amDiagnostics = false;

unsigned seedFor(const string& key) {
    unsigned h = 2166136261u;
    for (unsigned char c : key) h = (h ^ c) * 16777619u;
    return h ? h : 1u;
}

bool selected(const string& name) {
    return onlyAlgos.empty() || find(onlyAlgos.begin(), onlyAlgos.end(), name) != onlyAlgos.end();
}

ofstream openCsv(const string& path, const string& header) {
    bool append = !onlyAlgos.empty() && filesystem::exists(path);
    ofstream out(path, append ? ios::app : ios::trunc);
    if (!append) out << header << '\n';
    return out;
}

// ----------------------------------------------------------------- datasets

vector<Point> grid9(double spacing, double start) {
    vector<Point> c;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) c.push_back({start + spacing * i, start + spacing * j});
    return c;
}

vector<Point> mixture(int n, mt19937& rng) {   // unequal sizes and spreads, like a 2D single-cell embedding
    vector<Point> c;
    vector<double> w, s;
    for (int k = 0; k < 12; ++k) {
        c.push_back({0.1 + 0.8 * uniform01(rng), 0.1 + 0.8 * uniform01(rng)});
        w.push_back(0.2 + 3 * uniform01(rng));
        s.push_back(0.01 + 0.05 * uniform01(rng));
    }
    return generateMixture(n, c, w, s, rng);
}

vector<Point> makeShape(const string& shape, int n, mt19937& rng) {
    auto grid = grid9(0.3, 0.2);
    const double PI = acos(-1.0);
    if (shape == "uniform") return generateUniform(n, rng);
    if (shape == "disks") return generateUniformDisks(n, grid, 0.08, rng);
    if (shape == "touching") return generateUniformDisks(n, grid9(0.16, 0.34), 0.08, rng);
    if (shape == "mixed-radii") return generateDisksMixedRadii(n, grid, {0.04, 0.06, 0.08, 0.10, 0.05, 0.07, 0.09, 0.03, 0.08}, rng);
    if (shape == "ellipses") return generateEllipses(n, grid, 0.10, 0.04, {0.0, 0.8, 1.6, 2.4, 0.4, 1.2, 2.0, 2.8, 0.6}, rng);
    if (shape == "gaussian") return generateGaussianClusters(n, grid, 0.04, rng);
    if (shape == "mixture") return mixture(n, rng);
    if (shape == "outliers") {   // mixture plus 10% uniform background noise
        auto pts = mixture(n - n / 10, rng);
        for (auto& p : generateUniform(n / 10, rng)) pts.push_back(p);
        return pts;
    }
    if (shape == "rings") {   // thin annuli: the local centroid falls in empty space
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            Point c = grid[i % 9];
            double t = 2 * PI * uniform01(rng), r = 0.12 + 0.01 * normal01(rng);
            pts.push_back({c.x + r * cos(t), c.y + r * sin(t)});
        }
        return pts;
    }
    if (shape == "spirals") {   // two interleaved curved filaments
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            double u = uniform01(rng), t = 4 * PI * u + (i % 2) * PI, r = 0.05 + 0.4 * u;
            pts.push_back({0.5 + r * cos(t) + 0.005 * normal01(rng), 0.5 + r * sin(t) + 0.005 * normal01(rng)});
        }
        return pts;
    }
    if (shape == "decoy") {   // sparse disks with a dense blob just to their right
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
    if (shape == "ring-trap") {   // rings slightly wider than 2d at d = 0.06: the centroid sits in the hole
        vector<Point> pts;
        for (int i = 0; i < n; ++i) {
            Point c = grid[i % 9];
            double t = 2 * PI * uniform01(rng), r = 0.063 + 0.002 * normal01(rng);
            pts.push_back({c.x + r * cos(t), c.y + r * sin(t)});
        }
        return pts;
    }
    if (shape == "decoy4") {   // sparse disk with dense blobs 0.085 away in all four directions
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
    throw runtime_error("unknown shape " + shape);
}

// x,y CSV, rescaled so the longer side spans [0, 1]; `scale` returns the factor.
vector<Point> loadFile(const string& path, double* scale = nullptr) {
    ifstream in(path);
    if (!in) throw runtime_error("cannot open " + path);
    vector<Point> pts;
    string line;
    while (getline(in, line)) {
        replace(line.begin(), line.end(), ',', ' ');
        istringstream ss(line);
        Point p;
        if (ss >> p.x >> p.y) pts.push_back(p);
    }
    double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
    for (auto& p : pts) { x0 = min(x0, p.x); y0 = min(y0, p.y); x1 = max(x1, p.x); y1 = max(y1, p.y); }
    double s = max(x1 - x0, y1 - y0);
    for (auto& p : pts) { p.x = (p.x - x0) / s; p.y = (p.y - y0) / s; }
    if (scale) *scale = s;
    return pts;
}

struct Data { string name; int n, seed; vector<Point> pts; };

vector<Data> datasets(const nlohmann::json& shapes, const nlohmann::json& sizes, int seeds, const nlohmann::json& files) {
    vector<Data> out;
    for (string shape : shapes)
        for (int n : sizes)
            for (int s = 0; s < seeds; ++s) {
                mt19937 rng(1000003 * s + n);
                out.push_back({shape, n, s, makeShape(shape, n, rng)});
            }
    for (string path : files) {
        if (!filesystem::exists(path)) { cerr << "skipping missing " << path << '\n'; continue; }
        auto pts = loadFile(path);
        out.push_back({filesystem::path(path).stem(), (int)pts.size(), 0, pts});
    }
    return out;
}

vector<Point> rotate(const vector<Point>& pts, double angle) {
    vector<Point> out;
    for (auto& p : pts) {
        double x = p.x - 0.5, y = p.y - 0.5;
        out.push_back({0.5 + x * cos(angle) - y * sin(angle), 0.5 + x * sin(angle) + y * cos(angle)});
    }
    return out;
}

// ----------------------------------------------------------------- algorithms

struct RadiusContext {
    array<SweepWorkspace, 4>* workspaces = nullptr;
    SweepProfile* profile = nullptr;
    int orientation = 0, budget = 0;
    bool reuseBuffers = false;
    SweepDiagnostics* diagnostics = nullptr;

    SweepTrial trial() const {
        return {workspaces ? &(*workspaces)[orientation] : nullptr, profile, budget, reuseBuffers, diagnostics};
    }
};

// Run on the input turned by 0, 90, 180, 270 degrees (exact) and keep the fewest centers.
Algo best4(Algo run, RadiusContext* context) {
    return [run, context](const vector<Point>& pts, double d) {
        Result best;
        vector<Point> q = pts;
        long long totalDists = 0, totalTargets = 0;
        double totalSetup = 0.0;
        for (int r = 0; r < 4; ++r) {
            if (context) context->orientation = r;
            Result res = run(q, d);
            totalDists += res.dists;
            totalTargets += res.targetDists;
            totalSetup += res.setupMs;
            if (r == 0 || res.centers.size() < best.centers.size()) best = res;
            for (auto& p : q) p = {-p.y, p.x};
        }
        if (context) context->orientation = 0;
        best.dists = totalDists;
        best.targetDists = totalTargets;
        best.setupMs = totalSetup;
        return best;
    };
}

map<string, Algo> algorithms(RadiusContext* context = nullptr) {
    auto trial = [context] { return context ? context->trial() : SweepTrial{}; };
    double ratio = cfg["delta_ratio"];
    double wLambda = cfg.value("w_lambda", 8.0);
    prepareCLUSTERFUCKS_W(11);
    prepareCLUSTERFUCKS_W(63);
    map<string, Algo> a = {
        {"random", [](auto& p, double d) { return randomGreedyR(p, d, algRng); }},
        {"sampled20", [](auto& p, double d) { return sampledMaxCoverageR(p, d, 20, algRng); }},
        {"maxcov", [](auto& p, double d) { return gridMaxCoverageR(p, d); }},
        {"farthest", [](auto& p, double d) { return farthestFirstGridR(p, d); }},
        {"farthest-scan", [](auto& p, double d) { return farthestFirstR(p, d); }},
        {"hopper", [](auto& p, double d) { return farthestFirstHopperR(p, d); }},
        {"treehopper", [=](auto& p, double d) { return treehopperR(p, d, cfg.value("treehopper_parts", 8), algRng); }},
        {"treehopper32", [](auto& p, double d) { return treehopperR(p, d, 32, algRng); }},
        {"maxcov-any", [](auto& p, double d) { return gridMaxCoverageR(p, d, true); }},
        {"CLUSTERFUCKS-L", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, false, false, 1.0, trial()); }},
        {"CLUSTERFUCKS-M", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, true, false, 1.0, trial()); }},
        {"CLUSTERFUCKS-M-p", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, true, true, 1.0, trial()); }},
        {AM, [=](auto& p, double d) { return clusterfucksAMR(p, d, AMVariant::Geometric, 2.0, trial()); }},
        {AM_BIO, [=](auto& p, double d) { return clusterfucksAMR(p, d, AMVariant::Biological, 2.0, trial()); }},
        {"CLUSTERFUCKS-W11", [=](auto& p, double d) { return clusterfucksWR(p, d, 11, wLambda, WGrid::Hash, trial()); }},
        {"CLUSTERFUCKS-W", [=](auto& p, double d) { return clusterfucksWR(p, d, 63, wLambda, WGrid::Hash, trial()); }},
        {"centroid", [=](auto& p, double d) { return sweepCentroidGridR(p, d, 1.5, trial()); }},
        {"centroid-strip", [](auto& p, double d) { return sweepCentroidR(p, d); }},
        {"centroid-g1", [=](auto& p, double d) { return sweepCentroidGridR(p, d, 1.0, trial()); }},
        {"centroid-g2", [=](auto& p, double d) { return sweepCentroidGridR(p, d, 2.0, trial()); }},
    };
    a["centroid-best4"] = best4(a["centroid"], context);
    a["CLUSTERFUCKS-W-best4"] = best4(a["CLUSTERFUCKS-W"], context);
    for (const auto& entry : cfg.value("am_offset_ablation", nlohmann::json::array())) {
        double offset = entry.at("offset");
        bool backward = entry.at("backward");
        a.emplace(entry.at("name").get<string>(), [=](auto& p, double d) {
            return clusterfucksAMOffsetR(p, d, offset, backward, 2.0, trial());
        });
    }
    return a;
}

// Ablations only run where they answer a question: the slow versions of
// farthest-first and centroid only in timing, the extra variants only in main.
bool runs(const string& name, const string& mode) {
    if (name == "farthest-scan" || name == "centroid-strip" || name == "hopper" ||
        name == "treehopper" || name == "treehopper32") return mode == "timing";
    if (name == "maxcov-any" || name == "centroid-g1" || name == "centroid-g2") return mode == "main";
    if (name == AM || name == AM_BIO) return mode == "main" || mode == "timing";
    if (name == "CLUSTERFUCKS-W11") return mode == "main" || mode == "timing";
    return true;
}

double ms(chrono::steady_clock::time_point t0) {
    return chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
}

// Add distinct farthest points until there are k centers (more centers never hurt the radius).
void topUp(const vector<Point>& pts, vector<int>& centers, int k) {
    int n = (int)pts.size();
    vector<double> mind(n, INFINITY);
    vector<char> used(n, 0);
    for (int c : centers) {
        used[c] = 1;
        for (int i = 0; i < n; ++i) mind[i] = min(mind[i], dist2(pts[i], pts[c]));
    }
    while ((int)centers.size() < k && (int)centers.size() < n) {
        int far = -1;
        for (int i = 0; i < n; ++i)
            if (!used[i] && (far < 0 || mind[i] > mind[far])) far = i;
        if (far < 0) break;
        centers.push_back(far);
        used[far] = 1;
        for (int i = 0; i < n; ++i) mind[i] = min(mind[i], dist2(pts[i], pts[far]));
    }
}

// Smallest radius a cover algorithm reaches with k centers: probe endpoint 2R
// explicitly, then binary search d on [R/2, 2R] (R = farthest-first radius),
// top up to k distinct centers, and keep the smallest measured covering radius.
double radiusAtK(const vector<Point>& pts, const Algo& run, int k, double R,
                 vector<int>* bestCenters = nullptr, int* nativeK = nullptr) {
    if (R <= 0.0) {
        vector<int> cs;
        topUp(pts, cs, k);
        if (bestCenters) *bestCenters = cs;
        if (nativeK) *nativeK = (int)cs.size();
        return 0.0;
    }
    double lo = R / 2, hi = 2 * R, best = INFINITY;
    auto probe = [&](double d) -> bool {
        Result r = run(pts, d);
        if ((int)r.centers.size() <= k) {
            int nk = (int)r.centers.size();
            topUp(pts, r.centers, k);
            double rad = coverRadius(pts, r.centers);
            if (rad < best) {
                best = rad;
                if (bestCenters) *bestCenters = r.centers;
                if (nativeK) *nativeK = nk;
            }
            return true;
        }
        return false;
    };
    probe(hi);
    for (int it = 0; it < 9; ++it) {
        double mid = (lo + hi) / 2;
        if (probe(mid)) hi = mid;
        else lo = mid;
    }
    return best;
}

// ----------------------------------------------------------------- modes

static ofstream openAmDiagnostics(const filesystem::path& output) {
    ofstream file(output / "am_diagnostics.csv");
    file.exceptions(ios::failbit | ios::badbit);
    file << setprecision(17)
         << "dataset,n,rep,regime,d,budget,algorithm,chosen_d,iterations,candidates,pivot_misses,"
            "points_covered,fallbacks,ms\n";
    return file;
}

static void writeAmDiagnostics(ostream& out, const SweepDiagnostics& stats, double elapsed) {
    out << ',' << stats.iterations << ',' << stats.candidates << ',' << stats.pivotMisses
        << ',' << stats.pointsCovered << ',' << stats.fallbacks << ',' << elapsed << '\n';
}

void modeMain() {
    RadiusContext context;
    auto algos = algorithms(amDiagnostics ? &context : nullptr);
    ofstream out = openCsv("results/suite.csv", "dataset,n,seed,d,algorithm,centers,dist_evals,ms");
    ofstream diagnostics;
    if (amDiagnostics) diagnostics = openAmDiagnostics("results");
    filesystem::create_directories("results/datasets");
    for (auto& D : datasets(cfg["shapes"], cfg["sizes"], cfg["seeds"], cfg["files"])) {
        cout << "main " << D.name << " n=" << D.n << " seed=" << D.seed << endl;
        if (onlyAlgos.empty() && D.n <= (int)cfg["dump_max_n"]) {   // for lp_bound.py
            ofstream f("results/datasets/" + D.name + "_n" + to_string(D.n) + "_s" + to_string(D.seed) + ".csv");
            f << setprecision(15);
            for (auto& p : D.pts) f << p.x << ',' << p.y << '\n';
        }
        for (double d : cfg["d"])
            for (auto& [name, run] : algos) {
                if (!runs(name, "main") || !selected(name)) continue;
                if (name.rfind("maxcov", 0) == 0 && (double)D.n * D.n * 3.1416 * d * d > (double)cfg["maxcov_max_work"]) continue;
                algRng.seed(seedFor("main:" + D.name + ":" + to_string(D.n) + ":" + to_string(D.seed) + ":" + to_string(d) + ":" + algorithmSeedName(name)));
                auto t0 = chrono::steady_clock::now();
                Result r = run(D.pts, d);
                double t = ms(t0);
                if (!verifyCover(D.pts, r.centers, d, name != "maxcov-any"))
                    throw runtime_error(name + " failed cover/separation check on " + D.name);
                if (amDiagnostics) {
                    SweepDiagnostics stats;
                    context.diagnostics = &stats;
                    auto checked = run(D.pts, d);
                    context.diagnostics = nullptr;
                    if (checked.centers != r.centers || stats.pointsCovered != D.n)
                        throw runtime_error(name + " failed the diagnostic replay");
                    diagnostics << D.name << ',' << D.n << ',' << D.seed << ",radius," << d
                                << ",0," << name << ',' << d;
                    writeAmDiagnostics(diagnostics, stats, t);
                }
                out << D.name << ',' << D.n << ',' << D.seed << ',' << d << ',' << name << ','
                    << r.centers.size() << ',' << r.dists << ',' << t << '\n';
            }
    }
}

void modeRadius() {
    auto algos = algorithms();
    ofstream out = openCsv("results/radius.csv", "dataset,n,seed,k,algorithm,radius");
    auto& c = cfg["radius"];
    for (auto& D : datasets(c["shapes"], c["sizes"], c["seeds"], c["files"])) {
        cout << "radius " << D.name << " n=" << D.n << endl;
        for (int k : c["k"]) {
            double R;
            farthestFirstK(D.pts, k, &R);
            if (selected("farthest"))
                out << D.name << ',' << D.n << ',' << D.seed << ',' << k << ",farthest," << R << '\n';
            for (auto& [name, run] : algos) {
                if (name == "farthest" || !runs(name, "radius") || !selected(name)) continue;
                algRng.seed(seedFor("radius:" + D.name + ":" + to_string(D.seed) + ":" + to_string(k) + ":" + algorithmSeedName(name)));
                out << D.name << ',' << D.n << ',' << D.seed << ',' << k << ',' << name << ','
                    << radiusAtK(D.pts, run, k, R) << '\n';
            }
        }
    }
}

void modeCertified() {
    // Gaar & Sinnl (2022) and Contardo et al. (2019), usa13509, distances
    // rounded down: optimum where proven, else [best lower, best upper] bound.
    map<int, pair<double, double>> known = {
        {2, {175750, 175750}}, {3, {134489, 134489}}, {5, {103671, 103671}}, {10, {67075, 67075}},
        {15, {52178, 52178}}, {20, {44740, 46719}}, {25, {38150, 40578}}, {30, {34771, 37036}}};
    double scale;
    auto pts = loadFile("data/usa13509.csv", &scale);
    auto algos = algorithms();
    ofstream out = openCsv("results/certified.csv", "k,algorithm,radius,opt_lower,opt_upper");
    for (auto& [k, b] : known) {
        cout << "certified k=" << k << endl;
        double R;
        farthestFirstK(pts, k, &R);
        if (selected("farthest"))
            out << k << ",farthest," << R * scale << ',' << b.first << ',' << b.second << '\n';
        for (auto& [name, run] : algos) {
            if (name == "farthest" || !runs(name, "certified") || !selected(name)) continue;
            algRng.seed(seedFor("certified:" + to_string(k) + ":" + algorithmSeedName(name)));
            out << k << ',' << name << ',' << radiusAtK(pts, run, k, R) * scale << ',' << b.first << ',' << b.second << '\n';
        }
    }
}

void modeRotation() {
    auto algos = algorithms();
    auto& c = cfg["rotation"];
    ofstream out = openCsv("results/rotation.csv", "dataset,seed,angle,d,algorithm,centers");
    for (auto& D : datasets(c["shapes"], c["sizes"], c["seeds"], c["files"])) {
        cout << "rotation " << D.name << " seed=" << D.seed << endl;
        for (int a = 0; a < 12; ++a) {
            auto pts = rotate(D.pts, a * acos(-1.0) / 12);
            for (double d : c["d"])
                for (auto& [name, run] : algos)
                    if (runs(name, "rotation") && selected(name)) {
                    algRng.seed(seedFor("rotation:" + D.name + ":" + to_string(D.seed) + ":" + to_string(a) + ":" + to_string(d) + ":" + algorithmSeedName(name)));
                    out << D.name << ',' << D.seed << ',' << a * 15 << ',' << d << ',' << name << ','
                        << run(pts, d).centers.size() << '\n';
                    }
        }
    }
}

void modeDelta() {
    auto& c = cfg["delta"];
    ofstream out("results/delta.csv");
    out << "dataset,seed,d,ratio,algorithm,centers\n";
    for (auto& D : datasets(c["shapes"], c["sizes"], c["seeds"], c["files"])) {
        cout << "delta " << D.name << " seed=" << D.seed << endl;
        for (double d : c["d"])
            for (double r : c["ratios"])
                for (int v = 0; v < 2; ++v) {
                    bool m = v == 1, p = v == 1;
                    string name = v == 0 ? "CLUSTERFUCKS-L" : "CLUSTERFUCKS-M-p";
                    out << D.name << ',' << D.seed << ',' << d << ',' << r << ',' << name << ','
                        << shiftSweepR(D.pts, d, r * d, m, p).centers.size() << '\n';
                }
    }
}

void modeTiming() {
    auto algos = algorithms();
    auto& c = cfg["timing"];
    ofstream out = openCsv("results/timing.csv", "dataset,n,d,algorithm,centers,dist_evals,target_evals,setup_ms,median_ms,q1_ms,q3_ms,reps");
    for (auto& D : datasets(c["shapes"], c["sizes"], 1, c["files"])) {
        cout << "timing " << D.name << " n=" << D.n << endl;
        for (double d : c["d"])
            for (auto& [name, run] : algos) {
                if (!runs(name, "timing") || !selected(name)) continue;
                double work = (double)D.n * D.n * 3.1416 * d * d;
                if ((name == "maxcov" || name == "CLUSTERFUCKS-M" || name == "CLUSTERFUCKS-M-p") && work > (double)c["maxcov_max_work"]) continue;
                if (name == "farthest-scan" && D.n > 100000 && d < 0.05) continue;   // O(nk) gets long
                int reps = (name == "maxcov" || name == "CLUSTERFUCKS-M" || name == "CLUSTERFUCKS-M-p" || name.find("best4") != string::npos)
                               ? 3 : (int)c["reps"];
                struct Sample { double t; Result r; };
                vector<Sample> samples;
                samples.reserve(reps);
                for (int i = 0; i < reps; ++i) {
                    algRng.seed(seedFor("timing:" + D.name + ":" + to_string(D.n) + ":" + to_string(d) + ":" + algorithmSeedName(name) + ":" + to_string(i)));
                    auto t0 = chrono::steady_clock::now();
                    Result r = run(D.pts, d);
                    samples.push_back({ms(t0), std::move(r)});
                }
                sort(samples.begin(), samples.end(), [](const Sample& a, const Sample& b) { return a.t < b.t; });
                const Sample& med = samples[reps / 2];
                if ((name == AM || name == AM_BIO) && !verifyCover(D.pts, med.r.centers, d))
                    throw runtime_error(name + " failed cover/separation check");
                out << D.name << ',' << D.n << ',' << d << ',' << name << ',' << med.r.centers.size() << ','
                    << med.r.dists << ',' << med.r.targetDists << ',' << med.r.setupMs << ','
                    << med.t << ',' << samples[reps / 4].t << ',' << samples[(3 * reps) / 4].t << ','
                    << reps << '\n';
            }
    }
}

struct LabeledData {
    string name;
    vector<Point> pts;
    vector<int> labels;
    vector<string> typeNames;
    vector<int> typeCounts;
};

LabeledData loadLabeledCsv(const string& name, const string& path, bool normalize = true) {
    ifstream in(path);
    if (!in) throw runtime_error("cannot open " + path);
    LabeledData ld;
    ld.name = name;
    map<string, int> nameToId;
    string line;
    getline(in, line);   // header: barcode,x,y,celltype
    while (getline(in, line)) {
        if (line.empty()) continue;
        // Split 4 comma-separated fields (cell types have no commas).
        size_t c1 = line.find(','), c2 = line.find(',', c1 + 1), c3 = line.find(',', c2 + 1);
        if (c3 == string::npos) continue;
        double x = stod(line.substr(c1 + 1, c2 - c1 - 1));
        double y = stod(line.substr(c2 + 1, c3 - c2 - 1));
        string lab = line.substr(c3 + 1);
        if (!lab.empty() && lab.back() == '\r') lab.pop_back();
        auto it = nameToId.find(lab);
        int id;
        if (it == nameToId.end()) {
            id = (int)ld.typeNames.size();
            nameToId[lab] = id;
            ld.typeNames.push_back(lab);
            ld.typeCounts.push_back(0);
        } else id = it->second;
        ld.pts.push_back({x, y});
        ld.labels.push_back(id);
        ld.typeCounts[id]++;
    }
    if (!normalize) {
        // Adaptive search uses the unit square's diameter as a fallback radius.
        for (const auto& p : ld.pts)
            if (!(0 <= p.x && p.x <= 1 && 0 <= p.y && p.y <= 1))
                throw invalid_argument("Expected pre-scaled labeled coordinates in [0,1]^2");
        return ld;
    }
    double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
    for (auto& p : ld.pts) { x0 = min(x0, p.x); y0 = min(y0, p.y); x1 = max(x1, p.x); y1 = max(y1, p.y); }
    double s = max(x1 - x0, y1 - y0);
    for (auto& p : ld.pts) { p.x = (p.x - x0) / s; p.y = (p.y - y0) / s; }
    return ld;
}

// Compute separation margin r_t = max_{x in t} min_{y not in t} dist(x, y) for each type t.
vector<double> computeTypeMargins(const LabeledData& ld) {
    int n = (int)ld.pts.size(), C = (int)ld.typeNames.size();
    Grid g(ld.pts, 0.02);
    vector<double> rt(C, 0.0);
    for (int i = 0; i < n; ++i) {
        double best = numeric_limits<double>::infinity();
        for (int rad = 1; rad <= 20; ++rad) {
            g.near(ld.pts[i], rad, [&](int j) {
                if (ld.labels[j] != ld.labels[i]) best = min(best, dist2(ld.pts[i], ld.pts[j]));
            });
            if (best <= (rad * 0.02) * (rad * 0.02)) break;
        }
        if (isinf(best))
            for (int j = 0; j < n; ++j)
                if (ld.labels[j] != ld.labels[i]) best = min(best, dist2(ld.pts[i], ld.pts[j]));
        rt[ld.labels[i]] = max(rt[ld.labels[i]], sqrt(best));
    }
    return rt;
}

// Adjusted Rand Index between two integer labelings of equal length.
double computeARI(const vector<int>& a, const vector<int>& b) {
    map<pair<int, int>, long long> nij;
    map<int, long long> ai, bj;
    long long n = (long long)a.size();
    for (long long i = 0; i < n; ++i) { nij[{a[i], b[i]}]++; ai[a[i]]++; bj[b[i]]++; }
    auto c2 = [](long long v) { return v * (v - 1) / 2.0; };
    double sumNij = 0, sumAi = 0, sumBj = 0;
    for (auto& [k, v] : nij) sumNij += c2(v);
    for (auto& [k, v] : ai) sumAi += c2(v);
    for (auto& [k, v] : bj) sumBj += c2(v);
    double expected = sumAi * sumBj / c2(n);
    double maxIdx = 0.5 * (sumAi + sumBj);
    return (maxIdx - expected) > 1e-12 ? (sumNij - expected) / (maxIdx - expected) : 0.0;
}

struct BioEval {
    double macroRecall, accuracy, heldoutRadius;
    int typesCovered, r1Hit, r2Hit;
    vector<int> typeHits;
};

BioEval evalCenters(const vector<Point>& trPts, const vector<int>& trLab,
                    const vector<Point>& tePts, const vector<int>& teLab,
                    const vector<int>& centers, int C, int r1, int r2) {
    BioEval e{0, 0, 0, 0, 0, 0, vector<int>(C, 0)};
    for (int c : centers) e.typeHits[trLab[c]] = 1;
    for (int t = 0; t < C; ++t) e.typesCovered += e.typeHits[t];
    e.r1Hit = e.typeHits[r1];
    e.r2Hit = e.typeHits[r2];

    vector<int> total(C, 0), hit(C, 0);
    int allHit = 0;
    double maxDist2 = 0.0;
    for (size_t i = 0; i < tePts.size(); ++i) {
        double best = numeric_limits<double>::infinity();
        int bestC = centers[0];
        for (int c : centers) {
            double e2 = dist2(tePts[i], trPts[c]);
            if (e2 < best) { best = e2; bestC = c; }
        }
        maxDist2 = max(maxDist2, best);
        int yt = teLab[i];
        total[yt]++;
        if (trLab[bestC] == yt) { hit[yt]++; allHit++; }
    }
    double sumRec = 0.0;
    int activeC = 0;
    for (int t = 0; t < C; ++t)
        if (total[t] > 0) { sumRec += (double)hit[t] / total[t]; activeC++; }
    e.macroRecall = activeC ? sumRec / activeC : 0.0;
    e.accuracy = tePts.empty() ? 0.0 : (double)allHit / tePts.size();
    e.heldoutRadius = sqrt(maxDist2);
    return e;
}

void modeBio() {
    auto algos = algorithms();
    ofstream fSketch("results/bio_sketch.csv");
    fSketch << "dataset,split,algorithm,d,k,macro_recall,accuracy,heldout_radius,types_covered,total_types,rarest1_hit,rarest2_hit\n";
    ofstream fTypes("results/bio_types.csv");
    fTypes << "dataset,type_name,count,frac,margin_rt\n";
    ofstream fInc("results/bio_inclusion.csv");
    fInc << "dataset,budget_label,algorithm,type_name,inclusion_rate,mean_k\n";

    struct BioJob {
        string name, path;
        int splits;
        vector<double> ds;
        vector<int> unifKs;
        vector<string> algNames;
        double incD;
        int incUnifK;
    };
    vector<BioJob> jobs = {
        {"pbmc3k_umap", "data/pbmc3k_umap_labels.csv", 20,
         {0.015, 0.02, 0.025, 0.03, 0.038, 0.048, 0.06, 0.075, 0.095, 0.12, 0.15, 0.19, 0.24},
         {8, 12, 16, 24, 32, 40, 50, 64, 96, 128, 192, 256, 384},
         {"random", "maxcov", "farthest", "treehopper", AM, AM_BIO, "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4", "centroid", "centroid-best4"},
         0.06, 36},
        {"zheng68k_tsne", "data/zheng68k_tsne_labels.csv", 10,
         {0.02, 0.03, 0.045, 0.06, 0.085, 0.12, 0.17, 0.22},
         {16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768},
         {"random", "farthest", "treehopper", AM, AM_BIO, "CLUSTERFUCKS-L", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4", "centroid", "centroid-best4"},
         0.06, 85}
    };

    for (auto& job : jobs) {
        if (!filesystem::exists(job.path)) { cerr << "skipping missing " << job.path << '\n'; continue; }
        LabeledData ld = loadLabeledCsv(job.name, job.path);
        int n = (int)ld.pts.size(), C = (int)ld.typeNames.size();
        cout << "bio " << job.name << " n=" << n << " types=" << C << endl;

        vector<int> orderByCount(C);
        iota(orderByCount.begin(), orderByCount.end(), 0);
        sort(orderByCount.begin(), orderByCount.end(), [&](int a, int b) { return ld.typeCounts[a] < ld.typeCounts[b]; });
        int r1 = orderByCount[0], r2 = orderByCount[1];

        vector<double> margins;
        if (onlyAlgos.empty()) margins = computeTypeMargins(ld);
        for (int t = 0; t < (int)margins.size(); ++t)
            fTypes << job.name << ",\"" << ld.typeNames[t] << "\"," << ld.typeCounts[t] << ','
                   << (double)ld.typeCounts[t] / n << ',' << margins[t] << '\n';

        // Group indices by class for stratified 80/20 splits.
        vector<vector<int>> byClass(C);
        for (int i = 0; i < n; ++i) byClass[ld.labels[i]].push_back(i);

        map<string, vector<double>> incSums;
        map<string, double> incKSum;
        map<string, int> incCount;

        for (int s = 0; s < job.splits; ++s) {
            mt19937 srng(20260 + s);
            vector<Point> trPts, tePts;
            vector<int> trLab, teLab;
            for (int t = 0; t < C; ++t) {
                auto idx = byClass[t];
                for (int i = (int)idx.size() - 1; i > 0; --i) swap(idx[i], idx[uniformInt(0, i, srng)]);
                int nTr = max(1, (int)floor(0.8 * idx.size()));
                for (int i = 0; i < (int)idx.size(); ++i) {
                    if (i < nTr) { trPts.push_back(ld.pts[idx[i]]); trLab.push_back(t); }
                    else { tePts.push_back(ld.pts[idx[i]]); teLab.push_back(t); }
                }
            }

            // Full-training 1-NN ceiling using Grid.
            if (onlyAlgos.empty()) {
                Grid g(trPts, 0.02);
                vector<int> tot(C, 0), hit(C, 0);
                int allHit = 0;
                for (size_t i = 0; i < tePts.size(); ++i) {
                    double best = numeric_limits<double>::infinity();
                    int bestJ = 0;
                    for (int rad = 1; rad <= 20; ++rad) {
                        g.near(tePts[i], rad, [&](int j) {
                            double e2 = dist2(tePts[i], trPts[j]);
                            if (e2 < best) { best = e2; bestJ = j; }
                        });
                        if (best <= (rad * 0.02) * (rad * 0.02)) break;
                    }
                    if (isinf(best))
                        for (size_t j = 0; j < trPts.size(); ++j) {
                            double e2 = dist2(tePts[i], trPts[j]);
                            if (e2 < best) { best = e2; bestJ = (int)j; }
                        }
                    tot[teLab[i]]++;
                    if (trLab[bestJ] == teLab[i]) { hit[teLab[i]]++; allHit++; }
                }
                double mrec = 0;
                int act = 0;
                for (int t = 0; t < C; ++t) if (tot[t] > 0) { mrec += (double)hit[t] / tot[t]; act++; }
                fSketch << job.name << ',' << s << ",all-train-1nn,0," << trPts.size() << ','
                        << (mrec / act) << ',' << ((double)allHit / tePts.size()) << ",0," << C << ',' << C << ",1,1\n";
            }

            // Covering algorithms across log-spaced d grid (no top-up contamination).
            for (double d : job.ds) {
                for (const string& aname : job.algNames) {
                    if (!selected(aname)) continue;
                    algRng.seed(seedFor("bio:" + job.name + ":" + to_string(s) + ":" + to_string(d) + ":" + algorithmSeedName(aname)));
                    Result r = algos[aname](trPts, d);
                    if ((aname == AM || aname == AM_BIO) && !verifyCover(trPts, r.centers, d))
                        throw runtime_error(aname + " failed cover/separation check");
                    BioEval ev = evalCenters(trPts, trLab, tePts, teLab, r.centers, C, r1, r2);
                    fSketch << job.name << ',' << s << ',' << aname << ',' << d << ',' << r.centers.size() << ','
                            << ev.macroRecall << ',' << ev.accuracy << ',' << ev.heldoutRadius << ','
                            << ev.typesCovered << ',' << C << ',' << ev.r1Hit << ',' << ev.r2Hit << '\n';
                    if (abs(d - job.incD) < 1e-9) {
                        if (incSums[aname].empty()) incSums[aname].assign(C, 0.0);
                        for (int t = 0; t < C; ++t) incSums[aname][t] += ev.typeHits[t];
                        incKSum[aname] += (double)r.centers.size();
                        incCount[aname]++;
                    }
                }
            }

            // Uniform random sampling baseline (10 draws per split per k).
            if (onlyAlgos.empty()) for (int uk : job.unifKs) {
                if (uk > (int)trPts.size()) continue;
                for (int rep = 0; rep < 10; ++rep) {
                    mt19937 urng(seedFor("bio-unif:" + job.name + ":" + to_string(s) + ":" + to_string(uk) + ":" + to_string(rep)));
                    vector<int> idx(trPts.size());
                    iota(idx.begin(), idx.end(), 0);
                    for (int i = 0; i < uk; ++i) swap(idx[i], idx[uniformInt(i, (int)trPts.size() - 1, urng)]);
                    idx.resize(uk);
                    BioEval ev = evalCenters(trPts, trLab, tePts, teLab, idx, C, r1, r2);
                    fSketch << job.name << ',' << s << ",uniform-sample,0," << uk << ','
                            << ev.macroRecall << ',' << ev.accuracy << ',' << ev.heldoutRadius << ','
                            << ev.typesCovered << ',' << C << ',' << ev.r1Hit << ',' << ev.r2Hit << '\n';
                    if (uk == job.incUnifK) {
                        if (incSums["uniform-sample"].empty()) incSums["uniform-sample"].assign(C, 0.0);
                        for (int t = 0; t < C; ++t) incSums["uniform-sample"][t] += ev.typeHits[t];
                        incKSum["uniform-sample"] += uk;
                        incCount["uniform-sample"]++;
                    }
                }
            }
        }

        for (auto& [aname, sums] : incSums) {
            int cnt = incCount[aname];
            for (int t = 0; t < C; ++t)
                fInc << job.name << ",d=" << job.incD << ',' << aname << ",\"" << ld.typeNames[t] << "\","
                     << (sums[t] / cnt) << ',' << (incKSum[aname] / cnt) << '\n';
        }

        // Secondary k = 8 ARI / macro-recall check + UMAP placement centers on full pbmc3k_umap.
        if (onlyAlgos.empty() && job.name == "pbmc3k_umap") {
            ofstream fk8("results/bio_k8.csv");
            fk8 << "algorithm,k,native_k,radius,ari,macro_recall,types_covered\n";
            double R8;
            auto fcs = farthestFirstK(ld.pts, 8, &R8);
            auto recordK8 = [&](const string& aname, const vector<int>& cs, int nk, double rad) {
                vector<int> predCid(n), tot(C, 0), hit(C, 0);
                vector<int> thit(C, 0);
                for (int c : cs) thit[ld.labels[c]] = 1;
                int tc = accumulate(thit.begin(), thit.end(), 0);
                for (int i = 0; i < n; ++i) {
                    double best = numeric_limits<double>::infinity();
                    int bc = 0;
                    for (size_t j = 0; j < cs.size(); ++j) {
                        double e2 = dist2(ld.pts[i], ld.pts[cs[j]]);
                        if (e2 < best) { best = e2; bc = (int)j; }
                    }
                    predCid[i] = bc;
                    tot[ld.labels[i]]++;
                    if (ld.labels[cs[bc]] == ld.labels[i]) hit[ld.labels[i]]++;
                }
                double mrec = 0;
                for (int t = 0; t < C; ++t) mrec += (double)hit[t] / tot[t];
                mrec /= C;
                fk8 << aname << ",8," << nk << ',' << rad << ',' << computeARI(ld.labels, predCid)
                    << ',' << mrec << ',' << tc << '\n';
            };
            recordK8("farthest", fcs, 8, R8);
            for (const string& aname : {"random", "maxcov", "CLUSTERFUCKS-L", "CLUSTERFUCKS-M-p", "CLUSTERFUCKS-W", "CLUSTERFUCKS-W-best4", "centroid", "centroid-best4"}) {
                algRng.seed(seedFor("bio-k8:" + algorithmSeedName(aname)));
                vector<int> cs;
                int nk = 0;
                double rad = radiusAtK(ld.pts, algos[aname], 8, R8, &cs, &nk);
                recordK8(aname, cs, nk, rad);
            }

            // Save d = 0.06 chosen centers for the 4-panel UMAP visual.
            ofstream fu("results/bio_umap_centers.csv");
            fu << "algorithm,index,x,y,celltype\n";
            int centK = 38;
            for (const string& aname : {"maxcov", "centroid", "CLUSTERFUCKS-W"}) {
                Result r = algos[aname](ld.pts, 0.06);
                if (aname == "centroid") centK = (int)r.centers.size();
                for (int c : r.centers)
                    fu << aname << ',' << c << ',' << ld.pts[c].x << ',' << ld.pts[c].y << ",\"" << ld.typeNames[ld.labels[c]] << "\"\n";
            }
            mt19937 urng(42);
            vector<int> idx(n);
            iota(idx.begin(), idx.end(), 0);
            for (int i = 0; i < centK; ++i) swap(idx[i], idx[uniformInt(i, n - 1, urng)]);
            for (int i = 0; i < centK; ++i) {
                int c = idx[i];
                fu << "uniform-sample," << c << ',' << ld.pts[c].x << ',' << ld.pts[c].y << ",\"" << ld.typeNames[ld.labels[c]] << "\"\n";
            }
        }
    }
}

void modePlacements() {
    auto algos = algorithms();
    filesystem::create_directories("results/placements");
    for (auto& job : cfg["placements"]) {
        string shape = job["shape"];
        double d = job["d"];
        mt19937 rng(7);
        auto pts = makeShape(shape, job["n"], rng);
        string base = "results/placements/" + shape + "_d" + to_string(d).substr(0, 4);
        if (onlyAlgos.empty() || !filesystem::exists(base + "_points.csv")) {
            ofstream fp(base + "_points.csv");
            for (auto& p : pts) fp << p.x << ',' << p.y << '\n';
        }
        auto methods = onlyAlgos.empty() ? job["algorithms"].get<vector<string>>() : onlyAlgos;
        for (auto& name : methods) name = canonicalAlgorithmName(name);
        for (const string& name : methods) {
            ofstream f(base + "_" + name + ".csv");
            const auto result = algos.at(name)(pts, d);
            if ((name == AM || name == AM_BIO) && !verifyCover(pts, result.centers, d))
                throw runtime_error(name + " failed placements cover/separation check");
            for (int c : result.centers) f << pts[c].x << ',' << pts[c].y << '\n';
        }
    }
}

struct BioPanelSplit {
    vector<Point> train, test;
    vector<int> trainLabels, testLabels, trainIndices;
};

BioPanelSplit bioPanelSplit(const LabeledData& data, int split) {
    vector<vector<int>> byClass(data.typeNames.size());
    for (int i = 0; i < (int)data.labels.size(); ++i)
        byClass[data.labels[i]].push_back(i);

    BioPanelSplit result;
    mt19937 splitRng(20260 + split);
    for (auto& indices : byClass) {
        for (int i = (int)indices.size() - 1; i > 0; --i)
            swap(indices[i], indices[uniformInt(0, i, splitRng)]);
        int trainingSize = max(1, (int)floor(0.8 * indices.size()));
        result.trainIndices.insert(result.trainIndices.end(), indices.begin(),
                                   indices.begin() + trainingSize);
        for (auto i = indices.begin() + trainingSize; i != indices.end(); ++i) {
            result.test.push_back(data.pts[*i]);
            result.testLabels.push_back(data.labels[*i]);
        }
    }

    sort(result.trainIndices.begin(), result.trainIndices.end());
    mt19937 orderRng(78439 + split);
    for (int i = (int)result.trainIndices.size() - 1; i > 0; --i)
        swap(result.trainIndices[i], result.trainIndices[uniformInt(0, i, orderRng)]);
    for (int i : result.trainIndices) {
        result.train.push_back(data.pts[i]);
        result.trainLabels.push_back(data.labels[i]);
    }
    return result;
}

// Export the exact normalized inputs and split order used by the panel so
// external selectors can run on training cells without drawing new splits.
void exportBioPanelInputs(const filesystem::path& input, const filesystem::path& output) {
    const auto& panel = cfg.at("bio_panel");
    filesystem::create_directories(output);
    for (const auto& name : panel.at("datasets").get<vector<string>>()) {
        auto data = loadLabeledCsv(name, (input / (name + "_labels.csv")).string(),
                                   panel.value("normalize_coordinates", true));
        nlohmann::json exported;
        exported["coordinates"] = nlohmann::json::array();
        for (const auto& p : data.pts) exported["coordinates"].push_back({p.x, p.y});
        exported["labels"] = data.labels;
        exported["types"] = data.typeNames;
        exported["train_indices"] = nlohmann::json::array();
        for (int split = 0; split < (int)panel.at("splits"); ++split)
            exported["train_indices"].push_back(bioPanelSplit(data, split).trainIndices);
        ofstream out(output / (name + ".json"));
        out.exceptions(ios::failbit | ios::badbit);
        out << exported << '\n';
    }
}

struct BioSketch {
    vector<int> centers;
    int nativeCount = 0;
    double chosenRadius = 0;
};

enum class WrapperStage { Original, SortOnce, Cutoff, ReuseBuffers, UniqueRadii, TopUp };
const vector<string> wrapperStages = {
    "original", "sort_once", "cutoff", "reuse_buffers", "unique_radii", "optimized"
};

struct RadiusProfile {
    double radius, elapsed, winnerMs;
    int centers;
    bool fallback;
    SweepProfile sweep;
};

struct WrapperProfile {
    vector<RadiusProfile> trials;
    int duplicates = 0, added = 0;
    double topUpMs = 0;
};

BioSketch radiusSketch(const vector<Point>& points, const Algo& run, const string& name,
                       const string& seedSuffix, const vector<double>& radii, int budget,
                       RadiusContext& context, WrapperStage stage, WrapperProfile* profile = nullptr) {
    array<SweepWorkspace, 4> workspaces;
    if (stage >= WrapperStage::SortOnce) context.workspaces = &workspaces;
    context.reuseBuffers = stage >= WrapperStage::ReuseBuffers;
    BioSketch sketch;
    for (auto radius = radii.begin(); radius != radii.end(); ++radius) {
        const double d = *radius;
        // Equal radii have equal seeds. A later duplicate cannot beat its earlier copy.
        if (stage >= WrapperStage::UniqueRadii && find(radii.begin(), radius, d) != radius) {
            if (profile) ++profile->duplicates;
            continue;
        }
        RadiusProfile row{d, 0, 0, 0, false, {}};
        auto start = profile ? chrono::steady_clock::now() : chrono::steady_clock::time_point{};
        context.profile = profile ? &row.sweep : nullptr;
        context.budget = stage >= WrapperStage::Cutoff ? budget : 0;
        algRng.seed(seedFor("bio:" + seedSuffix + to_string(d) + ":" + algorithmSeedName(name)));
        auto centers = run(points, d).centers;
        if (profile) {
            row.elapsed = ms(start);
            row.centers = (int)centers.size();
            start = chrono::steady_clock::now();
        }
        if (centers.size() <= (size_t)budget && centers.size() > sketch.centers.size()) {
            sketch.centers = std::move(centers);
            sketch.chosenRadius = d;
        }
        if (profile) {
            row.winnerMs = ms(start);
            profile->trials.push_back(row);
        }
    }
    if (sketch.centers.empty()) {
        // The fallback uses its own seed and must always finish, even at a repeated radius.
        sketch.chosenRadius = sqrt(2.0) + 1e-12;
        RadiusProfile row{sketch.chosenRadius, 0, 0, 0, true, {}};
        auto start = profile ? chrono::steady_clock::now() : chrono::steady_clock::time_point{};
        context.profile = profile ? &row.sweep : nullptr;
        context.budget = 0;
        algRng.seed(seedFor("bio-k:" + seedSuffix + algorithmSeedName(name)));
        sketch.centers = run(points, sketch.chosenRadius).centers;
        if (profile) {
            row.elapsed = ms(start);
            row.centers = (int)sketch.centers.size();
            profile->trials.push_back(row);
        }
    }
    context = {};
    sketch.nativeCount = (int)sketch.centers.size();
    const auto start = profile ? chrono::steady_clock::now() : chrono::steady_clock::time_point{};
    if (stage == WrapperStage::TopUp) topUpIncremental(points, sketch.centers, budget);
    else topUp(points, sketch.centers, budget);
    if (profile) {
        profile->topUpMs = ms(start);
        profile->added = (int)sketch.centers.size() - sketch.nativeCount;
    }
    return sketch;
}

// Bracket `budget` by halving/doubling from 0.06, then refine with geometric
// bisection while reusing the sorted sweep order, buffers, and k+1 cutoff.
BioSketch adaptiveRadiusSketch(const vector<Point>& points, const Algo& run, const string& name,
                               const string& seedSuffix, int budget, int bisectSteps,
                               RadiusContext& context) {
    array<SweepWorkspace, 4> workspaces;
    context.workspaces = &workspaces;
    context.reuseBuffers = true;
    context.profile = nullptr;
    context.budget = budget;

    auto tryRadius = [&](double d) {
        algRng.seed(seedFor("bio-adapt:" + seedSuffix + to_string(d) + ":" + algorithmSeedName(name)));
        return run(points, d).centers;
    };

    BioSketch sketch;
    double lo = 0.0, hi = 0.0, d = 0.06;
    auto centers = tryRadius(d);
    if ((int)centers.size() <= budget) {
        sketch.centers = std::move(centers);
        sketch.chosenRadius = d;
        hi = d;
        while (d > 1e-4) {
            d *= 0.5;
            centers = tryRadius(d);
            if ((int)centers.size() <= budget) {
                sketch.centers = std::move(centers);
                sketch.chosenRadius = d;
                hi = d;
            } else {
                lo = d;
                break;
            }
        }
    } else {
        lo = d;
        while (d < 1.5) {
            d *= 2.0;
            centers = tryRadius(d);
            if ((int)centers.size() <= budget) {
                sketch.centers = std::move(centers);
                sketch.chosenRadius = d;
                hi = d;
                break;
            }
            lo = d;
        }
    }
    if (sketch.centers.empty()) {
        sketch.chosenRadius = sqrt(2.0) + 1e-12;
        context.budget = 0;
        algRng.seed(seedFor("bio-k:" + seedSuffix + algorithmSeedName(name)));
        sketch.centers = run(points, sketch.chosenRadius).centers;
    } else if (lo > 0.0 && (int)sketch.centers.size() < budget) {
        for (int step = 0; step < bisectSteps && (int)sketch.centers.size() < budget; ++step) {
            double mid = sqrt(lo * hi);
            centers = tryRadius(mid);
            if ((int)centers.size() <= budget) {
                sketch.centers = std::move(centers);
                sketch.chosenRadius = mid;
                hi = mid;
            } else {
                lo = mid;
            }
        }
    }
    context = {};
    sketch.nativeCount = (int)sketch.centers.size();
    topUpIncremental(points, sketch.centers, budget);
    return sketch;
}

void modeBioPanel(const filesystem::path& input, const filesystem::path& output,
                  bool replayRadiusSearch, bool compareWrappers, bool adaptiveRadii = false,
                  bool compareAdaptive = false) {
    const auto& panel = cfg.at("bio_panel");
    const auto datasets = panel.at("datasets").get<vector<string>>();
    auto methods = replayRadiusSearch ? vector<string>{AM, AM_BIO, "hopper", "treehopper"}
                                           : panel.at("algorithms").get<vector<string>>();
    for (auto& name : methods) name = canonicalAlgorithmName(name);
    const auto radii = panel.at("radii").get<vector<double>>();
    const auto budgetRadii = panel.value("budget_radii", radii);
    const int bisectSteps = panel.value("adaptive_bisect_steps", 3);
    const auto budgets = replayRadiusSearch ? vector<int>{128}
                                           : panel.at("budgets").get<vector<int>>();
    const int repeats = panel.at("timing_repeats");
    RadiusContext context;
    const auto registry = algorithms(&context);
    if (repeats < 1) throw invalid_argument("Expected at least one timing repeat");

    for (const string& name : datasets)
        if (!filesystem::exists(input / (name + "_labels.csv")))
            throw runtime_error("Missing labeled embedding " + (input / (name + "_labels.csv")).string());

    filesystem::create_directories(output);
    string filename = replayRadiusSearch ? "am_replay_k128.csv" : "am_comparison_runs.csv";
    if (compareWrappers) filename = "wrapper_runs.csv";
    if (compareAdaptive) filename = "adaptive_comparison_runs.csv";
    ofstream out(output / filename);
    ofstream diagnostics;
    if (amDiagnostics) diagnostics = openAmDiagnostics(output);
    ofstream profiles;
    out.exceptions(ios::failbit | ios::badbit);
    out << setprecision(17)
        << "dataset,split,algorithm,regime,d,budget,k,native_k,chosen_d,hausdorff_distance,"
           "macro_recall,accuracy,median_ms,runtimes_ms,representative_indices";
    if (compareWrappers || compareAdaptive) out << ",stage";
    if (compareWrappers) {
        profiles.open(output / "wrapper_profiles.csv");
        profiles.exceptions(ios::failbit | ios::badbit);
        profiles << setprecision(17)
                 << "dataset,split,algorithm,budget,stage,trial,d,fallback,centers,infeasible,"
                    "radius_ms,setup_ms,enumeration_ms,scoring_ms,marking_ms,winner_ms,"
                    "top_up_ms,added_centers,duplicate_trials\n";
    }
    out << '\n';

    for (const string& dataset : datasets) {
        const auto data = loadLabeledCsv(dataset, (input / (dataset + "_labels.csv")).string(),
                                         panel.value("normalize_coordinates", true));
        string seedName = dataset.substr(0, dataset.find_last_of('_'));
        if (dataset.size() >= 7 && dataset.compare(dataset.size() - 7, 7, "_paired") == 0)
            seedName = seedName.substr(0, seedName.find_last_of('_'));
        cout << "bio-panel " << dataset << " n=" << data.pts.size() << endl;

        for (int split = 0; split < (int)panel.at("splits"); ++split) {
            const auto sample = bioPanelSplit(data, split);
            const string seedSuffix = seedName + ":" + to_string(split) + ":";
            for (size_t i = 0; i < methods.size(); ++i) {
                const string& name = methods[(i + (amDiagnostics ? split : 0)) % methods.size()];
                if (!selected(name)) continue;
                const auto& run = registry.at(name);
                auto atRadius = [&](double d) {
                    algRng.seed(seedFor("bio:" + seedSuffix + to_string(d) + ":" + algorithmSeedName(name)));
                    return run(sample.train, d).centers;
                };
                const bool gonzalez = name == "farthest" && panel.value("native_gonzalez", false);
                const bool native = !replayRadiusSearch && (name == "hopper" || name == "treehopper" || gonzalez);
                auto construct = [&](double radius, int budget, WrapperStage stage,
                                     WrapperProfile* profile = nullptr,
                                     bool useAdaptive = false) -> BioSketch {
                    if (!budget) {
                        auto centers = atRadius(radius);
                        int count = (int)centers.size();
                        return {std::move(centers), count, radius};
                    }
                    if (native) {
                        if (gonzalez) {
                            double achievedRadius;
                            return {farthestFirstK(sample.train, budget, &achievedRadius), budget, 0};
                        }
                        if (name == "hopper")
                            return {hopperK(sample.train, budget).centers, budget, 0};
                        algRng.seed(seedFor("bio-k:" + seedSuffix + algorithmSeedName(name)));
                        return {treehopperK(sample.train, budget, cfg.value("treehopper_parts", 8),
                                            algRng).centers, budget, 0};
                    }
                    if (adaptiveRadii || useAdaptive)
                        return adaptiveRadiusSketch(sample.train, run, name, seedSuffix, budget,
                                                    bisectSteps, context);
                    return radiusSketch(sample.train, run, name, seedSuffix, budgetRadii, budget,
                                        context, stage, profile);
                };

                auto measure = [&](double radius, int budget, WrapperStage stage,
                                   const BioSketch* expected = nullptr, bool useAdaptive = false) {
                    auto sketch = construct(radius, budget, stage, nullptr, useAdaptive);
                    if (expected && (sketch.centers != expected->centers ||
                                     sketch.chosenRadius != expected->chosenRadius ||
                                     sketch.nativeCount != expected->nativeCount))
                        throw runtime_error(name + " changed the ordered sketch");
                    vector<double> times;
                    for (int repeat = 0; repeat < repeats; ++repeat) {
                        auto start = chrono::steady_clock::now();
                        auto repeated = construct(radius, budget, stage, nullptr, useAdaptive);
                        times.push_back(ms(start));
                        if (repeated.centers != sketch.centers)
                            throw runtime_error(name + " chose different centers on a timing repeat");
                    }
                    sort(times.begin(), times.end());
                    double median = (times[(times.size() - 1) / 2] + times[times.size() / 2]) / 2;

                    if (amDiagnostics || name == AM || name == AM_BIO) {
                        SweepDiagnostics stats;
                        context.diagnostics = &stats;
                        auto nativeCover = run(sample.train, sketch.chosenRadius).centers;
                        context.diagnostics = nullptr;
                        if (nativeCover.size() != (size_t)sketch.nativeCount ||
                            !equal(nativeCover.begin(), nativeCover.end(), sketch.centers.begin()) ||
                            stats.pointsCovered != (long long)sample.train.size() ||
                            !verifyCover(sample.train, nativeCover, sketch.chosenRadius))
                            throw runtime_error(name + " failed the native-cover diagnostic replay");
                        if (amDiagnostics) diagnostics << dataset << ',' << sample.train.size() << ',' << split << ','
                                    << (budget ? "matched-k" : "radius") << ',' << radius << ',' << budget
                                    << ',' << name << ',' << sketch.chosenRadius;
                        if (amDiagnostics) writeAmDiagnostics(diagnostics, stats, median);
                    }

                    vector<int> original;
                    for (int center : sketch.centers) original.push_back(sample.trainIndices.at(center));
                    auto sorted = original;
                    sort(sorted.begin(), sorted.end());
                    if (sorted.empty() || (budget && sorted.size() != (size_t)budget) ||
                        adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
                        throw runtime_error(name + " returned an invalid sketch");

                    const auto quality = evalCenters(sample.train, sample.trainLabels, sample.test,
                                                     sample.testLabels, sketch.centers,
                                                     (int)data.typeNames.size(), 0, 0);
                    out << dataset << ',' << split << ',' << name << ','
                        << (budget ? "matched-k" : "radius") << ',' << radius << ',' << budget << ','
                        << original.size() << ',' << sketch.nativeCount << ',' << sketch.chosenRadius << ','
                        << coverRadius(data.pts, original) << ',' << quality.macroRecall << ','
                        << quality.accuracy << ',' << median << ',';
                    for (size_t i = 0; i < times.size(); ++i)
                        out << (i ? "|" : "") << times[i];
                    out << ',';
                    for (size_t i = 0; i < original.size(); ++i)
                        out << (i ? "|" : "") << original[i];
                    if (compareWrappers)
                        out << ',' << (native ? "native" : wrapperStages[(int)stage]);
                    if (compareAdaptive)
                        out << ',' << (native ? "native" : useAdaptive ? "adaptive" : "optimized");
                    out << '\n';

                    if (compareWrappers && !native &&
                        (stage == WrapperStage::Original || stage == WrapperStage::TopUp)) {
                        WrapperProfile profile;
                        auto profiled = construct(radius, budget, stage, &profile);
                        if (profiled.centers != sketch.centers)
                            throw runtime_error(name + " changed while profiling");
                        for (size_t i = 0; i < profile.trials.size(); ++i) {
                            const auto& row = profile.trials[i];
                            auto phases = row.sweep;
                            // Strip scoring is timed inside the candidate loop.
                            if (name == AM || name == AM_BIO || name == "CLUSTERFUCKS-L")
                                phases.enumerationMs -= phases.scoringMs;
                            profiles << dataset << ',' << split << ',' << name << ',' << budget << ','
                                     << wrapperStages[(int)stage] << ',' << i << ',' << row.radius << ','
                                     << row.fallback << ',' << row.centers << ',' << (row.centers > budget)
                                     << ',' << row.elapsed << ',' << phases.setupMs << ','
                                     << phases.enumerationMs << ',' << phases.scoringMs << ','
                                     << phases.markingMs << ',' << row.winnerMs << ','
                                     << (i == 0 ? profile.topUpMs : 0) << ','
                                     << (i == 0 ? profile.added : 0) << ','
                                     << (i == 0 ? profile.duplicates : 0) << '\n';
                        }
                    }
                    return sketch;
                };

                if (compareAdaptive) {
                    for (int budget : budgets) {
                        const bool adaptiveFirst = (split + i + budget / 32) % 2 != 0;
                        measure(0, budget, WrapperStage::TopUp, nullptr, adaptiveFirst);
                        if (!native)
                            measure(0, budget, WrapperStage::TopUp, nullptr, !adaptiveFirst);
                    }
                } else if (compareWrappers) {
                    for (int budget : budgets) {
                        if (native) {
                            measure(0, budget, WrapperStage::Original);
                            continue;
                        }
                        BioSketch expected;
                        // Rotate stage order across splits to reduce order effects.
                        for (int i = 0; i < (int)wrapperStages.size(); ++i) {
                            auto stage = (WrapperStage)((i + split) % wrapperStages.size());
                            auto measured = measure(0, budget, stage, i ? &expected : nullptr);
                            if (!i) expected = std::move(measured);
                        }
                    }
                } else {
                    if (!replayRadiusSearch)
                        for (double d : radii) measure(d, 0, WrapperStage::Original);
                    auto stage = replayRadiusSearch ? WrapperStage::Original : WrapperStage::TopUp;
                    for (int budget : budgets) measure(0, budget, stage);
                }
            }
        }
    }
}

// The archive times a matched sketch as the chosen fixed-radius construction
// plus top-up. The newer panel times the entire radius search instead.
void modeExtendedBioAm(const filesystem::path& input, const filesystem::path& output) {
    const auto& panel = cfg.at("bio_panel");
    filesystem::create_directories(output);
    ofstream out(output / "bio_metrics.csv");
    out.exceptions(ios::failbit | ios::badbit);
    out << setprecision(17)
        << "dataset,evaluation,split,algorithm,regime,d,budget,rep,k,native_k,training_radius,"
           "heldout_radius,selection_ms,process_peak_rss_kib,macro_recall,accuracy\n";
    for (const string& name : panel.at("datasets").get<vector<string>>()) {
        const auto data = loadLabeledCsv(name, (input / (name + "_labels.csv")).string());
        for (int split = 0; split < (int)panel.at("splits"); ++split) {
            const auto sample = bioPanelSplit(data, split);
            struct Cover {
                vector<int> centers;
                double elapsed;
            };
            auto build = [&](double d) {
                const auto start = chrono::steady_clock::now();
                auto centers = clusterfucksAMR(sample.train, d).centers;
                const double elapsed = ms(start);
                if (!verifyCover(sample.train, centers, d))
                    throw runtime_error("Extended AM failed cover/separation check");
                return Cover{std::move(centers), elapsed};
            };
            auto record = [&](double d, int k, const vector<int>& centers, int native, double elapsed) {
                rusage usage{};
                if (getrusage(RUSAGE_SELF, &usage) != 0) throw runtime_error("Cannot read peak RSS");
                long long rss = usage.ru_maxrss;
#ifdef __APPLE__
                rss /= 1024;
#endif
                auto quality = evalCenters(sample.train, sample.trainLabels, sample.test,
                                           sample.testLabels, centers, data.typeNames.size(), 0, 0);
                out << name << ",transductive," << split << ',' << AM << ','
                    << (k ? "matched-k" : "radius") << ',' << d << ',' << k << ",0,"
                    << centers.size() << ',' << native << ',' << coverRadius(sample.train, centers)
                    << ',' << quality.heldoutRadius << ',' << elapsed << ',' << rss << ','
                    << quality.macroRecall << ',' << quality.accuracy << '\n';
            };
            vector<Cover> covers;
            for (double d : panel.at("radii")) {
                auto cover = build(d);
                record(d, 0, cover.centers, cover.centers.size(), cover.elapsed);
                covers.push_back(std::move(cover));
            }
            for (int budget : panel.at("budgets")) {
                const Cover* best = nullptr;
                for (const auto& cover : covers)
                    if (cover.centers.size() <= (size_t)budget &&
                        (!best || best->centers.size() < cover.centers.size())) best = &cover;
                if (!best) {
                    covers.push_back(build(sqrt(2.0) + 1e-12));
                    best = &covers.back();
                }
                auto start = chrono::steady_clock::now();
                auto filled = best->centers;
                topUp(sample.train, filled, budget);
                record(0, budget, filled, best->centers.size(), best->elapsed + ms(start));
            }
        }
    }
}

void modeAmTrace(const string& request, const string& output) {
    ifstream stream(request);
    auto jobs = nlohmann::json::parse(stream);
    ofstream out(output);
    for (const auto& job : jobs) {
        ifstream input(job.at("input").get<string>());
        auto data = nlohmann::json::parse(input);
        auto train = data.at("train_indices").at(job.at("split").get<int>()).get<vector<int>>();
        vector<Point> points;
        for (int i : train) points.push_back({data["coordinates"][i][0], data["coordinates"][i][1]});
        nlohmann::json steps = nlohmann::json::array();
        SweepTrial::Trace trace = [&](int p, Point q, double delta, int center, bool fallback,
                                      const vector<int>& candidates, const vector<int>& covered) {
            auto originalIndices = [&](const vector<int>& indices) {
                vector<int> ids;
                for (int i : indices) ids.push_back(train[i]);
                return ids;
            };
            steps.push_back({{"p", train[p]}, {"q", {q.x, q.y}}, {"delta", delta}, {"center", train[center]},
                             {"fallback", fallback}, {"candidates", originalIndices(candidates)},
                             {"covered", originalIndices(covered)}});
        };
        SweepTrial trial;
        trial.trace = &trace;
        clusterfucksAMOffsetR(points, job.at("radius"), job.at("offset"), job.at("backward"), 2.0, trial);
        out << nlohmann::json{{"job", job.at("id")}, {"steps", steps}}.dump() << '\n';
    }
}

int main(int argc, char** argv) {
    ifstream cf("config.json");
    cfg = nlohmann::json::parse(cf)["suite"];
    filesystem::create_directories("results");
    string mode = argc > 1 ? argv[1] : "main";
    vector<string> posArgs;
    for (int i = 2; i < argc; ++i) {
        if (string(argv[i]) == "--only" && i + 1 < argc) {
            stringstream ss(argv[++i]);
            string tok;
            while (getline(ss, tok, ',')) if (!tok.empty()) onlyAlgos.push_back(canonicalAlgorithmName(tok));
        } else if (string(argv[i]) == "--am-diagnostics") {
            amDiagnostics = true;
        } else {
            posArgs.push_back(argv[i]);
        }
    }
    if (amDiagnostics &&
        (onlyAlgos.empty() || any_of(onlyAlgos.begin(), onlyAlgos.end(), [](const string& name) {
            return name != AM && name != AM_BIO;
        }) || (mode != "main" && mode != "bio-panel")))
        throw invalid_argument("--am-diagnostics requires --only AM variants with main or bio-panel");
    if (mode == "main") modeMain();
    else if (mode == "radius") modeRadius();
    else if (mode == "certified") modeCertified();
    else if (mode == "rotation") modeRotation();
    else if (mode == "delta") modeDelta();
    else if (mode == "timing") modeTiming();
    else if (mode == "placements") modePlacements();
    else if (mode == "bio") modeBio();
    else if (mode == "bio-panel-inputs" && posArgs.size() == 2)
        exportBioPanelInputs(posArgs[0], posArgs[1]);
    else if (mode == "bio-extended-am" && posArgs.size() == 2)
        modeExtendedBioAm(posArgs[0], posArgs[1]);
    else if (mode == "bio-am-trace" && posArgs.size() == 2)
        modeAmTrace(posArgs[0], posArgs[1]);
    else if (mode == "bio-adaptive-comparison" && posArgs.size() == 2)
        modeBioPanel(posArgs[0], posArgs[1], false, false, false, true);
    else if (mode == "bio-panel" || mode == "bio-panel-replay" ||
             mode == "bio-wrapper" || mode == "bio-panel-adaptive") {
        string defaultOut = "results/bio_panel";
        if (mode == "bio-wrapper") defaultOut = "results/bio_panel/wrapper";
        else if (mode == "bio-panel-adaptive") defaultOut = "results/bio_panel/adaptive";
        modeBioPanel(posArgs.size() > 0 ? posArgs[0] : "data",
                     posArgs.size() > 1 ? posArgs[1] : defaultOut,
                     mode == "bio-panel-replay", mode == "bio-wrapper",
                     mode == "bio-panel-adaptive");
    }
    else { cerr << "unknown mode " << mode << '\n'; return 1; }
    return 0;
}
