// Experiment driver. Usage: ./build/suite <mode>, modes:
//   main       all algorithms x all datasets at fixed d   -> results/suite.csv
//   radius     fixed k, every dataset                      -> results/radius.csv
//   certified  fixed k on usa13509 vs published optima     -> results/certified.csv
//   rotation   rotate inputs through 12 angles              -> results/rotation.csv
//   delta      sweep offset delta = ratio * d               -> results/delta.csv
//   timing     repeated timing up to n = 300k               -> results/timing.csv
//   placements chosen centers for the pictures              -> results/placements/*.csv
// Settings live in config.json under "suite".
#include "algorithms.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <nlohmann/json.hpp>
#include <sstream>
using namespace std;

using Algo = function<Result(const vector<Point>&, double)>;
nlohmann::json cfg;
mt19937 algRng(1);
vector<string> onlyAlgos;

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

// Run on the input turned by 0, 90, 180, 270 degrees (exact) and keep the fewest centers.
Algo best4(Algo run) {
    return [run](const vector<Point>& pts, double d) {
        Result best;
        vector<Point> q = pts;
        for (int r = 0; r < 4; ++r) {
            Result res = run(q, d);
            if (r == 0 || res.centers.size() < best.centers.size()) { long long t = best.dists; best = res; best.dists += t; }
            else best.dists += res.dists;
            for (auto& p : q) p = {-p.y, p.x};
        }
        return best;
    };
}

map<string, Algo> algorithms() {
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
        {"maxcov-any", [](auto& p, double d) { return gridMaxCoverageR(p, d, true); }},
        {"CLUSTERFUCKS-L", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, false, false); }},
        {"CLUSTERFUCKS-M", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, true, false); }},
        {"CLUSTERFUCKS-M-p", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, true, true); }},
        {"CLUSTERFUCKS-AM", [](auto& p, double d) {
            double delta = p.size() > 1 ? 2.0 * d * sqrt(log((double)p.size()) / p.size()) : 0.0;
            return shiftSweepR(p, d, delta, true, false, 2.0 / 3.0);
        }},
        {"CLUSTERFUCKS-W11", [=](auto& p, double d) { return clusterfucksWR(p, d, 11, wLambda); }},
        {"CLUSTERFUCKS-W", [=](auto& p, double d) { return clusterfucksWR(p, d, 63, wLambda); }},
        {"centroid", [](auto& p, double d) { return sweepCentroidGridR(p, d); }},
        {"centroid-strip", [](auto& p, double d) { return sweepCentroidR(p, d); }},
        {"centroid-g1", [](auto& p, double d) { return sweepCentroidGridR(p, d, 1.0); }},
        {"centroid-g2", [](auto& p, double d) { return sweepCentroidGridR(p, d, 2.0); }},
    };
    a["centroid-best4"] = best4(a["centroid"]);
    a["CLUSTERFUCKS-W-best4"] = best4(a["CLUSTERFUCKS-W"]);
    return a;
}

// Ablations only run where they answer a question: the slow versions of
// farthest-first and centroid only in timing, the extra variants only in main.
bool runs(const string& name, const string& mode) {
    if (name == "farthest-scan" || name == "centroid-strip") return mode == "timing";
    if (name == "maxcov-any" || name == "centroid-g1" || name == "centroid-g2" || name == "CLUSTERFUCKS-AM") return mode == "main";
    if (name == "CLUSTERFUCKS-W11") return mode == "main" || mode == "timing";
    return true;
}

double ms(chrono::steady_clock::time_point t0) {
    return chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
}

// Add farthest points until there are k centers (more centers never hurt the radius).
void topUp(const vector<Point>& pts, vector<int>& centers, int k) {
    vector<double> mind(pts.size(), INFINITY);
    for (int c : centers)
        for (size_t i = 0; i < pts.size(); ++i) mind[i] = min(mind[i], dist2(pts[i], pts[c]));
    while ((int)centers.size() < k) {
        int far = max_element(mind.begin(), mind.end()) - mind.begin();
        centers.push_back(far);
        for (size_t i = 0; i < pts.size(); ++i) mind[i] = min(mind[i], dist2(pts[i], pts[far]));
    }
}

// Smallest radius a cover algorithm reaches with k centers: binary search d on
// [R/2, 2R] (R = farthest-first radius), top up to k, keep the best radius.
double radiusAtK(const vector<Point>& pts, const Algo& run, int k, double R) {
    double lo = R / 2, hi = 2 * R, best = INFINITY;
    for (int it = 0; it < 9; ++it) {
        double mid = (lo + hi) / 2;
        Result r = run(pts, mid);
        if ((int)r.centers.size() <= k) {
            topUp(pts, r.centers, k);
            best = min(best, coverRadius(pts, r.centers));
            hi = mid;
        } else lo = mid;
    }
    return best;
}

// ----------------------------------------------------------------- modes

void modeMain() {
    auto algos = algorithms();
    ofstream out = openCsv("results/suite.csv", "dataset,n,seed,d,algorithm,centers,dist_evals,ms");
    filesystem::create_directories("results/datasets");
    for (auto& D : datasets(cfg["shapes"], cfg["sizes"], cfg["seeds"], cfg["files"])) {
        cout << "main " << D.name << " n=" << D.n << " seed=" << D.seed << endl;
        if (onlyAlgos.empty() && D.n <= (int)cfg["dump_max_n"]) {   // for lp_bound.py
            ofstream f("results/datasets/" + D.name + "_n" + to_string(D.n) + "_s" + to_string(D.seed) + ".csv");
            for (auto& p : D.pts) f << p.x << ',' << p.y << '\n';
        }
        for (double d : cfg["d"])
            for (auto& [name, run] : algos) {
                if (!runs(name, "main") || !selected(name)) continue;
                if (name.rfind("maxcov", 0) == 0 && (double)D.n * D.n * 3.1416 * d * d > (double)cfg["maxcov_max_work"]) continue;
                auto t0 = chrono::steady_clock::now();
                Result r = run(D.pts, d);
                double t = ms(t0);
                if (D.n <= 20000 && coverRadius(D.pts, r.centers) > d + 1e-12) throw runtime_error(name + " left a point uncovered");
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
                    if (runs(name, "rotation") && selected(name))
                    out << D.name << ',' << D.seed << ',' << a * 15 << ',' << d << ',' << name << ','
                        << run(pts, d).centers.size() << '\n';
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
    ofstream out = openCsv("results/timing.csv", "dataset,n,d,algorithm,centers,dist_evals,median_ms,q1_ms,q3_ms,reps");
    for (auto& D : datasets(c["shapes"], c["sizes"], 1, c["files"])) {
        cout << "timing " << D.name << " n=" << D.n << endl;
        for (double d : c["d"])
            for (auto& [name, run] : algos) {
                if (name.find("best4") != string::npos || !runs(name, "timing") || !selected(name)) continue;
                double work = (double)D.n * D.n * 3.1416 * d * d;
                if ((name == "maxcov" || name == "CLUSTERFUCKS-M" || name == "CLUSTERFUCKS-M-p") && work > (double)c["maxcov_max_work"]) continue;
                if (name == "farthest-scan" && D.n > 100000 && d < 0.05) continue;   // O(nk) gets long
                int reps = name == "maxcov" || name == "CLUSTERFUCKS-M" || name == "CLUSTERFUCKS-M-p" ? 3 : (int)c["reps"];
                vector<double> times;
                Result r;
                for (int i = 0; i < reps; ++i) {
                    auto t0 = chrono::steady_clock::now();
                    r = run(D.pts, d);
                    times.push_back(ms(t0));
                }
                sort(times.begin(), times.end());
                out << D.name << ',' << D.n << ',' << d << ',' << name << ',' << r.centers.size() << ','
                    << r.dists << ',' << times[reps / 2] << ',' << times[reps / 4] << ',' << times[(3 * reps) / 4] << ','
                    << reps << '\n';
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
        ofstream fp(base + "_points.csv");
        for (auto& p : pts) fp << p.x << ',' << p.y << '\n';
        for (string name : job["algorithms"]) {
            ofstream f(base + "_" + name + ".csv");
            for (int c : algos[name](pts, d).centers) f << pts[c].x << ',' << pts[c].y << '\n';
        }
    }
}

int main(int argc, char** argv) {
    ifstream cf("config.json");
    cfg = nlohmann::json::parse(cf)["suite"];
    filesystem::create_directories("results");
    string mode = argc > 1 ? argv[1] : "main";
    for (int i = 2; i < argc; ++i) {
        if (string(argv[i]) == "--only" && i + 1 < argc) {
            stringstream ss(argv[++i]);
            string tok;
            while (getline(ss, tok, ',')) if (!tok.empty()) onlyAlgos.push_back(tok);
        }
    }
    if (mode == "main") modeMain();
    else if (mode == "radius") modeRadius();
    else if (mode == "certified") modeCertified();
    else if (mode == "rotation") modeRotation();
    else if (mode == "delta") modeDelta();
    else if (mode == "timing") modeTiming();
    else if (mode == "placements") modePlacements();
    else { cerr << "unknown mode " << mode << '\n'; return 1; }
}
