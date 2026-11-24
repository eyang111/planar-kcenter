// Runs every algorithm on every dataset in config.json "suite" and writes
//   results/suite.csv   (cover at radius d: centers, distance evals, time)
//   results/radius.csv  (fixed k: radius reached by each method)
#include "algorithms.h"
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

// Synthetic shapes on the unit square; 9 clusters on a 3x3 grid unless noted.
vector<Point> makeShape(const string& shape, int n, mt19937& rng) {
    vector<Point> grid, tight;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            grid.push_back({0.2 + 0.3 * i, 0.2 + 0.3 * j});
            tight.push_back({0.34 + 0.16 * i, 0.34 + 0.16 * j});
        }
    if (shape == "uniform") return generateUniform(n, rng);
    if (shape == "disks") return generateUniformDisks(n, grid, 0.08, rng);
    if (shape == "touching") return generateUniformDisks(n, tight, 0.08, rng);
    if (shape == "mixed-radii") return generateDisksMixedRadii(n, grid, {0.04, 0.06, 0.08, 0.10, 0.05, 0.07, 0.09, 0.03, 0.08}, rng);
    if (shape == "ellipses") return generateEllipses(n, grid, 0.10, 0.04, {0.0, 0.8, 1.6, 2.4, 0.4, 1.2, 2.0, 2.8, 0.6}, rng);
    if (shape == "gaussian") return generateGaussianClusters(n, grid, 0.04, rng);
    if (shape == "mixture") {   // unequal sizes and spreads, like a 2D single-cell embedding
        vector<Point> c;
        vector<double> w, s;
        for (int k = 0; k < 12; ++k) {
            c.push_back({0.1 + 0.8 * uniform01(rng), 0.1 + 0.8 * uniform01(rng)});
            w.push_back(0.2 + 3 * uniform01(rng));
            s.push_back(0.01 + 0.05 * uniform01(rng));
        }
        return generateMixture(n, c, w, s, rng);
    }
    throw runtime_error("unknown shape " + shape);
}

// x,y CSV (header optional), rescaled so the longer side spans [0, 1].
vector<Point> loadFile(const string& path) {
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
    return pts;
}

int main() {
    ifstream cf("config.json");
    nlohmann::json cfg = nlohmann::json::parse(cf)["suite"];
    int seeds = cfg["seeds"], bruteMax = cfg["brute_max_n"];
    double ratio = cfg["delta_ratio"];
    mt19937 algRng(1);

    map<string, Algo> algos = {
        {"random", [&](auto& p, double d) { return randomGreedyR(p, d, algRng); }},
        {"sampled20", [&](auto& p, double d) { return sampledMaxCoverageR(p, d, 20, algRng); }},
        {"maxcov", [](auto& p, double d) { return gridMaxCoverageR(p, d); }},
        {"maxcov-brute", [](auto& p, double d) { return maxCoverageR(p, d); }},
        {"farthest", [](auto& p, double d) { return farthestFirstR(p, d); }},
        {"sweep-L", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, false, false); }},
        {"sweep-M", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, true, false); }},
        {"sweep-L-p", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, false, true); }},
        {"sweep-M-p", [=](auto& p, double d) { return shiftSweepR(p, d, ratio * d, true, true); }},
        {"centroid", [](auto& p, double d) { return sweepCentroidR(p, d); }},
    };

    // Datasets: (name, n, seed, points).
    struct Data { string name; int n, seed; vector<Point> pts; };
    vector<Data> data;
    for (string shape : cfg["shapes"])
        for (int n : cfg["sizes"])
            for (int s = 0; s < seeds; ++s) {
                mt19937 rng(1000003 * s + n);
                data.push_back({shape, n, s, makeShape(shape, n, rng)});
            }
    for (string path : cfg["files"]) {
        if (!filesystem::exists(path)) { cerr << "skipping missing " << path << '\n'; continue; }
        auto pts = loadFile(path);
        data.push_back({filesystem::path(path).stem(), (int)pts.size(), 0, pts});
    }

    filesystem::create_directories("results/datasets");
    ofstream out("results/suite.csv"), rad("results/radius.csv");
    out << "dataset,n,seed,d,algorithm,centers,dist_evals,ms,radius\n";
    rad << "dataset,n,seed,k,algorithm,radius,farthest_radius\n";

    for (auto& D : data) {
        if (D.n <= (int)cfg["dump_max_n"]) {   // for lp_bound.py
            ofstream f("results/datasets/" + D.name + "_n" + to_string(D.n) + "_s" + to_string(D.seed) + ".csv");
            for (auto& p : D.pts) f << p.x << ',' << p.y << '\n';
        }
        cout << D.name << " n=" << D.n << " seed=" << D.seed << endl;

        for (double d : cfg["d"])
            for (auto& [name, run] : algos) {
                if (name == "maxcov-brute" && D.n > bruteMax) continue;
                auto t0 = chrono::steady_clock::now();
                Result r = run(D.pts, d);
                double ms = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
                double radius = D.n <= 20000 ? coverRadius(D.pts, r.centers) : -1;
                if (radius > d) throw runtime_error(name + " left a point uncovered");
                out << D.name << ',' << D.n << ',' << D.seed << ',' << d << ',' << name << ','
                    << r.centers.size() << ',' << r.dists << ',' << ms << ',' << radius << '\n';
            }

        // Fixed k: binary-search the smallest d at which a method uses <= k
        // centers (on [R/2, 2R], R = farthest-first radius), keep the best
        // radius it actually reached.
        if (D.n > (int)cfg["radius_max_n"]) continue;
        for (int k : cfg["radius_k"]) {
            if (k >= D.n) continue;
            double R;
            farthestFirstK(D.pts, k, &R);
            for (auto& [name, run] : algos) {
                if (name == "maxcov-brute" || name == "farthest") continue;
                double lo = R / 2, hi = 2 * R, best = INFINITY;
                for (int it = 0; it < 9; ++it) {
                    double mid = (lo + hi) / 2;
                    Result r = run(D.pts, mid);
                    if ((int)r.centers.size() <= k) { best = min(best, coverRadius(D.pts, r.centers)); hi = mid; }
                    else lo = mid;
                }
                rad << D.name << ',' << D.n << ',' << D.seed << ',' << k << ',' << name << ','
                    << best << ',' << R << '\n';
            }
        }
    }
    cout << "wrote results/suite.csv and results/radius.csv\n";
}
