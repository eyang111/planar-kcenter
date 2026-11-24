#include "algorithms.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

struct Algorithm {
    string name;
    function<int(const vector<Point>&, double, mt19937&)> run;
};

struct Config {
    string mode = "n";                 // n: vary total points; k: vary disk count
    int trials = 30;
    int clusters = 3;                   // fixed k in n mode
    int pointsPerDisk = 200;            // fixed points per disk in k mode
    double R = 0.08;
    double d = 0.12;
    double delta = -1;                  // defaults to d/2
    int seed = 42;
    vector<int> sizes;                  // values of n or k
};

vector<int> parseSizes(const string& arg) {
    vector<int> result;
    stringstream ss(arg);
    string part;
    while (getline(ss, part, ',')) {
        if (part.empty()) throw invalid_argument("Empty entry in --sizes");
        size_t used = 0;
        int value = stoi(part, &used);
        if (used != part.size() || value <= 0)
            throw invalid_argument("--sizes must contain positive integers");
        result.push_back(value);
    }
    if (result.empty()) throw invalid_argument("--sizes cannot be empty");
    return result;
}

void usage(const char* program) {
    cout << "Usage: " << program << " [--mode n|k] [--trials N] [--clusters K]\n"
         << "  [--points-per-disk N] [--sizes a,b,c] [--R R] [--d D]\n"
         << "  [--delta DELTA] [--seed SEED]\n\n"
         << "--mode n: vary total points with --clusters fixed (default 3)\n"
         << "--mode k: vary disk count with --points-per-disk fixed (default 200)\n";
}

Config parseArgs(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        string opt = argv[i];
        if (opt == "--help" || opt == "-h") { usage(argv[0]); exit(0); }
        if (i + 1 >= argc) throw invalid_argument("Missing argument for " + opt);
        string value = argv[++i];
        if (opt == "--mode") c.mode = value;
        else if (opt == "--trials") c.trials = stoi(value);
        else if (opt == "--clusters") c.clusters = stoi(value);
        else if (opt == "--points-per-disk") c.pointsPerDisk = stoi(value);
        else if (opt == "--sizes") c.sizes = parseSizes(value);
        else if (opt == "--R") c.R = stod(value);
        else if (opt == "--d") c.d = stod(value);
        else if (opt == "--delta") c.delta = stod(value);
        else if (opt == "--seed") c.seed = stoi(value);
        else throw invalid_argument("Unknown option: " + opt);
    }
    if (c.mode != "n" && c.mode != "k") throw invalid_argument("--mode must be n or k");
    if (c.trials <= 0 || c.clusters <= 0 || c.pointsPerDisk <= 0 ||
        c.R <= 0 || c.d <= 0) throw invalid_argument("Positive trials, clusters, points per disk, R and d required");
    if (c.delta == -1) c.delta = c.d / 2.0;
    if (c.delta < 0) throw invalid_argument("delta must be nonnegative");
    if (c.sizes.empty()) c.sizes = c.mode == "n"
        ? vector<int>{100, 200, 500, 1000, 2000, 5000}
        : vector<int>{3, 5, 10, 20, 30};
    sort(c.sizes.begin(), c.sizes.end());
    c.sizes.erase(unique(c.sizes.begin(), c.sizes.end()), c.sizes.end());
    if (c.mode == "n" && c.sizes.front() < c.clusters)
        throw invalid_argument("Every n must be at least the number of disks");
    return c;
}

vector<Point> diskCenters(int k, double R, double d) {
    // Preserve the old three-disk configuration for directly comparable results.
    if (k == 3 && 2 * (R + d) < 0.60)
        return {{0.20, 0.20}, {0.80, 0.20}, {0.50, 0.78}};
    // This spacing ensures points in different generating disks are >2d apart.
    // The domain expands with k, instead of squeezing more disks into [0,1]^2.
    const double spacing = 2 * (R + d) + 0.05;
    const int width = static_cast<int>(ceil(sqrt(static_cast<double>(k))));
    vector<Point> centers;
    for (int i = 0; i < k; ++i)
        centers.push_back({R + (i % width) * spacing, R + (i / width) * spacing});
    return centers;
}

int main(int argc, char** argv) {
    try {
        Config c = parseArgs(argc, argv);
        const vector<Algorithm> algorithms = {
            {"Random", randomGreedy},
            {"Max Coverage", maxCoverage},
            {"Sampled 20", [](const vector<Point>& pts, double d, mt19937& rng) {
                return sampledMaxCoverage(pts, d, 20, rng);
            }},
            {"CLUSTERFUCKS-L", [delta=c.delta](const vector<Point>& pts, double d, mt19937&) {
                return CLUSTERFUCKS_L(pts, d, delta);
            }},
            {"CLUSTERFUCKS-M", [delta=c.delta](const vector<Point>& pts, double d, mt19937&) {
                return CLUSTERFUCKS_M(pts, d, delta);
            }}
        };
        filesystem::create_directories("results");
        string prefix = "results/" + c.mode + "_scaling";
        ofstream summary(prefix + ".csv"), raw(prefix + "_trials.csv");
        if (!summary || !raw) throw runtime_error("Could not open results CSV files");

        summary << "mode,k,n,points_per_disk,trials,R,d,delta";
        for (const auto& a : algorithms)
            summary << ',' << a.name << "_mean_clusters"
                    << ',' << a.name << "_success_rate"
                    << ',' << a.name << "_ms";
        summary << '\n';
        raw << "mode,k,n,points_per_disk,trial,algorithm,clusters,ms\n";
        summary << fixed << setprecision(8);
        raw << fixed << setprecision(8);

        cout << "mode=" << c.mode << ", R=" << c.R << ", d=" << c.d
             << ", delta=" << c.delta << ", trials=" << c.trials << '\n';
        for (int size : c.sizes) {
            int k = c.mode == "k" ? size : c.clusters;
            int n = c.mode == "k" ? size * c.pointsPerDisk : size;
            vector<Point> centers = diskCenters(k, c.R, c.d);
            vector<double> sums(algorithms.size(), 0), times(algorithms.size(), 0);
            vector<int> success(algorithms.size(), 0);
            for (int t = 0; t < c.trials; ++t) {
                seed_seq dataSeed{c.seed, k, n, t, 123};
                mt19937 dataRng(dataSeed);
                vector<Point> points = generateUniformDisks(n, centers, c.R, dataRng);
                for (size_t i = 0; i < algorithms.size(); ++i) {
                    seed_seq algSeed{c.seed, k, n, t, static_cast<int>(i)};
                    mt19937 rng(algSeed);
                    auto start = chrono::steady_clock::now();
                    int count = algorithms[i].run(points, c.d, rng);
                    auto end = chrono::steady_clock::now();
                    double ms = chrono::duration<double, milli>(end - start).count();
                    if (count < k) throw runtime_error("Found fewer than k centers; check disk separation");
                    sums[i] += count;
                    times[i] += ms;
                    success[i] += (count == k);
                    raw << c.mode << ',' << k << ',' << n << ',' << double(n)/k
                        << ',' << t << ',' << algorithms[i].name << ',' << count << ',' << ms << '\n';
                }
            }
            summary << c.mode << ',' << k << ',' << n << ',' << double(n)/k
                    << ',' << c.trials << ',' << c.R << ',' << c.d << ',' << c.delta;
            cout << "k=" << setw(3) << k << " n=" << setw(6) << n;
            for (size_t i = 0; i < algorithms.size(); ++i) {
                double avg = sums[i] / c.trials;
                summary << ',' << avg << ',' << double(success[i])/c.trials << ',' << times[i]/c.trials;
                cout << "  " << algorithms[i].name << '=' << avg
                     << " (" << success[i] << '/' << c.trials << ')';
            }
            summary << '\n';
            cout << '\n';
        }
        cout << "Saved " << prefix << ".csv and " << prefix << "_trials.csv\n";
    } catch (const exception& e) {
        cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
