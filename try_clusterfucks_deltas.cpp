#include "algorithms.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

const string OUTPUT_CSV = "results/clusterfucks_delta_sweep.csv";

struct Config {
    int k = 10;
    int trials = 100;
    int seed = 2026;
    double R = 0.08;
    double d = 0.12;
    vector<int> sizes{200, 500, 1000, 2000};
    vector<double> fractions{0.05, 0.10, 0.20, 0.25, 1.0/3.0, 0.40, 0.50, 0.60, 0.75};
};

template <typename T>
vector<T> parseList(const string& value) {
    vector<T> result;
    stringstream ss(value);
    string entry;
    while (getline(ss, entry, ',')) {
        if (entry.empty()) throw invalid_argument("Empty list entry");
        stringstream token(entry);
        T item;
        char extra;
        if (!(token >> item) || (token >> extra)) throw invalid_argument("Invalid list entry: " + entry);
        result.push_back(item);
    }
    if (result.empty()) throw invalid_argument("List must not be empty");
    return result;
}

Config parseArgs(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        string flag = argv[i];
        if (flag == "--help" || flag == "-h") {
            cout << "Usage: " << argv[0] << " [--clusters K] [--trials T] [--seed S]"
                 << " [--R R] [--d D] [--sizes n1,n2,...] [--fractions a1,a2,...]\n"
                 << "Fractions a specify delta = a*d. Default k=10, trials=100.\n";
            exit(0);
        }
        if (++i >= argc) throw invalid_argument("Missing value for " + flag);
        string v = argv[i];
        if (flag == "--clusters") c.k = stoi(v);
        else if (flag == "--trials") c.trials = stoi(v);
        else if (flag == "--seed") c.seed = stoi(v);
        else if (flag == "--R") c.R = stod(v);
        else if (flag == "--d") c.d = stod(v);
        else if (flag == "--sizes") c.sizes = parseList<int>(v);
        else if (flag == "--fractions") c.fractions = parseList<double>(v);
        else throw invalid_argument("Unknown argument: " + flag);
    }
    if (c.k <= 0 || c.trials <= 0 || c.R <= 0 || c.d <= 0)
        throw invalid_argument("K, trials, R and d must be positive");
    for (int n : c.sizes)
        if (n < c.k) throw invalid_argument("Every n must be at least K");
    for (double alpha : c.fractions)
        if (!(alpha > 0) || !isfinite(alpha)) throw invalid_argument("Fractions must be finite and positive");
    sort(c.sizes.begin(), c.sizes.end());
    sort(c.fractions.begin(), c.fractions.end());
    c.sizes.erase(unique(c.sizes.begin(), c.sizes.end()), c.sizes.end());
    c.fractions.erase(unique(c.fractions.begin(), c.fractions.end()), c.fractions.end());
    return c;
}

vector<Point> diskCenters(int k, double R, double d) {
    // Identical grid spacing to the previous scaling experiment.
    // No radius-d disk can cover points from two generating disks.
    double spacing = 2 * (R + d) + 0.05;
    int width = static_cast<int>(ceil(sqrt(static_cast<double>(k))));
    vector<Point> centers;
    for (int i = 0; i < k; ++i)
        centers.push_back({R + (i % width) * spacing, R + (i / width) * spacing});
    return centers;
}

int main(int argc, char** argv) {
    try {
        Config config = parseArgs(argc, argv);
        filesystem::create_directories("results");
        ofstream csv(OUTPUT_CSV);
        if (!csv) throw runtime_error("Cannot open " + OUTPUT_CSV);
        csv << "algorithm,k,n,points_per_disk,trials,R,d,alpha,delta,mean_clusters,success_rate,mean_ms\n";
        csv << fixed << setprecision(9);

        auto centers = diskCenters(config.k, config.R, config.d);
        for (int n : config.sizes) {
            // Generate datasets ONCE per (n, trial), and reuse exactly the same
            // datasets for every alpha and both algorithms.
            vector<vector<Point>> datasets;
            datasets.reserve(config.trials);
            for (int trial = 0; trial < config.trials; ++trial) {
                seed_seq s{config.seed, config.k, n, trial, 123};
                mt19937 rng(s);
                datasets.push_back(generateUniformDisks(n, centers, config.R, rng));
            }

            for (double alpha : config.fractions) {
                double delta = alpha * config.d;
                for (int method = 0; method < 2; ++method) {
                    long long totalClusters = 0;
                    int successes = 0;
                    double elapsedMs = 0;
                    for (const auto& points : datasets) {
                        auto start = chrono::steady_clock::now();
                        int count = method == 0 ? CLUSTERFUCKS_L(points, config.d, delta)
                                                : CLUSTERFUCKS_M(points, config.d, delta);
                        auto end = chrono::steady_clock::now();
                        if (count < config.k) throw runtime_error("Fewer than k centers: check disk separation");
                        totalClusters += count;
                        successes += count == config.k;
                        elapsedMs += chrono::duration<double, milli>(end - start).count();
                    }
                    string name = method == 0 ? "CLUSTERFUCKS-L" : "CLUSTERFUCKS-M";
                    csv << name << ',' << config.k << ',' << n << ',' << double(n)/config.k
                        << ',' << config.trials << ',' << config.R << ',' << config.d
                        << ',' << alpha << ',' << delta << ',' << double(totalClusters)/config.trials
                        << ',' << double(successes)/config.trials << ',' << elapsedMs/config.trials << '\n';
                    cout << "n=" << n << " alpha=" << alpha << ' ' << name
                         << " mean=" << double(totalClusters)/config.trials
                         << " success=" << successes << '/' << config.trials << '\n';
                }
            }
        }
        cout << "Saved to " << OUTPUT_CSV << "\n";
    } catch (const exception& e) {
        cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
