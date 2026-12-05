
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
#include <stdexcept>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::json;

const string OUTPUT_CSV = "results/clusterfucks_delta_sweep.csv";

struct Config {
    int k = 10;
    int trials = 30;
    int seed = 42;
    double R = 0.08;
    double d = 0.12;
    vector<int> sizes{200, 500, 1000, 2000};
    vector<double> fractions{
        0.05, 0.10, 0.20, 0.25, 1.0 / 3.0,
        0.40, 0.50, 0.60, 0.75
    };
};

Config loadConfig() {
    ifstream file("config.json");
    if (!file)
        throw runtime_error("Cannot open config.json");

    json j;
    file >> j;

    Config c;

    // Shared experiment parameters
    c.trials = j.value("trials", c.trials);
    c.seed = j.value("seed", c.seed);
    c.R = j.value("R", c.R);
    c.d = j.value("d", c.d);

    // Delta-sweep-specific parameters
    const json& sweep = j.at("delta_sweep");

    c.k = sweep.value("clusters", c.k);
    c.sizes = sweep.value("sizes", c.sizes);
    c.fractions = sweep.value("fractions", c.fractions);

    if (c.k <= 0 || c.trials <= 0 ||
        !isfinite(c.R) || !isfinite(c.d) ||
        c.R <= 0 || c.d <= 0)
        throw invalid_argument("K, trials, R and d must be positive");

    if (c.sizes.empty())
        throw invalid_argument("sizes cannot be empty");

    if (c.fractions.empty())
        throw invalid_argument("fractions cannot be empty");

    for (int n : c.sizes) {
        if (n < c.k)
            throw invalid_argument("Every n must be at least K");
    }

    for (double alpha : c.fractions) {
        if (!isfinite(alpha) || alpha <= 0)
            throw invalid_argument("Fractions must be finite and positive");
    }

    sort(c.sizes.begin(), c.sizes.end());
    sort(c.fractions.begin(), c.fractions.end());

    c.sizes.erase(
        unique(c.sizes.begin(), c.sizes.end()),
        c.sizes.end()
    );

    c.fractions.erase(
        unique(c.fractions.begin(), c.fractions.end()),
        c.fractions.end()
    );

    return c;
}

vector<Point> diskCenters(int k, double R, double d) {
    // Identical grid spacing to the scaling experiment.
    // No radius-d disk can cover points from two generating disks.
    double spacing = 2 * (R + d) + 0.05;
    int width = static_cast<int>(ceil(sqrt(static_cast<double>(k))));

    vector<Point> centers;
    for (int i = 0; i < k; ++i) {
        centers.push_back({
            R + (i % width) * spacing,
            R + (i / width) * spacing
        });
    }

    return centers;
}

int main() {
    try {
        Config config = loadConfig();

        filesystem::create_directories("results");
        ofstream csv(OUTPUT_CSV);

        if (!csv)
            throw runtime_error("Cannot open " + OUTPUT_CSV);

        csv << "algorithm,k,n,points_per_disk,trials,R,d,alpha,delta,"
            << "mean_clusters,success_rate,mean_ms\n";

        csv << fixed << setprecision(9);

        cout << "Delta sweep: k=" << config.k
             << ", R=" << config.R
             << ", d=" << config.d
             << ", trials=" << config.trials << '\n';

        auto centers = diskCenters(config.k, config.R, config.d);

        for (int n : config.sizes) {
            // Generate datasets once per (n, trial).
            // Reuse the same datasets for every alpha and both algorithms.
            vector<vector<Point>> datasets;
            datasets.reserve(config.trials);

            for (int trial = 0; trial < config.trials; ++trial) {
                seed_seq s{config.seed, config.k, n, trial, 123};
                mt19937 rng(s);

                datasets.push_back(
                    generateUniformDisks(n, centers, config.R, rng)
                );
            }

            for (double alpha : config.fractions) {
                double delta = alpha * config.d;

                for (int method = 0; method < 2; ++method) {
                    long long totalClusters = 0;
                    int successes = 0;
                    double elapsedMs = 0;

                    for (const auto& points : datasets) {
                        auto start = chrono::steady_clock::now();

                        int count = method == 0
                            ? CLUSTERFUCKS_L(points, config.d, delta)
                            : CLUSTERFUCKS_M(points, config.d, delta);

                        auto end = chrono::steady_clock::now();

                        if (count < config.k)
                            throw runtime_error(
                                "Fewer than k centers: check disk separation"
                            );

                        totalClusters += count;
                        successes += (count == config.k);

                        elapsedMs += chrono::duration<double, milli>(
                            end - start
                        ).count();
                    }

                    string name = method == 0
                        ? "CLUSTERFUCKS-L"
                        : "CLUSTERFUCKS-M";

                    double meanClusters =
                        double(totalClusters) / config.trials;

                    double successRate =
                        double(successes) / config.trials;

                    double meanMs =
                        elapsedMs / config.trials;

                    csv << name
                        << ',' << config.k
                        << ',' << n
                        << ',' << double(n) / config.k
                        << ',' << config.trials
                        << ',' << config.R
                        << ',' << config.d
                        << ',' << alpha
                        << ',' << delta
                        << ',' << meanClusters
                        << ',' << successRate
                        << ',' << meanMs << '\n';

                    cout << "n=" << n
                         << " alpha=" << alpha
                         << ' ' << name
                         << " mean=" << meanClusters
                         << " success=" << successes
                         << '/' << config.trials << '\n';
                }
            }
        }

        cout << "Saved to " << OUTPUT_CSV << '\n';

    } catch (const exception& e) {
        cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
