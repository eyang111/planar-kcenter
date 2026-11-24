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
#include <stdexcept>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::json;

struct Algorithm {
    string name;
    function<int(const vector<Point>&, double, mt19937&)> run;
};

struct Config {
    string mode = "n";
    int trials = 30;
    int clusters = 3;
    int pointsPerDisk = 200;
    int seed = 42;
    double R = 0.08;
    double d = 0.12;
    double deltaRatio = 1.0 / 3.0;
    double delta;
    vector<int> sizes;
};

Config loadConfig() {
    ifstream file("config.json");
    if (!file)
        throw runtime_error("Cannot open config.json");

    json j;
    file >> j;

    Config c;

    c.trials = j.value("trials", c.trials);
    c.seed = j.value("seed", c.seed);
    c.R = j.value("R", c.R);
    c.d = j.value("d", c.d);
    c.deltaRatio = j.value("delta_ratio", c.deltaRatio);

    const json& scaling = j.at("scaling");
    c.mode = scaling.value("mode", c.mode);
    c.clusters = scaling.value("clusters", c.clusters);
    c.pointsPerDisk = scaling.value("points_per_disk", c.pointsPerDisk);

    if (c.mode == "n")
        c.sizes = scaling.at("n_values").get<vector<int>>();
    else if (c.mode == "k")
        c.sizes = scaling.at("k_values").get<vector<int>>();
    else
        throw invalid_argument("scaling.mode must be n or k");

    if (c.trials <= 0 || c.clusters <= 0 || c.pointsPerDisk <= 0 ||
        !isfinite(c.R) || !isfinite(c.d) ||
        c.R <= 0 || c.d <= 0)
        throw invalid_argument("Invalid experiment parameters");

    if (!isfinite(c.deltaRatio) || c.deltaRatio < 0)
        throw invalid_argument("delta_ratio must be finite and nonnegative");

    c.delta = c.d * c.deltaRatio;

    if (!isfinite(c.delta))
        throw invalid_argument("Computed delta must be finite");

    if (c.sizes.empty())
        throw invalid_argument("Experiment sizes cannot be empty");

    for (int size : c.sizes)
        if (size <= 0)
            throw invalid_argument("Experiment sizes must be positive");

    sort(c.sizes.begin(), c.sizes.end());
    c.sizes.erase(unique(c.sizes.begin(), c.sizes.end()), c.sizes.end());

    if (c.mode == "n" && c.sizes.front() < c.clusters)
        throw invalid_argument("Every n must be at least the number of disks");

    return c;
}

vector<Point> diskCenters(int k, double R, double d) {
    // Preserve the old three-disk configuration for comparable results.
    if (k == 3 && 2 * (R + d) < 0.60)
        return {{0.20, 0.20}, {0.80, 0.20}, {0.50, 0.78}};

    // Separate generating disks so no radius-d disk covers two of them.
    const double spacing = 2 * (R + d) + 0.05;
    const int width = static_cast<int>(ceil(sqrt(static_cast<double>(k))));

    vector<Point> centers;
    for (int i = 0; i < k; ++i)
        centers.push_back({
            R + (i % width) * spacing,
            R + (i / width) * spacing
        });

    return centers;
}

int main() {
    try {
        Config c = loadConfig();

        const vector<Algorithm> algorithms = {
            {"Random", randomGreedy},
            {"Max Coverage", maxCoverage},
            {"Sampled 20", [](const vector<Point>& pts, double d, mt19937& rng) {
                return sampledMaxCoverage(pts, d, 20, rng);
            }},
            {"CLUSTERFUCKS-L", [delta = c.delta](const vector<Point>& pts, double d, mt19937&) {
                return CLUSTERFUCKS_L(pts, d, delta);
            }},
            {"CLUSTERFUCKS-M", [delta = c.delta](const vector<Point>& pts, double d, mt19937&) {
                return CLUSTERFUCKS_M(pts, d, delta);
            }}
        };

        filesystem::create_directories("results");
        string prefix = "results/" + c.mode + "_scaling";

        ofstream summary(prefix + ".csv");
        ofstream raw(prefix + "_trials.csv");

        if (!summary || !raw)
            throw runtime_error("Could not open results CSV files");

        summary << "mode,k,n,points_per_disk,trials,R,d,delta";
        for (const auto& a : algorithms)
            summary << ',' << a.name << "_mean_clusters"
                    << ',' << a.name << "_success_rate"
                    << ',' << a.name << "_ms";
        summary << '\n';

        raw << "mode,k,n,points_per_disk,trial,algorithm,clusters,ms\n";

        summary << fixed << setprecision(8);
        raw << fixed << setprecision(8);

        cout << "mode=" << c.mode
             << ", R=" << c.R
             << ", d=" << c.d
             << ", delta=" << c.delta
             << ", trials=" << c.trials << '\n';

        for (int size : c.sizes) {
            int k = c.mode == "k" ? size : c.clusters;
            int n = c.mode == "k" ? size * c.pointsPerDisk : size;

            vector<Point> centers = diskCenters(k, c.R, c.d);
            vector<double> sums(algorithms.size(), 0);
            vector<double> times(algorithms.size(), 0);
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

                    if (count < k)
                        throw runtime_error("Found fewer than k centers; check disk separation");

                    sums[i] += count;
                    times[i] += ms;
                    success[i] += (count == k);

                    raw << c.mode << ',' << k << ',' << n << ',' << double(n) / k
                        << ',' << t << ',' << algorithms[i].name
                        << ',' << count << ',' << ms << '\n';
                }
            }

            summary << c.mode << ',' << k << ',' << n << ',' << double(n) / k
                    << ',' << c.trials << ',' << c.R << ',' << c.d << ',' << c.delta;

            cout << "k=" << setw(3) << k << " n=" << setw(6) << n;

            for (size_t i = 0; i < algorithms.size(); ++i) {
                double avg = sums[i] / c.trials;

                summary << ',' << avg
                        << ',' << double(success[i]) / c.trials
                        << ',' << times[i] / c.trials;

                cout << "  " << algorithms[i].name << '=' << avg
                     << " (" << success[i] << '/' << c.trials << ')';
            }

            summary << '\n';
            cout << '\n';
        }

        cout << "Saved " << prefix << ".csv and "
             << prefix << "_trials.csv\n";

    } catch (const exception& e) {
        cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
