#include "algorithm_registry.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <numeric>
#include <stdexcept>
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::json;

const vector<string> distributions = {"uniform", "disks", "gaussian"};

struct Config {
    int trials;
    int seed;
    int clusters;
    int timingRepeats;
    int maxCoverageLimit;
    double R;
    double sigma;
    double lambda;
    int directions;
    vector<int> sizes;
    vector<double> radii;
    vector<int> targetCounts;
};

json loadJson(const string& path) {
    ifstream file(path);
    if (!file)
        throw runtime_error("Cannot open " + path);
    json j;
    file >> j;
    return j;
}

template <typename T>
bool positiveUnique(vector<T> values) {
    sort(values.begin(), values.end());
    return !values.empty() &&
           all_of(values.begin(), values.end(), [](T value) { return isfinite(value) && value > 0; }) &&
           adjacent_find(values.begin(), values.end()) == values.end();
}

Config loadConfig(const string& path) {
    const json j = loadJson(path);
    Config c{
        j.at("trials").get<int>(),
        j.at("seed").get<int>(),
        j.at("clusters").get<int>(),
        j.value("timing_repeats", 1),
        j.at("maxcov_n_limit").get<int>(),
        j.at("R").get<double>(),
        j.at("sigma").get<double>(),
        j.at("w_lambda").get<double>(),
        j.value("w_directions", 1),
        j.at("n_values").get<vector<int>>(),
        j.at("d_values").get<vector<double>>(),
        j.at("w_k_values").get<vector<int>>()
    };
    if (c.trials < 1 || c.clusters < 1 || c.timingRepeats < 1 ||
        c.maxCoverageLimit < 0 || !isfinite(c.R) || c.R <= 0 ||
        !isfinite(c.sigma) || c.sigma <= 0 || !isfinite(c.lambda) || c.lambda < 0 ||
        (c.directions != 1 && c.directions != 2 && c.directions != 4))
        throw invalid_argument("Invalid hard experiment parameters in " + path);
    if (!positiveUnique(c.sizes) || !positiveUnique(c.radii) || !positiveUnique(c.targetCounts))
        throw invalid_argument("n_values, d_values and w_k_values must be positive and unique");
    return c;
}

vector<Algorithm> hardAlgorithms(const Config& c) {
    const json j = loadJson("config.json");
    auto algorithms = getAlgorithms(
        j.at("delta_ratio").get<double>(), j.at("c").get<double>(),
        j.at("m_offset_ratio").get<double>()
    );

    for (int K : c.targetCounts) {
        prepareCLUSTERFUCKS_W(K);
        ostringstream name;
        name << "CLUSTERFUCKS-W (K=" << K << " λ=" << c.lambda << ')';
        if (c.directions > 1)
            name << " best" << c.directions;
        algorithms.push_back({name.str(),
            [K, lambda = c.lambda, directions = c.directions](
                const vector<Point>& points, double d, mt19937&) {
                return CLUSTERFUCKS_W(points, d, K, lambda, directions, WGrid::Hash);
            }
        });
    }
    return algorithms;
}

vector<Point> generateDataset(const string& distribution, int n, const Config& c,
                              mt19937& rng) {
    if (distribution == "uniform")
        return generateUniform(n, rng);

    uniform_real_distribution<double> coordinate(0.15, 0.85);
    vector<Point> centers(c.clusters);
    for (auto& center : centers)
        center = {coordinate(rng), coordinate(rng)};

    if (distribution == "disks")
        return generateUniformDisks(n, centers, c.R, rng);
    return generateGaussianClusters(n, centers, c.sigma, rng);
}

struct Measurement {
    int clusters;
    double ms;
};

Measurement timeAlgorithm(const Algorithm& algorithm, const vector<Point>& points,
                          double d, const mt19937& initialRng, int repeats) {
    int clusters = 0;
    vector<double> times;
    times.reserve(repeats);

    for (int repeat = 0; repeat < repeats; ++repeat) {
        auto rng = initialRng;
        auto start = chrono::steady_clock::now();
        int count = algorithm.run(points, d, rng);
        auto end = chrono::steady_clock::now();
        if (count < 1 || count > static_cast<int>(points.size()) ||
            (repeat > 0 && count != clusters))
            throw runtime_error("Invalid or inconsistent center count for " + algorithm.name);

        clusters = count;
        times.push_back(chrono::duration<double, milli>(end - start).count());
    }

    sort(times.begin(), times.end());
    return {clusters, (times[(repeats - 1) / 2] + times[repeats / 2]) / 2};
}

void recordResult(ostream& out, const string& distribution, int n, double d, int trial,
                  const string& algorithm, const Measurement& result) {
    out << distribution << ',' << n << ',' << d << ',' << trial << ','
        << algorithm << ',' << result.clusters << ',' << result.ms << '\n';
}

void runTrial(ostream& out, const Config& c, const vector<Algorithm>& algorithms,
              int shape, int n, int trial) {
    const string& distribution = distributions[shape];
    seed_seq dataSeed{c.seed, shape, n, trial, 123};
    mt19937 dataRng(dataSeed);
    const auto points = generateDataset(distribution, n, c, dataRng);

    vector<int> order(algorithms.size());
    for (int radius = 0; radius < static_cast<int>(c.radii.size()); ++radius) {
        double d = c.radii[radius];
        seed_seq orderSeed{c.seed, shape, n, trial, radius, 456};
        mt19937 orderRng(orderSeed);
        iota(order.begin(), order.end(), 0);
        shuffle(order.begin(), order.end(), orderRng);

        for (int i : order) {
            const auto& algorithm = algorithms[i];
            if (algorithm.name == "Max Coverage" && n > c.maxCoverageLimit)
                continue;
            seed_seq algorithmSeed{c.seed, shape, n, trial, radius, i, 789};
            auto result = timeAlgorithm(algorithm, points, d, mt19937(algorithmSeed),
                                        c.timingRepeats);
            recordResult(out, distribution, n, d, trial, algorithm.name, result);
        }
    }
}

int main(int argc, char** argv) {
    try {
        bool amOnly = argc == 4 && string(argv[3]) == "--am-only";
        if (argc > 3 && !amOnly)
            throw invalid_argument("Usage: hard_experiments [config.json] [results_dir] [--am-only]");
        const Config c = loadConfig(argc > 1 ? argv[1] : "hard_config.json");
        const auto algorithms = amOnly ? vector<Algorithm>{amAlgorithm(AMVariant::Geometric, loadJson("config.json").at("c"))}
                                           : hardAlgorithms(c);
        const filesystem::path directory = argc > 2 ? argv[2] : "results";
        filesystem::create_directories(directory);
        const auto path = directory / "hard_trials.csv";
        ofstream out(path);
        out.exceptions(ios::failbit | ios::badbit);
        out << "distribution,n,d,trial,algorithm,clusters,ms\n" << setprecision(numeric_limits<double>::max_digits10);

        for (int shape = 0; shape < static_cast<int>(distributions.size()); ++shape) {
            for (int n : c.sizes) {
                for (int trial = 0; trial < c.trials; ++trial)
                    runTrial(out, c, algorithms, shape, n, trial);
                cout << distributions[shape] << " n=" << n << " done" << endl;
            }
        }
        out.close();
        cout << "Saved " << path.string() << '\n';
    } catch (const exception& e) {
        cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
