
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
#include <nlohmann/json.hpp>

using namespace std;
using json = nlohmann::json;

struct Algorithm {
    string name;
    function<int(const vector<Point>&, double, mt19937&)> run;
};

string formatParam(double x) {
    ostringstream ss;
    ss << fixed << setprecision(4) << x;
    string s = ss.str();

    while (!s.empty() && s.back() == '0')
        s.pop_back();

    if (!s.empty() && s.back() == '.')
        s.pop_back();

    return s;
}

// Experiment configuration
struct ExperimentConfig {
    int n = 200;
    int trials = 30;
    string distribution = "gaussian";
    double sigma = 0.04;
    double R = 0.08;
    int seed = 42;

    vector<Point> centers = {
        {0.20, 0.20},
        {0.80, 0.20},
        {0.50, 0.78}
    };
};

vector<double> getRadii(const ExperimentConfig& config) {
    vector<double> radii;

    if (config.distribution == "disks") {
        for (int step = 5; step <= 22; ++step)
            radii.push_back(config.R * step / 10.0);
    } else {
        for (int step = 2; step <= 15; ++step)
            radii.push_back(step * 0.02);
    }

    return radii;
}

// Generate the input, run every registered algorithm, and save the CSV.
void runExperiments(const ExperimentConfig& config,
                    const vector<Algorithm>& algorithms) {
    mt19937 generator(config.seed);
    vector<Point> points;
    string filename;

    if (config.distribution == "uniform") {
        points = generateUniform(config.n, generator);
        filename = "uniform_results.csv";

    } else if (config.distribution == "gaussian") {
        points = generateGaussianClusters(
            config.n, config.centers, config.sigma, generator
        );
        filename = "gaussian_sigma"
                 + formatParam(config.sigma)
                 + "_results.csv";

    } else if (config.distribution == "disks") {
        points = generateUniformDisks(
            config.n, config.centers, config.R, generator
        );
        filename = "disks_R"
                 + formatParam(config.R)
                 + "_results.csv";

    } else {
        throw invalid_argument(
            "Unknown distribution: " + config.distribution
        );
    }

    filesystem::create_directories("results");

    ofstream csv("results/" + filename);
    if (!csv)
        throw runtime_error("Could not open results/" + filename);

    csv << "d";

    for (const auto& algorithm : algorithms)
        csv << ',' << algorithm.name << "_clusters";

    for (const auto& algorithm : algorithms)
        csv << ',' << algorithm.name << "_ms";

    csv << '\n' << fixed << setprecision(6);

    cout << fixed << setprecision(3)
         << "Distribution: " << config.distribution << '\n';

    for (double d : getRadii(config)) {
        vector<double> clusterSum(algorithms.size(), 0.0);
        vector<double> timeSum(algorithms.size(), 0.0);

        for (int t = 0; t < config.trials; ++t) {
            for (size_t i = 0; i < algorithms.size(); ++i) {
                mt19937 rng(t);

                auto start = chrono::steady_clock::now();
                int count = algorithms[i].run(points, d, rng);
                auto end = chrono::steady_clock::now();

                clusterSum[i] += count;
                timeSum[i] +=
                    chrono::duration<double, milli>(end - start).count();
            }
        }

        csv << d;

        for (double sum : clusterSum)
            csv << ',' << sum / config.trials;

        for (double sum : timeSum)
            csv << ',' << sum / config.trials;

        csv << '\n';

        cout << "d=" << d;

        for (size_t i = 0; i < algorithms.size(); ++i)
            cout << ' ' << algorithms[i].name << '='
                 << clusterSum[i] / config.trials;

        cout << '\n';
    }

    cout << "Saved results/" << filename << '\n';
}

int main() {
    try {
        // Read shared configuration.
        ifstream file("config.json");
        if (!file)
            throw runtime_error("Cannot open config.json");

        json j;
        file >> j;

        double deltaRatio = j.value("delta_ratio", 1.0 / 3.0);

        if (!isfinite(deltaRatio) || deltaRatio < 0)
            throw invalid_argument(
                "delta_ratio must be finite and nonnegative"
            );

        ExperimentConfig config;

        config.trials = j.value("trials", config.trials);
        config.seed = j.value("seed", config.seed);
        config.R = j.value("R", config.R);

        if (config.trials <= 0 || !isfinite(config.R) || config.R <= 0)
            throw invalid_argument(
                "trials and R must be positive"
            );

        vector<Algorithm> algorithms = {
            {"Random", randomGreedy},
            {"Max Coverage", maxCoverage}
        };

        for (int s : {20}) {
            algorithms.push_back({
                "Sampled " + to_string(s),
                [s](const vector<Point>& points,
                    double d, mt19937& rng) {
                    return sampledMaxCoverage(points, d, s, rng);
                }
            });
        }

        algorithms.push_back({
            "CLUSTERFUCKS-L",
            [deltaRatio](const vector<Point>& points,
                         double d, mt19937&) {
                return CLUSTERFUCKS_L(points, d, d * deltaRatio);
            }
        });

        algorithms.push_back({
            "CLUSTERFUCKS-M",
            [deltaRatio](const vector<Point>& points,
                         double d, mt19937&) {
                return CLUSTERFUCKS_M(points, d, d * deltaRatio);
            }
        });

        cout << "delta_ratio=" << deltaRatio << '\n';

        // Choose which distributions to test.
        vector<string> distributions = {
            "uniform",
            "gaussian",
            "disks"
        };

        for (const string& distribution : distributions) {
            config.distribution = distribution;
            runExperiments(config, algorithms);
        }

        return 0;

    } catch (const exception& e) {
        cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
