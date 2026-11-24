// Compile: g++ -O2 -std=c++17 -Wall -Wextra kcenter.cpp -o kcenter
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

struct Point { double x, y; };

double dist2(const Point& a, const Point& b) {
    double dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy;
}

vector<Point> generateUniform(int n, mt19937& rng) {
    uniform_real_distribution<double> uniform(0.0, 1.0);
    vector<Point> points(n);
    for (auto& p : points) p = {uniform(rng), uniform(rng)};
    return points;
}

vector<Point> generateGaussianClusters(int n, const vector<Point>& centers, double sigma, mt19937& rng) {
    normal_distribution<double> noise(0.0, sigma);
    vector<Point> points;
    points.reserve(n);
    for (int i = 0; i < n; ++i) {
        const Point& c = centers[i % centers.size()];
        points.push_back({c.x + noise(rng), c.y + noise(rng)});
    }
    return points;
}

vector<Point> generateUniformDisks(int n, const vector<Point>& centers, double R, mt19937& rng) {
    const double pi = acos(-1.0);
    uniform_real_distribution<double> uniform(0.0, 1.0);
    vector<Point> points;
    points.reserve(n);
    for (int i = 0; i < n; ++i) {
        const Point& c = centers[i % centers.size()];
        double theta = 2 * pi * uniform(rng);
        double r = R * sqrt(uniform(rng));
        points.push_back({c.x + r * cos(theta), c.y + r * sin(theta)});
    }
    return points;
}

vector<int> getUncovered(const vector<bool>& uncovered) {
    vector<int> candidates;
    for (int i = 0; i < (int)uncovered.size(); ++i)
        if (uncovered[i]) candidates.push_back(i);
    return candidates;
}

void removeCovered(const vector<Point>& points, const vector<int>& candidates, int center,
                   double d2, vector<bool>& uncovered, int& remaining) {
    for (int j : candidates) {
        if (dist2(points[center], points[j]) <= d2) {
            uncovered[j] = false;
            --remaining;
        }
    }
}

int bestCoverageCenter(const vector<Point>& points, const vector<int>& candidates,
                       const vector<int>& choices, double d2, mt19937& rng) {
    int best = -1;
    vector<int> ties;
    for (int i : choices) {
        int count = 0;
        for (int j : candidates)
            if (dist2(points[i], points[j]) <= d2) ++count;
        if (count > best) {
            best = count;
            ties = {i};
        } else if (count == best) {
            ties.push_back(i);
        }
    }
    uniform_int_distribution<int> pick(0, (int)ties.size() - 1);
    return ties[pick(rng)];
}

int randomGreedy(const vector<Point>& points, double d, mt19937& rng) {
    vector<bool> uncovered(points.size(), true);
    int remaining = (int)points.size(), clusters = 0;
    double d2 = d * d;
    while (remaining > 0) {
        vector<int> candidates = getUncovered(uncovered);
        uniform_int_distribution<int> pick(0, (int)candidates.size() - 1);
        int center = candidates[pick(rng)];
        removeCovered(points, candidates, center, d2, uncovered, remaining);
        ++clusters;
    }
    return clusters;
}

int maxCoverage(const vector<Point>& points, double d, mt19937& rng) {
    vector<bool> uncovered(points.size(), true);
    int remaining = (int)points.size(), clusters = 0;
    double d2 = d * d;
    while (remaining > 0) {
        vector<int> candidates = getUncovered(uncovered);
        int center = bestCoverageCenter(points, candidates, candidates, d2, rng);
        removeCovered(points, candidates, center, d2, uncovered, remaining);
        ++clusters;
    }
    return clusters;
}

int sampledMaxCoverage(const vector<Point>& points, double d, int sampleSize, mt19937& rng) {
    if (sampleSize < 1) return -1;
    vector<bool> uncovered(points.size(), true);
    int remaining = (int)points.size(), clusters = 0;
    double d2 = d * d;
    while (remaining > 0) {
        vector<int> candidates = getUncovered(uncovered);
        vector<int> choices = candidates;
        shuffle(choices.begin(), choices.end(), rng);
        choices.resize(min(sampleSize, (int)choices.size()));
        int center = bestCoverageCenter(points, candidates, choices, d2, rng);
        removeCovered(points, candidates, center, d2, uncovered, remaining);
        ++clusters;
    }
    return clusters;
}


// CLUSTERing via Fixed-offset Uncovered Candidate K-center Selection (Leftmost)
int CLUSTERFUCKS_L(const vector<Point>& points, double d, double delta) {
    if (delta < 0)
        throw invalid_argument("delta must be nonnegative");

    int n = (int)points.size();
    vector<bool> uncovered(n, true);
    int remaining = n, clusters = 0;

    double d2 = d * d;
    double delta2 = delta * delta;

    // Sort once by x-coordinate, breaking ties by y-coordinate.
    vector<int> order(n);
    for (int i = 0; i < n; ++i)
        order[i] = i;

    sort(order.begin(), order.end(), [&](int i, int j) {
        if (points[i].x != points[j].x)
            return points[i].x < points[j].x;
        return points[i].y < points[j].y;
    });

    int first = 0;

    while (remaining > 0) {
        // Leftmost uncovered point p.
        while (first < n && !uncovered[order[first]])
            ++first;

        int p = order[first];

        // q is distance d to the right of p.
        Point q = {points[p].x + d, points[p].y};

        // Leftmost uncovered point within delta of q.
        int center = p;  // Fallback if no candidate exists.

        for (int i : order) {
            if (!uncovered[i])
                continue;

            if (dist2(points[i], q) <= delta2) {
                center = i;
                break;
            }
        }

        // Remove all uncovered points covered by center.
        for (int i = 0; i < n; ++i) {
            if (uncovered[i] &&
                dist2(points[i], points[center]) <= d2) {
                uncovered[i] = false;
                --remaining;
            }
        }

        ++clusters;
    }

    return clusters;
}


// CLUSTERing via Fixed-offset Uncovered Candidate K-center Selection (Max coverage)
int CLUSTERFUCKS_M(const vector<Point>& points, double d, double delta) {
    if (delta < 0)
        throw invalid_argument("delta must be nonnegative");

    int n = (int)points.size();
    vector<bool> uncovered(n, true);
    int remaining = n, clusters = 0;

    double d2 = d * d;
    double delta2 = delta * delta;

    // Sort once by x-coordinate, breaking ties by y-coordinate.
    vector<int> order(n);
    for (int i = 0; i < n; ++i)
        order[i] = i;

    sort(order.begin(), order.end(), [&](int i, int j) {
        if (points[i].x != points[j].x)
            return points[i].x < points[j].x;
        return points[i].y < points[j].y;
    });

    int first = 0;

    while (remaining > 0) {
        // Leftmost uncovered point p.
        while (first < n && !uncovered[order[first]])
            ++first;

        int p = order[first];

        // q is distance d to the right of p.
        Point q = {points[p].x + d, points[p].y};

        // Find the maximum-coverage candidate within delta of q.
        int center = p;  // Fallback if no candidate exists.
        int bestCoverage = -1;

        for (int i : order) {
            if (!uncovered[i] || dist2(points[i], q) > delta2)
                continue;

            // Count uncovered points within distance d of candidate i.
            int coverage = 0;
            for (int j = 0; j < n; ++j) {
                if (uncovered[j] && dist2(points[i], points[j]) <= d2)
                    ++coverage;
            }

            if (coverage > bestCoverage) {
                bestCoverage = coverage;
                center = i;
            }
        }

        // Remove all uncovered points covered by center.
        for (int i = 0; i < n; ++i) {
            if (uncovered[i] &&
                dist2(points[i], points[center]) <= d2) {
                uncovered[i] = false;
                --remaining;
            }
        }

        ++clusters;
    }

    return clusters;
}



struct Algorithm {
    string name;
    function<int(const vector<Point>&, double, mt19937&)> run;
};

string formatParam(double x) {
    ostringstream ss;
    ss << fixed << setprecision(4) << x;
    string s = ss.str();
    while (!s.empty() && s.back() == '0') s.pop_back();
    if (!s.empty() && s.back() == '.') s.pop_back();
    return s;
}

// Experiment configuration
struct ExperimentConfig {
    int n = 200;
    int trials = 30;
    string distribution = "gaussian"; // "uniform", "gaussian", "disks"
    double sigma = 0.04;
    double R = 0.08;
    int seed = 42;
    vector<Point> centers = {
        {0.20, 0.20}, {0.80, 0.20}, {0.50, 0.78}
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
            config.n, config.centers, config.sigma, generator);
        filename = "gaussian_sigma" + formatParam(config.sigma) + "_results.csv";
    } else if (config.distribution == "disks") {
        points = generateUniformDisks(
            config.n, config.centers, config.R, generator);
        filename = "disks_R" + formatParam(config.R) + "_results.csv";
    } else {
        throw invalid_argument("Unknown distribution: " + config.distribution);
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
                mt19937 rng(t); // Same seed across algorithms for this trial.

                auto start = chrono::steady_clock::now();
                int count = algorithms[i].run(points, d, rng);
                auto end = chrono::steady_clock::now();

                clusterSum[i] += count;
                timeSum[i] += chrono::duration<double, milli>(end - start).count();
            }
        }

        csv << d;
        for (double sum : clusterSum) csv << ',' << sum / config.trials;
        for (double sum : timeSum) csv << ',' << sum / config.trials;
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
    ExperimentConfig config;

    vector<Algorithm> algorithms = {
        {"Random", randomGreedy},
        {"Max Coverage", maxCoverage}
    };

    for (int s : {20}) {
        algorithms.push_back({
            "Sampled " + to_string(s),
            [s](const vector<Point>& points, double d, mt19937& rng) {
                return sampledMaxCoverage(points, d, s, rng);
            }
        });
    }

    algorithms.push_back({
        "CLUSTERFUCKS-L",
        [](const vector<Point>& points, double d, mt19937& rng) {
            (void)rng;
            return CLUSTERFUCKS_L(points, d, d / 2.0);
        }
    });

    algorithms.push_back({
        "CLUSTERFUCKS-M",
        [](const vector<Point>& points, double d, mt19937& rng) {
            (void)rng;
            return CLUSTERFUCKS_M(points, d, d / 2.0);
        }
    });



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
}
