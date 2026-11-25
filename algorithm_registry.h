#pragma once

#include "algorithms.h"
#include <functional>
#include <random>
#include <string>
#include <vector>

struct Algorithm {
    std::string name;
    std::function<int(const std::vector<Point>&, double, std::mt19937&)> run;
};

inline std::vector<Algorithm> getAlgorithms(double deltaRatio, double c = 2.0) {
    return {
        {"Random", randomGreedy},

        {"Max Coverage", maxCoverage},

        {"Farthest First", farthestFirst},

        {"Sampled 20", [](const std::vector<Point>& pts, double d, std::mt19937& rng) {
            return sampledMaxCoverage(pts, d, 20, rng);
        }},

        {"CLUSTERFUCKS-L", [deltaRatio](const std::vector<Point>& pts, double d, std::mt19937&) {
            return CLUSTERFUCKS_L(pts, d, d * deltaRatio);
        }},

        {"CLUSTERFUCKS-M", [deltaRatio](const std::vector<Point>& pts, double d, std::mt19937&) {
            return CLUSTERFUCKS_M(pts, d, d * deltaRatio);
        }},

        {"CLUSTERFUCKS-AM", [c](const std::vector<Point>& pts, double d, std::mt19937&) {
            return CLUSTERFUCKS_AM(pts, d, c);
        }},
    };
}
