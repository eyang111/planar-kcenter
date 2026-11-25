#pragma once

#include "algorithms.h"
#include <functional>
#include <iomanip>
#include <random>
#include <sstream>
#include <string>
#include <vector>

struct Algorithm {
    std::string name;
    std::function<int(const std::vector<Point>&, double, std::mt19937&)> run;
};

inline std::vector<Algorithm> getAlgorithms(
    double deltaRatio,
    double c = 2.0,
    double mOffsetRatio = 1.0,
    double amOffsetRatio = 2.0 / 3.0
) {
    auto format = [](double x) {
        std::ostringstream out;
        out << std::fixed << std::setprecision(3) << x;
        return out.str();
    };

    // No commas in names: experiments.cpp writes unquoted CSV fields.
    return {
        {"Random", randomGreedy},
        {"Max Coverage", maxCoverage},
        {"Farthest First", farthestFirst},
        {"Sampled 20", [](const std::vector<Point>& pts, double d, std::mt19937& rng) {
            return sampledMaxCoverage(pts, d, 20, rng);
        }},
        {"CLUSTERFUCKS-L (δ/d=" + format(deltaRatio) + ")",
         [deltaRatio](const std::vector<Point>& pts, double d, std::mt19937&) {
            return CLUSTERFUCKS_L(pts, d, d * deltaRatio);
         }},
        {"CLUSTERFUCKS-M (α=" + format(mOffsetRatio) + " δ/d=" + format(deltaRatio) + ")",
         [deltaRatio, mOffsetRatio](const std::vector<Point>& pts, double d, std::mt19937&) {
            return CLUSTERFUCKS_M(pts, d, d * deltaRatio, mOffsetRatio);
         }},
        {"CLUSTERFUCKS-AM (α=" + format(amOffsetRatio) + " c=" + format(c) + ")",
         [c, amOffsetRatio](const std::vector<Point>& pts, double d, std::mt19937&) {
            return CLUSTERFUCKS_AM(pts, d, c, amOffsetRatio);
         }},
    };
}
