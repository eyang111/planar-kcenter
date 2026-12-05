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

inline constexpr const char* AM = "CLUSTERFUCKS-AM";
inline constexpr const char* AM_BIO = "CLUSTERFUCKS-AM-bio";
inline constexpr const char* LEGACY_AM_BIO = "CLUSTERFUCKS-AM (bio)";

inline std::string canonicalAlgorithmName(const std::string& name) {
    return name == LEGACY_AM_BIO ? AM_BIO : name;
}

// Preserve the historical seed keys when changing display names.
inline const std::string& algorithmSeedName(const std::string& name) {
    static const std::string legacyName = LEGACY_AM_BIO;
    return name == AM_BIO ? legacyName : name;
}

inline Algorithm amAlgorithm(AMVariant variant, double c = 2.0) {
    return {variant == AMVariant::Geometric ? AM : AM_BIO,
            [c, variant](const std::vector<Point>& points, double d, std::mt19937&) {
                return clusterfucksAMR(points, d, variant, c).centers.size();
            }};
}

inline std::vector<Algorithm> getAlgorithms(
    double deltaRatio,
    double c = 2.0,
    double mOffsetRatio = 1.0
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
        amAlgorithm(AMVariant::Geometric, c),
        amAlgorithm(AMVariant::Biological, c),
    };
}
