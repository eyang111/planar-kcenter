// Fast standalone benchmark driver for Karger hard-input bake-off.
// Reads a headerless x,y CSV and radius d, runs all algorithms with verifyCover,
// and emits one JSON object to stdout: {"alg": {"centers": k, "ms": t}, ...}.
#include "algorithms.h"
#include "algorithm_registry.h"
#include <chrono>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Clock = chrono::steady_clock;
static double ms(Clock::time_point t) { return chrono::duration<double, milli>(Clock::now() - t).count(); }

static vector<Point> readPts(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("cannot open " + path);
    vector<Point> pts;
    string line;
    while (getline(f, line)) {
        if (line.empty()) continue;
        auto comma = line.find(',');
        if (comma == string::npos) continue;
        pts.push_back({stod(line.substr(0, comma)), stod(line.substr(comma + 1))});
    }
    return pts;
}

int main(int argc, char** argv) {
    if (argc < 3 || argc > 4) {
        cerr << "Usage: karger_bench_driver <csv_path> <d> [trial_rot]\n";
        return 1;
    }
    const vector<Point> pts = readPts(argv[1]);
    const double d = stod(argv[2]);
    const int rot = (argc == 4) ? stoi(argv[3]) : 0;
    prepareCLUSTERFUCKS_W(63);

    struct Entry {
        string name;
        bool checkSep;
        function<Result(const vector<Point>&, double)> fn;
    };
    const vector<Entry> methods = {
        {"hopper", true, [](const auto& p, double r) { return farthestFirstHopperR(p, r); }},
        {"maxcov", true, [](const auto& p, double r) { return gridMaxCoverageR(p, r, false); }},
        {"maxcov+LS", false, [](const auto& p, double r) {
            Result res = gridMaxCoverageR(p, r, false);
            res.centers = localSearch2to1(p, std::move(res.centers), r);
            return res;
        }},
        {"greedySC", false, [](const auto& p, double r) { return gridMaxCoverageR(p, r, true); }},
        {"greedySC+LS", false, [](const auto& p, double r) {
            Result res = gridMaxCoverageR(p, r, true);
            res.centers = localSearch2to1(p, std::move(res.centers), r);
            return res;
        }},
        {"CLUSTERFUCKS-L", true, [](const auto& p, double r) { return shiftSweepGridLR(p, r, 0.5 * r, 1.0, WGrid::Hash); }},
        {AM, true, [](const auto& p, double r) { return clusterfucksAMR(p, r); }},
        {AM_BIO, true, [](const auto& p, double r) { return clusterfucksAMR(p, r, AMVariant::Biological); }},
        {"centroid", true, [](const auto& p, double r) { return sweepCentroidGridR(p, r); }},
        {"centroid+LS", false, [](const auto& p, double r) {
            Result res = sweepCentroidGridR(p, r);
            res.centers = localSearch2to1(p, std::move(res.centers), r);
            return res;
        }},
        {"CLUSTERFUCKS-W", true, [](const auto& p, double r) { return clusterfucksWR(p, r, 63, 8.0, WGrid::Hash); }},
        {"CLUSTERFUCKS-W+LS", false, [](const auto& p, double r) {
            Result res = clusterfucksWR(p, r, 63, 8.0, WGrid::Hash);
            res.centers = localSearch2to1(p, std::move(res.centers), r);
            return res;
        }},
    };

    const size_t M = methods.size();
    vector<Result> res(M);
    vector<double> times(M);
    for (size_t step = 0; step < M; ++step) {
        size_t i = (step + (size_t)(rot % (int)M + (int)M)) % M;
        auto t0 = Clock::now();
        res[i] = methods[i].fn(pts, d);
        times[i] = ms(t0);
        if (!verifyCover(pts, res[i].centers, d, methods[i].checkSep)) {
            cerr << "VERIFY_FAIL: " << methods[i].name << " on " << argv[1] << " d=" << d << "\n";
            return 2;
        }
    }

    cout << setprecision(6) << "{";
    for (size_t i = 0; i < M; ++i) {
        if (i > 0) cout << ",";
        cout << "\"" << methods[i].name << "\":{\"centers\":" << res[i].centers.size()
             << ",\"ms\":" << times[i] << "}";
    }
    cout << "}\n";
    return 0;
}
