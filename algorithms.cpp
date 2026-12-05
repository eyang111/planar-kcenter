#include "algorithms.h"
#include "grid.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <tuple>
using namespace std;

const double PI = acos(-1.0);

// ----------------------------------------------------------------- random

double uniform01(mt19937& rng) {
    unsigned long long a = rng() >> 5, b = rng() >> 6;
    return (a * 67108864.0 + b) / 9007199254740992.0;
}

double normal01(mt19937& rng) {
    double u = 1.0 - uniform01(rng), v = uniform01(rng);
    return sqrt(-2.0 * log(u)) * cos(2 * PI * v);
}

int uniformInt(int lo, int hi, mt19937& rng) {
    unsigned range = (unsigned)(hi - lo) + 1u, limit = 4294967295u - 4294967295u % range;
    unsigned r;
    do r = rng(); while (r >= limit);
    return lo + (int)(r % range);
}

double dist2(const Point& a, const Point& b) {
    double dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy;
}

// ----------------------------------------------------------------- generators

static Point inDisk(Point c, double R, mt19937& rng) {
    double t = 2 * PI * uniform01(rng), r = R * sqrt(uniform01(rng));
    return {c.x + r * cos(t), c.y + r * sin(t)};
}

vector<Point> generateUniform(int n, mt19937& rng) {
    vector<Point> pts(n);
    for (auto& p : pts) { p.x = uniform01(rng); p.y = uniform01(rng); }
    return pts;
}

vector<Point> generateGaussianClusters(int n, const vector<Point>& centers, double sigma, mt19937& rng) {
    vector<Point> pts(n);
    for (int i = 0; i < n; ++i) {
        Point c = centers[i % centers.size()];
        pts[i].x = c.x + sigma * normal01(rng);
        pts[i].y = c.y + sigma * normal01(rng);
    }
    return pts;
}

vector<Point> generateUniformDisks(int n, const vector<Point>& centers, double R, mt19937& rng) {
    return generateDisksMixedRadii(n, centers, {R}, rng);
}

vector<Point> generateDisksMixedRadii(int n, const vector<Point>& centers, const vector<double>& radii, mt19937& rng) {
    vector<Point> pts(n);
    for (int i = 0; i < n; ++i) {
        int j = i % centers.size();
        pts[i] = inDisk(centers[j], radii[j % radii.size()], rng);
    }
    return pts;
}

vector<Point> generateEllipses(int n, const vector<Point>& centers, double a, double b,
                               const vector<double>& angles, mt19937& rng) {
    vector<Point> pts(n);
    for (int i = 0; i < n; ++i) {
        int j = i % centers.size();
        Point u = inDisk({0, 0}, 1, rng);
        double t = angles[j % angles.size()], x = a * u.x, y = b * u.y;
        pts[i] = {centers[j].x + x * cos(t) - y * sin(t), centers[j].y + x * sin(t) + y * cos(t)};
    }
    return pts;
}

vector<Point> generateMixture(int n, const vector<Point>& centers, const vector<double>& weights,
                              const vector<double>& sigmas, mt19937& rng) {
    double total = 0;
    for (double w : weights) total += w;
    vector<Point> pts(n);
    for (int i = 0; i < n; ++i) {
        double u = uniform01(rng) * total;
        size_t j = 0;
        while (j + 1 < weights.size() && u >= weights[j]) u -= weights[j++];
        pts[i].x = centers[j].x + sigmas[j] * normal01(rng);
        pts[i].y = centers[j].y + sigmas[j] * normal01(rng);
    }
    return pts;
}

// ----------------------------------------------------------------- helpers

// Points sorted by x (then y, then index), for the sweep algorithms.
static vector<int> byX(const vector<Point>& pts) {
    vector<int> order(pts.size());
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int i, int j) {
        return tie(pts[i].x, pts[i].y, i) < tie(pts[j].x, pts[j].y, j);
    });
    return order;
}

using SweepClock = chrono::steady_clock;

class SweepTimer {
    double* elapsed;
    SweepClock::time_point start;
public:
    explicit SweepTimer(double* elapsed) : elapsed(elapsed) {
        if (elapsed) start = SweepClock::now();
    }
    ~SweepTimer() {
        if (elapsed)
            *elapsed += chrono::duration<double, milli>(SweepClock::now() - start).count();
    }
};

static const vector<int>& sweepOrder(const vector<Point>& points, SweepWorkspace& work) {
    if (work.order.empty()) work.order = byX(points);
    return work.order;
}

// Visit the uncovered points within d of c, using the x-sorted order (only the
// strip [c.x - d, c.x + d] is scanned).
template <class F>
static void inStrip(const vector<Point>& pts, const vector<int>& order, const vector<char>& covered,
                    int c, double d, long long& dists, F f) {
    auto it = lower_bound(order.begin(), order.end(), pts[c].x - d,
                          [&](int i, double x) { return pts[i].x < x; });
    for (; it != order.end() && pts[*it].x <= pts[c].x + d; ++it)
        if (!covered[*it]) {
            ++dists;
            if (dist2(pts[c], pts[*it]) <= d * d) f(*it);
        }
}

// ----------------------------------------------------------------- algorithms

Result randomGreedyR(const vector<Point>& pts, double d, mt19937& rng) {
    Result res;
    Grid grid(pts, d);
    vector<char> covered(pts.size(), 0);
    vector<int> live(pts.size()), pos(pts.size());   // uncovered points, O(1) removal
    for (size_t i = 0; i < pts.size(); ++i) live[i] = pos[i] = i;
    while (!live.empty()) {
        int c = live[uniformInt(0, live.size() - 1, rng)];
        res.centers.push_back(c);
        grid.near(pts[c], 1, [&](int j) {
            if (covered[j]) return;
            ++res.dists;
            if (dist2(pts[c], pts[j]) > d * d) return;
            covered[j] = 1;
            pos[live.back()] = pos[j];
            live[pos[j]] = live.back();
            live.pop_back();
        });
    }
    return res;
}

Result maxCoverageR(const vector<Point>& pts, double d) {
    Result res;
    int n = pts.size(), left = n;
    vector<char> covered(n, 0);
    while (left > 0) {
        int best = -1, center = -1;
        for (int i = 0; i < n; ++i) {
            if (covered[i]) continue;
            int count = 0;
            for (int j = 0; j < n; ++j)
                if (!covered[j]) { ++res.dists; count += dist2(pts[i], pts[j]) <= d * d; }
            if (count > best) { best = count; center = i; }
        }
        res.centers.push_back(center);
        for (int j = 0; j < n; ++j)
            if (!covered[j]) { ++res.dists; if (dist2(pts[center], pts[j]) <= d * d) { covered[j] = 1; --left; } }
    }
    return res;
}

Result gridMaxCoverageR(const vector<Point>& pts, double d, bool anyCenter) {
    // cov[i] = number of uncovered points within d of i. When a point gets
    // covered, its neighbors' counts drop by one. A lazy max-heap on
    // (count, -index) returns the same center as the brute-force version.
    Result res;
    int n = pts.size(), left = n;
    Grid grid(pts, d);
    vector<char> covered(n, 0);
    vector<int> cov(n, 0), newly;
    priority_queue<pair<int, int>> heap;
    for (int i = 0; i < n; ++i) {
        grid.near(pts[i], 1, [&](int j) { ++res.dists; cov[i] += dist2(pts[i], pts[j]) <= d * d; });
        heap.push({cov[i], -i});
    }
    while (left > 0) {
        auto [c, neg] = heap.top();
        heap.pop();
        int i = -neg;
        if ((covered[i] && !anyCenter) || c != cov[i] || c == 0) continue;   // stale heap entry
        res.centers.push_back(i);
        newly.clear();
        grid.near(pts[i], 1, [&](int j) {
            if (covered[j]) return;
            ++res.dists;
            if (dist2(pts[i], pts[j]) <= d * d) { covered[j] = 1; --left; newly.push_back(j); }
        });
        for (int j : newly)
            grid.near(pts[j], 1, [&](int t) {
                if (covered[t] && !anyCenter) return;
                ++res.dists;
                if (dist2(pts[j], pts[t]) <= d * d) heap.push({--cov[t], -t});
            });
    }
    return res;
}

Result sampledMaxCoverageR(const vector<Point>& pts, double d, int sample, mt19937& rng) {
    Result res;
    Grid grid(pts, d);
    vector<char> covered(pts.size(), 0);
    vector<int> live(pts.size()), pos(pts.size());
    for (size_t i = 0; i < pts.size(); ++i) live[i] = pos[i] = i;
    auto countNear = [&](int i) {
        int count = 0;
        grid.near(pts[i], 1, [&](int j) { if (!covered[j]) { ++res.dists; count += dist2(pts[i], pts[j]) <= d * d; } });
        return count;
    };
    while (!live.empty()) {
        int best = -1, center = -1;
        for (int t = 0; t < sample; ++t) {           // sample with replacement
            int i = live[uniformInt(0, live.size() - 1, rng)], count = countNear(i);
            if (count > best) { best = count; center = i; }
        }
        res.centers.push_back(center);
        grid.near(pts[center], 1, [&](int j) {
            if (covered[j]) return;
            ++res.dists;
            if (dist2(pts[center], pts[j]) > d * d) return;
            covered[j] = 1;
            pos[live.back()] = pos[j];
            live[pos[j]] = live.back();
            live.pop_back();
        });
    }
    return res;
}

Result farthestFirstR(const vector<Point>& pts, double d) {
    Result res;
    vector<double> mind(pts.size(), numeric_limits<double>::infinity());
    int c = 0;
    while (!pts.empty()) {
        res.centers.push_back(c);
        int far = 0;
        for (size_t i = 0; i < pts.size(); ++i) {
            ++res.dists;
            mind[i] = min(mind[i], dist2(pts[i], pts[c]));
            if (mind[i] > mind[far]) far = i;
        }
        if (mind[far] <= d * d) break;
        c = far;
    }
    return res;
}

Result shiftSweepR(const vector<Point>& pts, double d, double delta, bool maxCov, bool mustCoverP,
                   double offsetRatio, SweepTrial trial, bool backwardFallback) {
    if (delta < 0) throw invalid_argument("delta must be nonnegative");
    Result res;
    int n = pts.size(), left = n;
    SweepWorkspace local;
    auto& work = trial.workspace ? *trial.workspace : local;
    auto& covered = trial.reuseBuffers ? work.covered : local.covered;
    const vector<int>* sorted;
    {
        SweepTimer setup(trial.profile ? &trial.profile->setupMs : nullptr);
        sorted = &sweepOrder(pts, work);
        covered.assign(n, false);
    }
    const auto& order = *sorted;
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first], center = p, best = -1;
        int candidates = 0;
        vector<int> tracedCandidates, newlyCovered;
        const Point q = {pts[p].x + offsetRatio * d, pts[p].y};
        {
            SweepTimer enumeration(trial.profile ? &trial.profile->enumerationMs : nullptr);
            auto it = lower_bound(order.begin() + first, order.end(), q.x - delta,
                                  [&](int i, double x) { return pts[i].x < x; });
            const double right = q.x + delta;
            for (; it != order.end() && pts[*it].x <= right; ++it) {
                int i = *it;
                if (covered[i]) continue;
                ++res.dists;
                if (dist2(pts[i], q) > delta * delta) continue;
                if (mustCoverP && dist2(pts[i], pts[p]) > d * d) continue;
                if (trial.trace) tracedCandidates.push_back(i);
                if (trial.diagnostics) ++candidates;
                if (!maxCov) { center = i; break; }
                int count = 0;
                {
                    SweepTimer scoring(trial.profile ? &trial.profile->scoringMs : nullptr);
                    inStrip(pts, order, covered, i, d, res.dists, [&](int) { ++count; });
                }
                if (count > best) { best = count; center = i; }
            }
            if (backwardFallback && best < 0) {
                const auto afterPivot = order.begin() + first + 1;
                auto backward = upper_bound(afterPivot, order.end(), q.x,
                                            [&](double x, int i) { return x < pts[i].x; });
                while (backward != afterPivot) {
                    int i = *--backward;
                    if (covered[i]) continue;
                    ++res.dists;
                    if (dist2(pts[i], pts[p]) <= d * d) {
                        center = i;
                        break;
                    }
                }
            }
        }
        res.centers.push_back(center);
        if (trial.budget && (int)res.centers.size() > trial.budget) break;
        SweepTimer marking(trial.profile ? &trial.profile->markingMs : nullptr);
        int before = left;
        inStrip(pts, order, covered, center, d, res.dists, [&](int j) {
            covered[j] = 1;
            --left;
            if (trial.trace) newlyCovered.push_back(j);
        });
        if (trial.trace)
            (*trial.trace)(p, q, delta, center, tracedCandidates.empty(), tracedCandidates, newlyCovered);
        if (auto* stats = trial.diagnostics) {
            ++stats->iterations;
            stats->candidates += candidates;
            stats->pivotMisses += dist2(pts[center], pts[p]) > d * d;
            stats->pointsCovered += before - left;
            stats->fallbacks += candidates == 0;
        }
    }
    return res;
}

static void validateGridRadius(double d, const char* caller) {
    if (!(d > 0.0) || !std::isfinite(d))
        throw invalid_argument(string(caller) + ": radius d must be positive and finite");
}

static void validateGather(double gather, const char* caller) {
    if (!(gather >= 1.0) || !std::isfinite(gather))
        throw invalid_argument(string(caller) + ": gather multiplier must be finite and >= 1");
}

template <class GridType>
static Result shiftSweepGridLWith(const vector<Point>& pts, double d, double delta,
                                  double offsetRatio, DiagStats* diag) {
    validateGridRadius(d, "shiftSweepGridLR");
    if (delta < 0.0 || !std::isfinite(delta))
        throw invalid_argument("shiftSweepGridLR: delta must be finite and nonnegative");
    if (!std::isfinite(offsetRatio))
        throw invalid_argument("shiftSweepGridLR: offsetRatio must be finite");
    Result res;
    int n = (int)pts.size(), left = n;
    if (n == 0) return res;
    auto t0 = SweepClock::now();
    vector<int> order = byX(pts);
    auto t1 = diag ? SweepClock::now() : t0;
    GridType grid(pts, d);
    auto t2 = SweepClock::now();
    if (diag) {
        diag->sortMs += chrono::duration<double, milli>(t1 - t0).count();
        diag->gridBuildMs += chrono::duration<double, milli>(t2 - t1).count();
    }
    res.setupMs = chrono::duration<double, milli>(t2 - t0).count();
    vector<char> covered(n, 0);
    auto less = [&](int a, int b) {
        return tie(pts[a].x, pts[a].y, a) < tie(pts[b].x, pts[b].y, b);
    };
    double ringD = ceil(delta / d);
    if (ringD > 1e6) throw invalid_argument("shiftSweepGridLR: delta / d exceeds supported ring range");
    int rings = max(1, (int)ringD);
    unordered_map<long long, int> visits, lastStep;
    int step = 0;
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        int center = -1;
        ++step;
        Point q = {pts[p].x + offsetRatio * d, pts[p].y};
        SweepClock::time_point te0, te1;
        if (diag) {
            te0 = SweepClock::now();
            grid.nearUncoveredDiag(q, rings, covered, step, visits, lastStep,
                                   diag->cellLookups, diag->occupiedHits,
                                   diag->entriesScanned, diag->coveredSkipped, [&](int i) {
                ++res.dists;
                if (dist2(pts[i], q) <= delta * delta && (center < 0 || less(i, center))) center = i;
            });
            if (center < 0) center = p;
            te1 = SweepClock::now();
        } else {
            grid.nearUncovered(q, rings, covered, [&](int i) {
                ++res.dists;
                if (dist2(pts[i], q) <= delta * delta && (center < 0 || less(i, center))) center = i;
            });
            if (center < 0) center = p;
        }
        res.centers.push_back(center);
        if (diag) {
            grid.coverNearDiag(pts[center], 1, covered, step, visits, lastStep,
                               diag->cellLookups, diag->occupiedHits,
                               diag->entriesScanned, diag->coveredSkipped, [&](int j) {
                ++res.dists;
                if (dist2(pts[center], pts[j]) <= d * d) { --left; return true; }
                return false;
            });
            auto te2 = SweepClock::now();
            diag->enumMs += chrono::duration<double, milli>(te1 - te0).count();
            diag->markMs += chrono::duration<double, milli>(te2 - te1).count();
        } else {
            grid.coverNear(pts[center], 1, covered, [&](int j) {
                ++res.dists;
                if (dist2(pts[center], pts[j]) <= d * d) { --left; return true; }
                return false;
            });
        }
    }
    if (diag && !visits.empty()) {
        long long sum = 0, mx = 0;
        for (auto& kv : visits) { sum += kv.second; mx = max<long long>(mx, kv.second); }
        diag->maxCellVisits = mx;
        diag->meanCellVisits = (double)sum / (double)grid.cells.size();
    }
    return res;
}

Result shiftSweepGridLR(const vector<Point>& pts, double d, double delta, double offsetRatio,
                        WGrid backend, DiagStats* diag) {
    if (backend == WGrid::Hash) return shiftSweepGridLWith<Grid>(pts, d, delta, offsetRatio, diag);
    return shiftSweepGridLWith<TreeGrid>(pts, d, delta, offsetRatio, diag);
}

Result sweepCentroidR(const vector<Point>& pts, double d, double gather, DiagStats* diag) {
    validateGridRadius(d, "sweepCentroidR");
    validateGather(gather, "sweepCentroidR");
    Result res;
    int n = pts.size(), left = n;
    if (n == 0) return res;
    auto t0 = SweepClock::now();
    vector<int> order = byX(pts);
    auto t1 = SweepClock::now();
    if (diag) diag->sortMs += chrono::duration<double, milli>(t1 - t0).count();
    res.setupMs = chrono::duration<double, milli>(t1 - t0).count();
    vector<char> covered(n, 0);
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        SweepClock::time_point te0;
        if (diag) te0 = SweepClock::now();
        // Uncovered points all have x >= p.x, so scanning forward suffices.
        double sx = 0, sy = 0;
        int m = 0;
        for (size_t k = first; k < order.size() && pts[order[k]].x <= pts[p].x + gather * d; ++k) {
            int i = order[k];
            if (diag) ++diag->entriesScanned;
            if (covered[i]) { if (diag) ++diag->coveredSkipped; continue; }
            ++res.dists;
            if (dist2(pts[i], pts[p]) <= gather * gather * d * d) { sx += pts[i].x; sy += pts[i].y; ++m; }
        }
        Point mu = {sx / m, sy / m};
        int center = p;
        ++res.dists;
        double bestD = dist2(pts[p], mu);
        for (size_t k = first; k < order.size() && pts[order[k]].x <= pts[p].x + d; ++k) {
            int i = order[k];
            if (diag) ++diag->entriesScanned;
            if (covered[i]) { if (diag) ++diag->coveredSkipped; continue; }
            ++res.dists;
            if (dist2(pts[i], pts[p]) > d * d) continue;
            ++res.dists;
            double e = dist2(pts[i], mu);
            if (e < bestD || (e == bestD && i < center)) { bestD = e; center = i; }
        }
        SweepClock::time_point te1;
        if (diag) te1 = SweepClock::now();
        res.centers.push_back(center);
        if (diag) {
            auto it = lower_bound(order.begin(), order.end(), pts[center].x - d,
                                  [&](int i, double x) { return pts[i].x < x; });
            for (; it != order.end() && pts[*it].x <= pts[center].x + d; ++it) {
                ++diag->entriesScanned;
                if (covered[*it]) { ++diag->coveredSkipped; continue; }
                ++res.dists;
                if (dist2(pts[*it], pts[center]) <= d * d) { covered[*it] = 1; --left; }
            }
            auto te2 = SweepClock::now();
            diag->enumMs += chrono::duration<double, milli>(te1 - te0).count();
            diag->markMs += chrono::duration<double, milli>(te2 - te1).count();
        } else {
            inStrip(pts, order, covered, center, d, res.dists, [&](int j) { covered[j] = 1; --left; });
        }
    }
    return res;
}

template <class GridType>
static Result sweepCentroidWithGrid(const vector<Point>& pts, double d, double gather,
                                    SweepTrial trial, DiagStats* diag) {
    validateGridRadius(d, "sweepCentroidGridR");
    validateGather(gather, "sweepCentroidGridR");
    Result res;
    int n = pts.size(), left = n;
    if (n == 0) return res;
    double ringD = ceil(gather);
    if (ringD > 1e6) throw invalid_argument("sweepCentroidGridR: gather exceeds supported ring range");
    int rings = (int)ringD;
    auto t0 = SweepClock::now();
    SweepWorkspace local;
    auto& work = trial.workspace ? *trial.workspace : local;
    const auto& order = sweepOrder(pts, work);
    auto t1 = diag ? SweepClock::now() : t0;
    auto& covered = trial.reuseBuffers ? work.covered : local.covered;
    covered.assign(n, false);
    GridType grid(pts, d);
    auto t2 = SweepClock::now();
    if (diag) {
        diag->sortMs += chrono::duration<double, milli>(t1 - t0).count();
        diag->gridBuildMs += chrono::duration<double, milli>(t2 - t1).count();
    }
    res.setupMs = chrono::duration<double, milli>(t2 - t0).count();
    if (trial.profile) trial.profile->setupMs += res.setupMs;
    unordered_map<long long, int> visits, lastStep;
    int step = 0;
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        int center = p;
        ++step;
        SweepClock::time_point te0;
        if (diag) te0 = SweepClock::now();
        {
            SweepTimer enumeration(trial.profile ? &trial.profile->enumerationMs : nullptr);
            double sx = 0, sy = 0;
            int m = 0;
            if (diag) {
                grid.nearUncoveredDiag(pts[p], rings, covered, step, visits, lastStep,
                                       diag->cellLookups, diag->occupiedHits,
                                       diag->entriesScanned, diag->coveredSkipped, [&](int i) {
                    ++res.dists;
                    if (dist2(pts[i], pts[p]) <= gather * gather * d * d) { sx += pts[i].x; sy += pts[i].y; ++m; }
                });
            } else {
                grid.nearUncovered(pts[p], rings, covered, [&](int i) {
                    ++res.dists;
                    if (dist2(pts[i], pts[p]) <= gather * gather * d * d) { sx += pts[i].x; sy += pts[i].y; ++m; }
                });
            }
            Point mu = {sx / m, sy / m};
            ++res.dists;
            double bestD = dist2(pts[p], mu);
            if (diag) {
                grid.nearUncoveredDiag(pts[p], 1, covered, step, visits, lastStep,
                                       diag->cellLookups, diag->occupiedHits,
                                       diag->entriesScanned, diag->coveredSkipped, [&](int i) {
                    ++res.dists;
                    if (dist2(pts[i], pts[p]) > d * d) return;
                    ++res.dists;
                    double e = dist2(pts[i], mu);
                    if (e < bestD || (e == bestD && i < center)) { bestD = e; center = i; }
                });
            } else {
                grid.nearUncovered(pts[p], 1, covered, [&](int i) {
                    ++res.dists;
                    if (dist2(pts[i], pts[p]) > d * d) return;
                    ++res.dists;
                    double e = dist2(pts[i], mu);
                    if (e < bestD || (e == bestD && i < center)) { bestD = e; center = i; }
                });
            }
        }
        SweepClock::time_point te1;
        if (diag) te1 = SweepClock::now();
        res.centers.push_back(center);
        if (trial.budget && (int)res.centers.size() > trial.budget) break;
        SweepTimer marking(trial.profile ? &trial.profile->markingMs : nullptr);
        if (diag) {
            grid.coverNearDiag(pts[center], 1, covered, step, visits, lastStep,
                               diag->cellLookups, diag->occupiedHits,
                               diag->entriesScanned, diag->coveredSkipped, [&](int j) {
                ++res.dists;
                if (dist2(pts[center], pts[j]) <= d * d) { --left; return true; }
                return false;
            });
            auto te2 = SweepClock::now();
            diag->enumMs += chrono::duration<double, milli>(te1 - te0).count();
            diag->markMs += chrono::duration<double, milli>(te2 - te1).count();
        } else {
            grid.coverNear(pts[center], 1, covered, [&](int j) {
                ++res.dists;
                if (dist2(pts[center], pts[j]) <= d * d) { --left; return true; }
                return false;
            });
        }
    }
    if (diag && !visits.empty()) {
        long long sum = 0, mx = 0;
        for (auto& kv : visits) { sum += kv.second; mx = max<long long>(mx, kv.second); }
        diag->maxCellVisits = mx;
        diag->meanCellVisits = (double)sum / (double)grid.cells.size();
    }
    return res;
}

Result sweepCentroidGridR(const vector<Point>& pts, double d, double gather,
                          SweepTrial trial, WGrid backend, DiagStats* diag) {
    if (backend == WGrid::Hash) return sweepCentroidWithGrid<Grid>(pts, d, gather, trial, diag);
    return sweepCentroidWithGrid<TreeGrid>(pts, d, gather, trial, diag);
}

// Heuristic O(1) backend selector: sample 256 strided points, estimate mean vertical
// span (in multiples of d) inside each gather*d x-strip. Thin horizontal inputs
// stack few centers per strip, so skipping hash-grid build wins; vertically thick
// inputs rescan strips many times, so the hash grid wins.
Result sweepCentroidAutoR(const vector<Point>& pts, double d, double gather, bool* choseGrid) {
    validateGridRadius(d, "sweepCentroidAutoR");
    validateGather(gather, "sweepCentroidAutoR");
    int n = (int)pts.size();
    if (n <= 512) {
        if (choseGrid) *choseGrid = false;
        return sweepCentroidR(pts, d, gather);
    }
    int S = min(n, 256);
    vector<Point> sample;
    sample.reserve(S);
    for (int i = 0; i < S; ++i) sample.push_back(pts[(long long)i * n / S]);
    sort(sample.begin(), sample.end(), [](const Point& a, const Point& b) { return a.x < b.x; });
    double halfW = gather * d;
    double sumYBlocks = 0.0;
    int lo = 0, hi = 0;
    for (int i = 0; i < S; ++i) {
        while (lo < S && sample[lo].x < sample[i].x - halfW) ++lo;
        while (hi < S && sample[hi].x <= sample[i].x + halfW) ++hi;
        double yMin = sample[i].y, yMax = sample[i].y;
        for (int j = lo; j < hi; ++j) {
            yMin = min(yMin, sample[j].y);
            yMax = max(yMax, sample[j].y);
        }
        sumYBlocks += (yMax - yMin) / d;
    }
    bool useGrid = (sumYBlocks / S) > 2.5;
    if (choseGrid) *choseGrid = useGrid;
    return useGrid ? sweepCentroidGridR(pts, d, gather) : sweepCentroidR(pts, d, gather);
}

// ----------------------------------------------------------------- CLUSTERFUCKS-W

// Generate and cache the K fixed target offsets in the unit right half-disk.
const vector<Point>& clusterfucksWTargets(int K) {
    static map<int, vector<Point>> cache;
    auto it = cache.find(K);
    if (it != cache.end()) return it->second;

    vector<Point> pool;
    for (int i = 0; i <= 40; ++i)
        for (int j = -40; j <= 40; ++j)
            if (i * i + j * j <= 1600)
                pool.push_back({i / 40.0, j / 40.0});

    if (K < 1 || K > (int)pool.size())
        throw invalid_argument("K must be between 1 and the number of lattice points");

    vector<Point> targets = {{0.6, 0.0}};
    vector<double> nearest(pool.size());
    for (size_t i = 0; i < pool.size(); ++i)
        nearest[i] = dist2(pool[i], targets[0]);

    // Gonzalez on the fixed lattice (input-independent).
    while ((int)targets.size() < K) {
        int farthest = 0;
        for (int i = 1; i < (int)pool.size(); ++i)
            if (nearest[i] > nearest[farthest] + 1e-15)
                farthest = i;
        targets.push_back(pool[farthest]);
        for (size_t i = 0; i < pool.size(); ++i)
            nearest[i] = min(nearest[i], dist2(pool[i], targets.back()));
    }
    return cache.emplace(K, std::move(targets)).first->second;
}

void prepareCLUSTERFUCKS_W(int K) {
    (void)clusterfucksWTargets(K);
}

template <class GridType>
static Result clusterfucksWWithGrid(const vector<Point>& points, double d, int K, double lambda,
                                    SweepTrial trial, DiagStats* diag) {
    if (!isfinite(d) || d <= 0 || !isfinite(lambda) || lambda < 0)
        throw invalid_argument("d must be positive and lambda nonnegative and finite");
    const auto& targets = clusterfucksWTargets(K);
    Result res;
    int n = (int)points.size();
    if (n == 0) return res;
    double d2 = d * d;

    auto t0 = SweepClock::now();
    SweepWorkspace local;
    auto& work = trial.workspace ? *trial.workspace : local;
    const auto& order = sweepOrder(points, work);
    auto t1 = diag ? SweepClock::now() : t0;
    GridType grid(points, d);
    auto t2 = SweepClock::now();
    auto less = [&](int i, int j) {
        return tie(points[i].x, points[i].y, i) <
               tie(points[j].x, points[j].y, j);
    };
    if (diag) {
        diag->sortMs += chrono::duration<double, milli>(t1 - t0).count();
        diag->gridBuildMs += chrono::duration<double, milli>(t2 - t1).count();
    }
    res.setupMs = chrono::duration<double, milli>(t2 - t0).count();

    auto& buffers = trial.reuseBuffers ? work : local;
    auto& covered = buffers.covered;
    auto& seen = buffers.seen;
    covered.assign(n, false);
    seen.assign(n, false);
    auto& nearby = buffers.nearby;
    auto& candidates = buffers.candidates;
    auto& reps = buffers.representatives;
    auto& weights = buffers.weights;
    auto& bestDist = buffers.targetDistances;
    reps.resize(targets.size());
    bestDist.resize(targets.size());
    if (trial.profile)
        trial.profile->setupMs += chrono::duration<double, milli>(SweepClock::now() - t0).count();
    unordered_map<long long, int> visits, lastStep;
    int step = 0;
    int remaining = n, first = 0;

    while (remaining > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        int center = p;
        ++step;
        SweepClock::time_point te0, te1, te2;
        if (diag) te0 = SweepClock::now();
        {
            SweepTimer enumeration(trial.profile ? &trial.profile->enumerationMs : nullptr);
            nearby.clear();
            candidates.clear();
            weights.clear();
            fill(reps.begin(), reps.end(), p);
            fill(bestDist.begin(), bestDist.end(), 1e300);

            auto visitPt = [&](int i) {
                if (covered[i]) { if (diag) ++diag->coveredSkipped; return; }
                double dx = (points[i].x - points[p].x) / d;
                double dy = (points[i].y - points[p].y) / d;
                double r2 = dx * dx + dy * dy;
                ++res.dists;
                if (r2 > 4.0 + 1e-12) return;
                nearby.push_back(i);
                weights.push_back(1 + lambda * max(0.0, 1 - dx));

                // Every representative must cover p.
                ++res.dists;
                if (dist2(points[i], points[p]) > d2) return;
                res.targetDists += (long long)targets.size();
                for (size_t k = 0; k < targets.size(); ++k) {
                    double tx = dx - targets[k].x;
                    double ty = dy - targets[k].y;
                    double e = tx * tx + ty * ty;
                    if (e < bestDist[k] ||
                        (e == bestDist[k] && less(i, reps[k]))) {
                        bestDist[k] = e;
                        reps[k] = i;
                    }
                }
            };
            // Gather the 2d neighborhood once from the 5x5 grid cells around p.
            if (diag) grid.nearDiag(points[p], 2, step, visits, lastStep, diag->cellLookups, diag->occupiedHits, diag->entriesScanned, visitPt);
            else grid.near(points[p], 2, visitPt);

            for (int i : reps) {
                if (!seen[i]) {
                    seen[i] = true;
                    candidates.push_back(i);
                }
            }
            for (int i : candidates) seen[i] = false;
        }
        if (diag) te1 = SweepClock::now();
        {
            SweepTimer scoring(trial.profile ? &trial.profile->scoringMs : nullptr);
            double bestScore = -1;
            for (int i : candidates) {
                double score = 0;
                for (size_t j = 0; j < nearby.size(); ++j) {
                    ++res.dists;
                    if (dist2(points[i], points[nearby[j]]) <= d2)
                        score += weights[j];
                }
                if (score > bestScore + 1e-12 ||
                    (abs(score - bestScore) <= 1e-12 && less(i, center))) {
                    bestScore = score;
                    center = i;
                }
            }
        }
        if (diag) te2 = SweepClock::now();
        res.centers.push_back(center);
        if (trial.budget && (int)res.centers.size() > trial.budget) break;
        SweepTimer marking(trial.profile ? &trial.profile->markingMs : nullptr);
        for (int j : nearby) {
            ++res.dists;
            if (dist2(points[center], points[j]) <= d2) {
                covered[j] = true;
                --remaining;
            }
        }
        if (diag) {
            auto te3 = SweepClock::now();
            diag->enumMs += chrono::duration<double, milli>(te1 - te0).count();
            diag->scoreMs += chrono::duration<double, milli>(te2 - te1).count();
            diag->markMs += chrono::duration<double, milli>(te3 - te2).count();
        }
    }
    if (diag && !visits.empty()) {
        long long sum = 0, mx = 0;
        for (auto& kv : visits) { sum += kv.second; mx = max<long long>(mx, kv.second); }
        diag->maxCellVisits = mx;
        diag->meanCellVisits = (double)sum / (double)grid.cells.size();
    }
    return res;
}

Result clusterfucksWR(const vector<Point>& points, double d, int K, double lambda,
                      WGrid backend, SweepTrial trial, DiagStats* diag) {
    if (backend == WGrid::Hash) return clusterfucksWWithGrid<Grid>(points, d, K, lambda, trial, diag);
    return clusterfucksWWithGrid<TreeGrid>(points, d, K, lambda, trial, diag);
}

Result farthestFirstGridR(const vector<Point>& pts, double d, DiagStats* diag) {
    validateGridRadius(d, "farthestFirstGridR");
    // A new center c can only lower mind[i] for points closer to c than the
    // current covering radius r, so only cells within r of c are visited.
    // A lazy max-heap on (mind, -index) gives the farthest point.
    Result res;
    int n = pts.size();
    if (n == 0) return res;
    SweepClock::time_point t0;
    if (diag) t0 = SweepClock::now();
    Grid grid(pts, d);
    if (diag) diag->gridBuildMs += chrono::duration<double, milli>(SweepClock::now() - t0).count();
    vector<double> mind(n, numeric_limits<double>::infinity());
    priority_queue<pair<double, int>> heap;
    int c = 0;
    double r = numeric_limits<double>::infinity();
    while (true) {
        res.centers.push_back(c);
        auto update = [&](int i) {
            ++res.dists;
            if (diag) { ++diag->pointDists; ++diag->entriesScanned; }
            double e = dist2(pts[i], pts[c]);
            if (e < mind[i]) {
                mind[i] = e;
                heap.push({e, -i});
                if (diag) ++diag->heapPushes;
            }
        };
        if (std::isinf(r)) for (int i = 0; i < n; ++i) update(i);
        else grid.near(pts[c], (int)ceil(sqrt(r) / d), update);
        while (heap.top().first != mind[-heap.top().second]) {
            heap.pop();
            if (diag) ++diag->heapPops;
        }
        r = heap.top().first;
        if (r <= d * d) break;
        c = -heap.top().second;
    }
    return res;
}

static Result hopper(const vector<Point>& pts, double d, int budget, DiagStats* diag = nullptr, int startIdx = 0) {
    // Hopper (DeMeo & Berger 2020): exact Gonzalez with both triangle-inequality
    // pruning rules over Voronoi cells (same centers as farthestFirstR).
    Result res;
    int n = (int)pts.size();
    if (n == 0) return res;
    startIdx = max(0, min(n - 1, startIdx));
    const double slack = 1.0 - 1e-12;
    vector<double> mind(n);
    vector<vector<int>> cell(1);
    priority_queue<pair<double, int>> heap;
    res.centers.push_back(startIdx);
    cell[0].reserve(n);
    for (int i = 0; i < n; ++i) {
        ++res.dists;
        if (diag) ++diag->pointDists;
        mind[i] = dist2(pts[i], pts[startIdx]);
        cell[0].push_back(i);
        heap.push({mind[i], -i});
        if (diag) ++diag->heapPushes;
    }
    vector<char> chosen(budget ? n : 0, false);
    if (budget) chosen[startIdx] = true;
    while (!budget || (int)res.centers.size() < budget) {
        while (!heap.empty() && (heap.top().first != mind[-heap.top().second] ||
                                 (budget && chosen[-heap.top().second]))) {
            heap.pop();
            if (diag) ++diag->heapPops;
        }
        double r = heap.top().first;
        if (!budget && r <= d * d) break;
        int c = -heap.top().second;
        vector<int> mine;
        for (size_t s = 0; s < cell.size(); ++s) {
            ++res.dists;
            if (diag) ++diag->centerChecks;
            double D = dist2(pts[res.centers[s]], pts[c]);
            if (D * slack > 4.0 * r) continue;          // rule 2: d(s, c) >= 2r -> cell(s) unchanged
            size_t keep = 0;
            for (int i : cell[s]) {
                if (diag) ++diag->entriesScanned;
                bool moved = false;
                if (4.0 * mind[i] >= D * slack) {       // rule 1: needs d(i, s) >= d(s, c) / 2
                    ++res.dists;
                    if (diag) ++diag->pointDists;
                    double e = dist2(pts[i], pts[c]);
                    if (e < mind[i]) {
                        mind[i] = e;
                        heap.push({e, -i});
                        mine.push_back(i);
                        moved = true;
                        if (diag) { ++diag->heapPushes; ++diag->cellMoves; }
                    }
                }
                if (!moved) cell[s][keep++] = i;
            }
            cell[s].resize(keep);
        }
        if (budget) chosen[c] = true;
        res.centers.push_back(c);
        cell.push_back(std::move(mine));
    }
    return res;
}

static Result treehopper(const vector<Point>& pts, double d, int parts, mt19937& rng, int budget) {
    // Treehopper (DeMeo & Berger 2020): median cuts along the leading principal
    // component until there are `parts` leaves, farthest-first inside each leaf,
    // always hopping in the leaf with the largest radius.
    Result res;
    int n = (int)pts.size();
    if (n == 0) return res;
    auto t0 = chrono::steady_clock::now();
    vector<int> idx(n);
    iota(idx.begin(), idx.end(), 0);
    vector<pair<int, int>> leaf = {{0, n}};
    while ((int)leaf.size() < parts) {
        auto it = max_element(leaf.begin(), leaf.end(),
                              [](auto& a, auto& b) { return a.second - a.first < b.second - b.first; });
        auto [b, e] = *it;
        if (e - b < 2) break;
        double mx = 0, my = 0, sxx = 0, sxy = 0, syy = 0;
        for (int i = b; i < e; ++i) { mx += pts[idx[i]].x; my += pts[idx[i]].y; }
        mx /= e - b; my /= e - b;
        for (int i = b; i < e; ++i) {
            double x = pts[idx[i]].x - mx, y = pts[idx[i]].y - my;
            sxx += x * x; sxy += x * y; syy += y * y;
        }
        double th = 0.5 * atan2(2.0 * sxy, sxx - syy), ux = cos(th), uy = sin(th);
        int m = b + (e - b) / 2;
        nth_element(idx.begin() + b, idx.begin() + m, idx.begin() + e,
                    [&](int i, int j) { return pts[i].x * ux + pts[i].y * uy < pts[j].x * ux + pts[j].y * uy; });
        *it = {b, m};
        leaf.push_back({m, e});
    }
    res.setupMs = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();

    vector<double> mind(n, numeric_limits<double>::infinity());
    priority_queue<tuple<double, int, int>> heap;
    vector<char> chosen(budget ? n : 0, false);
    auto hop = [&](int L, int c) {
        if (budget) chosen[c] = true;
        res.centers.push_back(c);
        mind[c] = 0.0;
        int far = budget ? -1 : c;
        for (int i = leaf[L].first; i < leaf[L].second; ++i) {
            int j = idx[i];
            ++res.dists;
            mind[j] = min(mind[j], dist2(pts[j], pts[c]));
            if ((!budget || !chosen[j]) && (far < 0 || mind[j] > mind[far])) far = j;
        }
        if (far >= 0) heap.push({mind[far], L, far});
    };
    for (int L = 0; L < (int)leaf.size(); ++L)
        hop(L, idx[uniformInt(leaf[L].first, leaf[L].second - 1, rng)]);
    while (!heap.empty() && (budget ? (int)res.centers.size() < budget : get<0>(heap.top()) > d * d)) {
        auto [r, L, far] = heap.top();
        heap.pop();
        hop(L, far);
    }
    return res;
}

Result farthestFirstHopperR(const vector<Point>& pts, double d, DiagStats* diag, int startIdx) {
    return hopper(pts, d, 0, diag, startIdx);
}

Result hopperK(const vector<Point>& pts, int k, int startIdx) {
    if (k < 1 || k > (int)pts.size())
        throw invalid_argument("Hopper budget must be between 1 and n");
    return hopper(pts, 0, k, nullptr, startIdx);
}

vector<int> localSearch2to1(const vector<Point>& pts, vector<int> centers, double d,
                            int* swapsOut, long long* distsOut) {
    validateGridRadius(d, "localSearch2to1");
    int n = (int)pts.size();
    int m = (int)centers.size();
    if (swapsOut) *swapsOut = 0;
    if (distsOut) *distsOut = 0;
    if (n == 0 || m <= 1) return centers;
    const double d2 = d * d;
    long long dists = 0;
    Grid grid(pts, d);

    vector<int> covCount(n, 0);
    vector<vector<int>> covList(n);
    vector<char> alive(m, 1);
    auto addCenter = [&](int slot, int ptIdx) {
        grid.near(pts[ptIdx], 1, [&](int i) {
            ++dists;
            if (dist2(pts[i], pts[ptIdx]) <= d2) {
                ++covCount[i];
                covList[i].push_back(slot);
            }
        });
    };
    auto removeCenter = [&](int slot, int ptIdx) {
        grid.near(pts[ptIdx], 1, [&](int i) {
            ++dists;
            if (dist2(pts[i], pts[ptIdx]) <= d2) {
                auto& v = covList[i];
                for (size_t t = 0; t < v.size(); ++t) {
                    if (v[t] == slot) { v[t] = v.back(); v.pop_back(); --covCount[i]; break; }
                }
            }
        });
    };
    for (int s = 0; s < m; ++s) addCenter(s, centers[s]);

    vector<int> need;
    vector<char> inNeed(n, 0);
    int swaps = 0;
    bool improved = true;
    while (improved) {
        improved = false;
        vector<Point> cPts;
        vector<int> cSlots;
        for (int s = 0; s < (int)centers.size(); ++s)
            if (alive[s]) { cPts.push_back(pts[centers[s]]); cSlots.push_back(s); }
        Grid cgrid(cPts, 2.0 * d);
        for (size_t idxA = 0; idxA < cSlots.size(); ++idxA) {
            int sa = cSlots[idxA];
            if (!alive[sa]) continue;
            bool swappedA = false;
            cgrid.near(cPts[idxA], 1, [&](int idxB) {
                if (swappedA || idxB <= (int)idxA) return;
                int sb = cSlots[idxB];
                if (!alive[sb]) return;
                ++dists;
                if (dist2(pts[centers[sa]], pts[centers[sb]]) > 4.0 * d2) return;
                need.clear();
                auto collectFrom = [&](int s) {
                    grid.near(pts[centers[s]], 1, [&](int i) {
                        if (inNeed[i] || covCount[i] > 2) return;
                        ++dists;
                        if (dist2(pts[i], pts[centers[s]]) > d2) return;
                        bool onlyAB = true;
                        for (int cs : covList[i]) if (cs != sa && cs != sb) { onlyAB = false; break; }
                        if (onlyAB) { inNeed[i] = 1; need.push_back(i); }
                    });
                };
                collectFrom(sa);
                collectFrom(sb);
                for (int i : need) inNeed[i] = 0;
                if (need.empty()) {
                    removeCenter(sb, centers[sb]);
                    alive[sb] = 0;
                    ++swaps;
                    improved = true;
                    swappedA = true;
                    return;
                }
                double x0 = pts[need[0]].x, x1 = x0, y0 = pts[need[0]].y, y1 = y0;
                for (int i : need) {
                    x0 = min(x0, pts[i].x); x1 = max(x1, pts[i].x);
                    y0 = min(y0, pts[i].y); y1 = max(y1, pts[i].y);
                }
                if ((x1 - x0) > 2.0 * d + 1e-12 || (y1 - y0) > 2.0 * d + 1e-12) return;
                int anchor = need[0];
                int rep = -1;
                grid.near(pts[anchor], 1, [&](int u) {
                    if (rep >= 0) return;
                    ++dists;
                    if (dist2(pts[u], pts[anchor]) > d2) return;
                    for (int i : need) {
                        ++dists;
                        if (dist2(pts[u], pts[i]) > d2) return;
                    }
                    rep = u;
                });
                if (rep >= 0) {
                    removeCenter(sa, centers[sa]);
                    removeCenter(sb, centers[sb]);
                    alive[sa] = 0;
                    alive[sb] = 0;
                    int newSlot = (int)centers.size();
                    centers.push_back(rep);
                    alive.push_back(1);
                    addCenter(newSlot, rep);
                    ++swaps;
                    improved = true;
                    swappedA = true;
                }
            });
        }
    }
    vector<int> out;
    for (size_t s = 0; s < centers.size(); ++s) if (alive[s]) out.push_back(centers[s]);
    if (swapsOut) *swapsOut = swaps;
    if (distsOut) *distsOut = dists;
    return out;
}

Result treehopperR(const vector<Point>& pts, double d, int parts, mt19937& rng) {
    return treehopper(pts, d, parts, rng, 0);
}

Result treehopperK(const vector<Point>& pts, int k, int parts, mt19937& rng) {
    if (k < 1 || k > (int)pts.size())
        throw invalid_argument("Treehopper budget must be between 1 and n");
    return treehopper(pts, 0, min(k, parts), rng, k);
}

void topUpIncremental(const vector<Point>& points, vector<int>& centers, int k) {
    const int n = (int)points.size();
    k = min(k, n);
    if ((int)centers.size() >= k) return;
    vector<double> nearest(n, INFINITY);
    vector<char> selected(n, false);
    for (int c : centers) {
        selected[c] = true;
        for (int i = 0; i < n; ++i)
            nearest[i] = min(nearest[i], dist2(points[i], points[c]));
    }

    int farthest = -1;
    for (int i = 0; i < n; ++i)
        if (!selected[i] && (farthest < 0 || nearest[i] > nearest[farthest])) farthest = i;
    while ((int)centers.size() < k) {
        const int center = farthest;
        centers.push_back(center);
        if ((int)centers.size() == k) break;

        // Scan in input order so an equal distance keeps the same representative.
        selected[center] = true;
        farthest = -1;
        for (int i = 0; i < n; ++i) {
            nearest[i] = min(nearest[i], dist2(points[i], points[center]));
            if (!selected[i] && (farthest < 0 || nearest[i] > nearest[farthest])) farthest = i;
        }
    }
}

vector<int> farthestFirstK(const vector<Point>& pts, int k, double* radius) {
    vector<int> centers;
    int n = (int)pts.size();
    vector<double> mind(n, numeric_limits<double>::infinity());
    vector<char> used(n, 0);
    int c = 0, far = 0;
    for (int t = 0; t < k && t < n; ++t) {
        centers.push_back(c);
        used[c] = 1;
        far = -1;
        for (int i = 0; i < n; ++i) {
            mind[i] = min(mind[i], dist2(pts[i], pts[c]));
            if (!used[i] && (far < 0 || mind[i] > mind[far])) far = i;
        }
        if (far < 0) break;
        c = far;
    }
    double worst = 0.0;
    for (double v : mind) worst = max(worst, v);
    *radius = sqrt(worst);
    return centers;
}

double coverRadius(const vector<Point>& pts, const vector<int>& centers) {
    double worst = 0;
    for (const Point& p : pts) {
        double best = numeric_limits<double>::infinity();
        for (int c : centers) best = min(best, dist2(p, pts[c]));
        worst = max(worst, best);
    }
    return sqrt(worst);
}

bool verifyCover(const vector<Point>& pts, const vector<int>& centers, double d, bool checkSeparated) {
    if (pts.empty()) return centers.empty();
    if (centers.empty()) return false;
    vector<Point> cpts;
    cpts.reserve(centers.size());
    for (int c : centers) cpts.push_back(pts[c]);
    Grid cgrid(cpts, max(d, 1e-12));
    double covLim = (d + 1e-11) * (d + 1e-11);
    double sepLim = max(0.0, d - 1e-11) * max(0.0, d - 1e-11);
    for (const Point& p : pts) {
        bool ok = false;
        cgrid.near(p, 1, [&](int ci) { if (!ok && dist2(p, cpts[ci]) <= covLim) ok = true; });
        if (!ok) return false;
    }
    if (checkSeparated) {
        for (size_t i = 0; i < cpts.size(); ++i) {
            bool bad = false;
            cgrid.near(cpts[i], 1, [&](int j) {
                if ((size_t)j > i && dist2(cpts[i], cpts[j]) <= sepLim) bad = true;
            });
            if (bad) return false;
        }
    }
    return true;
}

// ----------------------------------------------------------------- legacy count interface

int randomGreedy(const vector<Point>& points, double d, mt19937& rng) { return randomGreedyR(points, d, rng).centers.size(); }
int maxCoverage(const vector<Point>& points, double d, mt19937&) { return gridMaxCoverageR(points, d).centers.size(); }
int sampledMaxCoverage(const vector<Point>& points, double d, int s, mt19937& rng) { return sampledMaxCoverageR(points, d, s, rng).centers.size(); }

int farthestFirst(const vector<Point>& points, double d, mt19937& rng) {
    int n = (int)points.size();
    if (n == 0) return 0;
    if (d < 0) throw invalid_argument("d must be nonnegative");
    double d2 = d * d;
    int center = uniformInt(0, n - 1, rng);
    int clusters = 1;
    vector<double> nearest(n);
    for (int i = 0; i < n; ++i) nearest[i] = dist2(points[i], points[center]);
    while (true) {
        int farthest = max_element(nearest.begin(), nearest.end()) - nearest.begin();
        if (nearest[farthest] <= d2) break;
        center = farthest;
        ++clusters;
        for (int i = 0; i < n; ++i) nearest[i] = min(nearest[i], dist2(points[i], points[center]));
    }
    return clusters;
}

int CLUSTERFUCKS_L(const vector<Point>& points, double d, double delta) {
    return shiftSweepR(points, d, delta, false, false).centers.size();
}

int CLUSTERFUCKS_M(const vector<Point>& points, double d, double delta, double offsetRatio) {
    return shiftSweepR(points, d, delta, true, false, offsetRatio).centers.size();
}

Result clusterfucksAMR(const vector<Point>& points, double d, AMVariant variant, double c, SweepTrial trial) {
    const bool geometric = variant == AMVariant::Geometric;
    return clusterfucksAMOffsetR(points, d, geometric ? 1.0 : 2.0 / 3.0, geometric, c, trial);
}

Result clusterfucksAMOffsetR(const vector<Point>& points, double d, double offset,
                            bool backwardFallback, double c, SweepTrial trial) {
    if (d <= 0 || c <= 0) throw invalid_argument("d and c must be positive");
    int n = (int)points.size();
    if (n == 0) return {};
    double delta = c * d * sqrt(log(n) / n);
    return shiftSweepR(points, d, delta, true, false, offset, trial, backwardFallback);
}

int CLUSTERFUCKS_W(const vector<Point>& points, double d, int K, double lambda, int directions, WGrid backend) {
    if (directions != 1 && directions != 2 && directions != 4)
        throw invalid_argument("directions must be 1, 2, or 4");
    prepareCLUSTERFUCKS_W(K);
    if (points.empty()) return 0;
    int best = (int)clusterfucksWR(points, d, K, lambda, backend).centers.size();
    if (directions == 1) return best;
    for (int r = 1; r < 4; ++r) {
        if (directions == 2 && r != 2) continue;
        vector<Point> rotated = points;
        for (auto& p : rotated) {
            if (r == 1) p = {-p.y, p.x};
            if (r == 2) p = {-p.x, -p.y};
            if (r == 3) p = {p.y, -p.x};
        }
        best = min(best, (int)clusterfucksWR(rotated, d, K, lambda, backend).centers.size());
    }
    return best;
}
