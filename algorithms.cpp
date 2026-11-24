#include "algorithms.h"
#include "grid.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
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
    for (size_t i = 0; i < pts.size(); ++i) order[i] = i;
    sort(order.begin(), order.end(), [&](int i, int j) {
        if (pts[i].x != pts[j].x) return pts[i].x < pts[j].x;
        if (pts[i].y != pts[j].y) return pts[i].y < pts[j].y;
        return i < j;
    });
    return order;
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

Result shiftSweepR(const vector<Point>& pts, double d, double delta, bool maxCov, bool mustCoverP) {
    Result res;
    int n = pts.size(), left = n;
    vector<int> order = byX(pts);
    vector<char> covered(n, 0);
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first], center = p, best = -1;
        Point q = {pts[p].x + d, pts[p].y};
        auto it = lower_bound(order.begin() + first, order.end(), q.x - delta,
                              [&](int i, double x) { return pts[i].x < x; });
        for (; it != order.end() && pts[*it].x <= q.x + delta; ++it) {
            int i = *it;
            if (covered[i]) continue;
            ++res.dists;
            if (dist2(pts[i], q) > delta * delta) continue;
            if (mustCoverP && dist2(pts[i], pts[p]) > d * d) continue;
            if (!maxCov) { center = i; break; }
            int count = 0;
            inStrip(pts, order, covered, i, d, res.dists, [&](int) { ++count; });
            if (count > best) { best = count; center = i; }
        }
        res.centers.push_back(center);
        inStrip(pts, order, covered, center, d, res.dists, [&](int j) { covered[j] = 1; --left; });
    }
    return res;
}

Result sweepCentroidR(const vector<Point>& pts, double d, double gather) {
    Result res;
    int n = pts.size(), left = n;
    vector<int> order = byX(pts);
    vector<char> covered(n, 0);
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        // Uncovered points all have x >= p.x, so scanning forward suffices.
        double sx = 0, sy = 0;
        int m = 0;
        for (size_t k = first; k < order.size() && pts[order[k]].x <= pts[p].x + gather * d; ++k) {
            int i = order[k];
            if (covered[i]) continue;
            ++res.dists;
            if (dist2(pts[i], pts[p]) <= gather * gather * d * d) { sx += pts[i].x; sy += pts[i].y; ++m; }
        }
        Point mu = {sx / m, sy / m};
        int center = p;
        double bestD = dist2(pts[p], mu);
        for (size_t k = first; k < order.size() && pts[order[k]].x <= pts[p].x + d; ++k) {
            int i = order[k];
            if (covered[i]) continue;
            ++res.dists;
            if (dist2(pts[i], pts[p]) > d * d) continue;
            double e = dist2(pts[i], mu);
            if (e < bestD) { bestD = e; center = i; }
        }
        res.centers.push_back(center);
        inStrip(pts, order, covered, center, d, res.dists, [&](int j) { covered[j] = 1; --left; });
    }
    return res;
}

Result sweepCentroidGridR(const vector<Point>& pts, double d, double gather) {
    Result res;
    int n = pts.size(), left = n, rings = (int)ceil(gather);
    vector<int> order = byX(pts);
    vector<char> covered(n, 0);
    Grid grid(pts, d);
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        double sx = 0, sy = 0;
        int m = 0;
        grid.near(pts[p], rings, [&](int i) {
            if (covered[i]) return;
            ++res.dists;
            if (dist2(pts[i], pts[p]) <= gather * gather * d * d) { sx += pts[i].x; sy += pts[i].y; ++m; }
        });
        Point mu = {sx / m, sy / m};
        int center = p;
        double bestD = dist2(pts[p], mu);
        grid.near(pts[p], 1, [&](int i) {
            if (covered[i]) return;
            ++res.dists;
            if (dist2(pts[i], pts[p]) > d * d) return;
            double e = dist2(pts[i], mu);
            if (e < bestD || (e == bestD && i < center)) { bestD = e; center = i; }
        });
        res.centers.push_back(center);
        grid.near(pts[center], 1, [&](int j) {
            if (covered[j]) return;
            ++res.dists;
            if (dist2(pts[center], pts[j]) <= d * d) { covered[j] = 1; --left; }
        });
    }
    return res;
}

Result farthestFirstGridR(const vector<Point>& pts, double d) {
    // A new center c can only lower mind[i] for points closer to c than the
    // current covering radius r, so only cells within r of c are visited.
    // A lazy max-heap on (mind, -index) gives the farthest point.
    Result res;
    int n = pts.size();
    if (n == 0) return res;
    Grid grid(pts, d);
    vector<double> mind(n, numeric_limits<double>::infinity());
    priority_queue<pair<double, int>> heap;
    int c = 0;
    double r = numeric_limits<double>::infinity();
    while (true) {
        res.centers.push_back(c);
        auto update = [&](int i) {
            ++res.dists;
            double e = dist2(pts[i], pts[c]);
            if (e < mind[i]) { mind[i] = e; heap.push({e, -i}); }
        };
        if (std::isinf(r)) for (int i = 0; i < n; ++i) update(i);
        else grid.near(pts[c], (int)ceil(sqrt(r) / d), update);
        while (heap.top().first != mind[-heap.top().second]) heap.pop();   // drop stale entries
        r = heap.top().first;
        if (r <= d * d) break;
        c = -heap.top().second;
    }
    return res;
}

vector<int> farthestFirstK(const vector<Point>& pts, int k, double* radius) {
    vector<int> centers;
    vector<double> mind(pts.size(), numeric_limits<double>::infinity());
    int c = 0, far = 0;
    for (int t = 0; t < k && t < (int)pts.size(); ++t) {
        centers.push_back(c);
        far = 0;
        for (size_t i = 0; i < pts.size(); ++i) {
            mind[i] = min(mind[i], dist2(pts[i], pts[c]));
            if (mind[i] > mind[far]) far = i;
        }
        c = far;
    }
    *radius = sqrt(mind[far]);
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

// ----------------------------------------------------------------- old interface

int randomGreedy(const vector<Point>& points, double d, mt19937& rng) { return randomGreedyR(points, d, rng).centers.size(); }
int maxCoverage(const vector<Point>& points, double d, mt19937&) { return gridMaxCoverageR(points, d).centers.size(); }
int sampledMaxCoverage(const vector<Point>& points, double d, int s, mt19937& rng) { return sampledMaxCoverageR(points, d, s, rng).centers.size(); }
int CLUSTERFUCKS_L(const vector<Point>& points, double d, double delta) { return shiftSweepR(points, d, delta, false, false).centers.size(); }
int CLUSTERFUCKS_M(const vector<Point>& points, double d, double delta) { return shiftSweepR(points, d, delta, true, false).centers.size(); }
