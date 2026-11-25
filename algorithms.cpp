#include "algorithms.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <map>
#include <tuple>
#include <utility>
#include <stdexcept>
using namespace std;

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


int farthestFirst(const vector<Point>& points, double d, mt19937& rng) {
    int n = (int)points.size();
    if (n == 0) return 0;
    if (d < 0) throw invalid_argument("d must be nonnegative");

    double d2 = d * d;

    // Choose an arbitrary first center.
    uniform_int_distribution<int> pick(0, n - 1);
    int center = pick(rng);
    int clusters = 1;

    // Distance from each point to its nearest chosen center.
    vector<double> nearest(n);
    for (int i = 0; i < n; ++i)
        nearest[i] = dist2(points[i], points[center]);

    while (true) {
        // Find the point farthest from its nearest center.
        int farthest = max_element(nearest.begin(), nearest.end())
                       - nearest.begin();

        // Stop once every point is covered.
        if (nearest[farthest] <= d2)
            break;

        // Add the farthest point as a new center.
        center = farthest;
        ++clusters;

        // Update distances to the nearest center.
        for (int i = 0; i < n; ++i)
            nearest[i] = min(nearest[i], dist2(points[i], points[center]));
    }

    return clusters;
}


// CLUSTERing via Fixed-offset Uncovered Candidate K-center Selection (Leftmost)

int CLUSTERFUCKS_L(const vector<Point>& points, double d, double delta) {
    int n = points.size();
    if (n == 0) return 0;

    // Sort indices lexicographically by (x, y).
    vector<int> order(n);
    iota(order.begin(), order.end(), 0);

    sort(order.begin(), order.end(), [&](int a, int b) {
        if (points[a].x != points[b].x)
            return points[a].x < points[b].x;
        return points[a].y < points[b].y;
    });

    vector<bool> covered(n, false);
    int remaining = n;
    int clusters = 0;
    int leftmost = 0;

    double d2 = d * d;
    double delta2 = delta * delta;

    while (remaining > 0) {
        // Find the leftmost uncovered point.
        while (leftmost < n && covered[order[leftmost]])
            leftmost++;

        int p = order[leftmost];
        Point q = {points[p].x + d, points[p].y};

        // Binary-search to the left boundary of the delta circle.
        auto it = lower_bound(
            order.begin(), order.end(),
            q.x - delta,
            [&](int i, double x) {
                return points[i].x < x;
            }
        );

        int center = p;  // Fallback if no candidate exists.

        // Find the leftmost uncovered point inside the delta circle.
        for (auto jt = it; jt != order.end(); ++jt) {
            int i = *jt;

            if (points[i].x > q.x + delta)
                break;

            if (!covered[i] && dist2(points[i], q) <= delta2) {
                center = i;
                break;
            }
        }

        // Cover all points within distance d of the chosen center.
        for (int i = 0; i < n; i++) {
            if (!covered[i] && dist2(points[i], points[center]) <= d2) {
                covered[i] = true;
                remaining--;
            }
        }

        clusters++;
    }

    return clusters;
}


// CLUSTERing via Fixed-offset Uncovered Candidate K-center Selection (Max coverage)

int CLUSTERFUCKS_M(const vector<Point>& points, double d, double delta, double offsetRatio) {
    if (delta < 0)
        throw invalid_argument("delta must be nonnegative");

    int n = (int)points.size();
    vector<bool> uncovered(n, true);
    int remaining = n, clusters = 0;

    double d2 = d * d;
    double delta2 = delta * delta;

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
        Point q = {points[p].x + offsetRatio * d, points[p].y};

        // Find the first point in the candidate x-range.
        auto start = lower_bound(
            order.begin() + first, order.end(), q.x - delta,
            [&](int i, double x) {
                return points[i].x < x;
            }
        );

        // Find maximum-coverage candidate within delta of q.
        int center = p;
        int bestCoverage = -1;

        for (auto it = start; it != order.end(); ++it) {
            int i = *it;

            if (points[i].x > q.x + delta)
                break;

            if (!uncovered[i] || dist2(points[i], q) > delta2)
                continue;

            int coverage = 0;

            for (int j = 0; j < n; ++j) {
                if (uncovered[j] &&
                    dist2(points[i], points[j]) <= d2)
                    ++coverage;
            }

            if (coverage > bestCoverage) {
                bestCoverage = coverage;
                center = i;
            }
        }

        // Remove all points covered by center.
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


int CLUSTERFUCKS_AM(const vector<Point>& points, double d, double c, double offsetRatio) {
    if (d <= 0 || c <= 0)
        throw invalid_argument("d and c must be positive");

    int n = (int)points.size();
    if (n == 0) return 0;

    double d2 = d * d;
    double delta = c * d * sqrt(log(n) / n);
    double delta2 = delta * delta;

    vector<bool> uncovered(n, true);
    int remaining = n, clusters = 0;

    // Sort indices lexicographically.
    vector<int> order(n);
    iota(order.begin(), order.end(), 0);

    sort(order.begin(), order.end(), [&](int i, int j) {
        if (points[i].x != points[j].x)
            return points[i].x < points[j].x;
        return points[i].y < points[j].y;
    });

    int first = 0;

    while (remaining > 0) {
        // Find leftmost uncovered point p.
        while (first < n && !uncovered[order[first]])
            ++first;

        int p = order[first];

        // Shift q toward the expected cluster center.
        Point q = {points[p].x + offsetRatio * d, points[p].y};

        int center = p;  // Fallback if no candidate exists.
        int bestCoverage = -1;

        // Binary-search to the left boundary of B(q, delta).
        auto start = lower_bound(
            order.begin(), order.end(),
            q.x - delta,
            [&](int i, double x) {
                return points[i].x < x;
            }
        );

        // Evaluate uncovered candidates inside B(q, delta).
        for (auto it = start; it != order.end(); ++it) {
            int i = *it;

            if (points[i].x > q.x + delta)
                break;

            if (!uncovered[i] || dist2(points[i], q) > delta2)
                continue;

            // Count uncovered points covered by candidate i.
            int coverage = 0;

            for (int j = 0; j < n; ++j) {
                if (uncovered[j] &&
                    dist2(points[i], points[j]) <= d2) {
                    ++coverage;
                }
            }

            if (coverage > bestCoverage) {
                bestCoverage = coverage;
                center = i;
            }
        }

        // Cover all points within distance d of the chosen center.
        const Point& chosen = points[center];

        auto coverStart = lower_bound(
            order.begin(), order.end(),
            chosen.x - d,
            [&](int i, double x) {
                return points[i].x < x;
            }
        );

        for (auto it = coverStart; it != order.end(); ++it) {
            int i = *it;

            if (points[i].x > chosen.x + d)
                break;

            if (uncovered[i] && dist2(points[i], chosen) <= d2) {
                uncovered[i] = false;
                --remaining;
            }
        }

        ++clusters;
    }

    return clusters;
}

// CLUSTERFUCKS-W: weighted coverage with farthest-first representative targets.
// Generate and cache the fixed target offsets once per K.
static const vector<Point>& clusterfucksWTargets(int K) {
    static map<int, vector<Point>> cache;
    auto it = cache.find(K);
    if (it != cache.end()) return it->second;

    // Normalized right half-disk, sampled on a lattice of spacing 1/40.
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

    // Gonzalez on the fixed lattice, not on the input points.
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

// Call before starting the timer to exclude input-independent preprocessing.
void prepareCLUSTERFUCKS_W(int K) {
    (void)clusterfucksWTargets(K);
}

static vector<int> clusterfucksWCenters(const vector<Point>& points, double d,
                                      const vector<Point>& targets, double lambda) {
    int n = (int)points.size();
    if (n == 0) return {};
    double d2 = d * d;

    // Grid cells have side length d. A balanced tree gives deterministic
    // O(log n) cell lookup and avoids packed-key collisions.
    using Cell = pair<long long, long long>;
    auto cell = [d](const Point& p) -> Cell {
        return {(long long)floor(p.x / d), (long long)floor(p.y / d)};
    };
    map<Cell, vector<int>> grid;
    for (int i = 0; i < n; ++i)
        grid[cell(points[i])].push_back(i);

    auto less = [&](int i, int j) {
        return tie(points[i].x, points[i].y, i) <
               tie(points[j].x, points[j].y, j);
    };
    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), less);

    vector<char> covered(n, false), seen(n, false);
    vector<int> centers;
    int remaining = n, first = 0;

    while (remaining > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        int center = p;
        vector<int> nearby, candidates;
        vector<double> weights;
        vector<int> reps(targets.size(), p);
        vector<double> bestDist(targets.size(), 1e300);

        // Any point covered by a feasible center is within 2d of p.
        // Gather this neighborhood once, scanning just 25 grid cells.
        auto [a, b] = cell(points[p]);
        for (long long x = a - 2; x <= a + 2; ++x) {
            for (long long y = b - 2; y <= b + 2; ++y) {
                auto it = grid.find({x, y});
                if (it == grid.end()) continue;
                for (int i : it->second) {
                    if (covered[i]) continue;
                    double dx = (points[i].x - points[p].x) / d;
                    double dy = (points[i].y - points[p].y) / d;
                    if (dx * dx + dy * dy > 4.0 + 1e-12) continue;
                    nearby.push_back(i);
                    weights.push_back(1 + lambda * max(0.0, 1 - dx));

                    // Every representative must cover p.
                    if (dist2(points[i], points[p]) > d2) continue;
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
                }
            }
        }

        // Deduplicate representatives without changing their order.
        for (int i : reps) {
            if (!seen[i]) {
                seen[i] = true;
                candidates.push_back(i);
            }
        }
        for (int i : candidates) seen[i] = false;

        // Choose the representative maximizing weighted coverage.
        double bestScore = -1;
        for (int i : candidates) {
            double score = 0;
            for (size_t j = 0; j < nearby.size(); ++j)
                if (dist2(points[i], points[nearby[j]]) <= d2)
                    score += weights[j];
            if (score > bestScore + 1e-12 ||
                (abs(score - bestScore) <= 1e-12 && less(i, center))) {
                bestScore = score;
                center = i;
            }
        }

        centers.push_back(center);
        for (int j : nearby) {
            if (dist2(points[center], points[j]) <= d2) {
                covered[j] = true;
                --remaining;
            }
        }
    }
    return centers;
}

int CLUSTERFUCKS_W(const vector<Point>& points, double d, int K,
                   double lambda, int directions) {
    if (!isfinite(d) || d <= 0 || !isfinite(lambda) || lambda < 0)
        throw invalid_argument("d must be positive and lambda nonnegative and finite");
    if (directions != 1 && directions != 2 && directions != 4)
        throw invalid_argument("directions must be 1, 2, or 4");
    const auto& targets = clusterfucksWTargets(K);
    if (points.empty()) return 0;

    int best = (int)clusterfucksWCenters(points, d, targets, lambda).size();
    if (directions == 1) return best;

    // Try opposite directions, or all four axis-aligned directions.
    for (int r = 1; r < 4; ++r) {
        if (directions == 2 && r != 2) continue;
        vector<Point> rotated = points;
        for (auto& p : rotated) {
            if (r == 1) p = {-p.y, p.x};
            if (r == 2) p = {-p.x, -p.y};
            if (r == 3) p = {p.y, -p.x};
        }
        best = min(best, (int)clusterfucksWCenters(rotated, d, targets, lambda).size());
    }
    return best;
}
