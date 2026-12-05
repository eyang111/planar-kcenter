// High-dimensional k-center & geometric sketching benchmark (D = 2..50).
// Compares Hopper (exact metric triangle-inequality Gonzalez), Treehopper
// (PC-tree + per-leaf Gonzalez), random, and PC1-strip generalizations of
// centroid and CLUSTERFUCKS-L on real single-cell PCA embeddings (PBMC 3k 50D,
// PBMC 68k 10D) and synthetic D-dimensional distributions.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <nlohmann/json.hpp>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "algorithms.h"

using namespace std;
using Clock = chrono::steady_clock;
static double ms(Clock::time_point t) { return chrono::duration<double, milli>(Clock::now() - t).count(); }

static double hdUniform01(mt19937& rng) { return rng() / 4294967296.0; }
static int hdUniformInt(int lo, int hi, mt19937& rng) {
    return lo + (int)(rng() % (uint32_t)(hi - lo + 1));
}
static double hdNormal01(mt19937& rng) {
    double u = max(hdUniform01(rng), 1e-12), v = hdUniform01(rng);
    return sqrt(-2.0 * log(u)) * cos(6.28318530717958647692 * v);
}
static uint32_t seedFor(const string& key) {
    uint32_t h = 2166136261u;
    for (unsigned char c : key) h = (h ^ c) * 16777619u;
    return h;
}

struct Cloud {
    int n = 0, D = 0;
    vector<double> x;  // row-major n * D
    const double* row(int i) const { return &x[(size_t)i * D]; }
    double* row(int i) { return &x[(size_t)i * D]; }
};

static inline double dist2(const double* a, const double* b, int D) {
    double s = 0.0;
    for (int j = 0; j < D; ++j) {
        double t = a[j] - b[j];
        s += t * t;
    }
    return s;
}

// Normalize by maximum coordinate spread (matches 2D suite normalization).
static void normalizeCloud(Cloud& c) {
    if (c.n == 0) return;
    vector<double> mn(c.D, 1e300), mx(c.D, -1e300);
    for (int i = 0; i < c.n; ++i) {
        const double* r = c.row(i);
        for (int j = 0; j < c.D; ++j) {
            mn[j] = min(mn[j], r[j]);
            mx[j] = max(mx[j], r[j]);
        }
    }
    double span = 0.0;
    for (int j = 0; j < c.D; ++j) span = max(span, mx[j] - mn[j]);
    if (span <= 0.0) return;
    for (int i = 0; i < c.n; ++i) {
        double* r = c.row(i);
        for (int j = 0; j < c.D; ++j) r[j] = (r[j] - mn[j]) / span;
    }
}

static Cloud sliceDims(const Cloud& full, int D) {
    Cloud out;
    out.n = full.n;
    out.D = D;
    out.x.resize((size_t)full.n * D);
    for (int i = 0; i < full.n; ++i) {
        const double* src = full.row(i);
        double* dst = out.row(i);
        for (int j = 0; j < D; ++j) dst[j] = src[j];
    }
    normalizeCloud(out);
    return out;
}

struct HDResult {
    vector<int> centers;
    long long dists = 0;
    double setupMs = 0.0;
};

// ----------------------------------------------------------------- PCA helpers

struct PCBasis {
    int K = 0;                     // min(4, D)
    vector<vector<double>> vecs;   // K unit vectors of length D
    vector<double> proj;           // row-major n * K
    const double* z(int i) const { return &proj[(size_t)i * K]; }
};

// Compute top K = min(4, D) principal components via deflated power iteration in O(n * D * K).
static PCBasis computePCBasis(const Cloud& c, int maxK = 4) {
    PCBasis b;
    int K = min(maxK, c.D);
    b.K = K;
    b.vecs.assign(K, vector<double>(c.D, 0.0));
    b.proj.assign((size_t)c.n * K, 0.0);
    if (c.n == 0 || K == 0) return b;

    vector<double> mean(c.D, 0.0);
    for (int i = 0; i < c.n; ++i) {
        const double* r = c.row(i);
        for (int j = 0; j < c.D; ++j) mean[j] += r[j];
    }
    for (int j = 0; j < c.D; ++j) mean[j] /= c.n;

    vector<double> tmp(c.D), dots(c.n);
    for (int m = 0; m < K; ++m) {
        vector<double> v(c.D, 0.0);
        for (int j = 0; j < c.D; ++j) v[j] = cos(0.7 * (j + 1) + 1.3 * (m + 1));
        auto orthoNorm = [&](vector<double>& u) {
            for (int prev = 0; prev < m; ++prev) {
                double p = 0.0;
                for (int j = 0; j < c.D; ++j) p += u[j] * b.vecs[prev][j];
                for (int j = 0; j < c.D; ++j) u[j] -= p * b.vecs[prev][j];
            }
            double nrm = 0.0;
            for (double val : u) nrm += val * val;
            nrm = sqrt(nrm);
            if (nrm > 1e-15) for (double& val : u) val /= nrm;
            else u[m % c.D] = 1.0;
        };
        orthoNorm(v);

        for (int it = 0; it < 16; ++it) {
            fill(tmp.begin(), tmp.end(), 0.0);
            for (int i = 0; i < c.n; ++i) {
                const double* r = c.row(i);
                double dot = 0.0;
                for (int j = 0; j < c.D; ++j) dot += (r[j] - mean[j]) * v[j];
                dots[i] = dot;
                for (int j = 0; j < c.D; ++j) tmp[j] += dot * (r[j] - mean[j]);
            }
            v = tmp;
            orthoNorm(v);
        }
        // Fix deterministic sign (largest-magnitude entry positive).
        int peak = 0;
        for (int j = 1; j < c.D; ++j) if (fabs(v[j]) > fabs(v[peak])) peak = j;
        if (v[peak] < 0) for (double& val : v) val = -val;
        b.vecs[m] = v;

        for (int i = 0; i < c.n; ++i) {
            const double* r = c.row(i);
            double dot = 0.0;
            for (int j = 0; j < c.D; ++j) dot += (r[j] - mean[j]) * v[j];
            b.proj[(size_t)i * K + m] = dot;
        }
    }
    return b;
}

// ----------------------------------------------------------------- Algorithms

// Exact Hopper (DeMeo & Berger 2020) in R^D with both triangle-inequality rules.
static HDResult hopperHD(const Cloud& c, double d, int budget) {
    HDResult res;
    if (c.n == 0) return res;
    const double slack = 1.0 - 1e-12;
    vector<double> mind(c.n);
    vector<vector<int>> cell(1);
    priority_queue<pair<double, int>> heap;
    res.centers.push_back(0);
    for (int i = 0; i < c.n; ++i) {
        ++res.dists;
        mind[i] = dist2(c.row(i), c.row(0), c.D);
        cell[0].push_back(i);
        heap.push({mind[i], -i});
    }
    vector<char> chosen(budget ? c.n : 0, 0);
    if (budget) chosen[0] = 1;
    while (!budget || (int)res.centers.size() < budget) {
        while (!heap.empty() && (heap.top().first != mind[-heap.top().second] ||
                                 (budget && chosen[-heap.top().second])))
            heap.pop();
        double r = heap.top().first;
        if (!budget && r <= d * d) break;
        int ctr = -heap.top().second;
        vector<int> mine;
        for (size_t s = 0; s < cell.size(); ++s) {
            ++res.dists;
            double D2 = dist2(c.row(res.centers[s]), c.row(ctr), c.D);
            if (D2 * slack > 4.0 * r) continue;
            size_t keep = 0;
            for (int i : cell[s]) {
                bool moved = false;
                if (4.0 * mind[i] >= D2 * slack) {
                    ++res.dists;
                    double e = dist2(c.row(i), c.row(ctr), c.D);
                    if (e < mind[i]) {
                        mind[i] = e;
                        heap.push({e, -i});
                        mine.push_back(i);
                        moved = true;
                    }
                }
                if (!moved) cell[s][keep++] = i;
            }
            cell[s].resize(keep);
        }
        if (budget) chosen[ctr] = 1;
        res.centers.push_back(ctr);
        cell.push_back(std::move(mine));
    }
    return res;
}

// Exact Treehopper (DeMeo & Berger 2020) in R^D: median splits along leading PC.
static HDResult treehopperHD(const Cloud& c, double d, int parts, mt19937& rng, int budget) {
    HDResult res;
    if (c.n == 0) return res;
    auto t0 = Clock::now();
    parts = min(parts, budget ? min(budget, c.n) : c.n);
    vector<int> idx(c.n);
    iota(idx.begin(), idx.end(), 0);
    vector<pair<int, int>> leaf = {{0, c.n}};
    vector<double> mean(c.D), v(c.D), tmp(c.D), score(c.n);
    while ((int)leaf.size() < parts) {
        auto it = max_element(leaf.begin(), leaf.end(),
                              [](auto& a, auto& b) { return a.second - a.first < b.second - b.first; });
        auto [b, e] = *it;
        if (e - b < 2) break;
        fill(mean.begin(), mean.end(), 0.0);
        for (int k = b; k < e; ++k) {
            const double* r = c.row(idx[k]);
            for (int j = 0; j < c.D; ++j) mean[j] += r[j];
        }
        for (int j = 0; j < c.D; ++j) mean[j] /= (e - b);
        for (int j = 0; j < c.D; ++j) v[j] = cos(0.7 * (j + 1));
        for (int itP = 0; itP < 8; ++itP) {
            fill(tmp.begin(), tmp.end(), 0.0);
            for (int k = b; k < e; ++k) {
                const double* r = c.row(idx[k]);
                double dot = 0.0;
                for (int j = 0; j < c.D; ++j) dot += (r[j] - mean[j]) * v[j];
                for (int j = 0; j < c.D; ++j) tmp[j] += dot * (r[j] - mean[j]);
            }
            double nrm = 0.0;
            for (double val : tmp) nrm += val * val;
            if (nrm < 1e-24) break;
            nrm = sqrt(nrm);
            for (int j = 0; j < c.D; ++j) v[j] = tmp[j] / nrm;
        }
        for (int k = b; k < e; ++k) {
            const double* r = c.row(idx[k]);
            double dot = 0.0;
            for (int j = 0; j < c.D; ++j) dot += (r[j] - mean[j]) * v[j];
            score[idx[k]] = dot;
        }
        int mid = (b + e) / 2;
        nth_element(idx.begin() + b, idx.begin() + mid, idx.begin() + e,
                    [&](int a, int q) { return score[a] < score[q]; });
        *it = {b, mid};
        leaf.push_back({mid, e});
    }
    res.setupMs = ms(t0);

    vector<double> mind(c.n, 1e300);
    vector<char> chosen(budget ? c.n : 0, 0);
    priority_queue<tuple<double, int, int>> heap;
    auto hop = [&](int L, int ctr) {
        if (budget) chosen[ctr] = 1;
        res.centers.push_back(ctr);
        auto [b, e] = leaf[L];
        int far = -1;
        for (int k = b; k < e; ++k) {
            int j = idx[k];
            ++res.dists;
            mind[j] = min(mind[j], dist2(c.row(j), c.row(ctr), c.D));
            if ((!budget || !chosen[j]) && (far < 0 || mind[j] > mind[far])) far = j;
        }
        if (far >= 0) heap.push({mind[far], L, far});
    };
    for (int L = 0; L < (int)leaf.size(); ++L)
        hop(L, idx[hdUniformInt(leaf[L].first, leaf[L].second - 1, rng)]);
    while (!heap.empty() && (budget ? (int)res.centers.size() < budget : get<0>(heap.top()) > d * d)) {
        auto [r, L, far] = heap.top();
        heap.pop();
        hop(L, far);
    }
    return res;
}

static HDResult randomHD(const Cloud& c, double d, mt19937& rng) {
    HDResult res;
    vector<int> perm(c.n);
    iota(perm.begin(), perm.end(), 0);
    for (int i = c.n - 1; i > 0; --i) swap(perm[i], perm[hdUniformInt(0, i, rng)]);
    vector<char> covered(c.n, 0);
    double d2 = d * d;
    for (int p : perm) {
        if (covered[p]) continue;
        res.centers.push_back(p);
        for (int i = 0; i < c.n; ++i) {
            if (covered[i]) continue;
            ++res.dists;
            if (dist2(c.row(p), c.row(i), c.D) <= d2) covered[i] = 1;
        }
    }
    return res;
}

// Fast 1D-strip scan along axis `axis` (with sign `dir` in {+1, -1}) and exact
// K-PC lower-bound prefilter: ||P_K(x - y)||^2 <= ||x - y||^2 by orthogonality.
struct StripContext {
    PCBasis basis;
    vector<vector<int>> orders;  // sorted index order for (+pc0, -pc0, +pc1, -pc1)
    vector<vector<double>> keys; // sorted primary coordinate values
    bool ready = false;
    double projectionBound = 1.0;
    array<double, 4> axisNorms{};

    void init(const Cloud& c) {
        if (ready) return;
        basis = computePCBasis(c, 4);
        for (int axis = 0; axis < basis.K; ++axis) {
            double gramRow = 0.0;
            for (int other = 0; other < basis.K; ++other) {
                double dot = inner_product(basis.vecs[axis].begin(), basis.vecs[axis].end(),
                                           basis.vecs[other].begin(), 0.0);
                if (axis == other) axisNorms[axis] = sqrt(dot);
                gramRow += abs(dot);
            }
            // Protect the lower bound even when the PCA iteration falls back on rank-deficient data.
            projectionBound = max(projectionBound, gramRow);
        }
        int dirs = basis.K >= 2 ? 4 : 2;
        orders.resize(dirs);
        keys.resize(dirs);
        for (int dir = 0; dir < dirs; ++dir) {
            int ax = dir / 2;
            double sgn = (dir % 2 == 0) ? 1.0 : -1.0;
            orders[dir].resize(c.n);
            iota(orders[dir].begin(), orders[dir].end(), 0);
            sort(orders[dir].begin(), orders[dir].end(), [&](int a, int b) {
                double ka = sgn * basis.z(a)[ax], kb = sgn * basis.z(b)[ax];
                return ka < kb || (ka == kb && a < b);
            });
            keys[dir].resize(c.n);
            for (int k = 0; k < c.n; ++k) keys[dir][k] = sgn * basis.z(orders[dir][k])[ax];
        }
        ready = true;
    }
};

// High-D PC-sweep centroid: leftmost uncovered p along sweep direction `dir`,
// gather uncovered points in B_D(p, gather*d) using exact PC-strip + K-PC
// prefilter, pick uncovered point in B_D(p, d) closest to their D-D centroid.
static HDResult centroidPCHD(const Cloud& c, double d, double gather, int dir,
                             int budget, StripContext* shared) {
    HDResult res;
    if (c.n == 0) return res;
    auto t0 = Clock::now();
    StripContext local;
    StripContext& sc = shared ? *shared : local;
    if (!sc.ready) sc.init(c);
    res.setupMs = ms(t0);

    const int K = sc.basis.K;
    const auto& order = sc.orders[dir];
    const auto& key = sc.keys[dir];
    vector<char> covered(c.n, 0);
    vector<double> mu(c.D);
    vector<int> ball;
    const double d2 = d * d;
    const double g = gather * d, g2 = g * g;

    auto stripScan = [&](int refIdx, double rad, double rad2, auto&& fn) {
        const double* zr = sc.basis.z(refIdx);
        const double* xr = c.row(refIdx);
        const int ax = dir / 2;
        const double sgn = (dir % 2 == 0) ? 1.0 : -1.0;
        const double kRef = sgn * zr[ax];
        auto it = lower_bound(key.begin(), key.end(), kRef - rad);
        size_t pos = (size_t)(it - key.begin());
        const double hi = kRef + rad;
        for (; pos < (size_t)c.n && key[pos] <= hi; ++pos) {
            int i = order[pos];
            if (covered[i]) continue;
            // Exact orthogonal projection lower bound on top K PCs.
            const double* zi = sc.basis.z(i);
            double lb = 0.0;
            for (int m = 0; m < K; ++m) {
                double t = zi[m] - zr[m];
                lb += t * t;
            }
            if (lb > rad2 + 1e-12) continue;
            ++res.dists;
            double e = dist2(c.row(i), xr, c.D);
            if (e <= rad2) fn(i, e);
        }
    };

    int left = c.n;
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        fill(mu.begin(), mu.end(), 0.0);
        ball.clear();
        int m = 0;
        stripScan(p, g, g2, [&](int i, double e) {
            const double* xi = c.row(i);
            for (int j = 0; j < c.D; ++j) mu[j] += xi[j];
            ++m;
            if (e <= d2) ball.push_back(i);
        });
        for (int j = 0; j < c.D; ++j) mu[j] /= m;

        int center = p;
        double bestD = dist2(c.row(p), mu.data(), c.D);
        for (int i : ball) {
            ++res.dists;
            double e = dist2(c.row(i), mu.data(), c.D);
            if (e < bestD || (e == bestD && i < center)) {
                bestD = e;
                center = i;
            }
        }
        res.centers.push_back(center);
        if (budget && (int)res.centers.size() > budget) break;
        stripScan(center, d, d2, [&](int j, double) {
            covered[j] = 1;
            --left;
        });
    }
    return res;
}

// High-D PC-sweep CLUSTERFUCKS-L: shift target q = p + d * v_0 along sweep axis.
static HDResult shiftLPCHD(const Cloud& c, double d, double deltaRatio, int dir,
                           int budget, StripContext* shared) {
    HDResult res;
    if (c.n == 0) return res;
    auto t0 = Clock::now();
    StripContext local;
    StripContext& sc = shared ? *shared : local;
    if (!sc.ready) sc.init(c);
    res.setupMs = ms(t0);

    const int K = sc.basis.K;
    const auto& order = sc.orders[dir];
    const auto& key = sc.keys[dir];
    const int ax = dir / 2;
    const double sgn = (dir % 2 == 0) ? 1.0 : -1.0;
    const auto& vAxis = sc.basis.vecs[ax];
    const double d2 = d * d;
    const double delta = deltaRatio * d, delta2 = delta * delta;
    vector<char> covered(c.n, 0);
    vector<double> q(c.D);
    double zq[4];

    int left = c.n;
    size_t first = 0;
    while (left > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        const double* xp = c.row(p);
        const double* zp = sc.basis.z(p);
        for (int j = 0; j < c.D; ++j) q[j] = xp[j] + sgn * d * vAxis[j];
        for (int m = 0; m < K; ++m) zq[m] = zp[m] + (m == ax ? sgn * d : 0.0);

        double kq = sgn * zq[ax];
        auto it = lower_bound(key.begin() + first, key.end(), kq - delta);
        size_t pos = (size_t)(it - key.begin());
        double hi = kq + delta;
        int center = p;
        for (; pos < (size_t)c.n && key[pos] <= hi; ++pos) {
            int i = order[pos];
            if (covered[i]) continue;
            const double* zi = sc.basis.z(i);
            double lb = 0.0;
            for (int m = 0; m < K; ++m) {
                double t = zi[m] - zq[m];
                lb += t * t;
            }
            if (lb > delta2 + 1e-12) continue;
            ++res.dists;
            if (dist2(c.row(i), q.data(), c.D) <= delta2) {
                center = i;
                break;
            }
        }
        res.centers.push_back(center);
        if (budget && (int)res.centers.size() > budget) break;

        // Mark B_D(center, d) covered.
        const double* zc = sc.basis.z(center);
        const double* xc = c.row(center);
        double kc = sgn * zc[ax];
        auto itc = lower_bound(key.begin(), key.end(), kc - d);
        size_t pc = (size_t)(itc - key.begin());
        double hic = kc + d;
        for (; pc < (size_t)c.n && key[pc] <= hic; ++pc) {
            int j = order[pc];
            if (covered[j]) continue;
            const double* zj = sc.basis.z(j);
            double lb = 0.0;
            for (int m = 0; m < K; ++m) {
                double t = zj[m] - zc[m];
                lb += t * t;
            }
            if (lb > d2 + 1e-12) continue;
            ++res.dists;
            if (dist2(c.row(j), xc, c.D) <= d2) {
                covered[j] = 1;
                --left;
            }
        }
    }
    return res;
}

static HDResult centroidPCBest4HD(const Cloud& c, double d, double gather, int budget, StripContext* shared) {
    StripContext local;
    StripContext& sc = shared ? *shared : local;
    auto t0 = Clock::now();
    if (!sc.ready) sc.init(c);
    double setup = ms(t0);
    int dirs = (int)sc.orders.size();
    HDResult best;
    long long totalDists = 0;
    for (int dir = 0; dir < dirs; ++dir) {
        auto r = centroidPCHD(c, d, gather, dir, budget, &sc);
        totalDists += r.dists;
        if (dir == 0 || r.centers.size() < best.centers.size()) best = std::move(r);
    }
    best.dists = totalDists;
    best.setupMs = setup;
    return best;
}

// Visit the exact D-dimensional ball using the shared PC ordering and projection bound.
template <class Visit>
static void visitPCBall(const Cloud& c, const StripContext& sc, int dir,
                        const double* x, const double* z, double radius,
                        const vector<char>& covered, HDResult& res, Visit visit) {
    int axis = dir / 2;
    double keyCenter = dir % 2 == 0 ? z[axis] : -z[axis];
    double width = radius * sc.axisNorms[axis] + 1e-12;
    double radius2 = radius * radius;
    const auto& keys = sc.keys[dir];
    const auto& order = sc.orders[dir];
    auto start = lower_bound(keys.begin(), keys.end(), keyCenter - width);
    for (auto it = start; it != keys.end() && *it <= keyCenter + width; ++it) {
        int i = order[it - keys.begin()];
        if (covered[i]) continue;
        if (dist2(sc.basis.z(i), z, sc.basis.K) > radius2 * sc.projectionBound + 1e-12) continue;
        ++res.dists;
        double distance2 = dist2(c.row(i), x, c.D);
        if (distance2 <= radius2) visit(i, distance2);
    }
}

static HDResult adaptiveMaxPCHD(const Cloud& c, double d, int budget, StripContext* shared) {
    HDResult res;
    if (c.n == 0) return res;
    StripContext local;
    auto& sc = shared ? *shared : local;
    sc.init(c);
    const auto& order = sc.orders[0];
    vector<char> covered(c.n, false);
    vector<double> target(c.D);
    array<double, 4> targetProjection{};
    const auto& axis = sc.basis.vecs[0];
    double delta = 2 * d * sqrt(log(c.n) / c.n);

    int first = 0, remaining = c.n;
    while (remaining > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        for (int j = 0; j < c.D; ++j) target[j] = c.row(p)[j] + d * axis[j];
        for (int j = 0; j < sc.basis.K; ++j) {
            const auto& component = sc.basis.vecs[j];
            targetProjection[j] = sc.basis.z(p)[j] +
                d * inner_product(axis.begin(), axis.end(), component.begin(), 0.0);
        }

        int center = p, bestCoverage = -1;
        visitPCBall(c, sc, 0, target.data(), targetProjection.data(), delta, covered, res, [&](int i, double) {
            int coverage = 0;
            visitPCBall(c, sc, 0, c.row(i), sc.basis.z(i), d, covered, res,
                        [&](int, double) { ++coverage; });
            if (coverage > bestCoverage) {
                bestCoverage = coverage;
                center = i;
            }
        });
        res.centers.push_back(center);
        if (budget && (int)res.centers.size() > budget) break;
        visitPCBall(c, sc, 0, c.row(center), sc.basis.z(center), d, covered, res,
                    [&](int i, double) { covered[i] = true; --remaining; });
    }
    return res;
}

static HDResult weightedPCHD(const Cloud& c, double d, const vector<Point>& offsets,
                             int dir, int budget, const StripContext& sc) {
    HDResult res;
    const auto& order = sc.orders[dir];
    int axis = dir / 2, cross = 1 - axis;
    double sign = dir % 2 == 0 ? 1.0 : -1.0;
    double crossSign = axis == 0 ? sign : -sign;  // Rotate the two-axis frame by quarter turns.
    const auto& forward = sc.basis.vecs[axis];
    const auto& sideways = sc.basis.vecs[cross];
    double d2 = d * d;
    vector<char> covered(c.n, false), seen(c.n, false);
    vector<int> nearby, candidates, representatives(offsets.size());
    vector<double> weights, nearest(offsets.size()), targets(offsets.size() * c.D);
    auto less = [&](int i, int j) {
        const double* a = sc.basis.z(i);
        const double* b = sc.basis.z(j);
        return make_tuple(sign * a[axis], crossSign * a[cross], i) <
               make_tuple(sign * b[axis], crossSign * b[cross], j);
    };

    int first = 0, remaining = c.n;
    while (remaining > 0) {
        while (covered[order[first]]) ++first;
        int p = order[first];
        nearby.clear();
        candidates.clear();
        weights.clear();
        fill(representatives.begin(), representatives.end(), p);
        fill(nearest.begin(), nearest.end(), 1e300);
        for (size_t k = 0; k < offsets.size(); ++k)
            for (int j = 0; j < c.D; ++j)
                targets[k * c.D + j] = c.row(p)[j] + d *
                    (sign * offsets[k].x * forward[j] + crossSign * offsets[k].y * sideways[j]);

        visitPCBall(c, sc, dir, c.row(p), sc.basis.z(p), 2 * d, covered, res, [&](int i, double distance2) {
            nearby.push_back(i);
            double dx = sign * (sc.basis.z(i)[axis] - sc.basis.z(p)[axis]) / d;
            weights.push_back(1 + 8 * max(0.0, 1 - dx));
            if (distance2 > d2) return;
            for (size_t k = 0; k < offsets.size(); ++k) {
                double e = dist2(c.row(i), targets.data() + k * c.D, c.D);
                if (e < nearest[k] || (e == nearest[k] && less(i, representatives[k]))) {
                    nearest[k] = e;
                    representatives[k] = i;
                }
            }
        });
        for (int i : representatives) {
            if (seen[i]) continue;
            seen[i] = true;
            candidates.push_back(i);
        }

        int center = p;
        double bestScore = -1;
        for (int i : candidates) {
            seen[i] = false;
            double score = 0;
            for (size_t j = 0; j < nearby.size(); ++j) {
                if (dist2(sc.basis.z(i), sc.basis.z(nearby[j]), sc.basis.K) >
                    d2 * sc.projectionBound + 1e-12) continue;
                ++res.dists;
                if (dist2(c.row(i), c.row(nearby[j]), c.D) <= d2) score += weights[j];
            }
            if (score > bestScore + 1e-12 || (abs(score - bestScore) <= 1e-12 && less(i, center))) {
                bestScore = score;
                center = i;
            }
        }
        res.centers.push_back(center);
        if (budget && (int)res.centers.size() > budget) break;
        for (int i : nearby) {
            ++res.dists;
            if (dist2(c.row(center), c.row(i), c.D) <= d2) {
                covered[i] = true;
                --remaining;
            }
        }
    }
    return res;
}

static HDResult weightedPCHD(const Cloud& c, double d, int K, bool best4, int budget, StripContext* shared) {
    if (c.n == 0) return {};
    if (c.D < 2) throw invalid_argument("W-pc requires two principal components");
    StripContext local;
    auto& sc = shared ? *shared : local;
    sc.init(c);
    const auto& offsets = clusterfucksWTargets(K);
    HDResult best;
    long long totalDists = 0;
    int directions = best4 ? (int)sc.orders.size() : 1;
    for (int dir = 0; dir < directions; ++dir) {
        auto result = weightedPCHD(c, d, offsets, dir, budget, sc);
        totalDists += result.dists;
        if (dir == 0 || result.centers.size() < best.centers.size()) best = std::move(result);
    }
    best.dists = totalDists;
    return best;
}

using PCSweep = HDResult (*)(const Cloud&, double, int, StripContext*);
static const pair<const char*, PCSweep> pcVariants[] = {
    {"CLUSTERFUCKS-AM-pc", adaptiveMaxPCHD},
    {"CLUSTERFUCKS-W-pc", [](const Cloud& c, double d, int k, StripContext* sc) {
        return weightedPCHD(c, d, 63, false, k, sc);
    }},
    {"CLUSTERFUCKS-W11-pc", [](const Cloud& c, double d, int k, StripContext* sc) {
        return weightedPCHD(c, d, 11, false, k, sc);
    }},
    {"CLUSTERFUCKS-W-pc-best4", [](const Cloud& c, double d, int k, StripContext* sc) {
        return weightedPCHD(c, d, 63, true, k, sc);
    }},
};

// ----------------------------------------------------------------- Verification & fixed-k

static double coverRadiusHD(const Cloud& c, const vector<int>& centers) {
    double r = 0.0;
    for (int i = 0; i < c.n; ++i) {
        double m = 1e300;
        const double* xi = c.row(i);
        for (int ctr : centers) m = min(m, dist2(xi, c.row(ctr), c.D));
        r = max(r, m);
    }
    return sqrt(r);
}

static void verifyCoverHD(const Cloud& c, const vector<int>& centers, double d, bool checkSep, const string& tag) {
    double r = coverRadiusHD(c, centers);
    if (r > d + 1e-7)
        throw runtime_error("INVALID COVER " + tag + ": r=" + to_string(r) + " > d=" + to_string(d));
    if (checkSep && centers.size() <= 2000) {
        for (size_t i = 0; i < centers.size(); ++i)
            for (size_t j = i + 1; j < centers.size(); ++j)
                if (dist2(c.row(centers[i]), c.row(centers[j]), c.D) <= d * d * (1.0 - 1e-9))
                    throw runtime_error("NOT SEPARATED " + tag);
    }
}

static void topUpIncrementalHD(const Cloud& c, vector<int>& centers, int k) {
    k = min(k, c.n);
    if ((int)centers.size() >= k) return;
    vector<double> nearest(c.n, 1e300);
    vector<char> selected(c.n, 0);
    for (int ctr : centers) {
        selected[ctr] = 1;
        const double* xc = c.row(ctr);
        for (int i = 0; i < c.n; ++i)
            nearest[i] = min(nearest[i], dist2(c.row(i), xc, c.D));
    }
    int far = -1;
    for (int i = 0; i < c.n; ++i)
        if (!selected[i] && (far < 0 || nearest[i] > nearest[far])) far = i;
    while ((int)centers.size() < k) {
        int ctr = far;
        centers.push_back(ctr);
        if ((int)centers.size() == k) break;
        selected[ctr] = 1;
        far = -1;
        const double* xc = c.row(ctr);
        for (int i = 0; i < c.n; ++i) {
            nearest[i] = min(nearest[i], dist2(c.row(i), xc, c.D));
            if (!selected[i] && (far < 0 || nearest[i] > nearest[far])) far = i;
        }
    }
}

// Adaptive radius bracketing + 3 geometric bisections in R^D.
template <class Fn>
static pair<vector<int>, int> adaptiveBudgetHD(const Cloud& c, Fn&& run, int budget,
                                               double startD, int bisectSteps) {
    StripContext sc;
    sc.init(c);
    double lo = 0.0, hi = 0.0, d = startD;
    vector<int> best;
    auto tryD = [&](double rad) { return run(c, rad, budget, &sc).centers; };
    auto centers = tryD(d);
    if ((int)centers.size() <= budget) {
        best = std::move(centers);
        hi = d;
        while (d > 1e-4) {
            d *= 0.5;
            centers = tryD(d);
            if ((int)centers.size() <= budget) { best = std::move(centers); hi = d; }
            else { lo = d; break; }
        }
    } else {
        lo = d;
        while (d < 10.0) {
            d *= 2.0;
            centers = tryD(d);
            if ((int)centers.size() <= budget) { best = std::move(centers); hi = d; break; }
            lo = d;
        }
    }
    if (best.empty()) best = run(c, 100.0, 0, &sc).centers;
    else if (lo > 0.0 && (int)best.size() < budget) {
        for (int s = 0; s < bisectSteps && (int)best.size() < budget; ++s) {
            double mid = sqrt(lo * hi);
            centers = tryD(mid);
            if ((int)centers.size() <= budget) { best = std::move(centers); hi = mid; }
            else lo = mid;
        }
    }
    int nativeK = (int)best.size();
    topUpIncrementalHD(c, best, budget);
    return {best, nativeK};
}

// ----------------------------------------------------------------- Data I/O & generators

struct LabeledCloud {
    Cloud cloud;
    vector<int> labels;
    vector<string> typeNames;
};

static LabeledCloud loadPbmc3kPca(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("cannot open " + path);
    string line;
    getline(f, line);
    int cols = (int)count(line.begin(), line.end(), ',') + 1;
    int D = cols - 2;
    LabeledCloud out;
    out.cloud.D = D;
    map<string, int> ids;
    while (getline(f, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        string tok, bc, lab;
        getline(ss, bc, ',');
        getline(ss, lab, ',');
        if (!ids.count(lab)) {
            ids[lab] = (int)out.typeNames.size();
            out.typeNames.push_back(lab);
        }
        out.labels.push_back(ids[lab]);
        for (int j = 0; j < D; ++j) {
            getline(ss, tok, ',');
            out.cloud.x.push_back(stod(tok));
        }
        ++out.cloud.n;
    }
    return out;
}

static Cloud loadPlainCsv(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("cannot open " + path);
    string line;
    Cloud out;
    while (getline(f, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        string tok;
        int cols = 0;
        while (getline(ss, tok, ',')) {
            out.x.push_back(stod(tok));
            ++cols;
        }
        if (out.D == 0) out.D = cols;
        ++out.n;
    }
    return out;
}

static Cloud makeSyntheticHD(const string& shape, int n, int D, int seed) {
    mt19937 rng(seedFor("hd:" + shape + ":" + to_string(D) + ":" + to_string(seed)));
    Cloud c;
    c.n = n;
    c.D = D;
    c.x.resize((size_t)n * D);
    if (shape == "uniform") {
        for (double& v : c.x) v = hdUniform01(rng);
    } else if (shape == "clustered") {
        int K = 20;
        vector<double> mu((size_t)K * D);
        for (double& v : mu) v = hdUniform01(rng);
        double sigma = 0.08;
        for (int i = 0; i < n; ++i) {
            int k = i % K;
            double* r = c.row(i);
            for (int j = 0; j < D; ++j) r[j] = mu[(size_t)k * D + j] + sigma * hdNormal01(rng);
        }
    } else if (shape == "manifold") {
        // 3D intrinsic clustered manifold nonlinearly mapped into R^D + noise.
        int m = 3;
        vector<double> W((size_t)m * D), B(D);
        for (double& v : W) v = hdNormal01(rng) / sqrt((double)m);
        for (double& v : B) v = 6.28318530717958647692 * hdUniform01(rng);
        int K = 12;
        vector<array<double, 3>> ctrs(K);
        for (int k = 0; k < K; ++k)
            for (int a = 0; a < 3; ++a) ctrs[k][a] = 2.0 * hdUniform01(rng) - 1.0;
        for (int i = 0; i < n; ++i) {
            int k = i % K;
            double z[3];
            for (int a = 0; a < 3; ++a) z[a] = ctrs[k][a] + 0.18 * hdNormal01(rng);
            double* r = c.row(i);
            for (int j = 0; j < D; ++j) {
                double lin = z[0] * W[j] + z[1] * W[D + j] + z[2] * W[2 * D + j];
                r[j] = sin(lin + B[j]) + 0.35 * lin + 0.05 * hdNormal01(rng);
            }
        }
    }
    normalizeCloud(c);
    return c;
}

// 1-NN classification quality on held-out test set in R^D.
static pair<double, double> eval1NNHD(const Cloud& train, const vector<int>& trainLab,
                                      const Cloud& test, const vector<int>& testLab,
                                      const vector<int>& centers, int nClasses) {
    vector<int> tot(nClasses, 0), hit(nClasses, 0);
    int correct = 0;
    for (int i = 0; i < test.n; ++i) {
        const double* xi = test.row(i);
        double best = 1e300;
        int bestC = centers[0];
        for (int ctr : centers) {
            double e = dist2(xi, train.row(ctr), train.D);
            if (e < best) { best = e; bestC = ctr; }
        }
        int y = testLab[i], pred = trainLab[bestC];
        ++tot[y];
        if (pred == y) { ++hit[y]; ++correct; }
    }
    double macro = 0.0;
    int active = 0;
    for (int c = 0; c < nClasses; ++c)
        if (tot[c] > 0) { macro += (double)hit[c] / tot[c]; ++active; }
    return {active ? macro / active : 0.0, (double)correct / test.n};
}

static pair<vector<int>, vector<int>> bioSplit(const vector<int>& labels, int classes, int split) {
    // Stratified 80/20 split
    vector<vector<int>> byC((size_t)classes);
    for (int i = 0; i < (int)labels.size(); ++i) byC[labels[i]].push_back(i);
    mt19937 srng(20260 + split);
    vector<int> trIdx, teIdx;
    for (auto& v : byC) {
        for (int i = (int)v.size() - 1; i > 0; --i) swap(v[i], v[hdUniformInt(0, i, srng)]);
        int tr = max(1, (int)floor(0.8 * v.size()));
        trIdx.insert(trIdx.end(), v.begin(), v.begin() + tr);
        teIdx.insert(teIdx.end(), v.begin() + tr, v.end());
    }
    // Shuffle train order
    mt19937 orng(78439 + split);
    for (int i = (int)trIdx.size() - 1; i > 0; --i) swap(trIdx[i], trIdx[hdUniformInt(0, i, orng)]);

    return {std::move(trIdx), std::move(teIdx)};
}

template <class Record>
static void biologicalMethods(const Cloud& trCloud, int D, int split, int budget, Record evalAndLog) {
    double startD = 0.15 * sqrt((double)D / 2.0);
    evalAndLog("hopper", [&] { return make_pair(hopperHD(trCloud, 0.0, budget).centers, budget); });
    evalAndLog("treehopper", [&] {
        mt19937 rng(seedFor("bioth:" + to_string(D) + ":" + to_string(split) + ":" + to_string(budget)));
        return make_pair(treehopperHD(trCloud, 0.0, 8, rng, budget).centers, budget);
    });
    evalAndLog("uniform-sample", [&] {
        mt19937 rng(seedFor("biouni:" + to_string(D) + ":" + to_string(split) + ":" + to_string(budget)));
        vector<int> perm(trCloud.n);
        iota(perm.begin(), perm.end(), 0);
        for (int i = 0; i < budget; ++i) swap(perm[i], perm[hdUniformInt(i, trCloud.n - 1, rng)]);
        perm.resize(budget);
        return make_pair(perm, budget);
    });
    evalAndLog("CLUSTERFUCKS-L-pc", [&] {
        return adaptiveBudgetHD(trCloud, [](const Cloud& cl, double rad, int b, StripContext* sc) {
            return shiftLPCHD(cl, rad, 0.5, 0, b, sc);
        }, budget, startD, 3);
    });
    evalAndLog("centroid-pc", [&] {
        return adaptiveBudgetHD(trCloud, [](const Cloud& cl, double rad, int b, StripContext* sc) {
            return centroidPCHD(cl, rad, 1.5, 0, b, sc);
        }, budget, startD, 3);
    });
    evalAndLog("centroid-pc-best4", [&] {
        return adaptiveBudgetHD(trCloud, [](const Cloud& cl, double rad, int b, StripContext* sc) {
            return centroidPCBest4HD(cl, rad, 1.5, b, sc);
        }, budget, startD, 3);
    });
}

static Cloud indexedCloud(const Cloud& full, const vector<int>& indices) {
    Cloud result;
    result.n = (int)indices.size();
    result.D = full.D;
    result.x.reserve((size_t)result.n * result.D);
    for (int index : indices)
        result.x.insert(result.x.end(), full.row(index), full.row(index) + full.D);
    return result;
}

static vector<int> indexedLabels(const vector<int>& labels, const vector<int>& indices) {
    vector<int> result;
    result.reserve(indices.size());
    for (int index : indices) result.push_back(labels.at(index));
    return result;
}

static void verifySketch(const vector<int>& centers, int budget, int trainingSize) {
    auto sorted = centers;
    sort(sorted.begin(), sorted.end());
    if (budget < 1 || (int)sorted.size() != budget || sorted.front() < 0 ||
        sorted.back() >= trainingSize || adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
        throw runtime_error("Expected exactly k distinct training representatives");
}

static void benchmarkPreparedBio(const string& path) {
    ifstream in(path);
    const auto job = nlohmann::json::parse(in);
    const auto labels = job.at("labels").get<vector<int>>();
    const int classes = job.at("classes");
    const int dimension = job.at("dimension");
    Cloud full{(int)labels.size(), dimension, job.at("coordinates").get<vector<double>>()};
    const auto trainIndices = job.at("train").get<vector<int>>();
    const auto testIndices = job.at("test").get<vector<int>>();
    const Cloud train = indexedCloud(full, trainIndices);
    const Cloud test = indexedCloud(full, testIndices);
    const auto trainingLabels = indexedLabels(labels, trainIndices);
    const auto testLabels = indexedLabels(labels, testIndices);
    const auto rare = job.at("rare").get<vector<int>>();
    const int split = job.at("split");
    const int repeats = job.at("repeats");
    cout << setprecision(17)
         << "budget,algorithm,native_k,hausdorff,macro_recall,accuracy,rare_kept,median_ms\n";

    for (const auto& budgetJob : job.at("budgets")) {
        const int budget = budgetJob.at("k");
        auto evaluate = [&](const string& name, const vector<int>& centers, int nativeCount, double elapsed) {
            verifySketch(centers, budget, train.n);
            const auto original = indexedLabels(trainIndices, centers);
            auto [recall, accuracy] = eval1NNHD(train, trainingLabels, test, testLabels, centers, classes);
            int kept = 0;
            for (int label : rare)
                kept += any_of(centers.begin(), centers.end(),
                               [&](int i) { return trainingLabels[i] == label; });
            cout << budget << ',' << name << ',' << nativeCount << ',' << coverRadiusHD(full, original)
                 << ',' << recall << ',' << accuracy << ',' << (double)kept / rare.size()
                 << ',' << elapsed << '\n';
        };

        auto record = [&](const string& name, auto build) {
            auto [centers, nativeCount] = build();
            vector<double> times;
            for (int repeat = 0; repeat < repeats; ++repeat) {
                const auto start = Clock::now();
                const auto repeated = build();
                times.push_back(ms(start));
                if (repeated.first != centers || repeated.second != nativeCount)
                    throw runtime_error(name + " changed its sketch on a timing repeat");
            }
            sort(times.begin(), times.end());
            evaluate(name, centers, nativeCount,
                     (times[(times.size() - 1) / 2] + times[times.size() / 2]) / 2);
        };
        const auto geometricMethods = budgetJob.value("geometric_methods", vector<string>{});
        if (budgetJob.value("run_geometric", false) || !geometricMethods.empty())
            biologicalMethods(train, dimension, split, budget, [&](const string& name, auto build) {
                if (geometricMethods.empty() || find(geometricMethods.begin(), geometricMethods.end(), name)
                                                != geometricMethods.end())
                    record(name, build);
            });
        for (const string& name : budgetJob.value("pc_variants", vector<string>{})) {
            auto method = find_if(begin(pcVariants), end(pcVariants), [&](const auto& variant) {
                return variant.first == name;
            });
            if (method == end(pcVariants)) throw invalid_argument("Unknown PC variant: " + name);
            record(name, [&] {
                return adaptiveBudgetHD(train, method->second, budget, 0.15 * sqrt(dimension / 2.0), 3);
            });
        }
        if (budgetJob.contains("scvalue_centers"))
            evaluate("scValue", budgetJob.at("scvalue_centers").get<vector<int>>(), budget,
                     budgetJob.at("scvalue_ms"));
    }
}

int main(int argc, char** argv) {
    if (argc == 2 && string(argv[1]) == "bio-pc-variants") {
        for (const auto& variant : pcVariants) cout << variant.first << '\n';
        return 0;
    }
    if (argc == 3 && string(argv[1]) == "bio-prepared") {
        benchmarkPreparedBio(argv[2]);
        return 0;
    }
    if (argc == 3 && string(argv[1]) == "bio-splits") {
        ifstream in(argv[2]);
        const auto request = nlohmann::json::parse(in);
        const auto labels = request.at("labels").get<vector<int>>();
        const int classes = request.at("classes");
        nlohmann::json splits = nlohmann::json::array();
        for (int split = 0; split < (int)request.at("splits"); ++split) {
            const auto [train, test] = bioSplit(labels, classes, split);
            splits.push_back({{"train", train}, {"test", test}});
        }
        cout << splits.dump() << '\n';
        return 0;
    }
    if (argc != 1) {
        cerr << "Usage: highd [bio-prepared job.json | bio-splits request.json | bio-pc-variants]\n";
        return 1;
    }

    filesystem::create_directories("results");

    // ----------------------------------------------------------------- 1. Fixed-d sweep across D = 2..50
    ofstream fd("results/highd_fixed_d.csv");
    fd << setprecision(8)
       << "dataset,D,n,seed,target_k,d,algorithm,centers,ratio_to_hopper,hausdorff,dists_per_pt,median_ms\n";

    auto benchFixedD = [&](const string& dsName, const Cloud& c, int seed, int targetK, int reps) {
        // Calibrate d = exact covering radius of Hopper at k = targetK.
        auto hopK = hopperHD(c, 0.0, targetK);
        double d = coverRadiusHD(c, hopK.centers);
        if (d <= 0) return;

        // Run hopper at radius d (exact center count <= targetK; usually targetK).
        HDResult hopR = hopperHD(c, d, 0);
        int hopCnt = (int)hopR.centers.size();
        auto record = [&](const string& alg, bool checkSep, auto&& fn) {
            HDResult ref = fn();
            verifyCoverHD(c, ref.centers, d, checkSep, dsName + ":" + alg);
            vector<double> times;
            for (int r = 0; r < reps; ++r) {
                auto t0 = Clock::now();
                fn();
                times.push_back(ms(t0));
            }
            sort(times.begin(), times.end());
            double med = times[times.size() / 2];
            double h = coverRadiusHD(c, ref.centers);
            fd << dsName << ',' << c.D << ',' << c.n << ',' << seed << ',' << targetK << ',' << d << ','
               << alg << ',' << ref.centers.size() << ','
               << (double)ref.centers.size() / (double)hopCnt << ','
               << h << ',' << (double)ref.dists / c.n << ',' << med << '\n';
        };

        record("hopper", true, [&] { return hopperHD(c, d, 0); });
        record("treehopper", false, [&] {
            mt19937 rng(seedFor("th:" + dsName + ":" + to_string(c.D) + ":" + to_string(seed)));
            return treehopperHD(c, d, 8, rng, 0);
        });
        record("random", true, [&] {
            mt19937 rng(seedFor("rnd:" + dsName + ":" + to_string(c.D) + ":" + to_string(seed)));
            return randomHD(c, d, rng);
        });
        record("CLUSTERFUCKS-L-pc", true, [&] { return shiftLPCHD(c, d, 0.5, 0, 0, nullptr); });
        record("centroid-pc", true, [&] { return centroidPCHD(c, d, 1.5, 0, 0, nullptr); });
        record("centroid-pc-best4", true, [&] { return centroidPCBest4HD(c, d, 1.5, 0, nullptr); });
    };

    // 1a. PBMC 3k real PCA across D = 2, 5, 10, 20, 30, 50
    auto pbmc3k = loadPbmc3kPca("data/pbmc3k_pca50_labels.csv");
    cout << "Loaded pbmc3k_pca50: n=" << pbmc3k.cloud.n << " D=" << pbmc3k.cloud.D
         << " classes=" << pbmc3k.typeNames.size() << endl;
    for (int D : {2, 5, 10, 20, 30, 50}) {
        Cloud sub = sliceDims(pbmc3k.cloud, D);
        cout << "fixed-d pbmc3k_pca D=" << D << endl;
        for (int targetK : {50, 128}) benchFixedD("pbmc3k_pca", sub, 0, targetK, 5);
    }

    // 1b. PBMC 68k real 10D PCA (n = 40,000) across D = 2, 5, 10
    auto pbmc68k = loadPlainCsv("data/pbmc68k_pca10.csv");
    cout << "Loaded pbmc68k_pca10: n=" << pbmc68k.n << " D=" << pbmc68k.D << endl;
    for (int D : {2, 5, 10}) {
        Cloud sub = sliceDims(pbmc68k, D);
        cout << "fixed-d pbmc68k_pca D=" << D << endl;
        for (int targetK : {50, 150}) benchFixedD("pbmc68k_pca", sub, 0, targetK, 3);
    }

    // 1c. Synthetic D-dimensional shapes (n = 10,000, 3 seeds each)
    for (const string& shape : {"clustered", "manifold", "uniform"}) {
        for (int D : {2, 5, 10, 20, 50}) {
            cout << "fixed-d " << shape << " D=" << D << endl;
            for (int seed = 0; seed < 3; ++seed) {
                Cloud syn = makeSyntheticHD(shape, 10000, D, seed);
                benchFixedD(shape, syn, seed, 100, 3);
            }
        }
    }

    // ----------------------------------------------------------------- 2. Fixed-k biological sketching in PCA space (PBMC 3k, D = 2..50)
    ofstream fb("results/highd_bio_pca.csv");
    fb << setprecision(8)
       << "D,split,budget,algorithm,native_k,hausdorff,macro_recall,accuracy,rare_kept,median_ms\n";

    // Identify rare types (< 50 cells in PBMC 3k: Megakaryocytes=15, Dendritic=37).
    vector<int> classCounts(pbmc3k.typeNames.size(), 0);
    for (int y : pbmc3k.labels) ++classCounts[y];
    vector<int> rareClasses;
    for (int c = 0; c < (int)classCounts.size(); ++c)
        if (classCounts[c] < 50) rareClasses.push_back(c);

    for (int D : {2, 5, 10, 20, 50}) {
        Cloud full = sliceDims(pbmc3k.cloud, D);
        cout << "bio-pca D=" << D << endl;
        for (int split = 0; split < 10; ++split) {
            const auto indices = bioSplit(pbmc3k.labels, (int)pbmc3k.typeNames.size(), split);
            const auto& trIdx = indices.first;
            const auto& teIdx = indices.second;

            auto gather = [&](const vector<int>& idx) {
                Cloud sub; sub.n = (int)idx.size(); sub.D = D;
                sub.x.resize((size_t)sub.n * D);
                vector<int> labs(sub.n);
                for (int i = 0; i < sub.n; ++i) {
                    memcpy(sub.row(i), full.row(idx[i]), sizeof(double) * D);
                    labs[i] = pbmc3k.labels[idx[i]];
                }
                return make_pair(std::move(sub), std::move(labs));
            };
            auto trPair = gather(trIdx);
            auto tePair = gather(teIdx);
            const Cloud& trCloud = trPair.first;
            const vector<int>& trLab = trPair.second;
            const Cloud& teCloud = tePair.first;
            const vector<int>& teLab = tePair.second;

            // Full-train 1-NN ceiling
            vector<int> allTrain(trCloud.n);
            iota(allTrain.begin(), allTrain.end(), 0);
            auto [ceilRec, ceilAcc] = eval1NNHD(trCloud, trLab, teCloud, teLab, allTrain, (int)pbmc3k.typeNames.size());
            fb << D << ',' << split << ",0,all-train-1nn," << trCloud.n << ",0," << ceilRec << ',' << ceilAcc << ",1,0\n";

            for (int budget : {32, 64, 128}) {
                auto evalAndLog = [&](const string& alg, auto&& build) {
                    auto [ctrs, nativeK] = build();
                    vector<double> times;
                    for (int rep = 0; rep < 3; ++rep) {
                        auto t0 = Clock::now();
                        build();
                        times.push_back(ms(t0));
                    }
                    sort(times.begin(), times.end());
                    vector<int> orig;
                    orig.reserve(ctrs.size());
                    for (int idx : ctrs) orig.push_back(trIdx[idx]);
                    double haus = coverRadiusHD(full, orig);
                    auto [rec, acc] = eval1NNHD(trCloud, trLab, teCloud, teLab, ctrs, (int)pbmc3k.typeNames.size());
                    int rareHit = 0;
                    for (int rc : rareClasses) {
                        bool found = false;
                        for (int idx : ctrs) if (trLab[idx] == rc) { found = true; break; }
                        if (found) ++rareHit;
                    }
                    double rareFrac = rareClasses.empty() ? 1.0 : (double)rareHit / rareClasses.size();
                    fb << D << ',' << split << ',' << budget << ',' << alg << ',' << nativeK << ','
                       << haus << ',' << rec << ',' << acc << ',' << rareFrac << ',' << times[1] << '\n';
                };

                biologicalMethods(trCloud, D, split, budget, evalAndLog);
            }
        }
    }
    cout << "Done writing results/highd_fixed_d.csv and results/highd_bio_pca.csv\n";
    return 0;
}
