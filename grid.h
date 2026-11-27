#pragma once
// Uniform grid with cell side `cell`. Points within distance `cell` of p all
// lie in the 3x3 block of cells around p's cell.
#include "algorithms.h"
#include <cmath>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

template <class Cells> struct UniformGrid {
    double cell;
    Cells cells;

    UniformGrid(const std::vector<Point>& pts, double cell) : cell(cell) {
        if (!(cell > 0.0) || !std::isfinite(cell))
            throw std::invalid_argument("grid cell size must be positive and finite");
        for (int i = 0; i < (int)pts.size(); ++i) cells[key(cx(pts[i].x), cx(pts[i].y))].push_back(i);
    }
    long long cx(double v) const { return (long long)std::floor(v / cell); }
    static long long key(long long a, long long b) { return (long long)(((unsigned long long)a << 32) ^ (unsigned)b); }

    // Call f(i) for every point i in the (2r+1)x(2r+1) block around p.
    template <class F> void near(const Point& p, int r, F f) const {
        long long a = cx(p.x), b = cx(p.y);
        for (long long i = a - r; i <= a + r; ++i)
            for (long long j = b - r; j <= b + r; ++j) {
                auto it = cells.find(key(i, j));
                if (it != cells.end()) for (int k : it->second) f(k);
            }
    }

    // Visit points in the (2r+1)x(2r+1) block (non-compacting, matching `near`),
    // counting distinct triggering steps per occupied cell via `step` + `lastStep`.
    template <class F, class VisitMap, class StepMap>
    void nearDiag(const Point& p, int r, int step, VisitMap& visits, StepMap& lastStep,
                  long long& lookups, long long& occupiedHits, long long& scanned, F f) const {
        long long a = cx(p.x), b = cx(p.y);
        for (long long i = a - r; i <= a + r; ++i)
            for (long long j = b - r; j <= b + r; ++j) {
                ++lookups;
                long long id = key(i, j);
                auto it = cells.find(id);
                if (it == cells.end()) continue;
                ++occupiedHits;
                auto& ls = lastStep[id];
                if (ls != step) { ls = step; ++visits[id]; }
                scanned += (long long)it->second.size();
                for (int k : it->second) f(k);
            }
    }

    // Visit uncovered points in the (2r+1)x(2r+1) block, compacting covered
    // entries out in-place while preserving exact original insertion order.
    template <class F>
    void nearUncovered(const Point& p, int r, const std::vector<char>& covered, F f) {
        long long a = cx(p.x), b = cx(p.y);
        for (long long i = a - r; i <= a + r; ++i)
            for (long long j = b - r; j <= b + r; ++j) {
                auto it = cells.find(key(i, j));
                if (it == cells.end()) continue;
                auto& vec = it->second;
                size_t keep = 0;
                for (int k : vec) {
                    if (covered[k]) continue;
                    vec[keep++] = k;
                    f(k);
                }
                vec.resize(keep);
            }
    }

    // Diagnostic counterpart of `nearUncovered`: identical in-place compaction
    // plus per-step deduplicated occupied-cell visit counting.
    template <class F, class VisitMap, class StepMap>
    void nearUncoveredDiag(const Point& p, int r, const std::vector<char>& covered, int step,
                           VisitMap& visits, StepMap& lastStep, long long& lookups,
                           long long& occupiedHits, long long& scanned, long long& skipped, F f) {
        long long a = cx(p.x), b = cx(p.y);
        for (long long i = a - r; i <= a + r; ++i)
            for (long long j = b - r; j <= b + r; ++j) {
                ++lookups;
                long long id = key(i, j);
                auto it = cells.find(id);
                if (it == cells.end()) continue;
                ++occupiedHits;
                auto& ls = lastStep[id];
                if (ls != step) { ls = step; ++visits[id]; }
                auto& vec = it->second;
                size_t keep = 0;
                for (int k : vec) {
                    ++scanned;
                    if (covered[k]) { ++skipped; continue; }
                    vec[keep++] = k;
                    f(k);
                }
                vec.resize(keep);
            }
    }

    // Mark points for which shouldCover(k) is true, compacting covered entries out.
    template <class F>
    void coverNear(const Point& p, int r, std::vector<char>& covered, F shouldCover) {
        long long a = cx(p.x), b = cx(p.y);
        for (long long i = a - r; i <= a + r; ++i)
            for (long long j = b - r; j <= b + r; ++j) {
                auto it = cells.find(key(i, j));
                if (it == cells.end()) continue;
                auto& vec = it->second;
                size_t keep = 0;
                for (int k : vec) {
                    if (covered[k]) continue;
                    if (shouldCover(k)) { covered[k] = 1; continue; }
                    vec[keep++] = k;
                }
                vec.resize(keep);
            }
    }

    // Diagnostic counterpart of `coverNear`: identical in-place compaction
    // plus per-step deduplicated occupied-cell visit counting.
    template <class F, class VisitMap, class StepMap>
    void coverNearDiag(const Point& p, int r, std::vector<char>& covered, int step,
                       VisitMap& visits, StepMap& lastStep, long long& lookups,
                       long long& occupiedHits, long long& scanned, long long& skipped, F shouldCover) {
        long long a = cx(p.x), b = cx(p.y);
        for (long long i = a - r; i <= a + r; ++i)
            for (long long j = b - r; j <= b + r; ++j) {
                ++lookups;
                long long id = key(i, j);
                auto it = cells.find(id);
                if (it == cells.end()) continue;
                ++occupiedHits;
                auto& ls = lastStep[id];
                if (ls != step) { ls = step; ++visits[id]; }
                auto& vec = it->second;
                size_t keep = 0;
                for (int k : vec) {
                    ++scanned;
                    if (covered[k]) { ++skipped; continue; }
                    if (shouldCover(k)) { covered[k] = 1; continue; }
                    vec[keep++] = k;
                }
                vec.resize(keep);
            }
    }
};

using Grid = UniformGrid<std::unordered_map<long long, std::vector<int>>>;
using TreeGrid = UniformGrid<std::map<long long, std::vector<int>>>;
