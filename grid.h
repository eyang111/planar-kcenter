#pragma once
// Uniform grid with cell side `cell`. Points within distance `cell` of p all
// lie in the 3x3 block of cells around p's cell.
#include "algorithms.h"
#include <cmath>
#include <map>
#include <unordered_map>
#include <vector>

template <class Cells> struct UniformGrid {
    double cell;
    Cells cells;

    UniformGrid(const std::vector<Point>& pts, double cell) : cell(cell) {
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
};

using Grid = UniformGrid<std::unordered_map<long long, std::vector<int>>>;
using TreeGrid = UniformGrid<std::map<long long, std::vector<int>>>;
