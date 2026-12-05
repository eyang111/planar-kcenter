#pragma once
#include <functional>
#include <random>
#include <vector>

struct Point { double x, y; };

// One run of a covering algorithm at radius d: the chosen centers (indices
// into the input, in order), point-to-point distance evaluations, target
// comparisons (used by CLUSTERFUCKS-W), and setup (sort/grid) time in ms.
struct Result {
    std::vector<int> centers;
    long long dists = 0;
    long long targetDists = 0;
    double setupMs = 0.0;
};

// Scratch space for consecutive radius trials on the same ordered input.
struct SweepWorkspace {
    std::vector<int> order, nearby, candidates, representatives;
    std::vector<char> covered, seen;
    std::vector<double> weights, targetDistances;
};

struct SweepProfile {
    double setupMs = 0, enumerationMs = 0, scoringMs = 0, markingMs = 0;
};

// Optional fine-grained diagnostics (mutually exclusive phases + primitive/bookkeeping
// counters) used by paper_experiments.cpp; null in timed production runs.
struct DiagStats {
    double sortMs = 0, gridBuildMs = 0, enumMs = 0, scoreMs = 0, markMs = 0;
    long long cellLookups = 0, occupiedHits = 0, entriesScanned = 0, coveredSkipped = 0;
    long long maxCellVisits = 0;
    double meanCellVisits = 0.0;
    long long heapPushes = 0, heapPops = 0, cellMoves = 0, centerChecks = 0, pointDists = 0;
};

struct SweepDiagnostics {
    long long iterations = 0, candidates = 0, pivotMisses = 0, pointsCovered = 0, fallbacks = 0;
};

struct SweepTrial {
    SweepWorkspace* workspace = nullptr;
    SweepProfile* profile = nullptr;
    int budget = 0;  // Zero means finish the cover.
    bool reuseBuffers = false;
    SweepDiagnostics* diagnostics = nullptr;
    using Trace = std::function<void(int, Point, double, int, bool, const std::vector<int>&,
                                     const std::vector<int>&)>;
    const Trace* trace = nullptr;
};

// Random numbers built only from raw mt19937 output, so a seed gives the same
// data on every machine (std::uniform_real_distribution does not).
double uniform01(std::mt19937& rng);
double normal01(std::mt19937& rng);
int uniformInt(int lo, int hi, std::mt19937& rng);
double dist2(const Point& a, const Point& b);

// Data generators. Cluster i gets every k-th point (equal sizes) except
// generateMixture, which draws cluster sizes from `weights`.
std::vector<Point> generateUniform(int n, std::mt19937& rng);
std::vector<Point> generateGaussianClusters(int n, const std::vector<Point>& centers, double sigma, std::mt19937& rng);
std::vector<Point> generateUniformDisks(int n, const std::vector<Point>& centers, double R, std::mt19937& rng);
std::vector<Point> generateDisksMixedRadii(int n, const std::vector<Point>& centers, const std::vector<double>& radii, std::mt19937& rng);
std::vector<Point> generateEllipses(int n, const std::vector<Point>& centers, double a, double b,
                                    const std::vector<double>& angles, std::mt19937& rng);
std::vector<Point> generateMixture(int n, const std::vector<Point>& centers, const std::vector<double>& weights,
                                   const std::vector<double>& sigmas, std::mt19937& rng);

// Covering algorithms. Each repeatedly picks an uncovered point as a center
// and deletes every point within distance d, so centers end up more than d
// apart and |centers| <= OPT(d/2).
Result randomGreedyR(const std::vector<Point>& pts, double d, std::mt19937& rng);
Result maxCoverageR(const std::vector<Point>& pts, double d);              // brute force, ties -> smallest index
// Same centers as maxCoverageR, fast. With anyCenter, already-covered points
// may also be chosen (plain greedy set cover); centers are then not separated.
Result gridMaxCoverageR(const std::vector<Point>& pts, double d, bool anyCenter = false);
Result sampledMaxCoverageR(const std::vector<Point>& pts, double d, int sample, std::mt19937& rng);
Result farthestFirstR(const std::vector<Point>& pts, double d);            // Gonzalez until all within d
Result farthestFirstGridR(const std::vector<Point>& pts, double d, DiagStats* diag = nullptr);
// Hopper (DeMeo & Berger 2020): Gonzalez with metric triangle-inequality pruning over Voronoi cells.
Result farthestFirstHopperR(const std::vector<Point>& pts, double d, DiagStats* diag = nullptr, int startIdx = 0);
// Treehopper (DeMeo & Berger 2020): median PC-tree partition into `parts` leaves,
// farthest-first inside each leaf, hopping in the largest-radius leaf.
Result treehopperR(const std::vector<Point>& pts, double d, int parts, std::mt19937& rng);

Result hopperK(const std::vector<Point>& pts, int k, int startIdx = 0);
Result treehopperK(const std::vector<Point>& pts, int k, int parts, std::mt19937& rng);

// Shift-sweep (CLUSTERFUCKS-L / M): p = leftmost uncovered point,
// q = p + (offsetRatio * d, 0), candidates = uncovered points within delta of q.
// L takes the leftmost candidate, M the one covering the most points.
// mustCoverP only allows candidates within d of p.
Result shiftSweepR(const std::vector<Point>& pts, double d, double delta, bool maxCov, bool mustCoverP,
                   double offsetRatio = 1.0, SweepTrial trial = {}, bool backwardFallback = false);
enum class WGrid { Tree, Hash };
Result shiftSweepGridLR(const std::vector<Point>& pts, double d, double delta, double offsetRatio = 1.0,
                        WGrid backend = WGrid::Hash, DiagStats* diag = nullptr);

enum class AMVariant { Geometric, Biological };
Result clusterfucksAMR(const std::vector<Point>& pts, double d, AMVariant variant = AMVariant::Geometric,
                      double c = 2.0, SweepTrial trial = {});
Result clusterfucksAMOffsetR(const std::vector<Point>& pts, double d, double offset,
                            bool backwardFallback, double c = 2.0, SweepTrial trial = {});

// Sweep-centroid: p = leftmost uncovered point, mu = centroid of uncovered
// points within gather*d of p; center = uncovered point within d of p closest
// to mu. The strip version scans the x-strip [p.x, p.x + gather*d] (O(n d) per
// round); the grid version scans the cells around p (O(1) cells per round).
// gather = 1.5 by default: 2d reaches into neighboring clusters, d is too
// local (see the centroid-g1 / centroid-g2 ablations).
Result sweepCentroidR(const std::vector<Point>& pts, double d, double gather = 1.5, DiagStats* diag = nullptr);
Result sweepCentroidGridR(const std::vector<Point>& pts, double d, double gather = 1.5,
                          SweepTrial trial = {}, WGrid backend = WGrid::Hash, DiagStats* diag = nullptr);
// Frozen backend selector: samples x-strip occupancy in O(1) to pick strip vs hash grid.
// Both backends implement the same mathematical sweep rule (exact tie-breaks on
// floating-point sums can depend on summation order; equality is checked on eval inputs).
Result sweepCentroidAutoR(const std::vector<Point>& pts, double d, double gather = 1.5,
                          bool* choseGrid = nullptr);

// Weighted frontier sweep (CLUSTERFUCKS-W): p = leftmost uncovered point,
// pick up to K representatives in B(p, d) closest to fixed half-disk targets,
// and choose the one maximizing left-weighted coverage over the 2d ball.
void prepareCLUSTERFUCKS_W(int K);
const std::vector<Point>& clusterfucksWTargets(int K);
Result clusterfucksWR(const std::vector<Point>& pts, double d, int K = 63,
                      double lambda = 8.0, WGrid backend = WGrid::Tree, SweepTrial trial = {},
                      DiagStats* diag = nullptr);

// Practical 2-for-1 local-search post-pass: deterministic first-fit traversal for a
// fixed input order that replaces pairs of centers within 2d whose uniquely covered
// points fit inside a single radius-d ball. Always preserves a valid d-cover and
// monotonically reduces cardinality (preserving any count bound inherited from a
// separated starting cover), but may place centers within d of each other and does
// not certify unrestricted 2-for-1 local optimality once separation is lost.
std::vector<int> localSearch2to1(const std::vector<Point>& pts, std::vector<int> centers,
                                 double d, int* swapsOut = nullptr, long long* distsOut = nullptr);

// Gonzalez with exactly k centers; also returns the radius.
std::vector<int> farthestFirstK(const std::vector<Point>& pts, int k, double* radius);
// Largest distance from a point to its nearest center.
double coverRadius(const std::vector<Point>& pts, const std::vector<int>& centers);
// Fast O(n) verification: every point is within d + 1e-12 of some center, and
// (when checkSeparated) all distinct centers are more than d - 1e-12 apart.
bool verifyCover(const std::vector<Point>& pts, const std::vector<int>& centers, double d, bool checkSeparated = true);

// Legacy count-only interface used by kcenter.cpp, experiments.cpp,
// try_clusterfucks_deltas.cpp, and hard_experiments.cpp.
int randomGreedy(const std::vector<Point>& points, double d, std::mt19937& rng);
int maxCoverage(const std::vector<Point>& points, double d, std::mt19937& rng);
int sampledMaxCoverage(const std::vector<Point>& points, double d, int sampleSize, std::mt19937& rng);
int farthestFirst(const std::vector<Point>& points, double d, std::mt19937& rng);
int CLUSTERFUCKS_L(const std::vector<Point>& points, double d, double delta);
int CLUSTERFUCKS_M(const std::vector<Point>& points, double d, double delta, double offsetRatio = 1.0);
int CLUSTERFUCKS_W(const std::vector<Point>& points, double d, int K = 63,
                   double lambda = 8.0, int directions = 1, WGrid backend = WGrid::Tree);

// Extend a sketch with distinct farthest-first representatives.
void topUpIncremental(const std::vector<Point>& pts, std::vector<int>& centers, int k);
