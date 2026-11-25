#pragma once
#include <random>
#include <vector>

struct Point { double x, y; };

std::vector<Point> generateUniform(int n, std::mt19937& rng);
std::vector<Point> generateGaussianClusters(int n, const std::vector<Point>& centers, double sigma, std::mt19937& rng);
std::vector<Point> generateUniformDisks(int n, const std::vector<Point>& centers, double R, std::mt19937& rng);

// Random greedy (baseline) + existing heuristics
int randomGreedy(const std::vector<Point>& points, double d, std::mt19937& rng);
int maxCoverage(const std::vector<Point>& points, double d, std::mt19937& rng);
int sampledMaxCoverage(const std::vector<Point>& points, double d, int sampleSize, std::mt19937& rng);
int farthestFirst(const std::vector<Point>& points, double d, std::mt19937& rng);

// Our heuristics :)
int CLUSTERFUCKS_L(const std::vector<Point>& points, double d, double delta);
int CLUSTERFUCKS_M(const std::vector<Point>& points, double d, double delta, double offsetRatio = 1.0);
int CLUSTERFUCKS_AM(const std::vector<Point>& points, double d, double c = 2.0, double offsetRatio = 2.0 / 3.0);
void prepareCLUSTERFUCKS_W(int K);
int CLUSTERFUCKS_W(const std::vector<Point>& points, double d, int K = 63,
                   double lambda = 8.0, int directions = 1);
