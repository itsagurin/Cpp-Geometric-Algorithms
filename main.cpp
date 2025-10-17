#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>

// 2D Point structure
struct Point {
    double x, y;
};

// Squared Euclidean distance (avoids expensive sqrt operation)
double distance_sq(Point p1, Point p2) {
    return std::pow(p1.x - p2.x, 2) + std::pow(p1.y - p2.y, 2);
}

double distance(Point p1, Point p2) {
    return std::sqrt(distance_sq(p1, p2));
}

// Cross product - determines rotation direction
// > 0: counter-clockwise, < 0: clockwise, = 0: collinear
double cross_product(Point p1, Point p2, Point p3) {
    return (p2.x - p1.x) * (p3.y - p1.y) - (p2.y - p1.y) * (p3.x - p1.x);
}

// Read points from file
std::vector<Point> read_points_from_file(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: unable to open file " << filename << std::endl;
        exit(1);
    }

    int n;
    file >> n;

    std::vector<Point> points;
    points.reserve(n);

    for (int i = 0; i < n; ++i) {
        double x, y;
        file >> x >> y;
        points.push_back({x, y});
    }

    file.close();
    return points;
}

// Convex hull using Andrew's monotone chain algorithm
std::vector<Point> convex_hull(std::vector<Point>& points) {
    int n = points.size();
    if (n <= 3) return points;

    std::sort(points.begin(), points.end(), [](Point a, Point b) {
        return a.x < b.x || (a.x == b.x && a.y < b.y);
    });

    std::vector<Point> hull;

    // Build lower hull
    for (int i = 0; i < n; ++i) {
        while (hull.size() >= 2 && cross_product(hull[hull.size()-2], hull.back(), points[i]) <= 0) {
            hull.pop_back();
        }
        hull.push_back(points[i]);
    }

    // Build upper hull
    for (int i = n - 2, t = hull.size() + 1; i >= 0; i--) {
        while (hull.size() >= t && cross_product(hull[hull.size()-2], hull.back(), points[i]) <= 0) {
            hull.pop_back();
        }
        hull.push_back(points[i]);
    }

    hull.pop_back(); // Remove duplicate last point
    return hull;
}

// Minimum width of convex polygon using rotating calipers
double rotating_calipers(const std::vector<Point>& hull) {
    int n = hull.size();
    if (n <= 2) return 0.0;

    double min_width_sq = std::numeric_limits<double>::max();
    int k = 1;

    for (int i = 0; i < n; ++i) {
        Point p1 = hull[i];
        Point p2 = hull[(i + 1) % n];

        // Find farthest point from current edge
        while (std::abs(cross_product(p1, p2, hull[k])) < std::abs(cross_product(p1, p2, hull[(k + 1) % n]))) {
            k = (k + 1) % n;
        }

        double current_dist_sq = distance_sq(p1, p2);
        if (current_dist_sq == 0) continue;

        double width_sq = std::pow(cross_product(p1, p2, hull[k]), 2) / current_dist_sq;

        if (width_sq < min_width_sq) {
            min_width_sq = width_sq;
        }
    }
    return std::sqrt(min_width_sq);
}

// Recursive helper for closest pair divide-and-conquer
std::pair<Point, Point> closest_pair_recursive(std::vector<Point>& points_sorted_by_x) {
    int n = points_sorted_by_x.size();
    if (n <= 3) {
        double min_d_sq = std::numeric_limits<double>::max();
        std::pair<Point, Point> min_pair;
        if (n < 2) return min_pair;

        for(int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double d_sq = distance_sq(points_sorted_by_x[i], points_sorted_by_x[j]);
                if (d_sq < min_d_sq) {
                    min_d_sq = d_sq;
                    min_pair = {points_sorted_by_x[i], points_sorted_by_x[j]};
                }
            }
        }
        return min_pair;
    }

    int mid_idx = n / 2;
    Point mid_point = points_sorted_by_x[mid_idx];

    std::vector<Point> left_half(points_sorted_by_x.begin(), points_sorted_by_x.begin() + mid_idx);
    std::vector<Point> right_half(points_sorted_by_x.begin() + mid_idx, points_sorted_by_x.end());

    auto left_pair = closest_pair_recursive(left_half);
    auto right_pair = closest_pair_recursive(right_half);

    double d_left_sq = distance_sq(left_pair.first, left_pair.second);
    double d_right_sq = distance_sq(right_pair.first, right_pair.second);

    double min_d_sq;
    std::pair<Point, Point> min_pair;
    if(d_left_sq < d_right_sq) {
        min_d_sq = d_left_sq;
        min_pair = left_pair;
    } else {
        min_d_sq = d_right_sq;
        min_pair = right_pair;
    }
    double min_d = std::sqrt(min_d_sq);

    // Check points in the strip
    std::vector<Point> strip;
    for (const auto& p : points_sorted_by_x) {
        if (std::abs(p.x - mid_point.x) < min_d) {
            strip.push_back(p);
        }
    }

    std::sort(strip.begin(), strip.end(), [](Point a, Point b){ return a.y < b.y; });

    for (size_t i = 0; i < strip.size(); ++i) {
        for (size_t j = i + 1; j < strip.size() && (strip[j].y - strip[i].y) < min_d; ++j) {
            double d_sq = distance_sq(strip[i], strip[j]);
            if (d_sq < min_d_sq) {
                min_d_sq = d_sq;
                min_d = std::sqrt(min_d_sq);
                min_pair = {strip[i], strip[j]};
            }
        }
    }
    return min_pair;
}

// Closest pair of points using divide-and-conquer (O(n log n))
std::pair<Point, Point> closest_pair(std::vector<Point>& points_sorted_by_x) {
     return closest_pair_recursive(points_sorted_by_x);
}

int main() {
    std::string filename = "..\\input.txt";

    std::cout << "Reading data from file: " << filename << std::endl << std::endl;

    auto points = read_points_from_file(filename);

    if (points.size() < 2) {
        std::cerr << "Error: at least 2 points are required for the algorithms to work." << std::endl;
        return 1;
    }

    auto points_for_closest_pair = points;

    // Task 1: Convex hull
    auto hull = convex_hull(points);
    std::cout << "Otoczka: ";
    for (size_t i = 0; i < hull.size(); ++i) {
        std::cout << "(" << hull[i].x << ", " << hull[i].y << ")"
                  << (i == hull.size() - 1 ? "" : ", ");
    }
    std::cout << std::endl;

    // Task 2: Minimum width (closest parallel lines)
    double min_width = rotating_calipers(hull);
    std::cout << "Proste: d=" << std::fixed << std::setprecision(4) << min_width << std::endl;

    // Task 3: Closest pair of points
    std::sort(points_for_closest_pair.begin(), points_for_closest_pair.end(), [](Point a, Point b) {
        return a.x < b.x || (a.x == b.x && a.y < b.y);
    });
    auto pair = closest_pair(points_for_closest_pair);
    double min_dist = distance(pair.first, pair.second);

    std::cout << "Najblizsze Punkty: [(" << pair.first.x << ", " << pair.first.y << "), ("
              << pair.second.x << ", " << pair.second.y << ")] d="
              << std::fixed << std::setprecision(3) << min_dist << std::endl;

    return 0;
}