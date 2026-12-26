#pragma once
#include <cmath>

// Gravity 08, Section 4. Each pair is a lower and upper endpoint.
namespace third {
constexpr double box[] = {.0120, .0139, .262, .264, .329, .3465, .98, 1.006};
// Stop inside the decimal box. Verify a superset in central.cpp.
inline double endpoint(int i, bool outer) {
    return std::nextafter(box[i], bool(i % 2) == outer ? INFINITY : -INFINITY);
}
constexpr double j0 = .6, m1 = .5, c1 = .2595, kappa_hat = .031;
constexpr double apex_lo = .27073365128, apex_hi = .27073365134;
constexpr double margin_limit = .03;
}
