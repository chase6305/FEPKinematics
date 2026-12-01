#pragma once

#include <fep_kinematics/FEPKinematics.h>
#include <algorithm>
#include <array>
#include <cmath>

namespace fep::detail {

// One scalar locates a posture on the linearized self-motion of a 7R arm.
struct RedundancyInterval {
    double lo, hi;

    // Intersect with lower <= slope * coordinate <= upper.
    bool intersect(double slope, double lower, double upper) {
        if (std::abs(slope) < 1e-13) return lower <= 1e-13 && upper >= -1e-13;
        const double a = lower/slope, b = upper/slope;
        lo = std::max(lo,std::min(a,b));
        hi = std::min(hi,std::max(a,b));
        return lo <= hi;
    }
};

// For adjacent posture lines, each joint requires
// |delta + nextAxis*v - previousAxis*u| <= step. Eliminate u by requiring
// every lower bound on u to lie below every upper bound. This propagates a
// continuous interval for v, including solutions between sampled postures.
inline bool advanceRedundancy(RedundancyInterval previous, RedundancyInterval& next,
        const Joints& previousAxis, const Joints& nextAxis, const Joints& delta, double step) {
    struct Bounds { double slope, lower, upper, divisor; };
    std::array<Bounds,8> bounds;
    bounds[0] = {0,previous.lo,previous.hi,1};
    int count = 1;
    for (int j = 0; j < 7; ++j) {
        const double a = previousAxis[j];
        if (std::abs(a) < 1e-12) {
            const double travel = step+std::abs(a)*std::max(std::abs(previous.lo),std::abs(previous.hi));
            if (!next.intersect(nextAxis[j],-travel-delta[j],travel-delta[j])) return false;
        } else {
            const double sign = std::copysign(1.,a);
            bounds[count++] = {sign*nextAxis[j],sign*delta[j]-step,sign*delta[j]+step,std::abs(a)};
        }
    }
    // Each pair supplies both sides of the same inequality in v.
    for (int i = 0; i < count; ++i) for (int j = i+1; j < count; ++j) {
        const auto& a = bounds[i];
        const auto& b = bounds[j];
        const double slope = a.slope*b.divisor-b.slope*a.divisor;
        const double lower = b.lower*a.divisor-a.upper*b.divisor-1e-14;
        const double upper = b.upper*a.divisor-a.lower*b.divisor+1e-14;
        if (slope > 1e-14) {
            next.lo = std::max(next.lo,lower/slope);
            next.hi = std::min(next.hi,upper/slope);
        } else if (slope < -1e-14) {
            next.lo = std::max(next.lo,upper/slope);
            next.hi = std::min(next.hi,lower/slope);
        } else if (lower > 1e-13 || upper < -1e-13) return false;
        if (next.lo > next.hi) return false;
    }
    return true;
}

} // namespace fep::detail
