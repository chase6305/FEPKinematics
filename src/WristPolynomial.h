#pragma once

#include <algorithm>
#include <array>
#include <cmath>

namespace fep::detail::wrist {

// Isolate all real roots on [-1,1]. The derivative partitions the interval
// into monotone pieces. Testing its roots separately retains tangencies.
using Polynomial = std::array<long double,5>;
struct Roots {
    static constexpr int capacity = 12;
    std::array<long double,capacity> values{};
    int count = 0;
    void add(long double x) {
        if (count < capacity && (!count || std::abs(values[count-1]-x) > 2e-13L))
            values[count++] = x;
    }
};

template<int Degree>
long double evaluate(const Polynomial& p,long double x) {
    long double value = p[Degree];
    for (int i = Degree-1; i >= 0; --i) value = value*x+p[i];
    return value;
}

template<int Degree>
long double bisectRoot(const Polynomial& p,long double lo,long double hi,bool negativeLo) {
    for (int i = 0; i < 52; ++i) {
        const long double mid = .5L*(lo+hi);
        if ((evaluate<Degree>(p,mid) < 0) == negativeLo) lo = mid;
        else hi = mid;
    }
    return .5L*(lo+hi);
}

// On a monotone interval Newton usually contracts the root quickly. Retain
// the sign bracket, including for a shallow crossing close to a critical point.
template<int Degree>
long double bracketRoot(const Polynomial& p, const Polynomial& derivative,
                        long double lo, long double hi, bool negativeLo) {
    long double x = (lo+hi)/2;
    constexpr long double tolerance = 2e-16L;
    for (int i = 0; i < 12; ++i) {
        const long double f = evaluate<Degree>(p,x);
        if (f == 0) return x;
        if ((f < 0) == negativeLo) lo = x;
        else hi = x;
        const long double slope = evaluate<Degree-1>(derivative,x);
        if (slope == 0) break;
        const long double delta = f/slope;
        if (std::abs(delta) <= tolerance) {
            const long double a = std::max(lo,x-tolerance), b = std::min(hi,x+tolerance);
            if ((evaluate<Degree>(p,a)<0) == negativeLo && (evaluate<Degree>(p,b)<0) != negativeLo)
                return x;
        }
        const long double next = x-delta;
        x = next > lo && next < hi ? next : .5L*(lo+hi);
    }
    return bisectRoot<Degree>(p,lo,hi,negativeLo);
}

// The Bernstein coefficients enclose every value on [-1,1]. Discard an
// empty interval only outside the tolerance used to retain tangencies.
template<int Degree>
bool excludesZero(const Polynomial& p) {
    constexpr long double guard = 3e-15L;  // Above the 2e-15 stationary-value tolerance.
    const long double first = evaluate<Degree>(p,-1), last = evaluate<Degree>(p,1);
    if ((first > guard && last > guard) || (first < -guard && last < -guard)) {
        const auto sameSign = [&](long double x) { return first > 0 ? x > guard : x < -guard; };
        if constexpr (Degree == 2) return sameSign(p[0]-p[2]);
        if constexpr (Degree == 3) {
            const auto even = p[0]-p[2]/3, odd = p[1]/3-p[3];
            return sameSign(even-odd) && sameSign(even+odd);
        }
        if constexpr (Degree == 4) {
            const auto even = p[0]-p[4], odd = .5L*(p[1]-p[3]);
            return sameSign(even-odd) && sameSign(even+odd) && sameSign(p[0]-p[2]/3+p[4]);
        }
    }
    return false;
}

// The last linear remainder of P and P' locates a shared root when a
// quartic has a double root. Use it only to predict which isolation method
// to start with. The actual stationary values determine the final method.
inline bool likelyTangency(const Polynomial& p) {
    const double a = p[4], b = p[3], c = p[2], d = p[1], e = p[0];
    // Coefficients of the quadratic pseudo-remainder, up to a common factor.
    const double r2 = 8*a*c-3*b*b, r1 = 12*a*d-2*b*c, r0 = 16*a*e-b*d;
    const double u = 3*b*r2-4*a*r1, v = 2*c*r2-4*a*r0;
    const double linear = v*r2-u*r1, constant = d*r2*r2-u*r0;
    if (std::abs(linear) <= std::abs(constant)) return false;
    const double x = -constant/linear;
    return std::abs((((a*x+b)*x+c)*x+d)*x+e) < 1e-6;
}

struct Bracket {
    long double lo, hi;
    bool negativeLo;
    int output;
};

// Interleave independent crossings so the CPU can evaluate the next
// polynomial while the previous bracket is waiting for its midpoint.
template<int Degree, int Count>
void bisectTogether(const Polynomial& p, Bracket* brackets) {
    for (int round = 0; round < 52; ++round) {
        for (int i = 0; i < Count; ++i) {
            auto& bracket = brackets[i];
            const long double mid = .5L*(bracket.lo+bracket.hi);
            if ((evaluate<Degree>(p,mid) < 0) == bracket.negativeLo) bracket.lo = mid;
            else bracket.hi = mid;
        }
    }
}

template<int Degree>
Roots realRoots(Polynomial p, bool bisect = false, bool fullPencil = Degree == 4);

template<int Degree,class Crossing,class Point>
void visitIntervals(const Polynomial& p, const Roots& critical, Crossing crossing, Point point) {
    long double left = -1, fl = evaluate<Degree>(p,left);
    if (std::abs(fl) < 2e-15L) point(left);
    for (int i = 0; i <= critical.count; ++i) {
        const long double right = i == critical.count ? 1 : critical.values[i];
        const long double fr = evaluate<Degree>(p,right);
        if ((fl < 0 && fr > 0) || (fl > 0 && fr < 0)) crossing(left,right,fl < 0);
        if (std::abs(fr) < 2e-15L) point(right);
        left = right;
        fl = fr;
    }
}

template<int Degree>
Roots bisectedRoots(const Polynomial& p, const Roots& critical) {
    // Keep crossings and near-zero endpoints in chart order while bisecting
    // independent crossings together. Only the final pass deduplicates roots.
    std::array<long double,2*Roots::capacity+3> candidates;
    std::array<Bracket,Roots::capacity+1> brackets;
    int count = 0, crossings = 0;
    visitIntervals<Degree>(p,critical,
        [&](long double lo,long double hi,bool negative) { brackets[crossings++] = {lo,hi,negative,count++}; },
        [&](long double x) { candidates[count++] = x; });
    if (crossings) {
        int i = 0;
        for (; i+4 <= crossings; i += 4) bisectTogether<Degree,4>(p,&brackets[i]);
        switch (crossings-i) {
        case 3: bisectTogether<Degree,3>(p,&brackets[i]); break;
        case 2: bisectTogether<Degree,2>(p,&brackets[i]); break;
        case 1: bisectTogether<Degree,1>(p,&brackets[i]); break;
        }
        for (int j = 0; j < crossings; ++j) {
            const auto& b = brackets[j];
            candidates[b.output] = .5L*(b.lo+b.hi);
        }
    }
    Roots result;
    for (int i = 0; i < count; ++i) result.add(candidates[i]);
    return result;
}

template<int Degree>
Roots isolate(const Polynomial& p, bool bisect, bool fullPencil) {
    if (excludesZero<Degree>(p)) return {};
    Polynomial derivative{};
    for (int i = 1; i <= Degree; ++i) derivative[i-1] = i*p[i];
    const bool predictBisection = Degree == 4 && fullPencil && !bisect && likelyTangency(p);
    auto critical = realRoots<Degree-1>(derivative,bisect || predictBisection);
    if (fullPencil && !bisect) {
        // At a nearly straight elbow, a last-bit error in the wrist phase
        // can change the recovered joint branch. Bisect the entire derivative tree.
        const auto stationaryResidual = [&](const Roots& roots) {
            long double smallest = 1;
            for (int i = 0; i < roots.count; ++i)
                smallest = std::min(smallest,std::abs(evaluate<Degree>(p,roots.values[i])));
            return smallest;
        };
        constexpr long double threshold = 1e-6L;
        bool usedBisection = predictBisection;
        long double nearest = stationaryResidual(critical);
        if (usedBisection && std::abs(nearest-threshold) < 1e-13L) {
            // Close to the switch, both derivative trees can round the
            // stationary value to opposite sides. Use the normal tree to decide.
            critical = realRoots<Degree-1>(derivative);
            usedBisection = false;
            nearest = stationaryResidual(critical);
        }
        bisect = nearest < threshold;
        if (bisect != usedBisection) critical = realRoots<Degree-1>(derivative,bisect);
    }
    if (bisect) return bisectedRoots<Degree>(p,critical);
    Roots result;
    visitIntervals<Degree>(p,critical,
        [&](long double lo,long double hi,bool negative) {
            result.add(bracketRoot<Degree>(p,derivative,lo,hi,negative));
        },
        [&](long double x) { result.add(x); });
    return result;
}

template<int Degree>
Roots realRoots(Polynomial p, bool bisect, bool fullPencil) {
    long double scale = 0;
    for (int i = 0; i <= Degree; ++i) scale = std::max(scale,std::abs(p[i]));
    if (!scale) return {};
    for (int i = 0; i <= Degree; ++i) p[i] /= scale;
    if constexpr (Degree == 1) {
        Roots result;
        if (std::abs(p[1]) >= 1e-19L) {
            const long double x = -p[0]/p[1];
            if (std::abs(x) <= 1+1e-15L) result.add(std::clamp(x,-1.L,1.L));
        }
        return result;
    } else {
        if (std::abs(p[Degree]) < 1e-19L) return realRoots<Degree-1>(p,bisect,fullPencil);
        return isolate<Degree>(p,bisect,fullPencil);
    }
}

} // namespace fep::detail::wrist
