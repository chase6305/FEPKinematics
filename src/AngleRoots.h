#pragma once

#include <algorithm>
#include <cmath>

namespace fep::detail {

struct AngleRoots {
    AngleRoots() = default;
    AngleRoots(double a) : angles{a, 0}, count(1) {}
    AngleRoots(double a, double b) : angles{a, b}, count(2) {}
    const double* begin() const { return angles; }
    const double* end() const { return angles+count; }
private:
    double angles[2]{};
    int count = 0;
};

template<class Scalar>
AngleRoots cosineRoots(Scalar phase, Scalar radius, Scalar rhs, Scalar tol, double freeAngle) {
    if (radius <= tol) {
        if (std::abs(rhs) <= tol) return {freeAngle};
        return {};
    }
    if (std::abs(rhs) > radius+tol) return {};
    const Scalar delta = std::acos(std::clamp(rhs/radius,Scalar(-1),Scalar(1)));
    const double first = static_cast<double>(phase+delta);
    if (delta == 0 || static_cast<double>(delta) == 3.14159265358979323846) return {first};
    return {first,static_cast<double>(phase-delta)};
}

template<class Scalar>
AngleRoots sinusoidRoots(Scalar c, Scalar s, Scalar rhs, Scalar tol, double freeAngle) {
    return cosineRoots(std::atan2(s,c),std::hypot(c,s),rhs,tol,freeAngle);
}

} // namespace fep::detail
