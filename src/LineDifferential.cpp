#include "LineDifferential.h"
#include "JointNullspace.h"
#include <Eigen/Cholesky>
#include <algorithm>
#include <cmath>
#include <limits>

namespace fep::detail {
namespace {
// Minimize max_j |step_j + z * direction_j| along one null-space direction.
// At the optimum, every joint's admissible interval for z must intersect.
// In one dimension this is equivalent to checking every pair of intervals.
double minimaxOffset(const Joints& step, const Joints& direction) {
    double peak = 0;
    for (int i = 0; i < 7; ++i) for (int j = 0; j < i; ++j) {
        const double scale = std::abs(direction[i])+std::abs(direction[j]);
        if (scale > 1e-12)
            peak = std::max(peak,std::abs(direction[i]*step[j]-direction[j]*step[i])/scale);
    }
    double lo = -std::numeric_limits<double>::infinity(), hi = -lo;
    for (int i = 0; i < 7; ++i) {
        if (std::abs(direction[i]) <= 1e-12) continue;
        const double a = (-peak-step[i])/direction[i], b = (peak-step[i])/direction[i];
        lo = std::max(lo,std::min(a,b));
        hi = std::min(hi,std::max(a,b));
    }
    return std::clamp(0.0,lo,std::max(lo,hi));
}

} // namespace

Joints poseMinimaxStep(const Jacobian& jacobian, const Pose& actual, const Pose& target) {
    Eigen::Matrix<double,6,1> error;
    const Eigen::AngleAxisd rotation(target.linear()*actual.linear().transpose());
    error << target.translation()-actual.translation(), rotation.angle()*rotation.axis();
    Eigen::Matrix<double,6,6> normal = jacobian*jacobian.transpose();
    normal.diagonal().array() += 1e-6;
    Joints step = jacobian.transpose()*normal.ldlt().solve(error);
    const Joints direction = poseNullDirection(jacobian);
    step += minimaxOffset(step,direction)*direction;
    const double peak = step.lpNorm<Eigen::Infinity>();
    if (peak > .2) step *= .2/peak;
    return step;
}

std::optional<Joints> positionBoxStep(const Eigen::Matrix<double,3,7>& jacobian,
        const Eigen::Vector3d& translation, const Joints& lower, const Joints& upper) {
    const Joints center = .5*(lower+upper), radius = .5*(upper-lower);
    const Eigen::Vector3d offset = jacobian*center;
    double scale = std::numeric_limits<double>::infinity();
    Eigen::Vector3d facetNormal;
    Joints coefficients;
    // J maps the joint box to a 3D zonotope. Every facet is parallel to
    // two columns. Find the first supporting plane hit by the translation ray.
    for (int i = 0; i < 7; ++i) for (int j = 0; j < i; ++j) {
        Eigen::Vector3d normal = jacobian.col(i).cross(jacobian.col(j));
        const double dot = normal.dot(translation);
        if (std::abs(dot) <= 1e-15) continue;
        if (dot < 0) normal = -normal;
        const Joints projection = jacobian.transpose()*normal;
        const double support = normal.dot(offset)+radius.dot(projection.cwiseAbs());
        const double candidate = support/std::abs(dot);
        if (candidate < scale) {
            scale = candidate;
            facetNormal = normal;
            coefficients = projection;
        }
    }
    if (!std::isfinite(scale) || scale <= 1e-8) return {};

    // Joints with a component along this normal are fixed at a box face.
    // The remaining columns lie in the plane. Fit the residual there and
    // freeze any joint that reaches a bound before the full increment.
    Joints step = center;
    auto active = jacobian;
    const double threshold = 1e-9*coefficients.cwiseAbs().maxCoeff();
    for (int i = 0; i < 7; ++i) {
        if (std::abs(coefficients[i]) <= threshold) continue;
        step[i] += std::copysign(radius[i],coefficients[i]);
        active.col(i).setZero();
    }
    facetNormal.normalize();
    for (int pass = 0; pass <= 7; ++pass) {
        const Eigen::Vector3d residual = scale*translation-jacobian*step;
        if (residual.norm() < 1e-8) return step/std::max(1.0,scale);
        Eigen::Matrix3d normal = active*active.transpose()+facetNormal*facetNormal.transpose();
        normal.diagonal().array() += 1e-12;
        const Joints delta = active.transpose()*normal.ldlt().solve(residual);
        double fraction = 1;
        int hit = -1;
        for (int i = 0; i < 7; ++i) {
            double allowed = 1;
            if (delta[i] > 1e-12) allowed = (upper[i]-step[i])/delta[i];
            if (delta[i] < -1e-12) allowed = (lower[i]-step[i])/delta[i];
            if (allowed < fraction) { fraction = std::max(0.0,allowed); hit = i; }
        }
        step += fraction*delta;
        if (hit >= 0) active.col(hit).setZero();
    }
    return {};
}

} // namespace fep::detail
