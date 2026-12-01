#include <fep_kinematics/FEPKinematics.h>
#include "JointNullspace.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace fep {
namespace {

using Path = std::vector<Joints>;

struct Motion {
    double step = 0;
    double bend = 0;
};

Motion peaks(const Path& path) {
    Motion result;
    Joints previous = Joints::Zero();
    for (std::size_t i = 1; i < path.size(); ++i) {
        const Joints step = path[i] - path[i-1];
        result.step = std::max(result.step, step.lpNorm<Eigen::Infinity>());
        if (i > 1)
            result.bend = std::max(result.bend, (step-previous).lpNorm<Eigen::Infinity>());
        previous = step;
    }
    return result;
}

// Bound a single joint-space step without choosing an IK branch. Joint j's
// tool lever arm is at most |a_j| plus the lengths of all downstream links.
// Its own axial offset d_j contributes no lever arm about its rotation axis.
bool stepsFit(const std::vector<Pose>& targets, const Pose& first, const Joints& start,
              const FEPParameters& model, double maxStep) {
    constexpr double pi = 3.14159265358979323846;
    constexpr double eps = std::numeric_limits<double>::epsilon();
    double distance = 0, angle = 0;
    double downstream = model.tip.translation().norm();
    for (int j = 6; j >= 0; --j) {
        const auto& row = model.joints[j];
        const double range = std::min(maxStep,row.upper-row.lower);
        const double magnitude = std::min(std::abs(start[j])+targets.size()*maxStep,
                                         std::max(std::abs(row.lower),std::abs(row.upper)));
        const double swing = std::min(pi,range+4*eps*(std::abs(row.theta)+magnitude));
        distance += 2*std::sin(.5*swing)*(std::abs(row.a)+downstream);
        angle += swing;
        downstream += std::hypot(row.a,row.d);
    }
    // Two accepted poses may each be 1e-5 from their targets. Include
    // positional roundoff and the permitted rotation-matrix orthogonality error.
    const double translationBound = distance+2e-5+64*eps*(1+downstream+model.base.translation().norm());
    const double rotationBound = std::sqrt(8.)*std::sin(.5*std::min(pi,angle+2e-5))+2e-8;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        const Pose& previous = i ? targets[i-1] : first;
        if ((targets[i].translation()-previous.translation()).norm() > translationBound ||
            (angle < pi && (targets[i].linear()-previous.linear()).norm() > rotationBound)) return false;
    }
    return true;
}

// An eighth-power objective makes a large isolated step or change of step
// matter more than many small ones. Both terms are scaled once at initialization.
void accumulateCost(double& total, const Path& path, std::size_t i, const Motion& scale) {
    const Joints step = path[i] - path[i-1];
    total += (step/scale.step).array().square().square().square().sum();
    if (i > 1) {
        const Joints bend = step - (path[i-1]-path[i-2]);
        total += (bend/scale.bend).array().square().square().square().sum();
    }
}

template<int Order>
void addDifference(const Path& path, const Path& tangent, Eigen::Index i, double unit,
                   std::vector<std::array<double,3>>& band, Eigen::VectorXd& rhs) {
    Joints residual;
    if constexpr (Order == 1) residual = path[i]-path[i-1];
    else residual = (path[i]-2*path[i-1])+path[i-2];
    residual /= unit;
    const Joints weights = residual.array().cube().square()+1e-6;
    const std::array<double,3> factor{1/unit,(Order == 1 ? -1. : -2.)/unit,1/unit};
    for (int k = 0; k <= Order && i > k; ++k) {
        const Joints column = factor[k]*tangent[i-k];
        const Joints weighted = column.cwiseProduct(weights);
        rhs[i-k-1] -= weighted.dot(residual);
        for (int j = k; j <= Order && i > j; ++j)
            band[i-k-1][j-k] += factor[j]*weighted.dot(tangent[i-j]);
    }
}

// Each waypoint has one local redundancy coordinate u_i. Build the
// linearized weighted least-squares rows for Dq and D²q in these coordinates.
// Only adjacent triples interact, so the normal matrix is pentadiagonal.
Eigen::VectorXd pathStep(const Path& path, const Path& tangent, const Motion& scale) {
    const Eigen::Index n = static_cast<Eigen::Index>(path.size())-1;
    // band[i][d] stores A(i,i-d). The small diagonal prior keeps rows
    // without a usable null-space direction positive definite.
    std::vector<std::array<double,3>> band(n,{1e-5,0,0});
    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(n);
    for (Eigen::Index i = 1; i <= n; ++i) {
        addDifference<1>(path,tangent,i,scale.step,band,rhs);
        if (i >= 2) addDifference<2>(path,tangent,i,scale.bend,band,rhs);
    }
    // In-place LDL^T with bandwidth two. No fill beyond those two
    // subdiagonals occurs; combine the forward substitution with factoring.
    for (Eigen::Index i = 0; i < n; ++i) {
        auto& row = band[i];
        if (i >= 2) {
            const double a2 = row[2];
            row[2] /= band[i-2][0];
            row[1] -= a2*band[i-1][1];
            row[0] -= a2*row[2];
            rhs[i] -= row[2]*rhs[i-2];
        }
        if (i >= 1) {
            const double a1 = row[1];
            row[1] /= band[i-1][0];
            row[0] -= a1*row[1];
            rhs[i] -= row[1]*rhs[i-1];
        }
        if (!(row[0] > 0) || !std::isfinite(row[0])) return Eigen::VectorXd::Zero(n);
    }
    for (Eigen::Index i = n; i-- > 0;) {
        rhs[i] /= band[i][0];
        if (i+1 < n) rhs[i] -= band[i+1][1]*rhs[i+1];
        if (i+2 < n) rhs[i] -= band[i+2][2]*rhs[i+2];
    }
    return rhs;
}

} // namespace

std::optional<std::vector<Joints>> FEPKinematics::solvePath(const std::vector<Pose>& targets,
                                                             const Joints& start, double maxStep) const {
    if (!start.allFinite() || (start.array() < lower_.array()).any() ||
        (start.array() > upper_.array()).any() || !(maxStep >= 0)) return {};
    if (targets.empty()) return Path{};
    if (!inWorkspace(targets.back())) return {};
    const Pose initial = forward(start);
    // Holding the starting joints is already optimal when every waypoint is
    // within tolerance. Check repeated copies of the same pose only once.
    const auto still = [&](const Pose& target) { return inWorkspace(target) && matchesPose(target,initial); };
    if ((targets.front().translation()-initial.translation()).norm() <= 1e-5 &&
        still(targets.front()) && std::all_of(targets.begin()+1,targets.end(),[&](const Pose& target) {
            return target.matrix() == targets.front().matrix() || still(target);
        })) return Path(targets.size(),start);
    if (maxStep == 0) return {};
    if (std::isfinite(maxStep) && !stepsFit(targets,initial,start,parameters_,maxStep)) return {};
    // At waypoint i each axis can have moved at most i*maxStep from start,
    // regardless of how later smoothing redistributes the redundant motion.
    for (std::size_t i = targets.size(); i > 0; --i) {
        if ((i < targets.size() && !inWorkspace(targets[i-1])) ||
            !withinWristReach(targets[i-1],start,i*maxStep,false))
            return {};
    }
    const double travel = targets.size()*maxStep;
    const Joints lo = lower_.cwiseMax((start.array()-travel).matrix());
    const Joints hi = upper_.cwiseMin((start.array()+travel).matrix());
    if (!withinWristLimits(targets.back(),lo,hi)) return {};
    if (std::isfinite(maxStep)) {
        if (auto cycle = retraceBoundedPath(targets,start,maxStep,initial,true)) return cycle;
        if (!withinShoulderSteps(targets,initial,start,maxStep)) return {};
    }
    Path reference;
    auto path = smoothWaypoints(targets,start,maxStep,&reference);
    if (path || !std::isfinite(maxStep)) return path;
    return recoverBoundedPath(targets,start,maxStep,reference);
}

std::optional<std::vector<Joints>> FEPKinematics::smoothWaypoints(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, Path* reference) const {
    using Jacobian = Eigen::Matrix<double,6,7>;
    std::vector<Jacobian> jacobians;
    jacobians.reserve(targets.size());
    Path path{start};
    path.reserve(targets.size()+1);
    for (const Pose& target : targets) {
        auto& jacobian = jacobians.emplace_back();
        auto next = iterateTask<6>(target,path.back(),lower_,upper_,defaultIKIterations,&jacobian);
        if (!next) {
            next = solvePose(target,path.back());
            if (!next) return {};
            evaluate(*next,&jacobian);
        }
        path.push_back(*next);
    }
    Path best(path.begin()+1,path.end());
    const Motion baseline = peaks(path);
    if (baseline.step == 0) return best;
    const Motion scale{std::max(1e-5, baseline.step),
                       std::max({1e-5, baseline.bend, 0.05*baseline.step})};
    double currentCost = 0;
    for (std::size_t i = 1; i < path.size(); ++i) accumulateCost(currentCost,path,i,scale);
    double bestScore = baseline.step/scale.step + baseline.bend/scale.bend;
    bool bestFeasible = baseline.step <= maxStep;
    double smallestStep = baseline.step;
    Path tangent(path.size(), Joints::Zero());
    Path candidate(path.size());
    candidate.front() = start;
    for (int iteration = 0; iteration < 45 && path.size() >= 2 && currentCost > 1e-18; ++iteration) {
        for (std::size_t i = 1; i < path.size(); ++i) {
            // A completed trial left its final projected Jacobian at every waypoint.
            tangent[i] = detail::poseNullDirection(jacobians[i-1]);
        }
        const Eigen::VectorXd update = pathStep(path, tangent, scale);
        const double largest = update.lpNorm<Eigen::Infinity>();
        if (!update.allFinite() || largest < 1e-8) break;
        double alpha = std::min(1.0, 0.15/largest);
        bool accepted = false;
        const double threshold = currentCost*(1.0-1e-9);
        for (int trial = 0; trial < 12; ++trial, alpha *= 0.5) {
            double value = 0;
            std::size_t i = 1;
            for (; i < path.size(); ++i) {
                Joints predicted = path[i] + (alpha*update[i-1])*tangent[i];
                auto q = iterateTask<6>(targets[i-1],predicted,lower_,upper_,defaultIKIterations,&jacobians[i-1]);
                if (!q) break;
                candidate[i] = *q;
                accumulateCost(value,candidate,i,scale);
                // Later step and bend contributions are nonnegative.
                if (!(value < threshold)) break;
            }
            if (i < path.size()) continue;
            path.swap(candidate);
            currentCost = value;
            const Motion motion = peaks(path);
            const double score = motion.step/scale.step + motion.bend/scale.bend;
            const bool feasible = motion.step <= maxStep;
            if (feasible && (!bestFeasible || (motion.step <= baseline.step &&
                        motion.bend <= baseline.bend && score < bestScore))) {
                std::copy(path.begin()+1,path.end(),best.begin());
                bestScore = score;
                bestFeasible = true;
            } else if (reference && !bestFeasible && motion.step < smallestStep) {
                // Preserve a complete pose-valid guide for bounded recovery.
                smallestStep = motion.step;
                std::copy(path.begin()+1,path.end(),best.begin());
            }
            accepted = true;
            break;
        }
        if (!accepted) break;
    }
    if (!bestFeasible) {
        if (reference) *reference = std::move(best);
        return {};
    }
    return best;
}

} // namespace fep
