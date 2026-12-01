#include <fep_kinematics/FEPKinematics.h>
#include <Eigen/Cholesky>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fep {
namespace {

using Error = Eigen::Matrix<double, 6, 1>;
using Jacobian = Eigen::Matrix<double, 6, 7>;
constexpr double kTolerance = 1e-5;
constexpr double kPi = 3.14159265358979323846;

bool converged(const Error& error) {
    return error.head<3>().norm() <= kTolerance && error.tail<3>().norm() <= kTolerance;
}

bool converged(const Eigen::Vector3d& error) {
    return error.norm() <= kTolerance;
}

int sign(double value) { return value >= 0 ? 1 : -1; }

double distanceSquared(const Joints& lhs, const Joints& rhs) {
    double cost = 0;
    for (int i = 0; i < 7; ++i) {
        const double delta = std::remainder(lhs[i] - rhs[i], 2 * kPi);
        cost += delta * delta;
    }
    return cost;
}

double radicalInverse(int index, int base) {
    double value = 0, place = 1.0/base;
    while (index) {
        value += (index%base)*place;
        index /= base;
        place /= base;
    }
    return value;
}

template<int Rows>
Joints dampedStep(const Jacobian& fullJacobian, const Eigen::Matrix<double,Rows,1>& error,
                  const Joints& q, const Joints& lower, const Joints& upper, double damping) {
    // The active set can change after a damping retry. Keep the Jacobian
    // of the accepted configuration intact while suppressing outward columns.
    Eigen::Matrix<double,Rows,7> jacobian = fullJacobian.topRows<Rows>();
    Joints step;
    for (int pass = 0; pass <= 7; ++pass) {
        Eigen::Matrix<double,Rows,Rows> normal = jacobian * jacobian.transpose();
        normal.diagonal().array() += damping * damping;
        const Eigen::Matrix<double,Rows,1> correction = normal.ldlt().solve(error);
        step.noalias() = jacobian.transpose()*correction;
        bool removed = false;
        for (int i = 0; i < 7; ++i) {
            if ((q[i] <= lower[i] && step[i] < 0) || (q[i] >= upper[i] && step[i] > 0)) {
                jacobian.col(i).setZero();
                removed = true;
            }
        }
        if (!removed) break;
    }
    return step;
}

} // namespace

bool isRigidPose(const Pose& pose) {
    const auto r = pose.linear();
    return pose.matrix().allFinite() &&
           (pose.matrix().row(3) - Eigen::RowVector4d(0, 0, 0, 1)).norm() <= 1e-9 &&
           (r.transpose() * r - Eigen::Matrix3d::Identity()).norm() <= 1e-8 &&
           std::abs(r.determinant() - 1.0) <= 1e-8;
}

FEPKinematics::FEPKinematics(FEPParameters parameters) : parameters_(std::move(parameters)) {
    if (!isRigidPose(parameters_.base) || !isRigidPose(parameters_.tip))
        throw std::invalid_argument("base and tip must be rigid transforms");
    reach_ = parameters_.tip.translation().norm();
    for (int i = 0; i < 7; ++i) {
        const auto& j = parameters_.joints[i];
        const bool continuous = j.lower == -std::numeric_limits<double>::infinity() &&
                                j.upper == std::numeric_limits<double>::infinity();
        if (!std::isfinite(j.theta) || !std::isfinite(j.alpha) ||
            !std::isfinite(j.d) || !std::isfinite(j.a) ||
            (!continuous && !(std::isfinite(j.lower) && std::isfinite(j.upper) && j.lower <= j.upper)))
            throw std::invalid_argument("invalid DH row or joint limits");
        twists_[i] = {std::cos(j.alpha), std::sin(j.alpha)};
        lower_[i] = j.lower;
        upper_[i] = j.upper;
        reach_ += std::hypot(j.a, j.d);
    }
    prepareAnalytical();
}

Joints FEPKinematics::defaultSeed() const {
    Joints q;
    for (int i = 0; i < 7; ++i)
        q[i] = std::isfinite(lower_[i]) ? 0.5 * lower_[i] + 0.5 * upper_[i] : 0.0;
    return q;
}

Pose FEPKinematics::evaluate(const Joints& q, Jacobian* jacobian) const {
    Pose pose = parameters_.base;
    for (int i = 0; i < 7; ++i) {
        if (jacobian) {
            jacobian->col(i).head<3>() = pose.translation();
            jacobian->col(i).tail<3>() = pose.linear().col(2);
        }
        const auto& j = parameters_.joints[i];
        // Standard DH has only two rotations. Form their columns directly.
        const double angle = q[i] + j.theta;
        const double c = std::cos(angle), s = std::sin(angle);
        const Eigen::Vector3d x = c*pose.linear().col(0) + s*pose.linear().col(1);
        const Eigen::Vector3d y = -s*pose.linear().col(0) + c*pose.linear().col(1);
        const Eigen::Vector3d z = pose.linear().col(2);
        pose.translation() += j.a*x + j.d*z;
        const auto [ca, sa] = twists_[i];
        pose.linear().col(0) = x;
        pose.linear().col(1) = ca*y + sa*z;
        pose.linear().col(2) = ca*z - sa*y;
    }
    pose = pose * parameters_.tip;
    if (jacobian) {
        for (int i = 0; i < 7; ++i) {
            auto column = jacobian->col(i);
            column.head<3>() = column.tail<3>().cross(pose.translation() - column.head<3>()).eval();
        }
    }
    return pose;
}

Pose FEPKinematics::forward(const Joints& joints) const {
    if (!joints.allFinite()) throw std::invalid_argument("non-finite joint angle");
    return evaluate(joints, nullptr);
}

Error FEPKinematics::poseError(const Pose& target, const Pose& actual) {
    const Eigen::AngleAxisd rotation(target.linear() * actual.linear().transpose());
    Error error;
    error.head<3>() = target.translation() - actual.translation();
    error.tail<3>() = rotation.angle() * rotation.axis();
    return error;
}

bool FEPKinematics::matchesPose(const Pose& target, const Pose& actual) {
    return converged(poseError(target,actual));
}

Configuration FEPKinematics::configuration(const Joints& joints) {
    if (!joints.allFinite()) throw std::invalid_argument("non-finite joint angle");
    return {sign(joints[1]), sign(joints[3]), sign(joints[5]), joints[6]};
}

bool FEPKinematics::inWorkspace(const Pose& target) const {
    return isRigidPose(target) && inPositionWorkspace(target.translation());
}

bool FEPKinematics::inPositionWorkspace(const Eigen::Vector3d& target) const {
    if (!target.allFinite() || (target-parameters_.base.translation()).norm() > reach_+kTolerance)
        return false;
    return !analytical_ || (target-analytical_->shoulder).norm() <=
        analytical_->armLengths.y()+analytical_->maxWristToTip+2*kTolerance;
}

std::optional<Joints> FEPKinematics::iterate(const Pose& target, Joints q,
                                             const Joints& lower, const Joints& upper) const {
    return iterateTask<6>(target, q, lower, upper);
}

std::optional<Joints> FEPKinematics::solvePosition(const Eigen::Vector3d& target, const Joints& seed) const {
    if (!seed.allFinite() || !inPositionWorkspace(target)) return {};
    Pose goal = Pose::Identity();
    goal.translation() = target;
    if (auto q = iterateTask<3>(goal, seed, lower_, upper_, 24)) return q;

    // A distant initial posture can stall at a limit or a singularity. Aim
    // the first axis towards the target from a few different arm postures.
    const Eigen::Vector3d axis = parameters_.base.linear().col(2);
    const Eigen::Vector3d to = target-parameters_.base.translation();
    const Joints middle = defaultSeed();
    constexpr int primes[] = {2, 3, 5, 7, 11, 13, 17};
    for (int attempt = 0; attempt < 12; ++attempt) {
        Joints trial = middle;
        for (int j = 0; j < 7; ++j) {
            if (!std::isfinite(lower_[j])) trial[j] = seed[j];
            if (!attempt) continue;
            const double h = radicalInverse(attempt, primes[j]);
            if (std::isfinite(lower_[j])) {
                // Widen the final four starts towards the stops for corner targets.
                const double border = attempt < 8 ? .1 : .025;
                const double fraction = border+(1-2*border)*h;
                trial[j] = (1-fraction)*lower_[j]+fraction*upper_[j];
            } else trial[j] += (2*h-1)*kPi;
        }
        const Eigen::Vector3d from = forward(trial).translation()-parameters_.base.translation();
        const double x = from.dot(to)-axis.dot(from)*axis.dot(to);
        const double y = axis.dot(from.cross(to));
        if (std::hypot(x,y) > 1e-12) {
            double a = trial[0]+std::atan2(y, x);
            if (a < lower_[0] && a+2*kPi <= upper_[0]) a += 2*kPi;
            if (a > upper_[0] && a-2*kPi >= lower_[0]) a -= 2*kPi;
            trial[0] = std::clamp(a, lower_[0], upper_[0]);
        }
        if (auto q = iterateTask<3>(goal, trial, lower_, upper_, 32)) {
            for (int j = 0; j < 7; ++j) {
                const double center = std::clamp(seed[j], lower_[j], upper_[j]);
                double near = center + std::remainder((*q)[j]-center, 2*kPi);
                if (near < lower_[j]) near += 2*kPi;
                if (near > upper_[j]) near -= 2*kPi;
                if (near >= lower_[j] && near <= upper_[j]) (*q)[j] = near;
            }
            return q;
        }
    }
    return iterateTask<3>(goal, seed, lower_, upper_);
}

template<int TaskRows>
std::optional<Joints> FEPKinematics::iterateTask(const Pose& target, Joints q,
        const Joints& lower, const Joints& upper, int maxIterations, Jacobian* acceptedJacobian, Joints* closest) const {
    using TaskError = Eigen::Matrix<double, TaskRows, 1>;
    const auto taskError = [&](const Pose& actual) -> TaskError {
        if constexpr (TaskRows == 3) return target.translation()-actual.translation();
        else return poseError(target, actual);
    };
    q = q.cwiseMax(lower).cwiseMin(upper);
    double damping = 0.01;
    Jacobian fullJacobian;
    TaskError error = taskError(evaluate(q,&fullJacobian));
    if (converged(error)) {
        if (acceptedJacobian) *acceptedJacobian = fullJacobian;
        return q;
    }
    for (int iteration = 0; iteration < maxIterations && error.allFinite(); ++iteration) {
        const Joints step = dampedStep(fullJacobian,error,q,lower,upper,damping);
        if (!step.allFinite() || step.norm() < 1e-14) break;
        double scale = std::min(1.0, 0.4 / step.cwiseAbs().maxCoeff());
        bool accepted = false;
        for (int trial = 0; trial < 10; ++trial, scale *= 0.5) {
            const Joints next = (q + scale * step).cwiseMax(lower).cwiseMin(upper);
            Jacobian trialJacobian;
            const TaskError nextError = taskError(evaluate(next,&trialJacobian));
            if (nextError.squaredNorm() < error.squaredNorm()) {
                if (converged(nextError)) {
                    if (acceptedJacobian) *acceptedJacobian = trialJacobian;
                    return next;
                }
                q = next;
                fullJacobian = trialJacobian;
                error = nextError;
                damping = std::max(1e-5, damping * 0.7);
                accepted = true;
                break;
            }
        }
        if (!accepted) {
            damping *= 4.0;
            if (damping > 1.0) break;
        }
    }
    if (closest) *closest = q;
    return std::nullopt;
}

// The line planner continues from the previous configuration without the
// independent restarts available to a single position target.
template std::optional<Joints> FEPKinematics::iterateTask<3>(
    const Pose&, Joints, const Joints&, const Joints&, int, Jacobian*, Joints*) const;
template std::optional<Joints> FEPKinematics::iterateTask<6>(
    const Pose&, Joints, const Joints&, const Joints&, int, Jacobian*, Joints*) const;

std::optional<Joints> FEPKinematics::solveConfiguration(const Pose& target, const Joints& seed,
                                                        const Configuration& branch) const {
    if (!seed.allFinite() || !inWorkspace(target) || !std::isfinite(branch.redundancy))
        return std::nullopt;
    const int signs[] = {branch.shoulder, branch.elbow, branch.wrist};
    Joints q = seed, lower = lower_, upper = upper_;
    for (int k = 0; k < 3; ++k) {
        const int i = 2*k + 1;
        if (signs[k] == 1) lower[i] = std::max(lower[i], 0.0);
        else if (signs[k] == -1) upper[i] = std::min(upper[i], std::nextafter(0.0, -1.0));
        else return std::nullopt;
        if (lower[i] > upper[i]) return std::nullopt;
        if (sign(q[i]) != signs[k] || q[i] == 0)
            q[i] = signs[k] * std::max(std::abs(q[i]), 0.35);
    }
    q[6] = branch.redundancy;
    return iterate(target, q, lower, upper);
}

std::vector<Joints> FEPKinematics::solve(const Pose& target, const Joints& seed, SolveMethod method) const {
    if (method == SolveMethod::PoseOnly) {
        if (auto q = solvePose(target, seed)) return {*q};
        return {};
    }
    if (method == SolveMethod::Analytical) return solveAnalytical(target, seed[6], seed);
    if (!seed.allFinite() || !inWorkspace(target)) return {};
    std::vector<Joints> solutions;
    if (method == SolveMethod::AllConfigurations) {
        for (int s : {-1, 1}) for (int e : {-1, 1}) for (int w : {-1, 1}) {
            auto q = solveConfiguration(target, seed, {s, e, w, seed[6]});
            if (q && std::none_of(solutions.begin(), solutions.end(), [&](const Joints& other) {
                    return distanceSquared(*q, other) < 1e-12;
                }))
                solutions.push_back(*q);
        }
        std::stable_sort(solutions.begin(), solutions.end(), [&](const Joints& a, const Joints& b) {
            return distanceSquared(a, seed) < distanceSquared(b, seed);
        });
        return solutions;
    }
    std::optional<Joints> best;
    if (method == SolveMethod::Configuration) {
        best = solveConfiguration(target, seed, configuration(seed));
    } else {
        best = iterate(target, seed, lower_, upper_);
        if (!best && method == SolveMethod::NearestRedundancy) {
            const double center = std::clamp(seed[6], lower_[6], upper_[6]);
            double previous[] = {center, center};
            for (int layer = 1; layer <= 36 && !best; ++layer) {
                for (int side = 0; side < 2; ++side) {
                    Joints trial = seed;
                    trial[6] = std::clamp(center + (side ? 1 : -1)*layer*kPi/36, lower_[6], upper_[6]);
                    if (trial[6] == previous[side]) continue;
                    previous[side] = trial[6];
                    auto q = iterate(target, trial, lower_, upper_);
                    if (q && (!best || distanceSquared(*q, seed) < distanceSquared(*best, seed))) best = q;
                }
            }
        }
    }
    if (best) solutions.push_back(*best);
    return solutions;
}

} // namespace fep
