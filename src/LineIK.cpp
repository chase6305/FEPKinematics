#include <fep_kinematics/FEPKinematics.h>
#include "LineDifferential.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace fep {
namespace {

struct Motion {
    double step = 0;
    double bend = 0;
};

Motion peaks(const std::vector<LineSample>& samples, const Joints& start) {
    Motion motion;
    Joints previous = start, previousStep = Joints::Zero();
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const Joints step = samples[i].joints-previous;
        motion.step = std::max(motion.step,step.lpNorm<Eigen::Infinity>());
        if (i) motion.bend = std::max(motion.bend,(step-previousStep).lpNorm<Eigen::Infinity>());
        previous = samples[i].joints;
        previousStep = step;
    }
    return motion;
}

struct CartesianSegment {
    Pose first, end;
    Eigen::Vector3d translation, axis;
    double angle;
    bool positionOnly;

    Pose at(double t) const {
        if (t == 1) return end;
        Pose target = first;
        target.translation() += t*translation;
        if (!positionOnly && std::abs(angle) > 1e-12)
            target.linear() = first.linear()*Eigen::AngleAxisd(t*angle, axis);
        return target;
    }

    bool acceptsMidpoint(const Pose& actual, double from, double to) const {
        const Pose desired = at(.5*(from+to));
        // Scale the chord-error test by the local Cartesian increment. The
        // absolute floor also accommodates the two IK endpoint residuals.
        const double span = to-from;
        return (actual.translation()-desired.translation()).norm() <= 5e-5+.1*span*translation.norm() &&
            (positionOnly || Eigen::AngleAxisd(desired.linear().transpose()*actual.linear()).angle()
                             <= 5e-5+.1*span*std::abs(angle));
    }
};

struct Knot {
    double progress, travel;
    Joints q;
};

struct LineTrace {
    std::vector<Knot> knots;
    std::vector<std::size_t> uniform;

    double progressAtTravel(double wanted) const {
        const auto right = std::lower_bound(knots.begin()+1, knots.end(), wanted,
            [](const Knot& knot, double distance) { return knot.travel < distance; });
        const auto& left = *(right-1);
        const double span = right->travel-left.travel;
        const double f = span > 0 ? (wanted-left.travel)/span : 0;
        return left.progress+f*(right->progress-left.progress);
    }

    Joints seedAt(double t) const {
        const auto right = std::lower_bound(knots.begin()+1, knots.end(), t,
            [](const Knot& knot, double progress) { return knot.progress < progress; });
        const auto& left = *(right-1);
        const double f = (t-left.progress)/(right->progress-left.progress);
        return left.q+f*(right->q-left.q);
    }
};

template<class Correct>
std::optional<std::vector<LineSample>> distributeProgress(const LineTrace& trace, double maxStep,
                                                          const Correct& correct) {
    const std::size_t count = trace.uniform.size()-1;
    const double travel = trace.knots.back().travel;
    std::optional<std::vector<LineSample>> best;
    Motion baseline;
    double bestScore = std::numeric_limits<double>::infinity();
    std::vector<LineSample> samples;
    samples.reserve(count);
    for (double blend : {0.0, .25, .5, .75, 1.0}) {
        samples.clear();
        Motion motion;
        Joints previous = trace.knots.front().q, previousStep = Joints::Zero();
        for (std::size_t i = 1; i <= count; ++i) {
            const double t = static_cast<double>(i)/count;
            double s = t;
            Joints q = trace.knots[trace.uniform[i]].q;
            if (blend > 0 && i < count && travel > 0) {
                s += blend*(trace.progressAtTravel(t*travel)-t);
                if (s != t) {
                    auto projected = correct(s, trace.seedAt(s));
                    if (!projected) break;
                    q = *projected;
                }
            }
            const Joints step = q-previous;
            motion.step = std::max(motion.step, step.lpNorm<Eigen::Infinity>());
            if (i > 1) motion.bend = std::max(motion.bend, (step-previousStep).lpNorm<Eigen::Infinity>());
            if (blend > 0 && (motion.step > maxStep ||
                (best && (motion.step > baseline.step || motion.bend > baseline.bend)))) break;
            samples.push_back({s, q});
            previousStep = step;
            previous = q;
        }
        if (samples.size() != count) continue;
        if (blend == 0) baseline = motion;
        if (motion.step > maxStep) continue;
        const double score = motion.step/std::max(1e-7,baseline.step) +
                             motion.bend/std::max(1e-7,baseline.bend);
        if (score < bestScore && (!best || (motion.step <= baseline.step && motion.bend <= baseline.bend))) {
            best = samples;
            bestScore = score;
        }
    }
    return best;
}

// Cover the piecewise-linear joint trace with as few boxes of the requested
// per-axis width as possible. Every pair of points in one box meets the bound.
// Advancing to the furthest admissible progress is optimal for this cover.
template<class Correct>
std::optional<std::vector<LineSample>> fitStepBound(const LineTrace& trace, double maxStep,
                                                    const Correct& correct) {
    const std::size_t count = trace.uniform.size()-1;
    // Leave room for projecting interpolated seeds back onto the Cartesian line.
    const double width = .995*maxStep;
    std::vector<double> stops{0};
    double t = 0;
    Joints q = trace.knots.front().q, lo = q, hi = q;
    for (std::size_t index = 1; index < trace.knots.size();) {
        const auto& next = trace.knots[index];
        const Joints delta = next.q-q;
        double fraction = 1;
        for (int j = 0; j < 7; ++j) {
            if (delta[j] > 0 && next.q[j] > lo[j]+width)
                fraction = std::min(fraction,(lo[j]+width-q[j])/delta[j]);
            if (delta[j] < 0 && next.q[j] < hi[j]-width)
                fraction = std::min(fraction,(hi[j]-width-q[j])/delta[j]);
        }
        if (fraction < 1) {
            t += std::max(0.0,fraction)*(next.progress-t);
            if (t <= stops.back() || stops.size() >= count) return {};
            stops.push_back(t);
            q += std::max(0.0,fraction)*delta;
            lo = hi = q;
        } else {
            t = next.progress;
            q = next.q;
            lo = lo.cwiseMin(q);
            hi = hi.cwiseMax(q);
            ++index;
        }
    }
    stops.push_back(1);
    // Distribute any extra samples among the boxes in proportion to progress.
    const auto extra = count+1-stops.size();
    std::vector<LineSample> path;
    path.reserve(count);
    Joints previous = trace.knots.front().q;
    for (std::size_t i = 1; i < stops.size(); ++i) {
        const double a = stops[i-1], b = stops[i];
        const auto pieces = 1+static_cast<std::size_t>(extra*b)-static_cast<std::size_t>(extra*a);
        for (std::size_t j = 1; j <= pieces; ++j) {
            const double s = j == pieces ? b : a+(b-a)*static_cast<double>(j)/pieces;
            auto state = correct(s,trace.seedAt(s));
            if (!state || (*state-previous).template lpNorm<Eigen::Infinity>() > maxStep) return {};
            path.push_back({s,*state});
            previous = *state;
        }
    }
    return path;
}

} // namespace

std::optional<std::vector<LineSample>> FEPKinematics::solveLine(const Pose& end, const Joints& start,
                                                                std::size_t intervals, double maxStep) const {
    return planLine(end, start, intervals, maxStep, false);
}

std::optional<std::vector<LineSample>> FEPKinematics::solvePositionLine(const Eigen::Vector3d& end,
        const Joints& start, std::size_t intervals, double maxStep) const {
    Pose goal = Pose::Identity();
    goal.translation() = end;
    return planLine(goal, start, intervals, maxStep, true);
}

std::optional<std::vector<LineSample>> FEPKinematics::planLine(const Pose& end, const Joints& start,
        std::size_t intervals, double maxStep, bool positionOnly) const {
    if (!start.allFinite() || (start.array() < lower_.array()).any() ||
        (start.array() > upper_.array()).any() || !inWorkspace(end) || !(maxStep >= 0) ||
        intervals == 0 || intervals > (std::vector<Knot>().max_size()-1)/8) return {};
    const double jointTravel = maxStep*static_cast<double>(intervals);
    if (!withinWristReach(end,start,jointTravel,positionOnly)) return {};
    const double pi = std::acos(-1.0);
    Eigen::Matrix<double,6,7> startJacobian;
    const bool checkTravel = jointTravel > 0 && jointTravel < pi;
    const Pose first = evaluate(start,checkTravel ? &startJacobian : nullptr);
    const Eigen::AngleAxisd turn(first.linear().transpose()*end.linear());
    CartesianSegment segment{first, end, end.translation()-first.translation(), turn.axis(), turn.angle(), positionOnly};
    if (segment.translation.norm() <= 1e-5 && (positionOnly || turn.angle() <= 1e-5)) {
        std::vector<LineSample> stationary;
        stationary.reserve(intervals);
        for (std::size_t i = 1; i <= intervals; ++i)
            stationary.push_back({static_cast<double>(i)/intervals,start});
        return stationary;
    }
    if (maxStep == 0) return {};
    if (checkTravel) {
        // Change joints in base-to-tip order. When joint j changes, its
        // downstream posture still equals the start, so its lever arm is
        // exactly the norm of the initial translational Jacobian column.
        double distance = 0, angle = 0;
        for (int j = 0; j < 7; ++j) {
            const double range = std::max(start[j]-lower_[j],upper_[j]-start[j]);
            const double swing = std::min(jointTravel,range);
            distance += 2*std::sin(.5*swing)*startJacobian.col(j).head<3>().norm();
            angle += swing;
        }
        if (segment.translation.norm() > distance+1e-5 || (!positionOnly && turn.angle() > angle+1e-5))
            return {};
    }

    if (!positionOnly) {
        const Joints lo = lower_.cwiseMax((start.array()-jointTravel).matrix());
        const Joints hi = upper_.cwiseMin((start.array()+jointTravel).matrix());
        if (!withinWristLimits(end,lo,hi)) return {};
    }

    const auto correct = [&](const Pose& target, const Joints& seed) {
        if (positionOnly) return iterateTask<3>(target,seed,lower_,upper_);
        return iterate(target,seed,lower_,upper_);
    };
    // A straight arm can shorten at second order even though J^T error is
    // zero. Probe small nearby postures inside a local box to start the fold.
    const auto leaveSingularity = [&](const Pose& target, const Joints& seed) -> std::optional<Joints> {
        Eigen::Matrix<double,6,7> jacobian;
        const Pose actual = evaluate(seed,&jacobian);
        Eigen::Matrix<double,6,1> error = Eigen::Matrix<double,6,1>::Zero();
        error.head<3>() = target.translation()-actual.translation();
        if (!positionOnly) {
            const Eigen::AngleAxisd rot(target.linear()*actual.linear().transpose());
            error.tail<3>() = rot.angle()*rot.axis();
        }
        const Joints gradient = jacobian.transpose()*error;
        for (int j = 0; j < 7; ++j)
            if (((gradient[j] < 0 && seed[j] > lower_[j]) || (gradient[j] > 0 && seed[j] < upper_[j])) &&
                std::abs(gradient[j]) > 1e-6*error.norm()) return {};
        const Joints lo = lower_.cwiseMax((seed.array()-.15).matrix());
        const Joints hi = upper_.cwiseMin((seed.array()+.15).matrix());
        for (int j = 0; j < 7; ++j) for (double shift : {.04,-.04}) {
            Joints trial = seed;
            trial[j] = std::clamp(seed[j]+shift,lo[j],hi[j]);
            if (trial[j] == seed[j]) continue;
            auto q = positionOnly ? iterateTask<3>(target,trial,lo,hi,24)
                                  : iterateTask<6>(target,trial,lo,hi,24);
            if (q) return q;
        }
        return {};
    };
    const auto traceLine = [&](std::size_t divisions, bool minimax,
                               const Joints* endpointTravel = nullptr, bool localOnly = false) -> std::optional<LineTrace> {
        LineTrace trace;
        const std::size_t n = divisions*intervals;
        trace.knots.reserve(n+1);
        trace.knots.push_back({0,0,start});
        trace.uniform.reserve(intervals+1);
        trace.uniform.push_back(0);
        const auto advance = [&](auto&& self, double t, int depth) -> bool {
            const Knot& last = trace.knots.back();
            const Pose target = segment.at(t);
            std::optional<Joints> q;
            if (endpointTravel) {
                // Predict the joint increment from an independent end IK.
                // Correction removes its component inconsistent with the line.
                Joints delta = (t-last.progress)*(*endpointTravel);
                const double peak = delta.lpNorm<Eigen::Infinity>();
                if (peak > .15) delta *= .15/peak;
                q = correct(target,last.q+delta);
            } else if (minimax) {
                Eigen::Matrix<double,6,7> jacobian;
                const Pose actual = evaluate(last.q,&jacobian);
                if (positionOnly) {
                    // Limit the forecasted increment near joint stops as well
                    // as its absolute size. IK corrects the finite motion.
                    const double window = std::clamp(2*maxStep,.025,.15);
                    const Joints lo = (lower_-last.q).cwiseMax(-window);
                    const Joints hi = (upper_-last.q).cwiseMin(window);
                    if (auto delta = detail::positionBoxStep(jacobian.topRows<3>(),
                                                            target.translation()-actual.translation(),lo,hi))
                        q = correct(target,last.q+*delta);
                } else {
                    q = correct(target,last.q+detail::poseMinimaxStep(jacobian,actual,target));
                }
            }
            if (!q) q = correct(target,last.q);
            // Subdivision cannot reach a pose excluded by the wrist geometry.
            if (!q && !positionOnly && t < 1 && !withinWristLimits(target,lower_,upper_)) return false;
            if (!q) q = leaveSingularity(target,last.q);
            if (!q && !positionOnly && !localOnly) q = searchPose(target,last.q,false);
            if (q) {
                const double step = (*q-last.q).lpNorm<Eigen::Infinity>();
                // Resolve rapid joint motion more finely before inverting the
                // cumulative travel, especially when leaving a stretched arm.
                constexpr double oneDegree = 0.017453292519943295;
                const bool refineTravel = divisions == 2 && depth < 3 && step > oneDegree;
                // A remote branch can match both target poses while taking a
                // large excursion in between. Subdivide and continue locally.
                if (!refineTravel &&
                    (step <= .03 || segment.acceptsMidpoint(forward(.5*(last.q+*q)),last.progress,t))) {
                    trace.knots.push_back({t,last.travel+step,*q});
                    return true;
                }
            }
            const double mid = .5*(last.progress+t);
            return depth < 6 && self(self,mid,depth+1) && self(self,t,depth+1);
        };
        for (std::size_t i = 1; i <= n; ++i) {
            if (!advance(advance,static_cast<double>(i)/n,0)) return {};
            if (i%divisions == 0) trace.uniform.push_back(trace.knots.size()-1);
        }
        return trace;
    };
    const auto project = [&](double t,const Joints& seed) { return correct(segment.at(t),seed); };
    const auto guidedPath = [&](const Joints* fallback) -> std::optional<std::vector<LineSample>> {
        const auto endState = positionOnly ? solvePosition(end.translation(),start) : searchPose(end,start,false);
        if (!endState && !fallback) return {};
        const Joints travel = (endState ? *endState : *fallback)-start;
        if (auto trace = traceLine(1,false,&travel,!fallback && !positionOnly)) return distributeProgress(*trace,maxStep,project);
        return {};
    };
    const bool halfTurn = !positionOnly && std::abs(turn.angle()-pi) <= 1e-12;
    const auto solveArc = [&]() -> std::optional<std::vector<LineSample>> {
        // Each candidate half turn has a different wrist locus. Discard an
        // arc if even unrestricted joint travel cannot reach an interior pose.
        if (halfTurn) {
            for (double s : {.5,.25,.75}) {
                const Pose pose = segment.at(s);
                if (!withinWristReach(pose,start,std::numeric_limits<double>::infinity(),false) ||
                    !withinWristLimits(pose,lower_,upper_)) return {};
            }
        }
        auto trace = traceLine(2,false);
        if (!trace) {
            // Locally following the Cartesian differential can exhaust a
            // joint's range before the end. An independent endpoint posture
            // supplies a redundant direction during the entire second trace.
            return guidedPath(nullptr);
        }
        auto path = distributeProgress(*trace,maxStep,project);
        if (path) {
            // A rapid change of the dominant joint can create a sharp bend.
            // Pay for a second trace only on those paths, and keep it only
            // when it improves both peak increments and second differences.
            const Motion original = peaks(*path,start);
            if (original.bend > .004 && original.bend > .25*original.step) {
                if (auto other = guidedPath(&trace->knots.back().q)) {
                    const Motion modified = peaks(*other,start);
                    if (modified.step <= original.step && modified.bend <= original.bend) return other;
                }
            }
            return path;
        }
        if (!std::isfinite(maxStep)) return {};
        if (auto fitted = fitStepBound(*trace,maxStep,project)) return fitted;
        // A tight per-axis bound can require a different redundant motion.
        // Minimax predicts a smaller largest joint increment, then IK restores the task.
        if (auto alternate = traceLine(2,true)) {
            if (auto bounded = distributeProgress(*alternate,maxStep,project)) return bounded;
            if (auto fitted = fitStepBound(*alternate,maxStep,project)) return fitted;
        }
        if (auto fine = traceLine(8,false))
            if (auto bounded = distributeProgress(*fine,maxStep,project)) return bounded;
        return guidedPath(&trace->knots.back().q);
    };
    auto result = solveArc();
    // At half a turn either arc reaches the same orientation. Compare both
    // because their joint travel and feasibility can be very different.
    if (halfTurn) {
        segment.angle = turn.angle()-2*pi;
        if (auto other = solveArc()) {
            if (!result) return other;
            const Motion original = peaks(*result,start);
            const Motion alternate = peaks(*other,start);
            if (alternate.step <= original.step && alternate.bend <= original.bend &&
                (alternate.step < original.step || alternate.bend < original.bend)) return other;
        }
    }
    return result;
}

} // namespace fep
