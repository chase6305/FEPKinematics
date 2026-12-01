#include <fep_kinematics/FEPKinematics.h>
#include "JointNullspace.h"
#include "JointStepBox.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace fep {
namespace {

using Jacobian = Eigen::Matrix<double,6,7>;
using Path = std::vector<Joints>;

using detail::JointStepBox;

struct Chart {
    Joints center, direction;
    double low, high;

    Chart(const Joints& q, const Jacobian& jacobian, const JointStepBox& box, double step)
        : center(q), direction(detail::poseNullDirection(jacobian)),
          low(-std::min(.4,3*step)), high(-low) {
        // Intersect the local null-space line with all seven joint intervals.
        for (int j = 0; j < 7; ++j) {
            if (std::abs(direction[j]) <= 1e-12) continue;
            const double a = (box.lo[j]-q[j])/direction[j];
            const double b = (box.hi[j]-q[j])/direction[j];
            low = std::max(low,std::min(a,b));
            high = std::min(high,std::max(a,b));
        }
    }

    Joints seed(double offset) const {
        // Leave room for the nonlinear pose correction at either end.
        return center + .96*std::clamp(offset,low,high)*direction;
    }
};

struct Node {
    Joints q;
    std::size_t parent;
    double cost;
};

struct Candidate {
    Node node;
    bool projected;
    double separation = std::numeric_limits<double>::infinity();
};

double motionCost(const Joints& step, const Joints& previousStep) {
    return step.squaredNorm()+.5*(step-previousStep).squaredNorm();
}

} // namespace

struct FEPKinematics::BoundedPathSearch {
    const FEPKinematics& arm;
    const std::vector<Pose>& targets;
    const Joints& start;
    double maxStep;

    std::optional<Joints> project(const Pose& target, const Joints& seed, const JointStepBox& box,
                                  Jacobian* jacobian = nullptr) const {
        return arm.iterateTask<6>(target,seed,box.lo,box.hi,24,jacobian);
    }

    std::optional<Path> recover(const Path* reference = nullptr) const;
    std::optional<Path> fromWiderSteps(double factor, bool fitWindows) const;
    std::optional<Path> segments() const;
    std::optional<Path> repairBlockages(std::size_t lookahead) const;
    Path follow() const;
    std::optional<Path> search(const Path& prefix, std::size_t retained, std::size_t width) const;
    void smooth(Path& path) const;
};

// Constant joint velocity predicts the next pose from the current one.
// Vary just the redundant coordinate to reduce that forecast error, then
// restore the current pose inside its actual step box.
Path FEPKinematics::BoundedPathSearch::follow() const {
    Path prefix;
    prefix.reserve(targets.size());
    Joints previous = start, velocity = Joints::Zero();
    for (std::size_t i = 0; i < targets.size(); ++i) {
        const JointStepBox box(previous,maxStep,arm.lower_,arm.upper_);
        Jacobian jacobian;
        auto q = project(targets[i],previous+velocity,box,&jacobian);
        if (!q) break;
        if (i+1 < targets.size()) {
            const Chart chart(*q,jacobian,box,maxStep);
            const Joints raw = *q+(*q-previous);
            const Joints forecast = raw.cwiseMax(arm.lower_).cwiseMin(arm.upper_);
            const Pose actual = arm.evaluate(forecast,&jacobian);
            Joints direction = 2*chart.direction;
            for (int j = 0; j < 7; ++j) if (raw[j] != forecast[j]) direction[j] = 0;
            const Eigen::Matrix<double,6,1> tangent = jacobian*direction;
            const auto error = arm.poseError(targets[i+1],actual);
            const double offset = tangent.dot(error)/(tangent.squaredNorm()+1e-8);
            if (std::abs(offset) > 1e-6) {
                if (auto better = project(targets[i],chart.seed(offset),box)) q = better;
            }
        }
        velocity = *q-previous;
        if (velocity.lpNorm<Eigen::Infinity>() > maxStep) break;
        previous = *q;
        prefix.push_back(*q);
    }
    return prefix;
}

// Each layer holds alternative postures and a link to an already feasible prefix.
// Spread candidates along the null direction. Only selected candidates need projection.
std::optional<Path> FEPKinematics::BoundedPathSearch::search(const Path& prefix, std::size_t retained,
                                                             std::size_t width) const {
    const double spacing = .05*std::min(.4,maxStep);
    std::vector<Node> history{{start,0,0}};
    if (retained) {
        // Keep the incoming velocity at the restart point.
        history[0].q = retained == 1 ? start : prefix[retained-2];
        history.push_back({prefix[retained-1],0,0});
    }
    std::vector<Candidate> candidates;
    candidates.reserve(3*width);
    std::size_t first = history.size()-1;
    for (std::size_t index = retained; index < targets.size(); ++index) {
        const Pose& target = targets[index];
        const std::size_t end = history.size();
        candidates.clear();
        for (std::size_t p = first; p < end; ++p) {
            const Node& from = history[p];
            if (!arm.withinWristReach(target,from.q,maxStep,false)) continue;
            const Joints velocity = from.q-history[from.parent].q;
            const JointStepBox box(from.q,maxStep,arm.lower_,arm.upper_);
            Jacobian jacobian;
            const auto next = project(target,from.q+velocity,box,&jacobian);
            if (!next) continue;
            const Chart chart(*next,jacobian,box,maxStep);
            const auto add = [&](const Joints& q, bool projected) {
                candidates.push_back({{q,p,from.cost+motionCost(q-from.q,velocity)},projected});
            };
            add(*next,true);
            if (chart.low < -spacing) add(chart.seed(chart.low),false);
            if (chart.high > spacing) add(chart.seed(chart.high),false);
        }
        while (history.size()-end < width) {
            Candidate* selected = nullptr;
            for (auto& trial : candidates) {
                if (trial.separation < spacing*spacing) continue;
                if (!selected || (history.size() == end ? trial.node.cost < selected->node.cost
                                                        : trial.separation > selected->separation)) selected = &trial;
            }
            if (!selected) break;
            selected->separation = -1;
            Node node = selected->node;
            if (!selected->projected) {
                const JointStepBox box(history[node.parent].q,maxStep,arm.lower_,arm.upper_);
                const auto q = project(target,node.q,box);
                if (!q) continue;
                node.q = *q;
            }
            // The same posture can be reached from more than one prefix.
            node.cost = std::numeric_limits<double>::infinity();
            for (std::size_t p = first; p < end; ++p) {
                const auto& from = history[p];
                const Joints delta = node.q-from.q;
                if (delta.lpNorm<Eigen::Infinity>() > maxStep) continue;
                const double cost = from.cost+motionCost(delta,from.q-history[from.parent].q);
                if (cost < node.cost) { node.cost = cost; node.parent = p; }
            }
            if (!std::isfinite(node.cost)) continue;
            history.push_back(node);
            for (auto& trial : candidates)
                trial.separation = std::min(trial.separation,(trial.node.q-node.q).squaredNorm());
        }
        if (history.size() == end) return {};
        first = end;
    }
    const auto best = std::min_element(history.begin()+first,history.end(),
            [](const Node& lhs,const Node& rhs) { return lhs.cost < rhs.cost; });
    std::size_t node = static_cast<std::size_t>(best-history.begin());
    Path result(targets.size());
    std::copy_n(prefix.begin(),retained,result.begin());
    for (std::size_t i = result.size(); i > retained; --i) {
        result[i-1] = history[node].q;
        node = history[node].parent;
    }
    return result;
}

// Changing one waypoint affects at most two velocities and three second differences.
// Restore its pose inside both neighboring step boxes and preserve the global bend peak.
void FEPKinematics::BoundedPathSearch::smooth(Path& path) const {
    const std::size_t n = path.size();
    if (n < 2) return;
    const auto at = [&](std::size_t k) -> const Joints& { return k ? path[k-1] : start; };
    double peakStep = 0, peakBend = 0;
    for (std::size_t k = 1; k <= n; ++k) {
        const Joints delta = at(k)-at(k-1);
        peakStep = std::max(peakStep,delta.lpNorm<Eigen::Infinity>());
        if (k >= 2) peakBend = std::max(peakBend,(delta-(at(k-1)-at(k-2))).cwiseAbs().maxCoeff());
    }
    const auto update = [&](std::size_t i) {
        const std::size_t begin = std::max<std::size_t>(2,i), end = std::min(n,i+2);
        Joints gradient = Joints::Zero();
        double weight = 0;
        for (std::size_t k = begin; k <= end; ++k) {
            const double c = k == i+1 ? -2 : 1;
            const Joints bend = (at(k)-at(k-1))-(at(k-1)-at(k-2));
            gradient += c*bend;
            weight += c*c;
        }
        if (gradient.squaredNorm() < 1e-12) return;
        JointStepBox box(at(i-1),peakStep,arm.lower_,arm.upper_);
        // Inward rounding can leave the two step boxes one ulp apart.
        if (i < n && !box.intersectStep(at(i+1),peakStep)) return;
        auto next = project(targets[i-1],at(i)-gradient/weight,box);
        if (!next) return;
        const Joints delta = *next-at(i);
        // Exact change in the local quadratic bending objective.
        if (delta.dot(2*gradient+weight*delta) >= 0) return;
        const Joints saved = at(i);
        path[i-1] = *next;
        for (std::size_t k = begin; k <= end; ++k) {
            const Joints bend = (at(k)-at(k-1))-(at(k-1)-at(k-2));
            if (bend.lpNorm<Eigen::Infinity>() > peakBend) {
                path[i-1] = saved;
                break;
            }
        }
    };
    for (std::size_t i = n; i > 0; --i) update(i);
    for (std::size_t i = 1; i <= n; ++i) update(i);
}

// Different feasible paths at a wider bound can occupy different posture
// branches. Try each complete guide against the caller's actual step limit.
std::optional<Path> FEPKinematics::BoundedPathSearch::fromWiderSteps(double factor, bool fitWindows) const {
    const BoundedPathSearch wider{arm,targets,start,factor*maxStep};
    const auto tighten = [&](const Path& guide) {
        return arm.tightenBoundedPath(targets,start,maxStep,guide);
    };
    const Path prefix = wider.follow();
    if (prefix.size() == targets.size()) {
        if (auto path = tighten(prefix)) return path;
    } else {
        const auto keep = prefix.size() > 8 ? prefix.size()-8 : 0;
        if (auto guide = wider.search(prefix,keep,5))
            if (auto path = tighten(*guide)) return path;
    }
    if (auto guide = wider.search(prefix,0,fitWindows ? 24 : 9))
        if (auto path = tighten(*guide)) return path;
    if (fitWindows) {
        if (auto guide = arm.refineBoundedPath(targets,start,wider.maxStep))
            if (auto path = tighten(*guide)) return path;
        if (auto guide = wider.segments()) return tighten(*guide);
    }
    return {};
}

std::optional<Path> FEPKinematics::BoundedPathSearch::recover(const Path* reference) const {
    Path prefix = follow();
    if (prefix.size() == targets.size()) {
        smooth(prefix);
        return prefix;
    }
    // Try a narrow search near the blockage before revisiting the entire prefix.
    const std::size_t retained = prefix.size() > 8 ? prefix.size()-8 : 0;
    auto path = search(prefix,retained,5);
    if (!path) path = search(prefix,0,24);
    if (!path && reference) {
        path = arm.tightenBoundedPath(targets,start,maxStep,*reference);
        if (!path && targets.size() >= 24) path = fromWiderSteps(1.05,false);
    }
    if (!path) {
        if (auto retraced = arm.retraceBoundedPath(targets,start,maxStep,arm.forward(start),false)) return retraced;
        path = arm.refineBoundedPath(targets,start,maxStep);
    }
    if (path) smooth(*path);
    return path;
}

std::optional<Path> FEPKinematics::BoundedPathSearch::segments() const {
    if (targets.size() < 32) return {};
    // A locally smoothed or branched solution can cross a blockage that
    // the joint fit misses. Commit the first third while later waypoints
    // can still influence the posture selected at that boundary.
    const auto width = std::min<std::size_t>(64,targets.size()-targets.size()/3);
    auto span = width;
    std::optional<std::size_t> lastBlockage;
    Path result;
    result.reserve(targets.size());
    while (result.size() < targets.size()) {
        const auto left = targets.size()-result.size(), count = std::min(span,left);
        const auto first = targets.begin()+result.size();
        const std::vector<Pose> segment(first,first+count);
        const Joints& origin = result.empty() ? start : result.back();
        auto leg = arm.smoothWaypoints(segment,origin,maxStep);
        if (!leg) leg = BoundedPathSearch{arm,segment,origin,maxStep}.recover();
        if (!leg) {
            // Revisit a few committed postures with a shorter lookahead.
            // A second failure must occur farther along the original path.
            const auto at = result.size();
            if (lastBlockage && at <= *lastBlockage) return {};
            lastBlockage = at;
            result.resize(at-std::min(at,width/5));
            span = width/2;
            continue;
        }
        if (lastBlockage && result.size() > *lastBlockage) span = width;
        const auto keep = count == left ? count : count/3;
        result.insert(result.end(),leg->begin(),leg->begin()+keep);
    }
    smooth(result);
    return result;
}

// Keep the solved prefix. At a blocked edge, progressively include earlier
// waypoints so their redundant coordinates can change before the turn.
std::optional<Path> FEPKinematics::BoundedPathSearch::repairBlockages(std::size_t lookahead) const {
    Path path;
    path.reserve(targets.size());
    while (path.size() < targets.size()) {
        const auto i = path.size();
        const Joints& previous = i ? path.back() : start;
        Joints guess = previous;
        if (i) guess += previous-(i > 1 ? path[i-2] : start);
        const JointStepBox box(previous,maxStep,arm.lower_,arm.upper_);
        if (auto next = project(targets[i],guess,box)) {
            path.push_back(*next);
            continue;
        }
        const auto end = i+std::min(lookahead,targets.size()-i);
        for (std::size_t width : {3,9,24,64,160}) {
            const auto first = i-std::min(i,width);
            // The caller already tried this same fit from the original start.
            if (first == 0 && end == targets.size()) return {};
            const std::vector<Pose> segment(targets.begin()+first,targets.begin()+end);
            const Joints& origin = first ? path[first-1] : start;
            Path reference;
            auto leg = arm.smoothWaypoints(segment,origin,maxStep,&reference);
            if (!leg) leg = BoundedPathSearch{arm,segment,origin,maxStep}.recover(&reference);
            if (leg) {
                path.resize(first);
                path.insert(path.end(),leg->begin(),leg->end());
                break;
            }
            if (first == 0) return {};
        }
        if (path.size() == i) return {};
    }
    return path;
}

std::optional<Path> FEPKinematics::recoverBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, const Path& reference) const {
    const BoundedPathSearch solver{*this,targets,start,maxStep};
    if (auto path = solver.recover(&reference)) return path;
    if (!withinShoulderSteps(targets,forward(start),start,maxStep,true)) return {};
    if (auto path = solver.segments()) return path;
    // First repair just the failed edge. A longer lookahead can choose a
    // different posture before another reversal immediately after that edge.
    auto path = solver.repairBlockages(1);
    if (!path && targets.size() >= 12) path = solver.repairBlockages(12);
    if (!path) path = solver.fromWiderSteps(1.035,true);
    if (!path && targets.size() >= 24) path = solver.fromWiderSteps(1.13,true);
    if (path) solver.smooth(*path);
    return path;
}

} // namespace fep
