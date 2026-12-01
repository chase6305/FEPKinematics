#include <fep_kinematics/FEPKinematics.h>
#include "JointStepBox.h"
#include "JointNullspace.h"
#include "RedundancyInterval.h"

#include <Eigen/Cholesky>
#include <algorithm>
#include <cmath>
#include <limits>

namespace fep {
namespace {

using Path = std::vector<Joints>;
using Jacobian = Eigen::Matrix<double,6,7>;
using Block = Eigen::Matrix<double,7,7>;

struct Frame {
    Block normal, gain;
    Joints rhs, solution, coupling;
};

struct Loss {
    double cost = 0, pose = 0, bound = 0;
};

// Only an active step constraint couples two adjacent waypoints. Eliminate
// the 7x7 diagonal blocks forward, then substitute the joint increments back.
double solveBlocks(std::vector<Frame>& frames, Path& direction) {
    for (std::size_t i = 0; i < frames.size(); ++i) {
        auto& f = frames[i];
        if (i) {
            f.normal.noalias() -= f.coupling.asDiagonal()*frames[i-1].gain;
            f.rhs += f.coupling.cwiseProduct(frames[i-1].solution);
        }
        const auto factor = f.normal.ldlt();
        f.solution = factor.solve(f.rhs);
        if (i+1 < frames.size()) {
            f.gain.setZero();
            for (int j = 0; j < 7; ++j) {
                const double w = frames[i+1].coupling[j];
                if (w) f.gain.col(j) = factor.solve(w*Joints::Unit(j));
            }
        }
    }
    double peak = 0;
    for (std::size_t i = frames.size(); i-- > 0;) {
        direction[i] = frames[i].solution;
        if (i+1 < frames.size()) direction[i].noalias() += frames[i].gain*direction[i+1];
        peak = std::max(peak,direction[i].lpNorm<Eigen::Infinity>());
    }
    return peak;
}

} // namespace

struct FEPKinematics::PathRefinement {
    const FEPKinematics& arm;
    const Pose* targets;
    std::size_t count;
    Joints start;
    double maxStep, fitStep;

    Path fit(double& residual) const;
    Path tighten(Path q) const;
    Path seed(bool backwards) const;
    Path coarseSeed() const;
    Path finish(const Path& q) const;
    Loss evaluate(const Path& q, double damping, Frame* frames,
                  double cutoff = std::numeric_limits<double>::infinity()) const;
    Path solve(Path q, double& bestResidual, int iterations = 60) const;
};

// Use the best available local pose estimate even at a blocked edge. This
// initialization may exceed a bound. Only finish() can accept a trajectory.
Path FEPKinematics::PathRefinement::seed(bool backwards) const {
    Path q(count);
    Joints previous = start, velocity = Joints::Zero();
    if (backwards) {
        if (auto end = arm.solvePose(targets[count-1],start)) previous = *end;
    }
    for (std::size_t k = 0; k < count; ++k) {
        const std::size_t i = backwards ? count-1-k : k;
        const detail::JointStepBox box(previous,maxStep,arm.lower_,arm.upper_);
        const Joints guess = previous+velocity;
        if (auto next = arm.iterateTask<6>(targets[i],guess,box.lo,box.hi,24)) q[i] = *next;
        else {
            const detail::JointStepBox wide(previous,2.5*maxStep,arm.lower_,arm.upper_);
            if (auto next = arm.iterateTask<6>(targets[i],guess,wide.lo,wide.hi,24,nullptr,&q[i]))
                q[i] = *next;
        }
        velocity = (q[i]-previous).cwiseMax(-maxStep).cwiseMin(maxStep);
        previous = q[i];
    }
    return q;
}

// A redundant posture chosen on every fourth target can cross a corner that
// blocked consecutive tracking. The interpolated states only initialize the
// full-resolution fit, including the original first and last step constraints.
Path FEPKinematics::PathRefinement::coarseSeed() const {
    constexpr std::size_t stride = 4;
    std::vector<Pose> coarse;
    for (std::size_t i = 0; i < count-1; i += stride) coarse.push_back(targets[i]);
    coarse.push_back(targets[count-1]);
    const PathRefinement sampled{arm,coarse.data(),coarse.size(),start,stride*maxStep,stride*maxStep};
    const Path anchors = sampled.seed(false);
    Path q(count);
    q.front() = anchors.front();
    for (std::size_t k = 1; k < anchors.size(); ++k) {
        const auto first = (k-1)*stride, last = std::min(k*stride,count-1);
        for (std::size_t i = first+1; i <= last; ++i) {
            const double t = static_cast<double>(i-first)/(last-first);
            q[i] = (1-t)*anchors[k-1]+t*anchors[k];
        }
    }
    return q;
}

Path FEPKinematics::PathRefinement::finish(const Path& q) const {
    Path path;
    path.reserve(count);
    Joints last = start;
    for (std::size_t i = 0; i < count; ++i) {
        const detail::JointStepBox box(last,maxStep,arm.lower_,arm.upper_);
        auto state = arm.iterateTask<6>(targets[i],q[i],box.lo,box.hi,15);
        if (!state || (*state-last).lpNorm<Eigen::Infinity>() > maxStep) return {};
        last = *state;
        path.push_back(last);
    }
    return path;
}

Loss FEPKinematics::PathRefinement::evaluate(const Path& q, double damping, Frame* frames,
                                               double cutoff) const {
    constexpr double weight = .25;
    const double h = fitStep;
    Loss loss;
    for (std::size_t i = 0; i < count; ++i) {
        Jacobian jacobian;
        const auto error = arm.poseError(targets[i],arm.evaluate(q[i],frames ? &jacobian : nullptr));
        loss.cost += error.squaredNorm();
        if (frames) {
            loss.pose = std::max({loss.pose,error.head<3>().norm(),error.tail<3>().norm()});
            frames[i].normal.noalias() = jacobian.transpose()*jacobian;
            frames[i].normal.diagonal().array() += damping;
            frames[i].rhs.noalias() = jacobian.transpose()*error;
            frames[i].coupling.setZero();
        }
        const Joints delta = q[i]-(i ? q[i-1] : start);
        const Joints excess = delta-delta.cwiseMax(-h).cwiseMin(h);
        const Joints stop = q[i]-q[i].cwiseMax(arm.lower_).cwiseMin(arm.upper_);
        loss.cost += weight*(excess.squaredNorm()+stop.squaredNorm());
        if (!frames) {
            if (loss.cost >= cutoff) break;
            continue;
        }
        loss.bound = std::max({loss.bound,excess.lpNorm<Eigen::Infinity>(),stop.lpNorm<Eigen::Infinity>()});
        auto& f = frames[i];
        f.rhs -= weight*(stop+excess);
        for (int j = 0; j < 7; ++j) {
            if (stop[j]) f.normal(j,j) += weight;
            if (!excess[j]) continue;
            f.normal(j,j) += weight;
            if (i) {
                frames[i-1].normal(j,j) += weight;
                frames[i-1].rhs[j] += weight*excess[j];
                f.coupling[j] = weight;
            }
        }
    }
    return loss;
}

Path FEPKinematics::PathRefinement::solve(Path q, double& bestResidual, int iterations) const {
    std::vector<Frame> frames(count);
    Path direction(count), trial(count);
    double damping = 1e-5;
    double checkpoint = std::numeric_limits<double>::infinity();
    double projected = std::numeric_limits<double>::infinity();
    for (int it = 0; it < iterations; ++it) {
        const Loss old = evaluate(q,damping,frames.data());
        bestResidual = std::min(bestResidual,std::max(old.pose,old.bound));
        if (it == 0 || (old.pose < .002 && old.bound < .1*maxStep && old.cost < .9*projected)) {
            projected = old.cost;
            auto path = finish(q);
            if (!path.empty()) return path;
        }
        // A nearly unchanged objective over several damped steps usually
        // means this branch has stalled at a joint or step constraint.
        if (it % 5 == 0) {
            if (old.cost >= .999*checkpoint) break;
            checkpoint = old.cost;
        }
        const double peak = solveBlocks(frames,direction);
        if (!(peak > 1e-11) || !std::isfinite(old.cost)) break;
        double alpha = std::min(1.,.25/peak);
        const double cutoff = old.cost*(1-1e-12);
        bool accepted = false;
        for (int trialIndex = 0; trialIndex < 8; ++trialIndex, alpha *= .5) {
            for (std::size_t i = 0; i < count; ++i) trial[i] = q[i]+alpha*direction[i];
            if (evaluate(trial,0,nullptr,cutoff).cost < cutoff) {
                q.swap(trial);
                damping = std::max(1e-9,.6*damping);
                accepted = true;
                break;
            }
        }
        if (!accepted) {
            damping *= 8;
            if (damping > 1) break;
        }
    }
    return finish(q);
}

// A motion that retraces its Cartesian waypoints can use the same joint
// states in reverse, including the exact starting posture. Recognize one
// cycle (and a possible partial final cycle) before fitting a long window.
std::optional<Path> FEPKinematics::retraceBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, const Pose& initial, bool repeated) const {
    if (targets.size() < 2) return {};
    const auto close = [&](const Pose& a, const Pose& b) {
        return a.matrix() == b.matrix() ||
               ((a.translation()-b.translation()).norm() <= 1e-5 && matchesPose(a,b));
    };
    const auto atHome = [&](const Pose& p) { return close(p,initial); };
    const auto first = std::find_if_not(targets.begin(),targets.end(),atHome);
    const auto length = targets.end()-first;
    const auto end = repeated ? first+length/2 : targets.end();
    const auto home = std::find_if(first,end,atHome);
    if (home == end) return {};
    const auto next = std::find_if_not(home+1,targets.end(),atHome);
    const std::size_t travel = static_cast<std::size_t>(home-first)+1;
    const std::size_t period = static_cast<std::size_t>(next-first);
    if (repeated != (period <= static_cast<std::size_t>(length)/2)) return {};
    const std::size_t peak = travel/2;
    // An odd number of travel steps includes a dwell at the turn. Extra
    // copies of the home pose between two excursions also use the start state.
    const auto phase = [period,travel](std::size_t i) {
        const std::size_t t = (i+1)%period;
        return t >= travel ? 0 : std::min(t,travel-t);
    };
    for (auto it = first+peak; it != targets.end(); ++it) {
        const auto t = phase(static_cast<std::size_t>(it-first));
        if (!close(*it,t ? first[t-1] : initial)) return {};
    }
    const std::vector<Pose> outbound(first,first+peak);
    auto leg = solvePath(outbound,start,maxStep);
    if (!leg) return {};
    std::vector<Pose> actual;
    actual.reserve(peak+1);
    actual.push_back(initial);
    for (const auto& state : *leg) actual.push_back(forward(state));
    Path path(static_cast<std::size_t>(first-targets.begin()),start);
    path.reserve(targets.size());
    for (auto it = first; it != targets.end(); ++it) {
        const auto t = phase(static_cast<std::size_t>(it-first));
        if (!matchesPose(*it,actual[t])) return {};
        path.push_back(t ? (*leg)[t-1] : start);
    }
    return path;
}

Path FEPKinematics::PathRefinement::fit(double& residual) const {
    Path forward = seed(false);
    auto path = solve(forward,residual);
    if (path.empty()) {
        Path backward = seed(true);
        path = solve(backward,residual);
        // Where both sweeps miss narrowly, a bridge between their postures
        // can move the fit onto a continuous branch through the blockage.
        if (path.empty() && residual < .002) {
            const Joints end = forward.back();
            for (std::size_t i = 0; i < count; ++i) {
                const double t = static_cast<double>(i+1)/count;
                backward[i] = (1-t)*forward[i]+t*backward[i];
                forward[i] = (1-t)*start+t*end;
            }
            path = solve(std::move(backward),residual,30);
            if (path.empty()) path = solve(std::move(forward),residual,30);
        }
    }
    return path;
}

// Linearize the pose manifold at every reference state. The task correction
// fixes six coordinates. Propagate the remaining coordinate forward, then
// choose compatible postures backward from the last target.
Path FEPKinematics::PathRefinement::tighten(Path q) const {
    struct Line { Joints center, axis; detail::RedundancyInterval travel; };
    std::vector<Line> lines(count);
    double trust = .25, previousCost = std::numeric_limits<double>::infinity();
    int stalled = 0;
    for (int it = 0; it < 20; ++it) {
        double excess = 0, errorPeak = 0;
        for (std::size_t i = 0; i < count; ++i) {
            Jacobian jacobian;
            const auto error = arm.poseError(targets[i],arm.evaluate(q[i],&jacobian));
            auto normal = (jacobian*jacobian.transpose()).eval();
            normal.diagonal().array() += 1e-10;
            Joints correction = jacobian.transpose()*normal.ldlt().solve(error);
            const double size = correction.lpNorm<Eigen::Infinity>();
            if (size > .2) correction *= .2/size;
            lines[i].center = q[i]+correction;
            lines[i].axis = detail::poseNullDirection(jacobian);
            errorPeak = std::max(errorPeak,error.norm());
            excess = std::max(excess,(q[i]-(i ? q[i-1] : start)).lpNorm<Eigen::Infinity>()-maxStep);
        }
        const auto propagate = [&](double slack) {
            detail::RedundancyInterval previous{0,0};
            Joints center = start, axis = Joints::Zero();
            for (auto& line : lines) {
                line.travel = {-trust,trust};
                for (int j = 0; j < 7; ++j)
                    if (!line.travel.intersect(line.axis[j],arm.lower_[j]-line.center[j]-slack,
                                               arm.upper_[j]-line.center[j]+slack)) return false;
                if (!detail::advanceRedundancy(previous,line.travel,axis,line.axis,line.center-center,
                                               maxStep+slack)) return false;
                previous = line.travel;
                center = line.center;
                axis = line.axis;
            }
            return true;
        };
        double slack = 0;
        if (!propagate(0)) {
            // If the current linearization cannot reach the requested bound,
            // reduce the maximum excess before taking the next linearization.
            slack = excess+errorPeak+1e-5;
            bool reachable = propagate(slack);
            for (int expansion = 0; !reachable && expansion < 8; ++expansion) {
                slack *= 2;
                reachable = propagate(slack);
            }
            if (!reachable) break;
            double low = 0;
            for (int k = 0; k < 7; ++k) {
                const double mid = .5*(low+slack);
                if (propagate(mid)) slack = mid;
                else low = mid;
            }
            if (!propagate(slack+1e-9)) break;
            slack += 1e-9;
        }
        double coordinate = std::clamp(0.,lines.back().travel.lo,lines.back().travel.hi);
        bool connected = true;
        for (std::size_t i = count; i-- > 0;) {
            q[i] = lines[i].center+coordinate*lines[i].axis;
            if (!i) break;
            auto allowed = lines[i-1].travel;
            const Joints delta = q[i]-lines[i-1].center;
            const double limit = maxStep+slack+1e-8;
            for (int j = 0; j < 7; ++j)
                if (!allowed.intersect(lines[i-1].axis[j],delta[j]-limit,delta[j]+limit)) {
                    connected = false;
                    break;
                }
            if (!connected) break;
            coordinate = std::clamp(0.,allowed.lo,allowed.hi);
        }
        if (!connected) break;
        if (slack < 1e-4 || it%4 == 0) {
            auto path = finish(q);
            if (!path.empty()) return path;
        }
        const double cost = evaluate(q,0,nullptr).cost;
        if (cost >= .999*previousCost) {
            if (++stalled > 4) break;
            trust *= .65;
        } else {
            stalled = 0;
            trust = std::min(.4,1.2*trust);
        }
        previousCost = cost;
    }
    return finish(q);
}

std::optional<Path> FEPKinematics::tightenBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, const Path& reference) const {
    if (reference.size() != targets.size() || reference.empty()) return {};
    double peak = 0;
    for (std::size_t i = 0; i < reference.size(); ++i)
        peak = std::max(peak,(reference[i]-(i ? reference[i-1] : start)).lpNorm<Eigen::Infinity>());
    if (peak > 2.5*maxStep) return {};
    Path result;
    result.reserve(targets.size());
    while (result.size() < targets.size()) {
        const auto offset = result.size(), left = targets.size()-offset, count = std::min<std::size_t>(left,512);
        const PathRefinement window{*this,targets.data()+offset,count,
                                    result.empty() ? start : result.back(),maxStep,maxStep};
        const Path seed(reference.begin()+offset,reference.begin()+offset+count);
        auto path = window.finish(seed);
        if (path.empty()) path = window.tighten(seed);
        if (path.empty() && peak <= 1.25*maxStep) {
            double residual = std::numeric_limits<double>::infinity();
            path = window.solve(seed,residual,50);
        }
        if (path.empty()) return {};
        const auto keep = left == count ? count : count-16;
        result.insert(result.end(),path.begin(),path.begin()+keep);
    }
    return result;
}

std::optional<Path> FEPKinematics::refineBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep) const {
    Path result;
    result.reserve(targets.size());
    double residual = std::numeric_limits<double>::infinity();
    const auto fitWindows = [&](std::size_t width, std::size_t overlap, double fitStep, bool coarse = false) {
        result.clear();
        while (result.size() < targets.size()) {
            const auto left = targets.size()-result.size(), count = std::min(left,width);
            const PathRefinement window{*this,targets.data()+result.size(),count,
                                        result.empty() ? start : result.back(),maxStep,fitStep};
            residual = std::numeric_limits<double>::infinity();
            const auto path = coarse ? window.solve(window.coarseSeed(),residual) : window.fit(residual);
            if (path.empty()) return false;
            const auto retain = left == count ? count : count-overlap;
            result.insert(result.end(),path.begin(),path.begin()+retain);
        }
        return true;
    };
    // Leave room for nonlinear correction first. When several axes saturate
    // together, the alternate fits can use the full step at every waypoint.
    if (fitWindows(128,16,.995*maxStep)) return result;
    // Avoid equivalent retries on short paths that missed by much more than
    // the reserved travel. This is a search budget heuristic.
    if (targets.size() < 32 && residual > .015*maxStep) return {};
    if (fitWindows(64,32,maxStep)) return result;
    if (targets.size() > 16 && fitWindows(16,8,maxStep)) return result;
    if (targets.size() >= 32 && fitWindows(128,16,maxStep,true)) return result;
    return {};
}

} // namespace fep
