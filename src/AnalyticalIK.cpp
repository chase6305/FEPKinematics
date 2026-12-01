#include <fep_kinematics/FEPKinematics.h>
#include "AngleRoots.h"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <utility>

namespace fep {
namespace {

using detail::AngleRoots;
using detail::cosineRoots;
using detail::sinusoidRoots;
using Eigen::Matrix3d;
using Eigen::Vector3d;
constexpr double kPi = 3.14159265358979323846;
constexpr double kTurn = 2*kPi;
// Partial joint costs and Eigen's full squaredNorm may sum in different orders.
constexpr double kCostSlack = 1+8*std::numeric_limits<double>::epsilon();

Matrix3d rotation(const Vector3d& axis, double angle) {
    return Eigen::AngleAxisd(angle, axis).toRotationMatrix();
}

// Choose the feasible representative of angle nearest to the seed.
std::optional<double> lift(double angle, double seed, double lower, double upper) {
    if (angle >= lower && angle <= upper && upper-lower < kTurn-4e-7) return angle;
    const double center = std::clamp(seed, lower, upper);
    double q = center + std::remainder(angle-center, kTurn);
    if (q < lower-2e-7) q += kTurn;
    else if (q > upper+2e-7) q -= kTurn;
    if (!std::isfinite(q) || q < lower-2e-7 || q > upper+2e-7) return {};
    return std::clamp(q, lower, upper);
}

// Solve dot(normal, R(axis, q) * v) = value by Rodrigues' formula.
AngleRoots coneAngles(const Vector3d& normal, const Vector3d& axis, const Vector3d& v,
                      double value, double freeAngle) {
    const Vector3d radial = v-axis.dot(v)*axis;
    return sinusoidRoots(normal.dot(radial),normal.dot(axis.cross(v)),
                         value-normal.dot(axis)*axis.dot(v),
                         2e-13*std::max(1e-12,normal.norm()*v.norm()),freeAngle);
}

// Near a straight elbow, v is almost parallel to the fifth joint. Computing
// the small wrist tilt as acos(1-epsilon) corrupts the following q5 solve.
// Use |h| = |v| to obtain the sine from the small transverse components.
AngleRoots wristAngles(const Vector3d& fifth, const Vector3d& sixth,
                       const Vector3d& h, const Vector3d& v, double preferred) {
    const double transverse2 = fifth.cross(v).squaredNorm();
    if (transverse2 > 1e-6*v.squaredNorm())
        return coneAngles(fifth,sixth,h,fifth.dot(v),preferred);
    const double axes = fifth.dot(sixth), h6 = sixth.dot(h), v5 = fifth.dot(v);
    const double c = fifth.dot(h)-axes*h6, s = fifth.dot(sixth.cross(h));
    const double rhs = v5-axes*h6, radius = std::hypot(c,s);
    const double tol = 2e-13*std::max(1e-12,h.norm());
    if (radius <= tol || std::abs(rhs) > radius+tol)
        return coneAngles(fifth,sixth,h,v5,preferred);
    const double axial = h6-axes*v5;
    const double sin2 = std::max(0.0,(1-axes*axes)*transverse2-axial*axial);
    const double phase = std::atan2(s,c), tilt = std::atan2(std::sqrt(sin2),rhs);
    if (tilt == 0 || tilt == kPi) return {phase+tilt};
    return {phase+tilt,phase-tilt};
}

double signedAngle(const Vector3d& axis, const Vector3d& from, const Vector3d& to) {
    const Vector3d a = from - axis.dot(from)*axis, b = to - axis.dot(to)*axis;
    return std::atan2(axis.dot(a.cross(b)), a.dot(b));
}

double axialAngle(const Vector3d& axis, const Matrix3d& r) {
    const Vector3d x = axis.unitOrthogonal();
    return signedAngle(axis, x, r*x);
}

std::optional<Vector3d> intersection(const Vector3d& p, const Vector3d& u,
                                     const Vector3d& q, const Vector3d& v) {
    const Vector3d n = u.cross(v);
    if (n.norm() < 1e-8) return {};
    const Vector3d point = p + u*((q-p).cross(v).dot(n)/n.squaredNorm());
    if ((point-q).cross(v).norm() > 1e-9) return {};
    return point;
}

// Extrema of |u + R(axis,q)v| over one joint's allowed interval. The squared
// length is a sinusoid, so only endpoints and the two stationary phases matter.
Eigen::Vector2d lengthRange(const Vector3d& u, const Vector3d& axis, const Vector3d& v,
                            double lower, double upper) {
    const Vector3d along = axis.dot(v)*axis, radial = v-along;
    const double mean = (u+along).squaredNorm()+radial.squaredNorm();
    const double c = 2*u.dot(radial), s = 2*u.dot(axis.cross(radial));
    const double amplitude = std::hypot(c,s);
    double lo = mean-amplitude, hi = mean+amplitude;
    if (upper-lower < kTurn) {
        const auto at = [&](double q) { return mean+c*std::cos(q)+s*std::sin(q); };
        const double a = at(lower), b = at(upper);
        const double phase = std::atan2(s,c), half = .5*(upper-lower), center = lower+half;
        if (std::abs(std::remainder(phase-center,kTurn)) > half+1e-12) hi = std::max(a,b);
        if (std::abs(std::remainder(phase+kPi-center,kTurn)) > half+1e-12) lo = std::min(a,b);
    }
    return {std::sqrt(std::max(0.0,lo)), std::sqrt(std::max(0.0,hi))};
}

bool samePhase(const Joints& a, const Joints& b) {
    double cost = 0;
    for (int i = 0; i < 7; ++i) {
        double d = a[i]-b[i];
        if (std::abs(d) > kPi) d = std::remainder(d,kTurn);
        cost += d*d;
        if (cost >= 1e-14) return false;
    }
    return true;
}

// Coincident revolute axes constrain only the signed sum of their angles.
// Project the seed onto that plane inside the actual joint limits.
struct CoupledAxis { int index; double sign; };

bool distributePhase(double phase, std::initializer_list<CoupledAxis> axes,
                     const Joints& seed, const Joints& lo, const Joints& hi, Joints& q) {
    double minSum = 0, maxSum = 0, seedSum = 0;
    for (auto [i,sign] : axes) {
        minSum += sign > 0 ? lo[i] : -hi[i];
        maxSum += sign > 0 ? hi[i] : -lo[i];
        seedSum += sign*std::clamp(seed[i],lo[i],hi[i]);
    }
    const auto nearest = lift(phase,seedSum,minSum,maxSum);
    if (!nearest) return false;
    double best = std::numeric_limits<double>::infinity();
    // The distance to the seed is convex in the sum. Joint stops can
    // make a neighbouring wrap cheaper than the closest sum alone.
    for (double sum : {*nearest,*nearest-kTurn,*nearest+kTurn}) {
        if (sum < minSum-1e-10 || sum > maxSum+1e-10) continue;
        Joints trial = q;
        std::array<bool,7> fixed{};
        for (std::size_t pass = 0; pass < axes.size(); ++pass) {
            double remainder = sum;
            int free = 0;
            for (auto [i,sign] : axes) {
                remainder -= sign*(fixed[i] ? trial[i] : seed[i]);
                if (!fixed[i]) ++free;
            }
            if (!free) break;
            const double shift = remainder/free;
            double achieved = 0;
            for (auto [i,sign] : axes) {
                if (!fixed[i]) trial[i] = std::clamp(seed[i]+sign*shift,lo[i],hi[i]);
                achieved += sign*trial[i];
            }
            if (std::abs(achieved-sum) <= 1e-10) {
                double distance = 0;
                for (auto axis : axes) distance += std::pow(trial[axis.index]-seed[axis.index],2);
                if (distance < best) { best = distance; q = trial; }
                break;
            }
            // If the clamped sum is too high, the lower stops remain binding
            // as the shift decreases. The upper stops bind in the other case.
            for (auto [i,sign] : axes) {
                const double raw = sign*seed[i]+shift;
                if ((achieved > sum && raw < sign*trial[i]) ||
                    (achieved < sum && raw > sign*trial[i])) fixed[i] = true;
            }
        }
    }
    return std::isfinite(best);
}

} // namespace

void FEPKinematics::prepareAnalytical() {
    AnalyticalGeometry geo;
    Eigen::Matrix<double, 6, 7> jacobian;
    geo.home = evaluate(Joints::Zero(), &jacobian);
    std::array<Vector3d, 7> p;
    for (int i = 0; i < 7; ++i) {
        geo.axes[i] = jacobian.col(i).tail<3>();
        // Project the home tip onto the axis, using Jv = z x (tip - p).
        p[i] = geo.home.translation() + geo.axes[i].cross(jacobian.col(i).head<3>());
    }
    const auto& a = geo.axes;
    const auto shoulder = intersection(p[0], a[0], p[1], a[1]);
    const auto wrist = intersection(p[4], a[4], p[5], a[5]);
    if (!shoulder || !wrist || (*shoulder-p[2]).cross(a[2]).norm() > 1e-9 ||
        a[1].cross(a[2]).norm() < 1e-8) return;
    geo.shoulder = *shoulder;
    geo.wrist = *wrist;
    geo.elbow = p[3] + a[3]*a[3].dot(*shoulder-p[3]);
    if ((geo.elbow-*shoulder).norm() < 1e-9 || (*wrist-p[3]).cross(a[3]).norm() < 1e-9) return;
    geo.lastAxisPoint = p[6];
    // Only the right-hand side of the elbow equation changes with the target.
    const Vector3d arm = geo.elbow-geo.shoulder, forearm = geo.wrist-geo.elbow;
    const double c = arm.dot(forearm-a[3].dot(forearm)*a[3]);
    const double s = arm.dot(a[3].cross(forearm));
    geo.elbowOffset = arm.dot(a[3])*a[3].dot(forearm);
    geo.elbowRadius = std::hypot(c,s);
    geo.elbowPhase = std::atan2(s,c);
    geo.elbowTolerance = 2e-13*std::max(1e-12,arm.norm()*forearm.norm());
    if (std::abs(a[1].dot(a[0])) < 1e-12 && std::abs(a[1].dot(a[2])) < 1e-12)
        geo.shoulderPhase = signedAngle(a[1],a[2],a[0]);
    geo.armLengths = lengthRange(geo.elbow-geo.shoulder, a[3], geo.wrist-geo.elbow, lower_[3], upper_[3]);
    geo.maxWristToTip = lengthRange(p[6]-geo.home.translation(), -a[6], geo.wrist-p[6],
                                    lower_[6], upper_[6]).y();
    analytical_ = geo;
}

bool FEPKinematics::withinWristReach(const Pose& target, const Joints& start, double jointTravel,
                                     bool positionOnly) const {
    if (!analytical_) return true;
    const auto& g = *analytical_;
    Eigen::Vector2d arm = g.armLengths;
    double lo7 = lower_[6], hi7 = upper_[6];
    if (jointTravel < kTurn) {
        arm = lengthRange(g.elbow-g.shoulder, g.axes[3], g.wrist-g.elbow,
                          std::max(lower_[3],start[3]-jointTravel), std::min(upper_[3],start[3]+jointTravel));
        lo7 = std::max(lo7,start[6]-jointTravel);
        hi7 = std::min(hi7,start[6]+jointTravel);
    } else if (positionOnly) {
        return true;  // inPositionWorkspace already checked the unrestricted TCP radius.
    }
    // Translation tolerance plus the wrist displacement allowed by angular tolerance.
    const double margin = 2e-5*(1+g.maxWristToTip);
    if (positionOnly) {
        const double toolRadius = lengthRange(g.lastAxisPoint-g.home.translation(), -g.axes[6],
                                              g.wrist-g.lastAxisPoint, lo7, hi7).y();
        const double radius = (target.translation()-g.shoulder).norm();
        return radius <= arm.y()+toolRadius+margin && radius+toolRadius+margin >= arm.x();
    }
    const Vector3d shoulder = g.home*(target.inverse()*g.shoulder);
    const auto wrist = lengthRange(g.lastAxisPoint-shoulder, -g.axes[6], g.wrist-g.lastAxisPoint, lo7, hi7);
    return wrist.x() <= arm.y()+margin && wrist.y()+margin >= arm.x();
}

std::vector<Joints> FEPKinematics::solveAnalytical(const Pose& target, double q7,
                                                   const Joints& seed) const {
    if (!analytical_ || !seed.allFinite() || !inWorkspace(target) ||
        !std::isfinite(q7) || q7 < lower_[6] || q7 > upper_[6]) return {};
    return analyticalBranches(target, target*analytical_->home.inverse(), q7, std::nullopt, seed);
}

std::vector<Joints> FEPKinematics::analyticalBranches(const Pose& target, const Pose& displacement, double q7,
        std::optional<double> fixedQ4, const Joints& seed, std::optional<double> nearestCost,
        double shoulderAxisTolerance) const {
    double costLimit = nearestCost.value_or(std::numeric_limits<double>::infinity())*kCostSlack;
    const auto& g = *analytical_;
    const auto& a = g.axes;
    // Cancel the home flange and the known seventh space-axis rotation.
    Pose undo7 = Pose::Identity();
    undo7.linear() = rotation(a[6], -q7);
    undo7.translation() = g.lastAxisPoint - undo7.linear()*g.lastAxisPoint;
    const Pose six = displacement * undo7;
    const Vector3d w = six*g.wrist - g.shoulder;
    const Vector3d h = six.linear().transpose()*w;
    const Vector3d arm = g.elbow-g.shoulder, forearm = g.wrist-g.elbow;
    const Joints preferred = seed.cwiseMax(lower_).cwiseMin(upper_);
    const double elbowDot = 0.5*(w.squaredNorm()-arm.squaredNorm()-forearm.squaredNorm());
    const auto squared = [](double x) { return x*x; };
    const double wristCost = squared(q7-seed[6]);
    std::vector<Joints> out;
    const auto elbows = fixedQ4 ? AngleRoots{*fixedQ4}
                                : cosineRoots(g.elbowPhase,g.elbowRadius,elbowDot-g.elbowOffset,
                                              g.elbowTolerance,preferred[3]);
    for (double q4 : elbows) {
        const auto elbow = fixedQ4 ? fixedQ4 : lift(q4, seed[3], lower_[3], upper_[3]);
        if (!elbow) continue;
        const double elbowCost = wristCost+squared(*elbow-seed[3]);
        if (elbowCost > costLimit) continue;
        const Matrix3d r4 = rotation(a[3], q4);
        // R5 R6 h = R4^T arm + forearm; dot with a5 eliminates q5.
        const Vector3d v = r4.transpose()*arm + forearm;
        const Vector3d elbowAxis = r4*a[4];
        const double axisTilt = a[2].cross(elbowAxis).norm();
        const double wristRadius = a[4].cross(v).norm();
        const double elbowSign = a[2].dot(elbowAxis) >= 0 ? 1 : -1;
        const auto reconstruct = [&](double q6, bool prescribed) {
            const auto wrist6 = lift(q6, seed[5], lower_[5], upper_[5]);
            if (!wrist6) return;
            const double wrist6Cost = elbowCost+squared(*wrist6-seed[5]);
            if (wrist6Cost > costLimit) return;
            const Matrix3d r6 = rotation(a[5], q6);
            const Vector3d from = r6*h;
            // In the prescribed-angle retry, nearly coincident axes can share
            // phase within the Cartesian tolerance. FK checks the resulting pose.
            const bool free5 = wristRadius < (prescribed && axisTilt <= 1e-5 ? 5e-6 : 1e-10);
            const bool coaxialElbow = free5 && axisTilt < (prescribed ? 1e-5 : 1e-9);
            const double q5 = (free5 || (prescribed && lower_[4] == upper_[4])) ? preferred[4] : signedAngle(a[4], from, v);
            const auto wrist5 = lift(q5, seed[4], lower_[4], upper_[4]);
            if (!wrist5) return;
            const double wrist5Cost = wrist6Cost+squared(*wrist5-seed[4]);
            if (wrist5Cost > costLimit) return;
            const Matrix3d shoulder = six.linear()*r6.transpose()*rotation(a[4], -q5)*r4.transpose();
            const Vector3d dest = shoulder*a[2];
            const auto shoulders = [&]() {
                if (!g.shoulderPhase) return coneAngles(a[0],a[1],a[2],a[0].dot(dest),preferred[1]);
                // For orthogonal shoulder axes the offset is the angle
                // between two unit vectors. atan2 preserves tiny tilts at
                // gimbal lock that acos of their rounded dot product loses.
                const double tilt = std::atan2(a[0].cross(dest).norm(),a[0].dot(dest));
                if (tilt < 1e-12 || kPi-tilt < 1e-12) return AngleRoots{*g.shoulderPhase+tilt};
                return AngleRoots{*g.shoulderPhase+tilt,*g.shoulderPhase-tilt};
            }();
            for (double q2 : shoulders) {
                const auto shoulder2 = lift(q2, seed[1], lower_[1], upper_[1]);
                if (!shoulder2) continue;
                const double shoulderCost = wrist5Cost+squared(*shoulder2-seed[1]);
                if (shoulderCost > costLimit) continue;
                const Matrix3d r2 = rotation(a[1], q2);
                const Vector3d axis3 = r2*a[2];
                Joints q;
                q << 0, *shoulder2, 0, *elbow, *wrist5, *wrist6, q7;
                if (a[0].cross(axis3).norm() < shoulderAxisTolerance) {
                    const double phase = axialAngle(a[0], shoulder*r2.transpose());
                    const double sign = a[0].dot(axis3) >= 0 ? 1 : -1;
                    const bool feasible = coaxialElbow
                        ? distributePhase(phase+sign*elbowSign*q5,{{0,1},{2,sign},{4,sign*elbowSign}},
                                          seed,lower_,upper_,q)
                        : distributePhase(phase,{{0,1},{2,sign}},seed,lower_,upper_,q);
                    if (!feasible) continue;
                } else {
                    const double q1 = signedAngle(a[0], axis3, dest);
                    const auto first = lift(q1, seed[0], lower_[0], upper_[0]);
                    if (!first || shoulderCost+squared(*first-seed[0]) > costLimit) continue;
                    const double q3 = axialAngle(a[2], r2.transpose()*rotation(a[0], -q1)*shoulder);
                    q[0] = *first;
                    if (coaxialElbow) {
                        if (!distributePhase(q3+elbowSign*q5,{{2,1},{4,elbowSign}},seed,lower_,upper_,q)) continue;
                    } else {
                        const auto third = lift(q3,seed[2],lower_[2],upper_[2]);
                        if (!third) continue;
                        q[2] = *third;
                    }
                }
                const double travel = nearestCost ? (q-seed).squaredNorm() : 0;
                if (nearestCost && (travel > *nearestCost || (!out.empty() && travel == *nearestCost))) continue;
                const Pose actual = forward(q);
                if ((actual.translation()-target.translation()).norm() > 1e-5 ||
                    Eigen::AngleAxisd(actual.linear()*target.linear().transpose()).angle() > 1e-5) continue;
                if (nearestCost) {
                    out.assign(1,q);
                    nearestCost = travel;
                    costLimit = travel*kCostSlack;
                } else if (std::none_of(out.begin(),out.end(),[&](const Joints& other) {
                    return samePhase(q,other);
                })) out.push_back(q);
            }
        };
        const auto previousCount = out.size();
        for (double q6 : wristAngles(a[4],a[5],h,v,preferred[5])) reconstruct(q6,false);
        if (out.size() == previousCount) {
            // Near a straight elbow the transverse vector can lose the known
            // wrist angle. Reconstruct directly with that angle and recheck FK.
            if (lower_[5] == upper_[5]) reconstruct(lower_[5],true);
            else if (lower_[4] == upper_[4]) {
                const double q6 = a[5].cross(h).squaredNorm() <= 1e-24*h.squaredNorm() ? preferred[5]
                                : signedAngle(a[5],h,rotation(a[4],-lower_[4])*v);
                reconstruct(q6,true);
            }
        }
    }
    if (out.size() > 1) std::stable_sort(out.begin(), out.end(), [&](const Joints& x, const Joints& y) {
        return (x-seed).squaredNorm() < (y-seed).squaredNorm();
    });
    return out;
}

std::vector<Joints> FEPKinematics::solveFixedQ4(const Pose& target, double q4,
                                               const Joints& seed) const {
    if (!analytical_ || !seed.allFinite() || !inWorkspace(target) ||
        !std::isfinite(q4) || q4 < lower_[3] || q4 > upper_[3]) return {};
    return elbowBranches(target,target*analytical_->home.inverse(),q4,seed,std::nullopt);
}

std::vector<Joints> FEPKinematics::elbowBranches(const Pose& target, const Pose& displacement,
        double q4, const Joints& seed, std::optional<double> nearestCost) const {
    const auto& g = *analytical_;
    const Vector3d arm = g.elbow-g.shoulder, forearm = g.wrist-g.elbow;
    const Matrix3d elbowRotation = rotation(g.axes[3],q4);
    const double length2 = (arm+elbowRotation*forearm).squaredNorm();

    // In the target's home coordinates the possible wrist centers lie on a
    // circle about axis 7. Fixed q4 fixes their distance from the shoulder.
    const Vector3d u = g.lastAxisPoint - displacement.inverse()*g.shoulder;
    const Vector3d v = g.wrist - g.lastAxisPoint;
    const double dot = 0.5*(length2-u.squaredNorm()-v.squaredNorm());
    std::vector<Joints> results;
    const double preferred = std::clamp(seed[6],lower_[6],upper_[6]);
    const double tilt2 = g.axes[2].cross(elbowRotation*g.axes[4]).squaredNorm();
    const auto roots = [&]() {
        if (tilt2 <= 1e-20 || tilt2 >= 1e-6) return coneAngles(u,-g.axes[6],v,dot,preferred);
        // With nearly coincident elbow axes, a small error in the wrist
        // circle root is amplified by the subsequent angular decomposition.
        using V = Eigen::Matrix<long double,3,1>;
        const Eigen::Matrix<long double,3,3> relative =
            target.linear().cast<long double>()*g.home.linear().cast<long double>().transpose();
        const V shoulder = g.home.translation().cast<long double>() +
            relative.transpose()*(g.shoulder.cast<long double>()-target.translation().cast<long double>());
        const V a = -g.axes[6].cast<long double>(), center = g.lastAxisPoint.cast<long double>()-shoulder;
        const V radius = g.wrist.cast<long double>()-g.lastAxisPoint.cast<long double>();
        const V span = arm.cast<long double>() +
            Eigen::AngleAxis<long double>(q4,g.axes[3].cast<long double>())*forearm.cast<long double>();
        const long double value = .5L*(span.squaredNorm()-center.squaredNorm()-radius.squaredNorm());
        return sinusoidRoots(center.dot(radius-a.dot(radius)*a),center.dot(a.cross(radius)),
                             value-center.dot(a)*a.dot(radius),
                             2e-13L*std::max(1e-12L,center.norm()*radius.norm()),preferred);
    }();
    for (double angle : roots) {
        const auto q7 = lift(angle, seed[6], lower_[6], upper_[6]);
        if (!q7) continue;
        auto branches = analyticalBranches(target,displacement,*q7,q4,seed,nearestCost);
        if (nearestCost) {
            if (!branches.empty()) {
                const double travel = (branches.front()-seed).squaredNorm();
                if (results.empty() || travel < *nearestCost) {
                    nearestCost = travel;
                    results = std::move(branches);
                }
            }
            continue;
        }
        for (const auto& q : branches) {
            if (std::none_of(results.begin(), results.end(), [&](const Joints& other) {
                    return samePhase(q,other);
                })) results.push_back(q);
        }
    }
    if (results.size() > 1) std::stable_sort(results.begin(), results.end(), [&](const Joints& x, const Joints& y) {
        return (x-seed).squaredNorm() < (y-seed).squaredNorm();
    });
    return results;
}

std::optional<Joints> FEPKinematics::solvePose(const Pose& target, const Joints& seed) const {
    return searchPose(target,seed,true);
}

std::optional<Joints> FEPKinematics::searchPose(const Pose& target, const Joints& seed, bool recover) const {
    if (!analytical_ || !seed.allFinite() || !inWorkspace(target) ||
        !withinWristReach(target,seed,kTurn,false)) return {};
    if ((seed.array() >= lower_.array()).all() && (seed.array() <= upper_.array()).all() &&
        (forward(seed).matrix()-target.matrix()).cwiseAbs().maxCoeff() <= 1e-12) return seed;
    std::optional<Joints> best;
    double cost = std::numeric_limits<double>::infinity();
    const auto consider = [&](const std::vector<Joints>& candidates) {
        if (candidates.empty()) return;
        const double candidateCost = (candidates.front()-seed).squaredNorm();
        if (candidateCost < cost) {
            best = candidates.front();
            cost = candidateCost;
        }
    };
    const double center = std::clamp(seed[6], lower_[6], upper_[6]);
    const Pose displacement = target*analytical_->home.inverse();
    const auto tryWrist = [&](double q7) {
        const auto angle = lift(q7, seed[6], lower_[6], upper_[6]);
        if (!angle || (*angle-seed[6])*(*angle-seed[6]) >= cost) return;
        consider(analyticalBranches(target,displacement,*angle,std::nullopt,seed,cost));
    };
    tryWrist(center);
    if (cost <= 1e-20) return best;
    const auto tryElbow = [&](double q4) {
        if ((q4-seed[3])*(q4-seed[3]) < cost) consider(elbowBranches(target,displacement,q4,seed,cost));
    };
    tryElbow(std::clamp(seed[3], lower_[3], upper_[3]));
    // Include exact elbow-limit solutions: a narrow feasible interval in q7
    // may end between grid points. Other joint limits can still hide an interval.
    if (std::isfinite(lower_[3])) {
        tryElbow(lower_[3]);
        tryElbow(upper_[3]);
    }
    const double lower = std::max(lower_[6], std::min(center-kPi, upper_[6]-kTurn));
    const double upper = std::min(upper_[6], lower+kTurn);
    constexpr int divisions = 2*wristCellCount;
    double step = (upper-lower)/divisions;
    WristMask cells = ~WristMask{0};
    // Form the mask only when the current cost allows a substantial grid search.
    // For very large windings, rounding lower+i*step can move a sample out of its cell.
    const double windowRounding = std::numeric_limits<double>::epsilon()*std::max(std::abs(lower),std::abs(upper));
    if (step > 0 && windowRounding < 1e-10 && (!best || cost > (16*step)*(16*step))) {
        Joints lo = lower_, hi = upper_;
        lo[6] = lower;
        hi[6] = upper;
        if (!withinWristLimits(target,lo,hi,&cells)) return best;
    }
    for (int i = 0; i <= divisions && step > 0; ++i) {
        if (cells & (WristMask{1} << std::min(i/2,wristCellCount-1))) tryWrist(lower+i*step);
    }
    for (int i = 0; i < 8 && best && step > 0; ++i) {
        const double q7 = (*best)[6];
        step *= 0.5;
        tryWrist(q7-step);
        tryWrist(q7+step);
    }
    if (best || !recover) return best;
    // When several stops squeeze the feasible q7 interval, a different
    // redundancy coordinate can intersect it at an exact limit.
    for (int joint : {4,5}) {
        for (double fixed : {lower_[joint],upper_[joint],std::clamp(seed[joint],lower_[joint],upper_[joint])})
            if (std::isfinite(fixed)) consider(fixedWrist(target,joint,fixed,seed));
    }
    if (best) return best;
    return recoverPose(target,displacement,seed,lower,upper);
}

std::optional<Joints> FEPKinematics::recoverPose(const Pose& target, const Pose& displacement,
        const Joints& seed, double lowerWrist, double upperWrist) const {
    // A feasible redundancy interval can fit between two samples when
    // multiple joints are near their stops. Use a relaxed model to find
    // nearby closed-form branches, then certify on the original geometry.
    FEPParameters relaxed = parameters_;
    for (auto& joint : relaxed.joints) { joint.lower -= .18; joint.upper += .18; }
    const FEPKinematics guide(std::move(relaxed));
    struct Witness { double violation; Joints q; };
    std::vector<Witness> samples;
    const auto probe = [&](double wrist, bool collect) {
        Witness best{std::numeric_limits<double>::infinity(),seed};
        for (const auto& q : guide.analyticalBranches(target,displacement,wrist,std::nullopt,seed)) {
            const double error = (q-q.cwiseMax(lower_).cwiseMin(upper_)).squaredNorm();
            if (error < best.violation) best = {error,q};
            if (collect) samples.push_back({error,q});
        }
        return best;
    };
    constexpr int divisions = 32;
    const double spacing = (upperWrist-lowerWrist)/divisions;
    probe(std::clamp(seed[6],lowerWrist,upperWrist),true);
    for (int i = 0; i <= divisions; ++i) probe(lowerWrist+i*spacing,true);
    const auto certify = [&](const Joints& candidate) -> std::optional<Joints> {
        auto state = iterateTask<6>(target,candidate,lower_,upper_,40);
        if (!state) return {};
        // DLS supplies a redundancy estimate. Only branches from a fixed-q7
        // or fixed-q4 closed-form solve on the actual limits are returned.
        for (double offset : {0.0,1e-6,-1e-6,1e-5,-1e-5,1e-4,-1e-4,1e-3,-1e-3}) {
            auto wrist = solveAnalytical(target,std::clamp((*state)[6]+offset,lower_[6],upper_[6]),seed);
            auto elbow = solveFixedQ4(target,std::clamp((*state)[3]+offset,lower_[3],upper_[3]),seed);
            if (!wrist.empty() && (elbow.empty() ||
                (wrist.front()-seed).squaredNorm() <= (elbow.front()-seed).squaredNorm())) return wrist.front();
            if (!elbow.empty()) return elbow.front();
        }
        return {};
    };
    const auto refine = [&]() -> std::optional<Joints> {
        std::sort(samples.begin(),samples.end(),[](const Witness& a, const Witness& b) {
            return a.violation < b.violation;
        });
        std::vector<Joints> tried;
        std::vector<Eigen::Vector2d> wrists;
        for (auto witness : samples) {
            if (std::any_of(tried.begin(),tried.end(),[&](const Joints& other) {
                    return (witness.q-other).squaredNorm() < .18*.18;
                })) continue;
            tried.push_back(witness.q);
            if (auto q = certify(witness.q)) return q;
            double span = spacing;
            for (int i = 0; i < 18 && witness.violation > 1e-18; ++i) {
                span *= .5;
                const double wrist = witness.q[6];
                for (double side : {-span,span}) {
                    auto next = probe(std::clamp(wrist+side,lowerWrist,upperWrist),false);
                    if (next.violation < witness.violation) witness = next;
                }
            }
            if (auto q = certify(witness.q)) return q;
            wrists.push_back(witness.q.segment<2>(4));
            if (tried.size() == 4) break;
        }
        // A narrow q7 interval can span a much wider range in q5 or q6.
        for (const auto& angles : wrists) {
            for (int joint : {4,5}) {
                const double angle = std::clamp(angles[joint-4],lower_[joint],upper_[joint]);
                const auto states = fixedWrist(target,joint,angle,seed);
                if (!states.empty()) return states.front();
            }
        }
        return {};
    };
    if (auto q = refine()) return q;

    const auto pairs = shoulderAnglePairs(displacement,seed);
    // Try the exact decomposition first. Close to gimbal lock, redistributing
    // the coupled shoulder angles can also meet the final FK tolerances.
    for (double shoulderTolerance : {1e-8,1e-5}) {
        std::optional<Joints> best;
        double cost = std::numeric_limits<double>::infinity();
        for (const auto& [elbow,wrist] : pairs) {
            const auto states = analyticalBranches(target,displacement,wrist,elbow,seed,
                                                  std::numeric_limits<double>::infinity(),shoulderTolerance);
            if (states.empty()) continue;
            const double travel = (states.front()-seed).squaredNorm();
            if (travel < cost) { best = states.front(); cost = travel; }
        }
        if (best) return best;
    }
    samples.clear();
    for (const auto& pair : pairs) probe(pair.second,true);
    return refine();
}

} // namespace fep
