#include <fep_kinematics/FEPKinematics.h>

#include "JointNullspace.h"
#include <Eigen/Cholesky>
#include <algorithm>
#include <cmath>
#include <limits>

namespace fep {
namespace {

using V3 = Eigen::Vector3d;
using V4 = Eigen::Vector4d;

struct ShoulderSample {
    V3 point, thirdAxis;
    std::array<V3,4> column, axis;
    std::array<std::array<V3,4>,4> curvature;
};

V4 suffixSums(V4 x) {
    for (int j = 2; j >= 0; --j) x[j] += x[j+1];
    return x;
}

struct DistalChain {
    const FEPParameters& model;
    V3 shoulderInFrame3;
    V4 cosTwist, sinTwist, lengths, lengthIncrements;
    double uncertainty;

    DistalChain(const FEPParameters& parameters, const V3& shoulder)
        : model(parameters), uncertainty(0) {
        Pose frame = model.base;
        for (int j = 0; j < 3; ++j) {
            const auto& row = model.joints[j];
            // Rotating about an axis at distance d can displace this fixed
            // landmark by at most 2d. Include non-exact shoulder intersections.
            uncertainty += 2*frame.linear().col(2).cross(shoulder-frame.translation()).norm();
            frame.rotate(Eigen::AngleAxisd(row.theta,V3::UnitZ()));
            frame.translate(V3(row.a,0,row.d));
            frame.rotate(Eigen::AngleAxisd(row.alpha,V3::UnitX()));
        }
        shoulderInFrame3 = frame.inverse()*shoulder;
        double length = shoulderInFrame3.norm();
        for (int j = 0; j < 4; ++j) {
            const auto& row = model.joints[j+3];
            cosTwist[j] = std::cos(row.alpha);
            sinTwist[j] = std::sin(row.alpha);
            lengths[j] = length;
            lengthIncrements[j] = j ? length-lengths[j-1] : length;
            length += std::hypot(row.a,row.d);
        }
    }

    // Apply the four inverse DH steps. The point and its partial derivatives
    // always use the same frame. A later derivative acts by an axis cross product.
    ShoulderSample sample(const V4& q) const {
        ShoulderSample s;
        s.point = shoulderInFrame3;
        s.thirdAxis = V3(0,std::sin(model.joints[2].alpha),std::cos(model.joints[2].alpha));
        for (int j = 0; j < 4; ++j) {
            const auto& row = model.joints[j+3];
            const double angle = q[j]+row.theta, c = std::cos(angle), t = std::sin(angle);
            const double ca = cosTwist[j], sa = sinTwist[j];
            Eigen::Matrix3d rotation;
            rotation << c,t,0, -t*ca,c*ca,sa, t*sa,-c*sa,ca;
            s.thirdAxis = rotation*s.thirdAxis;
            s.point = rotation*s.point - V3(row.a,sa*row.d,ca*row.d);
            for (int k = 0; k < j; ++k) {
                s.column[k] = rotation*s.column[k];
                s.axis[k] = rotation*s.axis[k];
            }
            s.axis[j] = V3(0,-sa,-ca);
            s.column[j] = s.axis[j].cross(s.point+V3(row.a,0,0));
        }
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j <= i; ++j) s.curvature[i][j] = s.axis[i].cross(s.column[j]);
        return s;
    }
};

// For a joint-linear edge, R'(0) is the sum of seven joint-axis velocities.
// Express the first two axes in the observed mid-orientation, and the other
// five in frame 7. This shares the last four increments with the shoulder
// displacement. A projection onto (linear, angular) bounds both together.
struct StepProjection {
    V3 linear, angular;
    double target, first, proximal, linearNorm, angularNorm;
};

struct RotationBounds {
    std::array<StepProjection,12> projections;
    int count = 0;
    V3 axis1;
    double error, secondStep, thirdStep, firstDotLimit, thirdDotLimit;

    RotationBounds(const DistalChain& chain, const Pose& before, const Pose& after,
                   const Joints& start, double travel, double maxStep, V4 nominal,
                   const V3& mean, const V3& delta, const V4& step, double roundoff) {
        const auto& model = chain.model;
        const Eigen::Matrix3d a = before.linear()*model.tip.linear().transpose();
        const Eigen::Matrix3d b = after.linear()*model.tip.linear().transpose();
        const Eigen::AngleAxisd turn(a.transpose()*b);
        const double halfAngle = .5*turn.angle();
        const Eigen::Matrix3d mid = a*Eigen::AngleAxisd(halfAngle,turn.axis());
        const V3 angular = 2*std::sin(halfAngle)*turn.axis();
        V3 proximalSteps;
        for (int j = 0; j < 3; ++j)
            proximalSteps[j] = std::min(maxStep,model.joints[j].upper-model.joints[j].lower);
        secondStep = proximalSteps.y();
        thirdStep = proximalSteps.z();
        const double h = step.sum()+proximalSteps.sum();
        // ||R'''|| <= h³ controls the difference from the midpoint tangent.
        // The true midpoint differs from the observed geodesic midpoint by
        // at most h²/8 plus the distance from chord midpoint to geodesic.
        const double midError = h*h/8+1-std::cos(halfAngle)+1e-4+roundoff;
        error = h*h*h/24+h*midError+1e-4+roundoff;

        const auto& first = model.joints[0];
        const double lo = std::max(first.lower,start[0]-travel);
        const double hi = std::min(first.upper,start[0]+travel);
        const double radius = .5*(hi-lo);
        firstDotLimit = std::abs(std::cos(first.alpha))+midError;
        thirdDotLimit = std::abs(std::cos(model.joints[1].alpha))+1e-7;
        axis1 = mid.transpose()*model.base.linear().col(2);
        const V3 axis2 = mid.transpose()*model.base.linear()*
            Eigen::AngleAxisd(first.theta+.5*(lo+hi),V3::UnitZ())*
            Eigen::AngleAxisd(first.alpha,V3::UnitX())*V3::UnitZ();

        // Pick useful separating directions near the observed shoulder. This
        // fit only ranks projections. The inequalities below cover every cell.
        for (int i = 0; i < 3; ++i) {
            const auto s = chain.sample(nominal);
            Eigen::Matrix<double,3,4> jacobian;
            for (int j = 0; j < 4; ++j) jacobian.col(j) = s.column[j];
            Eigen::Matrix3d normal = jacobian*jacobian.transpose();
            normal.diagonal().array() += 1e-4;
            const V4 correction = jacobian.transpose()*normal.ldlt().solve(mean-s.point);
            nominal += correction.cwiseMax(-.3).cwiseMin(.3);
        }
        const auto s = chain.sample(nominal);
        using Jacobian = Eigen::Matrix<double,6,7>;
        Jacobian jacobian = Jacobian::Zero();
        jacobian.bottomRows<3>().col(0) = axis1;
        jacobian.bottomRows<3>().col(1) = axis2;
        jacobian.bottomRows<3>().col(2) = s.thirdAxis;
        for (int j = 0; j < 4; ++j) {
            jacobian.topRows<3>().col(j+3) = s.column[j];
            jacobian.bottomRows<3>().col(j+3) = -s.axis[j];
        }
        Eigen::Matrix<double,6,6> normal = jacobian*jacobian.transpose();
        normal.diagonal().array() += 1e-8;
        const Jacobian dual = normal.ldlt().solve(jacobian);
        const Joints null = detail::poseNullDirection(jacobian);
        // Each pair supplies a candidate normal to the other five columns
        // of this six-dimensional zonotope (up to the small regularizer).
        std::array<std::pair<double,StepProjection>,21> candidates;
        int size = 0;
        for (int i = 0; i < 7; ++i) for (int j = 0; j < i; ++j) {
            Eigen::Matrix<double,6,1> z = dual.col(i)*null[j]-dual.col(j)*null[i];
            const double norm = z.norm();
            if (!(norm > 1e-10)) continue;
            z /= norm;
            StepProjection p;
            p.linear = z.head<3>();
            p.angular = z.tail<3>();
            p.linearNorm = p.linear.norm();
            p.angularNorm = p.angular.norm();
            p.target = std::abs(p.linear.dot(delta)+p.angular.dot(angular));
            // Axis 2 rotates about axis 1 through the first joint's interval.
            const double spread = radius*std::abs(p.angular.dot(axis1.cross(axis2)))+
                                  .5*radius*radius*p.angularNorm;
            p.first = proximalSteps.x()*std::abs(p.angular.dot(axis1));
            p.proximal = p.first+secondStep*std::min(p.angularNorm,std::abs(p.angular.dot(axis2))+spread);
            double gap = p.target-p.proximal-thirdStep*std::abs(p.angular.dot(s.thirdAxis));
            for (int k = 0; k < 4; ++k) gap -= step[k]*std::abs(z.dot(jacobian.col(k+3)));
            if (std::isfinite(gap)) candidates[size++] = {gap,p};
        }
        std::sort(candidates.begin(),candidates.begin()+size,
                  [](const auto& lhs, const auto& rhs) { return lhs.first > rhs.first; });
        count = std::min<int>(size,projections.size());
        for (int i = 0; i < count; ++i) projections[i] = candidates[i].second;
    }

    bool excludes(const ShoulderSample& s, const V4& radius, const V4& sums,
                  const V4& step, double cubicDelta) const {
        // Successive joint axes have fixed dot products cos(alpha). Decompose
        // an angular projection in the first/third-axis plane and its normal.
        // Axis one carries midpoint orientation error. The distal rotations
        // vary axis three by at most the sum of the four cell radii.
        const V3 cross = axis1.cross(s.thirdAxis);
        const double areaSquared = cross.squaredNorm();
        V3 firstDual, thirdDual, normal;
        if (areaSquared > 1e-6) {
            firstDual = s.thirdAxis.cross(cross)/areaSquared;
            thirdDual = cross.cross(axis1)/areaSquared;
            normal = cross/std::sqrt(areaSquared);
        }
        for (int k = 0; k < count; ++k) {
            const auto& p = projections[k];
            double proximal = p.proximal;
            if (areaSquared > 1e-6) {
                const double second = std::abs(p.angular.dot(normal))+
                    firstDotLimit*std::abs(p.angular.dot(firstDual))+
                    (thirdDotLimit+sums[0])*std::abs(p.angular.dot(thirdDual));
                proximal = std::min(proximal,p.first+secondStep*(second+1e-9));
            }
            double gap = p.target-proximal-p.linearNorm*cubicDelta-p.angularNorm*error;
            gap -= thirdStep*std::abs(p.angular.dot(s.thirdAxis));
            for (int i = 0; i < 4; ++i)
                gap -= step[i]*std::abs(p.linear.dot(s.column[i])-p.angular.dot(s.axis[i]));
            if (gap <= 0) continue;
            // In frame 7 only downstream joints rotate a joint's axis. Its
            // second directional derivative is bounded by their summed radii squared.
            gap -= .5*p.angularNorm*thirdStep*sums[0]*sums[0];
            for (int j = 0; j < 4; ++j)
                gap -= thirdStep*radius[j]*std::abs(p.angular.dot(s.axis[j].cross(s.thirdAxis)));
            for (int i = 0; i < 4; ++i) {
                if (i < 3) gap -= .5*p.angularNorm*step[i]*sums[i+1]*sums[i+1];
                for (int j = 0; j < 4; ++j) {
                    double slope = p.linear.dot(s.curvature[std::max(i,j)][std::min(i,j)]);
                    if (j > i) slope -= p.angular.dot(s.axis[j].cross(s.axis[i]));
                    gap -= step[i]*radius[j]*std::abs(slope);
                }
            }
            if (gap > 0) return true;
        }
        return false;
    }
};

// If consecutive accepted configurations differ by d, their midpoint m must
// fit the cumulative travel from the starting joints. Bound both the mean of
// the two observed shoulder positions and their difference over each cell for m.
struct ShoulderStep {
    const DistalChain& chain;
    V3 mean, delta;
    V4 step, stepSums;
    double meanError, deltaError;
    int remaining;
    const RotationBounds& rotation;

    ShoulderStep(const DistalChain& arm, const V3& a, const V3& b, const V4& h,
                 double tolerance, const RotationBounds& orientation)
        : chain(arm), mean((a+b)*.5), delta(b-a), step(h), stepSums(suffixSums(h)), remaining(6144),
          rotation(orientation) {
        const auto w = arm.lengthIncrements.array();
        meanError = tolerance + (w*stepSums.array().square()).sum()/8;
        deltaError = 2*tolerance + (w*stepSums.array().cube()).sum()/24;
    }

    bool possible(const V4& center, const V4& radius, int depth = 0) {
        if (--remaining < 0) return true;
        const ShoulderSample s = chain.sample(center);
        const V3 shift = mean-s.point;
        const V4 sums = suffixSums(radius);
        const auto w = chain.lengthIncrements.array(), r = sums.array();
        const auto h = stepSums.array();
        // A mixed derivative whose earliest joint is j has norm at most
        // lengths[j]. Suffix sums collect all products with the same earliest joint.
        const double simpleMean = meanError+.5*(w*r.square()).sum();
        const double simpleDelta = deltaError+(w*r*h).sum();
        const double cubicMean = meanError+(w*r.cube()).sum()/6;
        const double cubicDelta = deltaError+.5*(w*r.square()*h).sum();
        const auto separates = [&](const V3& direction) {
            const double norm = direction.norm();
            if (norm < 1e-12) return false;
            double x = std::abs(direction.dot(shift)), d = std::abs(direction.dot(delta));
            for (int j = 0; j < 4; ++j) {
                const double slope = std::abs(direction.dot(s.column[j]));
                x -= radius[j]*slope;
                d -= step[j]*slope;
            }
            if (x > norm*simpleMean || d > norm*simpleDelta) return true;
            if (x <= norm*cubicMean && d <= norm*cubicDelta) return false;
            for (int i = 0; i < 4; ++i) for (int j = 0; j <= i; ++j) {
                const double bend = std::abs(direction.dot(s.curvature[i][j]));
                x -= (i == j ? .5 : 1)*radius[i]*radius[j]*bend;
                d -= (radius[i]*step[j]+(i == j ? 0 : radius[j]*step[i]))*bend;
            }
            return x > norm*cubicMean || d > norm*cubicDelta;
        };
        if (separates(delta) || separates(shift)) return false;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < i; ++j)
                if (separates(s.column[i].cross(s.column[j]))) return false;
        if (rotation.excludes(s,radius,sums,step,cubicDelta)) return false;
        if (depth >= 48) return true;
        Eigen::Index split;
        (radius.cwiseProduct(chain.lengths)).maxCoeff(&split);
        V4 half = radius;
        half[split] *= .5;
        V4 offset = V4::Zero();
        offset[split] = std::copysign(half[split],s.column[split].dot(shift));
        return possible(center+offset,half,depth+1) || possible(center-offset,half,depth+1);
    }
};

// The check is optional. Spend the subdivision budget where two successive
// steps reverse in the shoulder position, tool translation or tool rotation.
struct Reversal {
    std::size_t index = 0;
    double score = 0;

    template<class T>
    void consider(std::size_t i, const T& a, const T& b) {
        const double reversal = -(a.array()*b.array()).sum();
        if (reversal > score && reversal > .1*std::max(a.squaredNorm(),b.squaredNorm())) {
            index = i;
            score = reversal;
        }
    }
};

} // namespace

bool FEPKinematics::withinShoulderSteps(const std::vector<Pose>& targets, const Pose& initial,
                                       const Joints& start, double maxStep, bool initialEdges) const {
    if (!analytical_ || maxStep > .2) return true;
    const auto& shoulder = analytical_->shoulder;
    const auto observe = [&](const Pose& pose) -> V3 { return parameters_.tip*(pose.inverse()*shoulder); };
    if (targets.size() < 2) return true;
    std::array<std::size_t,8> edges;
    auto end = edges.begin();
    if (initialEdges) {
        // Early midpoints are tightly bounded by travel from the known start.
        for (std::size_t i = 0; i < std::min(edges.size(),targets.size()); ++i) *end++ = i;
    } else {
        std::array<Reversal,3> turns;
        V3 last = observe(initial), lastShoulder = V3::Zero(), lastPosition = V3::Zero();
        Eigen::Matrix3d lastRotation = Eigen::Matrix3d::Zero();
        for (std::size_t i = 0; i < targets.size(); ++i) {
            const Pose& before = i ? targets[i-1] : initial;
            const V3 next = observe(targets[i]), shoulderStep = next-last;
            const V3 translation = targets[i].translation()-before.translation();
            const Eigen::Matrix3d rotation = targets[i].linear()-before.linear();
            if (i) {
                turns[0].consider(i,lastShoulder,shoulderStep);
                turns[1].consider(i,lastRotation,rotation);
                turns[2].consider(i,lastPosition,translation);
            }
            lastShoulder = shoulderStep;
            lastPosition = translation;
            lastRotation = rotation;
            last = next;
        }
        for (const auto& turn : turns) if (turn.score > 0) {
            for (auto i : {turn.index-1,turn.index})
                if (std::find(edges.begin(),end,i) == end) *end++ = i;
        }
    }
    if (end == edges.begin()) return true;
    const DistalChain chain(parameters_,shoulder);
    const V4 first = start.tail<4>(), lo = lower_.tail<4>(), hi = upper_.tail<4>();
    const V4 step = (hi-lo).cwiseMin(maxStep);
    const double scale = 1+reach_+parameters_.base.translation().norm()+shoulder.norm();
    double angleScale = start.cwiseAbs().maxCoeff()+targets.size()*maxStep;
    for (const auto& row : parameters_.joints) angleScale = std::max(angleScale,std::abs(row.theta));
    const double roundoff = 256*std::numeric_limits<double>::epsilon()*scale*(1+angleScale);
    // At very large coordinate scales the precheck carries little information.
    if (!(scale < 1e8 && angleScale < 1e8)) return true;
    for (auto edge = edges.begin(); edge != end; ++edge) {
        const Pose& before = *edge ? targets[*edge-1] : initial;
        const Pose& after = targets[*edge];
        const V3 a = observe(before), b = observe(after);
        const double travel = (*edge+.5)*maxStep;
        const V4 lower = lo.cwiseMax((first.array()-travel).matrix());
        const V4 upper = hi.cwiseMin((first.array()+travel).matrix());
        // A pose may translate by 1e-5 and rotate the observed lever arm by
        // 1e-5 radians. Also cover accepted non-orthogonality and frame roundoff.
        const double tolerance = chain.uncertainty+roundoff+3e-5*(1+chain.lengths[3]+
            parameters_.tip.translation().norm()+std::max(a.norm(),b.norm()));
        const V4 center = .5*lower+.5*upper;
        const RotationBounds rotation(chain,before,after,start,travel,maxStep,center,.5*(a+b),
                                      b-a,step,roundoff/scale);
        ShoulderStep test(chain,a,b,step,tolerance,rotation);
        if (!test.possible(center,.5*(upper-lower))) return false;
    }
    return true;
}

} // namespace fep
