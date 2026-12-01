#include <fep_kinematics/FEPKinematics.h>
#include "AngleRoots.h"
#include "WristPolynomial.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace fep {
namespace {
using Eigen::Matrix2d;
using Eigen::Vector2d;
using Eigen::Vector3d;
constexpr double pi = 3.14159265358979323846;

// Constant, cosine and sine coefficients of normal.dot(R(axis,q)*v).
Vector3d coefficients(const Vector3d& axis,const Vector3d& v,const Vector3d& normal) {
    const Vector3d along = axis.dot(v)*axis;
    return {normal.dot(along),normal.dot(v-along),normal.dot(axis.cross(v))};
}

std::optional<double> representative(double angle,double seed,double lower,double upper) {
    const double center = std::clamp(seed,lower,upper);
    double q = center+std::remainder(angle-center,2*pi);
    if (q < lower-2e-7) q += 2*pi;
    else if (q > upper+2e-7) q -= 2*pi;
    if (q < lower-2e-7 || q > upper+2e-7) return {};
    return std::clamp(q,lower,upper);
}

// Rows are the squared length and axial projection of offset + R(axis,q)*radius.
// Each row contains the constant, cosine and sine terms.
using Constraints = Eigen::Matrix<double,2,3>;

Constraints constraints(const Vector3d& offset, const Vector3d& axis, const Vector3d& radius,
                        const Vector3d& normal) {
    Constraints result;
    result.row(0) = 2*coefficients(axis,radius,offset).transpose();
    result(0,0) += radius.squaredNorm()+offset.squaredNorm();
    result.row(1) = coefficients(axis,radius,normal).transpose();
    result(1,0) += offset.dot(normal);
    return result;
}

// Visit isolated intersections. Return true when the equations leave a free angle.
template<class Visit>
bool intersectConstraints(const Constraints& left, const Constraints& right, Visit visit) {
    Matrix2d elbow = left.rightCols<2>(), wrist = right.rightCols<2>();
    Vector2d offset = right.col(0)-left.col(0);
    const double threshold = 1e-12*std::max(elbow.squaredNorm(),wrist.squaredNorm());
    if (std::max(std::abs(elbow.determinant()),std::abs(wrist.determinant())) <= threshold) {
        // If each matrix has rank one, its image is a line. Project normal
        // to each line to eliminate the other angle, provided the lines differ.
        const auto normal = [](const Matrix2d& matrix) -> Vector2d {
            const auto col = matrix.col(matrix.col(0).squaredNorm() >= matrix.col(1).squaredNorm() ? 0 : 1);
            return {-col.y(),col.x()};
        };
        const Vector2d n4 = normal(elbow), n7 = normal(wrist);
        const Vector2d c4 = elbow.transpose()*n7, c7 = wrist.transpose()*n4;
        const double tol = 1e-12*n4.norm()*n7.norm();
        if (c4.norm() <= tol || c7.norm() <= tol) {
            // Parallel images leave one scalar constraint if the offsets also
            // lie on that line. A zero matrix leaves its angle entirely free.
            const Vector2d n = n4.squaredNorm() >= n7.squaredNorm() ? n4 : n7;
            const double scale = std::max(left.norm(),right.norm());
            return n.squaredNorm() == 0 ? offset.norm() <= 1e-12*scale
                                         : std::abs(n.dot(offset)) <= 1e-12*n.norm()*scale;
        }
        const auto elbows = detail::sinusoidRoots(c4.x(),c4.y(),n7.dot(offset),tol,0.);
        const auto wrists = detail::sinusoidRoots(c7.x(),c7.y(),-n4.dot(offset),tol,0.);
        for (double q4 : elbows) for (double q7 : wrists) visit(q4,q7);
        return false;
    }
    const bool swap = std::abs(wrist.determinant()) > std::abs(elbow.determinant());
    if (swap) { std::swap(elbow,wrist); offset = -offset; }
    const double det = elbow.determinant();
    Matrix2d adj;
    adj << elbow(1,1),-elbow(0,1),-elbow(1,0),elbow(0,0);
    using Pair = Eigen::Matrix<long double,2,1>;
    const Pair center = (adj*offset).cast<long double>();
    const Pair cosine = (adj*wrist.col(0)).cast<long double>();
    const Pair sine = (adj*wrist.col(1)).cast<long double>();
    const long double det2 = static_cast<long double>(det)*det;
    // Coincident ellipses have an identically zero eliminant even when both
    // matrices are invertible. Still inspect finite roots near coincidence.
    const long double magnitude = center.squaredNorm()+cosine.squaredNorm()+sine.squaredNorm()+det2;
    bool coincident = true;
    // A tan(q/2) chart for each semicircle avoids an infinite root at pi.
    for (double sign : {1.,-1.}) {
        const Pair l = center+sign*cosine, m = 2*sign*sine, n = center-sign*cosine;
        const detail::wrist::Polynomial p{l.squaredNorm()-det2,2*l.dot(m),m.squaredNorm()+2*l.dot(n)-2*det2,
                           2*m.dot(n),n.squaredNorm()-det2};
        for (long double coefficient : p)
            if (std::abs(coefficient) > 1e-13L*magnitude) coincident = false;
        const auto roots = detail::wrist::realRoots<4>(p);
        for (int i = 0; i < roots.count; ++i) {
            const double t = 2*std::atan(static_cast<double>(roots.values[i]))+(sign < 0 ? pi : 0);
            const Pair x = (center+cosine*std::cos(t)+sine*std::sin(t))/det;
            const double recovered = std::atan2(x.y(),x.x());
            visit(swap ? t : recovered, swap ? recovered : t);
        }
    }
    return coincident;
}

struct Circle {
    Vector3d center, cosine, sine;
    Circle(const Vector3d& offset, const Vector3d& axis, const Vector3d& radius) {
        const Vector3d axial = axis.dot(radius)*axis;
        cosine = radius-axial;
        sine = axis.cross(cosine);
        center = offset+axial;
    }
};

// The rotated wrist circle must meet the plane and sphere of the elbow circle.
// Each condition is a sinusoid in q7. The better-scaled equation supplies the
// candidates, which the caller checks against the complete kinematics.
template<class Visit>
void intersectCircles(const Circle& elbow, const Vector3d& normal, const Circle& wrist,
                      const Eigen::Matrix3d& rotation, double preferred, Visit visit) {
    const Vector3d delta = rotation*wrist.center-elbow.center;
    const Vector3d c = rotation*wrist.cosine, s = rotation*wrist.sine;
    const double scale = std::max(1e-12,delta.norm()+elbow.cosine.norm()+c.norm());
    const Vector3d plane(normal.dot(c),normal.dot(s),-normal.dot(delta));
    const Vector3d sphere(2*delta.dot(c)/scale,2*delta.dot(s)/scale,
                          (elbow.cosine.squaredNorm()-delta.squaredNorm()-c.squaredNorm())/scale);
    const auto& eq = plane.head<2>().squaredNorm() >= sphere.head<2>().squaredNorm() ? plane : sphere;
    for (double q7 : detail::sinusoidRoots(eq.x(),eq.y(),eq.z(),1e-12*scale,preferred)) {
        const Vector3d point = delta+c*std::cos(q7)+s*std::sin(q7);
        visit(std::atan2(elbow.sine.dot(point),elbow.cosine.dot(point)),q7);
    }
}

} // namespace

std::vector<Joints> FEPKinematics::solveFixedQ5(const Pose& target,double q5,const Joints& seed) const {
    return fixedWrist(target,4,q5,seed);
}

std::vector<Joints> FEPKinematics::solveFixedQ6(const Pose& target,double q6,const Joints& seed) const {
    return fixedWrist(target,5,q6,seed);
}

std::vector<Joints> FEPKinematics::fixedWrist(const Pose& target,int joint,double angle,const Joints& seed) const {
    if (!analytical_ || !seed.allFinite() || !std::isfinite(angle) || angle < lower_[joint] ||
        angle > upper_[joint] || !inWorkspace(target)) return {};
    const auto& g = *analytical_;
    const auto& a = g.axes;
    const Pose displacement = target*g.home.inverse();
    const Vector3d arm = g.elbow-g.shoulder, forearm = g.wrist-g.elbow;
    const Vector3d u = g.lastAxisPoint-displacement.inverse()*g.shoulder, v = g.wrist-g.lastAxisPoint;
    // Elbow-side vector l = R4^-1 arm + forearm, target-side r = R7 u + v.
    // l = R5 R6 r. Rotation preserves length. With q5 or q6 fixed, projecting
    // onto the remaining wrist axis yields a second independent scalar equation.
    const Eigen::AngleAxisd fixed(angle,a[joint]);
    const Vector3d leftAxis = joint == 4 ? fixed*a[5] : a[4];
    const Vector3d rightAxis = joint == 5 ? fixed.inverse()*a[4] : a[5];
    FEPKinematics constrained = *this;
    constrained.lower_[joint] = constrained.upper_[joint] = angle;
    Joints preferred = seed;
    preferred[joint] = angle;
    std::vector<Joints> out;
    const auto collect = [&](const std::vector<Joints>& states) {
        for (const auto& q : states)
            if (q[joint] == angle && std::none_of(out.begin(),out.end(),[&](const Joints& other) {
                    return (q-other).squaredNorm() < 1e-12;
                })) out.push_back(q);
    };
    const auto visit = [&](double elbow, double wrist) {
        const auto q4 = representative(elbow,seed[3],lower_[3],upper_[3]);
        const auto q7 = representative(wrist,seed[6],lower_[6],upper_[6]);
        if (q4 && q7) collect(constrained.analyticalBranches(target,displacement,*q7,*q4,preferred));
    };
    const bool continuum = intersectConstraints(constraints(forearm,-a[3],arm,leftAxis),
                                                constraints(v,a[6],u,rightAxis),visit);
    // A rank-deficient pencil can leave a continuum of solutions. Fixed-q7
    // and fixed-q4 witnesses also cover exact turns at the joint bounds.
    if (out.empty()) {
        collect(constrained.solveAnalytical(target,std::clamp(seed[6],lower_[6],upper_[6]),preferred));
        for (double elbowAngle : {std::clamp(seed[3],lower_[3],upper_[3]),lower_[3],upper_[3]})
            if (std::isfinite(elbowAngle)) collect(constrained.solveFixedQ4(target,elbowAngle,preferred));
    }
    if (out.empty() && continuum) {
        const Circle elbow(forearm,-a[3],arm), wrist(v,a[6],u);
        const int other = 9-joint;
        const auto onCircles = [&](double q, const auto& accept) {
            if (!std::isfinite(q)) return;
            const Eigen::Matrix3d r = (Eigen::AngleAxisd(joint == 4 ? angle : q,a[4])*
                                       Eigen::AngleAxisd(joint == 5 ? angle : q,a[5])).toRotationMatrix();
            intersectCircles(elbow,a[3],wrist,r,preferred[6],accept);
        };
        const double center = std::clamp(seed[other],lower_[other],upper_[other]);
        onCircles(center,visit);
        onCircles(lower_[other],visit);
        onCircles(upper_[other],visit);
        // A shoulder stop can restrict the feasible arc to the interior of
        // the other wrist's range. Refine a single turn until a witness fits.
        const double lo = std::max(lower_[other],std::min(center-pi,upper_[other]-2*pi));
        const double width = std::min(upper_[other]-lo,2*pi);
        for (int n = 2; out.empty() && width > 0 && n <= 64; n *= 2)
            for (int i = 1; i < n; i += 2) onCircles(lo+width*i/n,visit);
        if (out.empty()) {
            if (auto q = constrained.searchPose(target,preferred,false)) out.push_back(*q);
        }
        if (out.empty()) {
            // A feasible shoulder interval can fit between two samples. Use
            // the shoulder angles of an adjacent exact wrist solution as the
            // starting point for correction on the original limits.
            auto guide = constrained;
            const Joints centerSeed = preferred.cwiseMax(lower_).cwiseMin(upper_);
            for (int j = 0; j < 3; ++j) {
                guide.lower_[j] = centerSeed[j]-pi;
                guide.upper_[j] = centerSeed[j]+pi;
            }
            Joints witness = centerSeed;
            double gap = std::numeric_limits<double>::infinity();
            const auto nearby = [&](double elbow, double wrist) {
                const auto q4 = representative(elbow,seed[3],lower_[3],upper_[3]);
                const auto q7 = representative(wrist,seed[6],lower_[6],upper_[6]);
                if (!q4 || !q7) return;
                for (const auto& q : guide.analyticalBranches(target,displacement,*q7,*q4,centerSeed)) {
                    const double violation = (q-q.cwiseMax(lower_).cwiseMin(upper_)).squaredNorm();
                    if (violation < gap) { gap = violation; witness = q; }
                }
            };
            for (int i = 0; i <= 32; ++i) onCircles(lo+width*i/32,nearby);
            if (auto q = constrained.iterate(target,witness,constrained.lower_,constrained.upper_)) {
                onCircles((*q)[other],visit);
                if (out.empty()) collect(constrained.solveAnalytical(target,(*q)[6],preferred));
            }
        }
    }
    std::sort(out.begin(),out.end(),[&](const Joints& a,const Joints& b) {
        return (a-seed).squaredNorm() < (b-seed).squaredNorm();
    });
    return out;
}

std::vector<std::pair<double,double>> FEPKinematics::shoulderAnglePairs(
        const Pose& displacement, const Joints& seed) const {
    const auto& g = *analytical_;
    const auto& a = g.axes;
    const Vector3d arm = g.elbow-g.shoulder, forearm = g.wrist-g.elbow;
    const Vector3d u = g.lastAxisPoint-displacement.inverse()*g.shoulder, v = g.wrist-g.lastAxisPoint;
    std::vector<std::pair<double,double>> pairs;
    const auto project = [&](const Vector3d& homeAxis, const Vector3d& worldAxis) {
        // Before shoulder rotation the wrist is arm + R4*forearm from the shoulder.
        // In target coordinates the same vector is u + R7^-1*v. Their projections
        // agree when the shoulder rotation maps homeAxis to worldAxis.
        intersectConstraints(constraints(arm,a[3],forearm,homeAxis),
            constraints(u,-a[6],v,displacement.linear().transpose()*worldAxis),
            [&](double elbow, double wrist) {
                const auto q4 = representative(elbow,seed[3],lower_[3],upper_[3]);
                const auto q7 = representative(wrist,seed[6],lower_[6],upper_[6]);
                if (q4 && q7) pairs.emplace_back(*q4,*q7);
            });
    };
    // At shoulder gimbal lock the first and rotated third axes are collinear.
    project(a[2],a[0]);
    project(a[2],-a[0]);
    // At two shoulder stops the remaining shoulder rotation preserves the
    // projection along its own axis. Nearby stops also give candidate q4/q7.
    for (int free = 0; free < 3; ++free) {
        const int j = (free+1)%3, k = (free+2)%3;
        for (double x : {lower_[j],upper_[j]}) for (double y : {lower_[k],upper_[k]}) {
            if (!std::isfinite(x) || !std::isfinite(y)) continue;
            double q[3]{};
            q[j] = x;
            q[k] = y;
            Vector3d home = a[free], world = a[free];
            for (int i = free+1; i < 3; ++i) home = Eigen::AngleAxisd(-q[i],a[i])*home;
            for (int i = free-1; i >= 0; --i) world = Eigen::AngleAxisd(q[i],a[i])*world;
            project(home,world);
        }
    }
    return pairs;
}
} // namespace fep
