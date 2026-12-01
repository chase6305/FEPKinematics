#include <fep_kinematics/FEPKinematics.h>

#include <algorithm>
#include <cmath>

namespace fep {
namespace {

using Eigen::Vector2d;
using Eigen::Vector3d;
constexpr double turn = 6.28318530717958647693;

struct Arc {
    double start, width;
    Arc(double lo, double hi) : start(hi-lo < turn ? lo : 0), width(std::min(hi-lo,turn)) {}
};

// Extrema of v dot R(axis,q) normal. Measure phase from the middle of the arc.
struct SweptAxis {
    Vector3d axial, middle, tangent;
    double cosHalf, sinHalf;

    SweptAxis(const Vector3d& axis, const Vector3d& normal, Arc arc) {
        const double half = .5*arc.width;
        cosHalf = std::cos(half);
        sinHalf = std::sin(half);
        axial = axis.dot(normal)*axis;
        const Vector3d first = Eigen::AngleAxisd(arc.start,axis)*(normal-axial);
        middle = cosHalf*first + sinHalf*axis.cross(first);
        tangent = axis.cross(middle);
    }

    Vector2d range(const Vector3d& v) const {
        const double x = middle.dot(v), y = tangent.dot(v), radius = std::hypot(x,y);
        const double edge = x*cosHalf, spread = std::abs(y)*sinHalf, center = axial.dot(v);
        return {center + (-x >= radius*cosHalf ? -radius : edge-spread),
                center + ( x >= radius*cosHalf ?  radius : edge+spread)};
    }
};

// Each cell bounds the squared length and two axial projections of
// offset + R(axis,q) radius. The last projection also spans a second joint.
struct Bounds { Vector3d lo, hi; };

template<class Visit>
bool visitCells(const Vector3d& offset, const Vector3d& axis, const Vector3d& radius,
                 Arc arc, const Vector3d& normal, const SweptAxis& sweep, int count, Visit visit) {
    if (arc.width == 0) count = 1;
    const double step = arc.width/count;
    const Vector3d parallel = axis.dot(radius)*axis;
    const Vector3d center = offset+parallel, radial = radius-parallel;
    Vector3d spoke = Eigen::AngleAxisd(arc.start,axis)*radial;
    const auto increment = Eigen::AngleAxisd(step,axis).toRotationMatrix();
    const auto at = [&](const Vector3d& v) -> Bounds {
        const Vector2d extremes = sweep.range(v);
        const double length2 = v.squaredNorm(), projection = normal.dot(v);
        return {{length2,projection,extremes.x()},{length2,projection,extremes.y()}};
    };
    // Linear interpolation on an angular interval of width h errs by at most
    // h²/8 times the maximum second derivative, for every fixed projection axis.
    const double sag = radial.norm()*step*step/8;
    const Vector3d error(2*sag*(center-axis.dot(center)*axis).norm(),sag,sag);
    Bounds last = at(center+spoke);
    for (int i = 0; i < count; ++i) {
        spoke = increment*spoke;
        const Bounds next = at(center+spoke);
        if (visit(Bounds{last.lo.cwiseMin(next.lo)-error,last.hi.cwiseMax(next.hi)+error})) return true;
        last = next;
    }
    return false;
}

} // namespace

bool FEPKinematics::withinWristLimits(const Pose& target, const Joints& lower, const Joints& upper,
                                      WristMask* wristCells) const {
    if (!analytical_) {
        if (wristCells) *wristCells = ~WristMask{0};
        return true;
    }
    const auto& g = *analytical_;
    const auto& a = g.axes;
    const auto arc = [&](int joint) { return Arc(lower[joint],upper[joint]); };
    // From shoulder to wrist in the two frames, l = R5 R6 h. Consequently
    // lengths agree, a5.l = (R6^-1 a5).h, and (R5 a6).l = a6.h.
    std::array<Bounds,wristCellCount> elbow;
    int count = 0;
    visitCells(g.wrist-g.elbow,-a[3],g.elbow-g.shoulder,arc(3),a[4],SweptAxis(a[4],a[5],arc(4)),
               wristCellCount,[&](const Bounds& cell) { elbow[count++] = cell; return false; });
    // Rotating the target frame moves the shoulder by at most its distance
    // from the TCP times the angular tolerance, in addition to translation.
    const double margin = 3e-5*(1+(target.translation()-g.shoulder).norm());
    const double normMargin = margin*(2*g.armLengths.y()+margin);
    const auto overlapsElbow = [&](const Bounds& h) {
        for (int i = 0; i < count; ++i) {
            const auto& l = elbow[i];
            if (l.lo[0] > h.hi[0]+normMargin || h.lo[0] > l.hi[0]+normMargin ||
                l.lo[1] > h.hi[2]+margin || h.lo[2] > l.hi[1]+margin ||
                l.lo[2] > h.hi[1]+margin || h.lo[1] > l.hi[2]+margin) continue;
            return true;
        }
        return false;
    };
    auto last = arc(6);
    if (wristCells) {
        last.start = lower[6]; // The caller supplies a finite window spanning at most one turn.
        *wristCells = 0;
    }
    int index = 0;
    const bool found = visitCells(g.wrist-g.lastAxisPoint,a[6],g.lastAxisPoint-g.home*(target.inverse()*g.shoulder),
        last,a[5],SweptAxis(-a[5],a[4],arc(5)),wristCellCount,[&](const Bounds& cell) {
            const bool possible = overlapsElbow(cell);
            if (!wristCells) return possible;
            if (possible) *wristCells |= WristMask{1} << index;
            ++index;
            return false;
        });
    return wristCells ? *wristCells != 0 : found;
}

} // namespace fep
