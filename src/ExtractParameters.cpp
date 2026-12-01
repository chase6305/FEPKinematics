#include <fep_kinematics/ExtractParameters.h>

#include <cmath>
#include <stdexcept>

namespace fep {
namespace {

using Eigen::Vector3d;

Pose frame(const Vector3d& point, const Vector3d& x, const Vector3d& z) {
    Pose result = Pose::Identity();
    result.translation() = point;
    result.linear().col(0) = x;
    result.linear().col(1) = z.cross(x);
    result.linear().col(2) = z;
    return result;
}

} // namespace

FEPParameters extractParameters(const std::array<JointAxis, 7>& axes, const Pose& zeroTip) {
    if (!isRigidPose(zeroTip)) throw std::invalid_argument("zero tip must be a rigid transform");
    std::array<Vector3d, 7> directions;
    for (int i = 0; i < 7; ++i) {
        const double length = axes[i].direction.stableNorm();
        if (!axes[i].point.allFinite() || !std::isfinite(length) || length == 0)
            throw std::invalid_argument("joint axis needs a finite point and a nonzero direction");
        directions[i] = axes[i].direction / length;
    }

    // Pin the otherwise arbitrary first DH origin to the projection of the base origin.
    const Vector3d z0 = directions[0];
    const Vector3d origin = axes[0].point - z0 * z0.dot(axes[0].point);
    const Vector3d reference = std::abs(z0.x()) < 0.9 ? Vector3d::UnitX() : Vector3d::UnitY();
    const Vector3d x0 = (reference - z0 * z0.dot(reference)).normalized();
    FEPParameters model;
    Pose current = model.base = frame(origin, x0, z0);
    for (int i = 0; i < 7; ++i) {
        auto& row = model.joints[i];
        row.lower = axes[i].lower;
        row.upper = axes[i].upper;
        const auto& z = directions[i];
        if (i == 6) {
            row.d = z.dot(zeroTip.translation() - current.translation());
            current.translate(Vector3d(0, 0, row.d));
            model.tip = current.inverse() * zeroTip;
            break;
        }
        const auto& nextZ = directions[i+1];
        const Vector3d delta = axes[i+1].point - current.translation();
        const Vector3d cross = z.cross(nextZ);
        const double sine = cross.norm();
        Vector3d x;
        if (sine > 1e-12) {
            // The two closest points lie on the common normal. Choose its sign
            // towards the next axis when the lines have a measurable separation.
            x = cross / sine;
            if (delta.dot(x) < -1e-12) x = -x;
            row.d = delta.cross(nextZ).dot(cross) / cross.squaredNorm();
        } else {
            // Parallel axes admit a family of common normals. Stay at the
            // current axial coordinate, retaining the current X for coaxial axes.
            x = delta - z * z.dot(delta);
            if (x.norm() > 1e-12) x.normalize();
            else x = current.linear().col(0);
        }
        row.a = delta.dot(x);
        row.theta = std::atan2(current.linear().col(1).dot(x), current.linear().col(0).dot(x));
        row.alpha = std::atan2(x.dot(cross), z.dot(nextZ));
        const Vector3d nextOrigin = current.translation() + row.d*z + row.a*x;
        current = frame(nextOrigin, x, nextZ);
    }
    // Also checks limits and the remaining fixed tip transform.
    (void)FEPKinematics{model};
    return model;
}

std::optional<FEPDimensions> fepDimensions(const FEPParameters& model) {
    constexpr double tolerance = 1e-5;
    const auto& j = model.joints;
    for (int i = 0; i < 6; ++i)
        if (std::abs(std::cos(j[i].alpha)) > 1e-4) return std::nullopt;
    if (std::abs(j[0].a) > tolerance || std::abs(j[1].a) > tolerance ||
        std::abs(j[1].d) > tolerance || std::abs(j[3].d) > tolerance ||
        std::abs(j[5].d) > tolerance) return std::nullopt;
    FEPDimensions dims{std::abs(j[0].d), std::abs(j[2].d), std::abs(j[4].d), std::abs(j[6].d),
                       std::abs(j[2].a), std::abs(j[3].a), std::abs(j[4].a), std::abs(j[5].a)};
    if (dims.d3 <= tolerance || dims.d5 <= tolerance || dims.a4 <= tolerance ||
        dims.a7 <= tolerance || std::abs(dims.a4 - dims.a5 - dims.a6) > tolerance)
        return std::nullopt;
    return dims;
}

} // namespace fep
