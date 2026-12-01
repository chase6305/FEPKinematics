#pragma once
#include <fep_kinematics/FEPKinematics.h>

namespace fep::detail {

using Jacobian = Eigen::Matrix<double,6,7>;

Joints poseMinimaxStep(const Jacobian& jacobian, const Pose& actual, const Pose& target);

// Follow a Cartesian translation within an asymmetric box of joint increments.
std::optional<Joints> positionBoxStep(const Eigen::Matrix<double,3,7>& jacobian,
    const Eigen::Vector3d& translation, const Joints& lower, const Joints& upper);

} // namespace fep::detail
