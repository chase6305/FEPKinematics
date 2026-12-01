#pragma once

#include <fep_kinematics/FEPKinematics.h>

namespace fep {

// Joint axis line in the selected base frame at q = 0, in chain order.
struct JointAxis {
    Eigen::Vector3d point;
    Eigen::Vector3d direction;
    double lower, upper;
};

FEPParameters extractParameters(const std::array<JointAxis, 7>& axes, const Pose& zeroTip);

// Unsigned distances in HolisticMotion's Panda/Diana convention.
struct FEPDimensions {
    double d1, d3, d5, d7e, a4, a5, a6, a7;
};
std::optional<FEPDimensions> fepDimensions(const FEPParameters& parameters);

} // namespace fep
