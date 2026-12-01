#pragma once

#include <fep_kinematics/FEPKinematics.h>
#include <string>

namespace fep {

// Read the fep-dh-v1 JSON emitted by fep_from_urdf. Throws for invalid input.
// Link the optional FEPKinematics::ModelIO target to use this function.
FEPParameters loadModel(const std::string& path);

} // namespace fep
