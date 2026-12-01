#pragma once

#include <fep_kinematics/FEPKinematics.h>
#include <json/json.h>
#include <array>
#include <string>

namespace fep::io {

Json::Value readFile(const std::string& path);
void write(const Json::Value& data);
Pose readPose(const Json::Value& data);
Eigen::Vector3d readPosition(const Json::Value& data);
FEPParameters readModel(const Json::Value& data);
Json::Value modelJson(const FEPParameters& model, const std::array<std::string, 7>& names,
                      const std::string& base, const std::string& tip);

} // namespace fep::io
