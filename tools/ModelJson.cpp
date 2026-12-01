#include "ModelJson.h"
#include <fep_kinematics/ModelIO.h>
#include <fep_kinematics/ExtractParameters.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace fep::io {
namespace {

double number(const Json::Value& value, const char* field) {
    if (!value.isNumeric() || !std::isfinite(value.asDouble()))
        throw std::invalid_argument(std::string("expected finite number for ") + field);
    return value.asDouble();
}

Json::Value matrix(const Pose& pose) {
    Json::Value rows(Json::arrayValue);
    for (int i = 0; i < 4; ++i) {
        Json::Value row(Json::arrayValue);
        for (int k = 0; k < 4; ++k) row.append(pose.matrix()(i,k));
        rows.append(row);
    }
    return rows;
}

} // namespace

Json::Value readFile(const std::string& path) {
    std::ifstream stream(path);
    if (!stream) throw std::runtime_error("cannot open " + path);
    Json::CharReaderBuilder reader;
    Json::CharReaderBuilder::strictMode(&reader.settings_);
    Json::Value data;
    std::string error;
    if (!Json::parseFromStream(reader, stream, &data, &error))
        throw std::runtime_error(path + ": " + error);
    return data;
}

void write(const Json::Value& data) {
    Json::StreamWriterBuilder writer;
    writer["indentation"] = "  ";
    writer["precision"] = std::numeric_limits<double>::max_digits10;
    std::cout << Json::writeString(writer, data) << '\n';
}

Eigen::Vector3d readPosition(const Json::Value& data) {
    if (!data.isArray() || data.size() != 3) throw std::invalid_argument("expected TCP position [x, y, z]");
    return {number(data[0], "x"), number(data[1], "y"), number(data[2], "z")};
}

Pose readPose(const Json::Value& data) {
    Pose pose;
    if (!data.isArray() || data.size() != 4) throw std::invalid_argument("expected a 4x4 pose");
    for (int i = 0; i < 4; ++i) {
        if (!data[i].isArray() || data[i].size() != 4) throw std::invalid_argument("expected a 4x4 pose");
        for (int k = 0; k < 4; ++k) pose.matrix()(i,k) = number(data[i][k], "pose");
    }
    if (!isRigidPose(pose)) throw std::invalid_argument("expected a rigid transform");
    return pose;
}

FEPParameters readModel(const Json::Value& data) {
    if (data["format"] != "fep-dh-v1") throw std::invalid_argument("expected fep-dh-v1 model");
    FEPParameters model;
    model.base = readPose(data["base_transform"]);
    model.tip = readPose(data["tip_transform"]);
    const auto& joints = data["joints"];
    if (!joints.isArray() || joints.size() != 7) throw std::invalid_argument("expected seven DH rows");
    for (int i = 0; i < 7; ++i) {
        const auto& in = joints[i];
        auto& row = model.joints[i];
        row.theta = number(in["theta"], "theta");
        row.d = number(in["d"], "d");
        row.a = number(in["a"], "a");
        row.alpha = number(in["alpha"], "alpha");
        if (!in.isMember("lower") || !in.isMember("upper")) throw std::invalid_argument("missing joint limits");
        if (in["lower"].isNull() && in["upper"].isNull()) {
            row.lower = -std::numeric_limits<double>::infinity();
            row.upper = std::numeric_limits<double>::infinity();
        } else {
            row.lower = number(in["lower"], "lower");
            row.upper = number(in["upper"], "upper");
        }
    }
    return model;
}

Json::Value modelJson(const FEPParameters& model, const std::array<std::string, 7>& names,
                      const std::string& base, const std::string& tip) {
    Json::Value out;
    out["format"] = "fep-dh-v1";
    out["base_link"] = base;
    out["tip_link"] = tip;
    out["base_transform"] = matrix(model.base);
    out["tip_transform"] = matrix(model.tip);
    for (int i = 0; i < 7; ++i) {
        const auto& j = model.joints[i];
        Json::Value row;
        row["name"] = names[i];
        row["theta"] = j.theta;
        row["d"] = j.d;
        row["a"] = j.a;
        row["alpha"] = j.alpha;
        row["lower"] = std::isfinite(j.lower) ? Json::Value(j.lower) : Json::Value();
        row["upper"] = std::isfinite(j.upper) ? Json::Value(j.upper) : Json::Value();
        out["joints"].append(row);
    }
    Json::Value dimensions;
    if (auto dims = fepDimensions(model)) {
        dimensions["d1"] = dims->d1;
        dimensions["d3"] = dims->d3;
        dimensions["d5"] = dims->d5;
        dimensions["d7e"] = dims->d7e;
        dimensions["a4"] = dims->a4;
        dimensions["a5"] = dims->a5;
        dimensions["a6"] = dims->a6;
        dimensions["a7"] = dims->a7;
    }
    out["analytical_fixed_q7"] = FEPKinematics(model).supportsAnalytical();
    out["fep_dimensions"] = dimensions;
    return out;
}

} // namespace fep::io

fep::FEPParameters fep::loadModel(const std::string& path) {
    auto model = io::readModel(io::readFile(path));
    (void)FEPKinematics{model};
    return model;
}
