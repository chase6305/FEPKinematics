#include "ModelJson.h"
#include <fep_kinematics/ExtractParameters.h>
#include <urdf_parser/urdf_parser.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_set>

namespace {

using Path = std::vector<urdf::JointConstSharedPtr>;
using fep::Pose;
using Eigen::Vector3d;

Path pathFrom(const urdf::ModelInterface& robot, const std::string& base, urdf::LinkConstSharedPtr link) {
    Path path;
    std::unordered_set<std::string> visited;
    while (link && link->name != base) {
        if (!link->parent_joint) return {};
        if (!visited.insert(link->name).second) throw std::runtime_error("cycle in URDF chain");
        path.push_back(link->parent_joint);
        link = robot.getLink(link->parent_joint->parent_link_name);
    }
    std::reverse(path.begin(), path.end());
    return path;
}

bool sevenAxis(const Path& path) {
    int count = 0;
    for (const auto& j : path) {
        if (j->type == urdf::Joint::FIXED) continue;
        if (j->mimic || (j->type != urdf::Joint::REVOLUTE && j->type != urdf::Joint::CONTINUOUS))
            return false;
        ++count;
    }
    return count == 7;
}

std::string findTip(const urdf::ModelInterface& robot, const std::string& base) {
    std::vector<urdf::LinkSharedPtr> links;
    robot.getLinks(links);
    std::vector<std::string> tips;
    for (const auto& link : links) {
        const bool fixedChild = std::any_of(link->child_joints.begin(), link->child_joints.end(),
                                            [](const auto& j) { return j->type == urdf::Joint::FIXED; });
        if (!fixedChild && sevenAxis(pathFrom(robot, base, link))) tips.push_back(link->name);
    }
    if (tips.empty()) throw std::runtime_error("no seven-axis tip below " + base);
    if (tips.size() > 1) {
        std::string message = "multiple tips, select one with --tip:";
        for (const auto& tip : tips) message += " " + tip;
        throw std::runtime_error(message);
    }
    return tips.front();
}

Pose origin(const urdf::Joint& joint) {
    const auto& t = joint.parent_to_joint_origin_transform;
    Eigen::Quaterniond rotation(t.rotation.w, t.rotation.x, t.rotation.y, t.rotation.z);
    Pose pose = Pose::Identity();
    pose.translation() = Vector3d(t.position.x, t.position.y, t.position.z);
    if (!pose.translation().allFinite() || !rotation.coeffs().allFinite() || rotation.norm() < 1e-12)
        throw std::invalid_argument("invalid origin for " + joint.name);
    pose.linear() = rotation.normalized().toRotationMatrix();
    return pose;
}

// Evaluate the original URDF transforms directly, independently of the DH model.
Pose evaluate(const Path& path, const fep::Joints& q, std::array<fep::JointAxis, 7>* axes = nullptr) {
    Pose pose = Pose::Identity();
    int i = 0;
    for (const auto& j : path) {
        pose = pose * origin(*j);
        if (j->type == urdf::Joint::FIXED) continue;
        Vector3d axis(j->axis.x, j->axis.y, j->axis.z);
        const double length = axis.stableNorm();
        if (!std::isfinite(length) || length == 0) throw std::invalid_argument("invalid axis for " + j->name);
        axis /= length;
        if (axes) {
            double upper = std::numeric_limits<double>::infinity(), lower = -upper;
            if (j->type == urdf::Joint::REVOLUTE) {
                if (!j->limits || !std::isfinite(j->limits->lower) || !std::isfinite(j->limits->upper) ||
                    j->limits->lower > j->limits->upper)
                    throw std::invalid_argument("invalid limits for " + j->name);
                lower = j->limits->lower;
                upper = j->limits->upper;
            }
            (*axes)[i] = {pose.translation(), pose.linear()*axis, lower, upper};
        }
        pose.rotate(Eigen::AngleAxisd(q[i++], axis));
    }
    return pose;
}

Json::Value extract(const urdf::ModelInterface& robot, const std::string& base, const std::string& tip) {
    if (!robot.getLink(base)) throw std::invalid_argument("unknown base link: " + base);
    const std::string selected = tip.empty() ? findTip(robot, base) : tip;
    const auto link = robot.getLink(selected);
    if (!link) throw std::invalid_argument("unknown tip link: " + selected);
    const Path path = pathFrom(robot, base, link);
    if (!sevenAxis(path)) throw std::invalid_argument("selected path must contain seven independent rotary joints");

    std::array<std::string, 7> names;
    int i = 0;
    for (const auto& j : path)
        if (j->type != urdf::Joint::FIXED) names[i++] = j->name;

    std::array<fep::JointAxis, 7> axes;
    const Pose zeroTip = evaluate(path, fep::Joints::Zero(), &axes);
    const auto model = fep::extractParameters(axes, zeroTip);
    const fep::FEPKinematics solver(model);
    // Excite each axis separately to detect frame/sign errors hidden at home.
    for (int sample = 0; sample < 9; ++sample) {
        fep::Joints q = fep::Joints::Zero();
        if (sample < 7) q[sample] = 0.7;
        if (sample == 7) q << 0.31, -0.52, 0.27, -0.64, 0.85, 0.46, -0.71;
        const Pose expected = evaluate(path, q), actual = solver.forward(q);
        if (!actual.matrix().allFinite() || (expected.translation() - actual.translation()).norm() > 1e-7 ||
            (expected.linear() - actual.linear()).norm() > 1e-7)
            throw std::runtime_error("extracted DH model failed forward kinematics verification");
    }
    return fep::io::modelJson(model, names, base, selected);
}

constexpr char usage[] = "Usage: fep_from_urdf FILE [--base LINK] [--tip LINK]\n";
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") { std::cout << usage; return 0; }
    if (argc < 2) { std::cerr << usage; return 2; }
    try {
        std::string base, tip;
        for (int i = 2; i < argc; i += 2) {
            const std::string opt = argv[i];
            auto* value = opt == "--base" ? &base : opt == "--tip" ? &tip : nullptr;
            if (!value || !value->empty() || i+1 >= argc || argv[i+1][0] == '-') {
                std::cerr << usage; return 2;
            }
            *value = argv[i+1];
        }
        const auto robot = urdf::parseURDFFile(argv[1]);
        if (!robot || !robot->getRoot()) throw std::runtime_error("cannot read URDF: " + std::string(argv[1]));
        if (base.empty()) base = robot->getRoot()->name;
        fep::io::write(extract(*robot, base, tip));
    } catch (const std::exception& error) {
        std::cerr << "fep_from_urdf: " << error.what() << '\n';
        return 1;
    }
}
