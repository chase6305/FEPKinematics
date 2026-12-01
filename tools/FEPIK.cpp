#include "ModelJson.h"
#include <fep_kinematics/ModelIO.h>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
constexpr char usage[] = "Usage: fep_ik MODEL.json TARGET.json [--seed Q1 Q2 Q3 Q4 Q5 Q6 Q7]"
                         " [--method pose|analytical|seeded|configuration|all|nearest] [--q4 ANGLE | --q5 ANGLE | --q6 ANGLE | --q7 ANGLE]\n"
                         "       fep_ik MODEL.json WAYPOINTS.json --path --seed Q1 Q2 Q3 Q4 Q5 Q6 Q7 [--max-step RAD]\n"
                         "       fep_ik MODEL.json END.json --line INTERVALS --seed Q1 Q2 Q3 Q4 Q5 Q6 Q7 [--max-step RAD]\n"
                         "       fep_ik MODEL.json XYZ.json --position-only [--seed Q1 Q2 Q3 Q4 Q5 Q6 Q7]\n"
                         "       fep_ik MODEL.json XYZ.json --position-only --line INTERVALS --seed Q1 Q2 Q3 Q4 Q5 Q6 Q7 [--max-step RAD]\n";

fep::SolveMethod method(const std::string& name) {
    if (name == "pose") return fep::SolveMethod::PoseOnly;
    if (name == "analytical") return fep::SolveMethod::Analytical;
    if (name == "seeded") return fep::SolveMethod::Seeded;
    if (name == "configuration") return fep::SolveMethod::Configuration;
    if (name == "all") return fep::SolveMethod::AllConfigurations;
    if (name == "nearest") return fep::SolveMethod::NearestRedundancy;
    throw std::invalid_argument("unknown IK method: " + name);
}

Json::Value anglesJson(const fep::Joints& q) {
    Json::Value out(Json::arrayValue);
    for (int i = 0; i < 7; ++i) out.append(q[i]);
    return out;
}

double finiteNumber(const std::string& text) {
    std::size_t end;
    const double q = std::stod(text, &end);
    if (!std::isfinite(q) || end != text.size()) throw std::invalid_argument("expected a finite number: " + text);
    return q;
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") { std::cout << usage; return 0; }
    if (argc < 3) { std::cerr << usage; return 2; }
    try {
        const fep::FEPKinematics solver(fep::loadModel(argv[1]));
        const auto input = fep::io::readFile(argv[2]);
        fep::Joints seed = solver.defaultSeed();
        std::optional<fep::SolveMethod> requested;
        std::optional<double> q7, q4, q5, q6, stepBound;
        bool path = false, hasSeed = false, positionOnly = false;
        std::optional<std::size_t> intervals;
        for (int i = 3; i < argc;) {
            const std::string opt = argv[i++];
            if (opt == "--seed" && i + 7 <= argc) {
                hasSeed = true;
                for (int k = 0; k < 7; ++k) seed[k] = finiteNumber(argv[i++]);
            } else if (opt == "--line" && i < argc) {
                const std::string count = argv[i++];
                if (count.empty() || count.find_first_not_of("0123456789") != std::string::npos)
                    throw std::invalid_argument("--line requires a positive interval count");
                const auto n = std::stoull(count);
                if (!n || n > std::numeric_limits<std::size_t>::max())
                    throw std::invalid_argument("invalid interval count");
                intervals = static_cast<std::size_t>(n);
            } else if (opt == "--path") {
                path = true;
            } else if (opt == "--position-only") {
                positionOnly = true;
            } else if (opt == "--max-step" && i < argc) {
                stepBound = finiteNumber(argv[i++]);
                if (*stepBound < 0) throw std::invalid_argument("max-step must be nonnegative");
            } else if (opt == "--q4" && i < argc) {
                q4 = finiteNumber(argv[i++]);
            } else if (opt == "--q5" && i < argc) {
                q5 = finiteNumber(argv[i++]);
            } else if (opt == "--q6" && i < argc) {
                q6 = finiteNumber(argv[i++]);
            } else if (opt == "--q7" && i < argc) {
                q7 = finiteNumber(argv[i++]);
            } else if (opt == "--method" && i < argc) {
                requested = method(argv[i++]);
            } else {
                std::cerr << usage; return 2;
            }
        }
        const int fixed = q4.has_value()+q5.has_value()+q6.has_value()+q7.has_value();
        std::vector<fep::Joints> results;
        bool success;
        if (positionOnly && (requested || fixed || path))
            throw std::invalid_argument("--position-only accepts an XYZ target for a single point or --line");
        if (intervals) {
            if (!hasSeed || path || requested || fixed)
                throw std::invalid_argument("line requires a fixed start supplied by --seed");
            const double bound = stepBound.value_or(std::numeric_limits<double>::infinity());
            auto planned = positionOnly
                ? solver.solvePositionLine(fep::io::readPosition(input), seed, *intervals, bound)
                : solver.solveLine(fep::io::readPose(input), seed, *intervals, bound);
            Json::Value out(Json::arrayValue);
            if (planned) {
                for (const auto& sample : *planned) {
                    Json::Value point;
                    point["progress"] = sample.progress;
                    point["joints"] = anglesJson(sample.joints);
                    out.append(point);
                }
            }
            fep::io::write(out);
            return planned ? 0 : 3;
        }
        if (path) {
            if (!hasSeed || requested || fixed || !input.isArray())
                throw std::invalid_argument("path requires a waypoint array and --seed");
            std::vector<fep::Pose> waypoints;
            for (const auto& row : input) waypoints.push_back(fep::io::readPose(row));
            auto planned = solver.solvePath(waypoints, seed, stepBound.value_or(std::numeric_limits<double>::infinity()));
            success = planned.has_value();
            if (planned) results = std::move(*planned);
        } else if (positionOnly) {
            if (stepBound) throw std::invalid_argument("--max-step requires --path or --line");
            auto q = solver.solvePosition(fep::io::readPosition(input), seed);
            success = q.has_value();
            if (q) results.push_back(*q);
        } else {
            if (stepBound) throw std::invalid_argument("--max-step requires --path or --line");
            const auto target = fep::io::readPose(input);
            const auto strategy = requested.value_or(fixed ? fep::SolveMethod::Analytical : fep::SolveMethod::PoseOnly);
            if (fixed > 1 || (fixed && strategy != fep::SolveMethod::Analytical))
                throw std::invalid_argument("choose one fixed joint with analytical IK");
            if ((strategy == fep::SolveMethod::Analytical || strategy == fep::SolveMethod::PoseOnly) &&
                !solver.supportsAnalytical())
                throw std::invalid_argument("analytical geometry unsupported; specify --method seeded for numerical IK");
            if (q4) results = solver.solveFixedQ4(target, *q4, seed);
            else if (q5) results = solver.solveFixedQ5(target, *q5, seed);
            else if (q6) results = solver.solveFixedQ6(target, *q6, seed);
            else if (q7) results = solver.solveAnalytical(target, *q7, seed);
            else results = solver.solve(target, seed, strategy);
            success = !results.empty();
        }
        Json::Value out(Json::arrayValue);
        for (const auto& q : results) out.append(anglesJson(q));
        fep::io::write(out);
        return success ? 0 : 3;
    } catch (const std::exception& error) {
        std::cerr << "fep_ik: " << error.what() << '\n';
        return 1;
    }
}
