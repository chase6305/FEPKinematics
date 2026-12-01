#pragma once

#include <Eigen/Geometry>
#include <array>
#include <cstdint>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace fep {

using Pose = Eigen::Isometry3d;
using Joints = Eigen::Matrix<double, 7, 1>;

bool isRigidPose(const Pose& pose);

// Standard DH: Rz(q + theta) Tz(d) Tx(a) Rx(alpha).
struct DHJoint {
    double theta = 0, d = 0, a = 0, alpha = 0;
    double lower = -3.141592653589793, upper = 3.141592653589793;
};

struct FEPParameters {
    Pose base = Pose::Identity();  // selected base to first DH frame
    std::array<DHJoint, 7> joints{};
    Pose tip = Pose::Identity();   // last DH frame to selected tip
};

struct Configuration {
    int shoulder, elbow, wrist;   // signs of q2, q4, q6 (zero is positive)
    double redundancy;            // starting value for q7
};

struct LineSample {
    double progress;  // common translation and rotation progress, in [0, 1]
    Joints joints;
};

enum class SolveMethod { PoseOnly, Analytical, Seeded, Configuration, AllConfigurations, NearestRedundancy };

class FEPKinematics {
public:
    explicit FEPKinematics(FEPParameters parameters);
    const FEPParameters& parameters() const noexcept { return parameters_; }

    Joints defaultSeed() const;
    Pose forward(const Joints& joints) const;
    static Configuration configuration(const Joints& joints);

    // Closed-form branches at the specified q7; the seed selects periodic and
    // singular representatives and orders the results. No numerical refinement.
    bool supportsAnalytical() const noexcept { return analytical_.has_value(); }
    std::vector<Joints> solveAnalytical(const Pose& target, double q7, const Joints& seed) const;

    // Dual parameterization: prescribe q4, derive the possible q7 values,
    // then solve the wrist and shoulder in closed form.
    std::vector<Joints> solveFixedQ4(const Pose& target, double q4, const Joints& seed) const;

    // Prescribe joint 5 or 6 and intersect the elbow and wrist constraints.
    // At a singularity, the seed selects representatives of a free family.
    std::vector<Joints> solveFixedQ5(const Pose& target, double q5, const Joints& seed) const;
    std::vector<Joints> solveFixedQ6(const Pose& target, double q6, const Joints& seed) const;

    // Pose-only search over the redundancy. Returns the lowest travel found.
    std::optional<Joints> solvePose(const Pose& target, const Joints& seed) const;

    // Position of the TCP in base coordinates; its orientation is unconstrained.
    std::optional<Joints> solvePosition(const Eigen::Vector3d& target, const Joints& seed) const;

    // Prescribed Cartesian waypoints following the fixed start. Minimize
    // joint increments and second differences jointly across the path. The
    // optional bound is in radians per waypoint (including the first step).
    // Failure returns nullopt; success returns one configuration per target.
    std::optional<std::vector<Joints>> solvePath(const std::vector<Pose>& targets, const Joints& start,
        double maxStep = std::numeric_limits<double>::infinity()) const;

    // Straight TCP translation with shortest-arc rotation from forward(start)
    // to end. Both share one progress value, redistributed over the intervals.
    // maxStep bounds actual joint angle changes in radians, including the
    // first step from start. Returned samples exclude the start and include end.
    std::optional<std::vector<LineSample>> solveLine(const Pose& end, const Joints& start,
        std::size_t intervals, double maxStep = std::numeric_limits<double>::infinity()) const;
    // Straight TCP translation; the wrist orientation is free at every sample.
    std::optional<std::vector<LineSample>> solvePositionLine(const Eigen::Vector3d& end, const Joints& start,
        std::size_t intervals, double maxStep = std::numeric_limits<double>::infinity()) const;

    // A candidate must satisfy limits and both 1e-5 pose tolerances.
    // A local search can return no solution for a reachable target.
    std::vector<Joints> solve(const Pose& target, const Joints& seed,
                              SolveMethod method = SolveMethod::PoseOnly) const;
    std::optional<Joints> solveConfiguration(const Pose& target, const Joints& seed,
                                             const Configuration& branch) const;

private:
    struct AnalyticalGeometry {
        Pose home;
        std::array<Eigen::Vector3d, 7> axes;
        Eigen::Vector3d shoulder, elbow, wrist, lastAxisPoint;
        Eigen::Vector2d armLengths;
        double maxWristToTip;
        double elbowOffset, elbowRadius, elbowPhase, elbowTolerance;
        std::optional<double> shoulderPhase;
    };
    void prepareAnalytical();
    std::vector<Joints> fixedWrist(const Pose& target, int joint, double angle, const Joints& seed) const;
    std::vector<Joints> analyticalBranches(const Pose& target, const Pose& displacement,
        double q7, std::optional<double> q4, const Joints& seed,
        std::optional<double> nearestCost = std::nullopt, double shoulderAxisTolerance = 1e-8) const;
    std::vector<Joints> elbowBranches(const Pose& target, const Pose& displacement,
        double q4, const Joints& seed, std::optional<double> nearestCost) const;
    std::optional<Joints> searchPose(const Pose& target, const Joints& seed, bool recover) const;
    // Candidate (q4, q7) pairs at shoulder limits and singularities.
    std::vector<std::pair<double,double>> shoulderAnglePairs(const Pose& displacement, const Joints& seed) const;
    std::optional<Joints> recoverPose(const Pose& target, const Pose& displacement, const Joints& seed,
                                     double lowerWrist, double upperWrist) const;
    Pose evaluate(const Joints& q, Eigen::Matrix<double, 6, 7>* jacobian) const;
    static Eigen::Matrix<double,6,1> poseError(const Pose& target, const Pose& actual);
    static bool matchesPose(const Pose& target, const Pose& actual);
    bool inWorkspace(const Pose& target) const;
    bool inPositionWorkspace(const Eigen::Vector3d& target) const;
    using WristMask = std::uint32_t;
    static constexpr int wristCellCount = std::numeric_limits<WristMask>::digits;
    // A requested mask refers to the supplied finite q7 window of at most one turn.
    bool withinWristLimits(const Pose& target, const Joints& lower, const Joints& upper,
                           WristMask* wristCells = nullptr) const;
    bool withinWristReach(const Pose& target, const Joints& start, double jointTravel,
                          bool positionOnly) const;
    std::optional<Joints> iterate(const Pose& target, Joints q,
                                  const Joints& lower, const Joints& upper) const;
    static constexpr int defaultIKIterations = 200;
    template<int TaskRows>
    std::optional<Joints> iterateTask(const Pose& target, Joints q, const Joints& lower,
                                      const Joints& upper, int maxIterations = defaultIKIterations,
                                      Eigen::Matrix<double,6,7>* acceptedJacobian = nullptr,
                                      Joints* closest = nullptr) const;
    bool withinShoulderSteps(const std::vector<Pose>& targets, const Pose& initial,
                             const Joints& start, double maxStep, bool initialEdges = false) const;
    struct BoundedPathSearch;
    struct PathRefinement;
    std::optional<std::vector<Joints>> retraceBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, const Pose& initial, bool repeated) const;
    std::optional<std::vector<Joints>> refineBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep) const;
    std::optional<std::vector<Joints>> tightenBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, const std::vector<Joints>& reference) const;
    std::optional<std::vector<Joints>> smoothWaypoints(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, std::vector<Joints>* reference = nullptr) const;
    std::optional<std::vector<Joints>> recoverBoundedPath(const std::vector<Pose>& targets,
        const Joints& start, double maxStep, const std::vector<Joints>& reference) const;
    std::optional<std::vector<LineSample>> planLine(const Pose& end, const Joints& start,
        std::size_t intervals, double maxStep, bool positionOnly) const;

    FEPParameters parameters_;
    struct Twist { double cosine, sine; };
    std::array<Twist, 7> twists_;
    Joints lower_, upper_;
    double reach_ = 0;
    std::optional<AnalyticalGeometry> analytical_;
};

} // namespace fep
