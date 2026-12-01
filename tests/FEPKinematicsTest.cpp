#include <fep_kinematics/ExtractParameters.h>
#include "../src/JointNullspace.h"
#include "../src/JointStepBox.h"
#include "../src/RedundancyInterval.h"
#include "../src/WristPolynomial.h"

#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {

using namespace fep;
constexpr double pi = 3.14159265358979323846;

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void checkSolution(const FEPKinematics& solver, const Pose& target, const Joints& q) {
    const Pose actual = solver.forward(q);
    check((actual.translation() - target.translation()).norm() <= 1e-5, "IK position residual");
    check(Eigen::AngleAxisd(actual.linear().transpose()*target.linear()).angle() <= 1e-5, "IK angular residual");
    for (int i = 0; i < 7; ++i) {
        const auto& row = solver.parameters().joints[i];
        check(q[i] >= row.lower && q[i] <= row.upper, "IK outside limits");
    }
}

void testJointNullspace() {
    Eigen::Matrix<double,6,7> jacobian;
    jacobian.leftCols<6>().setIdentity();
    jacobian.col(6) << .7,-.2,.1,.8,-.4,.3;
    Joints expected;
    expected << -jacobian.col(6),1.;
    const auto regular = detail::poseNullDirection(jacobian);
    check(std::abs(std::abs(regular.dot(expected.normalized()))-1) < 1e-12, "regular null direction");
    // Dependent task rows still admit a unit joint direction with zero task motion.
    jacobian.row(4) = jacobian.row(1);
    jacobian.row(5).setZero();
    const auto singular = detail::poseNullDirection(jacobian);
    check(std::abs(singular.norm()-1) < 1e-12 && (jacobian*singular).norm() < 1e-12,
          "singular null direction");
}

void testNeighborStepBoxes() {
    constexpr double step = .035;
    Joints left = Joints::Zero(), right = Joints::Zero();
    left[5] = .0063413647099744052;
    right[5] = -.063658635290025606;
    detail::JointStepBox box(left,step,Joints::Constant(-1),Joints::Constant(1));
    auto overlap = box;
    check(overlap.intersectStep(left,step), "lost coincident step boxes");
    check(!box.intersectStep(right,step) && box.lo[5] > box.hi[5],
          "accepted inverted neighbor bounds");
}

void testRedundancyInterval() {
    using detail::advanceRedundancy;
    using detail::RedundancyInterval;
    Joints previous = Joints::Zero(), next = Joints::Zero(), delta = Joints::Zero();
    previous[0] = 1;
    previous[1] = -1;
    next[0] = next[1] = 1;
    // |v-u| and |v+u| both at most .25, with u in [.1,.3].
    // The almost stationary third axis further requires |.05-2v| <= .25.
    previous[2] = 1e-15;
    next[2] = -2;
    delta[2] = .05;
    RedundancyInterval travel{-1,1};
    check(advanceRedundancy({.1,.3},travel,previous,next,delta,.25), "lost reachable interval");
    check(std::abs(travel.lo+.1) < 1e-12 && std::abs(travel.hi-.15) < 1e-12,
          "incorrect reachable interval");
    // At u=.25, the two limiting axes can meet only at v=0.
    travel = {-1,1};
    check(advanceRedundancy({.25,.25},travel,previous,next,delta,.25) &&
          travel.lo <= 0 && travel.hi >= 0 && travel.hi-travel.lo < 1e-12, "lost touching interval");
    // With a stationary successor the two axes require incompatible u.
    next.setZero();
    delta[0] = delta[1] = .2;
    travel = {-1,1};
    check(!advanceRedundancy({-1,1},travel,previous,next,delta,.1), "accepted disconnected postures");
}

void testWristPolynomial() {
    using namespace fep::detail::wrist;
    const auto checkRoots = [](const Polynomial& polynomial, std::initializer_list<long double> expected) {
        const Roots roots = realRoots<4>(polynomial);
        check(roots.count == static_cast<int>(expected.size()), "wrist polynomial root count");
        int i = 0;
        for (long double root : expected)
            check(std::abs(roots.values[i++]-root) < 2e-10L, "wrist polynomial root location");
    };
    // Four crossings, then a repeated interior root and a repeated chart endpoint.
    checkRoots({9.L/256,0,-.625L,0,1}, {-.75L,-.25L,.25L,.75L});
    checkRoots({.25L,.5L,-.75L,-1,1}, {-.5L,1.L});
    checkRoots({1.0625L,-.5L,1,0,0}, {});
    // Preserve stationary points inside the normalized wrist residual tolerance.
    checkRoots({.0625L+1e-16L,-.5L,1,0,0}, {.25L});
    constexpr long double gap = 1.L/8192;
    checkRoots({.0625L-gap*gap,-.5L,1,0,1e-24L}, {.25L-gap,.25L+gap});
    checkRoots({0,0,0,0,0}, {});

    // At a stationary residual of 1e-6, rounding can change the selected
    // refinement. The predictor must follow the ordinary derivative tree.
    Polynomial boundary{-6.0614115580705515603340e178L, 4.7647027768086677653870e179L,
                        -9.5957028923391947687572e179L,-1.7242122074671348796334e179L,
                         1.0000000000000000000258e180L};
    const long double scale = boundary[4];
    for (auto& coefficient : boundary) coefficient /= scale;
    Polynomial derivative{};
    for (int i = 1; i <= 4; ++i) derivative[i-1] = i*boundary[i];
    const auto critical = realRoots<3>(derivative);
    bool bisect = false;
    for (int i = 0; i < critical.count; ++i)
        if (std::abs(evaluate<4>(boundary,critical.values[i])) < 1e-6L) bisect = true;
    const auto expected = realRoots<4>(boundary,bisect,false), actual = realRoots<4>(boundary);
    check(actual.count == expected.count && actual.values == expected.values, "wrist refinement at threshold");
}

double distance(const Joints& a, const Joints& b) {
    double sum = 0;
    for (int i = 0; i < 7; ++i) sum += std::pow(std::remainder(a[i]-b[i], 2*pi), 2);
    return sum;
}

void testSolver() {
    FEPParameters p;
    p.base.translate(Eigen::Vector3d(0.4,-0.1,0.2));
    p.base.rotate(Eigen::AngleAxisd(0.6, Eigen::Vector3d::UnitZ()));
    p.tip.translate(Eigen::Vector3d(0.1,0.05,-0.02));
    p.tip.rotate(Eigen::AngleAxisd(-0.2, Eigen::Vector3d::UnitX()));
    for (int i = 0; i < 7; ++i) {
        p.joints[i].alpha = i % 2 ? -pi/2 : pi/2;
        p.joints[i].d = i % 2 ? 0 : 0.25;
        p.joints[i].a = i % 3 ? 0.08 : 0;
    }
    p.joints[0].lower = p.joints[0].upper = 0.25;
    p.joints[6].upper = std::numeric_limits<double>::infinity();
    p.joints[6].lower = -p.joints[6].upper;
    FEPKinematics solver(p);
    Joints q;
    q << 0.25, -0.5, 0.7, -1.2, 0.8, 0.6, 2*pi+0.3;
    const Pose target = solver.forward(q);
    const Joints seed = q + Joints::Constant(0.09);
    check(solver.defaultSeed()[0] == 0.25 && solver.defaultSeed()[6] == 0, "default seed");
    for (auto mode : {SolveMethod::Seeded, SolveMethod::Configuration,
                      SolveMethod::AllConfigurations, SolveMethod::NearestRedundancy}) {
        const auto results = solver.solve(target, seed, mode);
        check(!results.empty(), "missing nearby IK");
        double previous = -1;
        for (const auto& result : results) {
            checkSolution(solver, target, result);
            const double cost = distance(result, seed);
            check(cost >= previous, "candidate order");
            previous = cost;
        }
    }
    auto branch = solver.configuration(seed);
    auto chosen = solver.solveConfiguration(target, seed, branch);
    check(chosen.has_value(), "missing requested configuration");
    auto got = solver.configuration(*chosen);
    check(branch.shoulder == got.shoulder && branch.elbow == got.elbow && branch.wrist == got.wrist,
          "wrong configuration");
    branch.shoulder = 2;
    check(!solver.solveConfiguration(target, seed, branch), "invalid branch");
    Pose unreachable = target;
    unreachable.translation().x() += 20;
    check(solver.solve(unreachable, seed, SolveMethod::Seeded).empty(), "unreachable target");
    Pose invalid = target;
    invalid.linear().col(0) *= -1;
    check(solver.solve(invalid, seed, SolveMethod::Seeded).empty(), "reflection target");
    check(solver.solve(target, Joints::Constant(std::nan("")), SolveMethod::Seeded).empty(), "nonfinite seed");

    // The projected path keeps a fixed joint and the winding of a continuous wrist.
    std::vector<Pose> targets;
    for (int i = 1; i <= 24; ++i) {
        const double t = static_cast<double>(i)/24;
        Joints posture = q;
        posture[2] += .12*t;
        posture[4] += .08*std::sin(pi*t);
        posture[6] -= .09*t;
        targets.push_back(solver.forward(posture));
    }
    const auto path = solver.solvePath(targets,q,.025);
    check(path && path->size() == targets.size(), "missing curved waypoint path");
    Joints previous = q;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        checkSolution(solver,targets[i],(*path)[i]);
        check(((*path)[i]-previous).lpNorm<Eigen::Infinity>() <= .025, "waypoint step bound");
        previous = (*path)[i];
    }
    check(!solver.solvePath(targets,q,0), "moving waypoint path accepted zero travel");

    Pose before = target, after = target;
    before.translation().x() -= .99e-5;
    after.translation().x() += .99e-5;
    before.rotate(Eigen::AngleAxisd(-.99e-5,Eigen::Vector3d::UnitZ()));
    after.rotate(Eigen::AngleAxisd(.99e-5,Eigen::Vector3d::UnitZ()));
    for (const double cap : {0.,.025,std::numeric_limits<double>::infinity()}) {
        const auto stationary = solver.solvePath({before,before,after},q,cap);
        check(stationary && *stationary == std::vector<Joints>(3,q), "stationary waypoint residuals");
        check(!solver.solvePath({before,invalid,before},q,cap), "invalid waypoint during hold");
    }
}

void testParallelAxes() {
    std::array<JointAxis, 7> axes;
    for (int i = 0; i < 7; ++i) {
        const double x = i == 1 ? 0 : i * 0.15;
        axes[i] = {{x, 0, 0.11*i}, (i % 2 ? -2 : 1)*Eigen::Vector3d::UnitZ(), -1, 1};
    }
    Pose home = Pose::Identity();
    home.translate(Eigen::Vector3d(1, 0.3, -0.1));
    const auto model = extractParameters(axes, home);
    check(!fepDimensions(model), "parallel chain labeled as offset FEP");
    const FEPKinematics solver(model);
    const Joints q = Joints::LinSpaced(-0.9, 0.6);
    Pose expected = Pose::Identity();
    for (int i = 0; i < 7; ++i) {
        expected.translate(axes[i].point);
        expected.rotate(Eigen::AngleAxisd(q[i], axes[i].direction.normalized()));
        expected.translate(-axes[i].point);
    }
    expected = expected * home;
    check(solver.forward(q).matrix().isApprox(expected.matrix(), 1e-12), "parallel-axis extraction");
}

void testLineAtFullExtension() {
    using Eigen::Vector3d;
    const Vector3d shoulder(0, 0, 0), elbow(1, 0, 0), wrist(2, 0, 0);
    const std::array<JointAxis, 7> axes{{
        {shoulder, Vector3d::UnitZ(), -2, 2}, {shoulder, Vector3d::UnitX(), -2, 2},
        {shoulder, Vector3d::UnitY(), -2, 2}, {elbow, Vector3d::UnitZ(), -2, 2},
        {wrist, Vector3d::UnitY(), -2, 2}, {wrist, Vector3d::UnitZ(), -2, 2},
        {wrist, Vector3d::UnitX(), -2, 2}
    }};
    Pose home = Pose::Identity();
    home.translation() = wrist + Vector3d(0, .1, 0);
    const FEPKinematics solver(extractParameters(axes, home));
    check(solver.supportsAnalytical(), "full-extension reach fixture geometry");
    const Joints start = Joints::Zero();
    Pose end = home;
    end.translation().x() += 5e-6;
    const auto path = solver.solveLine(end, start, 3, 0.0);
    check(path && path->size() == 3, "reach bound rejected endpoint within FK tolerance");
    checkSolution(solver, end, path->back().joints);
    end.translation().x() += .001;
    check(!solver.solveLine(end, start, 3), "extended arm accepted unreachable endpoint");
}

void testBoundedWristLine() {
    using Eigen::Vector3d;
    const Vector3d shoulder(.1,-.2,.3), elbow(.35,-.16,.42), wrist(.57,-.04,.38);
    const Vector3d flange = wrist+Vector3d(.035,-.015,.022);
    const Vector3d toolAxis = Vector3d(1,2,-1).normalized();
    const double startAngle = 5*pi-.04;
    std::array<JointAxis,7> axes{{
        {shoulder,Vector3d::UnitZ(),.2,.2},{shoulder,Vector3d::UnitY(),-.4,-.4},
        {shoulder,Vector3d::UnitX(),.3,.3},{elbow,Vector3d(1,2,0).normalized(),-.7,-.7},
        {wrist,Vector3d(1,0,1).normalized(),.45,.45},{wrist,Vector3d(0,1,1).normalized(),-.2,-.2},
        {flange,toolAxis,startAngle-.1,startAngle+.12}
    }};
    Pose home = Pose::Identity();
    home.translation() = flange+.06*toolAxis;
    home.rotate(Eigen::AngleAxisd(.4,Vector3d::UnitY()));
    for (bool continuous : {false,true}) {
        if (continuous) {
            axes[6].upper = std::numeric_limits<double>::infinity();
            axes[6].lower = -axes[6].upper;
        }
        const FEPKinematics arm(extractParameters(axes,home));
        check(arm.supportsAnalytical(),"oblique wrist fixture geometry");
        Joints start;
        start << .2,-.4,.3,-.7,.45,-.2,startAngle;
        Joints finish = start;
        finish[6] += .12;
        const Pose target = arm.forward(finish);
        const auto line = arm.solveLine(target,start,6,.021);
        check(line && line->size() == 6,"bounded wrist arc across pi");
        Joints previous = start;
        for (const auto& sample : *line) {
            Joints reference = start;
            reference[6] += .12*sample.progress;
            checkSolution(arm,arm.forward(reference),sample.joints);
            check((sample.joints-previous).lpNorm<Eigen::Infinity>() <= .021,"wrist step bound");
            previous = sample.joints;
        }
        check(!arm.solveLine(target,start,6,.019),"insufficient travel for wrist turn");
    }
}

void testIndependentWristProjections() {
    using Eigen::Vector3d;
    const Vector3d shoulder(0,0,.2), elbow(.3,0,.2), wrist(.52,0,.2);
    const Vector3d x = Vector3d::UnitX(), y = Vector3d::UnitY(), z = Vector3d::UnitZ();
    for (int joint : {4,5}) {
        // Length and projection each see only one harmonic on either side.
        // The two columns span distinct lines, so both angles are determined.
        const Vector3d flange = wrist+.08*(joint == 4 ? y : x);
        const std::array<JointAxis,7> axes{{
            {shoulder,z,-2.6,2.6},{shoulder,y,-2.6,2.6},{shoulder,x,-2.6,2.6},
            {elbow,y,-2.6,2.6},{wrist,x,-2.6,2.6},{wrist,y,-2.6,2.6},{flange,z,-2.6,2.6}
        }};
        Pose home = Pose::Identity();
        home.translation() = flange+.025*z;
        const FEPKinematics arm(extractParameters(axes,home));
        Joints reference, seed;
        reference << .3,-.45,.7,-1.1,(joint == 4 ? 0 : -.35),.55,.4;
        seed << -.8,.6,-1.4,.3,.9,-.85,-.4;
        const Pose target = arm.forward(reference);
        const auto states = joint == 4 ? arm.solveFixedQ5(target,reference[joint],seed)
                                       : arm.solveFixedQ6(target,reference[joint],seed);
        bool found = false;
        for (const auto& state : states) {
            check(state[joint] == reference[joint],"prescribed wrist angle changed");
            checkSolution(arm,target,state);
            found |= (state-reference).norm() < 1e-7;
        }
        check(found,"missing isolated root for rank-one wrist constraints");
    }
}

void testDependentWristProjections() {
    using Eigen::Vector3d;
    const Vector3d shoulder(.1,.05,.2), elbow = shoulder+Vector3d(.24,.04,.07);
    const Vector3d wrist = elbow+Vector3d(.23,-.03,.04), flange = wrist+Vector3d(.06,.03,.04);
    const Vector3d x = Vector3d::UnitX(), y = Vector3d::UnitY(), z = Vector3d::UnitZ();
    Pose home = Pose::Identity();
    home.translation() = flange+.04*z;
    for (int joint : {4,5}) {
        // At the prescribed zero angle the remaining wrist axis is parallel
        // to q4 and q7. The axial projection supplies no second equation.
        const Vector3d shared = joint == 4 ? y : x;
        std::array<JointAxis,7> axes{{
            {shoulder,z,-2.3,2.3},{shoulder,y,-1.3,1.3},{shoulder,x,-2.3,2.3},
            {elbow,shared,-1.8,1.8},{wrist,x,-1.2,1.2},{wrist,y,-1.2,1.2},{flange,shared,-2.1,2.1}
        }};
        const auto verify = [&](const Joints& reference, const Joints& seed) {
            const FEPKinematics arm(extractParameters(axes,home));
            const Pose goal = arm.forward(reference);
            const auto states = joint == 4 ? arm.solveFixedQ5(goal,reference[joint],seed)
                                           : arm.solveFixedQ6(goal,reference[joint],seed);
            check(!states.empty(),"missing constrained solution on a wrist continuum");
            for (const auto& q : states) {
                check(q[joint] == reference[joint],"prescribed angle changed on a wrist continuum");
                checkSolution(arm,goal,q);
            }
        };
        axes[9-joint].lower = -.28;
        axes[9-joint].upper = -.13;
        Joints reference, seed;
        if (joint == 4) {
            reference << .40996,-1.06059,-1.64170,.00776,0,-.13676,1.21805;
            seed << -1.13681,.36596,-1.61427,1.17901,-.65599,-.14556,-1.57923;
        } else {
            reference << 1.07832,.75362,-.83952,1.70649,-.23770,0,.51069;
            seed << -1.60012,-1.20963,.33807,.93516,-.25648,-.18599,1.43986;
        }
        verify(reference,seed);
        if (joint == 4) {
            // The allowed shoulder arc can lie between regular wrist samples.
            axes[0].lower = .12; axes[0].upper = .22;
            axes[1].lower = .31; axes[1].upper = .45;
            axes[2].lower = -.15; axes[2].upper = .15;
            axes[5].lower = -1.2; axes[5].upper = 1.2;
            reference << .2185783759,.4459983531,-.1274002306,.1707004427,0,-.5512734139,2.0501060717;
            seed << .1207288183,.4116704171,-.1085834933,-1.4713570721,.7225157318,-.7159933475,.6699316923;
            verify(reference,seed);
        }
    }
}

void testHalfTurnAndFreeWrist() {
    // Only the seventh joint moves. At pi both arcs reach the same orientation,
    // and the joint limit allows just the negative arc.
    FEPParameters p;
    for (auto& j : p.joints) j.lower = j.upper = 0;
    p.joints[6].lower = -pi;
    FEPKinematics solver(p);
    const Joints start = Joints::Zero();
    Pose target = Pose::Identity();
    target.rotate(Eigen::AngleAxisd(pi,Eigen::Vector3d::UnitZ()));
    const auto path = solver.solveLine(target,start,8);
    check(path && path->size() == 8, "alternative half-turn arc");
    for (const auto& sample : *path) {
        Pose expected = Pose::Identity();
        expected.rotate(Eigen::AngleAxisd(-pi*sample.progress,Eigen::Vector3d::UnitZ()));
        checkSolution(solver, expected, sample.joints);
    }
    check(!solver.solveLine(target,start,8,.1), "half-turn exceeds per-step limit");
    const auto free = solver.solvePositionLine(target.translation(),start,8,0);
    check(free && free->size() == 8 && free->back().joints.isZero(), "position-only stationary tool");
    const auto hold = solver.solvePositionLine(target.translation(),start,120);
    check(hold && hold->size() == 120 && hold->back().joints.isZero(), "unbounded stationary line");
}

void testStraightArmFold() {
    FEPParameters p;
    for (auto& j : p.joints) j.lower = j.upper = 0;
    // Two unit links along X and a wrist that can undo their rotation.
    for (int j : {0,1,2}) { p.joints[j].lower = -1; p.joints[j].upper = 1; }
    p.joints[0].a = p.joints[1].a = 1;
    const FEPKinematics solver(p);
    const Joints start = Joints::Zero();
    Pose target = solver.forward(start);
    target.translation().x() -= .06;
    for (bool freeWrist : {false,true}) {
        const auto line = freeWrist ? solver.solvePositionLine(target.translation(),start,30,.025)
                                    : solver.solveLine(target,start,30,.025);
        check(line && line->size() == 30, "failed to leave a stretched singularity");
        Joints last = start;
        for (const auto& sample : *line) {
            const auto actual = solver.forward(sample.joints);
            const Eigen::Vector3d expected(2-.06*sample.progress,0,0);
            check((actual.translation()-expected).norm() <= 1e-5, "fold left segment");
            if (!freeWrist) check(Eigen::AngleAxisd(actual.linear()).angle() <= 1e-5,"fold wrist rotation");
            check((sample.joints-last).lpNorm<Eigen::Infinity>() <= .025,"fold exceeded joint limit");
            last = sample.joints;
        }
    }
}

void testContinuousWristLine() {
    FEPParameters p;
    for (auto& j : p.joints) j.lower = j.upper = 0;
    p.joints[6].upper = std::numeric_limits<double>::infinity();
    p.joints[6].lower = -p.joints[6].upper;
    const FEPKinematics solver(p);
    Joints start = Joints::Zero();
    start[6] = 5*pi-.04;
    Pose target = solver.forward(start);
    target.rotate(Eigen::AngleAxisd(.12,Eigen::Vector3d::UnitZ()));
    for (int n : {1,2,7,120}) {
        const double bound = .13/n;
        const auto line = solver.solveLine(target,start,n,bound);
        check(line && static_cast<int>(line->size()) == n, "lost winding at pi");
        double old = start[6];
        for (const auto& sample : *line) {
            const double angle = sample.joints[6];
            check(std::abs(angle-old) <= bound, "actual continuous-joint travel");
            check(std::abs(angle-start[6]-.12*sample.progress) <= 1e-5, "wrong winding");
            old = angle;
        }
    }
    check(!solver.solvePositionLine(Eigen::Vector3d::Constant(std::nan("")),start,8),
          "nonfinite position target");
    check(!solver.solveLine(target,start,8,-.01), "negative step bound");
}
} // namespace

int main() {
    try {
        testJointNullspace();
        testNeighborStepBoxes();
        testRedundancyInterval();
        testWristPolynomial();
        testSolver();
        testParallelAxes();
        testLineAtFullExtension();
        testBoundedWristLine();
        testIndependentWristProjections();
        testDependentWristProjections();
        testHalfTurnAndFreeWrist();
        testStraightArmFold();
        testContinuousWristLine();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
