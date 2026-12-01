#include <fep_kinematics/ModelIO.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>

namespace {
using namespace fep;
using Clock = std::chrono::steady_clock;
constexpr double pi = 3.14159265358979323846;

struct Scenario {
    int side;
    std::string name;
    Joints start;
    Pose target;
    std::vector<Pose> waypoints;
};

struct Timing {
    int cases = 0, solved = 0;
    std::vector<double> success, failure;
};

Joints randomJoints(const FEPKinematics& arm, std::mt19937& rng) {
    Joints result;
    std::uniform_real_distribution<double> draw(.05, .95);
    for (int i = 0; i < 7; ++i) {
        const auto& joint = arm.parameters().joints[i];
        if (std::isfinite(joint.lower)) result[i] = joint.lower + draw(rng)*(joint.upper-joint.lower);
        else result[i] = -pi + draw(rng)*2*pi;
    }
    return result;
}

Eigen::Vector3d direction(std::mt19937& rng) {
    std::uniform_real_distribution<double> unit(0, 1);
    const double z = 2*unit(rng)-1, a = 2*pi*unit(rng), radius = std::sqrt(1-z*z);
    return {radius*std::cos(a), radius*std::sin(a), z};
}

Scenario line(const FEPKinematics& arm, int side, const std::string& name, const Joints& start,
              const Eigen::Vector3d& delta, const Eigen::Vector3d& axis, double angle, int intervals) {
    const Pose begin = arm.forward(start);
    Scenario s{side, name, start, begin, {}};
    for (int i = 1; i <= intervals; ++i) {
        const double t = static_cast<double>(i)/intervals;
        Pose pose = begin;
        pose.translation() += t*delta;
        pose.rotate(Eigen::AngleAxisd(t*angle, axis));
        s.waypoints.push_back(pose);
    }
    s.target = s.waypoints.back();
    return s;
}

std::vector<Scenario> scenarios(const std::array<FEPKinematics,2>& arms, std::mt19937& rng,
                                int randomPerArm, int intervals) {
    std::vector<Scenario> result;
    std::uniform_real_distribution<double> unit(0,1);
    for (int side : {0, 1}) {
        const auto& arm = arms[side];
        const double mirror = side ? -1 : 1;
        for (double elbow : {-1.1,-.15}) for (int axis : {0,1,2}) for (int sign : {-1,1}) {
            Joints start;
            start << .3, -.45*mirror, .72, elbow*mirror, -.35, .55*mirror, .4*mirror;
            Eigen::Vector3d move = Eigen::Vector3d::Zero();
            move[axis] = .06*sign*(axis == 1 ? mirror : 1);
            const auto fixed = line(arm,side,"line_fixed",start,move,Eigen::Vector3d::UnitZ(),0,intervals);
            result.push_back(fixed);
            result.push_back(line(arm,side,"line_turn30",start,move,Eigen::Vector3d::UnitZ(),pi/6,intervals));
            std::vector<Scenario> tracking;
            Joints seed = start;
            for (const auto& pose : fixed.waypoints) {
                const auto next = arm.solve(pose,seed,SolveMethod::Seeded);
                if (next.empty()) break;
                tracking.push_back({side,"point_tracking",seed,pose,{}});
                seed = next.front();
            }
            if (tracking.size() == fixed.waypoints.size())
                result.insert(result.end(),tracking.begin(),tracking.end());
        }
        for (int i = 0; i < randomPerArm; ++i) {
            const Joints reference = randomJoints(arm,rng);
            const Joints start = randomJoints(arm,rng);
            Pose target = arm.forward(reference);
            result.push_back({side,"point_independent",start,target,{}});
            // Reachable XYZ and a seed orientation whose combination may be infeasible.
            target.linear() = arm.forward(start).linear();
            result.push_back({side,"point_mixed",start,target,{}});
            Joints lineStart = reference;
            if (i%2) {
                const int j = (i/2)%7;
                const auto& joint = arm.parameters().joints[j];
                lineStart[j] = (i/2)%2 ? joint.upper-pi/360 : joint.lower+pi/360;
            }
            const double length = .01+.09*unit(rng);
            const Eigen::Vector3d offset = length*direction(rng);
            const Eigen::Vector3d axis = direction(rng);
            const double angle = pi*(unit(rng)-.5);
            result.push_back(line(arm,side,"line_random",lineStart,offset,axis,angle,intervals));
        }
    }
    return result;
}

struct Job {
    std::size_t scenario;
    int method;
};

template<class Call>
void measure(Timing& timing, int repeat, const Call& call) {
    const auto begin = Clock::now();
    const auto result = call();
    const auto end = Clock::now();
    if (repeat < 0) return;
    const bool solved = static_cast<bool>(result);
    if (repeat == 0) {
        ++timing.cases;
        timing.solved += solved;
    }
    auto& durations = solved ? timing.success : timing.failure;
    durations.push_back(std::chrono::duration<double,std::micro>(end-begin).count());
}

void quantiles(std::vector<double>& times) {
    if (times.empty()) { std::cout << ",,"; return; }
    std::sort(times.begin(),times.end());
    const auto n = times.size();
    const double median = .5*(times[n/2]+times[(n-1)/2]);
    std::cout << ',' << median << ',' << times[static_cast<std::size_t>(std::ceil(.95*n))-1];
}

void verifyState(const FEPKinematics& arm, const Pose& target, const Joints& q, bool positionOnly) {
    const auto& rows = arm.parameters().joints;
    for (int j = 0; j < 7; ++j)
        if (!(rows[j].lower <= q[j] && q[j] <= rows[j].upper))
            throw std::runtime_error("joint limit violation");
    const Pose got = arm.forward(q);
    if ((target.translation()-got.translation()).norm() > 1e-5 ||
        (!positionOnly && Eigen::AngleAxisd(target.linear().transpose()*got.linear()).angle() > 1e-5))
        throw std::runtime_error("FK residual above tolerance");
}

int limitStudy(const std::array<FEPKinematics,2>& arms, std::mt19937& rng, int count) {
    const std::array<std::string,7> names{"interior","one_near","three_near","five_near",
                                          "seven_near","three_exact","shoulder_singular"};
    const std::array<int,7> nearStops{0,1,3,5,7,3,1};
    std::array<std::array<int,6>,7> solved{};
    std::uniform_real_distribution<double> unit(0,1);
    for (const auto& arm : arms) {
        for (std::size_t group = 0; group < names.size(); ++group) for (int i = 0; i < count; ++i) {
            Joints reference, seed;
            const auto& rows = arm.parameters().joints;
            for (int j = 0; j < 7; ++j) {
                reference[j] = rows[j].lower+unit(rng)*(rows[j].upper-rows[j].lower);
                seed[j] = rows[j].lower+unit(rng)*(rows[j].upper-rows[j].lower);
            }
            std::array<int,7> order{0,1,2,3,4,5,6};
            std::shuffle(order.begin(),order.end(),rng);
            for (int k = 0; k < nearStops[group]; ++k) {
                const int j = order[k];
                const double gap = group == 5 ? 0 : std::pow(10.,-5+4*unit(rng));
                reference[j] = unit(rng) > .5 ? rows[j].lower+gap : rows[j].upper-gap;
            }
            if (group == 6) reference[1] = i%3 ? std::pow(10.,-10+7*unit(rng)) : 0;
            const Pose target = arm.forward(reference);
            if (auto q = arm.solvePose(target,seed)) { verifyState(arm,target,*q,false); ++solved[group][0]; }
            if (auto q = arm.solvePosition(target.translation(),seed)) { verifyState(arm,target,*q,true); ++solved[group][1]; }
            const auto wrists = arm.solveAnalytical(target,reference[6],seed);
            const auto elbows = arm.solveFixedQ4(target,reference[3],seed);
            for (const auto& q : wrists) verifyState(arm,target,q,false);
            for (const auto& q : elbows) verifyState(arm,target,q,false);
            solved[group][2] += !wrists.empty();
            solved[group][3] += !elbows.empty();
            for (int joint : {4,5}) {
                const auto states = joint == 4 ? arm.solveFixedQ5(target,reference[joint],seed)
                                               : arm.solveFixedQ6(target,reference[joint],seed);
                for (const auto& state : states) {
                    if (state[joint] != reference[joint]) throw std::runtime_error("fixed angle changed");
                    verifyState(arm,target,state,false);
                }
                solved[group][joint] += !states.empty();
            }
        }
    }
    std::cout << "scenario,cases,pose,position,known_q7,known_q4,known_q5,known_q6\n";
    for (std::size_t i = 0; i < names.size(); ++i) {
        std::cout << names[i] << ',' << 2*count;
        for (auto n : solved[i]) std::cout << ',' << n;
        std::cout << '\n';
    }
    return 0;
}

// Alternate interior, near-stop, straight-arm and half-angle chart boundary cases.
int wristStudy(int argc, char** argv) {
    if (argc < 5) throw std::invalid_argument("usage: fep_benchmark --wrists SEED CASES MODEL.json [MODEL.json ...]");
    std::mt19937 rng(std::stoul(argv[2]));
    const int count = std::stoi(argv[3]);
    if (count < 1) throw std::invalid_argument("expected a positive wrist case count");
    std::uniform_real_distribution<double> unit(0,1);
    std::cout << "model,joint,cases,solved,branches,p50_us,p95_us\n";
    for (int model = 4; model < argc; ++model) {
        const FEPKinematics arm(loadModel(argv[model]));
        const auto& rows = arm.parameters().joints;
        for (const auto& row : rows)
            if (!std::isfinite(row.lower) || !std::isfinite(row.upper))
                throw std::invalid_argument("wrist sampling requires finite joint limits");
        std::array<std::vector<double>,2> durations;
        std::array<int,2> solved{};
        std::array<std::size_t,2> branches{};
        for (int i = 0; i < count; ++i) {
            Joints reference, seed;
            for (int j = 0; j < 7; ++j) {
                const auto& row = rows[j];
                const double f = unit(rng);
                double q = row.lower+f*(row.upper-row.lower);
                seed[j] = row.lower+unit(rng)*(row.upper-row.lower);
                if (i%4 == 1 && j%2 == 1) {
                    const double gap = std::pow(10.,-12+10*unit(rng));
                    q = f > .5 ? row.upper-gap : row.lower+gap;
                }
                if (i%4 == 2 && (j == 1 || j == 3))
                    q = (2*f-1)*std::pow(10.,-12+9*unit(rng));
                if (i%4 == 3 && (j == 3 || j == 6)) q = f > .5 ? pi/2 : -pi/2;
                reference[j] = std::clamp(q,row.lower,row.upper);
            }
            const Pose goal = arm.forward(reference);
            for (int j : {4,5}) {
                const auto begin = Clock::now();
                const auto solutions = j == 4 ? arm.solveFixedQ5(goal,reference[j],seed)
                                              : arm.solveFixedQ6(goal,reference[j],seed);
                const auto elapsed = Clock::now()-begin;
                durations[j-4].push_back(std::chrono::duration<double,std::micro>(elapsed).count());
                solved[j-4] += !solutions.empty();
                branches[j-4] += solutions.size();
                for (const auto& q : solutions) {
                    if (q[j] != reference[j]) throw std::runtime_error("fixed angle changed");
                    verifyState(arm,goal,q,false);
                }
            }
        }
        for (int j : {4,5}) {
            std::cout << argv[model] << ",q" << j+1 << ',' << count << ',' << solved[j-4] << ',' << branches[j-4];
            quantiles(durations[j-4]);
            std::cout << '\n';
        }
    }
    return 0;
}

void measurePath(const FEPKinematics& arm, const std::vector<Pose>& path, const Joints& start,
                 double cap, Timing& timing) {
    const auto begin = Clock::now();
    const auto result = arm.solvePath(path,start,cap);
    const double us = std::chrono::duration<double,std::micro>(Clock::now()-begin).count();
    ++timing.cases;
    (result ? timing.success : timing.failure).push_back(us);
    if (!result) return;
    ++timing.solved;
    if (result->size() != path.size()) throw std::runtime_error("wrong waypoint count");
    Joints last = start;
    for (std::size_t i = 0; i < path.size(); ++i) {
        const Joints& q = (*result)[i];
        verifyState(arm,path[i],q,false);
        if ((q-last).lpNorm<Eigen::Infinity>() > cap) throw std::runtime_error("waypoint step above bound");
        last = q;
    }
}

template<std::size_t N>
void printPathStudy(const std::array<std::string,N>& names, std::array<Timing,N>& groups) {
    std::cout << std::fixed << std::setprecision(3)
              << "scenario,cases,solved,success_p50_us,success_p95_us,failure_p50_us,failure_p95_us\n";
    for (std::size_t i = 0; i < groups.size(); ++i) {
        auto& timing = groups[i];
        std::cout << names[i] << ',' << timing.cases << ',' << timing.solved;
        quantiles(timing.success);
        quantiles(timing.failure);
        std::cout << '\n';
    }
}

int boundedPathStudy(int argc, char** argv) {
    if (argc != 5) throw std::invalid_argument("usage: fep_benchmark --path-steps SEED LEFT.json RIGHT.json");
    std::mt19937 rng(std::stoul(argv[2]));
    const std::array<FEPKinematics,2> arms{FEPKinematics(loadModel(argv[3])),FEPKinematics(loadModel(argv[4]))};
    std::uniform_real_distribution<double> unit(-1,1);
    const std::array<double,3> caps{pi/360,.025,.05};
    const std::array<std::string,5> names{"smooth","pose_jump","rotation_jump","translation_jump","local_joint_jump"};
    std::array<Timing,5> groups;
    for (int round = 0; round < 12; ++round) {
        const double cap = caps[round%caps.size()];
        for (int group = 0; group < 4; ++group) for (int count : {4,12,30,60}) for (const auto& arm : arms) {
            const Joints start = randomJoints(arm,rng), far = randomJoints(arm,rng);
            Joints velocity;
            for (int j = 0; j < 7; ++j) velocity[j] = .6*cap*unit(rng);
            std::vector<Pose> path;
            path.reserve(count);
            for (int i = 1; i <= count; ++i) {
                Joints state = start+i*velocity;
                for (int j = 0; j < 7; ++j) {
                    const auto& row = arm.parameters().joints[j];
                    state[j] = std::clamp(state[j],row.lower,row.upper);
                }
                path.push_back(arm.forward(state));
            }
            Pose& middle = path[count/2];
            if (group == 1) middle = arm.forward(far);
            if (group == 2) middle.rotate(Eigen::AngleAxisd(1.35*7*cap,direction(rng)));
            if (group == 3) middle.translation() += std::max(.12,12*cap)*direction(rng);
            measurePath(arm,path,start,cap,groups[group]);
        }
    }
    // A smaller out-and-back jump often survives the inexpensive workspace checks.
    constexpr double localCap = .025;
    for (int k = 0; k < 128; ++k) {
        const auto& arm = arms[k%2];
        const auto& rows = arm.parameters().joints;
        const Joints start = randomJoints(arm,rng);
        Joints q = start, velocity, jump;
        for (int j = 0; j < 7; ++j) {
            velocity[j] = .6*localCap*unit(rng);
            const double magnitude = localCap*(1.25+2*std::abs(unit(rng)));
            jump[j] = magnitude*unit(rng);
        }
        std::vector<Pose> targets;
        for (int i = 0; i < 23; ++i) {
            for (int j = 0; j < 7; ++j) q[j] = std::clamp(q[j]+velocity[j],rows[j].lower,rows[j].upper);
            Joints sample = q;
            if (i == 11) {
                for (int j = 0; j < 7; ++j) sample[j] = std::clamp(q[j]+jump[j],rows[j].lower,rows[j].upper);
            }
            targets.push_back(arm.forward(sample));
        }
        measurePath(arm,targets,start,localCap,groups.back());
    }
    printPathStudy(names,groups);
    return 0;
}

// All four families have a known feasible solution. Pass only the initial
// configuration and FK targets to the solver, including near stops and singularities.
int curvedPathStudy(int argc, char** argv) {
    if (argc != 5) throw std::invalid_argument("usage: fep_benchmark --path-curves SEED MODEL1.json MODEL2.json");
    std::mt19937 rng(std::stoul(argv[2]));
    const std::array<FEPKinematics,2> arms{FEPKinematics(loadModel(argv[3])),FEPKinematics(loadModel(argv[4]))};
    const std::array<std::string,4> names{"drift","curve","corner","wandering"};
    const std::array<double,4> caps{pi/360,.025,.05,.09};
    const std::array<int,4> lengths{8,30,60,95};
    std::uniform_real_distribution<double> unit(-1,1);
    std::array<Timing,4> groups;
    for (int k = 0; k < 512; ++k) {
        const auto& arm = arms[k%2];
        const auto& joints = arm.parameters().joints;
        const int family = (k/2)%4, length = lengths[(k/32)%4];
        const double cap = caps[(k/8)%4];
        Joints q = randomJoints(arm,rng);
        if (k%5 == 0) {
            const int j = (k/5)%7;
            if (std::isfinite(joints[j].lower)) q[j] = k%3 ? joints[j].upper : joints[j].lower;
        }
        if (k%7 == 0) {
            const int j = 1+2*((k/7)%3);
            q[j] = std::clamp(.001*unit(rng),joints[j].lower,joints[j].upper);
        }
        Joints v, w, z;
        for (int j = 0; j < 7; ++j) {
            v[j] = unit(rng);
            w[j] = unit(rng);
            z[j] = unit(rng);
        }
        const Joints start = q;
        std::vector<Pose> targets;
        targets.reserve(length);
        for (int i = 1; i <= length; ++i) {
            Joints velocity = v;
            if (family == 1) {
                const double u = .5+.5*std::sin((double(i)/length)*2*pi);
                velocity = u*v+(1-u)*w;
            } else if (family == 2) {
                velocity = i <= length/3 ? v : i <= 2*length/3 ? w : z;
            } else if (family == 3) {
                for (int j = 0; j < 7; ++j) v[j] = std::clamp(v[j]+.17*unit(rng),-1.,1.);
                velocity = v;
            }
            const Joints last = q;
            for (int j = 0; j < 7; ++j)
                q[j] = std::clamp(q[j]+.94*cap*velocity[j],joints[j].lower,joints[j].upper);
            if ((q-last).lpNorm<Eigen::Infinity>() > cap) throw std::runtime_error("invalid reference step");
            targets.push_back(arm.forward(q));
        }
        measurePath(arm,targets,start,cap,groups[family]);
    }
    printPathStudy(names,groups);
    return 0;
}

// Known-feasible paths that repeatedly saturate the step limit or change
// direction. Only the Cartesian targets and starting posture go to solvePath.
int changingPathStudy(int argc, char** argv) {
    if (argc != 5 && argc != 6)
        throw std::invalid_argument("usage: fep_benchmark --path-changes SEED MODEL1.json MODEL2.json [STEP_RATIO]");
    std::size_t parsed = 0;
    const double stepRatio = argc == 6 ? std::stod(argv[5],&parsed) : 1.;
    if ((argc == 6 && argv[5][parsed] != '\0') || !std::isfinite(stepRatio) || stepRatio < 0)
        throw std::invalid_argument("STEP_RATIO must be finite and nonnegative");
    std::mt19937 rng(std::stoul(argv[2]));
    const std::array<FEPKinematics,2> arms{FEPKinematics(loadModel(argv[3])),FEPKinematics(loadModel(argv[4]))};
    const std::array<std::string,4> names{"at_cap","switch","pulses","slow_tail"};
    const std::array<double,4> caps{.0125,.035,.075,.12};
    const std::array<int,5> lengths{12,30,65,128,257};
    const std::array<unsigned,4> shortest{6,3,2,2}, span{18,8,5,4};
    std::uniform_real_distribution<double> unit(-1,1);
    std::array<Timing,4> groups;
    for (int k = 0; k < 320; ++k) {
        const auto& arm = arms[k%2];
        const auto& joints = arm.parameters().joints;
        const int family = (k/2)%4, length = lengths[(k/32)%5];
        const double cap = caps[(k/8)%4];
        Joints q = randomJoints(arm,rng);
        if (k%3 == 0) {
            const int j = (k/3)%7;
            const double stop = k%2 ? joints[j].lower : joints[j].upper;
            if (std::isfinite(stop)) q[j] = stop;
        }
        if (k%4 == 1) {
            const int j = 1+2*((k/4)%3);
            q[j] = std::clamp(.0001*unit(rng),joints[j].lower,joints[j].upper);
        }
        const Joints start = q;
        std::vector<Pose> targets;
        targets.reserve(length);
        Joints velocity, phase;
        for (int i = 0, change = 0; i < length; ++i) {
            if (i == change) {
                for (int j = 0; j < 7; ++j) {
                    velocity[j] = unit(rng);
                    phase[j] = unit(rng);
                    if (family == 0 && (i+j+k)%3 != 0) velocity[j] = std::copysign(1.,velocity[j]);
                    if (family == 1 && (j+k)%2 == 0) velocity[j] = std::copysign(.98,velocity[j]);
                }
                change += shortest[family]+rng()%span[family];
            }
            for (int j = 0; j < 7; ++j) {
                double v = velocity[j];
                if (family == 2) v = std::clamp(v+.32*std::sin((i+1)*.4+phase[j]),-1.,1.);
                if (family == 3 && i >= 10) v = .09*std::sin((i-9)*(j+1)*.055);
                double next = std::clamp(q[j]+cap*v,joints[j].lower,joints[j].upper);
                if (std::abs(next-q[j]) > cap) next = std::nextafter(next,q[j]);
                if (std::abs(next-q[j]) > cap) throw std::runtime_error("invalid reference step");
                q[j] = next;
            }
            targets.push_back(arm.forward(q));
        }
        // Keep the same reference motion when probing a stricter requested bound.
        measurePath(arm,targets,start,cap*stepRatio,groups[family]);
    }
    printPathStudy(names,groups);
    return 0;
}

int stationaryPathStudy(int argc, char** argv) {
    if (argc != 3) throw std::invalid_argument("usage: fep_benchmark --path-holds MODEL.json");
    const FEPKinematics arm(loadModel(argv[2]));
    const Joints start = arm.defaultSeed();
    const Pose first = arm.forward(start);
    std::cout << std::fixed << std::setprecision(3) << "scenario,waypoints,p50_us,p95_us\n";
    for (int length : {30,120,1024}) for (bool varying : {false,true}) {
        std::vector<Pose> targets(length,first);
        if (varying) {
            for (int i = 0; i < length; ++i) targets[i].translation().x() += .85e-5*std::sin(.6+i);
        }
        std::vector<double> times;
        for (int repeat = -1; repeat < 64; ++repeat) {
            const auto begin = Clock::now();
            const auto path = arm.solvePath(targets,start,.025);
            const double us = std::chrono::duration<double,std::micro>(Clock::now()-begin).count();
            if (!path || path->size() != targets.size() ||
                std::any_of(path->begin(),path->end(),[&](const Joints& q) { return q != start; }))
                throw std::runtime_error("incorrect stationary waypoint path");
            if (repeat >= 0) times.push_back(us);
        }
        std::cout << (varying ? "within_tolerance" : "identical") << ',' << length;
        quantiles(times);
        std::cout << '\n';
    }
    return 0;
}

// Independent standard-DH matrix product for both generating and checking the
// planted trajectories, including rotated tool and base frames.
Pose referenceDH(const FEPParameters& model, const Joints& q) {
    Eigen::Matrix4d frame = model.base.matrix();
    for (int i = 0; i < 7; ++i) {
        const auto& row = model.joints[i];
        const double c = std::cos(row.theta+q[i]), s = std::sin(row.theta+q[i]);
        const double ca = std::cos(row.alpha), sa = std::sin(row.alpha);
        Eigen::Matrix4d link;
        link << c,-s*ca,s*sa,row.a*c, s,c*ca,-c*sa,row.a*s, 0,sa,ca,row.d, 0,0,0,1;
        frame *= link;
    }
    Pose result;
    result.matrix() = frame*model.tip.matrix();
    return result;
}

int genericPathStudy(int argc, char** argv) {
    if (argc != 3) throw std::invalid_argument("usage: fep_benchmark --path-dh SEED");
    std::mt19937 rng(std::stoul(argv[2]));
    std::uniform_real_distribution<double> unit(-1,1);
    const auto draw = [&]() { return unit(rng); };
    const auto offset = [&](double scale) {
        Eigen::Vector3d v;
        for (int j = 2; j >= 0; --j) v[j] = scale*draw();
        return v;
    };
    int solved = 0, total = 0;
    std::size_t points = 0;
    double maxPosition = 0, maxRotation = 0;
    for (int k = 0; k < 72; ++k) {
        FEPParameters model;
        model.base.translate(offset(.3));
        model.base.rotate(Eigen::AngleAxisd(draw(),Eigen::Vector3d::UnitY()));
        model.tip.translate(offset(.1));
        model.tip.rotate(Eigen::AngleAxisd(draw(),Eigen::Vector3d::UnitX()));
        for (int j = 0; j < 7; ++j) {
            auto& row = model.joints[j];
            row.theta = pi*draw();
            row.alpha = k%3 ? pi*draw() : (j%2 ? -.5*pi : .5*pi);
            row.a = .13*draw();
            row.d = .19*draw();
            row.lower = -2.9+.6*draw();
            row.upper = 2.7+.7*draw();
            if (j == 5 && k%2 == 0) {
                row.lower = -std::numeric_limits<double>::infinity();
                row.upper = std::numeric_limits<double>::infinity();
            }
            if (j == k%5 && k%3 == 0) row.lower = row.upper = .8*draw();
            if (j == 6 && k%7 == 0) row.lower = row.upper = 0;
        }
        const FEPKinematics arm(model);
        for (int kind = 0; kind < 8; ++kind) {
            const double h = std::array<double,4>{pi/360,.025,.05,.09}[(k+kind)%4];
            const int count = std::array<int,4>{8,30,60,95}[(k/3+kind)%4];
            Joints q, first, last;
            for (int j = 0; j < 7; ++j) {
                const auto& row = model.joints[j];
                const double t = (1+draw())*.5;
                const double x = std::isfinite(row.lower) ? (1-t)*row.lower+t*row.upper : 18*draw();
                q[j] = std::clamp(x,row.lower,row.upper); // A locked axis must start at its exact limit.
                first[j] = .92*draw();
                last[j] = .92*draw();
            }
            if (k%4 == 0 && std::isfinite(model.joints[k%7].lower)) q[k%7] = model.joints[k%7].lower;
            const Joints start = q;
            std::vector<Pose> targets;
            for (int i = 0; i < count; ++i) {
                const double t = static_cast<double>(i+1)/count;
                double blend = 0;
                switch (kind%4) {
                    case 1: blend = .5+.5*std::sin(2*pi*t); break;
                    case 2: blend = i > count/2; break;
                    case 3: blend = std::abs(std::sin(6*pi*t)); break;
                }
                const Joints velocity = (1-blend)*first+blend*last;
                for (int j = 0; j < 7; ++j)
                    q[j] = std::clamp(q[j]+h*velocity[j],model.joints[j].lower,model.joints[j].upper);
                targets.push_back(referenceDH(model,q));
            }
            ++total;
            const auto path = arm.solvePath(targets,start,h);
            if (!path) continue;
            if (path->size() != targets.size()) throw std::runtime_error("wrong DH waypoint count");
            Joints previous = start;
            for (std::size_t i = 0; i < targets.size(); ++i) {
                const Joints& state = (*path)[i];
                if (!state.allFinite() || (state-previous).lpNorm<Eigen::Infinity>() > h)
                    throw std::runtime_error("invalid DH waypoint step");
                for (int j = 0; j < 7; ++j)
                    if (state[j] < model.joints[j].lower || state[j] > model.joints[j].upper)
                        throw std::runtime_error("DH waypoint outside joint limits");
                const Pose pose = referenceDH(model,state);
                const double position = (pose.translation()-targets[i].translation()).norm();
                const double chord = (pose.linear()-targets[i].linear()).norm();
                const double angle = 2*std::asin(std::min(1.,chord/std::sqrt(8.)));
                if (!(position <= 1.000001e-5 && angle <= 1.000001e-5))
                    throw std::runtime_error("DH waypoint outside pose tolerance");
                maxPosition = std::max(maxPosition,position);
                maxRotation = std::max(maxRotation,angle);
                previous = state;
            }
            ++solved;
            points += path->size();
        }
    }
    std::cout << "cases,solved,waypoints,max_position_m,max_rotation_rad\n"
              << total << ',' << solved << ',' << points << ',' << maxPosition << ',' << maxRotation << '\n';
    return 0;
}

int benchmark(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--path-dh") return genericPathStudy(argc,argv);
    if (argc > 1 && std::string(argv[1]) == "--path-holds") return stationaryPathStudy(argc,argv);
    if (argc > 1 && std::string(argv[1]) == "--path-changes") return changingPathStudy(argc,argv);
    if (argc > 1 && std::string(argv[1]) == "--path-curves") return curvedPathStudy(argc,argv);
    if (argc > 1 && std::string(argv[1]) == "--path-steps") return boundedPathStudy(argc,argv);
    if (argc > 1 && std::string(argv[1]) == "--wrists") return wristStudy(argc,argv);
    const bool limits = argc > 1 && std::string(argv[1]) == "--limits";
    if (limits) { --argc; ++argv; }
    if (argc < 3 || argc > 7) {
        std::cerr << "Usage: fep_benchmark LEFT.json RIGHT.json [seed [random-per-arm [repeats [intervals]]]]\n";
        std::cerr << "       fep_benchmark --limits LEFT.json RIGHT.json [seed [cases-per-arm-per-family]]\n";
        std::cerr << "       fep_benchmark --wrists SEED CASES MODEL.json [MODEL.json ...]\n";
        std::cerr << "       fep_benchmark --path-dh SEED\n";
        std::cerr << "       fep_benchmark --path-holds MODEL.json\n";
        std::cerr << "       fep_benchmark --path-changes SEED MODEL1.json MODEL2.json [STEP_RATIO]\n";
        std::cerr << "       fep_benchmark --path-curves SEED MODEL1.json MODEL2.json\n";
        std::cerr << "       fep_benchmark --path-steps SEED LEFT.json RIGHT.json\n";
        return 2;
    }
    std::mt19937 rng(argc > 3 ? std::stoul(argv[3]) : 39017);
    const int count = argc > 4 ? std::stoi(argv[4]) : 128;
    const int repeats = argc > 5 ? std::stoi(argv[5]) : 10;
    const int intervals = argc > 6 ? std::stoi(argv[6]) : 30;
    if (count < 0 || repeats < 1 || intervals < 1) throw std::invalid_argument("invalid benchmark size");
    const std::array<FEPKinematics,2> arms = {FEPKinematics(loadModel(argv[1])),FEPKinematics(loadModel(argv[2]))};
    if (limits) {
        if (argc > 5) throw std::invalid_argument("unexpected arguments to --limits");
        return limitStudy(arms,rng,count);
    }
    const auto cases = scenarios(arms,rng,count,intervals);
    std::vector<Job> jobs;
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const auto& s = cases[i];
        const bool path = !s.waypoints.empty();
        // Fixed-waypoint optimization is timed on the two reference line families.
        const int methods = s.name == "point_mixed" ? 1 : (s.name == "line_random" ? 2 : 3);
        for (int j = 0; j < methods; ++j) jobs.push_back({i,(path ? 3 : 0)+j});
    }
    const std::array<std::string,6> names{"solvePose","solvePosition","seeded","solveLine","solvePositionLine","solvePath"};
    std::map<std::pair<std::string,int>,Timing> times;
    for (int rep = -1; rep < repeats; ++rep) {
        std::shuffle(jobs.begin(),jobs.end(),rng);
        for (const auto& job : jobs) {
            const auto& s = cases[job.scenario];
            const auto& arm = arms[s.side];
            auto& record = times[{s.name,job.method}];
            switch (job.method) {
                case 0: measure(record,rep,[&]{ return arm.solvePose(s.target,s.start); }); break;
                case 1: measure(record,rep,[&]{ return arm.solvePosition(s.target.translation(),s.start); }); break;
                case 2: measure(record,rep,[&]{ return !arm.solve(s.target,s.start,SolveMethod::Seeded).empty(); }); break;
                case 3: measure(record,rep,[&]{ return arm.solveLine(s.target,s.start,intervals); }); break;
                case 4: measure(record,rep,[&]{ return arm.solvePositionLine(s.target.translation(),s.start,intervals); }); break;
                case 5: measure(record,rep,[&]{ return arm.solvePath(s.waypoints,s.start); }); break;
            }
        }
    }
    std::cout << std::fixed << std::setprecision(3)
              << "scenario,method,cases,solved,success_p50_us,success_p95_us,failure_p50_us,failure_p95_us\n";
    for (auto& [key,timing] : times) {
        std::cout << key.first << ',' << names[key.second] << ',' << timing.cases << ',' << timing.solved;
        quantiles(timing.success);
        quantiles(timing.failure);
        std::cout << '\n';
    }
    return 0;
}
} // namespace

int main(int argc, char** argv) {
    try { return benchmark(argc,argv); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
