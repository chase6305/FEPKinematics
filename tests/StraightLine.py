"""Compare IK continuity on constant-orientation Cartesian lines on both arms."""
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

from RedundancyStudy import continuation, dot, swivel_measure
from ToolRoundTrip import EXAMPLES, check_pose, run, urdf_fk, vector


def follow(solver, model, root, tip, start, targets, filename, options, scalar=None):
    previous = start
    last_step = None
    peak = curvature = travel = 0
    for target in targets:
        filename.write_text(json.dumps(target))
        if scalar:
            q = continuation([solver, model, filename], previous, *scalar)
            if q is None:
                return None
        else:
            result = subprocess.run([solver, model, filename, *options, "--seed", *map(str, previous)],
                                    capture_output=True, text=True, timeout=5)
            if result.returncode == 3:
                return None
            assert result.returncode == 0, result.stderr
            q = json.loads(result.stdout)[0]
        check_pose(urdf_fk(root, tip, q), target)
        step = [a-b for a, b in zip(q, previous)]
        peak = max(peak, *map(abs, step))
        if last_step is not None:
            curvature = max(curvature, *(abs(a-b) for a, b in zip(step, last_step)))
        travel += math.dist(q, previous)
        previous, last_step = q, step
    return tuple(map(math.degrees, (peak, curvature, travel)))


def follow_path(solver, model, root, tip, start, targets, filename, variable_feed=False):
    filename.write_text(json.dumps(targets[-1] if variable_feed else targets))
    mode = ["--line", str(len(targets))] if variable_feed else ["--path"]
    result = subprocess.run([solver, model, filename, *mode, "--seed", *map(str, start)],
                            capture_output=True, text=True, timeout=20)
    if result.returncode == 3:
        assert json.loads(result.stdout) == []
        return None
    assert result.returncode == 0, result.stderr
    q_path = json.loads(result.stdout)
    assert len(q_path) == len(targets)
    if variable_feed:
        progress = [row["progress"] for row in q_path]
        assert all(x < y for x, y in zip([0]+progress, progress)) and progress[-1] == 1
        q_path = [row["joints"] for row in q_path]
        begin = urdf_fk(root, tip, start)
        end = targets[-1]
        targets = [[[x + t*(y-x) for x,y in zip(a,b)] for a,b in zip(begin,end)] for t in progress]
    rows = json.loads(model.read_text())["joints"]
    previous = start
    steps = []
    for target, q in zip(targets, q_path):
        check_pose(urdf_fk(root, tip, q), target)
        assert all(row["lower"] <= a <= row["upper"] for row, a in zip(rows, q))
        steps.append([a-b for a,b in zip(q, previous)])
        previous = q
    peak = max(abs(v) for step in steps for v in step)
    bend = max(abs(x-y) for step, prev in zip(steps[1:], steps) for x, y in zip(step, prev))
    travel = sum(math.hypot(*step) for step in steps)
    return tuple(map(math.degrees, (peak, bend, travel)))


def dexforce_reach_gap(root, tip, target):
    """Lower bound on the shoulder-to-wrist distance minus the arm length bound."""
    joints = [j for j in root.findall("joint") if j.get("type") == "revolute"]
    frames = [urdf_fk(root, j.find("child").get("link"), [0]*7) for j in joints]
    shoulder, elbow, wrist, axis_point = [[row[3] for row in frames[i][:3]] for i in (1, 3, 5, 6)]
    local = vector(joints[6].find("axis"), "xyz")
    axis = [dot(row[:3], local) for row in frames[6][:3]]
    axial = dot([w-o for w,o in zip(wrist, axis_point)], axis)
    center = [o+axial*z for o,z in zip(axis_point, axis)]
    radius = math.dist(wrist, center)

    # Express the fixed shoulder in the target tip frame, then in the home
    # base frame. Varying q7 moves the wrist on a circle in this frame.
    home = urdf_fk(root, tip, [0]*7)
    delta = [s-row[3] for s,row in zip(shoulder, target[:3])]
    local_shoulder = [dot(delta, col) for col in zip(*[row[:3] for row in target[:3]])]
    offset = [dot(row[:3], local_shoulder)+row[3]-c for row,c in zip(home[:3], center)]
    height = dot(offset, axis)
    radial = math.hypot(*(v-height*z for v,z in zip(offset, axis)))
    minimum = math.hypot(height, radial-radius)
    return minimum - (math.dist(shoulder, elbow)+math.dist(elbow, wrist))


def compare(extractor, solver, source, output, path_only=False):
    paths = []
    for side, mirror in (("left", 1), ("right", -1)):
        arm = source / (side+"_arm.urdf")
        root = ET.parse(arm).getroot()
        model = output / (side+".json")
        model.write_text(run([extractor, arm, "--tip", side+"_ee"]))
        swivel = swivel_measure(root)
        row7 = json.loads(model.read_text())["joints"][6]
        for elbow in (-1.10, -0.15):
            start = [0.30, -0.45*mirror, 0.72, elbow*mirror, -0.35, 0.55*mirror, 0.4*mirror]
            pose = urdf_fk(root, side+"_ee", start)
            for axis in range(3):
                for direction in (-1, 1):
                    targets = []
                    for frame in range(1, 31):
                        target = [row.copy() for row in pose]
                        delta = frame * 0.002 * direction
                        target[axis][3] += delta * (mirror if axis == 1 else 1)
                        targets.append(target)
                    score = {"whole-path": follow_path(solver, model, root, side+"_ee", start,
                                                            targets, output/"path.json")}
                    score["variable-feed"] = follow_path(solver, model, root, side+"_ee", start, targets,
                                                         output/"end.json", variable_feed=True)
                    for name, options in (("fixed-q7", ["--q7", str(start[6])]),
                                          ("fixed-q4", ["--q4", str(start[3])]),
                                          ("pose", ["--method", "pose"]),
                                          ("seeded-DLS", ["--method", "seeded"])):
                        if not path_only or name == "seeded-DLS":
                            score[name] = follow(solver, model, root, side+"_ee", start, targets,
                                                 output/"target.json", options)
                    if path_only:
                        paths.append((side, score))
                        if not any(score.values()):
                            gap = dexforce_reach_gap(root, side+"_ee", targets[-1])
                            print(f"{side} elbow {elbow} axis {axis} dir {direction}: "
                                  f"endpoint reach gap {gap*1000:.2f} mm")
                        continue
                    for name, measure in (("fixed-q6", lambda q: q[5]), ("swivel", swivel)):
                        scalar = (measure, measure(start), row7["lower"], row7["upper"])
                        score[name] = follow(solver, model, root, side+"_ee", start, targets,
                                             output/"target.json", [], scalar)
                    paths.append((side, score))

    groups = [["seeded-DLS", "whole-path", "variable-feed"]]
    if not path_only:
        groups += [list(paths[0][1]), ["fixed-q7", "pose", "seeded-DLS"], ["fixed-q7", "fixed-q6", "swivel"]]
    for names in groups:
        common = [scores for _, scores in paths if all(scores[name] for name in names)]
        print(f"{len(paths)} lines, {len(common)} completed by all methods below. Angles in degrees.")
        print("method       left  right   median/worst peak step   median/worst peak second difference")
        for name in names:
            counts = [sum(scores[name] is not None for hand, scores in paths if hand == side)
                      for side in ("left", "right")]
            steps = [s[name][0] for s in common]
            diffs = [s[name][1] for s in common]
            print(f"{name:<12} {counts[0]:2}/12 {counts[1]:2}/12", end="")
            if common:
                print(f"   {statistics.median(steps):8.3f}/{max(steps):7.3f}"
                      f"    {statistics.median(diffs):8.3f}/{max(diffs):7.3f}", end="")
            print()
    print("Worst single step over every line completed by the method (different subsets):")
    for name in paths[0][1]:
        peaks = [scores[name][0] for _, scores in paths if scores[name] is not None]
        print(name, round(max(peaks), 3) if peaks else "no completed line")


if __name__ == "__main__":
    args = [arg for arg in sys.argv[3:] if arg != "--path-only"]
    source = Path(args[0]) if args else EXAMPLES / "dexforce_w1_v3"
    with tempfile.TemporaryDirectory() as directory:
        compare(sys.argv[1], sys.argv[2], source, Path(directory), "--path-only" in sys.argv)
