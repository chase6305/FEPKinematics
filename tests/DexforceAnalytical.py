"""Fixed-joint geometric IK against both Dexforce W1 V3 URDFs.

Optionally pass an external model directory as the third argument to exercise
the complete asset URDFs instead of the bundled kinematic extracts.
"""
import json
import math
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

from ToolRoundTrip import EXAMPLES, check_pose, run, urdf_fk


def verify_pose_recovery(side, root, model, target_file, rows):
    # Reachable targets whose feasible q7 range falls between grid points.
    # In each pair only the independent seed is passed to the solver.
    if side == "left":
        cases = [
            ([-2.96704241, 1.56217180, 2.94013410, -.12132046, 2.96471074, 1.65792726, -.30616773],
             [-2.88387695, -.58806184, -2.01162301, -.25243244, .88694793, -.73867409, .39516333]),
            # Near a straight elbow with all seven joints close to a stop.
            ([2.96703747, -2.08171438, -2.96675479, -.00016839, 2.96638734, -1.65756862, 1.73408525],
             [-1.222775, -1.985367, -.428023, -2.574549, -.904336, -1.480753, .753557]),
        ]
    else:
        cases = [
            ([-2.93738558, 2.09264285, -2.96682655, 2.57856314, 1.66789960, -1.24341304, 1.73961405],
             [-.65944894, .86546173, 2.22440719, 1.96794989, -.49207244, -1.30038735, .03411637]),
            # Nearly collinear shoulder axes with the elbow close to its upper limit.
            ([-1.7862480955, 8.26508528e-10, -1.4342666375, 2.5830747032, -.1970407445, .4049528494, 1.3037992021],
             [-2.344729, 1.667026, -1.165374, 1.195773, -.114130, .270061, -.172467]),
            # All three shoulder axes at their upper stops.
            ([rows[0]["upper"], rows[1]["upper"], rows[2]["upper"], .14556627, .93987018, -1.21177648, -1.72412207],
             [-1.909938, 1.199088, -2.330950, .017847, 2.430858, -1.582245, 1.663130]),
        ]
    for reference, seed in cases:
        target = urdf_fk(root, side+"_ee", reference)
        target_file.write_text(json.dumps(target))
        (q,) = json.loads(run([sys.argv[2], model, target_file, "--seed", *map(str,seed)]))
        assert all(row["lower"] <= angle <= row["upper"] for row, angle in zip(rows,q))
        check_pose(urdf_fk(root,side+"_ee",q),target)


def verify_fixed_wrist_near_extension(side, root, model, target_file, rows):
    # The transverse wrist vector almost vanishes at q4=0. Keep the given
    # wrist angle while reconstructing the other joints from an independent seed.
    if side == "left":
        cases = [(4, [-2.48286211706, 1.57079632638, .37987405913, -3.69e-9, -2.68131888196, 1.65766894847, 1.56316906098],
                  [.473102, 1.366402, -1.414195, -2.156313, -.801887, -.911347, 1.693896])]
    else:
        cases = [(4, [2.37307284, 0, -2.17606942, 2e-8, -1.52379435, 1.3945219, -1.70298088],
                  [1.778626, 1.818728, -1.994063, .681301, 1.664226, 1.294619, 1.328112]),
                 (5, [-2.7606981240529054, 2.0943951022335745, 2.152372154716982, 4.30085545e-9,
                      .8702424951778442, -1.658062789393315, 1.3960242067941129],
                  [-2.19208, 1.044722, -2.791352, 1.386481, -2.750718, 1.598224, -1.218758])]
    for joint, reference, seed in cases:
        target = urdf_fk(root, side+"_ee", reference)
        target_file.write_text(json.dumps(target))
        states = json.loads(run([sys.argv[2], model, target_file, f"--q{joint+1}", str(reference[joint]),
                                 "--seed", *map(str, seed)]))
        assert states
        for q in states:
            assert q[joint] == reference[joint]
            assert all(row["lower"] <= angle <= row["upper"] for row, angle in zip(rows, q))
            check_pose(urdf_fk(root, side+"_ee", q), target)


def verify_coincident_axes(side, root, model, target_file):
    # At q2=q4=0, axes 1, 3 and 5 lie on the same line. The FK fixes
    # their sum modulo 2*pi. This seed's closest wrap is the positive one.
    reference = [1.2, 0, .7, 0, -1.6, .4, .3]
    seed = [2.8, .2, 2.6, 0, 2.5, -.7, -1]
    group = (0, 2, 4)
    shift = (2*math.pi+sum(reference[j]-seed[j] for j in group))/3
    expected = [seed[j]+shift for j in group]
    target = urdf_fk(root,side+"_ee",reference)
    target_file.write_text(json.dumps(target))
    for flag, joint in (("--q4",3),("--q7",6)):
        branches = json.loads(run([sys.argv[2],model,target_file,flag,str(reference[joint]),"--seed",*map(str,seed)]))
        assert any(max(abs(q[j]-x) for j,x in zip(group,expected)) < 1e-6 for q in branches)
        for q in branches:
            check_pose(urdf_fk(root,side+"_ee",q),target)


def verify(side, source, output):
    path = source / (side + "_arm.urdf")
    tip = side + "_ee"
    model = json.loads(run([sys.argv[1], path, "--base", side + "_arm_base", "--tip", tip]))
    assert model["analytical_fixed_q7"] and model["tip_link"] == tip
    dimensions = model["fep_dimensions"]
    for key, value in dict(d1=.201, d3=.26, d5=.227, a4=.015, a5=.015, a6=0, a7=.075, d7e=0).items():
        assert abs(dimensions[key]-value) < 1e-8, (side, key, dimensions)
    model_file = output / (side + ".json")
    target_file = output / "target.json"
    model_file.write_text(json.dumps(model))
    root = ET.parse(path).getroot()
    rows = model["joints"]
    elbow = -1 if side == "left" else 1
    rng = random.Random(921)
    samples = [[0]*7, [0.3, -0.45, 0.72, elbow*1.1, -0.35, 0.55, 0.4],
               [0.4, 0, -0.7, elbow*0.8, 0.4, -0.2, 0.15]]
    for _ in range(32):
        samples.append([rng.uniform(row["lower"], row["upper"]) for row in rows])
    samples += [[row[bound] for row in rows] for bound in ("lower", "upper")]
    candidates = dict.fromkeys(("q4","q5","q6","q7"),0)
    comparison = {key: [] for key in ("fixed seed q7", "fixed seed q4", "pose", "seeded DLS")}
    max_pos = max_angle = 0
    for index, reference in enumerate(samples):
        target = urdf_fk(root, tip, reference)
        target_file.write_text(json.dumps(target))
        seed = [rng.uniform(row["lower"], row["upper"]) for row in rows]
        cmd = [sys.argv[2], model_file, target_file, "--seed", *map(str, seed)]
        for name, joint in (("q7", 6), ("q4", 3), ("q5", 4), ("q6", 5)):
            results = json.loads(run([*cmd, "--"+name, str(reference[joint])]))
            assert results
            if name in ("q4","q7"):
                assert len(results) <= 8
            previous = -1
            for q in results:
                assert len(q) == 7 and q[joint] == reference[joint]
                assert all(row["lower"] <= a <= row["upper"] for a, row in zip(q, rows))
                actual = urdf_fk(root, tip, q)
                check_pose(actual, target)
                pos = math.dist([r[3] for r in actual[:3]], [r[3] for r in target[:3]])
                frobenius = math.sqrt(sum((actual[i][j]-target[i][j])**2 for i in range(3) for j in range(3)))
                angle = 2*math.asin(min(1, frobenius/math.sqrt(8)))
                max_pos, max_angle = max(max_pos, pos), max(max_angle, angle)
                cost = sum((a-b)**2 for a, b in zip(q, seed))
                assert cost + 1e-10 >= previous
                previous = cost
            candidates[name] += len(results)
            if 3 <= index < len(samples)-2:
                assert min(math.dist(reference, q) for q in results) < 1e-7, (side, name, index, reference, results)
        if index == 1:
            check_pose(target, json.loads((EXAMPLES / "dexforce_w1_v3" / (side+"_target.json")).read_text()))

        # Same random reachable pose and independent seed for every method.
        # Do not reveal the generating redundancy coordinate to any method here.
        if 3 <= index < len(samples)-2:
            travel = {}
            for label, options in (("fixed seed q7", ["--q7", str(seed[6])]),
                                   ("fixed seed q4", ["--q4", str(seed[3])]),
                                   ("pose", ["--method", "pose"]),
                                   ("seeded DLS", ["--method", "seeded"])):
                result = subprocess.run([*cmd, *options], capture_output=True, text=True, timeout=10)
                assert result.returncode in (0, 3), result.stderr
                q_list = json.loads(result.stdout)
                assert bool(q_list) == (result.returncode == 0)
                if q_list:
                    q = q_list[0]
                    check_pose(urdf_fk(root, tip, q), target)
                    travel[label] = math.dist(q, seed)
                    comparison[label].append(travel[label])
            for fixed in ("fixed seed q7", "fixed seed q4"):
                if fixed in travel:
                    assert travel["pose"] <= travel[fixed]+1e-8
    cmd = [sys.argv[2], model_file, target_file, "--q7", "9"]
    assert json.loads(run(cmd, 3)) == []
    verify_pose_recovery(side, root, model_file, target_file, rows)
    verify_coincident_axes(side, root, model_file, target_file)
    verify_fixed_wrist_near_extension(side, root, model_file, target_file, rows)
    for label, distances in comparison.items():
        median = statistics.median(distances) if distances else float("nan")
        print(f"{side} {label}: {len(distances)}/32 solved, median L2 travel {median:.3f} rad")
    print(f"{side}: {len(samples)} poses, {candidates} branches, "
          f"max position {max_pos:.3g} m, max angle {max_angle:.3g} rad")


if __name__ == "__main__":
    source = Path(sys.argv[3]) if len(sys.argv) > 3 else EXAMPLES / "dexforce_w1_v3"
    with tempfile.TemporaryDirectory() as directory:
        for side in ("left", "right"):
            verify(side, source, Path(directory))
