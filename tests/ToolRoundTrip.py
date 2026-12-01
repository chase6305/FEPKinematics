"""Exercise both installed-style commands using independent URDF FK as the oracle."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
REFERENCE = [0.3, -0.5, 0.25, -1.6, -0.4, 1.2, 0.6]


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def rotation(axis, angle):
    x, y, z = (v / math.hypot(*axis) for v in axis)
    c, s = math.cos(angle), math.sin(angle)
    k = 1-c
    return [[k*x*x+c, k*x*y-s*z, k*x*z+s*y, 0],
            [k*y*x+s*z, k*y*y+c, k*y*z-s*x, 0],
            [k*z*x-s*y, k*z*y+s*x, k*z*z+c, 0], [0, 0, 0, 1]]


def vector(node, key, default="0 0 0"):
    return [float(v) for v in node.get(key, default).split()]


def make_urdf_fk(root, tip):
    parents = {j.find("child").get("link"): j for j in root.findall("joint")}
    path = []
    while tip in parents:
        joint = parents[tip]
        path.append(joint)
        tip = joint.find("parent").get("link")
    chain = []
    for joint in reversed(path):
        origin = joint.find("origin")
        fixed = None
        if origin is not None:
            r, p, y = vector(origin, "rpy")
            fixed = multiply(rotation([0, 0, 1], y),
                             multiply(rotation([0, 1, 0], p), rotation([1, 0, 0], r)))
            for i, xyz in enumerate(vector(origin, "xyz")):
                fixed[i][3] = xyz
        axis = vector(joint.find("axis"), "xyz") if joint.get("type") != "fixed" else None
        chain.append((fixed, axis))

    def forward(q):
        pose = rotation([1, 0, 0], 0)
        angles = iter(q)
        for fixed, axis in chain:
            if fixed is not None:
                pose = multiply(pose, fixed)
            if axis is not None:
                pose = multiply(pose, rotation(axis, next(angles)))
        return pose

    return forward


def urdf_fk(root, tip, q):
    return make_urdf_fk(root, tip)(q)


def run(command, status=0):
    result = subprocess.run(command, capture_output=True, text=True, timeout=15)
    assert result.returncode == status, (command, result.stderr, result.stdout)
    return result.stdout


def check_pose(actual, target):
    translation = math.dist([r[3] for r in actual[:3]], [r[3] for r in target[:3]])
    trace = sum(actual[i][j]*target[i][j] for i in range(3) for j in range(3))
    angle = math.acos(max(-1, min(1, (trace-1)/2)))
    assert translation <= 1e-5 and angle <= 1.00001e-5, (translation, angle)


def round_trip(directory, root, tip, seed, reference):
    urdf = directory / "arm.urdf"
    ET.ElementTree(root).write(urdf, encoding="utf-8")
    model = json.loads(run([sys.argv[1], urdf, "--tip", tip]))
    assert model["tip_link"] == tip
    model_path, target_path = directory / "model.json", directory / "target.json"
    model_path.write_text(json.dumps(model))
    target = urdf_fk(root, tip, reference)
    target_path.write_text(json.dumps(target))
    results = json.loads(run([sys.argv[2], model_path, target_path, "--method", "all",
                              "--seed", *map(str, seed)]))
    assert 1 <= len(results) <= 8
    for q in results:
        assert len(q) == 7
        for angle, row in zip(q, model["joints"]):
            assert row["lower"] is None or row["lower"] <= angle <= row["upper"]
        check_pose(urdf_fk(root, tip, q), target)
    return model


def test_tools(directory):
    root = ET.parse(EXAMPLES / "panda.urdf").getroot()
    seed = [q+0.12 for q in REFERENCE]
    model = round_trip(directory, root, "flange", seed, REFERENCE)
    assert model == json.loads(run([sys.argv[1], directory/"arm.urdf"]))
    expected = dict(d1=0.333, d3=0.316, d5=0.384, d7e=0.107, a4=0.0825, a5=0.0825, a6=0, a7=0.088)
    assert all(abs(model["fep_dimensions"][k]-v) < 1e-12 for k, v in expected.items())
    check_pose(urdf_fk(root, "flange", REFERENCE), json.loads((EXAMPLES / "target.json").read_text()))

    # Rotate the base and tool, insert a fixed link between moving joints and
    # change a joint axis. The full model must remain usable for a general 7R.
    ET.SubElement(root, "link", name="pedestal")
    joint = ET.SubElement(root, "joint", name="mount", type="fixed")
    ET.SubElement(joint, "parent", link="pedestal")
    ET.SubElement(joint, "child", link="base")
    ET.SubElement(joint, "origin", xyz="0.15 -0.3 0.4", rpy="0.4 -0.2 0.1")
    ET.SubElement(root, "link", name="adapter")
    joint = ET.SubElement(root, "joint", name="adapter_joint", type="fixed")
    ET.SubElement(joint, "parent", link="link3")
    ET.SubElement(joint, "child", link="adapter")
    ET.SubElement(joint, "origin", xyz="-0.05 0.02 0.07", rpy="0.2 0.15 -0.1")
    root.find("joint[@name='q4']/parent").set("link", "adapter")
    root.find("joint[@name='q2']/axis").set("xyz", "0.6 -0.8 0")
    root.find("joint[@name='flange_offset']/origin").set("rpy", "0.4 -0.3 0.7")
    root.find("joint[@name='q7']").set("type", "continuous")
    reference = REFERENCE.copy()
    reference[6] += 2*math.pi
    model = round_trip(directory, root, "flange", [v+0.08 for v in reference], reference)
    assert model["fep_dimensions"] is None
    assert model["joints"][6]["lower"] is None and model["joints"][6]["upper"] is None
    assert model["base_link"] == "pedestal"

    bad_target = directory / "bad.json"
    bad_target.write_text("[1, 2]")
    ik = [sys.argv[2], directory/"model.json", bad_target, "--method", "seeded"]
    run(ik, 1)
    target = urdf_fk(root, "flange", reference)
    target[0][3] += 10
    bad_target.write_text(json.dumps(target))
    assert json.loads(run(ik, 3)) == []

    urdf = directory / "arm.urdf"
    run([sys.argv[1], urdf, "--base", "link2", "--tip", "flange"], 1)
    run([sys.argv[1], urdf, "--tip", "missing"], 1)
    ET.SubElement(root, "link", name="other_tip")
    joint = ET.SubElement(root, "joint", name="other", type="fixed")
    ET.SubElement(joint, "parent", link="link7")
    ET.SubElement(joint, "child", link="other_tip")
    ET.ElementTree(root).write(urdf)
    run([sys.argv[1], urdf], 1)
    q2 = root.find("joint[@name='q2']")
    ET.SubElement(q2, "mimic", joint="q1")
    ET.ElementTree(root).write(urdf)
    run([sys.argv[1], urdf, "--tip", "flange"], 1)


def test_line(directory):
    folder = EXAMPLES / "dexforce_w1_v3"
    model = directory / "left.json"
    model.write_text(run([sys.argv[1], folder/"left_arm.urdf", "--tip", "left_ee"]))
    root = ET.parse(folder/"left_arm.urdf").getroot()
    start = [.30, -.45, .72, -.15, -.35, .55, .4]
    initial = urdf_fk(root, "left_ee", start)
    end = json.loads((folder/"left_line_end.json").read_text())
    bound = math.radians(2)
    args = [sys.argv[2], model, folder/"left_line_end.json", "--line", "30", "--seed", *map(str, start)]
    points = json.loads(run([*args, "--max-step", str(bound)]))
    assert len(points) == 30 and points[-1]["progress"] == 1
    previous, prior_progress = start, 0
    for point in points:
        t, q = point["progress"], point["joints"]
        assert prior_progress < t <= 1
        assert max(abs(a-b) for a,b in zip(q, previous)) <= bound
        target = [[a+t*(b-a) for a,b in zip(u,v)] for u,v in zip(initial,end)]
        check_pose(urdf_fk(root, "left_ee", q), target)
        previous, prior_progress = q, t
    assert json.loads(run([*args, "--max-step", "0"], 3)) == []
    target_file = directory/"poses.json"
    command = [sys.argv[2], model, target_file, "--seed", *map(str, start)]
    target_file.write_text(json.dumps(initial))
    stationary = json.loads(run([*command, "--line", "1", "--max-step", "0"]))
    assert stationary == [{"joints": start, "progress": 1}]
    run([*command, "--line", "0"], 1)
    target_file.write_text(json.dumps([initial, end]))
    assert json.loads(run([*command, "--path", "--max-step", "0"], 3)) == []
    states = json.loads(run([*command, "--path"]))
    assert len(states) == 2
    for q, target in zip(states, (initial, end)):
        check_pose(urdf_fk(root, "left_ee", q), target)
    target_file.write_text("[]")
    assert json.loads(run([*command, "--path"])) == []


def test_bounded_waypoints(directory):
    def check_path(root, tip, start, segments, cap, target_offset=0, repeat_to=0, extend_to=0):
        urdf = directory / "bounded.urdf"
        model = directory / "bounded-model.json"
        goals = directory / "bounded-targets.json"
        ET.ElementTree(root).write(urdf)
        model.write_text(run([sys.argv[1], urdf, "--tip", tip]))
        rows = json.loads(model.read_text())["joints"]
        lower = [-math.inf if j["lower"] is None else j["lower"] for j in rows]
        upper = [math.inf if j["upper"] is None else j["upper"] for j in rows]
        forward = make_urdf_fk(root, tip)
        targets, q = [], start
        for length, velocity in segments:
            for _ in range(length):
                next_q = [min(hi, max(lo, x+v)) for x, v, lo, hi in zip(q, velocity, lower, upper)]
                # Keep the reference motion within the cap when addition rounds outward.
                next_q = [x+(y-x)*(1-1e-12) if abs(y-x) > cap else y for x, y in zip(q, next_q)]
                assert all(abs(y-x) <= cap for x, y in zip(q, next_q))
                q = next_q
                pose = forward(q)
                if target_offset:
                    noise = target_offset if len(targets) % 2 else -target_offset
                    pose = multiply(pose, rotation([0, 1, 0], noise))
                    pose[0][3] += noise
                targets.append(pose)
        for i in range(1, extend_to-len(targets)+1):
            tail = [min(hi, max(lo, x+.23*cap*math.sin(i*(j+1)*.036)))
                    for j, (x, lo, hi) in enumerate(zip(q, lower, upper))]
            targets.append(forward(tail))
        if repeat_to:
            home = forward(start)
            cycle = targets + targets[::-1] + [home, home]
            targets = [home, home] + [cycle[i % len(cycle)] for i in range(repeat_to)]
        goals.write_text(json.dumps(targets))
        path = json.loads(run([sys.argv[2], model, goals, "--path", "--seed", *map(str, start),
                               "--max-step", str(cap)]))
        assert len(path) == len(targets)
        if repeat_to:
            assert path[:2] == [start, start] and path[2+len(cycle)-1] == start
            assert all(q == path[2+i % len(cycle)] for i, q in enumerate(path[2:]))
        previous = start
        for q, target in zip(path, targets):
            assert len(q) == 7 and all(lo <= x <= hi for x, lo, hi in zip(q, lower, upper))
            assert max(abs(x-y) for x, y in zip(q, previous)) <= cap
            check_pose(forward(q), target)
            previous = q

    # Two changes of direction require keeping more than one redundant posture.
    left = ET.parse(EXAMPLES / "dexforce_w1_v3/left_arm.urdf").getroot()
    start = [.45040459, -1.66230737, -1.61532088, -.90051692, -1.71810243, .88758828, -1.34096191]
    check_path(left, "left_ee", start, [
        (10, [.03289725, .02266380, -.06005575, .04937753, -.04519442, .05431180, .04467033]),
        (10, [.02870810, .07867430, .03742014, .04994252, .07301407, -.01842090, .08077305]),
        (10, [-.07335782, .03540555, -.06746458, -.02480348, .07873043, -.07602454, -.07918395]),
    ], .09)

    # Five axes use all of the allowed step before a simultaneous reversal.
    cap = .075
    start = [-1.605973074, .151460524, -1.512250180, -.667585932, -.297176975, -1.150914654, -.637670417]
    check_path(left, "left_ee", start, [
        (9, [cap, -cap, -.062681962, cap, cap, .020481005, cap]),
        (3, [-cap, -cap, -.070719615, -cap, cap, .053903085, -cap]),
    ], cap)

    # The right shoulder starts with its second angle at zero. Five axes
    # use their full travel while the path changes direction after nine steps.
    right = ET.parse(EXAMPLES / "dexforce_w1_v3/right_arm.urdf").getroot()
    start = [1.255084, 0, -2.462827, .273688, -1.892247, .281616, -.135624]
    cap = .12
    check_path(right, "right_ee", start, [
        (9, [cap, -cap, .023, -cap, cap, .036, -cap]),
        (3, [cap, cap, -.105, cap, -cap, .081, -cap]),
    ], cap)

    # The limiting posture at the second corner requires adjusting earlier waypoints.
    start = [1.1530642428, -1.8740990285, -1.2139170311, 0, 1.1570062467, .6682644923, -.0554309439]
    corner = [
        (2, [.0201302016, .0590163361, .0475072251, -.0704439954, .0382973920, -.0573629531, -.0605993549]),
        (3, [-.0335800033, -.0040701840, -.0736595647, .0066662166, .0290981942, -.0377214565, .0411155059]),
        (3, [.0473364077, -.0436104937, -.0257573666, .0563432746, -.0396789253, .0651359893, .0808366348]),
    ]
    check_path(left, "left_ee", start, corner, .09)
    # Continue from the corner across a window boundary with distinct target poses.
    check_path(left, "left_ee", start, corner, .09, extend_to=129)
    # Include a dwell at the turn and a partial final cycle beyond two fitting windows.
    check_path(left, "left_ee", start, corner, .09, repeat_to=257)

    # Reversing all seven axes at the cap is feasible even when the supplied
    # targets alternate near the allowed Cartesian and orientation errors.
    cap = 1/32
    pulse = [cap, -cap, cap, cap, -cap, cap, -cap]
    check_path(left, "left_ee", [.5, -.25, .5, -.75, -.5, .5, -.25],
               [(2, [0]*7), (1, pulse), (1, [-v for v in pulse]), (2, [0]*7)],
               cap, target_offset=9e-6)

    # A general chain with an oblique axis, a locked joint and a multi-turn wrist.
    root = ET.parse(EXAMPLES / "panda.urdf").getroot()
    root.find("joint[@name='q2']/axis").set("xyz", "0.6 -0.8 0")
    stop = root.find("joint[@name='q5']/limit")
    stop.set("lower", "-0.35")
    stop.set("upper", "-0.35")
    root.find("joint[@name='q7']").set("type", "continuous")
    start = [1.9418205, .4135839, .1094201, -1.0482442, -.35, 3.4277005, 6.0377111]
    velocity = [-.0311928, -.0191202, .0358096, -.0094111, 0, .033409, -.0103522]
    check_path(root, "flange", start, [(60, velocity)], .04)


def test_rotating_and_position_lines(directory):
    folder = EXAMPLES / "dexforce_w1_v3"
    target_file = directory / "target.json"
    for side, mirror in (("left", 1), ("right", -1)):
        urdf = folder / (side+"_arm.urdf")
        tip = side+"_ee"
        model = directory / (side+".json")
        model.write_text(run([sys.argv[1], urdf, "--tip", tip]))
        root = ET.parse(urdf).getroot()
        seed = [.30, -.45*mirror, .72, -1.1*mirror, -.35, .55*mirror, .4*mirror]
        begin = urdf_fk(root, tip, seed)
        command = [sys.argv[2], model, target_file, "--seed", *map(str, seed)]
        for axis, angle, dy in (([1,0,0], .10, 0), ([1,-1,1], -.40, -.03*mirror)):
            def target_at(s):
                pose = multiply(begin, rotation(axis, s*angle))
                pose[1][3] += s*dy
                return pose

            target_file.write_text(json.dumps(target_at(1)))
            path = json.loads(run([*command, "--line", "17"]))
            assert len(path) == 17 and path[-1]["progress"] == 1
            previous = 0
            for row in path:
                s = row["progress"]
                assert previous < s <= 1
                check_pose(urdf_fk(root, tip, row["joints"]), target_at(s))
                previous = s
            assert json.loads(run([*command, "--line", "17", "--max-step", "0"], 3)) == []

        xyz = [row[3] for row in begin[:3]]
        xyz[1] -= .06*mirror
        target_file.write_text(json.dumps(xyz))
        (single,) = json.loads(run([*command, "--position-only"]))
        assert math.dist([r[3] for r in urdf_fk(root, tip, single)[:3]], xyz) <= 1e-5
        path = json.loads(run([*command, "--position-only", "--line", "30", "--max-step", ".05"]))
        assert len(path) == 30 and path[-1]["progress"] == 1
        previous, old_s = seed, 0
        for row in path:
            s, q = row["progress"], row["joints"]
            assert old_s < s <= 1
            p = [r[3] for r in urdf_fk(root, tip, q)[:3]]
            assert math.dist(p, [a[3]+s*(b-a[3]) for a,b in zip(begin, xyz)]) <= 1e-5
            assert max(abs(a-b) for a,b in zip(q,previous)) <= .05
            previous, old_s = q, s
        assert json.loads(run([*command, "--position-only", "--line", "30", "--max-step", "0"], 3)) == []
        run([*command, "--position-only", "--q7", "0"], 1)
        target_file.write_text("[4, 4, 4]")
        assert json.loads(run([*command, "--position-only"], 3)) == []
        target_file.write_text("[1, 2]")
        run([*command, "--position-only"], 1)

        # Redundancy is needed to keep the inward move below half a degree
        # per joint. A least-squares continuation alone exceeds this bound.
        goal = [r.copy() for r in begin]
        goal[1][3] -= .06*mirror
        target_file.write_text(json.dumps(goal))
        bound = math.radians(.5)
        path = json.loads(run([*command, "--line", "30", "--max-step", str(bound)]))
        assert len(path)==30 and path[-1]["progress"]==1
        previous = seed
        for row in path:
            q = row["joints"]
            assert max(abs(a-b) for a,b in zip(q,previous)) <= bound
            target = [r.copy() for r in begin]
            target[1][3] -= .06*mirror*row["progress"]
            check_pose(urdf_fk(root,tip,q),target)
            previous = q


def test_branch_jump(directory):
    root = ET.parse(EXAMPLES / "dexforce_w1_v3/left_arm.urdf").getroot()
    start = [2.95833308, -.27165261, 1.2095793, -1.26711358, -.81655695, -.69959471, .29213553]
    begin = urdf_fk(root, "left_ee", start)
    axis = [-.50472215, .71184213, -.48840181]
    offset = [-.01316404, .07398244, -.03035798]

    def at(s):
        pose = multiply(begin, rotation(axis, 1.3058061893*s))
        for i in range(3):
            pose[i][3] += s*offset[i]
        return pose

    goal = directory / "branch.json"
    goal.write_text(json.dumps(at(1)))
    result = subprocess.run([sys.argv[2], directory/"left.json", goal, "--line", "30",
                             "--seed", *map(str, start)], capture_output=True, text=True, timeout=15)
    points = json.loads(result.stdout)
    assert result.returncode in (0, 3), result.stderr
    if result.returncode == 3:
        assert points == []
        return
    assert len(points) == 30 and points[-1]["progress"] == 1
    previous = start
    for row in points:
        q = row["joints"]
        check_pose(urdf_fk(root, "left_ee", q), at(row["progress"]))
        # The disconnected branch on this specific fixture jumps over 330 degrees.
        assert max(abs(a-b) for a, b in zip(q, previous)) < math.radians(30)
        previous = q


def test_shoulder_crossing(directory):
    # This right-arm line passes through q2=0 while the tool turns.
    # The end-guided trace avoids a large interchange of q1 and q3.
    root = ET.parse(EXAMPLES / "dexforce_w1_v3/right_arm.urdf").getroot()
    start = [.3, .45, .72, .15, -.35, -.55, -.4]
    begin = urdf_fk(root, "right_ee", start)

    def at(s):
        pose = multiply(begin, rotation([0,0,1], s*math.pi/6))
        pose[1][3] += .06*s
        return pose

    goal = directory / "crossing.json"
    goal.write_text(json.dumps(at(1)))
    bound = math.radians(2.8)
    points = json.loads(run([sys.argv[2], directory/"right.json", goal, "--line", "30",
                             "--max-step", str(bound), "--seed", *map(str,start)]))
    assert len(points) == 30 and points[-1]["progress"] == 1
    previous, delta = start, None
    for sample in points:
        q = sample["joints"]
        step = [a-b for a,b in zip(q,previous)]
        assert max(map(abs,step)) <= bound
        if delta is not None:
            assert max(abs(a-b) for a,b in zip(step,delta)) < math.radians(.6)
        check_pose(urdf_fk(root, "right_ee", q), at(sample["progress"]))
        previous, delta = q, step


def test_half_turn_arc_choice(directory):
    # Both directions achieve this pure rotation. Their peak joint steps are
    # about 11.7 and 3.4 degrees on the same 30-waypoint discretization.
    root = ET.parse(EXAMPLES / "dexforce_w1_v3/left_arm.urdf").getroot()
    forward = make_urdf_fk(root, "left_ee")
    start = [-1.9427852464538802, .328246542692336, .6750426946637678, -.4823979778049874,
             1.1748736105200246, -1.2220254375884942, -.06514191885949638]
    axis = [.5111163761126732, -.387307210725388, -.7673025313326995]
    begin = forward(start)
    end = multiply(begin, rotation(axis, math.pi))
    goal = directory / "half-turn.json"
    goal.write_text(json.dumps(end))
    points = json.loads(run([sys.argv[2], directory/"left.json", goal, "--line", "30",
                             "--seed", *map(str,start)]))
    assert len(points) == 30 and points[-1]["progress"] == 1
    previous = start
    for point in points:
        q = point["joints"]
        assert max(abs(a-b) for a,b in zip(q,previous)) < math.radians(4)
        assert math.dist([r[3] for r in forward(q)[:3]], [r[3] for r in begin[:3]]) <= 1e-5
        previous = q
    check_pose(forward(previous), end)


def test_free_line_near_wrist_stop(directory):
    root = ET.parse(EXAMPLES / "dexforce_w1_v3/right_arm.urdf").getroot()
    forward = make_urdf_fk(root, "right_ee")
    start = [1.16352903, .18496713, -.59471326, .46689845, -1.02969601, -1.64933614, -.69744127]
    offset = [-.02067336738, .02324925485, .08598169555]
    begin = [r[3] for r in forward(start)[:3]]
    goal = directory / "free-near-stop.json"
    goal.write_text(json.dumps([a+b for a,b in zip(begin,offset)]))
    points = json.loads(run([sys.argv[2], directory/"right.json", goal, "--line", "30",
                             "--position-only", "--seed", *map(str,start)]))
    assert len(points) == 30 and points[-1]["progress"] == 1
    for point in points:
        expected = [a+point["progress"]*b for a,b in zip(begin,offset)]
        assert math.dist([r[3] for r in forward(point["joints"])[:3]], expected) <= 1e-5


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        test_tools(Path(directory))
        test_line(Path(directory))
        test_bounded_waypoints(Path(directory))
        test_rotating_and_position_lines(Path(directory))
        test_branch_jump(Path(directory))
        test_shoulder_crossing(Path(directory))
        test_half_turn_arc_choice(Path(directory))
        test_free_line_near_wrist_stop(Path(directory))
