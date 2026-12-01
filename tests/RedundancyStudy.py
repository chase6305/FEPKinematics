"""Local continuation of a fixed q6 or swivel on the extracted fixed-q7 branches.

Used only in the straight-line comparison. The swivel uses the shoulder, elbow
and seventh joint origin, with normals oriented as in GeoFIK's franka_swivel.
The first physical axis defines the reference pole for the Dexforce models.
"""
import json
import math
import subprocess

from ToolRoundTrip import urdf_fk, vector


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def swivel_measure(root):
    # Derive the joint order from the selected serial chain.
    by_parent = {j.find("parent").get("link"): j for j in root.findall("joint")}
    children = {j.find("child").get("link") for j in by_parent.values()}
    link, = set(by_parent).difference(children)
    joints = []
    while link in by_parent:
        joint = by_parent[link]
        link = joint.find("child").get("link")
        if joint.get("type") != "fixed":
            joints.append((joint, link))
    zero = [0]*7

    def axis(index, frame):
        local = vector(joints[index][0].find("axis"), "xyz")
        return [dot(row[:3], local) for row in frame[:3]]

    shoulder = [r[3] for r in urdf_fk(root, joints[1][1], zero)[:3]]
    pole = axis(0, urdf_fk(root, joints[0][1], zero))

    def measure(q):
        elbow = urdf_fk(root, joints[3][1], q)
        wrist = urdf_fk(root, joints[6][1], q)
        sw = [r[3]-s for r, s in zip(wrist[:3], shoulder)]
        se = [r[3]-s for r, s in zip(elbow[:3], shoulder)]
        n1, n2 = cross(sw, pole), cross(sw, se)
        if min(math.hypot(*n1), math.hypot(*n2)) < 1e-10:
            return None
        if dot(n2, axis(3, elbow)) < 0:
            n2 = [-v for v in n2]
        return math.atan2(dot(cross(n1, n2), sw)/math.hypot(*sw), dot(n1, n2))
    return measure


def continuation(command, seed, measure, desired, lower, upper):
    """Solve a scalar residual in q7 while following the branch near seed."""
    if desired is None:
        return None

    def evaluate(q7, near):
        args = [*command, "--q7", str(q7), "--seed", *map(str, near)]
        result = subprocess.run(args, capture_output=True, text=True, timeout=5)
        if result.returncode == 3:
            return None
        assert result.returncode == 0, result.stderr
        q = json.loads(result.stdout)[0]
        angle = measure(q)
        if angle is None:
            return None
        return q, math.remainder(angle-desired, 2*math.pi)

    q7 = seed[6]
    current = evaluate(q7, seed)
    for _ in range(12):
        if current is None:
            return None
        q, error = current
        if abs(error) < 1e-7:
            return q
        trial = None
        for offset in (1e-4, -1e-4):
            if lower <= q7+offset <= upper:
                trial = evaluate(q7+offset, q)
                if trial is not None:
                    break
        if trial is None:
            return None
        derivative = math.remainder(trial[1]-error, 2*math.pi)/offset
        if abs(derivative) < 1e-9:
            return None
        delta = min(0.2, max(-0.2, -error/derivative))
        for _ in range(8):
            next_q7 = min(upper, max(lower, q7+delta))
            candidate = evaluate(next_q7, q)
            if candidate is not None and abs(candidate[1]) < abs(error):
                current, q7 = candidate, next_q7
                break
            delta *= 0.5
        else:
            return None
    return None
