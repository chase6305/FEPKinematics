"""Compare pose-constrained and position-only lines with independent URDF forward kinematics."""

import argparse
import csv
import json
import math
import random
import statistics
import subprocess
import tempfile
from pathlib import Path
from xml.etree import ElementTree

from ToolRoundTrip import check_pose, make_urdf_fk, multiply, rotation, run


def xyz(pose):
    return [row[3] for row in pose[:3]]


def angle(first, second):
    trace = sum(first[i][j] * second[i][j] for i in range(3) for j in range(3))
    return math.acos(max(-1.0, min(1.0, (trace - 1) / 2)))


def pose_at(begin, offset, axis, turn, progress):
    pose = multiply(begin, rotation(axis, turn * progress))
    for i in range(3):
        pose[i][3] += offset[i] * progress
    return pose


def distance_to_segment(point, a, b):
    delta = [y - x for x, y in zip(a, b)]
    length2 = sum(x * x for x in delta)
    t = (
        sum((p - x) * d for p, x, d in zip(point, a, delta)) / length2
        if length2
        else 0.0
    )
    t = max(0.0, min(1.0, t))
    return math.dist(point, [x + t * d for x, d in zip(a, delta)])


def directions(rng):
    z = rng.uniform(-1, 1)
    phase = rng.uniform(0, 2 * math.pi)
    radius = math.sqrt(1 - z * z)
    return [radius * math.cos(phase), radius * math.sin(phase), z]


def cases(mirror, rows, rng, count, length_range, turn_range):
    for elbow in (-1.1, -0.15):
        start = [
            0.3,
            -0.45 * mirror,
            0.72,
            elbow * mirror,
            -0.35,
            0.55 * mirror,
            0.4 * mirror,
        ]
        for axis in range(3):
            for sign in (-1, 1):
                offset = [0.0] * 3
                offset[axis] = 0.06 * sign * (mirror if axis == 1 else 1)
                for label, turn in (("fixed", 0.0), ("turn30", math.pi / 6)):
                    yield label, start, offset, [0.0, 0.0, 1.0], turn
    for i in range(count):
        start = [
            r["lower"] + rng.uniform(0.1, 0.9) * (r["upper"] - r["lower"]) for r in rows
        ]
        group = "interior"
        if i % 2:
            group = "near_limit"
            j = (i // 2) % 7
            start[j] = (
                rows[j]["upper"] - math.radians(0.5)
                if (i // 2) % 2
                else rows[j]["lower"] + math.radians(0.5)
            )
        length = rng.uniform(*length_range)
        offset = [length * x for x in directions(rng)]
        yield (
            group,
            start,
            offset,
            directions(rng),
            rng.uniform(*turn_range),
        )


def measure(
    points, start, begin, offset, axis, turn, task, forward, rows, bound, subsamples
):
    peak = bend = position_error = angular_error = 0.0
    chord_offset = chord_position = chord_angle = 0.0
    if task == "pose" and abs(abs(turn) - math.pi) <= 1e-12:
        # At pi, both shortest arcs have the same end matrix. Choose a sign
        # using one interior waypoint and require every other point to agree.
        sample = min(points, key=lambda row: abs(row["progress"] - 0.5))
        s = sample["progress"]
        measured = forward(sample["joints"])
        if angle(measured, pose_at(begin, offset, axis, -turn, s)) < angle(
            measured, pose_at(begin, offset, axis, turn, s)
        ):
            turn = -turn
    old_q, old_s, old_delta, old_xyz = start, 0.0, None, xyz(begin)
    for row in points:
        q, s = row["joints"], row["progress"]
        assert old_s < s <= 1 and len(q) == 7
        assert all(j["lower"] <= qi <= j["upper"] for qi, j in zip(q, rows))
        actual = forward(q)
        target = pose_at(begin, offset, axis, turn, s)
        p = xyz(target)
        e = math.dist(xyz(actual), p)
        assert e <= 1e-5, (task, s, e)
        position_error = max(position_error, e)
        if task == "pose":
            check_pose(actual, target)
            angular_error = max(angular_error, angle(actual, target))
        dq = [a - b for a, b in zip(q, old_q)]
        peak = max(peak, *map(abs, dq))
        if old_delta is not None:
            bend = max(bend, *(abs(a - b) for a, b in zip(dq, old_delta)))
        for k in range(1, subsamples + 1):
            f = k / (subsamples + 1)
            inside = forward([a + f * d for a, d in zip(old_q, dq)])
            desired = pose_at(begin, offset, axis, turn, old_s + f * (s - old_s))
            chord_offset = max(
                chord_offset, distance_to_segment(xyz(inside), old_xyz, p)
            )
            chord_position = max(chord_position, math.dist(xyz(inside), xyz(desired)))
            if task == "pose":
                chord_angle = max(chord_angle, angle(inside, desired))
        old_q, old_s, old_delta, old_xyz = q, s, dq, p
    assert old_s == 1 and peak <= bound
    return {
        "peak_deg": math.degrees(peak),
        "bend_deg": math.degrees(bend),
        "pos_um": position_error * 1e6,
        "angle_urad": angular_error * 1e6 if task == "pose" else None,
        "end_turn_deg": math.degrees(angle(begin, actual)),
        "chord_off_line_mm": 1000 * chord_offset,
        "chord_sync_mm": 1000 * chord_position,
        "chord_angle_deg": math.degrees(chord_angle) if task == "pose" else None,
    }


def compare(args, directory):
    rng = random.Random(args.seed)
    results = []
    for side, mirror in (("left", 1), ("right", -1)):
        tip = side + "_ee"
        urdf = args.assets / (side + "_arm.urdf")
        root = ElementTree.parse(urdf).getroot()
        forward = make_urdf_fk(root, tip)
        model = directory / (side + ".json")
        model.write_text(run([args.extractor, urdf, "--tip", tip]))
        rows = json.loads(model.read_text())["joints"]
        target_file = directory / "target.json"
        for index, (group, start, offset, axis, turn) in enumerate(
            cases(
                mirror,
                rows,
                rng,
                args.random_per_arm,
                [v / 1000 for v in args.length_range_mm],
                [math.radians(v) for v in args.rotation_range_deg],
            )
        ):
            begin = forward(start)
            end = pose_at(begin, offset, axis, turn, 1.0)
            for task in ("pose", "position"):
                cmd = [
                    args.solver,
                    model,
                    target_file,
                    "--line",
                    str(args.intervals),
                    "--seed",
                    *map(str, start),
                ]
                if math.isfinite(args.max_step):
                    cmd += ["--max-step", str(args.max_step)]
                if task == "position":
                    cmd += ["--position-only"]
                target_file.write_text(
                    json.dumps(xyz(end) if task == "position" else end)
                )
                raw = subprocess.run(
                    cmd, capture_output=True, text=True, timeout=15, check=False
                )
                assert raw.returncode in (0, 3), raw.stderr
                points = json.loads(raw.stdout)
                row = {
                    "group": group,
                    "side": side,
                    "case": index,
                    "task": task,
                    "ok": raw.returncode == 0,
                }
                if row["ok"]:
                    assert len(points) == args.intervals
                    row.update(
                        measure(
                            points,
                            start,
                            begin,
                            offset,
                            axis,
                            turn,
                            task,
                            forward,
                            rows,
                            args.max_step,
                            args.subsamples,
                        )
                    )
                else:
                    assert points == []
                results.append(row)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("extractor")
    p.add_argument("solver")
    p.add_argument("assets", type=Path)
    p.add_argument("--seed", type=int, default=39017)
    p.add_argument("--random-per-arm", type=int, default=12)
    p.add_argument("--intervals", type=int, default=30)
    p.add_argument(
        "--length-range-mm",
        type=float,
        nargs=2,
        default=(10, 100),
        metavar=("MIN", "MAX"),
    )
    p.add_argument(
        "--rotation-range-deg",
        type=float,
        nargs=2,
        default=(-90, 90),
        metavar=("MIN", "MAX"),
    )
    p.add_argument(
        "--subsamples",
        type=int,
        default=3,
        help="interior FK samples per linear joint segment",
    )
    p.add_argument(
        "--max-step",
        type=float,
        default=math.inf,
        help="radians per joint per output interval",
    )
    p.add_argument("--csv", type=Path)
    args = p.parse_args()
    if not (
        0 <= args.length_range_mm[0] <= args.length_range_mm[1] < math.inf
        and -180 <= args.rotation_range_deg[0] <= args.rotation_range_deg[1] <= 180
    ):
        p.error(
            "expected finite ordered lengths and ordered angles between -180 and 180 degrees"
        )
    if (
        args.intervals < 1
        or args.subsamples < 1
        or args.random_per_arm < 0
        or not args.max_step >= 0
    ):
        p.error(
            "expected positive intervals and subsamples, nonnegative case count and step bound"
        )
    with tempfile.TemporaryDirectory() as work:
        results = compare(args, Path(work))
    if args.csv:
        with args.csv.open("w", newline="") as f:
            writer = csv.DictWriter(
                f,
                [
                    "group",
                    "side",
                    "case",
                    "task",
                    "ok",
                    "peak_deg",
                    "bend_deg",
                    "pos_um",
                    "angle_urad",
                    "end_turn_deg",
                    "chord_off_line_mm",
                    "chord_sync_mm",
                    "chord_angle_deg",
                ],
            )
            writer.writeheader()
            writer.writerows(results)
    print(
        "group       task       solved    common   median peak step / end TCP rotation on common lines (deg)"
    )
    for group in dict.fromkeys(r["group"] for r in results):
        both = {
            task: {
                (r["side"], r["case"])
                for r in results
                if r["group"] == group and r["task"] == task and r["ok"]
            }
            for task in ("pose", "position")
        }
        common = both["pose"] & both["position"]
        for task, completed in both.items():
            rows = [r for r in results if r["group"] == group and r["task"] == task]
            shared = [r for r in rows if (r["side"], r["case"]) in common]
            label = f"{len(completed)}/{len(rows)}"
            stats = (
                [
                    statistics.median(r[k] for r in shared)
                    for k in ("peak_deg", "end_turn_deg")
                ]
                if shared
                else []
            )
            print(
                f"{group:11} {task:10} {label:9} {len(shared):5}",
                *(f"{x:9.3f}" for x in stats),
            )


if __name__ == "__main__":
    main()
