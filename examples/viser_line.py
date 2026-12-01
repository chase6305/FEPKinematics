"""Inspect Dexforce Cartesian line plans produced by the native fep_ik executable."""
import argparse
import json
import subprocess
import tempfile
import time
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import numpy as np
import viser
import viser.transforms as tf
import yourdfpy
from viser.extras import ViserUrdf

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT.parent / "HumanoidAssets" / "Dexforce_W1_V3"
BUNDLED = ROOT / "examples" / "dexforce_w1_v3"
VARIABLE = "变步距 · solveLine"
UNIFORM = "等步距 · solvePath"
FREE = "自由姿态 · 仅位置"
AMBER = (255, 173, 63)
TEAL = (38, 203, 179)


def segments(points):
    return np.stack((points[:-1], points[1:]), axis=1).astype(np.float32)


def native(command, *, can_fail=False):
    result = subprocess.run(command, capture_output=True, text=True, timeout=20)
    if can_fail and result.returncode == 3:
        return []
    if result.returncode:
        raise RuntimeError(result.stderr.strip() or f"求解器退出码 {result.returncode}")
    return json.loads(result.stdout)


class Arm:
    def __init__(self, server, source, side, build, work, skeleton):
        path = source / f"{side}_arm.urdf"
        model = native([build/"fep_from_urdf", path, "--base", side+"_arm_base", "--tip", side+"_ee"])
        self.model_path = work / f"{side}.json"
        self.model_path.write_text(json.dumps(model))
        self.robot = yourdfpy.URDF.load(str(path), load_meshes=not skeleton)
        self.base, self.tip = model["base_link"], model["tip_link"]
        names = [row["name"] for row in model["joints"]]
        self.cfg_order = [names.index(name) for name in self.robot.actuated_joint_names]
        self.links = [self.base] + [self.robot.joint_map[name].child for name in names] + [self.tip]
        name = f"/robot/{side}"
        self.root = server.scene.add_frame(name, show_axes=False, visible=False)
        self.meshes = None
        self.bones = None
        if self.robot.scene is not None and self.robot.scene.geometry:
            self.meshes = ViserUrdf(server, self.robot, root_node_name=name)
        else:
            self.bones = server.scene.add_line_segments(name+"/links", segments(self.points()),
                                                        (104, 170, 220), thickness=0.016)
            self.joints = [server.scene.add_icosphere(name+f"/q{i+1}", radius=0.016, color=(125, 195, 234))
                           for i in range(len(names))]

    def points(self):
        return np.array([self.robot.get_transform(link, self.base)[:3, 3] for link in self.links])

    def show(self, q):
        cfg = np.asarray(q)[self.cfg_order]
        if self.meshes:
            self.meshes.update_cfg(cfg)
        else:
            self.robot.update_cfg(cfg)
            points = self.points()
            self.bones.points = segments(points)
            for joint, point in zip(self.joints, points[1:-1]):
                joint.position = point
        return self.robot.get_transform(self.tip, self.base).copy()


@dataclass
class Plan:
    joints: np.ndarray
    progress: np.ndarray

    @cached_property
    def changes(self):
        return np.degrees(np.diff(self.joints, axis=0, prepend=self.joints[:1]))

    @cached_property
    def peak_bend(self):
        return np.abs(np.diff(self.changes[1:], axis=0)).max(initial=0.)


def line_pose(begin, offset, turn, progress):
    pose = begin.copy()
    pose[:3, 3] += progress*offset
    pose[:3, :3] = begin[:3, :3] @ tf.SO3.exp(progress*turn).as_matrix()
    return pose


def plan_line(build, work, arm, method, start, begin, offset, count, turn=None, max_step=None):
    turn = np.zeros(3) if turn is None else turn
    end = line_pose(begin, offset, turn, 1.)
    args = [build/"fep_ik", arm.model_path, work/"targets.json", "--seed", *map(str, start)]
    if max_step is not None:
        args += ["--max-step", str(max_step)]
    progress = np.linspace(0, 1, count+1)
    if method in (VARIABLE, FREE):
        value = end[:3, 3] if method == FREE else end
        (work/"targets.json").write_text(json.dumps(value.tolist()))
        options = ["--position-only"] if method == FREE else []
        samples = native([*args, "--line", str(count), *options], can_fail=True)
        if not samples:
            return None
        progress = np.array([0.0] + [row["progress"] for row in samples])
        joints = [row["joints"] for row in samples]
    else:
        targets = [line_pose(begin, offset, turn, t) for t in progress[1:]]
        (work/"targets.json").write_text(json.dumps([p.tolist() for p in targets]))
        joints = native([*args, "--path"], can_fail=True)
        if not joints:
            return None
    return Plan(np.vstack((start, joints)), progress)


def demo(server, args, work):
    server.gui.configure_theme(control_width="medium", show_logo=False,
                               show_share_button=False, brand_color=TEAL)
    server.gui.main_panel.dock_right()
    server.scene.set_up_direction("+z")
    server.scene.add_grid("/floor", width=2.4, height=2.4, cell_size=.05, section_size=.25,
                          position=(0, 0, -.48), cell_color=(186, 199, 201))
    server.scene.add_frame("/base", axes_length=.10, axes_radius=.002)
    tcp = server.scene.add_frame("/TCP", axes_length=.072, axes_radius=.0025)
    line = server.scene.add_line_segments("/line", np.zeros((1, 2, 3)), TEAL, thickness=.004)
    dots = server.scene.add_point_cloud("/samples", np.zeros((1,3)), AMBER,
                                       point_size=.006, point_shape="circle", precision="float32")
    goal = server.scene.add_icosphere("/end", radius=.009, color=TEAL)
    goal_axes = server.scene.add_frame("/goal_axes", axes_length=.05, axes_radius=.0015)
    hand = server.gui.add_dropdown("手臂", ("左臂", "右臂"))
    posture = server.gui.add_dropdown("起始肘位", ("近伸直", "弯曲"))
    # Relative directions are mirrored across the two URDF base frames.
    direction = server.gui.add_dropdown("直线方向", ("向内", "向外", "向前 (+X)", "向上 (+Z)"))
    length = server.gui.add_slider("长度 (mm)", 0, 100, 5, 60)
    count = server.gui.add_slider("输出步数", 10, 120, 5, 30)
    method = server.gui.add_dropdown("规划方式", (VARIABLE, UNIFORM, FREE))
    step_limit = server.gui.add_dropdown("每个关节每步上限", ("不限", "0.5°", "1°", "2°", "5°"))
    spin_axis = server.gui.add_dropdown("工具转轴", ("Z", "X", "Y"))
    spin_angle = server.gui.add_slider("目标转角 (°)", -180, 180, 5, 30)
    frame = server.gui.add_slider("轨迹帧", 0, 30, 1, 0)
    play = server.gui.add_checkbox("循环播放", False)
    show_arm = server.gui.add_checkbox("显示手臂", True)
    info = server.gui.add_markdown("")
    graph = server.gui.add_uplot(
        (np.arange(2), np.zeros(2)), ({}, {"label": "最大 |Δq| (°)", "stroke": "#189e8d", "width": 2}),
        scales={"x": {"time": False}}, height=135, title="每帧最大关节步进 (°)")
    arms = {}
    plans = {}
    last_inputs = last_view = last_side = None
    next_tick = time.monotonic()
    while True:
        side = "left" if hand.value == "左臂" else "right"
        mirror = 1 if side == "left" else -1
        elbow, travel, mm, steps = posture.value, direction.value, length.value, count.value
        selected = method.value
        angle, axis_name = spin_angle.value, spin_axis.value
        inputs = (side, elbow, travel, mm, steps, angle, axis_name, step_limit.value)
        if inputs != last_inputs:
            play.value = False
            frame.max = steps
            frame.value = 0
            if side not in arms:
                arms[side] = Arm(server, args.assets, side, args.build_dir, work, args.skeleton)
            arm = arms[side]
            if last_side != side:
                if last_side is not None:
                    arms[last_side].root.visible = False
                for camera in [server.initial_camera, *(c.camera for c in server.get_clients().values())]:
                    camera.position = (.66, .54*mirror, .18)
                    camera.look_at = (-.03, .37*mirror, -.12)
                last_side = side
            start = np.array([.30, -.45*mirror, .72, (-.15 if elbow == "近伸直" else -1.10)*mirror,
                              -.35, .55*mirror, .4*mirror])
            begin = arm.show(start)
            axis = {"向内": (0,-mirror,0), "向外": (0,mirror,0), "向前 (+X)": (1,0,0), "向上 (+Z)": (0,0,1)}
            offset = np.array(axis[travel])*mm*.001
            turn = np.eye(3)["XYZ".index(axis_name)]*np.radians(angle)
            line.points = segments(np.stack([begin[:3,3], begin[:3,3]+offset]))
            goal.position = begin[:3,3]+offset
            goal_axes.position = goal.position
            goal_axes.wxyz = tf.SO3.from_matrix(line_pose(begin,offset,turn,1.)[:3,:3]).wxyz
            plans.clear()
            last_inputs, last_view = inputs, None
        if arm.root.visible != show_arm.value:
            arm.root.visible = show_arm.value
        if selected not in plans:
            bound = None if step_limit.value == "不限" else np.radians(float(step_limit.value[:-1]))
            then = time.perf_counter()
            plan = plan_line(args.build_dir, work, arm, selected, start, begin, offset, steps, turn, bound)
            plans[selected] = plan, 1000*(time.perf_counter()-then)
        plan, elapsed_ms = plans[selected]
        if last_view is None or last_view[0] != selected:
            play.value = False
            spin_axis.disabled = spin_angle.disabled = selected == FREE
            goal_axes.visible = selected != FREE
            frame.value = 0
            frame.disabled = play.disabled = plan is None
            dots.visible = graph.visible = plan is not None
            if plan is not None:
                dots.point_size = max(.001, min(.004, mm*.001/steps*.65))
                dots.points = (begin[:3,3]+plan.progress[:,None]*offset).astype(np.float32)
                graph.data = (np.arange(len(plan.joints)), np.abs(plan.changes).max(axis=1))
        if plan is not None and play.value and time.monotonic() >= next_tick:
            frame.value = (frame.value+1) % len(plan.joints)
            next_tick = time.monotonic()+0.09
        view = (selected, min(steps, max(0, frame.value)))
        if view != last_view:
            with server.atomic():
                pose = arm.show(start if plan is None else plan.joints[view[1]])
                tcp.position = pose[:3,3]
                tcp.wxyz = tf.SO3.from_matrix(pose[:3,:3]).wxyz
                if plan is None:
                    info.content = (f"**未找到完整轨迹** · 本次规划（含 CLI）**{elapsed_ms:.2f} ms**  \n"
                                    "可调整步数、关节步进上限或目标。")
                else:
                    k = view[1]
                    step = 0 if k == 0 else plan.progress[k]-plan.progress[k-1]
                    delta = plan.changes[k]
                    j = np.argmax(np.abs(delta))
                    wrist = np.degrees(np.linalg.norm(tf.SO3.from_matrix(begin[:3,:3].T @ pose[:3,:3]).log()))
                    info.content = (f"直线进度 **{plan.progress[k]:.1%}** · 本步 **{step*mm:.2f} mm**  \n"
                                    f"本步最大 **{abs(delta[j]):.3f}°**（J{j+1}） · 整段峰值 **{np.abs(plan.changes).max():.3f}°**  \n"
                                    f"整段最大二阶差分 **{plan.peak_bend:.3f}°** · 末端相对起点转角 **{wrist:.1f}°**  \n"
                                    f"本次规划（含 CLI）**{elapsed_ms:.2f} ms**")
            last_view = view
        time.sleep(.035)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_source = ASSETS if (ASSETS/"left_arm.urdf").is_file() else BUNDLED
    parser.add_argument("--assets", type=Path, default=default_source, help="Dexforce W1 V3 arm URDF directory")
    parser.add_argument("--build-dir", type=Path, default=ROOT/"build", help="directory containing both native commands")
    parser.add_argument("--skeleton", action="store_true", help="show joint links without loading visual meshes")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8097)
    args = parser.parse_args()
    args.assets = args.assets.resolve()
    args.build_dir = args.build_dir.resolve()
    for name in ("fep_ik", "fep_from_urdf"):
        if not (args.build_dir/name).is_file():
            parser.error(f"Build {name} first or supply --build-dir")
    server = viser.ViserServer(host=args.host, port=args.port, label="Dexforce · 直线运动学")
    try:
        with tempfile.TemporaryDirectory(prefix="fep-viser-") as directory:
            demo(server, args, Path(directory))
    except KeyboardInterrupt:
        pass
    finally:
        server.stop()


if __name__ == "__main__":
    main()
