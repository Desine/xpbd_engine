import json
import os
import sys
import numpy as np
import matplotlib.pyplot as plt


def signed_angle_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    cross = v1[0] * v2[1] - v1[1] * v2[0]
    dot = np.dot(v1, v2)
    return float(np.degrees(np.arctan2(cross, dot)))


def rotate_vec(v: np.ndarray, deg: float) -> np.ndarray:
    rad = np.radians(deg)
    c, s = np.cos(rad), np.sin(rad)
    return np.array([v[0] * c - v[1] * s, v[0] * s + v[1] * c], dtype=float)


class XpbdKeyframeViewer:
    def __init__(self, person_path: str, anim_path: str):
        with open(person_path, "r", encoding="utf-8") as f:
            self.person = json.load(f)
        with open(anim_path, "r", encoding="utf-8") as f:
            self.anim = json.load(f)

        self.keyframes = self.anim["keyframes"]
        self.current_idx = 0

        # Строим карту стилей ребер из JSON
        self.edge_styles = {}
        for group in self.anim.get("visual_groups", []):
            color = group.get("color", "#555555")
            width = float(group.get("width", 2.5))
            name = group.get("name", "")
            for p1, p2 in group.get("edges", []):
                self.edge_styles[(p1, p2)] = (color, width, name)
                self.edge_styles[(p2, p1)] = (color, width, name)

        self.rest_pos = np.array([p["pos"] for p in self.person["Particles"]], dtype=float)
        self.inv_mass = np.array([1.0 / p["mass"] for p in self.person["Particles"]], dtype=float)
        self.pos = self.rest_pos.copy()

        self.dist_constraints = []
        for dc in self.person["DistanceConstraints"]:
            p1, p2 = dc["p1"], dc["p2"]
            rest_len = float(np.linalg.norm(self.rest_pos[p2] - self.rest_pos[p1]))
            self.dist_constraints.append((p1, p2, rest_len))

        self.active_angle_constraints = []

        self.fig, self.ax = plt.subplots(figsize=(7, 7))
        self.fig.canvas.mpl_connect("key_press_event", self.on_key)
        self.apply_keyframe(0)

    def apply_keyframe(self, idx: int):
        self.current_idx = idx % len(self.keyframes)
        kf = self.keyframes[self.current_idx]

        self.active_angle_constraints.clear()
        for ac in kf["angles"]:
            self.active_angle_constraints.append(ac)

        self.solve_pose(iterations=120)
        self.redraw()

    def solve_pose(self, iterations: int = 120):
        rng = np.random.default_rng(42)
        self.pos = self.rest_pos.copy() + rng.normal(0, 1e-4, size=self.rest_pos.shape)
        global_up = np.array([0.0, 1.0])

        for _ in range(iterations):
            for p1, p2, target_len in self.dist_constraints:
                delta = self.pos[p2] - self.pos[p1]
                dist = np.linalg.norm(delta)
                if dist < 1e-8:
                    continue
                w1, w2 = self.inv_mass[p1], self.inv_mass[p2]
                diff = (dist - target_len) / (dist * (w1 + w2))
                self.pos[p1] += w1 * diff * delta
                self.pos[p2] -= w2 * diff * delta

            for ac in self.active_angle_constraints:
                target_deg = float(ac["angle"])
                if ac.get("global", False):
                    p1, p2 = ac["p1"], ac["p2"]
                    v = self.pos[p2] - self.pos[p1]
                    length = np.linalg.norm(v)
                    if length < 1e-8:
                        continue
                    cur_deg = signed_angle_deg(global_up, v)
                    err = (target_deg - cur_deg + 180.0) % 360.0 - 180.0
                    desired_dir = rotate_vec(v / length, err * 0.3)
                    self.pos[p2] = 0.5 * self.pos[p2] + 0.5 * (self.pos[p1] + desired_dir * length)
                else:
                    p1, p2, p3, p4 = ac["p1"], ac["p2"], ac["p3"], ac["p4"]
                    v1 = self.pos[p2] - self.pos[p1]
                    v2 = self.pos[p4] - self.pos[p3]
                    l1, l2 = np.linalg.norm(v1), np.linalg.norm(v2)
                    if l1 < 1e-8 or l2 < 1e-8:
                        continue
                    cur_deg = signed_angle_deg(v1, v2)
                    err = (target_deg - cur_deg + 180.0) % 360.0 - 180.0
                    desired_dir2 = rotate_vec(v2 / l2, err * 0.25)
                    self.pos[p4] = 0.6 * self.pos[p4] + 0.4 * (self.pos[p3] + desired_dir2 * l2)

        self.pos[:, 1] -= np.min(self.pos[:, 1])
        self.pos[:, 0] -= self.pos[0, 0]

    def redraw(self):
        self.ax.clear()
        kf = self.keyframes[self.current_idx]

        # Собираем веса для сегментов (p3, p4) или (p1, p2) для визуальной индикации
        edge_weights = {}
        for ac in self.active_angle_constraints:
            w = float(ac.get("weight", 1.0))
            if ac.get("global", False):
                edge_weights[(ac["p1"], ac["p2"])] = w
            else:
                edge_weights[(ac["p3"], ac["p4"])] = w

        self.ax.axhline(0, color="black", linewidth=2)
        self.ax.grid(True, linestyle="--", alpha=0.4)

        for p1, p2, _ in self.dist_constraints:
            x = [self.pos[p1, 0], self.pos[p2, 0]]
            y = [self.pos[p1, 1], self.pos[p2, 1]]
            color, lw, _ = self.edge_styles.get((p1, p2), ("#7f7f7f", 2.0, ""))
            w = edge_weights.get((p1, p2), edge_weights.get((p2, p1), 1.0))
            linestyle = "--" if w == 0.0 else "-"
            alpha = 0.45 if w == 0.0 else 0.95
            self.ax.plot(x, y, color=color, linewidth=lw, linestyle=linestyle, alpha=alpha, zorder=2)

        self.ax.scatter(self.pos[:, 0], self.pos[:, 1], color="#111111", s=45, zorder=3)
        for i, (px, py) in enumerate(self.pos):
            self.ax.text(px + 0.03, py + 0.02, str(i), fontsize=9, color="#333333", fontweight="bold")

        active_rl = sum(1 for a in self.active_angle_constraints if a.get("weight", 1.0) > 0.0)
        title = (
            f"Кадр {self.current_idx + 1}/{len(self.keyframes)} | {kf['ms']} ms | {kf.get('label', '')}\n"
            f"RL-оцениваемых углов: {active_rl}/{len(self.active_angle_constraints)} (пунктир = weight 0.0)\n"
            f"[← Пред. кадр | → След. кадр]"
        )
        self.ax.set_title(title, fontsize=10, pad=10)
        self.ax.set_xlim(-1.2, 1.2)
        self.ax.set_ylim(-0.2, 2.2)
        self.ax.set_aspect("equal")
        self.fig.canvas.draw_idle()

    def on_key(self, event):
        if event.key in ("right", "d", "n"):
            self.apply_keyframe(self.current_idx + 1)
        elif event.key in ("left", "a", "p"):
            self.apply_keyframe(self.current_idx - 1)


if __name__ == "__main__":
    ws = os.environ.get("BUILD_WORKSPACE_DIRECTORY", "")
    entity_name = "person.entity"
    anim_name = "get_up_jump.json"
    default_person = os.path.join(ws, "assets", "entities", entity_name) if ws else entity_name
    default_anim = os.path.join(ws, "assets", "animations", anim_name) if ws else anim_name

    person_file = sys.argv[1] if len(sys.argv) > 1 else default_person
    anim_file = sys.argv[2] if len(sys.argv) > 2 else default_anim

    viewer = XpbdKeyframeViewer(person_file, anim_file)
    plt.show()
