import os
import glob
import time
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pygame
import numpy as np
import gymnasium as gym
from stable_baselines3 import PPO
from stable_baselines3.common.vec_env import DummyVecEnv, VecNormalize
from gym_wrapper import XpbdGym

WORKSPACE_DIR = os.environ.get("BUILD_WORKSPACE_DIRECTORY", ".")
MODELS_DIR = os.path.join(WORKSPACE_DIR, "rl", "models")
STATS_PATH = os.path.join(MODELS_DIR, "vec_normalize.pkl")

WIDTH, HEIGHT = 1400, 700
SCALE = 200.0
RELOAD_INTERVAL = 3.0
RENDER_FPS = 60
N_ENVS = 32


class InfiniteEpisodeWrapper(gym.Wrapper):
    def __init__(self, env):
        super().__init__(env)
        self.train_mode = True

    def set_mode(self, train_mode: bool, model=None):
        self.train_mode = train_mode
        if self.train_mode:
            steps = (model.num_timesteps // N_ENVS) if model is not None else 0
            self.env.set_action_sum(steps)
        else:
            self.env.set_action_sum(10**9)

    def step(self, action):
        obs, reward, terminated, truncated, info = self.env.step(action)
        if self.train_mode:
            return obs, reward, terminated, truncated, info
        else:
            return obs, reward, False, False, info



def world_to_screen(x, y, cam_x=0.0):
    sx = int(WIDTH * 0.3 + (x - cam_x) * SCALE)
    sy = int(HEIGHT * 0.6 - y * SCALE)
    return sx, sy


def get_latest_checkpoint():
    checkpoints = sorted(glob.glob(os.path.join(MODELS_DIR, "*.zip")), key=os.path.getmtime)
    return checkpoints[-1] if checkpoints else None


def load_env_and_model(model_path, raw_vec_env, vis_env):
    """Загружает модель, статистику нормализации и синхронизирует режим."""
    if os.path.exists(STATS_PATH):
        vec_env = VecNormalize.load(STATS_PATH, raw_vec_env)
        vec_env.training = False
        vec_env.norm_reward = False
    else:
        vec_env = raw_vec_env

    model = PPO.load(model_path, env=vec_env, device="cpu")
    vis_env.set_mode(vis_env.train_mode, model)
    return model, vec_env



if __name__ == "__main__":
    base_env = XpbdGym()
    sim_dt = base_env.env.get_action_dt()

    vis_env = InfiniteEpisodeWrapper(base_env)
    raw_vec_env = DummyVecEnv([lambda: vis_env])

    # Инициализируем vec_env по умолчанию, чтобы симуляция и окно работали без модели
    model = None
    vec_env = raw_vec_env
    current_model_path = get_latest_checkpoint()

    if current_model_path:
        try:
            print(f"Загружаем модель: {current_model_path}")
            model, vec_env = load_env_and_model(current_model_path, raw_vec_env, vis_env)
        except Exception as e:
            print(f"Не удалось загрузить модель: {e}")
            current_model_path = None
            vec_env = raw_vec_env
    else:
        print(f"Моделей пока нет в rl/models/. Ожидаем (проверка каждые {RELOAD_INTERVAL} с)...")

    last_check_time = time.time()

    pygame.init()
    pygame.joystick.init()
    joystick = None
    if pygame.joystick.get_count() > 0:
        joystick = pygame.joystick.Joystick(0)
        joystick.init()
        print(f"Подключен геймпад: {joystick.get_name()}")

    screen = pygame.display.set_mode((WIDTH, HEIGHT))
    clock = pygame.time.Clock()

    obs = vec_env.reset()
    running = True
    paused = False
    follow_cam = False
    apply_controls = False
    time_scale_pct = 100
    sim_accumulator = 0.0
    cam_x = 0.0
    
    control_axes = np.zeros(8, dtype=np.float32)
    AXIS_STEP = 0.5

    while running:
        real_dt = min(clock.tick(RENDER_FPS) / 1000.0, 0.1)

        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                running = False
            elif event.type == pygame.KEYDOWN:
                if event.scancode == pygame.KSCAN_R:
                    obs = vec_env.reset()
                    sim_accumulator = 0.0
                    if not follow_cam:
                        cam_x = 0.0
                elif event.key == pygame.K_TAB:
                    vis_env.set_mode(not vis_env.train_mode, model)
                    obs = vec_env.reset()

                elif event.key == pygame.K_SPACE:
                    paused = not paused
                    sim_accumulator = 0.0
                elif event.scancode == pygame.KSCAN_C:
                    follow_cam = not follow_cam
                elif event.key in (pygame.K_EQUALS, pygame.K_PLUS, pygame.K_KP_PLUS):
                    step = 5 if time_scale_pct < 50 else 25
                    time_scale_pct = min(500, time_scale_pct + step)
                elif event.key in (pygame.K_MINUS, pygame.K_KP_MINUS):
                    step = 5 if time_scale_pct <= 50 else 25
                    time_scale_pct = max(5, time_scale_pct - step)
                elif event.key == pygame.K_0:
                    time_scale_pct = 100
                elif event.key == pygame.K_BACKSPACE:
                    apply_controls = False
                    control_axes.fill(0.0)

                elif event.key in (pygame.K_a, pygame.K_LEFT):
                    control_axes[0] = round(max(-1.0, control_axes[0] - AXIS_STEP), 2)
                elif event.key in (pygame.K_d, pygame.K_RIGHT):
                    control_axes[0] = round(min(1.0, control_axes[0] + AXIS_STEP), 2)

                elif event.key in (pygame.K_w, pygame.K_UP):
                    control_axes[1] = round(min(1.0, control_axes[1] + AXIS_STEP), 2)
                elif event.key in (pygame.K_s, pygame.K_DOWN):
                    control_axes[1] = round(max(-1.0, control_axes[1] - AXIS_STEP), 2)

                elif event.key == pygame.K_j:
                    control_axes[2] = round(max(-1.0, control_axes[2] - AXIS_STEP), 2)
                elif event.key == pygame.K_l:
                    control_axes[2] = round(min(1.0, control_axes[2] + AXIS_STEP), 2)

                elif event.key == pygame.K_i:
                    control_axes[3] = round(min(1.0, control_axes[3] + AXIS_STEP), 2)
                elif event.key == pygame.K_k:
                    control_axes[3] = round(max(-1.0, control_axes[3] - AXIS_STEP), 2)

                elif event.key == pygame.K_q:
                    control_axes[4] = round(max(-1.0, control_axes[4] - AXIS_STEP), 2)
                elif event.key == pygame.K_e:
                    control_axes[4] = round(min(1.0, control_axes[4] + AXIS_STEP), 2)

                elif event.key == pygame.K_u:
                    control_axes[5] = round(max(-1.0, control_axes[5] - AXIS_STEP), 2)
                elif event.key == pygame.K_o:
                    control_axes[5] = round(min(1.0, control_axes[5] + AXIS_STEP), 2)

        if joystick is not None:
            num_axes = min(joystick.get_numaxes(), 8)
            for i in range(num_axes):
                val = joystick.get_axis(i)
                if i in (1, 3):
                    val = -val
                control_axes[i] = val if abs(val) > 0.08 else 0.0

        if np.any(control_axes != 0):
            apply_controls = True
            
        if apply_controls:
            base_env.set_control_axes(control_axes)


        now = time.time()
        if now - last_check_time >= RELOAD_INTERVAL:
            last_check_time = now
            latest_path = get_latest_checkpoint()
            if latest_path and latest_path != current_model_path:
                try:
                    model, vec_env = load_env_and_model(latest_path, raw_vec_env, vis_env)                    
                    current_model_path = latest_path
                    obs = vec_env.reset()
                    sim_accumulator = 0.0
                    print(f"Загружена/обновлена модель: {os.path.basename(current_model_path)}")
                except Exception as e:
                    print(f"Ошибка при обновлении модели: {e}")

        if not paused:
            sim_accumulator += real_dt * (time_scale_pct / 100.0)
            steps_this_frame = 0
            while sim_accumulator >= sim_dt and steps_this_frame < 10:
                if model is not None:
                    action, _ = model.predict(obs, deterministic=True)
                else:
                    action = np.zeros((1, base_env.action_space.shape[0]), dtype=np.float32)

                obs, rewards, dones, infos = vec_env.step(action)
                sim_accumulator -= sim_dt
                steps_this_frame += 1

                if dones[0] and not follow_cam:
                    cam_x = 0.0

        points, lines = base_env.env.get_render_data()

        if follow_cam and points:
            cam_x = points[-9][0]

        screen.fill((20, 22, 28))

        LINE_COLORS = [
            (220, 220, 220),  # 0: pelvis - shoulder
            (220, 220, 220),  # 1: shoulder - head
            (100, 255, 255),  # 2: Нога 1 — pelvis - knee
            (255, 100, 255),  # 3: Нога 2 — pelvis - knee
            (100, 255, 255),  # 4: Нога 1 — knee - toes
            (255, 100, 255),  # 5: Нога 2 — knee - toes
            (255, 165,   0),  # 6: Рука 1 — shoulder - elbow
            ( 30, 200,  30),  # 7: Рука 2 — shoulder - elbow
            (255, 165,   0),  # 8: Рука 1 — elbow - hand
            ( 30, 200,  30),  # 9: Рука 2 — elbow - hand
        ]

        for idx, (x1, y1, x2, y2) in enumerate(lines):
            p1 = world_to_screen(x1, y1, cam_x)
            p2 = world_to_screen(x2, y2, cam_x)
            if idx < len(LINE_COLORS):
                color = LINE_COLORS[idx]
                thickness = 7 if idx in (2, 3, 4, 5) else 4
            else:
                color = (80, 200, 120)
                thickness = 3
            pygame.draw.line(screen, color, p1, p2, thickness)

        for x, y in points:
            px, py = world_to_screen(x, y, cam_x)
            pygame.draw.circle(screen, (235, 80, 80), (px, py), 4)

        model_name = os.path.basename(current_model_path) if current_model_path else "Ожидание модели..."
        cam_status = "ВКЛ" if follow_cam else "ВЫКЛ"
        pause_str = " [ПАУЗА]" if paused else ""
        axes_str = f"[{control_axes[0]:+.1f}, {control_axes[1]:+.1f}, {control_axes[2]:+.1f}, {control_axes[3]:+.1f}]"
        mode_str = "TRAIN" if vis_env.train_mode else "FREE"
        pygame.display.set_caption(
            f"XPBD [{model_name}] | Режим(Tab): {mode_str} | Axes: {axes_str} | Скорость: {time_scale_pct}% (+/-, 0=100%){pause_str} | Cam(C): {cam_status}"
        )

        pygame.display.flip()

    pygame.quit()
