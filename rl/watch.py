import os
import glob
import time
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pygame
import numpy as np
from stable_baselines3 import PPO
from stable_baselines3.common.vec_env import DummyVecEnv, VecNormalize
from gym_wrapper import XpbdWalkerGym

WORKSPACE_DIR = os.environ.get("BUILD_WORKSPACE_DIRECTORY", ".")
MODELS_DIR = os.path.join(WORKSPACE_DIR, "rl", "models")
STATS_PATH = os.path.join(MODELS_DIR, "vec_normalize.pkl")


WIDTH, HEIGHT = 1300, 700
SCALE = 150.0
RELOAD_INTERVAL = 10.0


def world_to_screen(x, y, cam_x=0.0):
    sx = int(WIDTH * 0.3 + (x - cam_x) * SCALE)
    sy = int(HEIGHT * 0.6 - y * SCALE)
    return sx, sy


def get_latest_checkpoint():
    checkpoints = sorted(glob.glob(os.path.join(MODELS_DIR, "*.zip")), key=os.path.getmtime)
    return checkpoints[-1] if checkpoints else None


def load_env_and_model(model_path, raw_vec_env):
    """Загружает модель и актуальную статистику нормализации."""
    if os.path.exists(STATS_PATH):
        vec_env = VecNormalize.load(STATS_PATH, raw_vec_env)
        vec_env.training = False
        vec_env.norm_reward = False
    else:
        vec_env = raw_vec_env

    model = PPO.load(model_path, env=vec_env, device="cpu")
    return model, vec_env


if __name__ == "__main__":
    base_env = XpbdWalkerGym()
    raw_vec_env = DummyVecEnv([lambda: base_env])
    vec_env = raw_vec_env

    model = None
    current_model_path = get_latest_checkpoint()

    if current_model_path:
        try:
            print(f"Загружаем модель: {current_model_path}")
            model, vec_env = load_env_and_model(current_model_path, raw_vec_env)
        except Exception as e:
            print(f"Не удалось загрузить модель: {e}")
            current_model_path = None
    else:
        print(f"Моделей пока нет в rl/models/. Ожидаем (проверка каждые {RELOAD_INTERVAL} с)...")

    last_check_time = time.time()

    pygame.init()
    screen = pygame.display.set_mode((WIDTH, HEIGHT))
    clock = pygame.time.Clock()

    obs = vec_env.reset()
    running = True
    paused = False
    follow_cam = False
    target_fps = 20
    cam_x = 0.0

    target_speed = 0.0
    target_height = 0.0

    while running:
        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                running = False
            elif event.type == pygame.KEYDOWN:
                if event.scancode == pygame.KSCAN_R:
                    obs = vec_env.reset()
                    base_env.set_target_speed(target_speed)
                    base_env.set_target_height(target_height)
                    if not follow_cam:
                        cam_x = 0.0
                elif event.key == pygame.K_SPACE:
                    paused = not paused
                elif event.scancode == pygame.KSCAN_C:
                    follow_cam = not follow_cam
                elif event.key in (pygame.K_EQUALS, pygame.K_PLUS, pygame.K_KP_PLUS):
                    target_fps = min(120, target_fps + 5)
                elif event.key in (pygame.K_MINUS, pygame.K_KP_MINUS):
                    target_fps = max(1, target_fps - 5)
                
                elif event.key in (pygame.K_a, pygame.K_LEFT):
                    target_speed = round(max(-1.0, target_speed - 1.0), 2)
                    base_env.set_target_speed(target_speed)
                elif event.key in (pygame.K_d, pygame.K_RIGHT):
                    target_speed = round(min(3.0, target_speed + 1.0), 2)
                    base_env.set_target_speed(target_speed)
                
                elif event.key in (pygame.K_w, pygame.K_UP):
                    target_height = round(min(1.0, target_height + 0.1), 2)
                    base_env.set_target_height(target_height)
                elif event.key in (pygame.K_s, pygame.K_DOWN):
                    target_height = round(max(0.5, target_height - 0.1), 2)
                    base_env.set_target_height(target_height)


        now = time.time()
        if now - last_check_time >= RELOAD_INTERVAL:
            last_check_time = now
            latest_path = get_latest_checkpoint()
            if latest_path and latest_path != current_model_path:
                try:
                    model, vec_env = load_env_and_model(latest_path, raw_vec_env)
                    current_model_path = latest_path
                    obs = vec_env.reset()
                    print(f"Загружена/обновлена модель и нормализация: {os.path.basename(current_model_path)}")
                except Exception:
                    pass


        if not paused:
            if model is not None:
                action, _ = model.predict(obs, deterministic=True)
            else:
                action = np.zeros((1, base_env.action_space.shape[0]), dtype=np.float32)

            obs, rewards, dones, infos = vec_env.step(action)

            if dones[0] and not follow_cam:
                cam_x = 0.0

        points, lines = base_env.env.get_render_data()

        if follow_cam and points:
            cam_x = points[-11][0]

        screen.fill((20, 22, 28))
        
        PERSON_LINE_COLORS = [
            (220, 220, 220),  # 0: позвоночник
            (220, 220, 220),  # 1: шея/голова
            
            (100, 255, 255),  # 2: Нога 1 — бедро
            (255, 100, 255),  # 3: Нога 2 — бедро
            (100, 255, 255),  # 4: Нога 1 — голень
            (255, 100, 255),  # 5: Нога 2 — голень
            
            (255, 165,   0),  # 6: Рука 1 — плечо
            ( 30, 200,  30),  # 7: Рука 2 — плечо
            (255, 165,   0),  # 8: Рука 1 — предплечье
            ( 30, 200,  30),  # 9: Рука 2 — предплечье
        ]
        
        for idx, (x1, y1, x2, y2) in enumerate(lines):
            p1 = world_to_screen(x1, y1, cam_x)
            p2 = world_to_screen(x2, y2, cam_x)
            if idx < len(PERSON_LINE_COLORS):
                color = PERSON_LINE_COLORS[idx]
                thickness = 7 if idx in (2, 3, 4, 5) else 4
            else:
                color = (80, 200, 120)  # Земля
                thickness = 3
            pygame.draw.line(screen, color, p1, p2, thickness)



        for x, y in points:
            px, py = world_to_screen(x, y, cam_x)
            pygame.draw.circle(screen, (235, 80, 80), (px, py), 4)

        model_name = os.path.basename(current_model_path) if current_model_path else "Ожидание модели..."
        cam_status = "ВКЛ" if follow_cam else "ВЫКЛ"
        pygame.display.set_caption(
           f"XPBD Walker [{model_name}] | Target Vy: {target_speed:.1f} m/s (A/D || arrows) | FPS: {target_fps} | Слежение (C): {cam_status}"
        )

        pygame.display.flip()
        clock.tick(target_fps)

    pygame.quit()
