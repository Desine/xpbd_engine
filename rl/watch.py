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

# Настройки окна и камеры
WIDTH, HEIGHT = 1000, 1000
SCALE = 150.0  # Пикселей на 1 единицу координат движка
RELOAD_INTERVAL = 10.0  # Проверка новых чекпоинтов каждые 10 секунд
STATS_PATH = "rl/models/vec_normalize.pkl"


def world_to_screen(x, y, cam_x=0.0):
    sx = int(WIDTH * 0.3 + (x - cam_x) * SCALE)
    sy = int(HEIGHT * 0.6 - y * SCALE)
    return sx, sy


def get_latest_checkpoint():
    checkpoints = sorted(glob.glob("rl/models/*.zip"), key=os.path.getmtime)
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
    follow_cam = False  # Переключатель слежения (клавиша C)
    target_fps = 20
    cam_x = 0.0

    while running:
        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                running = False
            elif event.type == pygame.KEYDOWN:
                # Проверяем scancode, чтобы работало и на русской, и на английской раскладке
                if event.scancode == pygame.KSCAN_R:
                    obs = vec_env.reset()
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

        # Проверяем появление более свежего чекпоинта каждые RELOAD_INTERVAL секунд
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
                    # Файл может быть ещё в процессе записи, попробуем в следующий раз
                    pass

        keys = pygame.key.get_pressed()
        if keys[pygame.K_LEFT]:
            follow_cam = False
            cam_x -= 0.1
        if keys[pygame.K_RIGHT]:
            follow_cam = False
            cam_x += 0.1

        if not paused:
            if model is not None:
                action, _ = model.predict(obs, deterministic=True)
            else:
                action = np.zeros((1, base_env.action_space.shape[0]), dtype=np.float32)

            obs, rewards, dones, infos = vec_env.step(action)

            # DummyVecEnv автоматически вызывает reset при dones[0] == True
            if dones[0] and not follow_cam:
                cam_x = 0.0

        # Берем координаты напрямую из базового экземпляра среды
        points, lines = base_env.env.get_render_data()

        if follow_cam and points:
            cam_x = points[-11][0]

        screen.fill((20, 22, 28))
        
        PERSON_LINE_COLORS = [
            (220, 220, 220),  # 0: позвоночник (белый)
            (220, 220, 220),  # 1: шея/голова (белый)
            (100, 255, 255),  # 2: Нога 1 — бедро (голубой)
            (255, 100, 255),  # 3: Нога 2 — бедро (пурпурный)
            (100, 255, 255),  # 4: Нога 1 — голень (голубой)
            (255, 100, 255),  # 5: Нога 2 — голень (пурпурный)
            (255, 165,   0),  # 6: Рука 1 — плечо
            ( 50, 255,  50),  # 7: Рука 2 — плечо
            (255, 165,   0),  # 8: Рука 1 — предплечье
            ( 50, 255,  50),  # 9: Рука 2 — предплечье
        ]
        
        font = pygame.font.SysFont("Arial", 16)
        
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

            # Рисуем индекс линии в её центре
            mid_x = (p1[0] + p2[0]) // 2
            mid_y = (p1[1] + p2[1]) // 2
            label = font.render(str(idx), True, (255, 255, 0))
            screen.blit(label, (mid_x, mid_y))



        for x, y in points:
            px, py = world_to_screen(x, y, cam_x)
            pygame.draw.circle(screen, (235, 80, 80), (px, py), 4)

        model_name = os.path.basename(current_model_path) if current_model_path else "Ожидание модели..."
        cam_status = "ВКЛ" if follow_cam else "ВЫКЛ"
        pygame.display.set_caption(
            f"XPBD Walker [{model_name}] | FPS: {target_fps} | Слежение (C): {cam_status}"
        )
        pygame.display.flip()
        clock.tick(target_fps)

    pygame.quit()
