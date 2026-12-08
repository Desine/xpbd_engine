import os
import shutil
import sys
import glob
from pathlib import Path
import torch

RL_DIR = Path(__file__).resolve().parent
RUNFILES_ROOT = RL_DIR.parent

for p in (str(RL_DIR), str(RUNFILES_ROOT)):
    if p not in sys.path:
        sys.path.insert(0, p)

if "BUILD_WORKSPACE_DIRECTORY" in os.environ:
    os.chdir(os.environ["BUILD_WORKSPACE_DIRECTORY"])

import xpbd_env
from gym_wrapper import XpbdWalkerGym

from stable_baselines3 import PPO
from stable_baselines3.common.env_util import make_vec_env
from stable_baselines3.common.vec_env import SubprocVecEnv, VecNormalize
from stable_baselines3.common.callbacks import BaseCallback, CheckpointCallback


if "--new" in sys.argv:
  sys.argv.remove("--new")
  for folder in ("rl/models", "rl/logs"):
    shutil.rmtree(folder, ignore_errors=True)

    

class SaveVecNormalizeCallback(BaseCallback):
    def __init__(self, save_freq: int, save_path: str, verbose: int = 0):
        super().__init__(verbose)
        self.save_freq = save_freq
        self.save_path = save_path

    def _on_step(self) -> bool:
        if self.n_calls % self.save_freq == 0:
            vec_norm = self.model.get_vec_normalize_env()
            if vec_norm is not None:
                vec_norm.save(self.save_path)
                if self.verbose > 0:
                    print(f"Статистика VecNormalize сохранена в {self.save_path}")
        return True


if __name__ == "__main__":
    if "--new" not in sys.argv:
        print("Use: \"bazel run //:training -- --new\" to auto remove rl/models & rl/logs")
    
    os.makedirs("rl/models", exist_ok=True)
    os.makedirs("rl/logs", exist_ok=True)

    N_ENVS = 12
    STATS_PATH = "rl/models/vec_normalize.pkl"
    SAVE_FREQ = max(100_000 // N_ENVS, 1)

    raw_env = make_vec_env(XpbdWalkerGym, n_envs=N_ENVS, vec_env_cls=SubprocVecEnv)

    checkpoints = sorted(glob.glob("rl/models/*.zip"), key=os.path.getmtime)

    if checkpoints and os.path.exists(STATS_PATH):
        latest_model = checkpoints[-1]
        print(f"Продолжаем обучение с чекпоинта: {latest_model}")
        vec_env = VecNormalize.load(STATS_PATH, raw_env)
        vec_env.training = True
        vec_env.norm_reward = True
        model = PPO.load(
            latest_model,
            env=vec_env,
            device="cpu",
            tensorboard_log="rl/logs/",
        )
        reset_timesteps = False
    else:
        print("Начинаем новое обучение с нормализацией...")
        vec_env = VecNormalize(
            raw_env,
            norm_obs=True,
            norm_reward=True,
            clip_obs=10.0,
            clip_reward=10.0,
            gamma=0.99,
        )

        def linear_schedule(initial_value: float):
            def func(progress_remaining: float) -> float:
                return progress_remaining * initial_value
            return func
        
        model = PPO(
            "MlpPolicy",
            vec_env,
            verbose=1,
            device="cpu",
            tensorboard_log="rl/logs/",
            n_steps=1024,
            batch_size=1024,
            n_epochs=10,
            learning_rate=linear_schedule(3e-4),
            gamma=0.99,
            gae_lambda=0.95,
            clip_range=0.2,
            ent_coef=0.01,
            policy_kwargs=dict(
                log_std_init=-0.5,
                net_arch=dict(pi=[256, 256], vf=[256, 256]),
            ),
        )

        reset_timesteps = True

    callbacks = [
        CheckpointCallback(
            save_freq=SAVE_FREQ,
            save_path="rl/models/",
            name_prefix="walker_ppo",
        ),
        SaveVecNormalizeCallback(
            save_freq=SAVE_FREQ,
            save_path=STATS_PATH,
        ),
    ]

    try:
        model.learn(
            total_timesteps=2_000_000,
            callback=callbacks,
            reset_num_timesteps=reset_timesteps,
        )
        model.save("rl/models/walker_ppo_final")
        vec_env.save(STATS_PATH)
    except KeyboardInterrupt:
        print("\nОстановка пользователем. Сохраняем прогресс...")
        model.save("rl/models/walker_ppo_interrupted")
        vec_env.save(STATS_PATH)
        print("Модель и статистика нормализации сохранены.")
    finally:
        try:
            vec_env.close()
        except (EOFError, BrokenPipeError):
            pass

