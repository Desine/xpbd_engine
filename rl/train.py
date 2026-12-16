import os
import shutil
import sys
import glob
from pathlib import Path
from gym_wrapper import XpbdVecEnv
from stable_baselines3 import PPO
from stable_baselines3.common.env_util import make_vec_env
from stable_baselines3.common.vec_env import SubprocVecEnv, VecNormalize, VecMonitor
from stable_baselines3.common.callbacks import BaseCallback, CheckpointCallback
import xpbd_env
import torch.nn as nn


RL_DIR = Path(__file__).resolve().parent
RUNFILES_ROOT = RL_DIR.parent

for p in (str(RL_DIR), str(RUNFILES_ROOT)):
    if p not in sys.path:
        sys.path.insert(0, p)

if "BUILD_WORKSPACE_DIRECTORY" in os.environ:
    os.chdir(os.environ["BUILD_WORKSPACE_DIRECTORY"])


class EnvStepsLoggerCallback(BaseCallback):
    def _get_action_sum(self) -> int:
        return self.num_timesteps // self.training_env.num_envs

    def _sync_steps(self) -> None:
        self.training_env.env_method("set_action_sum", self._get_action_sum())

    def _on_training_start(self) -> None:
        self.steps_per_action = self.training_env.env_method("get_steps_per_action")[0]
        self._sync_steps()

    def _on_step(self) -> bool:
        return True

    def _on_rollout_end(self) -> None:
        self.logger.record("time/action_sum", self._get_action_sum())
        self._sync_steps()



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
        print('Use: "bazel run //:training -- --new" to auto remove rl/models & rl/logs')

    os.makedirs("rl/models", exist_ok=True)
    os.makedirs("rl/logs", exist_ok=True)

    N_ENVS = 32
    STATS_PATH = "rl/models/vec_normalize.pkl"
    SAVE_FREQ = max(100_000 // N_ENVS, 1)

    # raw_env = make_vec_env(XpbdGym, n_envs=N_ENVS, vec_env_cls=SubprocVecEnv)

    raw_env = XpbdVecEnv(num_envs=N_ENVS, env_cls=xpbd_env.VecHumanEnv)
    # Или для новой модели:
    # raw_env = XpbdVecEnv(num_envs=N_ENVS, env_cls=xpbd_env.VecDogEnv)
    
    raw_env = VecMonitor(raw_env)


    checkpoints = sorted(glob.glob("rl/models/*.zip"), key=os.path.getmtime)


    if checkpoints and os.path.exists(STATS_PATH):
        latest_model = checkpoints[-1]
        print(f"Продолжаем обучение с чекпоинта: {latest_model}")
        
        gamma = 0.995
        
        vec_env = VecNormalize.load(STATS_PATH, raw_env)
        vec_env.gamma = gamma
        vec_env.training = True
        vec_env.norm_reward = True
        model = PPO.load(
            latest_model,
            env=vec_env,
            device="cpu",
            tensorboard_log="rl/logs/",
            custom_objects={
                "learning_rate": 1e-4,
                "ent_coef": 0.001,
                "n_steps": 1024,
                "batch_size": 4096,
                "gamma": gamma,
                "gae_lambda": 0.95,
                "clip_range": 0.2,
                "n_epochs": 5,
            },
        )
        reset_timesteps = False
        print(
            f"lr={model.learning_rate}, ent_coef={model.ent_coef}, "
            f"n_steps={model.n_steps}, batch_size={model.batch_size}, "
            f"gamma={model.gamma}"
        )
    else:
        print("Начинаем новое обучение с нормализацией...")
        
        gamma = 0.99
    
        vec_env = VecNormalize(
            raw_env,
            norm_obs=True,
            norm_reward=True,
            clip_obs=10.0,
            clip_reward=10.0,
            gamma=gamma,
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
            n_steps=512,
            batch_size=1024,
            n_epochs=10,
            learning_rate=3e-4,#linear_schedule(3e-4),
            gamma=gamma,
            gae_lambda=0.95,
            clip_range=0.2,
            ent_coef=0.003,
            max_grad_norm=0.5,
            policy_kwargs=dict(
                activation_fn=nn.SiLU,
                log_std_init=0.0,
                net_arch=dict(pi=[256, 256], vf=[256, 256]),
            )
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
        EnvStepsLoggerCallback(),
    ]


    try:
        model.learn(
            total_timesteps=10_000_000 if checkpoints else 10_000_000,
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
