import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import gymnasium as gym
from gymnasium import spaces
import numpy as np
import xpbd_env


class XpbdGym(gym.Env):
    def __init__(self):
        super().__init__()
        self.env = xpbd_env.RLEnv()

        act_dim = self.env.get_action_dimension()
        self.action_space = gym.spaces.Box(
            low=-1.0, high=1.0, shape=(act_dim,), dtype=np.float32
        )

        obs_dim = self.env.get_observation_dimension()
        self.observation_space = spaces.Box(
            low=-np.inf, high=np.inf, shape=(obs_dim,), dtype=np.float32
        )
        
    def set_env_step(self, count: int):
        self.env.set_env_step(int(count))

    def set_control_axes(self, axes):
        """Принимает массив/список из 8 значений в диапазоне [-1.0, 1.0]."""
        padded = np.zeros(8, dtype=np.float32)
        arr = np.asarray(axes, dtype=np.float32).flatten()
        count = min(len(arr), 8)
        padded[:count] = np.clip(arr[:count], -1.0, 1.0)
        self.env.set_control_axes(padded.tolist())

    def reset(self, seed=None, options=None):
        super().reset(seed=seed)
        obs, reward, terminated, truncated = self.env.reset()
        return np.array(obs, dtype=np.float32), {}

    def step(self, action):
        clipped_action = np.clip(action, -1.0, 1.0)
        obs, reward, terminated, truncated = self.env.step(clipped_action.tolist())
        return (
            np.array(obs, dtype=np.float32),
            float(reward),
            bool(terminated),
            bool(truncated),
            {},
        )
