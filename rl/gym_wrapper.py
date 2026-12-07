import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import gymnasium as gym
from gymnasium import spaces
import numpy as np
import xpbd_env


class XpbdWalkerGym(gym.Env):
    def __init__(self):
        super().__init__()
        self.env = xpbd_env.WalkerEnv()

        ACT_DIM = self.env.get_action_dimension()
        self.action_space = gym.spaces.Box(
            low=-1.0, high=1.0, shape=(ACT_DIM,), dtype=np.float32
        )

        OBS_DIM = self.env.get_observation_dimension()
        self.observation_space = spaces.Box(
            low=-np.inf, high=np.inf, shape=(OBS_DIM,), dtype=np.float32
        )
        
    
    def set_target_velocity_y(self, vy: float):
        vy_clamped = float(np.clip(vy, -1.5, 2.5))
        self.env.set_target_velocity(vy_clamped)

    def reset(self, seed=None, options=None):
        super().reset(seed=seed)
        obs, reward, fell, timeout = self.env.reset()
        return np.array(obs, dtype=np.float32), {}

    def step(self, action):
        obs, reward, fell, timeout = self.env.step(action.tolist())
        return (
            np.array(obs, dtype=np.float32),
            float(reward),
            bool(fell),
            bool(timeout),
            {},
        )
