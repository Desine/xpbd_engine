import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))

import gymnasium as gym
from gymnasium import spaces
import numpy as np
import xpbd_env

OBSERVATION_DIM = 18

class XpbdWalkerGym(gym.Env):
    def __init__(self):
        super().__init__()
        self.env = xpbd_env.WalkerEnv()

        # 4 сервопривода: сеть выдает значения от -1 до 1
        self.action_space = spaces.Box(
            low=-1.0, high=1.0, shape=(4,), dtype=np.float32
        )

        self.observation_space = spaces.Box(
            low=-np.inf, high=np.inf, shape=(OBSERVATION_DIM,), dtype=np.float32
        )

    def reset(self, seed=None, options=None):
        super().reset(seed=seed)
        obs, _, _, _ = self.env.reset()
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
