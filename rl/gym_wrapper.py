import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from gymnasium import spaces
import gymnasium as gym
import numpy as np
from stable_baselines3.common.vec_env import VecEnv
import xpbd_env


class XpbdVecEnv(VecEnv):
    def __init__(self, num_envs: int, env_cls=xpbd_env.VecHumanEnv):
        self.vec_env = env_cls(num_envs)

        act_dim = self.vec_env.get_action_dimension()
        obs_dim = self.vec_env.get_observation_dimension()

        action_space = spaces.Box(
            low=-1.0, high=1.0, shape=(act_dim,), dtype=np.float32
        )
        observation_space = spaces.Box(
            low=-np.inf, high=np.inf, shape=(obs_dim,), dtype=np.float32
        )

        super().__init__(num_envs, observation_space, action_space)
        self._actions = None
        self._infos = [{} for _ in range(num_envs)]

    def reset(self):
        return self.vec_env.reset()

    def step_async(self, actions: np.ndarray) -> None:
        self._actions = np.ascontiguousarray(actions, dtype=np.float32)

    def step_wait(self):
        obs, rewards, terminated, truncated = self.vec_env.step(self._actions)
        dones = np.logical_or(terminated, truncated)

        for i in range(self.num_envs):
            if truncated[i] and not terminated[i]:
                self._infos[i] = {"TimeLimit.truncated": True}
            elif self._infos[i]:
                self._infos[i] = {}

        return obs, rewards, dones, self._infos

    def close(self) -> None:
        pass

    def get_attr(self, attr_name: str, indices=None):
        target_indices = self._get_indices(indices)
        return [getattr(self, attr_name) for _ in target_indices]

    def set_attr(self, attr_name: str, value, indices=None) -> None:
        setattr(self, attr_name, value)

    def env_method(self, method_name: str, *method_args, indices=None, **method_kwargs):
        method = getattr(self, method_name)
        return [method(*method_args, **method_kwargs)]

    def env_is_wrapped(self, wrapper_class, indices=None):
        target_indices = self._get_indices(indices)
        return [False for _ in target_indices]

    # Кастомные методы для управления средами
    def set_action_sum(self, count: int):
        self.vec_env.set_action_sum(int(count))
        
    def set_world_step(self, count: int):
        self.vec_env.set_world_step(int(count))
        
    def get_steps_per_action(self) -> int:
        return self.vec_env.get_steps_per_action()


    def set_control_axes(self, axes):
        padded = np.zeros(8, dtype=np.float32)
        arr = np.asarray(axes, dtype=np.float32).flatten()
        count = min(len(arr), 8)
        padded[:count] = np.clip(arr[:count], -1.0, 1.0)
        self.vec_env.set_control_axes(padded.tolist())



class XpbdGym(gym.Env):
    def __init__(self, env_cls=xpbd_env.HumanEnv):
        super().__init__()
        self.env = env_cls()

        act_dim = self.env.get_action_dimension()
        self.action_space = gym.spaces.Box(
            low=-1.0, high=1.0, shape=(act_dim,), dtype=np.float32
        )

        obs_dim = self.env.get_observation_dimension()
        self.observation_space = spaces.Box(
            low=-np.inf, high=np.inf, shape=(obs_dim,), dtype=np.float32
        )

    def set_action_sum(self, sum: int):
        self.env.set_action_sum(int(sum))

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
        obs, reward, terminated, truncated = self.env.step(action)
        return (
            obs,
            float(reward),
            bool(terminated),
            bool(truncated),
            {},
        )