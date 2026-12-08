import xpbd_env
import numpy as np

env = xpbd_env.WalkerEnv()
obs, reward, terminated, truncated = env.reset()
print("Initial obs shape:", len(obs), obs)

for i in range(10):
    action = np.random.uniform(-1.0, 1.0, size=(6,)).tolist()
    obs, reward, terminated, truncated = env.step(action)
    print(f"Step {i}: reward={reward:.3f}, terminated={terminated}, truncated={truncated}")
