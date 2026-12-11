import xpbd_env
import numpy as np

env = xpbd_env.RLEnv()
obs, reward, terminated, truncated = env.reset()
print("Initial obs shape:", len(obs))

axes = [0.5, -0.2, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
env.set_control_axes(axes)

for i in range(10):
    action = np.random.uniform(-1.0, 1.0, size=(env.get_action_dimension(),)).tolist()
    obs, reward, terminated, truncated = env.step(action)
    print(f"Step {i}: reward={reward:.3f}, terminated={terminated}, truncated={truncated}")
