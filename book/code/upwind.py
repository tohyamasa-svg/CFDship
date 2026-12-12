import numpy as np

nx, c, cfl = 200, 1.0, 0.5
dx = 1.0 / nx
dt = cfl * dx / c
x = np.linspace(0, 1, nx, endpoint=False)
u = np.exp(-200 * (x - 0.3) ** 2)

for n in range(int(0.3 / dt)):
    u = u - cfl * (u - np.roll(u, 1))  # 周期境界
