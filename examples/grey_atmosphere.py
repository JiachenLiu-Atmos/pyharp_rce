"""Equilibrium of a grey N2 atmosphere with water vapor, heated from below by 240 W/m²."""
import numpy as np

from pyharp_rce import Gas, WATER, solve
from pyharp_rce.solver import faces

pressure = np.geomspace(1e5, 1e4, 12)
face = faces(pressure)
optical_depth = 8.0 * (face / face[0])**2
transmission = np.exp(-1.66 * (optical_depth[:-1] - optical_depth[1:]))


def radiation(temperature, vapor):
    source = 5.670374419e-8 * temperature**4
    n = len(source)
    up, down = np.empty(n + 1), np.zeros(n + 1)
    for k in range(n - 1, -1, -1):
        down[k] = down[k + 1] * transmission[k] + source[k] * (1 - transmission[k])
    up[0] = down[0] + 240.0
    for k in range(n):
        up[k + 1] = up[k] * transmission[k] + source[k] * (1 - transmission[k])
    return up - down


gas = Gas(background_molar_weight=0.0280134, cp_background=1040.0, condensable=WATER,
          max_vapor_mole_fraction=0.9)
result = solve(pressure, np.full(12, 250.0), radiation, gas, gravity=9.81, log=print)

print("converged:", result.converged)
print("  p (hPa)    T (K)    q (g/kg)")
for p, t, q in zip(result.pressure, result.temperature, result.vapor):
    print(f"{p / 100:9.1f} {t:8.2f} {1000 * q:11.4f}")
