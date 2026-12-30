# Use from Python

```python
import numpy as np
from pyharp_rce import Gas, WATER, solve

pressure = np.geomspace(1e5, 1e3, 40)      # Pa, bottom to top
temperature = np.full(40, 250.0)           # K, initial guess

gas = Gas(background_molar_weight=0.028, cp_background=1040.0,
          condensable=WATER, max_vapor_mole_fraction=0.01)

def radiation(temperature, vapor):
    """Net upward radiative flux (W/m²) at the 41 faces, bottom to top."""
    ...

result = solve(pressure, temperature, radiation, gas, gravity=9.81)
result.converged, result.temperature, result.convective_flux
```

- `method="newton"` (default) solves for the whole column at once, then checks the result
  with one radiative step and convective adjustment. If the check fails, it continues with
  time integration. `method="direct"` only integrates in time.
- `accelerate=True` gives every layer its own time step during the integration. In grey
  tests this took 100-500 steps where a common time step took thousands. The path is then
  not physical, and when several equilibria exist it may reach a different one.
- `radiation` returns the flux through the lower boundary first. At equilibrium the flux at
  the top matches it.
- Faces lie midway between layers, with the end faces on the end layers
  (`pyharp_rce.solver.faces`). Pass `face_pressure` for another grid.
- `method="direct", max_steps=0` only evaluates a given profile.
- `adjust_column` applies the convective adjustment alone. **Its arrays run top to bottom.**

Always check `result.converged`.

A complete script with its own grey radiation, without Pyharp:
[grey_atmosphere.py](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/grey_atmosphere.py).
