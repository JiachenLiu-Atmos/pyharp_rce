# pyharp-rce

One-dimensional radiative-convective equilibrium for a background gas with one
condensable species. The package holds the convective adjustment, the Newton solver and
the time integration. You supply the radiation as a function, for example from
[Pyharp](https://github.com/chengcli/pyharp); the package itself needs only NumPy and SciPy.

## Install

```bash
pip install git+https://github.com/JiachenLiu-Atmos/pyharp_rce.git
```

## Use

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

Examples:

- [grey_atmosphere.py](examples/grey_atmosphere.py): a complete case without other packages.
- [steam_270bar](examples/steam_270bar): equilibrium of a steam atmosphere with Pyharp.

- `method="newton"` (default) solves for the whole column at once, then checks the result
  with one radiative step and convective adjustment. If the check fails, it continues with
  time integration. `method="direct"` only integrates in time.
- `radiation` returns the flux through the lower boundary first. At equilibrium the flux at
  the top matches it.
- Faces lie midway between layers, with the end faces on the end layers
  (`pyharp_rce.solver.faces`). Pass `face_pressure` for another grid.
- `method="direct", max_steps=0` only evaluates a given profile.
- `adjust_column` applies the convective adjustment alone. **Its arrays run top to bottom.**

Always check `result.converged`.

## Another condensable

```python
from pyharp_rce import METHANE_ICE, Condensable

gas = Gas(background_molar_weight=0.0023, cp_background=11000.0,
          condensable=METHANE_ICE, max_vapor_mole_fraction=0.04)

# or your own constants
vapor = Condensable(name, molar_weight, latent_heat, cp_vapor, t_ref, p_ref,
                    latent_heat_slope=0.0)
```

The saturation pressure follows Clausius-Clapeyron from `(t_ref, p_ref)` with a latent heat
that is linear in temperature. The package includes:

| | Condensed phase | Checked range (K) | Vapor pressure error |
|---|---|---|---|
| `WATER` | liquid | 273-373 | 1% |
| `METHANE` | liquid | 91-116 | 5% |
| `METHANE_ICE` | ice | 60-90 | 4% |
| `AMMONIA` | liquid | 196-256 | 5% |
| `AMMONIA_ICE` | ice | 120-195 | 2% |

Liquids are compared with the [NIST Chemistry WebBook](https://webbook.nist.gov/chemistry/fluid/)
and ices with the sublimation pressures of
[Fray & Schmitt (2009)](https://doi.org/10.1016/j.pss.2009.09.011). A run uses one condensed
phase at all temperatures, so choose the one that holds at the cloud base. Ammonia here
condenses as pure ammonia: ammonium hydrosulfide and ammonia-water solutions are not
included.

## What the model assumes

- Vapor is diagnosed: saturated, up to `max_vapor_mole_fraction` (below 1). There is no
  condensate, and rediagnosing the vapor releases no latent heat. Latent heat enters only
  through the moist adiabat.
- Unstable neighbors are merged into blocks that conserve sensible heat. Unsaturated layers
  follow the dry adiabat and saturated layers the moist adiabat. A saturated layer above an
  unsaturated one is adjusted as a dry pair; an unsaturated layer above a saturated one is
  not adjusted.
- If the vapor is heavier than the background, moist convection stops above the critical
  vapor mass fraction.
- Pressure and layer mass are fixed. The surface has no temperature of its own.
- For dry, pure vapor, give the background the molar weight and heat capacity of the vapor
  and set `max_vapor_mole_fraction=1 - 1e-8`.

Newton iteration may not converge when layers switch between saturated and unsaturated.
The time integration that follows can then take many steps.

A column can have more than one stable equilibrium, usually with the cloud base in a
different layer. The result then depends on the starting profile, so try several starts
when the cloud base matters.
## Test

From a clone of the repository:

```bash
pip install ".[test]"
pytest
```

## License

MIT, see [LICENSE](LICENSE).
