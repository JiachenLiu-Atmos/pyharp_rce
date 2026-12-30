# pyharp-rce

One-dimensional radiative-convective equilibrium for a background gas with one
condensable species. The package holds the convective adjustment, the Newton solver and
the time integration. You supply the radiation as a function, for example from
[Pyharp](https://github.com/chengcli/pyharp), or run Pyharp directly from an input file.

## Install

```bash
pip install git+https://github.com/JiachenLiu-Atmos/pyharp_rce.git
```

The package itself needs only NumPy and SciPy. To compute spectra from an input file, also
install [Pyharp](https://github.com/chengcli/pyharp), `pyyaml` and `netCDF4`.

## Run from an input file

```bash
pyharp-rce case.yaml -o output
```

The input file sets the experiment: gravity, pressure levels, gas, star and opacity tables.

```yaml
gravity: 10.0                                      # m/s2
pressure: {bottom: 1.0e5, top: 1.0, levels: 100}   # Pa; or a csv file
start: {surface: 285, minimum: 185}                # K; dry adiabat with a floor

gas:
  background: {CO2: 1}                 # mole fractions
  cp: 820                              # J/kg/K
  # condensable: WATER                 # optional, with the cap below
  # max_vapor_mole_fraction: 0.01

star:
  spectrum: 5772                       # blackbody temperature, K; or a file
  flux: 1367                           # W/m2, normal to the beam
  zenith_cosine: 0.5                   # or global-mean
  day_fraction: 0.5
surface_albedo: 0.2

# target_olr: 250                      # optional: adjust the stellar flux to reach this
# solver: {method: direct, accelerate: true}   # optional: any option of solve

bands:                                 # cm-1; wavenumbers must be in the table
- {source: thermal, range: [1, 4000], spacing: 1, opacities: [line, rayleigh]}
- {source: star, range: [1, 15000], spacing: 1, opacities: [line, rayleigh]}

opacities:                             # Pyharp options
  line: {type: molecule-line, data: [co2.nc], species: [CO2]}
  rayleigh: {type: rayleigh, species: [CO2], nmom: 4}
```

The gas and the vapor can be your own, given by a few constants, and `type: grey` opacities
need no table. See the [documentation](docs/README.md) for
[every key](docs/input.md) and worked examples.

This writes `case.csv` (pressure, temperature, vapor) and `case_flux.csv` (thermal, stellar
and convective flux at the faces). File names are relative to the input file. `start` also
takes a csv file or points, `{pressure: [...], temperature: [...]}`. With `target_olr`, the
run repeats with a new stellar flux until the outgoing thermal flux matches.

Examples:

- [custom_gas](docs/custom_gas.md): your own gas and vapor with grey absorption; runs in
  seconds without any data.
- [custom_opacity](docs/custom_opacity.md): a condensable with its own opacity table and
  saturation curve.
- [co2_1bar](examples/co2_1bar): 1 bar CO2 under the Sun, after Ding & Wordsworth (2019).
- [steam_270bar](examples/steam_270bar): 270 bar steam with a given outgoing flux.
- [grey_atmosphere.py](examples/grey_atmosphere.py): your own radiation from Python.

## Use from Python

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

## Another condensable

```python
from pyharp_rce import METHANE_ICE, Condensable

gas = Gas(background_molar_weight=0.0023, cp_background=11000.0,
          condensable=METHANE_ICE, max_vapor_mole_fraction=0.04)

# or your own constants
vapor = Condensable(name, molar_weight, latent_heat, cp_vapor, t_ref, p_ref,
                    latent_heat_slope=0.0)
# or a saturation curve (K, Pa), which also sets the latent heat
vapor = Condensable.from_curve(name, molar_weight, cp_vapor, temperature, pressure)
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
- Each layer is saturated on its own unless `cold_trap=True` (`cold_trap: true` in the input
  file), which keeps the vapor no higher than in any layer below.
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
