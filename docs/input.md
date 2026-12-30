# Input file

```bash
pyharp-rce case.yaml -o output
```

File names are relative to the input file. Misspelled keys at the top level, under `gas`
and under `condensable` are errors.

| Key | Meaning |
|---|---|
| `gravity` | m/s² |
| `pressure` | `{bottom, top, levels}` in Pa, evenly spaced in log(p), or a csv file with a header line, bottom first |
| `start` | `{surface, minimum}` in K: dry adiabat with a floor; or points `{pressure: [...], temperature: [...]}`; or a csv file (Pa, K, one header line), bottom first, such as the output of another run |
| `gas` | see below |
| `star` | `spectrum`: blackbody temperature in K or `{file, x}` with `x: wavelength_m` or `wavenumber_cm-1`; `flux`: W/m² normal to the beam; `zenith_cosine`: a number or `global-mean`; `day_fraction` |
| `surface_albedo` | for starlight, default 0 |
| `bands` | list of `{source, range, spacing, opacities}`; `source` is `thermal` or `star`, `range` and `spacing` in cm⁻¹ |
| `opacities` | see below |
| `radiative_transfer` | `{solver: toon or disort, streams: 4}` |
| `target_olr`, `olr_tolerance` | W/m²; repeat with a new stellar flux until the outgoing thermal flux matches (default tolerance 1) |
| `solver` | any option of `pyharp_rce.solve`, for example `{method: direct, accelerate: true}` |

## Gas

```yaml
gas:
  background: {H2: 0.85, He: 0.15}   # mole fractions, adding up to 1
  cp: 12500                          # J/kg/K, of the whole background
  max_vapor_mole_fraction: 0.01      # vapor in layers too warm to be saturated
  condensable: WATER
  cold_trap: true                    # default false
```

The background can have any names. The molar weight comes from the formula; for a name that
is not one, or an element the package does not know, give it in kg/mol:

```yaml
  background: {air: 1}
  molar_weight: {air: 0.02896}
```

The vapor of each layer is at saturation, up to `max_vapor_mole_fraction`. Above the coldest
layers saturation rises again as the pressure falls, and so does the vapor. `cold_trap: true`
stops this: no layer holds a larger mole fraction than any layer below it.

Leave out `condensable` and `max_vapor_mole_fraction` for a dry gas. `condensable` is one of

1. a built-in name: `WATER`, `METHANE`, `METHANE_ICE`, `AMMONIA`, `AMMONIA_ICE`;
2. constants, with one known point of the saturation curve such as the boiling point:

    ```yaml
    condensable: {name: X, molar_weight: 0.020, cp_vapor: 1800,   # kg/mol, J/kg/K
                  latent_heat: 2.0e6, t_ref: 280, p_ref: 1500}    # J/kg, K, Pa
    ```

    The latent heat alone gives only the slope of the saturation curve, so the point is
    needed too. `latent_heat_slope` (J/kg/K) lets the latent heat fall linearly with
    temperature from `t_ref`; the default is 0.

3. a saturation curve, from a csv file (K, Pa, one header line) or lists:

    ```yaml
    condensable: {name: X, molar_weight: 0.020, cp_vapor: 1800, saturation: curve.csv}
    # or  saturation: {temperature: [250, 280, 310], pressure: [180, 1500, 8900]}
    ```

    Do not give a latent heat here: it follows from the slope of the curve by
    Clausius-Clapeyron. The run fits a latent heat that is linear in temperature and prints
    the largest error of the fit. If it is large, give only the temperatures you need.

## Opacities

Each entry has a name, used in `bands`, and the options of a Pyharp opacity:

```yaml
opacities:
  line: {type: molecule-line, data: [table.nc], species: [CO2]}
  rayleigh: {type: rayleigh, species: [CO2], nmom: 4}
  simple: {type: grey, species: [X], kappa: 1.0e-3}   # m2 per kg of X
```

- `species` are names from `background` or the condensable's `name`.
- `grey` needs no table: `species` absorbs with one `kappa` at all wavenumbers of the band,
  temperatures and pressures. Use one entry for the thermal band and another for the star.
- Tables must hold the wavenumbers of the band. Outside their temperatures and pressures
  Pyharp uses the value at the end of the table.
- The condensable absorbs only where one of its opacities is listed.

## Output

`case.csv`: pressure, temperature, vapor mass fraction. `case_flux.csv`: thermal, stellar
and convective flux at the layer faces. The last printed line says whether the run
converged; the command fails if it did not.
