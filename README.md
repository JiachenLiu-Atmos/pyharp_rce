# pyharp-rce

One-dimensional radiative-convective equilibrium for a background gas with one
condensable species. The package holds the convective adjustment, the Newton solver and
the time integration. You supply the radiation as a function, for example from
[Pyharp](https://github.com/chengcli/pyharp), or run Pyharp directly from an input file.

**Documentation and examples: <https://jiachenliu-atmos.github.io/pyharp_rce/>**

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

The input file sets the experiment: gravity, pressure levels, gas, star and opacities.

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

This writes `case.csv` (pressure, temperature, vapor) and `case_flux.csv` (thermal, stellar
and convective flux at the faces). See [every key](https://jiachenliu-atmos.github.io/pyharp_rce/input/), the
[use from Python](https://jiachenliu-atmos.github.io/pyharp_rce/python/) and [what the model assumes](https://jiachenliu-atmos.github.io/pyharp_rce/model/).

## Develop

From a clone of the repository:

```bash
pip install ".[test]"
pytest
```

The site is built from `docs/` and updated with every push to main. To see it locally:

```bash
pip install -r docs/requirements.txt
sphinx-build -b dirhtml docs site
python -m http.server --directory site
```

To add an example, make a folder in `examples/` with the input file and `results/`, write a
page in `docs/`, and list it twice in `docs/index.md`: in the table and in the `toctree`. `python docs/plot.py`
draws the figures.

## License

MIT, see [LICENSE](LICENSE).
