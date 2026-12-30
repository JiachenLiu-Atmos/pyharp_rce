# Equilibrium of a 270 bar steam atmosphere

Temperature profiles of a pure H2O atmosphere around 3400, 4400 and 7000 K blackbody stars
(M3, K5, F1) at an outgoing thermal flux of 10,000 W/m², on the 60 pressure levels of
[Selsis et al. (2023)](https://doi.org/10.5281/zenodo.6877001).

```bash
python build_opacity.py --data-dir DATA --opacity-dir opacity
python solve_steam.py --archive Archive_Cool_Runaway.zip --opacity-dir opacity
```

The spectra need [Pyharp](https://github.com/chengcli/pyharp), `xarray`, `netCDF4` and
`pyyaml`. Each star takes about two minutes and one thread.

- `build_opacity.py` makes the two tables (about 130 MB together, not in this repository).
  Its docstring lists the line lists and continuum file that `DATA` must hold.
- `lw.yaml` and `sw.yaml` are the Pyharp bands: 1 cm⁻¹ spacing, up to 30,000 and
  35,714 cm⁻¹, with Rayleigh scattering in both.
- `solve_steam.py` starts from the published profile. Heat capacities are 2500, 2500 and
  2600 J/kg/K.
- `results/` holds the solutions.

| | M3 | K5 | F1 |
|---|---:|---:|---:|
| Temperature at 270 bar (K) | 1715.32 | 1873.20 | 2053.49 |
| Bond albedo | 0.024 | 0.082 | 0.296 |
