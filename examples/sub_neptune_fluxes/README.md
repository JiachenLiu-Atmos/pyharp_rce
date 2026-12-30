# Fluxes on two fixed sub-Neptune profiles

Thermal and stellar fluxes of Pyharp on records 51 and 106 (from zero) of
`mstar_10bar_zenodo.nc` from [Innes et al. (2023)](https://doi.org/10.5281/zenodo.8071023),
compared with the archived SOCRATES fluxes. Temperature and water are held fixed: this is a
radiation comparison, not an equilibrium calculation.

```bash
python build_opacity.py --archive mstar_10bar_zenodo.nc --data-dir DATA
python fluxes.py --archive mstar_10bar_zenodo.nc --phoenix-dir PHOENIX
```

Both scripts need [Pyharp](https://github.com/chengcli/pyharp) and `netCDF4`, and
`build_opacity.py` also needs `hitran-api`. There is no YAML file: `fluxes.py` passes the
optical depths directly to Pyharp's Toon solver.

- `build_opacity.py` writes one optical-depth file per column (about 80 MB together, not in
  this repository). Its docstring lists the files that `DATA` must hold.
- `PHOENIX` holds `WAVE_PHOENIX-ACES-AGSS-COND-2011.fits` and
  `lte03500-5.00-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits` from the
  [HiRes library](https://ftp.gwdg.de/pub/misc/phoenix/HiResFITS/) of Husser et al. (2013).
- `column.py` reads the archive and the stellar spectrum.
- `results/` holds the Pyharp fluxes.

| Surface temperature | 399.47 K | 553.89 K |
|---|---:|---:|
| Outgoing thermal flux, Pyharp / SOCRATES (W/m²) | 18.91 / 19.19 | 26.01 / 26.42 |
| Absorbed stellar flux, Pyharp / SOCRATES (W/m²) | 19.31 / 19.19 | 26.58 / 26.42 |
