# 270 bar steam atmosphere

Equilibrium of a pure H2O atmosphere around 3400, 4400 and 7000 K blackbody stars (M3, K5,
F1) that emits 10,000 W/m², the cases in Figure 1 of
[Selsis et al. (2023)](https://doi.org/10.5281/zenodo.6877001).

```bash
cd examples/steam_270bar
python build_opacity.py --data-dir DATA --opacity-dir opacity
pyharp-rce M3.yaml K5.yaml F1.yaml -o output
```

- [M3.yaml](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/steam_270bar/M3.yaml), [K5.yaml](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/steam_270bar/K5.yaml) and [F1.yaml](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/steam_270bar/F1.yaml) set the experiments. `target_olr` makes the run
  repeat with a new stellar flux until the outgoing thermal flux is within 1 W/m² of 10,000.
- [build_opacity.py](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/steam_270bar/build_opacity.py) makes the table (about 70 MB, not in this repository). It also needs
  `xarray`. Its docstring lists the line lists and continuum file that `DATA` must hold.
- The gas is set as a dry background because the column stays hotter than the boiling
  point. The run warns if that fails.
- [results/](https://github.com/JiachenLiu-Atmos/pyharp_rce/tree/main/examples/steam_270bar/results) holds the output.

## Result

![Temperature and fluxes of the steam columns](figures/steam_270bar.png)

| | M3 | K5 | F1 |
|---|---:|---:|---:|
| Temperature at 270 bar (K) | 1715.32 | 1873.20 | 2053.49 |
| Bond albedo | 0.024 | 0.082 | 0.296 |
| Mean incident flux (W/m²) | 10,246 | 10,889 | 14,198 |

Each star takes 3-4 minutes on one thread.
