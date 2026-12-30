# 1 bar CO2 atmosphere

Equilibrium of a CO2 atmosphere under the Sun, the case of
[Ding & Wordsworth (2019)](https://doi.org/10.3847/1538-4357/ab204f).

```bash
cd examples/co2_1bar
python build_opacity.py --hitran-dir hitran --opacity-dir opacity
pyharp-rce co2.yaml co2_wings.yaml -o output
```

- [co2.yaml](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/co2_1bar/co2.yaml) cuts the CO2 lines 25 cm⁻¹ from their centers. [co2_wings.yaml](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/co2_1bar/co2_wings.yaml) uses
  sub-Lorentzian wings out to 500 cm⁻¹.
- [build_opacity.py](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/co2_1bar/build_opacity.py) makes both tables (not in this repository) in about two minutes.
  Pyharp downloads the HITRAN files it does not find.
- Put the Kurucz (1995) solar spectrum in `opacity/kurucz_95`: the file of that name
  distributed with the SOCRATES radiation code, with wavelength in m and flux in W/m³.
- [results/](https://github.com/JiachenLiu-Atmos/pyharp_rce/tree/main/examples/co2_1bar/results) holds the output.

## Result

![Temperature and fluxes of the CO2 column](figures/co2_1bar.png)

| | `co2.yaml` | `co2_wings.yaml` |
|---|---:|---:|
| Surface temperature (K) | 302.34 | 305.70 |
| Outgoing thermal flux (W/m²) | 256.28 | 256.37 |
