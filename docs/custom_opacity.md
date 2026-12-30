# A condensable with its own opacity

A species that is not built in, here TiO in a hot H2-He column, with a table of its
absorption and a saturation curve. Input:
[case.yaml](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/custom_opacity/case.yaml).

**The table and the curve are invented. They are not TiO data and the result says nothing
about real TiO.** They show where your own data go.

```bash
cd examples/custom_opacity
python make_table.py          # writes made_up.nc
pyharp-rce case.yaml -o output
```

## What to replace

1. **Opacity table.** [make_table.py](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/custom_opacity/make_table.py) shows the
   netCDF layout: cross sections `sigma_line_tio` (the species name in lower case) against
   wavenumber, pressure and temperature. Real cross sections can be computed from an
   [ExoMol](https://www.exomol.com) line list, for example with
   [PyExoCross](https://github.com/ExoMol/PyExoCross).
2. **Saturation curve.** [saturation.csv](https://github.com/JiachenLiu-Atmos/pyharp_rce/blob/main/examples/custom_opacity/saturation.csv) lists
   temperature (K) and vapor pressure (Pa). The latent heat follows from it.
3. **Background absorption.** The example uses a grey H2. A real case needs tables for the
   other absorbers too.

```yaml
gas:
  condensable: {name: TiO, molar_weight: 0.0638664, cp_vapor: 600, saturation: saturation.csv}
opacities:
  tio: {type: molecule-line, data: [made_up.nc], species: [TiO]}
```

## Result

![Temperature and vapor](figures/custom_opacity.png)

The vapor condenses above about 5000 Pa and falls to its lowest abundance near 900 Pa;
`cold_trap` keeps that value above. It absorbs starlight, which lowers the bottom temperature
from 2222 K (without its absorption) to 1988 K.

Without `cold_trap` the vapor returns above the cold layer, absorbs starlight there and warms
the top from 1236 to 1303 K. The bottom temperature changes by only 0.5 K.

The model lets one vapor condense as itself. A condensate that forms by a reaction enters
only through the saturation curve you give.
