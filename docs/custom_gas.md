# Your own gas and vapor

A background gas "gasA" and a vapor "vaporB" that exist only as numbers. Absorption is grey,
so no opacity table is needed. Input: [case.yaml](../examples/custom_gas/case.yaml).

```bash
cd examples/custom_gas
pyharp-rce case.yaml -o output
```

The gas needs a molar weight and a heat capacity. The vapor also needs a latent heat and one
point of its saturation curve:

```yaml
gas:
  background: {gasA: 1}
  molar_weight: {gasA: 0.030}
  cp: 1000
  max_vapor_mole_fraction: 0.03
  condensable: {name: vaporB, molar_weight: 0.020, cp_vapor: 1800,
                latent_heat: 2.0e6, t_ref: 280, p_ref: 1500}
```

Here `vaporB` absorbs 100 times more thermal radiation per kg than `gasA`:

```yaml
opacities:
  gas_a: {type: grey, species: [gasA], kappa: 1.0e-4}
  vapor_b: {type: grey, species: [vaporB], kappa: 1.0e-2}
```

## Result

![Temperature and vapor](figures/custom_gas.png)

The column emits the 250 W/m² it absorbs, and the lowest layer is at 303.5 K. Without
`vapor_b` in the thermal band it is at 285.6 K, so the vapor's absorption warms it by 18 K.

The vapor increases again in the upper layers. The model sets it to saturation at the local
temperature and pressure, up to the cap; there is no transport that would keep the upper
layers dry above a cold layer.
