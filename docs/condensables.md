# Condensables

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
