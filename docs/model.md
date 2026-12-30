# What the model assumes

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
