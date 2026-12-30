"""Which neighboring layers may convect, and which are unstable.

Arrays run top to bottom. Two rules apply to a pair of layers:
  lower layer unsaturated: dry pair, unstable if the lower parcel is lighter (larger
      T/M) than the upper one at their midpoint pressure;
  both layers saturated with q < q_crit: moist pair, unstable if the temperature jump
      exceeds the discrete moist adiabat.
An unsaturated layer above a saturated one is never adjusted.
"""
import numpy as np

from .gas import R

SATURATED = 1 - 1e-9  # relative tolerance on q_sat


def _midpoint_parcels(temperature, pressure, vapor, gas):
    """T/M of the upper and lower layer of each pair, moved to the midpoint pressure."""
    weight = gas.mean_molar_weight(vapor)
    kappa = (R / weight) / gas.heat_capacity(vapor)
    p_mid = (pressure[:-1] + pressure[1:]) / 2
    upper = temperature[:-1] * (p_mid / pressure[:-1]) ** kappa[:-1] / weight[:-1]
    lower = temperature[1:] * (p_mid / pressure[1:]) ** kappa[1:] / weight[1:]
    return upper, lower


def dry_instability(temperature, pressure, vapor, gas):
    """True where the lower parcel is lighter, whether or not the pair may convect."""
    upper, lower = _midpoint_parcels(temperature, pressure, vapor, gas)
    return lower > upper + 1e-10 * np.maximum(upper, lower)


def dry_excess(temperature, pressure, vapor, gas):
    """Neutral minus actual temperature of the upper layer, K; positive if unstable."""
    upper, lower = _midpoint_parcels(temperature, pressure, vapor, gas)
    return temperature[:-1] * (lower / upper - 1)


def pair_constraints(temperature, pressure, vapor, gas):
    """Return dry and moist eligibility of each pair and its moist-adiabatic jump, K."""
    gradient, qs, q_crit = gas.moist_gradient(temperature, pressure)
    dT_dP = temperature * gradient / pressure
    target = (pressure[1:] - pressure[:-1]) * ((dT_dP[:-1] + dT_dP[1:]) / 2)
    saturated = vapor >= qs * SATURATED
    allowed = saturated & (vapor < q_crit)
    return ~saturated[1:], allowed[:-1] & allowed[1:], target


def instability(temperature, pressure, vapor, gas, moist_tolerance=1e-7):
    """Return masks of dry-unstable and moist-unstable pairs.

    moist_tolerance (K) is how far past the moist adiabat a pair still counts as stable.
    """
    dry = dry_instability(temperature, pressure, vapor, gas)
    dry_allowed, moist_allowed, target = pair_constraints(temperature, pressure, vapor, gas)
    moist = (np.diff(temperature) > target + moist_tolerance) & moist_allowed
    return dry & dry_allowed, moist
