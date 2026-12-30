"""Convective adjustment of a column at fixed pressure and layer mass.

adjust_column merges unstable neighbors into blocks and puts each block on its neutral
profile, conserving sum(mass * cp * T). It works in three stages: runs of unsaturated
layers (dry), runs of saturated layers (moist), and, if a dry pair is still unstable
because a saturated layer lies above an unsaturated one, blocks that mix both.
Latent heat enters only through the moist adiabat; rediagnosing the vapor after an
adjustment is not a heat source. Arrays run top to bottom.
"""
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

from .gas import R
from .stability import SATURATED, dry_instability, instability


def adjust_column(temperature, pressure, mass, gas, *, dry=True, moist=True,
                  heat_capacity=None, moist_tolerance=1e-7):
    """Return adjusted temperature, vapor mass fraction, and temperature changes (K).

    The changes have two rows, dry and moist. Changes of a mixed block go to the moist
    row in layers that end up saturated and to the dry row elsewhere, so only the sum of
    the two rows conserves heat. heat_capacity (J/kg/K per layer) defaults to the value
    of the input state and stays fixed during the adjustment.
    """
    t = np.array(temperature, dtype=float, copy=True)
    pressure, mass = np.asarray(pressure, dtype=float), np.asarray(mass, dtype=float)
    if (np.any(np.diff(pressure) <= 0) or np.any(mass <= 0) or np.any(t <= 0)
            or not np.all(np.isfinite(t))):
        raise ValueError("Invalid column: pressure must increase downward; mass and "
                         "temperature must be positive")
    q = gas.vapor(t, pressure)
    cp = gas.heat_capacity(q) if heat_capacity is None else np.asarray(heat_capacity)
    changes = np.zeros((2, len(t)))
    if dry:
        previous = t.copy()
        unsaturated = q < gas.saturation(t, pressure) * SATURATED
        edges = np.flatnonzero(np.diff(np.r_[False, unsaturated, False]))
        # Never merge dry blocks through a saturated layer.
        for start, stop in edges.reshape(-1, 2):
            if stop - start > 1:
                run = slice(start, stop)
                t[run] = dry_adjust(t[run], pressure[run], mass[run], q[run], cp[run], gas)
        changes[0] = t - previous
        q = gas.vapor(t, pressure)
    if moist:
        previous = t.copy()
        t, q = moist_adjust(t, pressure, mass, q, cp, gas, moist_tolerance)
        changes[1] = t - previous
    if dry and instability(t, pressure, q, gas, moist_tolerance)[0].any():
        previous = t.copy()
        t, q = mixed_adjust(t, pressure, mass, cp, gas, moist, moist_tolerance)
        saturated = q >= gas.saturation(t, pressure) * SATURATED
        changes[saturated.astype(int), np.arange(len(t))] += t - previous
    if not np.all(np.isfinite(t)):
        raise RuntimeError("Nonfinite adjusted state")
    return t, q, changes


# --- Dry blocks --------------------------------------------------------------------------

def dry_adjust(temperature, pressure, mass, vapor, cp, gas):
    """Merge unstable unsaturated neighbors into blocks of uniform composition.

    Each block follows one dry adiabat. After a merge, the enlarged block is checked
    against the block above, so N layers need at most N-1 merges and no iteration limit.
    """
    t, q = temperature.copy(), vapor.copy()
    heat = mass * cp * temperature  # original heat; block sums are always taken over it
    blocks = []                     # (start, stop), stop excluded
    for i in range(len(t)):
        blocks.append((i, i + 1))
        while len(blocks) > 1:
            (start, upper_stop), (lower_start, stop) = blocks[-2:]
            pair = [upper_stop - 1, lower_start]
            if not dry_instability(t[pair], pressure[pair], q[pair], gas)[0]:
                break
            m = mass[start:stop]
            mixed = np.sum(vapor[start:stop] * m) / m.sum()
            kappa = R / (gas.mean_molar_weight(mixed) * gas.heat_capacity(mixed))
            exner = (pressure[start:stop] / pressure[stop - 1]) ** kappa
            bottom = heat[start:stop].sum() / np.sum(m * cp[start:stop] * exner)
            t[start:stop] = bottom * exner
            q[start:stop] = mixed
            blocks[-2:] = [(start, stop)]
    return t


# --- Moist blocks ------------------------------------------------------------------------
# Inside a block every pair satisfies the same discrete neutral condition that
# stability.instability tests,
#     T[k+1] - T[k] = (p[k+1] - p[k]) * (f(T[k], p[k]) + f(T[k+1], p[k+1])) / 2,
# with f = dT/dP on the moist adiabat, so an adjusted block is not flagged again.

def neutral_profile(bottom_temperature, pressure, gas, iterations=50, tolerance=1e-12):
    """Discrete moist adiabat through `pressure` from its bottom temperature.

    Solved upward by fixed-point iteration, which converges in a few steps unless the
    pressure ratio of a pair exceeds about 2.
    """
    n = len(pressure)
    t = np.empty(n)
    t[-1] = bottom_temperature
    f_lower = gas.moist_slope(t[-1], pressure[-1])
    for k in range(n - 2, -1, -1):
        dp = pressure[k + 1] - pressure[k]
        guess = t[k + 1] - dp * f_lower
        for _ in range(iterations):
            f_upper = gas.moist_slope(guess, pressure[k])
            new = t[k + 1] - 0.5 * dp * (f_upper + f_lower)
            if abs(new - guess) < tolerance * max(1.0, abs(new)):
                guess = new
                break
            guess = new
        else:
            raise RuntimeError("neutral_profile: fixed point did not converge")
        t[k] = guess
        f_lower = gas.moist_slope(t[k], pressure[k])
    return t


def _solve_moist_block(t, pressure, capacity, start, stop, gas):
    """Put t[start:stop] on one moist adiabat with the same sum(capacity * T)."""
    p, c = pressure[start:stop], capacity[start:stop]
    target = float(np.sum(c * t[start:stop]))
    bottom = float(t[stop - 1])
    # Newton steps: along a moist adiabat T scales nearly with the bottom temperature.
    for _ in range(20):
        trial = neutral_profile(bottom, p, gas)
        step = (float(np.sum(c * trial)) - target) / float(np.sum(c * trial / bottom))
        bottom -= step
        if abs(step) < 1e-10:
            t[start:stop] = neutral_profile(bottom, p, gas)
            return
    _bracket_moist_block(t, pressure, capacity, start, stop, gas)


def _bracket_moist_block(t, pressure, capacity, start, stop, gas):
    """Same solution as _solve_moist_block by a bracketed root search."""
    p, c = pressure[start:stop], capacity[start:stop]
    target = float(np.sum(c * t[start:stop]))

    def residual(bottom):
        return float(np.sum(c * neutral_profile(bottom, p, gas))) - target

    centre = float(t[stop - 1])
    lo, hi = max(centre - 20.0, centre / 2), centre + 20.0
    r_lo, r_hi = residual(lo), residual(hi)
    for _ in range(30):
        if r_lo < 0 < r_hi:
            break
        if r_lo >= 0:
            lo = max(lo - 2 * (hi - lo), lo / 2)  # stay above 0 K
            r_lo = residual(lo)
        if r_hi <= 0:
            hi += 2 * (hi - lo)
            r_hi = residual(hi)
    else:
        raise RuntimeError("moist adjustment: could not bracket the bottom temperature")
    t[start:stop] = neutral_profile(brentq(residual, lo, hi, xtol=1e-10, rtol=1e-14), p, gas)


def moist_adjust(temperature, pressure, mass, vapor, cp, gas, moist_tolerance=1e-7,
                 max_passes=4):
    """Merge moist-unstable neighbors into blocks and rediagnose the vapor.

    Each pass judges the whole column, merges, and solves each changed block once. A
    region that keeps growing goes to _moist_sweep after max_passes.
    """
    t = np.array(temperature, dtype=float, copy=True)
    q = np.array(vapor, dtype=float, copy=True)
    capacity = mass * np.asarray(cp)
    blocks = [(i, i + 1) for i in range(len(t))]
    for _ in range(max_passes):
        _, wet = instability(t, pressure, q, gas, moist_tolerance)
        if not wet.any():
            return t, q
        blocks, changed = _merge(blocks, wet)
        for (start, stop), redo in zip(blocks, changed):
            if redo:
                _solve_moist_block(t, pressure, capacity, start, stop, gas)
        q = gas.vapor(t, pressure)
    return _moist_sweep(t, pressure, mass, q, cp, gas, moist_tolerance)


def _merge(blocks, unstable):
    """Join blocks across unstable pairs; flag blocks that must be solved again."""
    merged, changed = [], []
    for start, stop in blocks:
        inside = bool(unstable[start:stop - 1].any())
        if merged and unstable[start - 1]:
            merged[-1] = (merged[-1][0], stop)
            changed[-1] = True
        else:
            merged.append((start, stop))
            changed.append(inside)
    return merged, changed


def _moist_sweep(t, pressure, mass, q, cp, gas, moist_tolerance, max_passes=20):
    """Grow moist blocks one layer at a time from top to bottom."""
    capacity = mass * np.asarray(cp)
    for _ in range(max_passes):
        _, wet = instability(t, pressure, q, gas, moist_tolerance)
        if not wet.any():
            return t, q
        blocks = []
        for i in range(len(t)):
            blocks.append((i, i + 1))
            while len(blocks) > 1:
                (start, upper_stop), (lower_start, stop) = blocks[-2:]
                pair = [upper_stop - 1, lower_start]
                if not instability(t[pair], pressure[pair], q[pair], gas,
                                   moist_tolerance)[1][0]:
                    break
                _bracket_moist_block(t, pressure, capacity, start, stop, gas)
                q[start:stop] = gas.vapor(t, pressure)[start:stop]
                blocks[-2:] = [(start, stop)]
        q = gas.vapor(t, pressure)
    # Saturation or q_crit can keep flipping at block edges.
    return _moist_pairs(t, pressure, mass, q, cp, gas, moist_tolerance)


def _moist_pairs(t, pressure, mass, q, cp, gas, moist_tolerance):
    """Adjust the most unstable moist pair at a time; slow but robust."""
    for _ in range(4 * len(t)**2):
        _, wet = instability(t, pressure, q, gas, moist_tolerance)
        pairs = np.flatnonzero(wet)
        if len(pairs) == 0:
            return t, q
        i = int(pairs[np.argmax(np.diff(t)[pairs])])
        layers = [i, i + 1]
        p = pressure[layers]
        capacity = mass[layers] * cp[layers]

        def trial(transfer):
            new = t[layers] + np.array([transfer, -transfer]) / capacity
            target = (p[1] - p[0]) * np.mean(new * gas.moist_gradient(new, p)[0] / p)
            return new, new[1] - new[0] - target

        # Between no transfer (unstable) and equal temperatures (stable).
        lo, hi = 0., (t[i + 1] - t[i]) / np.sum(1 / capacity)
        for _ in range(48):
            transfer = (lo + hi) / 2
            if trial(transfer)[1] > 0:
                lo = transfer
            else:
                hi = transfer
        result, _ = trial(hi)
        if np.max(abs(result - t[layers])) < 1e-10:
            raise RuntimeError("Moist adjustment stalled")
        t[layers] = result
        q = gas.vapor(t, pressure)
    raise RuntimeError("Moist adjustment exceeded its iteration limit")


# --- Blocks with saturated layers above unsaturated ones ---------------------------------
# The pair at the boundary convects as a dry pair. Condensation during the lift is
# ignored, so the test can miss a weakly unstable pair. A heavy vapor needs no separate
# q_crit test there: its weight is in T/M.

def neutral_upper_temperature(lower, p_upper, p_lower, gas, moist=True):
    """Temperature at p_upper that is neutral to a layer at `lower` (K) and p_lower.

    The abundance cap of gas is that of the lower layer.
    """
    def unsaturated(t, p):
        return (gas.condensable.saturation_vapor_pressure(t)
                > gas.max_vapor_mole_fraction * p)

    def properties(t, p):
        q = gas.vapor(t, p)
        weight = gas.mean_molar_weight(q)
        return weight, R / weight / gas.heat_capacity(q)

    lower_unsaturated = unsaturated(lower, p_lower)
    if not lower_unsaturated and moist:
        try:
            return neutral_profile(lower, np.array([p_upper, p_lower]), gas)[0]
        except (RuntimeError, ValueError):
            half, below = (p_lower - p_upper) / 2, gas.moist_slope(lower, p_lower)
            return brentq(lambda t: t - lower + half * (gas.moist_slope(t, p_upper) + below),
                          0.02 * lower, lower, xtol=1e-12, rtol=1e-14)
    weight, kappa = properties(lower, p_lower)
    dry = float(lower * (p_upper / p_lower) ** kappa)
    if not lower_unsaturated or unsaturated(dry, p_upper):
        return dry

    # The upper layer is saturated: its own vapor sets its molar mass.
    p_mid = (p_upper + p_lower) / 2
    target = lower * (p_mid / p_lower) ** kappa / weight

    def excess(t):
        upper_weight, upper_kappa = properties(t, p_upper)
        return t * (p_mid / p_upper) ** upper_kappa / upper_weight - target

    # Heavy vapor: the root lies below the dry adiabat, on the branch with q < q_crit.
    # Light vapor: above it.
    here = excess(dry)
    if here == 0:
        return dry
    factor = 0.99 if here > 0 else 1.01
    edge = dry
    for _ in range(300):
        previous, edge = edge, edge * factor
        if (excess(edge) > 0) != (here > 0):
            return brentq(excess, previous, edge, xtol=1e-12, rtol=1e-14)
    raise RuntimeError("mixed block: no neutral upper temperature")


def _solve_mixed_block(t, pressure, capacity, start, stop, gas, moist, cap):
    """Make t[start:stop] neutral with unchanged heat; return a layer index to split at.

    Heavy vapor with q > q_crit just above the unsaturated layers makes the neutral
    profile jump as the bottom temperature changes. If the heat content falls in that
    gap, the two limiting profiles are blended. The boundary pair is then stable (its
    temperature lies between the two neutral values), and the block is split there.
    cap is the largest vapor mole fraction of the block; with a cold trap, that of the
    layer below it.
    """
    p, c = pressure[start:stop], capacity[start:stop]
    old = t[start:stop].copy()

    def profile(bottom):
        new = np.empty(stop - start)
        new[-1] = bottom
        local = replace(gas, max_vapor_mole_fraction=cap) if gas.cold_trap else gas
        for k in range(len(new) - 2, -1, -1):
            new[k] = neutral_upper_temperature(new[k + 1], p[k], p[k + 1], local, moist)
            if gas.cold_trap:
                x = gas.condensable.saturation_vapor_pressure(new[k + 1]) / p[k + 1]
                if x < local.max_vapor_mole_fraction:
                    local = replace(gas, max_vapor_mole_fraction=float(x))
        return new

    def residual(new):
        return float(np.sum(c * (new - old)))

    bottom = float(old[-1])
    for _ in range(12):
        trial = profile(bottom)
        step = residual(trial) / float(np.sum(c * trial)) * bottom
        if abs(step) < 1e-12 * bottom:
            # Spread the last rounding error (below 1e-9 K) evenly over the block.
            t[start:stop] = trial - residual(trial) / c.sum()
            return None
        bottom -= step

    # Bisect to the root or to the jump.
    low, high = float(old.min()), float(old.max())
    for _ in range(100):
        if residual(profile(low)) <= 0:
            break
        low *= 0.98
    for _ in range(100):
        if residual(profile(high)) >= 0:
            break
        high *= 1.02
    below, above = profile(low), profile(high)
    if residual(below) > 0 or residual(above) < 0:
        raise RuntimeError("mixed block: could not bracket the bottom temperature")
    while high - low > 1e-12 * high:
        middle = (low + high) / 2
        if middle in (low, high):
            break
        trial = profile(middle)
        if residual(trial) <= 0:
            low, below = middle, trial
        else:
            high, above = middle, trial
    r_low, r_high = residual(below), residual(above)
    share = -r_low / (r_high - r_low) if r_high > r_low else 0.
    t[start:stop] = (1 - share) * below + share * above
    jump = np.flatnonzero(above - below > 1e-6)
    return start + int(jump[-1]) + 1 if len(jump) else None


def mixed_adjust(temperature, pressure, mass, cp, gas, moist=True, moist_tolerance=1e-7):
    """Merge and solve blocks of any saturation until no eligible pair is unstable."""
    t = np.array(temperature, dtype=float, copy=True)
    capacity = mass * np.asarray(cp)
    n = len(t)
    blocks = [(i, i + 1) for i in range(n)]
    for _ in range(4 * n + 20):
        q = gas.vapor(t, pressure)
        dry, wet = instability(t, pressure, q, gas, moist_tolerance)
        unstable = dry | (wet & moist)
        if not unstable.any():
            return t, q
        merged, changed = _merge(blocks, unstable)
        blocks = []
        for (start, stop), redo in zip(merged, changed):
            cap = gas.max_vapor_mole_fraction
            if gas.cold_trap and stop < n:
                cap = float(gas.mole_fraction(q[stop]))
            split = (_solve_mixed_block(t, pressure, capacity, start, stop, gas, moist, cap)
                     if redo else None)
            blocks += [(start, stop)] if split is None else [(start, split), (split, stop)]
    raise RuntimeError("Mixed-block adjustment exceeded its iteration limit")
