"""Newton iteration with Broyden updates for a whole radiative-convective column.

Arrays run bottom to top. The result is a candidate: solver.solve still tests it with
one radiative step and convective adjustment.
"""
import numpy as np

from .stability import dry_excess, pair_constraints


def predict(pressure, initial, flux_residual, gas, *, dry=True, moist=True, max_steps=100,
            tolerance=1e-8, jacobian_flux=None, log=None):
    """Return a candidate temperature, the number of steps, and its scaled residual (K).

    flux_residual(T) returns the net upward radiative flux minus that through the lower
    boundary, at every face above the bottom including the top (W/m²). A face without
    convection must have zero residual. At a convective face this condition is replaced
    by neutral stratification, and convection carries the remaining, upward flux.
    jacobian_flux(T) may supply a cheaper flux for the finite-difference Jacobian only.
    log(text) receives one line per step.
    """
    if max_steps < 0:
        raise ValueError("Newton iteration limit cannot be negative")
    p = np.asarray(pressure, dtype=float)
    weight = 0.2  # K per W/m², numerical scaling only

    def constraints(t):
        a, b, target = pair_constraints(t[::-1], p[::-1], gas.vapor(t, p)[::-1], gas)
        return a[::-1] & dry, b[::-1] & moist, target[::-1]

    def lapse(t, dry_pairs, target):
        parcel = dry_excess(t[::-1], p[::-1], gas.vapor(t, p)[::-1], gas)[::-1]
        return np.where(dry_pairs, parcel, t[:-1] - t[1:] - target)

    def evaluate(t):
        flux = flux_residual(t)
        if not np.all(np.isfinite(flux)):
            raise FloatingPointError("nonfinite Newton radiative flux")
        dry_pairs, moist_pairs, target = constraints(t)
        excess = lapse(t, dry_pairs, target)
        residual = weight * flux
        active = (dry_pairs | moist_pairs) & (excess > residual[:-1])
        faces = np.flatnonzero(active)
        # Aim infinitesimally to the stable side of dry neutrality.
        residual[faces] = excess[faces] + 1e-9
        kind = np.zeros(len(t), dtype=int)  # equation in use at each face
        kind[faces] = np.where(dry_pairs[faces], 1, 2)
        return flux, dry_pairs, excess, faces, residual, kind

    t = np.array(initial, dtype=float, copy=True)
    current = evaluate(t)
    jac = None
    best, best_score = t.copy(), np.inf
    relaxed = 0
    for step in range(max_steps + 1):
        flux, dry_pairs, excess, faces, residual, kind = current
        score = np.max(np.abs(residual))
        if log:
            log(f"Newton {step}: TOA minus bottom {flux[-1]:.6g} W/m², "
                f"scaled residual {score:.4g} K, convective faces {len(faces)}")
        if score < best_score:
            best, best_score = t.copy(), score
        if score < tolerance or step == max_steps:
            break
        fresh = jac is None
        if fresh:
            h = 0.05  # K
            stencil = flux_residual if jacobian_flux is None else jacobian_flux
            baseline = flux if jacobian_flux is None else stencil(t)
            jac = np.column_stack([(stencil(t + d) - baseline) / h
                                   for d in h * np.eye(len(t))])
            if not np.isfinite(jac).all():
                raise FloatingPointError("nonfinite Newton flux Jacobian")
        matrix = weight * jac
        if faces.size:
            # A lapse row depends only on its two neighbors. Hold the active
            # set fixed and differentiate alternating columns in two passes.
            matrix[faces] = 0.
            for parity in (0, 1):
                trial = t.copy()
                trial[parity::2] += 1e-5
                deriv = (lapse(trial, dry_pairs, constraints(trial)[2]) - excess) / 1e-5
                matrix[faces, faces + (faces % 2 != parity)] = deriv[faces]
        delta = np.linalg.lstsq(matrix, -residual, rcond=1e-10)[0]
        delta *= min(1., 20. / max(np.max(abs(delta)), 1e-12))
        full = delta.copy()
        # Allow temporary growth when the set of convective faces changes.
        # Strict descent can stall at the saturation boundary on a cold start.
        for _ in range(8):
            trial = t + delta
            if np.all(trial > 0):
                candidate = evaluate(trial)
                if np.max(abs(candidate[4])) < 1.25 * score:
                    break
            delta *= 0.5
        else:
            if not fresh:
                jac = None
                continue
            # Stuck. The residual of a face jumps when a layer crosses q_sat or q_crit and
            # its equation changes, so judge the step by the other faces. Doing this only
            # here matters: always doing it can lead to a different equilibrium from the
            # one that time integration reaches.
            if relaxed == 5:
                break
            for factor in (1., 0.5, 0.25):
                trial = t + factor * full
                if np.any(trial <= 0):
                    continue
                candidate = evaluate(trial)
                same = candidate[5] == kind
                if not same.all() and np.max(abs(candidate[4][same])) < 1.25 * score:
                    break
            else:
                break
            relaxed += 1
        change = trial - t
        if np.max(abs(change)) < 1e-11:
            break
        # Broyden update for radiation only. The lapse rows are rebuilt.
        jac += np.outer(candidate[0] - flux - jac @ change, change) / (change @ change)
        t, current = trial, candidate
    return best, step, best_score
