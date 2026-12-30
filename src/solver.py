"""Equilibrium of a column by time integration or by a Newton prediction plus check."""
from dataclasses import dataclass

import numpy as np

from .convection import adjust_column
from .newton import predict
from .stability import instability

DAY = 86400.0


@dataclass
class Result:
    """Final state, bottom to top. Rates are K/day; fluxes are net upward, W/m²."""
    converged: bool
    temperature: np.ndarray
    vapor: np.ndarray                # mass fraction
    pressure: np.ndarray             # Pa, layers
    face_pressure: np.ndarray        # Pa, one more than layers
    mass: np.ndarray                 # kg/m²
    net_flux: np.ndarray             # radiative, at faces
    convective_flux: np.ndarray      # at faces, implied by the last adjustment
    radiative_heating: np.ndarray
    dry_heating: np.ndarray
    moist_heating: np.ndarray
    flux_imbalance: float            # top minus bottom, W/m²
    iterations: int                  # time steps
    time_days: float                 # model time; Newton prediction does not advance it
    newton_steps: int
    newton_residual: float           # scaled, K; nan without a prediction


def faces(pressure):
    """Face pressures of layers centered on `pressure`; end faces sit on the end layers."""
    p = np.asarray(pressure, dtype=float)
    return np.r_[p[0], (p[:-1] + p[1:]) / 2, p[-1]]


def solve(pressure, temperature, radiation, gas, gravity, *, method="newton",
          face_pressure=None, dry=True, moist=True, moist_tolerance=1e-7,
          newton_max_steps=100, max_steps=100000,
          dt=3600.0, max_dt=240 * 3600.0, max_dt_k=0.2, flux_tolerance=0.2,
          heating_tolerance=0.01, vapor_tolerance=1e-7, boost_alpha=1.0, boost_pressure=1e5,
          boost_mid=1.0, boost_thresholds=(1.0, 0.2), accelerate=False, log=None, log_interval=240):
    """Find radiative-convective equilibrium. Profiles run bottom to top.

    radiation(T, q) returns the net upward radiative flux (W/m²) at the faces given by
    faces(pressure), for layer temperatures T and vapor mass fractions q. Its first value
    is the flux through the lower boundary, which the top must match at equilibrium.
    face_pressure (Pa, one more than layers) replaces these default faces, for grids whose
    layers are not centered between their neighbors.

    method "newton" predicts the equilibrium first and "direct" does not. Both then
    integrate in time until one radiative step plus convective adjustment satisfies:
    top minus bottom flux within flux_tolerance (W/m²), every layer within
    heating_tolerance (K/day), vapor within vapor_tolerance (1/day), no unstable pair.

    A step changes no layer by more than max_dt_k (K) radiatively. Heating below
    boost_pressure (Pa) is multiplied by (p/boost_pressure)**alpha to speed up deep
    layers; the convergence test never includes this boost. alpha is boost_alpha, at most
    boost_mid once the column tendency is below the first of boost_thresholds (W/m²), and
    0 below the second.

    accelerate=True replaces this boost and the common time step: every layer takes its own
    pseudo time step, and layers that convect together share one. This reaches equilibrium
    in far fewer steps, but the path has no physical time (time_days is nan). The
    convergence test is the same.

    method "direct" with max_steps=0 only evaluates the given profile.
    """
    if method not in ("newton", "direct"):
        raise ValueError("method must be newton or direct")
    p, t = np.array(pressure, dtype=float), np.array(temperature, dtype=float)
    if p.ndim != 1 or len(p) < 2 or p.shape != t.shape or np.any(np.diff(p) >= 0) or p[-1] <= 0:
        raise ValueError("pressure must decrease from bottom to top and match temperature")
    if not (np.all(np.isfinite(t)) and np.all(t > 0)):
        raise ValueError("temperature must be finite and positive")
    if min(gravity, dt, max_dt, max_dt_k) <= 0 or max_steps < 0:
        raise ValueError("gravity and time steps must be positive")
    pf = faces(p) if face_pressure is None else np.array(face_pressure, dtype=float)
    if (pf.shape != (len(p) + 1,) or np.any(np.diff(pf) >= 0)
            or np.any(pf[:-1] < p) or np.any(pf[1:] > p)):
        raise ValueError("face_pressure must decrease upward and enclose each layer")
    mass = -np.diff(pf) / gravity

    def net_flux(temp):
        flux = np.asarray(radiation(temp, gas.vapor(temp, p)), dtype=float)
        if flux.shape != pf.shape:
            raise ValueError(f"radiation must return {len(pf)} face fluxes, got {flux.shape}")
        return flux

    def flux_residual(temp):
        net = net_flux(temp)
        return net[1:] - net[0]

    newton_steps, score = 0, np.nan
    if method == "newton":
        t, newton_steps, score = predict(p, t, flux_residual, gas, dry=dry, moist=moist,
                                         max_steps=newton_max_steps, log=log)

    elapsed, step_limit = 0., min(dt, max_dt)
    local = _LocalSteps(len(p)) if accelerate else None
    for i in range(max_steps + 1):
        q, net = gas.vapor(t, p), net_flux(t)
        cp = gas.heat_capacity(q)
        heating = -np.diff(net) / (mass * cp)
        if not np.all(np.isfinite(heating)):
            raise RuntimeError(f"Non-finite radiation at step {i}")

        def advance(rate, duration):
            new, new_q, changes = adjust_column(
                (t + duration * rate)[::-1], p[::-1], mass[::-1], gas, dry=dry, moist=moist,
                heat_capacity=cp[::-1], moist_tolerance=moist_tolerance)
            return new[::-1], new_q[::-1], changes[:, ::-1] / duration

        if i > 0 and i % 100 == 0:
            step_limit *= 1.2
        step = step_limit = min(step_limit, max_dt, max_dt_k / max(np.max(abs(heating)), 1e-30))
        # Physical test, without boost.
        new, new_q, convection = advance(heating, step)
        total = heating + convection.sum(axis=0)
        max_heating = np.max(np.abs(total)) * DAY
        max_vapor = np.max(np.abs(new_q - q)) / step * DAY
        imbalance = float(net[-1] - net[0])
        unstable = [mask.any() for mask in
                    instability(t[::-1], p[::-1], q[::-1], gas, moist_tolerance)]
        converged = bool(abs(imbalance) <= flux_tolerance and max_heating <= heating_tolerance
                         and max_vapor <= vapor_tolerance and not any(unstable))
        if log and (i % log_interval == 0 or converged or i == max_steps):
            log(f"{i}: day={elapsed / DAY:.6g}, TOA minus bottom {imbalance:.4g} W/m², "
                f"max heating {max_heating:.4g} K/day, max vapor change {max_vapor:.3g}/day, "
                f"dt={step:.4g} s")
        if converged or i == max_steps:
            break
        convective = np.any(np.abs(convection) * step > 1e-10, axis=0)
        if accelerate:
            change = local.change(heating, mass * cp, convective)
            t = advance(change / step, step)[0].copy()
            continue
        tendency = float(np.sum(mass * cp * np.abs(total)))
        full, off = boost_thresholds
        alpha = (0. if tendency < off else
                 min(boost_alpha, boost_mid) if tendency < full else boost_alpha)
        boost = _boost(p, mass * cp, mass, heating, convective, boost_pressure, alpha)
        if np.any(boost):
            rate = heating + boost
            step_limit = min(step_limit, max_dt_k / max(np.max(abs(rate)), 1e-30))
            step = min(step, step_limit)
            new, _, _ = advance(rate, step)
        t = new.copy()
        elapsed += step

    # Heat leaving each layer by convection accumulates upward from the bottom face.
    convective_flux = np.r_[0., -np.cumsum(mass * cp * convection.sum(axis=0))]
    return Result(converged=converged, temperature=t, vapor=q, pressure=p, face_pressure=pf,
                  mass=mass, net_flux=net, convective_flux=convective_flux,
                  radiative_heating=heating * DAY, dry_heating=convection[0] * DAY,
                  moist_heating=convection[1] * DAY, flux_imbalance=imbalance, iterations=i,
                  time_days=np.nan if accelerate else elapsed / DAY,
                  newton_steps=newton_steps, newton_residual=score)


def _regions(convective):
    """Slices of neighboring convecting layers."""
    edges = np.flatnonzero(np.diff(np.r_[False, convective, False]))
    return [slice(start, stop) for start, stop in edges.reshape(-1, 2)]


class _LocalSteps:
    """One pseudo time step per layer: halved when its heating changes sign, else grown."""

    def __init__(self, layers):
        self.step = np.full(layers, 0.5 * DAY)
        self.previous = np.zeros(layers)

    def change(self, heating, capacity, convective):
        """Radiative temperature change (K). A convective region keeps its energy budget."""
        regions = _regions(convective)
        mean = heating.copy()
        for region in regions:
            c = capacity[region]
            mean[region] = np.sum(c * heating[region]) / np.sum(c)
        factor = np.where(mean * self.previous < 0, 0.5, 1.2)
        self.step = np.clip(self.step * factor, 1e-4 * DAY, 1e4 * DAY)
        self.previous = mean
        change = np.clip(heating * self.step, -3., 3.)
        for region in regions:
            # The lowest layer holds the heating of the surface, which convection spreads.
            rates = np.abs(heating[region])[1 if region.start == 0 else 0:]
            shared = min(self.step[region].min(), 3. / max(rates.max(initial=0.), 1e-30))
            self.step[region] = shared
            change[region] = heating[region] * shared
        return change


def _boost(pressure, capacity, mass, heating, convective, reference, alpha):
    """Extra heating rate. Each convective region gets one, capacity-weighted value."""
    boost = (np.maximum(1., (pressure / reference)**alpha) - 1) * heating
    for region in _regions(convective):
        mean_pressure = np.sum(mass[region] * pressure[region]) / np.sum(mass[region])
        factor = max(1., (mean_pressure / reference)**alpha)
        c = capacity[region]
        boost[region] = (factor - 1) * (np.sum(c * heating[region]) / np.sum(c))
    return boost
