import numpy as np
import pytest

from grey import grey_radiation
from pyharp_rce import METHANE_ICE, WATER, Gas, instability, predict, solve
from test_convection import LIGHT

P = np.geomspace(1e5, 1e4, 12)
START = np.full(len(P), 250.)
N2, CP = 0.0280134, 1040.
GASES = {"dry": Gas(N2, CP, WATER, 0.), "moist": Gas(N2, CP, WATER, 0.9),
         "light vapor": Gas(N2, CP, LIGHT, 0.01),
         "cold trap": Gas(N2, CP, WATER, 0.9, cold_trap=True)}


def column(gas, method="newton", **kwargs):
    return solve(P, START, grey_radiation(P), gas, 9.81, method=method, **kwargs)


@pytest.mark.parametrize("gas", GASES.values(), ids=GASES)
def test_newton_and_time_integration_agree_from_the_same_far_start(gas):
    newton = column(gas)
    # Tight enough that the integration error is small next to the comparison.
    direct = column(gas, "direct", max_dt_k=2., flux_tolerance=2e-3, heating_tolerance=1e-3,
                    max_steps=20000)
    assert newton.converged and newton.iterations == 0
    assert direct.converged and direct.iterations > 100
    assert abs(direct.temperature - START).max() > 20
    assert newton.convective_flux.max() > 10  # the solution really convects
    np.testing.assert_allclose(newton.temperature, direct.temperature, atol=0.02)


@pytest.mark.parametrize("gas", GASES.values(), ids=GASES)
def test_total_flux_is_constant_at_equilibrium(gas):
    r = column(gas)
    np.testing.assert_allclose(r.net_flux + r.convective_flux, 240., atol=0.01)
    assert r.convective_flux.min() > -1e-6
    assert not np.any(instability(r.temperature[::-1], P[::-1], r.vapor[::-1], gas))


def test_given_faces_and_evaluation_of_a_fixed_profile():
    gas, pf = GASES["dry"], np.geomspace(1.1e5, 9e3, len(P) + 1)
    flux = np.linspace(1., 5., len(pf))
    r = solve(P, START, lambda t, q: flux, gas, 9.81, method="direct", max_steps=0,
              face_pressure=pf)
    np.testing.assert_array_equal(r.temperature, START)
    np.testing.assert_array_equal(r.net_flux, flux)
    np.testing.assert_allclose(r.mass, -np.diff(pf) / 9.81)
    np.testing.assert_allclose(r.radiative_heating * r.mass * CP / 86400, -np.diff(flux))
    with pytest.raises(ValueError):
        solve(P, START, lambda t, q: flux, gas, 9.81, face_pressure=pf[::-1])


@pytest.mark.parametrize("gas", GASES.values(), ids=GASES)
def test_accelerated_integration_reaches_the_same_equilibrium_in_fewer_steps(gas):
    tight = dict(flux_tolerance=2e-3, heating_tolerance=1e-3)
    fast = column(gas, "direct", accelerate=True, max_steps=2000, **tight)
    assert fast.converged and fast.iterations < 1000 and np.isnan(fast.time_days)
    np.testing.assert_allclose(fast.temperature, column(gas).temperature, atol=0.02)


@pytest.mark.parametrize("start", [70., 85., 100.])
def test_newton_crosses_the_convective_inhibition_threshold(start):
    # From the warmer starts a layer must drop below q_crit, where its equation changes.
    p = np.geomspace(2e5, 1e4, 30)
    gas = Gas(0.0023, 11000., METHANE_ICE, 0.02)
    r = solve(p, np.full(30, start), grey_radiation(p, flux=0.8), gas, 10., max_steps=0)
    assert r.converged
    np.testing.assert_allclose(r.net_flux + r.convective_flux, 0.8, atol=1e-3)


def test_failed_prediction_continues_with_time_integration():
    r = column(GASES["dry"], newton_max_steps=0, max_steps=5)
    assert not r.converged and r.iterations == 5 and r.time_days > 0


def test_coarse_jacobian_does_not_set_the_solution():
    p, target, calls = np.array([4e5, 2e5, 1e5]), np.array([520., 480., 440.]), []

    def coarse(t):
        calls.append(1)
        return 1.1 * (t - target) + 40.

    t, _, score = predict(p, target + 3., lambda v: v - target, Gas(0.0037, 7700., WATER, 0.018),
                          dry=False, moist=False, jacobian_flux=coarse)
    assert len(calls) == 4 and score < 1e-8
    np.testing.assert_allclose(t, target, atol=1e-7)


def test_bad_inputs():
    gas = GASES["dry"]
    with pytest.raises(ValueError):
        solve(P[::-1], START, grey_radiation(P), gas, 9.81)
    with pytest.raises(ValueError):
        solve(P, START, lambda t, q: t, gas, 9.81)
    with pytest.raises(ValueError):
        column(gas, "other")
