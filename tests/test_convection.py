from dataclasses import replace

import numpy as np
import pytest

from pyharp_rce import AMMONIA_ICE, METHANE_ICE, WATER, Condensable, Gas, adjust_column, instability
from pyharp_rce.convection import _bracket_moist_block, neutral_profile, neutral_upper_temperature
from pyharp_rce.stability import SATURATED, pair_constraints

# A made-up vapor, lighter than N2, to check that nothing assumes water.
LIGHT = Condensable("light", molar_weight=0.010, latent_heat=8e5, cp_vapor=2500.,
                    t_ref=120., p_ref=2e4, latent_heat_slope=500.)
GASES = {
    "water in H2": Gas(0.0023, 12000., WATER, 0.018),
    "water in N2": Gas(0.0280134, 1040., WATER, 0.5),
    "steam-rich": Gas(0.0280134, 1040., WATER, 0.9),
    "light vapor in N2": Gas(0.0280134, 1040., LIGHT, 0.3),
    "methane ice in H2": Gas(0.0023, 11000., METHANE_ICE, 0.04),
    "ammonia ice in H2": Gas(0.0023, 11000., AMMONIA_ICE, 0.001),
}
GASES |= {f"{name}, cold trap": replace(GASES[name], cold_trap=True)
          for name in ("water in H2", "light vapor in N2", "methane ice in H2")}


@pytest.fixture(params=GASES, ids=str)
def gas(request):
    return GASES[request.param]


def test_saturation_pressure_reference_and_clausius_clapeyron(gas):
    c = gas.condensable
    assert c.saturation_vapor_pressure(c.t_ref) == pytest.approx(c.p_ref)
    t, h = c.t_ref * 1.1, 1e-3
    above, below = c.saturation_vapor_pressure(t + h), c.saturation_vapor_pressure(t - h)
    expected = c.latent(t) * c.molar_weight / (8.31446261815324 * t**2)
    assert np.log(above / below) / (2 * h) == pytest.approx(expected, rel=1e-6)


def test_scalar_and_array_moist_adiabats_agree(gas):
    t0 = gas.condensable.t_ref
    for t in np.linspace(0.7, 1.2, 6) * t0:
        for p in (1e3, 1e5, 1e6):
            gradient = gas.moist_gradient(np.array([t]), np.array([p]))[0][0]
            assert gas.moist_slope(t, p) == pytest.approx(t * gradient / p, rel=1e-13)


def test_only_heavy_vapor_has_a_critical_abundance():
    t, p = np.array([250.]), np.array([1e5])
    assert np.isfinite(GASES["water in H2"].moist_gradient(t, p)[2][0])
    assert np.isinf(GASES["water in N2"].moist_gradient(t, p)[2][0])
    assert np.isinf(GASES["light vapor in N2"].moist_gradient(t, p)[2][0])


def test_adjusted_random_columns_are_stable_and_conserve_heat(gas):
    rng = np.random.default_rng(3)
    p = np.geomspace(1e3, 1e6, 50)
    mass = np.gradient(p) / 10
    for _ in range(25):
        t = (gas.condensable.t_ref * rng.uniform(0.9, 2.) * (p / p[-1])**rng.uniform(0.05, 0.4)
             + rng.normal(0, rng.choice([0., 3.]), len(p)))
        t = np.maximum(t, 0.3 * gas.condensable.t_ref)
        new, q, changes = adjust_column(t, p, mass, gas)
        capacity = mass * gas.heat_capacity(gas.vapor(t, p))
        assert np.sum(capacity * (new - t)) == pytest.approx(0, abs=1e-9 * np.sum(capacity * t))
        assert not np.any(instability(new, p, q, gas))
        np.testing.assert_allclose(changes.sum(axis=0), new - t, atol=1e-9)
        np.testing.assert_array_equal(q, gas.vapor(new, p))


def test_cold_trap_keeps_the_air_above_a_cold_layer_dry():
    gas = replace(GASES["water in N2"], max_vapor_mole_fraction=0.01, cold_trap=True)
    free = replace(gas, cold_trap=False)
    p = np.array([1e5, 5e4, 2e4, 1e4, 5e3, 1e3])        # bottom to top
    t = np.array([300., 270., 220., 230., 210., 250.])  # coldest layers: 220 K, then 210 K
    x, local = (g.mole_fraction(g.vapor(t, p)) for g in (gas, free))
    np.testing.assert_allclose(x[:3], local[:3])
    assert local[3] > local[2] and x[3] == pytest.approx(x[2])
    np.testing.assert_allclose(x, np.minimum.accumulate(local))
    np.testing.assert_array_equal(gas.vapor(t[::-1], p[::-1]), gas.vapor(t, p)[::-1])


def test_moist_block_of_a_very_cold_column():
    # The search for the bottom temperature must not go below 0 K.
    p = np.array([1e4, 2e4])
    t = np.array([60., 20.])
    _bracket_moist_block(t, p, np.array([1., 0.1]), 0, 2, GASES["light vapor in N2"])
    np.testing.assert_allclose(t[0] + 0.1 * t[1], 62.)


def test_dry_block_follows_one_adiabat():
    gas = GASES["water in N2"]
    p, t = np.array([5e4, 7e4, 1e5]), np.array([700., 850., 1100.])
    new, q, _ = adjust_column(t, p, np.ones(3), gas)
    kappa = 8.31446261815324 / gas.mean_molar_weight(q[0]) / gas.heat_capacity(q[0])
    np.testing.assert_allclose(new / new[-1], (p / p[-1])**kappa, rtol=1e-12)


def test_heavy_vapor_inhibits_moist_convection():
    gas = Gas(0.0023, 12000., WATER, 0.18)
    p = np.array([1e4, 1.1e4])
    for t, allowed in [(np.array([260., 280.]), False), (np.array([220., 235.]), True)]:
        new, _, _ = adjust_column(t, p, np.ones(2), gas)
        assert (abs(new - t).max() > 0) == allowed


def test_saturated_layer_above_an_unsaturated_one_convects_as_a_dry_pair():
    gas = Gas(0.0280134, 1040., WATER, 0.01)
    p = np.array([8e4, 1e5])
    t = np.array([240., 330.])
    q = gas.vapor(t, p)
    np.testing.assert_array_equal(q >= gas.saturation(t, p) * SATURATED, [True, False])
    new, q, _ = adjust_column(t, p, np.ones(2), gas)
    assert new[1] < t[1] and not np.any(instability(new, p, q, gas))
    neutral = neutral_upper_temperature(new[1], p[0], p[1], gas)
    assert neutral == pytest.approx(new[0], abs=1e-6)


def test_unsaturated_layer_above_a_saturated_one_is_left_alone():
    gas = GASES["water in H2"]
    p, t = np.array([8e4, 1e5]), np.array([330., 240.])
    assert not pair_constraints(t, p, gas.vapor(t, p), gas)[0][0]
    new, _, _ = adjust_column(t, p, np.ones(2), gas)
    np.testing.assert_array_equal(new, t)


def test_neutral_profile_is_the_limit_of_the_stability_test(gas):
    p = np.geomspace(1e4, 3e4, 12)
    t = neutral_profile(0.85 * gas.condensable.t_ref, p, gas)
    target = pair_constraints(t, p, gas.vapor(t, p), gas)[2]
    np.testing.assert_allclose(np.diff(t), target, atol=1e-9)


def test_invalid_columns_are_rejected(gas):
    with pytest.raises(ValueError):
        adjust_column([300., 200.], [1e5, 1e4], [1., 1.], gas)
    with pytest.raises(ValueError):
        Gas(0.028, 1000., WATER, 1.0)
    with pytest.raises(ValueError):
        Condensable("bad", 0.018, -1., 1850., 273., 611.)
