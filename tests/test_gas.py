"""Vapor constants against published vapor pressures and latent heats."""
import numpy as np
import pytest

from pyharp_rce import AMMONIA, AMMONIA_ICE, METHANE, METHANE_ICE, WATER, Condensable, Gas

# NIST Chemistry WebBook, saturation properties: T (K), p (Pa), latent heat (kJ/kg)
NIST = {
    "water": (WATER, [(293.16, 2453), (333.16, 2358), (373.16, 2256)], None),
    "methane": (METHANE, [(95.7, 537.02), (105.7, 521.27), (115.7, 503.24)],
                [21483.93, 60178.80, 139527.1]),
    "ammonia": (AMMONIA, [(215.5, 1437.91), (235.5, 1382.40), (255.5, 1321.30)],
                [25441.20, 81129.28, 210695.2]),
}
# ln(p/bar) = sum(A_i / T**i), Fray & Schmitt (2009)
ICE = {
    "methane": (METHANE_ICE, np.linspace(60, 90, 7),
                (10.51, -1.110e3, -4.341e3, 1.035e5, -7.910e5)),
    "ammonia": (AMMONIA_ICE, np.linspace(120, 195, 7),
                (15.96, -3.537e3, -3.310e4, 1.742e6, -2.995e7)),
}


@pytest.mark.parametrize("name", NIST)
def test_liquid_constants_match_nist(name):
    vapor, points, pressures = NIST[name]
    t, latent = np.array(points).T
    np.testing.assert_allclose(vapor.latent(t), 1e3 * latent, rtol=0.02)
    if pressures:
        np.testing.assert_allclose(vapor.saturation_vapor_pressure(t), pressures, rtol=0.055)


@pytest.mark.parametrize("name", ICE)
def test_ice_constants_match_measured_sublimation_pressures(name):
    vapor, t, a = ICE[name]
    measured = 1e5 * np.exp(sum(c / t**i for i, c in enumerate(a)))
    np.testing.assert_allclose(vapor.saturation_vapor_pressure(t), measured, rtol=0.045)


@pytest.mark.parametrize("vapor", [WATER, METHANE, AMMONIA, METHANE_ICE, AMMONIA_ICE])
def test_hot_layers_never_count_as_saturated_again(vapor):
    t = np.linspace(vapor.t_ref, 5000., 400)
    pressure = vapor.saturation_vapor_pressure(t)
    assert np.all(np.diff(pressure) >= 0)
    gas = Gas(0.0023, 12000., vapor, 0.01)
    # The scalar slope must use the same limit.
    gradient = gas.moist_gradient(t, np.full_like(t, 1e8))[0]
    slope = [gas.moist_slope(x, 1e8) for x in t]
    np.testing.assert_allclose(slope, t * gradient / 1e8, rtol=1e-12)


def test_constants_from_a_saturation_curve():
    t = np.linspace(280., 370., 10)
    p = WATER.saturation_vapor_pressure(t)
    fit = Condensable.from_curve("H2O", WATER.molar_weight, 1850., t, p)
    np.testing.assert_allclose(fit.saturation_vapor_pressure(t), p, rtol=1e-9)
    np.testing.assert_allclose(fit.latent(t), WATER.latent(t), rtol=1e-6)
    two = Condensable.from_curve("H2O", WATER.molar_weight, 1850., t[[0, -1]], p[[0, -1]])
    np.testing.assert_allclose(two.saturation_vapor_pressure(t[[0, -1]]), p[[0, -1]])
    assert two.latent_heat == pytest.approx(WATER.latent(325.), rel=0.01)
    # A measured curve: the latent heat follows without being given.
    vapor, points, pressures = NIST["ammonia"]
    t, latent = np.array(points).T
    nist = Condensable.from_curve("NH3", vapor.molar_weight, 2023., t, pressures)
    np.testing.assert_allclose(nist.latent(t), 1e3 * latent, rtol=0.06)


@pytest.mark.parametrize("t, p", [([300.], [1e3]), ([300., 300.], [1e3, 1e3]),
                                  ([250., 300.], [1e3, 0.]), ([250., 300.], [1e3, 1e2])])
def test_unusable_saturation_curve_is_an_error(t, p):
    with pytest.raises(ValueError):
        Condensable.from_curve("X", 0.02, 1000., t, p)
