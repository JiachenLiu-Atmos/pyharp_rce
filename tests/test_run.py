"""One input file to an equilibrium, with a small made-up CO2 table."""
import numpy as np
import pytest

pytest.importorskip("pyharp")
netCDF4 = pytest.importorskip("netCDF4")
yaml = pytest.importorskip("yaml")

from pyharp_rce import WATER  # noqa: E402
from pyharp_rce.run import Loader, make_gas, run  # noqa: E402

CASE = """
gravity: 10.0
pressure: {bottom: 1.0e5, top: 100, levels: 15}
start: {surface: 280, minimum: 200}
gas: {background: {N2: 0.9, CO2: 0.1}, cp: 1000}
star: {spectrum: 5772, flux: 1000, zenith_cosine: 0.5, day_fraction: 0.5}
surface_albedo: 0.2
bands:
- {source: thermal, range: [10, 2500], spacing: 10, opacities: [line]}
- {source: star, range: [10, 30000], spacing: 10, opacities: [rayleigh]}
opacities:
  line: {type: molecule-line, data: [table.nc], species: [CO2]}
  rayleigh: {type: rayleigh, species: [N2, CO2], nmom: 4}
"""


@pytest.fixture
def case(tmp_path):
    axes = {"del_temperature": [-150., 0., 150.], "pressure": np.geomspace(10, 2e5, 5),
            "wavenumber": np.arange(0., 3000., 5.)}
    with netCDF4.Dataset(tmp_path / "table.nc", "w") as d:
        d.species_name, d.composition_input = "CO2", "CO2:1"
        for name, unit in zip(axes, ("K", "Pa", "cm^-1")):
            d.createDimension(name, len(axes[name]))
            d.createVariable(name, "f8", (name,))[:] = axes[name]
            d[name].units = unit
        d.createVariable("temperature", "f8", ("pressure",))[:] = 260.
        d["temperature"].units = "K"
        sigma = d.createVariable("sigma_line_co2", "f8", tuple(axes))
        sigma[:] = (1e-24 * np.exp(-((axes["wavenumber"] - 700) / 300) ** 2)
                    * axes["pressure"][:, None] / 1e5)
        sigma.units = "cm^2 molecule^-1"
    file = tmp_path / "case.yaml"
    file.write_text(CASE)
    return file


def test_equilibrium_balances_the_star(case):
    r, radiation, olr = run(case, log=None)
    thermal, stellar = radiation.fluxes(r.temperature, r.vapor)
    assert r.converged and thermal[-1] == olr
    assert radiation.incident * radiation.flux == pytest.approx(250)
    # Rayleigh scattering raises the albedo a little above that of the surface.
    assert 0.2 < 1 + stellar[-1] / 250 < 0.3
    np.testing.assert_allclose(thermal[1:] + stellar[1:] + r.convective_flux[1:], 0, atol=0.01)


def test_stellar_flux_is_adjusted_to_the_target_olr(case):
    case.write_text(CASE + "target_olr: 150\nolr_tolerance: 0.1\n")
    r, radiation, olr = run(case, log=None)
    assert r.converged and olr == pytest.approx(150, abs=0.1)
    assert radiation.flux < 1000


def test_condensing_vapor_enters_the_opacity(case):
    text = CASE.replace("cp: 1000}", "cp: 1000, condensable: WATER, max_vapor_mole_fraction: 0.01}")
    case.write_text(text.replace("species: [N2, CO2], nmom", "species: [N2, CO2, H2O], nmom"))
    r, radiation, _ = run(case, log=None)
    assert r.converged and r.vapor.min() > 0
    dry, wet = (radiation.fluxes(r.temperature, np.full(15, q))[1] for q in (0., 0.3))
    assert abs(wet - dry).max() > 0.1


@pytest.mark.parametrize("text, value", [
    ("2.0e6", 2e6), ("1e5", 1e5), ("-3.E-2", -0.03), (".5e1", 5.), ("7", 7), ("CO2", "CO2"),
    ("1e5.nc", "1e5.nc")])
def test_numbers_in_the_input(text, value):
    read = yaml.load(text, Loader)
    assert read == value and type(read) is type(value)


def test_table_with_another_order_of_axes(case):
    expected = run(case, log=None)[0].temperature
    old = case.parent / "table.nc"
    with netCDF4.Dataset(old) as a, netCDF4.Dataset(case.parent / "turned.nc", "w") as b:
        for name, d in a.dimensions.items():
            b.createDimension(name, len(d))
        for name, v in a.variables.items():
            b.createVariable(name, "f8", v.dimensions[::-1])[:] = v[:].T
            b[name].units = v.units
    case.write_text(CASE.replace("table.nc", "turned.nc"))
    np.testing.assert_allclose(run(case, log=None)[0].temperature, expected, atol=1e-8)


def test_misspelled_key_is_an_error(case):
    case.write_text(CASE + "surface_albdo: 0.3\n")
    with pytest.raises(ValueError, match="surface_albdo"):
        run(case, log=None)


def test_own_constants_give_the_same_column_as_the_built_in_gases(case):
    text = CASE.replace("species: [N2, CO2], nmom", "species: [N2, CO2, H2O], nmom")
    wet = "cp: 1000, max_vapor_mole_fraction: 0.01, condensable: "
    case.write_text(text.replace("cp: 1000", wet + "WATER"))
    expected = run(case, log=None)[0]
    own = ("{name: H2O, molar_weight: 0.01801528, latent_heat: 2.5e6, cp_vapor: 1850, "
           "t_ref: 273.16, p_ref: 611.657, latent_heat_slope: 2230}, "
           "molar_weight: {N2: 0.0280134}")
    case.write_text(text.replace("cp: 1000", wet + own))
    result = run(case, log=None)[0]
    assert result.vapor.max() > 0
    np.testing.assert_allclose(result.temperature, expected.temperature, atol=1e-6)


def test_invented_gas_and_vapor(case):
    text = CASE.replace("N2: 0.9, CO2: 0.1}, cp: 1000", """mix: 0.9, CO2: 0.1}, cp: 1300,
  molar_weight: {mix: 0.02}, max_vapor_mole_fraction: 0.02,
  condensable: {name: goo, molar_weight: 0.06, latent_heat: 8.0e5, cp_vapor: 900,
                t_ref: 250, p_ref: 1000}""")
    case.write_text(text.replace("species: [N2, CO2], nmom", "species: [CO2], nmom"))
    r, radiation, _ = run(case, log=None)
    gas = radiation.gas
    assert r.converged and radiation.species == ["mix", "CO2", "goo"]
    assert gas.background_molar_weight == pytest.approx(0.9 * 0.02 + 0.1 * 0.0440095)
    # Clausius-Clapeyron with a constant latent heat
    assert gas.condensable.saturation_vapor_pressure(280.) == pytest.approx(
        1000 * np.exp(8e5 * 0.06 / 8.314462618 * (1 / 250 - 1 / 280)))
    x = r.vapor * gas.mean_molar_weight(r.vapor) / 0.06
    assert x.max() == pytest.approx(0.02) and x.min() < 0.01


@pytest.mark.parametrize("change, message", [
    ({"background": {"air": 1}}, "molar weight of air"),
    ({"background": {"SiO": 1}}, "molar weight of SiO"),
    ({"molar_weight": {"N2": 28.0}}, "kg/mol"),
    ({"condensable": "WATTER", "max_vapor_mole_fraction": 0.1}, "WATTER"),
    ({"condensable": "WATER"}, "needs max_vapor_mole_fraction"),
    ({"max_vapor_mole_fraction": 0.1}, "needs a condensable"),
    ({"cp_background": 1000}, "cp_background"),
    ({"cold_trap": True}, "cold_trap needs"),
    ({"condensable": "WATER", "max_vapor_mole_fraction": 0.1, "cold_trap": "on"}, "true or"),
    ({"condensable": {"name": "X", "molar_weight": 0.05, "cp_vapor": 900,
                      "latent_heat": 1e6}, "max_vapor_mole_fraction": 0.1}, "either saturation"),
])
def test_wrong_gas_input_is_an_error(change, message):
    with pytest.raises(ValueError, match=message):
        make_gas({"background": {"N2": 1}, "cp": 1000, **change})


def test_grey_absorption_of_the_beam(case):
    """No table at all: the beam reaches the surface as exp(-tau/mu)."""
    text = CASE.replace("N2: 0.9, CO2: 0.1}", "goo: 1}, molar_weight: {goo: 0.05}")
    text = text[:text.index("opacities:\n")].replace("[rayleigh]", "[solar]") + """opacities:
  line: {type: grey, species: [goo], kappa: 2.0e-4}
  solar: {type: grey, species: [goo], kappa: 3.0e-5}
"""
    case.write_text(text.replace("albedo: 0.2", "albedo: 0"))
    r, radiation, olr = run(case, log=None)
    assert r.converged and olr == pytest.approx(250, abs=0.1)
    down = -radiation.fluxes(r.temperature, r.vapor)[1]
    tau = 3e-5 * (r.pressure[0] - r.pressure[-1]) / 10
    assert down[0] == pytest.approx(250 * np.exp(-tau / 0.5), rel=1e-6)


def test_condensable_with_its_own_opacity_table_and_saturation_curve(case):
    with netCDF4.Dataset(case.parent / "table.nc", "a") as d:
        d.renameVariable("sigma_line_co2", "sigma_line_tio")
        d["sigma_line_tio"][:] *= 100
    t = np.linspace(200, 300, 11)
    p = 1000 * np.exp(6000 * (1 / 250 - 1 / t))
    np.savetxt(case.parent / "sat.csv", np.c_[t, p], delimiter=",", header="T,p")
    text = CASE.replace("cp: 1000}", """cp: 1000, max_vapor_mole_fraction: 0.02,
  condensable: {name: TiO, molar_weight: 0.0638664, cp_vapor: 600, saturation: sat.csv}}""")
    case.write_text(text.replace("line, data: [table.nc], species: [CO2]",
                                 "line, data: [table.nc], species: [TiO]"))
    r, radiation, _ = run(case, log=None)
    assert r.converged
    vapor = radiation.gas.condensable
    np.testing.assert_allclose(vapor.latent(t), 6000 * 8.314462618 / 0.0638664, rtol=1e-6)
    thin, thick = (radiation.fluxes(r.temperature, np.full(15, q))[0][-1] for q in (1e-4, .02))
    assert thick < thin - 1


def test_cold_trap_in_the_input(case):
    text = CASE.replace("cp: 1000}", "cp: 1000, condensable: WATER, "
                        "max_vapor_mole_fraction: 0.01, cold_trap: true}")
    case.write_text(text)
    trapped = run(case, log=None)[0]
    case.write_text(text.replace("cold_trap: true", "cold_trap: false"))
    free = run(case, log=None)[0]
    assert trapped.converged and free.converged
    assert np.diff(free.vapor).max() > 0 and np.diff(trapped.vapor).max() <= 0


def test_dry_gas_has_no_vapor():
    gas, _ = make_gas({"background": {"air": 1}, "molar_weight": {"air": 0.02896}, "cp": 1005})
    assert gas.max_vapor_mole_fraction == 0 and gas.condensable is WATER
    assert gas.background_molar_weight == 0.02896
