"""One input file to an equilibrium, with a small made-up CO2 table."""
import numpy as np
import pytest

pytest.importorskip("pyharp")
netCDF4 = pytest.importorskip("netCDF4")
yaml = pytest.importorskip("yaml")

from pyharp_rce.run import run  # noqa: E402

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


def test_misspelled_key_is_an_error(case):
    case.write_text(CASE + "surface_albdo: 0.3\n")
    with pytest.raises(ValueError, match="surface_albdo"):
        run(case, log=None)
