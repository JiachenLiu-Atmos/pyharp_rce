"""Equilibrium of a 270 bar steam atmosphere around three blackbody stars.

Following Figure 1 of Selsis et al. (2023), the outgoing thermal flux is prescribed and
the incident stellar flux is rescaled until the column is in balance.
"""
import argparse
from dataclasses import replace
import hashlib
from pathlib import Path
import time
import zipfile

import numpy as np
import pyharp
from pyharp import Radiation, RadiationOptions, constants
import torch
import yaml

from pyharp_rce import WATER, Gas, solve

HERE = Path(__file__).resolve().parent
GRAVITY = 9.81        # m/s2
OUTGOING = 10000.0    # W/m2
ARCHIVE_MD5 = "8c3e640c90f3cc7e3ca0da5abf7d9e2a"
# Column in the archive, blackbody temperature (K), specific heat capacity (J/kg/K)
STARS = {"M3": (4, 3400.0, 2500.0), "K5": (5, 4400.0, 2500.0), "F1": (7, 7000.0, 2600.0)}
# Global mean over the dayside: four-point Gauss-Legendre in the zenith-angle cosine.
NODES, WEIGHTS = np.polynomial.legendre.leggauss(4)
MU, MU_WEIGHT = 0.5 * (NODES + 1), 0.25 * WEIGHTS


def read_archive(path, star):
    """Published pressure (Pa) and temperature (K), bottom to top."""
    if hashlib.md5(path.read_bytes()).hexdigest() != ARCHIVE_MD5:
        raise ValueError("Expected Archive_Cool_Runaway.zip, version 1.0.0")
    with zipfile.ZipFile(path) as z:
        table = np.loadtxt(z.open("Zenodo/Fig1_Profiles/OTR10000.txt"))[::-1]
    return table[:, 0].copy(), table[:, STARS[star][0]].copy()


def make_band(file, layers, columns):
    config = yaml.safe_load(file.read_text())["bands"][0]
    low, high = config["range"]
    wn = np.arange(low, high + 1)
    options = RadiationOptions.from_yaml(str(file))
    band = options.bands()[0]
    band.ncol(columns)
    band.nlyr(layers)
    band.wavenumber(list(wn))
    # Thermal emission is integrated over each bin; the stellar beam is a spectral density.
    weight = np.ones_like(wn)
    if config["name"] != "thermal":
        weight[[0, -1]] = 0.5
    band.weight(list(weight))
    edges = np.clip(np.r_[wn - 0.5, wn[-1] + 0.5], low, high)
    band.set_wave_lower(list(edges[:-1]))
    band.set_wave_upper(list(edges[1:]))
    return Radiation(options), wn


class Steam:
    """Thermal and stellar fluxes of a pure H2O column at the faces of pyharp_rce."""

    def __init__(self, pressure, star_temperature):
        self.p = pressure
        layers = len(pressure) - 1
        self.thermal, self.thermal_wn = make_band(HERE / "lw.yaml", layers, 1)
        self.stellar, wn = make_band(HERE / "sw.yaml", layers, len(MU))
        shape = wn**3 / np.expm1(1.438776877 * wn / star_temperature)
        beam = 4 * OUTGOING * shape / np.trapezoid(shape, wn)
        self.beam = torch.as_tensor(beam).reshape(-1, 1).expand(-1, len(MU)).contiguous()
        self.albedo = None

    @staticmethod
    def staggered(rad, *inputs):
        """Layers centered on the radiation levels: use the fluxes at layer midpoints."""
        level = rad.forward(*inputs)[0]
        # Everything that reaches the lower boundary is absorbed there; no internal flux.
        return torch.cat((torch.zeros_like(level[:, :1]), rad.net_flux_midpt[:, 1:],
                          level[:, -1:]), dim=1)

    @torch.no_grad()
    def fluxes(self, temperature):
        """Net upward thermal and stellar flux for a mean incident flux of OUTGOING."""
        p, t = self.p, temperature
        pm, tm = (p[:-1] + p[1:]) / 2, (t[:-1] + t[1:]) / 2
        dz = torch.tensor((p[:-1] - p[1:]) * constants.Rgas * tm
                          / (GRAVITY * pm * WATER.molar_weight))
        air = {"pres": torch.tensor(pm[None, :]), "temp": torch.tensor(tm[None, :]),
               "tempf": torch.tensor(t[None, :])}
        concentration = torch.tensor(pm / (constants.Rgas * tm))[None, :, None]

        n = len(self.thermal_wn)
        boundary = {"thermal/albedo": torch.zeros((n, 1)), "thermal/temis": torch.ones((n, 1)),
                    "btemp": air["tempf"][:, 0], "ttemp": torch.zeros(1)}
        thermal = self.staggered(self.thermal, concentration, dz, boundary, air)[0].numpy()

        columns = len(MU)
        boundary = {"shortwave/fbeam": self.beam, "shortwave/umu0": torch.as_tensor(MU),
                    "shortwave/albedo": torch.zeros_like(self.beam)}
        stellar = self.staggered(
            self.stellar, concentration.expand(columns, -1, -1).contiguous(),
            dz.view(1, -1).expand(columns, -1).contiguous(), boundary,
            {k: v.expand(columns, -1).contiguous() for k, v in air.items()})
        return thermal.copy(), (torch.as_tensor(MU_WEIGHT)[:, None] * stellar).sum(0).numpy()

    def __call__(self, temperature, vapor):
        thermal, stellar = self.fluxes(temperature)
        self.albedo = 1 + stellar[-1] / OUTGOING
        # Transfer is linear in the stellar flux: rescale it to absorb exactly OUTGOING.
        return thermal - stellar * OUTGOING / stellar[-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stars", nargs="*", default=list(STARS), help="M3, K5, F1")
    parser.add_argument("--archive", type=Path, required=True,
                        help="Archive_Cool_Runaway.zip (doi:10.5281/zenodo.6877001)")
    parser.add_argument("--opacity-dir", type=Path, default=Path("opacity"))
    parser.add_argument("--output-dir", type=Path, default=Path("output"))
    args = parser.parse_args()
    if not set(args.stars) <= set(STARS):
        parser.error(f"stars must be among {', '.join(STARS)}")
    torch.set_default_dtype(torch.float64)
    torch.set_num_threads(1)
    pyharp.add_resource_directory(str(args.opacity_dir.resolve()), prepend=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for star in args.stars:
        _, star_temperature, cp = STARS[star]
        pressure, start = read_archive(args.archive, star)
        radiation = Steam(pressure, star_temperature)
        # Dry steam: background and vapor are the same gas, and the abundance cap sits
        # just below 1 so that layers above the boiling point count as unsaturated.
        steam = replace(WATER, cp_vapor=cp)
        gas = Gas(steam.molar_weight, cp, steam, 1 - 1e-8)
        clock = time.time()
        result = solve(pressure, start, radiation, gas, GRAVITY, log=print)
        if not result.converged:
            raise RuntimeError(f"{star} did not converge")
        if np.any(steam.saturation_vapor_pressure(result.temperature) < pressure):
            raise RuntimeError(f"{star}: steam would condense, so the setup does not apply")
        np.savetxt(args.output_dir / f"{star}.csv",
                   np.column_stack([pressure, result.temperature]), delimiter=",",
                   header="pressure_Pa,temperature_K", comments="", fmt="%.10g")
        print(f"{star}: {result.temperature[0]:.2f} K at 270 bar, Bond albedo "
              f"{radiation.albedo:.4f}, mean incident flux "
              f"{OUTGOING / (1 - radiation.albedo):.0f} W/m2, "
              f"{result.newton_steps} Newton steps, {time.time() - clock:.0f} s", flush=True)


if __name__ == "__main__":
    main()
