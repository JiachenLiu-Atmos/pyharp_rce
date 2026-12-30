"""Radiative-convective equilibrium from one input file: pyharp-rce case.yaml"""
import argparse
from pathlib import Path
import time

import numpy as np
import torch
import yaml

from . import gas as gases
from .gas import R, Condensable, Gas
from .solver import solve
from .spectral import SpectralRadiation, molar_weight

KEYS = {"gravity", "surface_albedo", "pressure", "start", "gas", "star", "opacities", "bands",
        "radiative_transfer", "target_olr", "olr_tolerance", "solver"}
CONDENSABLES = {k: v for k, v in vars(gases).items() if isinstance(v, Condensable)}


def make_gas(config):
    background, cp = config["background"], config["cp"]
    weight = sum(x * molar_weight(s) for s, x in background.items())
    if "condensable" not in config:
        return Gas(weight, cp, gases.WATER, 0.)
    return Gas(weight, cp, CONDENSABLES[config["condensable"]],
               config["max_vapor_mole_fraction"])


def make_column(config, folder, gas):
    """Pressure and starting temperature, bottom to top."""
    if isinstance(config["pressure"], str):
        table = np.loadtxt(folder / config["pressure"], delimiter=",", skiprows=1, usecols=0)
        pressure = table.copy()
    else:
        c = config["pressure"]
        pressure = np.geomspace(float(c["bottom"]), float(c["top"]), c["levels"])
    start = config["start"]
    if isinstance(start, str):
        t = np.loadtxt(folder / start, delimiter=",", skiprows=1, usecols=(0, 1))[::-1]
        return pressure, np.interp(np.log(pressure), np.log(t[:, 0]), t[:, 1])
    if "pressure" in start:
        points = sorted(zip(map(float, start["pressure"]), start["temperature"]))
        x, y = np.array(points, dtype=float).T
        return pressure, np.interp(np.log(pressure), np.log(x), y)
    kappa = R / gas.background_molar_weight / gas.cp_background
    adiabat = start["surface"] * (pressure / pressure[0]) ** kappa
    return pressure, np.maximum(adiabat, start["minimum"])


def run(file, log=print):
    """Return the Result, the SpectralRadiation and the outgoing thermal flux (W/m²)."""
    file = Path(file)
    config, folder = yaml.safe_load(file.read_text()), file.resolve().parent
    unknown = set(config) - KEYS
    if unknown:
        raise ValueError(f"unknown keys in {file}: {', '.join(sorted(unknown))}")
    torch.set_default_dtype(torch.float64)
    gas = make_gas(config["gas"])
    pressure, temperature = make_column(config, folder, gas)
    transfer = config.get("radiative_transfer", {})
    radiation = SpectralRadiation(
        pressure, gas, config["gravity"], config["gas"]["background"], config["bands"],
        config["opacities"], config["star"], folder=folder,
        surface_albedo=config.get("surface_albedo", 0.), **transfer)
    target = config.get("target_olr")
    tolerance = config.get("olr_tolerance", 1.)
    for i in range(20):
        result = solve(pressure, temperature, radiation, gas, config["gravity"], log=log,
                       **config.get("solver", {}))
        olr = radiation.fluxes(result.temperature, result.vapor)[0][-1]
        if log:
            log(f"stellar flux {radiation.flux:.2f} W/m²: outgoing thermal flux {olr:.2f} "
                f"W/m², {result.temperature[0]:.2f} K at the bottom")
        if not result.converged:
            break
        if target is None or abs(olr - target) <= tolerance:
            break
        # The column absorbs what it emits, so this is exact for a fixed albedo.
        radiation.flux *= target / olr
        temperature = result.temperature
    else:
        raise RuntimeError("the outgoing flux did not reach target_olr")
    warn_if_condensing(config["gas"]["background"], pressure, result, log)
    return result, radiation, olr


def warn_if_condensing(background, pressure, result, log):
    for vapor in (gases.WATER, gases.METHANE, gases.AMMONIA):
        partial = background.get(vapor.name, 0.) * pressure
        if log and np.any(partial > vapor.saturation_vapor_pressure(result.temperature)):
            log(f"Warning: background {vapor.name} is supersaturated but does not condense")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="+")
    parser.add_argument("-o", "--output-dir", type=Path, default=Path("."))
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    torch.set_num_threads(args.threads)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    failed = False
    for file in args.input:
        clock = time.time()
        r, radiation, olr = run(file, log=lambda text: print(text, flush=True))
        thermal, stellar = radiation.fluxes(r.temperature, r.vapor)
        for suffix, header, columns in (
                ("", "pressure_Pa,temperature_K,vapor_mass_fraction",
                 (r.pressure, r.temperature, r.vapor)),
                ("_flux", "pressure_Pa,thermal_up_Wm-2,stellar_down_Wm-2,convective_up_Wm-2",
                 (r.face_pressure, thermal, -stellar, r.convective_flux))):
            np.savetxt(args.output_dir / f"{file.stem}{suffix}.csv", np.column_stack(columns),
                       delimiter=",", header=header, comments="", fmt="%.10g")
        incident = radiation.flux * radiation.incident
        print(f"{file.stem}: {'converged' if r.converged else 'NOT CONVERGED'}, "
              f"{r.temperature[0]:.2f} K at the bottom, outgoing thermal flux {olr:.2f} W/m², "
              f"mean incident flux {incident:.2f} W/m², "
              f"albedo {1 + stellar[-1] / incident:.4f}, {time.time() - clock:.0f} s",
              flush=True)
        failed |= not r.converged
    raise SystemExit(int(failed))


if __name__ == "__main__":
    main()
