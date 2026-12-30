"""Build the CO2 absorption tables co2.nc and co2_wings.nc on a 1 cm-1 grid.

Both hold HITRAN lines with self broadening and the HITRAN CO2-CO2 collision-induced
absorption. co2.nc cuts the Voigt lines 25 cm-1 from their centers. co2_wings.nc extends
them to 500 cm-1 with the chi factor of Perrin & Hartmann (1989), which also lowers the
wings from 3 to 25 cm-1. pyharp-dump downloads missing HITRAN files into --hitran-dir.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys

from netCDF4 import Dataset
import numpy as np
from pyharp.spectra.hitran_molecule_utils import _import_hapi
from pyharp.spectra.line_kernel import _line_intensity, _pressure_parameters, load_line_table
from scipy.signal import fftconvolve

PRESSURE = np.geomspace(0.5, 1.1e5, 40)  # Pa
# Rough equilibrium temperature; the table covers 40 K on each side.
REFERENCE = np.interp(np.log(PRESSURE), np.log([1, 1e2, 1e3, 1e4, 5e4, 1e5]),
                      [160, 162, 180, 212, 260, 302])
OFFSETS = (-40, -20, 0, 20, 40)
LINES, LAST = "co2_lines_0_30025", 15000  # no HITRAN CO2 lines above 14076 cm-1
CIA = "binary_absorption_coefficient_co2_co2"


def csv(values):
    return ",".join(f"{v:.10g}" for v in values)


def dump(hitran, output, nodes):
    if not output.exists():
        partial = output.with_suffix(".part.nc")
        with output.with_suffix(".log").open("w") as log:
            subprocess.run(
                [str(Path(sys.executable).parent / "pyharp-dump"), "xsection",
                 "--composition", "CO2:1", "--temperature-k", csv(REFERENCE[nodes]),
                 "--pressure-bar", csv(PRESSURE[nodes] / 1e5),
                 "--del-temperature-k=" + csv(OFFSETS), "--wn-range=0,30000",
                 "--resolution", "1", "--line-engine", "fast", "--hitran-dir", str(hitran),
                 "--output", str(partial)], stdout=log, stderr=subprocess.STDOUT, check=True)
        partial.replace(output)
        print("ready", output.name, flush=True)
    return output


def merge(files, output):
    fields = {"sigma_line_co2": [], CIA: []}
    for file in files:
        with Dataset(file) as d:
            d.set_auto_mask(False)
            for name, parts in fields.items():
                # The HITRAN CO2-CO2 file has small negative noise.
                parts.append(np.maximum(d[name][..., :LAST + 1], 0.))
            units = {name: d[name].units for name in fields}
    with Dataset(output, "w") as o:
        o.species_name, o.composition_input = "CO2", "CO2:1"
        o.band_wavenumber_min_cm1, o.band_wavenumber_max_cm1 = 0., float(LAST)
        o.resolution_cm1 = 1.
        axes = (("del_temperature", "K", OFFSETS), ("pressure", "Pa", PRESSURE),
                ("wavenumber", "cm^-1", np.arange(LAST + 1.)))
        for name, unit, values in axes:
            o.createDimension(name, len(values))
            o.createVariable(name, "f8", (name,))[:] = values
            o[name].units = unit
        o.createVariable("temperature", "f8", ("pressure",))[:] = REFERENCE
        o["temperature"].units = "K"
        for name, parts in fields.items():
            v = o.createVariable(name, "f8", [a[0] for a in axes], zlib=True, complevel=1)
            v[:], v.units = np.concatenate(parts, axis=1), units[name]


def chi(distance, temperature):
    """Sub-Lorentzian factor, as coded in PCM_LBL."""
    b = (np.array([0.0888, 0.0, 0.0232]) + np.array([-0.160, 0.0526, 0.0])
         * np.exp(-np.array([0.00410, 0.00152, 0.0]) * temperature))
    return np.exp(-b[0] * (np.clip(distance, 3, 30) - 3)
                  - b[1] * (np.clip(distance, 30, 120) - 30)
                  - b[2] * (np.clip(distance, 120, None) - 120))


def add_wings(hitran, source, output):
    """Beyond 3 cm-1 a line is S*gamma/(pi*d**2): convolve 0.1 cm-1 bins of S*gamma."""
    half, fine = 5000, 10 * LAST + 1
    d = np.abs(np.arange(-half, half + 1)) / 10
    inverse = np.divide(1., d**2, out=np.zeros_like(d), where=d >= 3)
    hapi, lines = _import_hapi(), load_line_table(hitran, LINES)
    shutil.copyfile(source, output)
    with Dataset(output, "r+") as o:
        o.set_auto_mask(False)
        for i, offset in enumerate(OFFSETS):
            for j, p in enumerate(PRESSURE):
                t = REFERENCE[j] + offset
                strength = _line_intensity(lines, t, hapi.PYTIPS)
                keep = strength >= 1e-27
                gamma, _ = _pressure_parameters(lines[keep], t, p / 101325., {"self": 1.})
                bins = np.rint(lines["nu"][keep].astype(float) * 10).astype(int)
                binned = np.bincount(bins, strength[keep] * gamma / np.pi,
                                     minlength=fine + half)[:fine + half]
                kernel = inverse * np.where(d < 25, chi(d, t) - 1,
                                            np.where(d < 500, chi(d, t), 0.))
                wing = fftconvolve(binned, kernel, mode="same")[:fine:10]
                v = o["sigma_line_co2"]
                v[i, j] = np.maximum(v[i, j] + wing, 0.)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--hitran-dir", type=Path, default=Path("hitran"))
    parser.add_argument("--opacity-dir", type=Path, default=Path("opacity"))
    parser.add_argument("--workers", type=int, default=4, help="parts computed at the same time")
    args = parser.parse_args()
    hitran, out = args.hitran_dir.resolve(), args.opacity_dir.resolve()
    (out / "nodes").mkdir(parents=True, exist_ok=True)
    parts = [slice(i, i + 5) for i in range(0, len(PRESSURE), 5)]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        files = list(pool.map(
            lambda s: dump(hitran, out / f"nodes/co2_{s.start:02d}.nc", s), parts))
    merge(files, out / "co2.nc")
    add_wings(hitran, out / "co2.nc", out / "co2_wings.nc")
    print("wrote", out / "co2.nc", "and", out / "co2_wings.nc", flush=True)


if __name__ == "__main__":
    main()
