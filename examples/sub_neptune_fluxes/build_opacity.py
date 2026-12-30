"""Layer absorption optical depths of the two columns, written to case_<record>.nc.

Water lines from HITRAN (air and self broadening, 25 cm-1 wings, pedestal removed),
MT_CKD 4.3 with air as the foreign gas, and H2-H2 and H2-He CIA. HITRAN's main CIA files
start at 200 K; rows from 100 K are added from its equilibrium-hydrogen files over
20-2400 cm-1. At higher wavenumbers these rows repeat the 200 K values. The data directory
must hold

    h2o_lines_0_50025.{data,header}            HITRAN H2O lines from HAPI
    H2-H2_2011.cia, H2-He_2011.cia             https://hitran.org/cia/
    H2-H2_eq_2018.cia, H2-He_eq_2011.cia       https://hitran.org/data/CIA/alternate/
    absco-ref_wv-mt-ckd.nc                     MT_CKD_H2O 4.3
"""
import argparse
from pathlib import Path

from hapi import hapi
from netCDF4 import Dataset
import numpy as np
from pyharp.spectra import line_kernel
from pyharp.spectra.mt_ckd_h2o import compute_mt_ckd_h2o_continuum_cross_section

from column import CASES, WAVENUMBER, Column

COLD = 100.0  # K, lowest temperature of the extended CIA tables


def read_cia(path):
    """Temperatures, wavenumbers and coefficients (cm5 molecule-2) of a HITRAN CIA file.

    Only sections on the wavenumber grid of the first one are kept.
    """
    temperature, rows, grid = [], [], None
    with open(path) as f:
        for header in f:
            if not header.strip():
                continue
            # Fixed columns: the pair may contain spaces, as in "eq-H2 -- eq-H2".
            points, kelvin = header[20:].split()[2:4]
            wn, row = np.loadtxt(f, max_rows=int(points)).T
            grid = wn if grid is None else grid
            if np.array_equal(wn, grid):
                temperature.append(float(kelvin))
                rows.append(row)
    return np.array(temperature), grid, np.array(rows)


def extended_cia(main, equilibrium):
    """Return a function of temperature giving the coefficient on WAVENUMBER."""
    t, wn, rows = read_cia(main)
    cold_t, cold_wn, cold_rows = read_cia(equilibrium)
    if t[0] != 200.0 or not cold_t[0] <= COLD:
        raise ValueError("Unexpected temperature range in the CIA files")
    k = np.searchsorted(cold_t, COLD)
    a = (COLD - cold_t[k - 1]) / (cold_t[k] - cold_t[k - 1])
    first = (1 - a) * cold_rows[k - 1] + a * cold_rows[k]
    keep = (cold_t > COLD) & (cold_t < t[0])
    inside = (wn >= cold_wn[0]) & (wn <= cold_wn[-1])
    added = []
    for row in [first, *cold_rows[keep]]:
        new = rows[0].copy()
        new[inside] = np.interp(wn[inside], cold_wn, row)
        added.append(new)
    t = np.r_[COLD, cold_t[keep], t]
    table = np.array([np.interp(WAVENUMBER, wn, row, left=0, right=0)
                      for row in [*added, *rows]])

    def coefficient(temperature):
        if not t[0] <= temperature <= t[-1]:
            raise ValueError(f"{temperature} K is outside the CIA table")
        k = np.clip(np.searchsorted(t, temperature), 1, len(t) - 1)
        a = (temperature - t[k - 1]) / (t[k] - t[k - 1])
        return (1 - a) * table[k - 1] + a * table[k]

    return coefficient


def load(data):
    lines = line_kernel.load_line_table(data, "h2o_lines_0_50025")
    return (lines[lines["nu"] <= WAVENUMBER[-1] + 25.5],
            extended_cia(data / "H2-H2_2011.cia", data / "H2-H2_eq_2018.cia"),
            extended_cia(data / "H2-He_2011.cia", data / "H2-He_eq_2011.cia"))


def layer_optical_depth(column, i, data, lines, h2_h2, h2_he):
    p, t, x = column.p[i], column.t[i], column.x_h2o[i]
    water = line_kernel.voigt_cross_section(
        lines, WAVENUMBER, temperature_k=t, pressure_atm=p / 101325.0,
        diluent={"air": 1 - x, "self": x}, intensity_threshold=1e-27, wing_cm1=25.0,
        partition_sum=hapi.PYTIPS, molecular_mass=hapi.molecularMass,
        faddeeva=hapi.hum1_wei, boltzmann_cgs=hapi.cBolts, speed_of_light_cgs=hapi.cc,
        subtract_wing_pedestal=True, max_pairs=100000)
    water = water + compute_mt_ckd_h2o_continuum_cross_section(
        wavenumber_grid_cm1=WAVENUMBER, temperature_k=t, pressure_pa=p, h2o_vmr=x,
        data_path=data / "absco-ref_wv-mt-ckd.nc")
    pairs = column.density[i] * column.x_h2[i] * (column.x_h2[i] * h2_h2(t)
                                                  + column.x_he[i] * h2_he(t))
    tau = column.amount[i] * (x * water + pairs)
    if not np.isfinite(tau).all() or tau.min() < 0:
        raise ValueError(f"Invalid optical depth in layer {i}")
    return tau


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--archive", type=Path, required=True,
                        help="mstar_10bar_zenodo.nc (doi:10.5281/zenodo.8071023)")
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--opacity-dir", type=Path, default=Path("opacity"))
    parser.add_argument("--case", type=int, choices=CASES, action="append")
    args = parser.parse_args()
    args.opacity_dir.mkdir(parents=True, exist_ok=True)
    inputs = load(args.data_dir)
    for case in args.case or CASES:
        column = Column(args.archive, case)
        partial = args.opacity_dir / f"case_{case}.part.nc"
        with Dataset(partial, "w") as nc:
            nc.createDimension("layer", len(column.p))
            nc.createDimension("wavenumber", len(WAVENUMBER))
            nc.createVariable("wavenumber", "f8", ("wavenumber",))[:] = WAVENUMBER
            tau = nc.createVariable("tau_abs", "f8", ("layer", "wavenumber"),
                                    chunksizes=(1, 4096), zlib=True, complevel=1)
            for i in range(len(column.p)):
                tau[i] = layer_optical_depth(column, i, args.data_dir, *inputs)
                if i % 25 == 0:
                    print(f"record {case}: layer {i + 1} of {len(column.p)}", flush=True)
        partial.replace(args.opacity_dir / f"case_{case}.nc")


if __name__ == "__main__":
    main()
