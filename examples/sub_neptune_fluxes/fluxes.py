"""Pyharp fluxes on two fixed sub-Neptune profiles of Innes et al. (2023)."""
import argparse
from pathlib import Path

from netCDF4 import Dataset
import numpy as np
import pyharp
import torch

from column import CASES, DRY_WEIGHT, GRAVITY, WAVENUMBER, Column, stellar_shape
from pyharp_rce import WATER, Gas, solve

ZENITH_COSINE, SURFACE_ALBEDO = 0.5, 0.12
THERMAL = slice(0, 4999)              # 1-5000 cm-1
STELLAR = slice(249, len(WAVENUMBER))  # 250-40000 cm-1
CHUNK = 256


def transfer(column, tau, beam=None):
    """Upward and downward flux at faces, top to bottom; thermal without a beam."""
    band = THERMAL if beam is None else STELLAR
    flux = np.zeros((len(column.p_face), 2))
    for start in range(band.start, band.stop, CHUNK):
        part = slice(start, min(start + CHUNK, band.stop))
        wn = WAVENUMBER[part]
        options = pyharp.ToonMcKay89Options()
        options.wave_lower((wn - 0.5).tolist())
        options.wave_upper((wn + 0.5).tolist())
        absorption = tau[::-1, part].T
        layers = np.zeros((len(wn), 1, len(column.p), 3))
        if beam is None:
            options.flags("planck,hard_surface")
            options.top_emission_flag(0)
            layers[:, 0, :, 0] = absorption
            boundary = {"temf": torch.from_numpy(column.face_temperature()[::-1].copy()[None]),
                        "btemp": torch.tensor([column.surface_temperature],
                                              dtype=torch.double),
                        "albedo": torch.zeros(len(wn), 1, dtype=torch.double)}
        else:
            # Rayleigh cross section of H2 (cm2), scaled for He and H2O as in Pyharp.
            a = 1e8 / wn
            h2 = 8.14e-13 / a**4 + 1.28e-6 / a**6 + 1.61 / a**8
            scale = column.x_h2 + 0.0641 * column.x_he + 3.369 * column.x_h2o
            scattering = h2[:, None] * (column.amount * scale)[None, ::-1]
            layers[:, 0, :, 0] = absorption + scattering
            # The solver returns a wrong reflected flux for purely scattering layers.
            layers[:, 0, :, 1] = np.minimum(1 - 1e-12, scattering / (absorption + scattering))
            boundary = {"umu0": torch.tensor([ZENITH_COSINE], dtype=torch.double),
                        "fbeam": torch.from_numpy(beam[part.start - band.start:
                                                       part.stop - band.start, None]),
                        "albedo": torch.full((len(wn), 1), SURFACE_ALBEDO,
                                             dtype=torch.double)}
        solver = pyharp.ToonMcKay89(options)
        flux += solver(torch.from_numpy(layers), **boundary).numpy()[:, 0, ::-1, :2].sum(0)
    return flux.T


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True,
                        help="mstar_10bar_zenodo.nc (doi:10.5281/zenodo.8071023)")
    parser.add_argument("--phoenix-dir", type=Path, required=True,
                        help="folder with the two PHOENIX files named in README.md")
    parser.add_argument("--opacity-dir", type=Path, default=Path("opacity"))
    parser.add_argument("--output-dir", type=Path, default=Path("output"))
    args = parser.parse_args()
    torch.set_num_threads(1)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    shape = stellar_shape(args.phoenix_dir, WAVENUMBER[STELLAR])
    for case, surface in CASES.items():
        column = Column(args.archive, case)
        with Dataset(args.opacity_dir / f"case_{case}.nc") as nc:
            tau = np.asarray(nc["tau_abs"][:])
        beam = shape * column.incident / shape.sum() / ZENITH_COSINE
        parts = {}

        def radiation(temperature, vapor):
            # The optical depths belong to the archived state, so they stay fixed.
            up, down = transfer(column, tau)
            s_up, s_down = transfer(column, tau, beam)
            parts.update(thermal=up - down, stellar=s_up - s_down)
            return (parts["thermal"] + parts["stellar"])[::-1]

        # Only evaluate the given profile on the archived grid: no adjustment is applied
        # to it. The gas matters for heating rates, which are not used here.
        gas = Gas(DRY_WEIGHT * 1e-3, 1.2e4, WATER, min(column.x_h2o.max(), 1 - 1e-8))
        result = solve(column.p[::-1], column.t[::-1], radiation, gas, GRAVITY,
                       method="direct", max_steps=0, face_pressure=column.p_face[::-1])
        np.testing.assert_array_equal(result.temperature, column.t[::-1])
        thermal, stellar = parts["thermal"], parts["stellar"]
        np.savetxt(args.output_dir / f"case_{case}.csv",
                   np.column_stack([column.p_face, thermal, stellar]), delimiter=",",
                   header="pressure_Pa,net_up_thermal_W_m2,net_up_stellar_W_m2", comments="",
                   fmt="%.10g")
        print(f"surface at {surface}: outgoing thermal {thermal[0]:.2f} W/m2 (SOCRATES "
              f"{column.socrates_thermal[0]:.2f}), absorbed stellar {-stellar[0]:.2f} "
              f"(SOCRATES {-column.socrates_stellar[0]:.2f}), largest net difference "
              f"{abs(thermal - column.socrates_thermal).max():.2f} and "
              f"{abs(stellar - column.socrates_stellar).max():.2f}", flush=True)


if __name__ == "__main__":
    main()
