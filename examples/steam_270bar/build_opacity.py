"""Build the steam absorption tables steam_thermal.nc and steam_shortwave.nc.

Lines: HITEMP2010 up to 30000 cm-1 and HITRAN from there to 35714 cm-1, with pure self
broadening. Continuum: MT_CKD 4.3. The data directory must hold

    hitran/h2o_lines_0_50005.{data,header}             HITRAN H2O lines from HAPI
    hitemp/01_*_HITEMP2010.zip                         HITEMP2010 H2O files from hitran.org
    external/MT_CKD_H2O/data/absco-ref_wv-mt-ckd.nc    MT_CKD 4.3 coefficients

in the layout that pyharp-dump reads. Finished nodes are kept and reused.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import xarray as xr

PRESSURE_BAR = [.00001, .0001, .001, .01, .05, .1, .3, 1, 3, 10, 30, 100, 270]
TEMPERATURE_K = [545, 485, 490, 620, 815, 890, 1060, 1320, 1580, 1760, 1830, 1880, 1900]
OFFSETS_K = [-400, -200, 0, 200, 400]
HITEMP_LAST, LAST = 30000, 35714


def csv(values):
    return ",".join(map(str, values))


def dump(data, output, temperatures, pressures, first, last, *source):
    """Call pyharp-dump unless the output exists."""
    if output.exists():
        return output
    partial = output.with_suffix(".part.nc")
    command = [str(Path(sys.executable).parent / "pyharp-dump"), "xsection",
               "--composition", "H2O:1", "--temperature-k", csv(temperatures),
               "--pressure-bar", csv(pressures), "--del-temperature-k=" + csv(OFFSETS_K),
               f"--wn-range={first},{last}", "--resolution", "1", "--line-engine", "fast",
               *source, "--output", str(partial)]
    with output.with_suffix(".log").open("w") as log:
        subprocess.run(command, cwd=data, stdout=log, stderr=subprocess.STDOUT, check=True)
    partial.replace(output)
    print("ready", output.name, flush=True)
    return output


def hitemp_node(data, nodes, i):
    return dump(data, nodes / f"hitemp_{i:02d}.nc", [TEMPERATURE_K[i]], [PRESSURE_BAR[i]],
                0, HITEMP_LAST, "--hitran-dir", "hitran", "--hitemp-dir", "hitemp")


def hitran_subset(data, cache):
    """Lines around 30001-35714 cm-1, including the 25 cm-1 wings, as a HAPI table."""
    low, high = HITEMP_LAST + 1 - 25, LAST + 25
    source = data / "hitran/h2o_lines_0_50005"
    header = json.loads(source.with_suffix(".header").read_text())
    header["pyharp_hitran_request"]["wavenumber_range_cm1"] = [float(low), float(high)]
    with source.with_suffix(".data").open("rb") as f:
        lines = [row for row in f if low <= float(row[3:15]) <= high]
    name = f"h2o_lines_{low}_{high}"
    header.update(table_name=name, number_of_rows=len(lines), size_in_bytes=sum(map(len, lines)))
    cache.mkdir(parents=True, exist_ok=True)
    (cache / f"{name}.data").write_bytes(b"".join(lines))
    (cache / f"{name}.header").write_text(json.dumps(header))
    return cache


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--opacity-dir", type=Path, default=Path("opacity"))
    parser.add_argument("--workers", type=int, default=4, help="nodes computed at the same time")
    args = parser.parse_args()
    data, out = args.data_dir.resolve(), args.opacity_dir.resolve()
    nodes = out / "nodes"
    nodes.mkdir(parents=True, exist_ok=True)

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        files = list(pool.map(lambda i: hitemp_node(data, nodes, i), range(len(PRESSURE_BAR))))
    ultraviolet = dump(data, nodes / "hitran_uv.nc", TEMPERATURE_K, PRESSURE_BAR,
                       HITEMP_LAST + 1, LAST, "--hitran-dir",
                       str(hitran_subset(data, nodes / "hitran")))
    options = dict(data_vars="minimal", coords="minimal", compat="equals")
    with xr.set_options(keep_attrs=True):
        table = xr.concat([xr.load_dataset(f) for f in files], dim="pressure", **options)
        table = xr.concat([table, xr.load_dataset(ultraviolet)], dim="wavenumber",
                          join="exact", **options)
    np.testing.assert_array_equal(table.wavenumber, np.arange(LAST + 1))
    assert all(np.isfinite(table[v].values).all() for v in table.data_vars)
    # The solver samples these nodes directly, so each table holds exactly its band.
    for name, last in (("thermal", HITEMP_LAST), ("shortwave", LAST)):
        table.isel(wavenumber=slice(1, last + 1)).to_netcdf(out / f"steam_{name}.nc")
        print("wrote", out / f"steam_{name}.nc", flush=True)


if __name__ == "__main__":
    main()
