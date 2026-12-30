"""Write made_up.nc: an INVENTED absorption table in the layout that Pyharp reads.

It only shows the format. The numbers are not TiO data. For real work, write a table with
the same variables from a line list, for example with PyExoCross and ExoMol.
"""
from pathlib import Path

from netCDF4 import Dataset
import numpy as np

wavenumber = np.arange(100., 30001., 100.)      # cm-1, must hold those of the bands
pressure = np.geomspace(1., 1e7, 8)             # Pa
temperature = np.full(8, 2000.)                 # K, reference temperature at each pressure
del_temperature = np.array([-1500., -750., 0., 750., 1500.])  # K, around the reference

# One broad band in the visible and a weak one in the infrared, cm2 per molecule.
visible = 3e-20 * np.exp(-((wavenumber - 15000) / 3000) ** 2)
infrared = 3e-21 * np.exp(-((wavenumber - 1000) / 500) ** 2)
sigma = np.broadcast_to((visible + infrared + 1e-26)[:, None, None],
                        (len(wavenumber), len(pressure), len(del_temperature)))

with Dataset(Path(__file__).with_name("made_up.nc"), "w") as d:
    d.comment = "Invented numbers, for the example only"
    for name, values, unit in (("wavenumber", wavenumber, "cm^-1"),
                               ("pressure", pressure, "Pa"),
                               ("del_temperature", del_temperature, "K")):
        d.createDimension(name, len(values))
        d.createVariable(name, "f8", (name,))[:] = values
        d[name].units = unit
    d.createVariable("temperature", "f8", ("pressure",))[:] = temperature
    d["temperature"].units = "K"
    # sigma_line_ + the name of the species in lower case
    d.createVariable("sigma_line_tio", "f8", ("wavenumber", "pressure", "del_temperature"))
    d["sigma_line_tio"][:] = sigma
    d["sigma_line_tio"].units = "cm^2 molecule^-1"
