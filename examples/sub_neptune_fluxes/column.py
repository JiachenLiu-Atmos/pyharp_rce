"""The two archived columns of Innes et al. (2023) and the stellar spectrum."""
from pathlib import Path

from netCDF4 import Dataset
import numpy as np

GRAVITY = 9.81                                # m/s2
WAVENUMBER = np.arange(1.5, 40000.0, 1.0)     # cm-1, bin centers
CASES = {51: "399.47 K", 106: "553.89 K"}     # zero-based record: surface temperature
H2_WEIGHT, HE_WEIGHT, H2O_WEIGHT = 2.01588, 4.002602, 18.01528  # g/mol
H2_IN_DRY_GAS = 1 / (1 + 2 * 10 ** (10.93 - 12))                # solar helium
DRY_WEIGHT = H2_IN_DRY_GAS * H2_WEIGHT + (1 - H2_IN_DRY_GAS) * HE_WEIGHT


class Column:
    """One record of mstar_10bar_zenodo.nc. Arrays run top to bottom."""

    def __init__(self, archive, index):
        with Dataset(archive) as d:
            self.p, self.t, self.q, self.p_face = (
                np.asarray(d[k][index].compressed()) for k in ("pfull", "Tf", "q", "pedge"))
            up, down, s_up, s_down = (
                np.asarray(d[k][index].compressed()) for k in ("fup", "fdn", "s_up", "s_dn"))
            self.surface_temperature = float(d["Ts"][index])
            self.incident = float(d["Finc"][index])   # W/m2 on a horizontal surface
        self.socrates_thermal, self.socrates_stellar = up - down, s_up - s_down
        weight = 1 / ((1 - self.q) / DRY_WEIGHT + self.q / H2O_WEIGHT)
        self.x_h2o = self.q * weight / H2O_WEIGHT
        self.x_h2 = (1 - self.x_h2o) * H2_IN_DRY_GAS
        self.x_he = (1 - self.x_h2o) * (1 - H2_IN_DRY_GAS)
        # Molecules per cm2 in each layer and per cm3
        self.amount = np.diff(self.p_face) / GRAVITY / (weight * 1e-3) * 6.02214076e19
        self.density = self.p / (1.380649e-23 * self.t) * 1e-6

    def face_temperature(self):
        """Air temperature at faces, linear in pressure and extrapolated at both ends.

        SOCRATES in Innes et al. does the same; the surface has its own temperature.
        """
        p, t, face = self.p, self.t, self.p_face
        k = np.clip(np.searchsorted(p, face), 1, len(p) - 1)
        return t[k - 1] + (t[k] - t[k - 1]) * ((face - p[k - 1]) / (p[k] - p[k - 1]))


def _fits_array(path):
    """Primary array of a one-dimensional FITS file."""
    raw, header, i = Path(path).read_bytes(), {}, 0
    while True:
        card = raw[i:i + 80].decode("ascii")
        i += 80
        if card[:8].strip() == "END":
            break
        if card[8:10] == "= ":
            header[card[:8].strip()] = card[10:].split("/")[0].strip()
    kind = {-32: ">f4", -64: ">f8"}[int(header["BITPIX"])]
    start = (i + 2879) // 2880 * 2880
    return np.frombuffer(raw, kind, int(header["NAXIS1"]), start).astype(float)


def stellar_shape(directory, wn, teff=3500.0):
    """PHOENIX flux per wavenumber averaged over each bin, in arbitrary units.

    Beyond the 5.5 micron end of the spectrum, a Planck tail is matched to its mean over
    the last wavenumbers up to 2000 cm-1.
    """
    directory = Path(directory)
    wave = _fits_array(directory / "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits")  # Angstrom
    flux = _fits_array(directory
                       / "lte03500-5.00-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits")
    order = np.argsort(1e8 / wave)
    w, f = (1e8 / wave)[order], (flux * (wave * 1e-8) ** 2)[order]
    total = np.r_[0.0, np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(w))]
    middle = 0.5 * (wn[1:] + wn[:-1])
    low = np.r_[2 * wn[0] - middle[0], middle]
    high = np.r_[middle, 2 * wn[-1] - middle[-1]]
    out = (np.interp(high, w, total) - np.interp(low, w, total)) / (high - low)

    def planck(x):
        return x**3 / np.expm1(1.438776877 * x / teff)

    near = w <= 2000.0
    scale = np.trapezoid(f[near], w[near]) / np.trapezoid(planck(w[near]), w[near])
    tail = high <= w[0]
    out[tail] = scale * planck(wn[tail])
    for k in np.flatnonzero((low < w[0]) & (high > w[0])):
        x = np.linspace(low[k], w[0], 50)
        out[k] = (np.trapezoid(scale * planck(x), x)
                  + np.interp(high[k], w, total)) / (high[k] - low[k])
    return out
