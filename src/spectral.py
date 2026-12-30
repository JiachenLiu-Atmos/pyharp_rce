"""Net radiative fluxes of a column from Pyharp, for solver.solve.

Pyharp, PyYAML and netCDF4 are needed only here and in run.py. Arrays run bottom to top.
"""
from pathlib import Path
import re
import tempfile

from netCDF4 import Dataset
import numpy as np
import pyharp
from pyharp import Radiation, RadiationOptions
import torch
import yaml

from .gas import R

AVOGADRO = 6.02214076e23
ATOMIC_WEIGHT = {"H": 1.00794, "He": 4.002602, "C": 12.0107, "N": 14.0067, "O": 15.9994,
                 "S": 32.065, "Ar": 39.948}
FLAGS = {("toon", "thermal"): "planck,hard_surface", ("toon", "star"): "",
         ("disort", "thermal"): "lamber,quiet,onlyfl,planck",
         ("disort", "star"): "lamber,quiet,onlyfl"}


def molar_weight(formula):
    """kg/mol"""
    atoms = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if "".join(a + n for a, n in atoms) != formula or any(a not in ATOMIC_WEIGHT
                                                          for a, _ in atoms):
        raise ValueError(f"give the molar weight of {formula} under gas: molar_weight")
    return sum(ATOMIC_WEIGHT[a] * int(n or 1) for a, n in atoms) / 1000


def _write_nodes(source, destination, wavenumber):
    """Copy the nodes of one band from an opacity table."""
    with Dataset(source) as src, Dataset(destination, "w") as dst:
        src.set_auto_mask(False)
        table = src["wavenumber"][:]
        index = np.clip(np.searchsorted(table, wavenumber - 1e-6), 0, len(table) - 1)
        if np.any(np.abs(table[index] - wavenumber) > 1e-6):
            raise ValueError(f"{source} lacks some of the wavenumbers of the band "
                             f"{wavenumber[0]:g}-{wavenumber[-1]:g} cm-1")
        dst.setncatts(src.__dict__)
        dst.band_wavenumber_min_cm1 = float(wavenumber[0])
        dst.band_wavenumber_max_cm1 = float(wavenumber[-1])
        for name, dim in src.dimensions.items():
            dst.createDimension(name, len(index) if name == "wavenumber" else len(dim))
        for name, v in src.variables.items():
            new = dst.createVariable(name, v.dtype, v.dimensions)
            new.setncatts({k: a for k, a in v.__dict__.items() if k != "_FillValue"})
            new[:] = (np.take(v[:], index, axis=v.dimensions.index("wavenumber"))
                      if "wavenumber" in v.dimensions else v[:])


def _write_grey(destination, wavenumber, name, cross_section):
    """A line table with one cross section (cm2/molecule) everywhere."""
    axes = {"wavenumber": (wavenumber, "cm^-1"), "pressure": ([1., 1e5], "Pa"),
            "del_temperature": ([-1., 1.], "K")}
    with Dataset(destination, "w") as d:
        for axis, (values, unit) in axes.items():
            d.createDimension(axis, len(values))
            d.createVariable(axis, "f8", (axis,))[:] = values
            d[axis].units = unit
        d.createVariable("temperature", "f8", ("pressure",))[:] = 300.
        d["temperature"].units = "K"
        sigma = d.createVariable(f"sigma_line_{name.lower()}", "f8", tuple(axes))
        sigma[:], sigma.units = cross_section, "cm^2 molecule^-1"


class Star:
    """Shape of the stellar spectrum, normalized over all stellar bands."""

    def __init__(self, spectrum, low, high, folder):
        if isinstance(spectrum, dict):
            rows = []
            for line in (folder / spectrum["file"]).read_text().splitlines():
                try:
                    x, y = map(float, line.replace(",", " ").split()[:2])
                    rows.append((x, y))
                except ValueError:
                    continue  # header or comment
            x, y = np.array(rows).T
            if spectrum["x"] == "wavelength_m":
                x, y = 0.01 / x, y * x**2
            elif spectrum["x"] != "wavenumber_cm-1":
                raise ValueError("star spectrum x must be wavelength_m or wavenumber_cm-1")
            order = np.argsort(x)
            x, y = x[order], y[order]
            keep = (x >= low) & (x <= high)
            x, y = x[keep], y[keep]
        else:
            x = np.arange(low, high + 0.05, 0.1)
            y = x**3 / np.expm1(1.438776877 * x / float(spectrum))
        self.x = x
        self.total = np.r_[0., np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))]

    def mean(self, edges):
        """Bin means per cm-1 for a unit total flux."""
        return np.diff(np.interp(edges, self.x, self.total)) / np.diff(edges) / self.total[-1]


class Band:
    def __init__(self, spec, opacities, species, layers, columns, solver, streams, folder):
        """species: molar weight (kg/mol) by name."""
        self.source = spec["source"]
        if self.source not in ("thermal", "star"):
            raise ValueError("band source must be thermal or star")
        low, high = spec["range"]
        self.wn = low + spec["spacing"] * np.arange(round((high - low) / spec["spacing"]) + 1)
        self.edges = np.r_[low, (self.wn[1:] + self.wn[:-1]) / 2, self.wn[-1]]
        self.columns = columns if self.source == "star" else 1
        self._tmp = tempfile.TemporaryDirectory()
        tmp, used = Path(self._tmp.name), {}
        for name in spec["opacities"]:
            used[name] = dict(opacities[name])
            if used[name]["type"] == "grey":
                # Pyharp keeps table values beyond the ends, so this holds at any T and P.
                kappa, gas = used[name]["kappa"], used[name]["species"][0]
                if not kappa > 0 or len(used[name]["species"]) != 1:
                    raise ValueError(f"{name}: grey needs one species and kappa above 0")
                file = str(tmp / f"{name}.nc")
                _write_grey(file, self.wn, gas, 1e4 * kappa * species[gas] / AVOGADRO)
                used[name] = {"type": "molecule-line", "data": [file], "species": [gas]}
                continue
            files = []
            for i, file in enumerate(used[name].get("data", [])):
                files.append(str(tmp / f"{name}_{i}.nc"))
                _write_nodes(folder / file, files[-1], self.wn)
            if files:
                used[name]["data"] = files
        # Pyharp uses the composition only for the molar weight, so any gas can be written
        # as the number of H atoms with the same weight.
        config = {"species": [{"name": s, "composition": {"H": 1000 * w / ATOMIC_WEIGHT["H"]}}
                              for s, w in species.items()],
                  "geometry": {"cells": {"nx1": layers}}, "opacities": used,
                  "bands": [{"name": "band", "range": [float(self.wn[0]), float(self.wn[-1])],
                             "opacities": list(used), "solver": solver,
                             "nwave": len(self.wn), "nstr": streams,
                             "flags": FLAGS[solver, self.source]}]}
        (tmp / "band.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
        options = RadiationOptions.from_yaml(str(tmp / "band.yaml"))
        band = options.bands()[0]
        band.ncol(self.columns)
        band.nlyr(layers)
        band.wavenumber(list(self.wn))
        if band.disort() is not None:
            pyharp.disort_config(band.disort(), streams, layers, self.columns, len(self.wn))
        # Pyharp integrates thermal emission over each bin; the beam is a spectral density.
        thermal = self.source == "thermal"
        band.weight(list(np.ones(len(self.wn)) if thermal else np.diff(self.edges)))
        band.set_wave_lower(list(self.edges[:-1]))
        band.set_wave_upper(list(self.edges[1:]))
        self.radiation = Radiation(options)

    def net(self, concentration, dz, atmosphere, boundary):
        """Net upward flux at the surface, the layer midpoints and the top."""
        n = self.columns

        def repeat(x):
            return x.expand(n, *x.shape[1:]).contiguous()

        level = self.radiation.forward(repeat(concentration), repeat(dz), boundary,
                                       {k: repeat(v) for k, v in atmosphere.items()})[0]
        middle = self.radiation.net_flux_midpt[:, 1:]
        return torch.cat((level[:, :1], middle, level[:, -1:]), dim=1).numpy()


class SpectralRadiation:
    """Callable for solver.solve; `flux` is the stellar flux normal to the beam, W/m²."""

    def __init__(self, pressure, gas, gravity, background, bands, opacities, star, *,
                 surface_albedo=0., solver="toon", streams=4, folder=Path("."),
                 molar_weights=None):
        """background: mole fractions; molar_weights: kg/mol of names that are no formula."""
        self.p, self.gas, self.gravity = pressure, gas, gravity
        self.species = list(background)
        self.fraction = np.array(list(background.values()), dtype=float)
        if abs(self.fraction.sum() - 1) > 1e-6:
            raise ValueError("background mole fractions must add up to 1")
        if gas.max_vapor_mole_fraction > 0 and gas.condensable.name not in self.species:
            self.species.append(gas.condensable.name)
            self.fraction = np.r_[self.fraction, 0.]
        known = {gas.condensable.name: gas.condensable.molar_weight, **(molar_weights or {})}
        weights = {s: known[s] if s in known else molar_weight(s) for s in self.species}
        self.flux = star["flux"]
        if star.get("zenith_cosine") == "global-mean":
            nodes, quadrature = np.polynomial.legendre.leggauss(4)
            self.mu, self.weight = (nodes + 1) / 2, quadrature / 4
        else:
            self.mu = np.array([float(star["zenith_cosine"])])
            self.weight = np.array([float(star.get("day_fraction", 1.))])
        self.incident = float(np.sum(self.mu * self.weight))  # mean, per unit flux
        self.bands = [Band(b, opacities, weights, len(pressure) - 1, len(self.mu),
                           solver, streams, folder) for b in bands]
        self.albedo = surface_albedo
        stellar = [b for b in self.bands if b.source == "star"]
        if stellar:
            shape = Star(star["spectrum"], min(b.wn[0] for b in stellar),
                         max(b.wn[-1] for b in stellar), folder)
            for b in stellar:
                b.beam = torch.tensor(shape.mean(b.edges)).view(-1, 1)

    @torch.no_grad()
    def fluxes(self, temperature, vapor):
        """Net upward thermal and stellar flux (W/m²) at the faces."""
        p, t = self.p, temperature
        pm, tm = (p[:-1] + p[1:]) / 2, (t[:-1] + t[1:]) / 2
        weight = self.gas.mean_molar_weight(vapor)
        x = vapor * weight / self.gas.condensable.molar_weight
        x, weight = (x[:-1] + x[1:]) / 2, (weight[:-1] + weight[1:]) / 2
        dz = (p[:-1] - p[1:]) * R * tm / (self.gravity * pm * weight)
        fraction = np.outer(1 - x, self.fraction)
        if self.gas.condensable.name in self.species:
            fraction[:, self.species.index(self.gas.condensable.name)] += x
        concentration = torch.tensor(fraction * (pm / (R * tm))[:, None])[None]
        atmosphere = {"pres": torch.tensor(pm[None]), "temp": torch.tensor(tm[None]),
                      "tempf": torch.tensor(np.array(t)[None])}
        total = {"thermal": np.zeros(len(p) + 1), "star": np.zeros(len(p) + 1)}
        for b in self.bands:
            n = (len(b.wn), b.columns)
            if b.source == "thermal":
                boundary = {"band/albedo": torch.zeros(n), "band/temis": torch.ones(n),
                            "btemp": atmosphere["tempf"][:, 0], "ttemp": torch.zeros(1)}
                weights = np.ones(1)
            else:
                boundary = {"band/albedo": torch.full(n, float(self.albedo)),
                            "band/umu0": torch.tensor(self.mu),
                            "band/fbeam": (self.flux * b.beam).expand(n).contiguous()}
                weights = self.weight
            net = b.net(concentration, torch.tensor(dz)[None], atmosphere, boundary)
            total[b.source] += weights @ net
        return total["thermal"], total["star"]

    def __call__(self, temperature, vapor):
        net = sum(self.fluxes(temperature, vapor))
        net[0] = 0.  # the lowest layer keeps what the surface absorbs
        return net
