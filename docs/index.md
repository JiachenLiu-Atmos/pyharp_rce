# pyharp-rce

One-dimensional radiative-convective equilibrium for a background gas with one
condensable species. Describe the atmosphere, star and opacities in one input file, and
[Pyharp](https://github.com/chengcli/pyharp) computes the radiation. From Python you can
use your own radiation instead.

```{toctree}
:caption: Contents
:maxdepth: 2

input
condensables
python
model
```

```{toctree}
:caption: Examples
:maxdepth: 1
:hidden:

custom_gas
custom_opacity
co2_1bar
steam_270bar
```

## Install

```bash
pip install git+https://github.com/JiachenLiu-Atmos/pyharp_rce.git
```

The package itself needs only NumPy and SciPy. To compute spectra from an input file, also
install [Pyharp](https://github.com/chengcli/pyharp), `pyyaml` and `netCDF4`.

## First run

This example needs no opacity data and takes a few seconds:

```bash
git clone https://github.com/JiachenLiu-Atmos/pyharp_rce.git
cd pyharp_rce/examples/custom_gas
pyharp-rce case.yaml -o output
```

It writes the equilibrium profile to `output/case.csv` and the fluxes to
`output/case_flux.csv`. [Your own gas and vapor](custom_gas.md) explains the input.

## Examples

| Example | Shows | Needs |
|---|---|---|
| [Your own gas and vapor](custom_gas.md) | An invented gas and vapor from a few constants, grey absorption | nothing |
| [A condensable with its own opacity](custom_opacity.md) | A species such as TiO with an opacity table and a saturation curve | a table; the example makes one up |
| [1 bar CO2](co2_1bar.md) | A real spectrum under the Sun | HITRAN, solar spectrum |
| [270 bar steam](steam_270bar.md) | Adjusting the star to reach a given outgoing flux | HITRAN, HITEMP, continuum |
| [Radiation from Python](python.md) | Your own radiation function, without Pyharp | nothing |
