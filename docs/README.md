# pyharp-rce documentation

- [Input file](input.md): every key.

Examples, each with its input, how to run it and the result:

| Example | Shows | Needs |
|---|---|---|
| [Your own gas and vapor](custom_gas.md) | An invented gas and vapor from a few constants, grey absorption | nothing, runs in seconds |
| [A condensable with its own opacity](custom_opacity.md) | A species such as TiO with an opacity table and a saturation curve | a table; the example makes one up |
| [1 bar CO2](../examples/co2_1bar/README.md) | A real spectrum under the Sun | HITRAN, solar spectrum |
| [270 bar steam](../examples/steam_270bar/README.md) | Adjusting the star to reach a given outgoing flux | HITRAN, HITEMP, continuum |
| [Radiation from Python](../examples/grey_atmosphere.py) | Your own radiation function, without Pyharp | nothing |

To add an example: a folder in `examples/` with the input file and `results/`, a page here
and a row in this table. `python docs/plot.py` draws the figures.
