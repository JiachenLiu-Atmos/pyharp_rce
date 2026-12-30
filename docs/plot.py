"""Draw the figures of the example pages: python docs/plot.py"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]
COLORS = ("#2a78d6", "#eb6834", "#1baf7a")


def read(example, name):
    return np.loadtxt(root / "examples" / example / "results" / f"{name}.csv", delimiter=",",
                      skiprows=1).T


def panels(pressure):
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.5), sharey=True, layout="constrained")
    axes[0].set(xlabel="Temperature (K)", ylabel="Pressure (Pa)", yscale="log",
                ylim=(pressure.max(), pressure.min()))
    for ax in axes:
        ax.grid(color="0.9", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    return fig, axes


def save(fig, example):
    fig.savefig(root / "docs/figures" / f"{example}.png", dpi=160)


for example in ("custom_gas", "custom_opacity"):
    p, t, q = read(example, "case")
    fig, axes = panels(p)
    axes[0].plot(t, p, color=COLORS[0], lw=2)
    axes[1].semilogx(q, p, color=COLORS[0], lw=2)
    decades = 10.0 ** np.array([np.floor(np.log10(q.min())), np.ceil(np.log10(q.max()))])
    axes[1].set(xlabel="Vapor mass fraction (kg/kg)", xlim=decades)
    save(fig, example)

for example, cases in (("co2_1bar", {"co2": "25 cm$^{-1}$ cutoff", "co2_wings": "Wings"}),
                       ("steam_270bar", {"M3": "M3", "K5": "K5", "F1": "F1"})):
    fig, axes = panels(read(example, next(iter(cases)))[0])
    dashed = ["-", (0, (4, 2))] if len(cases) == 2 else ["-"] * 3  # nearly equal curves
    for color, style, (name, label) in zip(COLORS, dashed, cases.items()):
        p, t, _ = read(example, name)
        axes[0].plot(t, p, color=color, lw=2, ls=style, label=label)
        p, thermal, stellar, convective = read(example, name + "_flux")
        axes[1].plot(convective, p, color=color, lw=2, ls=style)
    axes[0].legend(frameon=False)
    axes[1].set(xlabel="Convective flux (W m$^{-2}$)")
    save(fig, example)
