"""Draw the figures of the example pages: python docs/plot.py"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]
for example in ("custom_gas", "custom_opacity"):
    p, t, q = np.loadtxt(root / "examples" / example / "results/case.csv", delimiter=",",
                         skiprows=1).T
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.4), sharey=True, layout="constrained")
    axes[0].plot(t, p, color="#2a78d6", lw=2)
    axes[1].semilogx(q, p, color="#2a78d6", lw=2)
    axes[0].set(xlabel="Temperature (K)", ylabel="Pressure (Pa)", yscale="log",
                ylim=(p.max(), p.min()))
    decades = 10.0 ** np.array([np.floor(np.log10(q.min())), np.ceil(np.log10(q.max()))])
    axes[1].set(xlabel="Vapor mass fraction (kg/kg)", xlim=decades)
    for ax in axes:
        ax.grid(color="0.9", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(root / "docs/figures" / f"{example}.png", dpi=160)
