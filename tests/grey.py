"""Grey two-stream longwave with sunlight absorbed at the lower boundary."""
import numpy as np

from pyharp_rce.solver import faces

SIGMA = 5.670374419e-8


def grey_radiation(pressure, flux=240.0, tau_bottom=8.0, power=2.0):
    """Net upward flux at faces, bottom to top; the lower boundary supplies `flux`."""
    pf = faces(pressure)
    tau = tau_bottom * (pf / pf[0]) ** power
    transmission = np.exp(-1.66 * (tau[:-1] - tau[1:]))

    def radiation(temperature, vapor):
        source = SIGMA * temperature**4
        n = len(source)
        up, down = np.empty(n + 1), np.zeros(n + 1)
        for k in range(n - 1, -1, -1):
            down[k] = down[k + 1] * transmission[k] + source[k] * (1 - transmission[k])
        up[0] = down[0] + flux
        for k in range(n):
            up[k + 1] = up[k] * transmission[k] + source[k] * (1 - transmission[k])
        return up - down

    return radiation
