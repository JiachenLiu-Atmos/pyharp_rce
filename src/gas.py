"""Thermodynamics of a fixed background gas plus one condensable vapor.

Vapor is diagnosed from T and P, not transported: its mole fraction is
min(p_sat(T)/P, max_vapor_mole_fraction), and with cold_trap no more than in any layer
below. Mass fractions are kg vapor per kg gas.
"""
from dataclasses import dataclass
import math

import numpy as np

R = 8.31446261815324  # J/mol/K


@dataclass(frozen=True)
class Condensable:
    """Vapor properties; L(T) = latent_heat - latent_heat_slope * (T - t_ref)."""
    name: str
    molar_weight: float             # kg/mol
    latent_heat: float              # J/kg at t_ref
    cp_vapor: float                 # J/kg/K
    t_ref: float                    # K
    p_ref: float                    # Pa, saturation vapor pressure at t_ref
    latent_heat_slope: float = 0.0  # J/kg/K

    def __post_init__(self):
        for name in ("molar_weight", "latent_heat", "cp_vapor", "t_ref", "p_ref"):
            if not getattr(self, name) > 0:
                raise ValueError(f"{name} must be positive")

    @classmethod
    def from_curve(cls, name, molar_weight, cp_vapor, temperature, pressure):
        """Constants from a saturation curve (K, Pa), without giving a latent heat.

        Least-squares fit of ln(p_sat). The latent heat is the one that the slope of the
        curve implies by Clausius-Clapeyron, so the two always agree. It is linear in
        temperature for three or more points and constant for two.
        """
        t, p = np.asarray(temperature, dtype=float), np.asarray(pressure, dtype=float)
        if t.ndim != 1 or t.shape != p.shape or len(np.unique(t)) < 2:
            raise ValueError("a saturation curve needs at least two temperatures, "
                             "with one pressure each")
        if not (np.all(t > 0) and np.all(p > 0)):
            raise ValueError("saturation temperatures and pressures must be positive")
        t_ref = float(np.median(t))
        terms = [np.ones_like(t), t_ref / t - 1, np.log(t / t_ref) + t_ref / t - 1]
        terms = np.column_stack(terms[:2 if len(np.unique(t)) < 3 else 3])
        fit = np.linalg.lstsq(terms, np.log(p), rcond=None)[0]
        R_v = R / molar_weight
        # ln(p) = ln(p_ref) - L/(R_v*t_ref) * (t_ref/T - 1)
        #         - slope/R_v * (ln(T/t_ref) + t_ref/T - 1), L at t_ref
        return cls(name, molar_weight, latent_heat=float(-fit[1] * R_v * t_ref),
                   cp_vapor=cp_vapor, t_ref=t_ref, p_ref=float(np.exp(fit[0])),
                   latent_heat_slope=float(-fit[2] * R_v) if len(fit) > 2 else 0.)

    @property
    def _zero_latent_temperature(self):
        """Where the linear L(T) reaches zero; p_sat stays constant above it."""
        if self.latent_heat_slope <= 0:
            return np.inf
        return self.t_ref + self.latent_heat / self.latent_heat_slope

    def latent(self, temperature):
        """Latent heat of vaporization, J/kg."""
        return self.latent_heat - self.latent_heat_slope * (temperature - self.t_ref)

    def saturation_vapor_pressure(self, temperature, pressure=np.inf):
        """Clausius-Clapeyron vapor pressure (Pa), capped at the total pressure."""
        temperature = np.minimum(temperature, self._zero_latent_temperature)
        # Integrate d ln(p_sat)/dT = L(T)/(R_v*T**2) from t_ref to T.
        R_v = R / self.molar_weight
        log_ratio = ((self.latent_heat + self.latent_heat_slope * self.t_ref) / R_v
                     * (1 / self.t_ref - 1 / temperature)
                     - self.latent_heat_slope / R_v * np.log(temperature / self.t_ref))
        return np.minimum(self.p_ref * np.exp(np.clip(log_ratio, -700, 600)), pressure)


WATER = Condensable("H2O", molar_weight=0.01801528, latent_heat=2.5e6, cp_vapor=1850.0,
                    t_ref=273.16, p_ref=611.657, latent_heat_slope=2230.0)

# Over liquid. Reference point (just above the triple point), latent heat, its slope and
# the vapor heat capacity: NIST Chemistry WebBook, saturation properties of the fluid.
METHANE = Condensable("CH4", molar_weight=0.0160425, latent_heat=5.4425e5, cp_vapor=2110.0,
                      t_ref=90.7, p_ref=11705.0, latent_heat_slope=1450.0)
AMMONIA = Condensable("NH3", molar_weight=0.0170305, latent_heat=1.4889e6, cp_vapor=2023.0,
                      t_ref=195.5, p_ref=6058.2, latent_heat_slope=2500.0)
# Over ice, below the same points. Latent heat: vaporization as above plus fusion, 0.9392
# (CH4, NIST) and 5.653 kJ/mol (NH3). Slope: chosen to follow the sublimation pressures of
# Fray & Schmitt (2009), Planet. Space Sci. 57, 2053.
METHANE_ICE = Condensable("CH4", molar_weight=0.0160425, latent_heat=6.0279e5,
                          cp_vapor=2110.0, t_ref=90.7, p_ref=11705.0, latent_heat_slope=500.0)
AMMONIA_ICE = Condensable("NH3", molar_weight=0.0170305, latent_heat=1.8208e6,
                          cp_vapor=2023.0, t_ref=195.5, p_ref=6058.2, latent_heat_slope=500.0)


@dataclass(frozen=True)
class Gas:
    """Background gas (kg/mol, J/kg/K) and the condensable vapor mixed into it.

    max_vapor_mole_fraction is the vapor abundance of layers too warm to be saturated.
    It must stay below 1: in pure vapor a layer above its boiling point could not be
    told from a saturated one.

    cold_trap=True keeps the vapor of each layer at or below that of every layer beneath
    it, so the air above a cold layer stays as dry as that layer.
    """
    background_molar_weight: float
    cp_background: float
    condensable: Condensable
    max_vapor_mole_fraction: float
    cold_trap: bool = False

    def __post_init__(self):
        if not (self.background_molar_weight > 0 and self.cp_background > 0):
            raise ValueError("background molar weight and heat capacity must be positive")
        if not 0 <= self.max_vapor_mole_fraction < 1:
            raise ValueError("max_vapor_mole_fraction must be at least 0 and below 1")

    def heat_capacity(self, vapor):
        """Gas-only heat capacity, J/kg/K, for a vapor mass fraction."""
        q = np.asarray(vapor)
        return (1 - q) * self.cp_background + q * self.condensable.cp_vapor

    def mean_molar_weight(self, vapor):
        return 1 / ((1 - vapor) / self.background_molar_weight
                    + vapor / self.condensable.molar_weight)

    def mole_fraction(self, vapor):
        """Vapor mole fraction from its mass fraction."""
        return vapor * self.mean_molar_weight(vapor) / self.condensable.molar_weight

    def saturation(self, temperature, pressure):
        """Vapor mass fraction at saturation, without the abundance cap."""
        vapor_pressure = self.condensable.saturation_vapor_pressure(temperature, pressure)
        epsilon = self.condensable.molar_weight / self.background_molar_weight
        return epsilon * vapor_pressure / (pressure + (epsilon - 1) * vapor_pressure)

    def vapor(self, temperature, pressure):
        """Diagnosed vapor mass fraction: saturated, up to the abundance cap.

        With cold_trap, give the whole column, in either direction.
        """
        vapor_pressure = self.condensable.saturation_vapor_pressure(temperature, pressure)
        x = np.minimum(vapor_pressure / pressure, self.max_vapor_mole_fraction)
        if self.cold_trap and np.ndim(x):
            upward = slice(None, None, 1 if pressure[0] > pressure[-1] else -1)
            x = np.minimum.accumulate(x[upward])[upward]
        mean = (1 - x) * self.background_molar_weight + x * self.condensable.molar_weight
        return x * self.condensable.molar_weight / mean

    def moist_gradient(self, temperature, pressure):
        """Return d ln(T)/d ln(P) on the moist adiabat, q_sat and q_crit.

        Pierrehumbert (2010), Principles of Planetary Climate, Eq. (2.33), without
        retained condensate. n is the background and c the vapor; alpha_c is vapor
        mass per background mass. Above q_crit, a vapor heavier than the background
        inhibits convection; for a lighter vapor q_crit is infinite.
        """
        c = self.condensable
        qs = self.saturation(temperature, pressure)
        R_n, R_c = R / self.background_molar_weight, R / c.molar_weight
        cp_n, cp_c = self.cp_background, c.cp_vapor
        L = c.latent(temperature)
        P_c = c.saturation_vapor_pressure(temperature, pressure)
        P_n = pressure - P_c
        # At P_n = 0, only the pure-vapor term contributes. Avoid alpha=inf.
        alpha_c = np.divide(P_c * R_n, P_n * R_c,
                            out=np.zeros_like(P_n, dtype=float), where=P_n > 0)
        dlnPn_dlnT = (cp_n / R_n) * (
            1 + (cp_c / cp_n + (L / (R_c * temperature) - 1)
                 * L / (cp_n * temperature)) * alpha_c
        ) / (1 + L / (R_n * temperature) * alpha_c)
        dlnPc_dlnT = L / (R_c * temperature)
        dlnP_dlnT = (P_n / pressure) * dlnPn_dlnT + (P_c / pressure) * dlnPc_dlnT
        if c.molar_weight > self.background_molar_weight:
            q_crit = 1 / ((1 - self.background_molar_weight / c.molar_weight) * dlnPc_dlnT)
        else:
            q_crit = np.full_like(dlnPc_dlnT, np.inf, dtype=float)
        return 1 / dlnP_dlnT, qs, q_crit

    def moist_slope(self, temperature, pressure):
        """dT/dP (K/Pa) on the moist adiabat for scalars.

        The same formula as moist_gradient in plain floats: the block solve calls it
        hundreds of thousands of times. A test checks that the two agree.
        """
        T, P, c = float(temperature), float(pressure), self.condensable
        L = c.latent_heat - c.latent_heat_slope * (T - c.t_ref)
        R_c, R_n = R / c.molar_weight, R / self.background_molar_weight
        T_sat = min(T, float(c._zero_latent_temperature))
        log_ratio = ((c.latent_heat + c.latent_heat_slope * c.t_ref) / R_c
                     * (1 / c.t_ref - 1 / T_sat)
                     - c.latent_heat_slope / R_c * math.log(T_sat / c.t_ref))
        P_c = min(c.p_ref * math.exp(min(max(log_ratio, -700.), 600.)), P)
        P_n = P - P_c
        alpha_c = P_c * R_n / (P_n * R_c) if P_n > 0 else 0.0
        cp_n, cp_c = self.cp_background, c.cp_vapor
        dlnPn_dlnT = (cp_n / R_n) * (
            1 + (cp_c / cp_n + (L / (R_c * T) - 1) * L / (cp_n * T)) * alpha_c
        ) / (1 + L / (R_n * T) * alpha_c)
        dlnPc_dlnT = L / (R_c * T)
        dlnP_dlnT = (P_n / P) * dlnPn_dlnT + (P_c / P) * dlnPc_dlnT
        return T / dlnP_dlnT / P
