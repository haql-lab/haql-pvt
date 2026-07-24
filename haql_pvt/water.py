"""Water and formation compressibility correlations."""
import math


def bw(mu_w: float = 1.0) -> float:
    """McCain water formation volume factor (RB/STB).
    Default returns ~1.0 for fresh water at std conditions.
    """
    return 1.0 + 1.2e-4 * (mu_w - 1.0)


def cw(p: float, t: float, salinity_ppm: float = 0.0) -> float:
    """Water isothermal compressibility (psi⁻¹).

    From Osif (1988) correlation.
    t: Temperature (°F)
    """
    A = 3.8546 - 0.00134 * p
    B = -0.01052 + 4.77e-7 * p
    C = 3.9267e-5 - 8.8e-10 * p
    return (A + B * (t - 460) + C * (t - 460) ** 2) / 1e6


def cf(porosity: float, p: float) -> float:
    """Formation compressibility (psi⁻¹).

    From Hall (1953) correlation.
    """
    return 1.87e-6 / (porosity ** 0.87) if porosity > 0 else 3e-6


def mu_w(t: float, salinity_ppm: float = 0.0) -> float:
    """Water viscosity (cp) from McCain correlation."""
    A = 109.574 - 8.40564 * (t - 460) + 0.313314 * (t - 460) ** 2
    A += 8.72213e-3 * (t - 460) ** 3
    mu_w1 = A / (1000 + A)
    if salinity_ppm > 0:
        s = salinity_ppm / 1e6
        return mu_w1 * (1 + 0.12 * s * math.exp(-0.055 * (t - 460)))
    return mu_w1