"""Gas Z-factor via Papay (1968) correlation.

Simpler than DAK with acceptable accuracy for engineering work.
"""
import math


def z_factor(p: float, t_r: float, gamma_g: float = 0.7,
             co2: float = 0.0, h2s: float = 0.0,
             n2: float = 0.0) -> float:
    """Compressibility factor from Papay (dimensionless).

    Args:
        p: Pressure (psia)
        t_r: Temperature (°Rankine = °F + 459.67)
        gamma_g: Gas specific gravity (air = 1)
        co2, h2s, n2: Impurity mole fractions (Papay ignores them)
    """
    ppc = 756.8 - 131.07 * gamma_g - 3.6 * gamma_g ** 2
    tpc = 169.2 + 349.50 * gamma_g - 74.0 * gamma_g ** 2
    pr = p / ppc
    tr = t_r / tpc
    if pr <= 0 or tr <= 0:
        return 1.0
    a = 0.9813 * tr
    b = 0.8157 * tr
    return 1.0 - 3.52 * pr / (10 ** a) + 0.274 * pr ** 2 / (10 ** b)