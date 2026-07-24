"""Gas viscosity via Lee-Gonzalez-Eakin (1966) correlation."""
import math


def mu_g(p: float, t_r: float, gamma_g: float, z: float) -> float:
    """Gas viscosity (cp).

    Args:
        p: Pressure (psia)
        t_r: Temperature (°Rankine)
        gamma_g: Gas specific gravity
        z: Gas Z-factor
    """
    M = 28.97 * gamma_g
    rho = 0.04324 * p * gamma_g / (z * t_r)  # g/cm³
    K = (9.379 + 0.01607 * M) * t_r ** 1.5 / (209.2 + 19.26 * M + t_r)
    X = 3.448 + 986.4 / t_r + 0.01009 * M
    Y = 2.447 - 0.2224 * X
    return K * math.exp(X * rho ** Y) / 10000