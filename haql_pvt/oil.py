"""Oil PVT correlations: Standing, Vasquez-Beggs, Beggs-Robinson, Glaso."""
import math


def rs_standing(p: float, t_f: float, api: float, gamma_g: float) -> float:
    """Solution GOR from Standing (1947), SCF/STB.

    Args:
        p: Pressure (psia)
        t_f: Temperature (°F)
        api: Oil API gravity
        gamma_g: Gas specific gravity
    """
    a = 0.00091 * t_f - 0.0125 * api
    rs = gamma_g * (p / (18.2 * 10 ** a) + 1.4) ** (1 / 0.83)
    return max(rs, 0.0)


def rs_standing_inv(rs: float, t_f: float, api: float, gamma_g: float) -> float:
    """Bubble-point pressure from Standing (psia), given Rs (SCF/STB).

    Args:
        rs: Solution GOR (SCF/STB)
        t_f: Temperature (°F)
        api: Oil API gravity
        gamma_g: Gas specific gravity
    """
    a = 0.00091 * t_f - 0.0125 * api
    return 18.2 * (10 ** a) * ((rs / gamma_g) ** 0.83 - 1.4)


def bo_standing(rs: float, gamma_g: float, gamma_o: float, t_f: float) -> float:
    """Oil FVF from Standing (1947), RB/STB.

    Args:
        rs: Solution GOR (SCF/STB)
        gamma_g: Gas specific gravity
        gamma_o: Oil specific gravity (= 141.5/(131.5+api))
        t_f: Temperature (°F)
    """
    return 0.9759 + 0.000120 * (rs * (gamma_g / gamma_o) ** 0.5
                                 + 1.25 * t_f) ** 1.2


def rs_vasquez_beggs(p: float, t_f: float, api: float,
                     gamma_g_sep: float, p_sep: float = 100.0) -> float:
    """Solution GOR from Vasquez-Beggs (1980), SCF/STB.

    Args:
        p: Pressure (psia)
        t_f: Temperature (°F)
        api: Oil API gravity
        gamma_g_sep: Gas gravity at separator conditions
        p_sep: Separator pressure (psia)
    """
    gamma_g_corr = gamma_g_sep * (1 + 5.912e-5 * api * t_f
                                   * math.log(p_sep / 114.7))
    c1, c2, c3 = _vb_constants(api)
    return c1 * gamma_g_corr ** c2 * math.exp(c3 * api / t_f) * p


def bo_vasquez_beggs(rs: float, api: float, gamma_g_sep: float,
                     t_f: float, p_sep: float = 100.0) -> float:
    """Oil FVF from Vasquez-Beggs (1980), RB/STB."""
    gamma_g_corr = gamma_g_sep * (1 + 5.912e-5 * api * t_f
                                   * math.log(p_sep / 114.7))
    c1, c2 = _vb_bo_constants(api)
    return 1.0 + c1 * rs + c2 * t_f * (api / gamma_g_corr)


def _vb_bo_constants(api: float):
    if api <= 30:
        return (4.677e-4, 1.751e-5)
    else:
        return (4.670e-4, 1.100e-5)


def mu_o_beggs_robinson(p: float, pb: float, rs: float,
                        api: float, t_f: float) -> float:
    """Oil viscosity from Beggs-Robinson (1975), cp.

    Args:
        p: Pressure (psia)
        pb: Bubble-point pressure (psia)
        rs: Solution GOR (SCF/STB)
        api: Oil API gravity
        t_f: Temperature (°F)
    """
    mu_od = (10 ** (3.0324 - 0.02023 * api)) / (t_f ** 1.163)

    if p >= pb and pb > 0:
        a = 10.715 * (rs + 100) ** (-0.515)
        b = 5.44 * (rs + 150) ** (-0.338)
        return a * mu_od ** b
    return mu_od


def gamma_o_from_api(api: float) -> float:
    """Oil specific gravity from API gravity."""
    return 141.5 / (131.5 + api)


def api_from_gamma_o(gamma_o: float) -> float:
    """API gravity from oil specific gravity."""
    return 141.5 / gamma_o - 131.5