"""haql-pvt — PVT fluid property correlations for reservoir engineering."""

from .oil import (
    rs_standing, rs_standing_inv, bo_standing,
    rs_vasquez_beggs, bo_vasquez_beggs,
    mu_o_beggs_robinson, gamma_o_from_api, api_from_gamma_o,
)
from .zfactor import z_factor
from .mu_gas import mu_g
from .water import bw, cw, cf, mu_w
from .fluid import BlackOilFluid, GasFluid

__all__ = [
    "rs_standing", "rs_standing_inv", "bo_standing",
    "rs_vasquez_beggs", "bo_vasquez_beggs",
    "mu_o_beggs_robinson", "gamma_o_from_api", "api_from_gamma_o",
    "z_factor", "mu_g",
    "bw", "cw", "cf", "mu_w",
    "BlackOilFluid", "GasFluid",
]

__version__ = "0.1.0"