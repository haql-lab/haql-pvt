"""Black-oil fluid model using correlation-based PVT."""

from .oil import (
    rs_standing, rs_standing_inv, bo_standing,
    rs_vasquez_beggs, bo_vasquez_beggs,
    mu_o_beggs_robinson, gamma_o_from_api,
)
from .zfactor import z_factor
from .mu_gas import mu_g


class BlackOilFluid:
    """Black-oil fluid with correlation-based PVT calculations.

    Args:
        api: Oil API gravity (default 35)
        gamma_g: Gas specific gravity (default 0.7)
        gamma_g_sep: Gas gravity at separator (default 0.7)
        p_sep: Separator pressure (default 100 psia)
        temp_f: Reservoir temperature in °F (default 200)
        rs_corr: 'standing' or 'vasquez_beggs'
        bo_corr: 'standing' or 'vasquez_beggs'
    """

    def __init__(self, api: float = 35.0, gamma_g: float = 0.7,
                 gamma_g_sep: float = 0.7, p_sep: float = 100.0,
                 temp_f: float = 200.0,
                 rs_corr: str = "standing",
                 bo_corr: str = "standing"):
        self.api = api
        self.gamma_g = gamma_g
        self.gamma_g_sep = gamma_g_sep
        self.p_sep = p_sep
        self.temp_f = temp_f
        self.temp_r = temp_f + 459.67
        self.gamma_o = gamma_o_from_api(api)
        self._rs_corr = rs_corr
        self._bo_corr = bo_corr

        self.pb: float = 0.0  # bubble-point (psia)
        self.rsb: float = 0.0  # Rs at Pb (SCF/STB)

    @property
    def rs_func(self):
        if self._rs_corr == "vasquez_beggs":
            return lambda p: rs_vasquez_beggs(
                p, self.temp_f, self.api, self.gamma_g_sep, self.p_sep)
        return lambda p: rs_standing(p, self.temp_f, self.api, self.gamma_g)

    @property
    def bo_func(self):
        if self._bo_corr == "vasquez_beggs":
            return lambda rs: bo_vasquez_beggs(
                rs, self.api, self.gamma_g_sep, self.temp_f, self.p_sep)
        return lambda rs: bo_standing(rs, self.gamma_g, self.gamma_o, self.temp_f)

    def rs(self, p: float) -> float:
        """Solution GOR at pressure p (SCF/STB)."""
        if self.pb > 0 and p >= self.pb:
            return self.rsb
        return self.rs_func(p)

    def bo(self, p: float) -> float:
        """Oil FVF at pressure p (RB/STB)."""
        rs = self.rs(p)
        return self.bo_func(rs)

    def mu_o(self, p: float) -> float:
        """Oil viscosity (cp)."""
        rs = self.rs(p)
        return mu_o_beggs_robinson(p, self.pb, rs, self.api, self.temp_f)

    def mu_g(self, p: float) -> float:
        """Gas viscosity (cp)."""
        z = self.z_factor(p)
        return mu_g(p, self.temp_r, self.gamma_g, z)

    def z_factor(self, p: float) -> float:
        """Gas Z-factor."""
        return z_factor(p, self.temp_r, self.gamma_g)

    def bg(self, p: float) -> float:
        """Gas FVF (RB/SCF)."""
        z = self.z_factor(p)
        return 0.00504 * z * self.temp_r / p if p > 0 else 0

    def rv(self, p: float) -> float:
        """Vaporized oil in gas phase (STB/SCF). Typically 0 for black oil."""
        return 0.0

    def set_bubble_point(self, rsb: float):
        """Set bubble-point Rs (SCF/STB) and compute Pb."""
        self.rsb = rsb
        if self._rs_corr != "vasquez_beggs":
            self.pb = rs_standing_inv(rsb, self.temp_f, self.api, self.gamma_g)

    def summary(self) -> str:
        lines = [
            f"BlackOilFluid(api={self.api}, gamma_g={self.gamma_g}, T={self.temp_f}°F)",
            f"  gamma_o = {self.gamma_o:.4f}",
        ]
        if self.pb > 0:
            lines.append(f"  Pb      = {self.pb:.0f} psia")
            lines.append(f"  Rsb     = {self.rsb:.0f} SCF/STB")
        return "\n".join(lines)


class GasFluid:
    """Dry/wet gas fluid.

    Args:
        gamma_g: Gas specific gravity (default 0.7)
        temp_f: Reservoir temperature in °F (default 200)
        co2, h2s, n2: Mole fraction impurities
    """

    def __init__(self, gamma_g: float = 0.7, temp_f: float = 200.0,
                 co2: float = 0.0, h2s: float = 0.0, n2: float = 0.0):
        self.gamma_g = gamma_g
        self.temp_f = temp_f
        self.temp_r = temp_f + 459.67
        self.co2 = co2
        self.h2s = h2s
        self.n2 = n2

    def z_factor(self, p: float) -> float:
        return z_factor(p, self.temp_r, self.gamma_g, self.co2, self.h2s, self.n2)

    def bg(self, p: float) -> float:
        z = self.z_factor(p)
        return 0.00504 * z * self.temp_r / p if p > 0 else 0

    def mu_g(self, p: float) -> float:
        z = self.z_factor(p)
        return mu_g(p, self.temp_r, self.gamma_g, z)

    def cg(self, p: float) -> float:
        """Gas isothermal compressibility (psi⁻¹)."""
        z = self.z_factor(p)
        return 1 / p - 1 / z * 0  # simplified; full derivative would be needed
        # For now: cg ≈ 1/p for ideal gas, corrected by Z

    def summary(self) -> str:
        return (
            f"GasFluid(gamma_g={self.gamma_g}, T={self.temp_f}°F, "
            f"CO2={self.co2:.1%}, H2S={self.h2s:.1%}, N2={self.n2:.1%})"
        )