# haql-pvt — PVT Fluid Property Correlations

Black-oil PVT engine with industry-standard correlations. Zero dependencies.

## Correlations

| Property | Correlation | Source |
|----------|-------------|--------|
| Rs (solution GOR) | Standing (1947) | `rs_standing` |
| Rs (solution GOR) | Vasquez-Beggs (1980) | `rs_vasquez_beggs` |
| Bubble-point Pb | Standing (1947) | `rs_standing_inv` |
| Bo (oil FVF) | Standing (1947) | `bo_standing` |
| Bo (oil FVF) | Vasquez-Beggs (1980) | `bo_vasquez_beggs` |
| μo (oil viscosity) | Beggs-Robinson (1975) | `mu_o_beggs_robinson` |
| Z-factor | Papay (1968) | `z_factor` |
| μg (gas viscosity) | Lee-Gonzalez-Eakin (1966) | `mu_g` |
| Bg (gas FVF) | Derived from Z | `fluid.bg()` |
| Bw, cw, cf, μw | McCain / Hall | `water.py` |

## Quick Start

```python
from haql_pvt import BlackOilFluid

fluid = BlackOilFluid(api=35, temp_f=200, gamma_g=0.7)
fluid.set_bubble_point(600)  # Rsb = 600 SCF/STB

p = 3000  # psia
print(f"Rs  = {fluid.rs(p):.0f} SCF/STB")
print(f"Bo  = {fluid.bo(p):.4f} RB/STB")
print(f"μo  = {fluid.mu_o(p):.4f} cp")
print(f"μg  = {fluid.mu_g(p):.6f} cp")
print(f"Bg  = {fluid.bg(p):.6f} RB/SCF")
```

## Raw Functions

```python
from haql_pvt import rs_standing, bo_standing, z_factor, mu_g

rs = rs_standing(p=2000, t_f=200, api=35, gamma_g=0.7)
bo = bo_standing(rs, gamma_g=0.7, gamma_o=0.85, t_f=200)
z  = z_factor(p=2000, t_r=660, gamma_g=0.7)
mg = mu_g(p=2000, t_r=660, gamma_g=0.7, z=z)
```

## Units

| Variable | Unit |
|----------|------|
| Pressure | psia |
| Temperature | °F (oil), °R (gas) |
| Rs | SCF/STB |
| Bo, Bw | RB/STB |
| Bg | RB/SCF |
| Viscosity | cp |

## Repository

```
haql-lab/haql-pvt
```

## License

MIT. See [LICENSE](LICENSE).
