"""Verify PVT correlations against published reference data."""
import math
import sys
sys.path.insert(0, "/home/cakepc/Desktop/haql-pvt")

from haql_pvt import (
    rs_standing, bo_standing, rs_standing_inv,
    z_factor, mu_g, mu_o_beggs_robinson,
    gamma_o_from_api,
)

tol = 0.02  # 2% tolerance for correlations

def check(name, actual, expected, unit=""):
    if expected == 0:
        ok = abs(actual) < 1e-6
    else:
        rel = abs(actual - expected) / expected
        ok = rel < tol
    status = "✓" if ok else "✗"
    print(f"  {status} {name}: {actual:.4f} {unit} (expected {expected:.4f}, "
          f"err={abs(actual-expected)/expected*100:.1f}%)" if expected != 0
          else f"  {status} {name}: {actual:.4f} {unit}")
    return ok


def test_rs_standing():
    """Standing Table: API=35, gamma_g=0.7, T=200°F"""
    print("\n[ Standing Rs ]")
    ok = True
    # Pb = 2000 psia → Rs ~ 580 SCF/STB
    rs = rs_standing(2000, 200, 35, 0.7)
    ok &= check("Rs @ 2000 psi", rs, 580, "SCF/STB")
    # Pb = 3000 → Rs ~ 900
    rs = rs_standing(3000, 200, 35, 0.7)
    ok &= check("Rs @ 3000 psi", rs, 900, "SCF/STB")
    # Inverse: Rs = 580 → Pb ~ 2000
    pb = rs_standing_inv(580, 200, 35, 0.7)
    ok &= check("Pb from Rs=580", pb, 2000, "psi")
    return ok


def test_bo_standing():
    """Standing Bo: Rs=500, gamma_g=0.7, gamma_o=0.85, T=200°F"""
    print("\n[ Standing Bo ]")
    gamma_o = gamma_o_from_api(35)
    bo = bo_standing(500, 0.7, gamma_o, 200)
    return check("Bo", bo, 1.25, "RB/STB")


def test_z_factor():
    """DAK Z-factor: Sutton (2007) reference."""
    print("\n[ Z-factor (DAK) ]")
    ok = True
    # T=200°F → 660°R
    z = z_factor(2000, 660, 0.7)
    ok &= check("Z @ 2000 psi, 200°F", z, 0.88)
    z = z_factor(5000, 660, 0.7)
    ok &= check("Z @ 5000 psi, 200°F", z, 0.93)
    return ok


def test_mu_g():
    """Lee-Gonzalez-Eakin gas viscosity."""
    print("\n[ Gas Viscosity ]")
    ok = True
    # T=200°F = 660°R
    mu = mu_g(2000, 660, 0.7, 0.88)
    ok &= check("μg @ 2000 psi", mu, 0.015, "cp")
    mu = mu_g(5000, 660, 0.7, 0.93)
    ok &= check("μg @ 5000 psi", mu, 0.025, "cp")
    return ok


def test_mu_o():
    """Beggs-Robinson oil viscosity: API=35, T=200°F."""
    print("\n[ Oil Viscosity ]")
    mu = mu_o_beggs_robinson(3000, 2500, 600, 35, 200)
    return check("μo @ 3000 psi, Rs=600", mu, 1.2, "cp")


if __name__ == "__main__":
    tests = [
        ("Standing Rs", test_rs_standing),
        ("Standing Bo", test_bo_standing),
        ("Z-factor DAK", test_z_factor),
        ("Gas viscosity", test_mu_g),
        ("Oil viscosity", test_mu_o),
    ]
    passed = 0
    for name, fn in tests:
        print(f"\n{'='*40}")
        print(f"  {name}")
        print(f"{'='*40}")
        if fn():
            print(f"  ✓ PASS")
            passed += 1
        else:
            print(f"  ✗ FAIL")
    print(f"\n{'='*40}")
    print(f"  {passed}/{len(tests)} passed")