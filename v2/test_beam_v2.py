"""Closed-form textbook verification suite for v2/beam_plots.py."""

import math
from beam_plots import solve_beam


def approx(actual: float, expected: float, tol: float = 1e-3, label: str = ""):
    assert math.isclose(actual, expected, rel_tol=tol, abs_tol=tol), (
        f"{label}: expected {expected}, got {actual}"
    )


def test_ss_central_point_load():
    # M_max = PL/4, delta_max = PL^3 / (48 EI)
    res = solve_beam(L=4.0, b_mm=200.0, d_mm=400.0, P=40.0, a=2.0, w=0.0, beam_type="ss", EI=20000.0)
    approx(res["ra"], 20.0, label="R_A")
    approx(res["rb"], 20.0, label="R_B")
    approx(res["m_max"], 40.0, label="M_max")
    approx(res["sigma_max"], 7.50, label="sigma_max")
    approx(res["d_max_mm"], (40.0 * 4.0**3 / (48.0 * 20000.0)) * 1000.0, tol=5e-3, label="delta_max")


def test_ss_full_udl():
    # M_max = wL^2/8, delta_max = 5 w L^4 / (384 EI)
    res = solve_beam(L=6.0, b_mm=230.0, d_mm=450.0, P=0.0, a=0.0, w=12.0, beam_type="ss", EI=30000.0)
    approx(res["ra"], 36.0, label="R_A")
    approx(res["m_max"], 54.0, tol=5e-3, label="M_max")
    approx(res["d_max_mm"], (5.0 * 12.0 * 6.0**4 / (384.0 * 30000.0)) * 1000.0, tol=5e-3, label="delta_max")


def test_ss_combined_load():
    res = solve_beam(L=6.0, b_mm=230.0, d_mm=450.0, P=30.0, a=2.0, w=10.0, beam_type="ss", EI=25000.0)
    approx(res["ra"], 50.0, label="R_A")
    approx(res["rb"], 40.0, label="R_B")
    approx(res["m_max"], 80.0, label="M_max")
    approx(res["sigma_max"], 10.306, tol=5e-3, label="sigma_max")


def test_cantilever_tip_point_load():
    # M_fixed = -PL, delta_tip = PL^3 / (3 EI)
    res = solve_beam(L=3.0, b_mm=200.0, d_mm=400.0, P=15.0, a=3.0, w=0.0, beam_type="cantilever", EI=18000.0)
    approx(res["ra"], 15.0, label="R_A")
    approx(res["ma"], -45.0, label="M_A")
    approx(res["m_max"], -45.0, label="M_max")
    approx(res["d_max_mm"], (15.0 * 3.0**3 / (3.0 * 18000.0)) * 1000.0, label="delta_tip")


def test_cantilever_full_udl_plus_eccentric_point():
    # L=4, P=20 @ 3m, w=8 kN/m, EI=25000
    res = solve_beam(L=4.0, b_mm=250.0, d_mm=450.0, P=20.0, a=3.0, w=8.0, beam_type="cantilever", EI=25000.0)
    approx(res["ra"], 52.0, label="R_A")
    approx(res["ma"], -124.0, label="M_A")
    approx(res["sigma_max"], 14.696, tol=5e-3, label="sigma_max")
    approx(res["d_max_mm"], 21.04, tol=5e-3, label="delta_tip")


def test_ss_distributed_external_moment():
    # Prof. Eric M. Hernandez's test case: uniform CW m0 along full span of SS beam
    # dM/dx = V(x) + m0 => R_A = -m0, R_B = +m0, V(x) = -m0, M(x) == 0, delta(x) == 0!
    res = solve_beam(L=6.0, b_mm=230.0, d_mm=450.0, P=0.0, a=0.0, w=0.0, beam_type="ss", EI=25000.0, m0=10.0)
    approx(res["ra"], -10.0, label="R_A")
    approx(res["rb"], 10.0, label="R_B")
    approx(res["v_max"], -10.0, label="V_max")
    approx(res["m_max"], 0.0, label="M_max == 0")
    approx(res["sigma_max"], 0.0, label="sigma_max == 0")
    approx(res["d_max_mm"], 0.0, label="delta_max == 0")


def test_cantilever_distributed_external_moment():
    # Cantilever fixed at x = 0 under uniform CW m0:
    # R_A = 0, V(x) == 0, M(x) = -m0(L-x), delta_tip = m0*L^3 / (3*EI)
    res = solve_beam(L=4.0, b_mm=250.0, d_mm=450.0, P=0.0, a=0.0, w=0.0, beam_type="cantilever", EI=25000.0, m0=10.0)
    approx(res["ra"], 0.0, label="R_A")
    approx(res["ma"], -40.0, label="M_A")
    approx(res["m_max"], -40.0, label="M_max")
    approx(res["d_max_mm"], (10.0 * 4.0**3 / (3.0 * 25000.0)) * 1000.0, tol=5e-3, label="delta_tip")


if __name__ == "__main__":
    test_ss_central_point_load()
    test_ss_full_udl()
    test_ss_combined_load()
    test_cantilever_tip_point_load()
    test_cantilever_full_udl_plus_eccentric_point()
    test_ss_distributed_external_moment()
    test_cantilever_distributed_external_moment()
    print("All 7 textbook beam verification tests passed.")
