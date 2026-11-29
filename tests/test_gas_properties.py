from src.gas_properties import *
from pytest import approx

def test_enthalpy():

    """Tests the enthalpy function for known temperature
    and fuel fraction inputs.
    """

    assert h(300, 0) / 1000 == approx(300.13, rel=2e-4)
    assert h(500, 0) / 1000 == approx(502.83, rel=2e-4)
    assert h(600, 0.0338) / 1000 == approx(623.96, rel=2e-4)
    assert h(500, 0.0676) / 1000 == approx(527.09, rel=2e-4)

def test_consistency_h_cp():

    """Checks that the slope of the h(T) function is ~ c_p.
    """

    T = 1000

    assert h(T + 0.5, 0.02) - h(T - 0.5, 0.02) == approx(cp(T, 0.02), rel=1e-6)

def test_consistency_phi_cp():

    """Checks that the slope of the phi(T) is ~ c_p / T.
    """

    T = 1000

    assert phi(T + 0.5, 0.02) - phi(T - 0.5, 0.02) == approx(cp(T, 0.02) / T, rel=1e-6)

def test_R_sanity():

    """Sanity check that R_gas(0) = 287.0 J/kg*K
    """

    assert R_gas(0) == approx(287.0, rel=1e-4)

def test_T_from_h_round_trip():

    """Going T -> h -> T returns the starting temperature."""

    for T, f in [(300, 0), (900, 0.02), (1600, 0.03)]:

        assert T_from_h(h(T, f), f) == approx(T, rel=1e-8)


def test_T_from_phi_round_trip():

    """Going T -> phi -> T returns the starting temperature."""

    for T, f in [(300, 0), (900, 0.02), (1600, 0.03)]:
        
        assert T_from_phi(phi(T, f), f) == approx(T, rel=1e-8)