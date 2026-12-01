from pytest import approx
from src.validation import validate


def test_validate_nominal():

    """validate() at nominal inputs reproduces the real gas regression
    results (commit aa10c6c)."""

    inputs = {

        "T0": 288.15,
        "P0": 101325,
        "H_b": 42.8e6,
        "pi_f": 1.6,
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,
        "pi_n": 0.995,
    }

    T_t4, errors = validate(inputs)

    assert T_t4 == approx(1578.42, rel=1e-5)
    assert errors == approx([-1.449, -17.671, -33.480], rel=1e-3)