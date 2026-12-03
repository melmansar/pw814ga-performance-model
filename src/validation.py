"""Validation runs for the real gas PW814GA model.

Calibrates at takeoff, then predicts fuel flow at 85, 30 and 7%
thrust and compares with the ICAO databank (UID 01P22PW141).
Used by the regression test and the sensitivity study.
"""

from scipy.optimize import brentq

from src.cycle import *

THRUST = 68631.586          # N, databank rated thrust
FUEL_FLOW = 0.6720777       # kg/s, databank takeoff fuel flow
DATABANK = {0.85: 0.5556127, 0.30: 0.1983288, 0.07: 0.0696408}

NOMINAL = {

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

# (low, high, source). Table 6-2 level 4 is the best listed, so those
# inputs only vary downward (level 3) from nominal.

RANGES = {

    "e_f":        (0.86, 0.89, "Mattingly Table 6-2, levels 3 to 4"),
    "e_c":        (0.88, 0.90, "Mattingly Table 6-2, levels 3 to 4"),
    "e_t":        (0.87, 0.89, "Mattingly Table 6-2, levels 3 to 4 (cooled)"),
    "pi_b":       (0.94, 0.95, "Mattingly Table 6-2, levels 3 to 4"),
    "eta_b":      (0.98, 0.99, "Mattingly Table 6-2, levels 3 to 4"),
    "pi_n":       (0.98, 0.995, "Mattingly Table 6-2, levels 3 to 4 (type D)"),
    "pi_booster": (2.0, 2.8, "Mattingly Table 9-6, lower half"),
    "pi_mixer":   (0.95, 0.98, "Mattingly pi_M,max pp. 429, 556 (friction only)"),

}


def find_thrust_point(inputs, ref, target_thrust, T_start, x_start, step=25, min_step=1):

    """Lower Tt4 in steps from T_start until thrust drops below
    target_thrust, then solve exactly inside the last step.

    If a step fails to converge, the step is halved and retried, down
    to min_step. Small steps keep the solver's starting guess close to
    the answer, which is what makes low power points converge.
    Returns (results, x) at the target thrust.
    """

    T_high, x = T_start, x_start

    while True:

        try:

            T_low = T_high - step
            result_low, x_low = off_design_real(inputs, ref, T_low, x)

        except (ValueError, RuntimeError):

            step = step / 2

            if step < min_step:

                raise RuntimeError(f"Off design failed below T_t4 = {T_high:.1f} K")
            
            continue

        if result_low["thrust"] < target_thrust:

            break

        T_high, x = T_low, x_low

    x_bracket = list(x)

    def mismatch(T_t4):

        result, _ = off_design_real(inputs, ref, T_t4, x_bracket)

        return result["thrust"] - target_thrust

    T_t4 = brentq(mismatch, T_low, T_high)

    return off_design_real(inputs, ref, T_t4, x_bracket)

def validate(inputs, Tt4_low=1300, Tt4_high=1900):

    """Calibrate the real gas model at takeoff and predict fuel flow at
    85, 30 and 7% thrust.

    Returns (calibrated T_t4 [K], list of 3 errors [%]), where
    error = 100 * (model - databank) / databank.
    Raises an error if any point fails to converge.
    """
    inputs = dict(inputs)     # copy, so the caller's dictionary isn't changed

    # 1. calibrate at takeoff
    inputs["T_t4"] = calibrate_Tt4(inputs, FUEL_FLOW / THRUST, low=Tt4_low, high=Tt4_high, cycle_func=cycle_pw814ga_real)
    inputs["pi_f"] = solve_pi_f(inputs, cycle_func=cycle_pw814ga_real)
    ref = reference_point_real(inputs, THRUST)

    # 2. step down through the three databank points
    x = [ref["pi_f"], inputs["alpha"], ref["T_t45"] / ref["T_t4"], ref["T_t5"] / ref["T_t45"], ref["m_core"]]
    T_t4 = ref["T_t4"]
    errors = []

    for fraction, fuel_real in DATABANK.items():

        result, x = find_thrust_point(inputs, ref, fraction * THRUST, T_t4, x)
        T_t4 = result["T_t4"]
        errors.append(100 * (result["fuel_flow"] - fuel_real) / fuel_real)

    return inputs["T_t4"], errors