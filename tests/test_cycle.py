from pytest import approx
from src.cycle import cycle, cycle_pw814ga, solve_pi_f, calibrate_Tt4, off_design, reference_point, throttle, cycle_pw814ga_real, reference_point_real, off_design_real

def test_cycle_mattingly():

    """Tests full separate exhaust turbofan against Mattingly Example 7-6.

    Inputs converted to SI. Expected values from pp. 398 to 400,
    final results converted to SI.

    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6.
    """

    inputs = {

        "M0": 0.8,
        "T0": 390 / 1.8,              
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 0.240 * 4186.8,        
        "cp_t": 0.276 * 4186.8,       
        "H_b": 18400 * 2326,          
        "pi_d": 0.99,
        "pi_b": 0.96,
        "pi_n": 0.99,
        "pi_fn": 0.99,
        "e_c": 0.90,
        "e_f": 0.89,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "P0_over_P9": 0.9,
        "P0_over_P19": 0.9,
        "T_t4": 3000 / 1.8,            
        "pi_c": 36,
        "pi_f": 1.7,
        "alpha": 8,

    }

    r = cycle(inputs)

    assert r["f"] == approx(0.02868, rel=1e-3)
    assert r["tau_t"] == approx(0.54866, rel=1e-3)
    assert r["Pt9_over_P9"] == approx(3.066, rel=1e-3)
    assert r["M9"] == approx(1.394, rel=1e-3)
    assert r["V9_over_a0"] == approx(2.427, rel=1e-3)
    assert r["M19"] == approx(1.154, rel=1e-3)
    assert r["V19_over_a0"] == approx(1.186, rel=1e-3)


    assert r["specific_thrust"] == approx(18.02 * 9.80665, rel=1e-3)    
    assert r["specific_fuel_consumption"] == approx(0.6366 * 0.4535924 / (3600 * 4.448222), rel=1e-3)

def test_cycle_pw814ga_crosscheck():

    """PW814GA cycle at sea level static with placeholder pi_f and Tt4.

    Expected values come from an independent implementation of the same
    equations (cross check, not validation).
    
    Inputs: Mattingly Table 6-2 level 4 (p. 363), databank UID 01P22PW141 (OPR, bypass ratio), booster from Table 9-6.

    pi_f = 1.6 and Tt4 = 1600 K are placeholders until calibration.
    """

    inputs = {

        "T0": 288.15,           # K, ISA sea level
        "P0": 101325,           # Pa, ISA sea level
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 1004.8,         # J/(kg K)
        "cp_t": 1155.6,         # J/(kg K)
        "H_b": 42.8e6,         # J/kg
        "pi_f": 1.6,            # placeholder
        "pi_booster": 2.4,
        "OPR": 33.56,
        "alpha": 5.707,
        "T_t4": 1600,            # K, placeholder
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,           # placeholder, needs a source
        "pi_n": 0.995,

    }

    r = cycle_pw814ga(inputs)

    assert r["P_t3"] / inputs["P0"] == approx(33.56, rel=1e-6)
    assert r["T_t3"] == approx(880.511, rel=1e-4)
    assert r["f"] == approx(0.023794, rel=1e-4)
    assert r["T_t45"] == approx(1224.185, rel=1e-4)
    assert r["T_t5"] == approx(862.071, rel=1e-4)
    assert r["P_t5"] == approx(196349.6, rel=1e-4)
    assert r["T_t6A"] == approx(425.210, rel=1e-4)
    assert r["Pt16_over_Pt6"] == approx(0.82567, rel=1e-4)
    assert r["choked"] == True
    assert r["V9"] == approx(376.640, rel=1e-4)
    assert r["specific_thrust"] == approx(378.579, rel=1e-4)
    assert r["specific_fuel_consumption"] == approx(9.3711e-6, rel=1e-4)

def test_solve_pi_f():

    """Solved fan pressure ratio balances the mixer pressures."""

    inputs = {

        "T0": 288.15,           # K, ISA sea level
        "P0": 101325,           # Pa, ISA sea level
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 1004.8,         # J/(kg K)
        "cp_t": 1155.6,         # J/(kg K)
        "H_b": 42.8e6,         # J/kg
        "pi_f": 1.6,            # placeholder
        "pi_booster": 2.4,
        "OPR": 33.56,
        "alpha": 5.707,
        "T_t4": 1600,            # K, placeholder
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,           # placeholder, needs a source
        "pi_n": 0.995,

    }

    pi_f = solve_pi_f(inputs)
    inputs["pi_f"] = pi_f
    r = cycle_pw814ga(inputs)

    assert r["Pt16_over_Pt6"] == approx(1.0, rel=1e-6)
    assert pi_f == approx(1.6817, rel=1e-4)

def test_calibrate_Tt4():

    """Checks calibration function provides the correct fuel flow value provided by the databank.
    """

    inputs = {

        "T0": 288.15,           # K, ISA sea level
        "P0": 101325,           # Pa, ISA sea level
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 1004.8,         # J/(kg K)
        "cp_t": 1155.6,         # J/(kg K)
        "H_b": 42.8e6,         # J/kg
        "pi_f": 1.6,            # placeholder
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,            # K, placeholder
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,           # placeholder, needs a source
        "pi_n": 0.995,

    }

    T_t4 = calibrate_Tt4(inputs, 0.67208 / 68631.6)

    assert T_t4 == approx(1396.92, rel=1e-3)

    inputs["T_t4"] = T_t4
    inputs["pi_f"] = solve_pi_f(inputs)
    r = cycle_pw814ga(inputs)

    m_dot = 68631.6 / r["specific_thrust"]
    fuel_flow = m_dot * r["f"] / (1 + inputs["alpha"])

    assert fuel_flow == approx(0.67208, rel=1e-5)

def test_off_design_at_takeoff():
    """At the takeoff Tt4, off design must give back the takeoff point.

    The solver starts 3% away from the answer, so this checks that it
    really converges, not just that it accepts the right answer.
    """

    inputs = { 
        
        "T0": 288.15,
        "P0": 101325,
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 1004.8,
        "cp_t": 1155.6,
        "H_b": 42.8e6,
        "pi_f": 1.6,            # placeholder, solved below
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,           # placeholder, calibrated below
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,
        "pi_n": 0.995,
            
    }

    thrust = 68631.586
    fuel_flow = 0.6720777

    inputs["T_t4"] = calibrate_Tt4(inputs, fuel_flow / thrust)
    inputs["pi_f"] = solve_pi_f(inputs)
    ref = reference_point(inputs, thrust)

    # takeoff values of the 4 unknowns
    tau_lpt_ref = ref["T_t5"] / ref["T_t45"]
    exact = [ref["pi_f"], inputs["alpha"], tau_lpt_ref, ref["m_core"]]

    # start 3% off
    guess = [0.97 * v for v in exact]

    result, x = off_design(inputs, ref, ref["T_t4"], guess)

    assert result["thrust"] == approx(thrust, rel=1e-5)
    assert result["fuel_flow"] == approx(fuel_flow, rel=1e-5)
    assert result["pi_f"] == approx(ref["pi_f"], rel=1e-5)
    assert result["alpha"] == approx(inputs["alpha"], rel=1e-5)

def test_validation_regression():

    """Locks in the validation results from commit 3076859
    (constant cp, no cooling air, Mattingly fixed area turbine method).

    If a model change moves these, this test fails on purpose: update
    the numbers here and in docs/validation-report.txt together.
    """

    inputs = { 
            
        "T0": 288.15,
        "P0": 101325,
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 1004.8,
        "cp_t": 1155.6,
        "H_b": 42.8e6,
        "pi_f": 1.6,            # placeholder, solved below
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,           # placeholder, calibrated below
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,
        "pi_n": 0.995,
                
    }

    thrust = 68631.586
    inputs["T_t4"] = calibrate_Tt4(inputs, 0.6720777 / thrust)
    inputs["pi_f"] = solve_pi_f(inputs)
    ref = reference_point(inputs, thrust)

    x = [ref["pi_f"], inputs["alpha"], ref["T_t5"] / ref["T_t45"], ref["m_core"]]
    T_high = ref["T_t4"]
    expected = {0.85: 0.55657, 0.30: 0.19256, 0.07: 0.074142}

    for fraction, fuel_expected in expected.items():

        result, x = throttle(inputs, ref, fraction * thrust, x, 600, T_high)
        T_high = result["T_t4"]

        assert result["fuel_flow"] == approx(fuel_expected, rel=1e-4)

def test_validation_regression_real():

    """Locks in the real gas validation results from commit aa10c6c.
    30% and 7% fail their tolerances; this records the current model,
    not a pass. If a model change moves these, update the numbers here
    and in docs/validation-report.txt together.
    """

    inputs = { 
            
        "T0": 288.15,
        "P0": 101325,
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 1004.8,
        "cp_t": 1155.6,
        "H_b": 42.8e6,
        "pi_f": 1.6,            # placeholder, solved below
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,           # placeholder, calibrated below
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,
        "pi_n": 0.995,
                
    }

    thrust = 68631.586
    fuel_flow = 0.6720777

    inputs["T_t4"] = calibrate_Tt4(inputs, fuel_flow / thrust, cycle_func=cycle_pw814ga_real)
    inputs["pi_f"] = solve_pi_f(inputs, cycle_func=cycle_pw814ga_real)
    ref = reference_point_real(inputs, thrust)

    x = [ref["pi_f"], inputs["alpha"], ref["T_t45"] / ref["T_t4"], ref["T_t5"] / ref["T_t45"], ref["m_core"]]
    
    T_high = ref["T_t4"]

    expected = {0.85: 0.547560, 0.30: 0.163282, 0.07: 0.046325}

    for fraction, fuel_expected in expected.items():

        result, x = throttle(inputs, ref, fraction * thrust, x, 650, T_high, off_func=off_design_real)
        
        T_high = result["T_t4"]

        assert result["fuel_flow"] == approx(fuel_expected, rel=1e-4)

def test_cycle_pw814ga_real():

    """Tests real gas properties PW814GA cycle functions
    using known inputs and outputs.
    """

    inputs = { 
            
        "T0": 288.15,
        "P0": 101325,
        "H_b": 42.8e6,
        "pi_f": 1.6,            # placeholder, solved below
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,           # placeholder, calibrated below
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,
        "pi_n": 0.995,
                
    }

    r = cycle_pw814ga_real(inputs)

    assert r["T_t3"] == approx(849.42, rel=1e-4)
    assert r["f"] == approx(0.023146, rel=1e-4)
    assert r["T_t45"] == approx(1259.59, rel=1e-4)
    assert r["T_t5"] == approx(911.23, rel=1e-4)
    assert r["Pt16_over_Pt6"] == approx(0.74234, rel=1e-4)
    assert r["choked"] == True
    assert r["specific_thrust"] == approx(407.775, rel=1e-4)
    assert r["specific_fuel_consumption"] == approx(8.4633e-6, rel=1e-4)

def test_reference_point_real():

    """Tests real gas properties reference point function.
    """

    inputs = { 
                
        "T0": 288.15,
        "P0": 101325,
        "H_b": 42.8e6,
        "pi_f": 1.6,            # placeholder, solved below
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,           # placeholder, calibrated below
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,
        "pi_n": 0.995,
                    
    }

    thrust = 68631.586
    fuel_flow = 0.6720777

    inputs["T_t4"] = calibrate_Tt4(inputs, fuel_flow / thrust, cycle_func=cycle_pw814ga_real)
    inputs["pi_f"] = solve_pi_f(inputs, cycle_func=cycle_pw814ga_real)

    ref = reference_point_real(inputs, thrust)

    assert ref["T_t4"] == approx(1578.42, rel=1e-5)
    assert ref["m_core"] == approx(30.0000, rel=1e-4)
    assert ref["A9"] == approx(0.61898, rel=1e-4)

def test_off_design_real_at_takeoff():

    """At the takeoff Tt4, off design must give back the takeoff point.

    The solver starts 3% away from the answer, so this checks that it
    really converges, not just that it accepts the right answer.

    Uses off design function with real gas properties.
    """

    inputs = { 
        
        "T0": 288.15,
        "P0": 101325,
        "gamma_c": 1.4,
        "gamma_t": 1.33,
        "cp_c": 1004.8,
        "cp_t": 1155.6,
        "H_b": 42.8e6,
        "pi_f": 1.6,            # placeholder, solved below
        "pi_booster": 2.4,
        "OPR": 33.5597,
        "alpha": 5.70668,
        "T_t4": 1600,           # placeholder, calibrated below
        "e_f": 0.89,
        "e_c": 0.90,
        "e_t": 0.89,
        "eta_b": 0.99,
        "eta_m": 0.99,
        "pi_b": 0.95,
        "pi_mixer": 0.98,
        "pi_n": 0.995,
            
    }

    thrust = 68631.586
    fuel_flow = 0.6720777

    inputs["T_t4"] = calibrate_Tt4(inputs, fuel_flow / thrust, cycle_func=cycle_pw814ga_real)
    inputs["pi_f"] = solve_pi_f(inputs, cycle_func=cycle_pw814ga_real)
    ref = reference_point_real(inputs, thrust)

    # takeoff values of the 4 unknowns
    tau_hpt_ref = ref["T_t45"] / ref["T_t4"]
    tau_lpt_ref = ref["T_t5"] / ref["T_t45"]
    exact = [ref["pi_f"], inputs["alpha"], tau_hpt_ref, tau_lpt_ref, ref["m_core"]]

    # start 3% off
    guess = [0.97 * v for v in exact]

    result, x = off_design_real(inputs, ref, ref["T_t4"], guess)

    assert result["thrust"] == approx(thrust, rel=1e-5)
    assert result["fuel_flow"] == approx(fuel_flow, rel=1e-5)
    assert result["pi_f"] == approx(ref["pi_f"], rel=1e-5)
    assert result["alpha"] == approx(inputs["alpha"], rel=1e-5)