from pytest import approx
from src.components import *
from src.cycle import *

def test_freestream_mattingly():

    """Tests the freestream function against known inputs and outputs
    
    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6, p. 398
    """

    tau_r, pi_r = freestream(0.8, 1.4)
    assert tau_r == approx(1.128, rel=1e-3)
    assert pi_r == approx(1.5243, rel=1e-3)

def test_freestream_static():

    tau_r, pi_r = freestream(0, 1.4)
    assert tau_r == 1
    assert pi_r == 1

def test_compress_compressor():

    """Tests the compressing function against known compressor inputs and outputs
        
    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6, p. 398
    """

    tau_c, eta_c = compress(36, 0.90, 1.4)

    assert tau_c == approx(3.119, rel=1e-3)
    assert eta_c == approx(0.842, rel=1e-3)

def test_compress_fan():

    """Tests the compressing function against known fan inputs and outputs
            
    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6, p. 398-399
    """

    tau_f, eta_f = compress(1.7, 0.89, 1.4)

    assert tau_f == approx(1.1857, rel=1e-3)
    assert eta_f == approx(0.882, rel=1e-3)

def test_burner_mattingly():

    """Tests the burner function against known inputs and outputs, using any consistent units
                
    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6, p. 398-399
    """

    T_t3 = 390 * 1.128 * 3.119

    f = burner(T_t3 = T_t3, T_t4 = 3000, cp_c = 0.240, cp_t = 0.276, eta_b = 0.99, H_b = 18400)

    assert f == approx(0.02868, rel=1e-3)

def test_expand_mattingly():

    """Tests the expansion function against known inputs and outputs, using any consistent units
                    
    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6, p. 398-399
    """

    pi_t, eta_t = expand(tau = 0.54866, e = 0.89, gamma = 1.33)

    assert pi_t == approx(0.06599, rel=1e-3)
    assert eta_t == approx(0.920, rel=1e-3)

def test_turbine_tau_mattingly():

    """Tests the turbine temperature ratio function against known inputs and outputs, using any consistent units
                        
    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6, p. 398-399
    """

    T_t2 = 390 * 1.128
    T_t3 = T_t2 * 3.119
    T_t13 = T_t2 * 1.1857

    W = 0.240 * ((T_t3 - T_t2) + 8*(T_t13 - T_t2))

    tau_t = turbine_tau(T_t4 = 3000, f = 0.02868, cp_t = 0.276, eta_m = 0.99, W = W)

    assert tau_t == approx(0.54866, rel=1e-3)

def test_nozzle():

    """Tests the nozzle function against known inputs and outputs, using any consistent units
                            
    Source: Mattingly, Elements of Gas Turbine Propulsion, Example 7-6, p. 398-399
    """

    M9, Tt9_over_T9 = nozzle(Pt_over_P = 3.066, gamma = 1.33)
    M19, Tt19_over_T19 = nozzle(Pt_over_P = 2.286, gamma = 1.4)

    assert M9 == approx(1.394, rel=1e-3)
    assert M19 == approx(1.154, rel=1e-3)

    assert (3000 * 0.54866 / 390) / Tt9_over_T9 == approx(3.196, rel=1e-3)
    assert (1.128 * 1.1857) / Tt19_over_T19 == approx(1.0561, rel=1e-3)

def test_mixer_no_bypass():

    """With no bypass air, the mixed stream is just the core stream.
    Hand check, no textbook source.
    """

    T_t6A, P_t6A, cp_6A, R_6A, gamma_6A = mixer(alpha_prime = 0, T_t6 = 1000, T_t16 = 350, cp_6 = 1150, cp_16 = 1005, R_6 = 287, R_16 = 287, P_t6 = 200000, pi_m = 1.0)

    assert T_t6A == approx(1000, rel=1e-3)
    assert cp_6A == approx(1150, rel=1e-3)
    assert P_t6A == approx(200000, rel=1e-3)


def test_mixer_equal_streams():

    """Equal amounts of the same gas: temperature is the plain average.
    Hand check, no textbook source.
    """

    T_t6A, P_t6A, cp_6A, R_6A, gamma_6A = mixer(alpha_prime = 1, T_t6 = 800, T_t16 = 400, cp_6 = 1000, cp_16 = 1000, R_6 = 287, R_16 = 287, P_t6 = 200000, pi_m = 1.0)

    assert T_t6A == approx(600, rel=1e-3)
    assert cp_6A == approx(1000, rel=1e-3)


def test_mixer_hand_calc():

    """Realistic case checked by hand calculation.
    """

    T_t6A, P_t6A, cp_6A, R_6A, gamma_6A  = mixer(alpha_prime = 5, T_t6 = 1000, T_t16 = 350, cp_6 = 1150, cp_16 = 1005, R_6 = 287, R_16 = 287, P_t6 = 200000, pi_m = 0.98)

    assert cp_6A == approx(1029.17, rel=1e-4)
    assert R_6A == approx(287, rel=1e-4)
    assert gamma_6A == approx(1.3867, rel=1e-4)
    assert T_t6A == approx(471.05, rel=1e-4)
    assert P_t6A == approx(196000, rel=1e-4)

def test_mass_flow_parameter_choked():

    """At M = 1, gamma = 1.4, R = 287: sqrt(1.4/287) * 1.2**-3 = 0.040418."""

    assert mass_flow_parameter(1.0, 1.4, 287) == approx(0.040418, rel=1e-4)

def test_reference_point():

    """Takeoff reference values for off design, cross checked against an
    independent run. Uses full databank values: thrust 68631.586 N,
    fuel flow 0.6720777 kg/s (UID 01P22PW141).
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

    thrust = 68631.586        # N
    fuel_flow = 0.6720777     # kg/s

    # 1. calibrate Tt4 and solve pi_f, same as in run_pw814ga.py
    inputs["T_t4"] = calibrate_Tt4(inputs, fuel_flow / thrust)
    inputs["pi_f"] = solve_pi_f(inputs)

    # 2. build the reference point
    ref = reference_point(inputs, thrust)

    # 3. compare with the independent run
    assert ref["m_core"] == approx(37.532, rel=1e-4)
    assert ref["A9"] == approx(0.92979, rel=1e-4)

def test_compress_real():

    """Tests the real compression function using real gas
    properties with known inputs and outputs.
    """

    T_t3, eta_c = compress_real(T_t_in = 300, pi = 15, e = 0.9)

    assert T_t3 == approx(695.51, rel=1e-4)
    assert eta_c == approx(0.8586, rel=1e-3)

def test_expand_real():

    """Tests the real expansion function using real gas
    properties with known inputs and outputs.
    """

    f = 0.0338
    T_t4 = 3000 / 1.8
    T_t5 = T_from_h(h(T_t4, f) - 100 * 2326, f)

    pi_t, eta_t = expand_real(T_t_in = T_t4, T_t_out = T_t5, e = 0.9, f = f)

    assert pi_t == approx(0.5650, rel=1e-3)
    assert eta_t == approx(0.9057, rel=1e-3)

def test_burner_real_energy_balance():

    """Energy in = energy out with the f from burner_real
    (Mattingly Eq. 6-35, p. 366).
    """
    T_t3, T_t4 = 880, 1400
    eta_b, H = 0.99, 42.8e6

    f = burner_real(T_t3, T_t4, eta_b, H)

    energy_in = h(T_t3, 0) + f * eta_b * H
    energy_out = (1 + f) * h(T_t4, f)

    assert energy_in == approx(energy_out, rel=1e-8)
    assert 0.015 < f < 0.035

def test_nozzle_critical():

    """Tests critical nozzle function."""

    T_star, Pt_over_P_star = nozzle_critical(T_t = 300, f = 0)

    assert T_star / 300 == approx(0.833, rel = 2e-3)
    assert Pt_over_P_star == approx(1.893, rel = 2e-3)

def test_nozzle_real_unchoked():

    """Air at 300 K, Pt/P0 = 1.5: close to the constant cp answer
    (T9 = 267.18 K, V9 = 256.77 m/s with gamma = 1.4, cp = 1004.5).
    """

    V9, T9, P9, choked, mass_flux = nozzle_real(1.5 * 101325, 300, 101325, 0)

    assert choked == False
    assert P9 == approx(101325)
    assert T9 == approx(267.18, rel=1e-3)
    assert V9 == approx(256.77, rel=1e-3)


def test_nozzle_real_choked():

    """Pt/P0 = 3 is above critical, so the exit is at Mach 1:
    exit speed must equal the speed of sound at T9.
    """

    f = 0.02
    V9, T9, P9, choked, mass_flux = nozzle_real(3 * 101325, 900, 101325, f)
    R = R_gas(f)
    gamma = cp(T9, f) / (cp(T9, f) - R)

    assert choked == True
    assert P9 > 101325
    assert V9 == approx((gamma * R * T9) ** 0.5, rel=1e-6)

def test_mixer_real_nobypass():

    """Checks real mixer function under no
    bypass condition."""

    alpha=0
    f=0.02
    T_t5=900
    T_t16=330
    P_t5 = 0
    pi_m = 0

    T_t6A, P_t6A, f_6A = mixer_real(alpha, f, T_t5, T_t16, P_t5, pi_m)

    assert T_t6A == approx(900, rel = 1e-4)
    assert f_6A == approx(0.02, rel = 1e-3)

def test_mixer_real_equaltemp():

    """Checks real mixer function under equal
    flow temperatures condition."""

    alpha=5
    f=0
    T_t5=500
    T_t16=500
    P_t5 = 0
    pi_m = 0

    T_t6A, P_t6A, f_6A = mixer_real(alpha, f, T_t5, T_t16, P_t5, pi_m)

    assert T_t6A == approx(T_t5, rel = 1e-5)

def test_mixer_real_energybalance():

    """Checks real mixer function via
    energy balance condition."""

    alpha=5.7
    f=0.016
    T_t5=860
    T_t16=330
    P_t5 = 0
    pi_m = 0

    T_t6A, P_t6A, f_6A = mixer_real(alpha, f, T_t5, T_t16, P_t5, pi_m)

    energy_in = (1 + f) * h(T_t5, f) + alpha * h(T_t16, 0)
    energy_out = (1 + f + alpha) * h(T_t6A, f_6A)
    assert energy_in == approx(energy_out, rel=1e-8)
    assert 330 < T_t6A < 860