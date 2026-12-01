from src.components import *
from scipy.optimize import brentq, fsolve

def cycle(inputs):

    """Runs a full cycle analysis for a separate exhaust layout turbofan engine, in SI units.

    Inputs:
    - Freestream temperature, T0 [K]
    - Freestream Mach number, M0
    - Cold air specific heat ratio, gamma_c
    - Hot exhaust specific heat ratio, gamma_t
    - Cold air specific heat capacity, cp_c [J/(kg K)]
    - Hot exhaust specific heat capacity, cp_t [J/(kg K)]
    - Engine bypass ratio, alpha
    - Compressor pressure ratio, pi_c
    - Fan pressure ratio, pi_f
    - Diffuser pressure ratio, pi_d
    - Compressor polytropic efficiency, e_c
    - Fan polytropic efficiency, e_f
    - Turbine inlet stagnation temperature, T_t4 [K]
    - Burner efficiency, eta_b
    - Fuel heat of reaction, H_b [J/kg]
    - Engine mechanical efficiency, eta_m
    - Turbine polytropic efficiency, e_t
    - Burner pressure ratio, pi_b
    - Core nozzle pressure ratio, pi_n
    - Fan nozzle pressure ratio, pi_fn
    - Freestream static pressure to core nozzle exit static pressure ratio, P0_over_P9
    - Freestream static pressure to fan nozzle exit static pressure ratio, P0_over_P19
    """

    T0 = inputs["T0"]
    M0 = inputs["M0"]
    gamma_c = inputs["gamma_c"]
    gamma_t = inputs["gamma_t"]
    cp_c = inputs["cp_c"]
    cp_t = inputs["cp_t"]
    alpha = inputs['alpha']
    pi_c = inputs["pi_c"]
    pi_f = inputs["pi_f"]
    pi_d = inputs["pi_d"]
    e_c = inputs["e_c"]
    e_f = inputs["e_f"]
    T_t4 = inputs["T_t4"]
    eta_b = inputs["eta_b"]
    H_b = inputs["H_b"]
    eta_m = inputs["eta_m"]
    e_t = inputs["e_t"]
    pi_b = inputs["pi_b"]
    pi_n = inputs["pi_n"]
    pi_fn = inputs["pi_fn"]
    P0_over_P9 = inputs["P0_over_P9"]
    P0_over_P19 = inputs["P0_over_P19"]

    R_c = (gamma_c - 1)/gamma_c*cp_c
    R_t = (gamma_t - 1)/gamma_t*cp_t

    a0 = (gamma_c*R_c * T0)**0.5
    V0 = a0 * M0

    tau_r, pi_r = freestream(M0, gamma_c)

    T_t2 = T0 * tau_r

    tau_c, eta_c = compress(pi_c, e_c, gamma_c)
    tau_f, eta_f = compress(pi_f, e_f, gamma_c)

    T_t13 = T_t2 * tau_f
    T_t3 = T_t2 * tau_c

    f = burner(T_t3, T_t4, cp_c, cp_t, eta_b, H_b)

    turbine_work = cp_c * ((T_t3 - T_t2) + alpha * (T_t13 - T_t2))

    tau_t = turbine_tau(T_t4, f, cp_t, eta_m, turbine_work)

    pi_t, eta_t = expand(tau_t, e_t, gamma_t)

    T_t5 = T_t4 * tau_t

    Pt9_over_P9 = P0_over_P9 * pi_r * pi_d * pi_c * pi_b * pi_t * pi_n
    Pt19_over_P19 = P0_over_P19 * pi_r * pi_d * pi_f * pi_fn

    M9, Tt9_over_T9 = nozzle(Pt9_over_P9, gamma_t)
    M19, Tt19_over_T19 = nozzle(Pt19_over_P19, gamma_c)

    T9 = T_t5 / Tt9_over_T9
    V9 = M9 *(gamma_t * R_t * T9)**0.5

    T19 = T_t13 / Tt19_over_T19
    V19 = M19 *(gamma_c * R_c * T19)**0.5

    specific_thrust = 1/(1+alpha) * ((1+f)*V9 - V0 + (1+f)*R_t*T9*(1 - P0_over_P9)/V9) + alpha/(1+alpha)*(V19 - V0 +R_c*T19*(1-P0_over_P19)/V19)

    specific_fuel_consumption = f / ((1 + alpha) * specific_thrust)

    results = {
    # freestream and inlet
    "tau_r": tau_r,          
    "pi_r": pi_r,            
    # fan and compressor
    "tau_f": tau_f,          
    "eta_f": eta_f,          
    "tau_c": tau_c,          
    "eta_c": eta_c,          
    # burner
    "f": f,                 
    # turbine
    "tau_t": tau_t,        
    "pi_t": pi_t,          
    "eta_t": eta_t,
    "T_t5": T_t5,      
    # core nozzle
    "Pt9_over_P9": Pt9_over_P9,    
    "M9": M9,                      
    "T9_over_T0": T9 / T0,        
    "V9_over_a0": V9 / a0,        
    # fan nozzle
    "Pt19_over_P19": Pt19_over_P19,  
    "M19": M19,                    
    "T19_over_T0": T19 / T0,       
    "V19_over_a0": V19 / a0,         
    # final
    "specific_thrust": specific_thrust,  
    "specific_fuel_consumption": specific_fuel_consumption,              
    }

    return results

def cycle_pw814ga(inputs):

    """Runs a full cycle analysis for the mixed exhaust PW814GA engine, in SI units.

    Inputs:
    - Freestream temperature, T0 [K]
    - Freestream pressure, P0 [Pa]
    - Engine bypass ratio, alpha
    - Cold air specific heat ratio, gamma_c
    - Hot exhaust specific heat ratio, gamma_t
    - Cold air specific heat capacity, cp_c [J/(kg K)]
    - Hot exhaust specific heat capacity, cp_t [J/(kg K)]
    - Fan pressure ratio, pi_f
    - Booster pressure ratio, pi_booster
    - Compressor polytropic efficiency, e_c
    - Fan polytropic efficiency, e_f
    - Overall pressure ratio, OPR
    - Turbine inlet stagnation temperature, T_t4 [K]
    - Fuel heat of reaction, H_b [J/kg]
    - Burner efficiency, eta_b
    - Burner pressure ratio, pi_b
    - Engine mechanical efficiency, eta_m
    - Turbine polytropic efficiency, e_t
    - Mixer pressure ratio, pi_mixer
    - Core nozzle pressure ratio, pi_n
    """

    T0 = inputs["T0"]
    P0 = inputs["P0"]
    alpha = inputs["alpha"]
    gamma_c = inputs["gamma_c"]
    gamma_t = inputs["gamma_t"]
    cp_c = inputs["cp_c"]
    cp_t = inputs["cp_t"]
    pi_f = inputs["pi_f"]
    pi_booster = inputs["pi_booster"]
    e_c = inputs["e_c"]
    e_f = inputs["e_f"]
    OPR = inputs["OPR"]
    T_t4 = inputs["T_t4"]
    H_b = inputs["H_b"]
    eta_b = inputs["eta_b"]
    pi_b = inputs["pi_b"]
    eta_m = inputs["eta_m"]
    e_t = inputs["e_t"]
    pi_mixer = inputs["pi_mixer"]
    pi_n = inputs["pi_n"]

    R_c = (gamma_c - 1) / gamma_c * cp_c
    R_t = (gamma_t - 1) / gamma_t * cp_t

    T_t2 = T0
    P_t2 = P0

    pi_hpc = OPR / (pi_f * pi_booster)

    tau_booster, eta_booster = compress(pi_booster, e_c, gamma_c)
    tau_f, eta_f = compress(pi_f, e_f, gamma_c)
    tau_hpc, eta_hpc = compress(pi_hpc, e_c, gamma_c)

    T_t13 = T_t2 * tau_f
    T_t25 = T_t13 * tau_booster
    T_t3 = T_t25 * tau_hpc

    P_t13 = P_t2 * pi_f
    P_t25 = P_t13 * pi_booster
    P_t3 = P_t25 * pi_hpc

    f = burner(T_t3, T_t4, cp_c, cp_t, eta_b, H_b)

    P_t4 = P_t3 * pi_b

    hpt_work = cp_c * (T_t3 - T_t25)

    tau_hpt = turbine_tau(T_t4, f, cp_t, eta_m, hpt_work)

    pi_hpt, eta_hpt = expand(tau_hpt, e_t, gamma_t)

    T_t45 = T_t4 * tau_hpt
    P_t45 = P_t4 * pi_hpt

    lpt_work = cp_c * ((1 + alpha)*(T_t13 - T_t2) + (T_t25 - T_t13))

    tau_lpt = turbine_tau(T_t45, f, cp_t, eta_m, lpt_work)
    
    pi_lpt, eta_lpt = expand(tau_lpt, e_t, gamma_t)
    
    T_t5 = T_t45 * tau_lpt
    P_t5 = P_t45 * pi_lpt

    T_t16 = T_t13
    P_t16 = P_t13

    T_t6A, P_t6A, cp_6A, R_6A, gamma_6A = mixer(alpha_prime = alpha / (1 + f), T_t6 = T_t5, T_t16 = T_t16, cp_6 = cp_t, cp_16 = cp_c, R_6 = R_t, R_16 = R_c, P_t6 = P_t5, pi_m = pi_mixer)

    P_t9 = P_t6A * pi_n

    if P_t9 / P0 < 1:

        raise ValueError("Nozzle pressure below ambient: no flow possible")

    critical = ((gamma_6A + 1) / 2) ** (gamma_6A / (gamma_6A - 1))

    if P_t9 / P0 < critical:
        choked = False
        P9 = P0
        M9, Tt_over_T9 = nozzle(P_t9 / P0, gamma_6A)
    else:
        choked = True
        P9 = P_t9 / critical
        M9 = 1.0
        Tt_over_T9 = (gamma_6A + 1) / 2

    T9 = T_t6A / Tt_over_T9
    V9 = M9 * (gamma_6A * R_6A * T9) ** 0.5

    mfp9 = mass_flow_parameter(M9, gamma_6A, R_6A)

    specific_thrust = (1 + f/(1 + alpha)) * (V9 + R_6A*T9*(1 - P0/P9)/V9)

    specific_fuel_consumption = f / ((1 + alpha) * specific_thrust)

    results = {
        # front end
        "T_t13": T_t13,
        "P_t13": P_t13,
        "T_t25": T_t25,
        "P_t25": P_t25,
        "T_t3": T_t3,
        "P_t3": P_t3,
        # burner
        "f": f,
        "P_t4": P_t4,
        # turbines
        "T_t45": T_t45,
        "P_t45": P_t45,
        "T_t5": T_t5,
        "P_t5": P_t5,
        # mixer
        "Pt16_over_Pt6": P_t16 / P_t5,
        "T_t6A": T_t6A,
        "P_t6A": P_t6A,
        "gamma_6A": gamma_6A,
        # nozzle
        "choked": choked,
        "M9": M9,
        "T9": T9,
        "V9": V9,
        # performance
        "specific_thrust": specific_thrust,
        "specific_fuel_consumption": specific_fuel_consumption,

        "tau_f": tau_f,
        "tau_booster": tau_booster,
        "tau_hpt": tau_hpt,
        "pi_hpt": pi_hpt,
        "P_t9": P_t9,
        "R_6A": R_6A,
        "mfp9": mfp9,
    }


    return results

def solve_pi_f(inputs, low=1.05, high=2.5, cycle_func=cycle_pw814ga):

    """Find the fan pressure ratio that makes P_t16 = P_t6 at the mixer.

    Mixer condition from Mattingly Eq. 7-91, p. 424. If a trial pi_f
    is so high that the nozzle pressure drops below ambient, that
    pi_f is treated as too high (bypass pressure far above core).
    """

    def mismatch(pi_f):
        trial = dict(inputs)
        trial["pi_f"] = pi_f
        try:
            return cycle_func(trial)["Pt16_over_Pt6"] - 1
        except ValueError:
            return 1.0      # far too high: bypass swamps the core

    return brentq(mismatch, low, high)

def calibrate_Tt4(inputs, target_S, low=1300, high=1800, cycle_func=cycle_pw814ga):

    """Find T_t4 so the model's specific fuel consumption (S) matches the databank at takeoff.

    pi_f is re-solved for every Tt4 tried. The search starts above
    the S minimum (about 1225 K) to pick the physical solution.
    """

    def mismatch(T_t4):
        trial = dict(inputs)
        trial["T_t4"] = T_t4
        trial["pi_f"] = solve_pi_f(trial, cycle_func=cycle_func)
        return cycle_func(trial)["specific_fuel_consumption"] - target_S

    return brentq(mismatch, low, high)

def reference_point(inputs, thrust):

    """Takeoff values that the off design solver compares against.

    inputs must already hold the calibrated T_t4 and solved pi_f.
    thrust is the databank rated thrust [N].
    """

    r = cycle_pw814ga(inputs)
    alpha = inputs["alpha"]

    m_dot0 = thrust / r["specific_thrust"]          # total air [kg/s]
    m_core = m_dot0 / (1 + alpha)                    # core air [kg/s]
    m_dot9 = m_core * (1 + r["f"]) + m_core * alpha  # nozzle flow [kg/s]

    # nozzle area from m = A * Pt * MFP / sqrt(Tt)
    A9 = m_dot9 * r["T_t6A"]**0.5 / (r["P_t9"] * r["mfp9"])

    ref = dict(r)            # keep all the takeoff results
    ref["T_t4"] = inputs["T_t4"]
    ref["pi_f"] = inputs["pi_f"]
    ref["m_core"] = m_core
    ref["A9"] = A9

    return ref

def reference_point_real(inputs, thrust):

    """Real gas takeoff values for off design.

    inputs must already hold the calibrated T_t4 and solved pi_f.
    """
    r = cycle_pw814ga_real(inputs)
    alpha = inputs["alpha"]

    m_dot0 = thrust / r["specific_thrust"]
    m_core = m_dot0 / (1 + alpha)

    # nozzle area: total nozzle flow / flow per square metre
    A9 = m_core * (1 + r["f"] + alpha) / r["mass_flux"]

    ref = dict(r)
    ref["T_t4"] = inputs["T_t4"]
    ref["pi_f"] = inputs["pi_f"]
    ref["m_core"] = m_core
    ref["A9"] = A9
    ref["dh_fan"] = h(r["T_t13"], 0) - h(inputs["T0"], 0)
    ref["dh_booster"] = h(r["T_t25"], 0) - h(r["T_t13"], 0)

    return ref

def off_design(inputs, ref, T_t4, guess):

    """Engine at a new Tt4 with fixed hardware (part power).

    Method: Mattingly fixed area turbine assumptions (pp. 464 to 465):
    HPT and LPT inlets choked with fixed areas, so tau_hpt and pi_hpt
    keep their takeoff values; component efficiencies constant.

    Mixer keeps Pt16 = Pt6. Nozzle area A9 fixed at its takeoff value.

    Unknowns: pi_f, alpha, tau_lpt, m_core.

    guess: starting values for the unknowns, e.g. the takeoff values.
    """

    T0, P0 = inputs["T0"], inputs["P0"]
    gamma_c, gamma_t = inputs["gamma_c"], inputs["gamma_t"]
    cp_c, cp_t = inputs["cp_c"], inputs["cp_t"]
    e_f, e_c, e_t = inputs["e_f"], inputs["e_c"], inputs["e_t"]
    eta_b, eta_m, H_b = inputs["eta_b"], inputs["eta_m"], inputs["H_b"]
    pi_b, pi_mixer, pi_n = inputs["pi_b"], inputs["pi_mixer"], inputs["pi_n"]
    R_c = (gamma_c - 1) / gamma_c * cp_c
    R_t = (gamma_t - 1) / gamma_t * cp_t

    def engine(x):

        pi_f, alpha, tau_lpt, m_core = x

        # fan
        tau_f, eta_f = compress(pi_f, e_f, gamma_c)
        T_t13 = T0 * tau_f
        P_t13 = P0 * pi_f

        # booster: same shaft as fan, so its temperature rise scales with the fan's

        tau_booster = 1 + (ref["tau_booster"] - 1) * (tau_f - 1) / (ref["tau_f"] - 1)
        pi_booster = tau_booster ** (gamma_c * e_c / (gamma_c - 1))
        T_t25 = T_t13 * tau_booster
        P_t25 = P_t13 * pi_booster

        # HPC: from the HP power balance with tau_hpt fixed.
        # f depends on T_t3 and T_t3 depends on f, so repeat a few times until both settle.

        tau_hpt = ref["tau_hpt"]
        f = ref["f"]

        for _ in range(20):

            tau_hpc = 1 + eta_m * (1 + f) * (cp_t / cp_c) * (T_t4 / T_t25) * (1 - tau_hpt)
            T_t3 = T_t25 * tau_hpc
            f = burner(T_t3, T_t4, cp_c, cp_t, eta_b, H_b)

        pi_hpc = tau_hpc ** (gamma_c * e_c / (gamma_c - 1))
        P_t3 = P_t25 * pi_hpc
        P_t4 = P_t3 * pi_b

        # HPT (fixed) and LPT (unknown tau_lpt)

        T_t45 = T_t4 * tau_hpt
        P_t45 = P_t4 * ref["pi_hpt"]
        pi_lpt, eta_lpt = expand(tau_lpt, e_t, gamma_t)
        T_t5 = T_t45 * tau_lpt
        P_t5 = P_t45 * pi_lpt

        # mixer

        T_t6A, P_t6A, cp_6A, R_6A, gamma_6A = mixer(alpha_prime=alpha / (1 + f), T_t6=T_t5, T_t16=T_t13, cp_6=cp_t, cp_16=cp_c, R_6=R_t, R_16=R_c, P_t6=P_t5, pi_m=pi_mixer)

        # nozzle (same logic as cycle_pw814ga)
        P_t9 = P_t6A * pi_n

        if P_t9 / P0 <= 1:

            P_t9 = 1.0001 * P0   # keep the solver alive while it explores bad guesses

        critical = ((gamma_6A + 1) / 2) ** (gamma_6A / (gamma_6A - 1))

        if P_t9 / P0 < critical:

            P9 = P0
            M9, Tt_over_T9 = nozzle(P_t9 / P0, gamma_6A)

        else:

            P9 = P_t9 / critical
            M9 = 1.0
            Tt_over_T9 = (gamma_6A + 1) / 2

        T9 = T_t6A / Tt_over_T9
        V9 = M9 * (gamma_6A * R_6A * T9) ** 0.5
        mfp9 = mass_flow_parameter(M9, gamma_6A, R_6A)
        m_dot9 = m_core * (1 + f) + m_core * alpha

        # the 4 rules (each should be 0)
        r1 = m_core * (1 + f) / (ref["m_core"] * (1 + ref["f"])) - (P_t4 / ref["P_t4"]) * (ref["T_t4"] / T_t4)**0.5 # HPT
        r2 = (cp_c * ((1 + alpha)*(T_t13 - T0) + (T_t25 - T_t13)) - eta_m * (1 + f) * cp_t * T_t45 * (1 - tau_lpt)) / 1e5   # LP spool power balance
        r3 = P_t13 / P_t5 - 1   # mixer Pt16 = Pt6
        r4 = (m_dot9 - ref["A9"] * P_t9 * mfp9 / T_t6A**0.5) / ref["m_core"]   # nozzle area fixed

        thrust = m_dot9 * V9 + (P9 - P0) * ref["A9"]

        results = {

            "thrust": thrust, 
            "fuel_flow": m_core * f,
            "pi_f": pi_f, 
            "alpha": alpha,
            "m_core": m_core,
            "T_t4": T_t4,
            "T_t45": T_t45,
            "OPR": P_t3 / P0
            
            }
        
        return [r1, r2, r3, r4], results

    x = fsolve(lambda x: engine(x)[0], guess)
    residuals, results = engine(x)

    if max(abs(r) for r in residuals) > 1e-6:

        raise RuntimeError(f"Off design did not converge at T_t4 = {T_t4:.1f} K")
        
    return results, list(x)

def off_design_real(inputs, ref, T_t4, guess):

    """Engine at a new Tt4 with fixed hardware (part power), using real
    gas properties.

    Method: Mattingly fixed area turbine assumptions (pp. 464 to 465):
    HPT and LPT inlets choked, written as rules r1 and r2;
    component efficiencies constant.

    Mixer keeps Pt16 = Pt6. Nozzle area A9 fixed at its takeoff value.

    Unknowns: pi_f, alpha, tau_hpt, tau_lpt, m_core.

    guess: starting values for the unknowns, e.g. the takeoff values.
    """

    T0, P0 = inputs["T0"], inputs["P0"]
    e_f, e_c, e_t = inputs["e_f"], inputs["e_c"], inputs["e_t"]
    eta_b, eta_m, H_b = inputs["eta_b"], inputs["eta_m"], inputs["H_b"]
    pi_b, pi_mixer, pi_n = inputs["pi_b"], inputs["pi_mixer"], inputs["pi_n"]
    

    def engine(x):

        pi_f, alpha, tau_hpt, tau_lpt, m_core = x

        # fan
        T_t13, eta_f = compress_real(T0, pi_f, e_f)
        P_t13 = P0 * pi_f

        # booster: same shaft as fan, so its temperature rise scales with the fan's

        dh_booster = ref["dh_booster"] * (h(T_t13, 0) - h(T0, 0)) / ref["dh_fan"]
        T_t25 = T_from_h(h(T_t13, 0) + dh_booster, 0)
        pi_booster = math.exp(e_c * (phi(T_t25, 0) - phi(T_t13, 0)) / R_gas(0))
        P_t25 = P_t13 * pi_booster

        # HPC: from the HP power balance
        # f depends on T_t3 and T_t3 depends on f, so repeat a few times until both settle.

        T_t45 = T_t4 * tau_hpt
        T_t5 = T_t45 * tau_lpt

        f = ref["f"]

        for _ in range(40):

            h_3 = h(T_t25, 0) + eta_m * (1 + f) * (h(T_t4, f) - h(T_t45, f))
            T_t3 = T_from_h(h_3, 0)
            f = burner_real(T_t3, T_t4, eta_b, H_b)

        pi_hpc = math.exp(e_c * (phi(T_t3, 0) - phi(T_t25, 0)) / R_gas(0))
        P_t3 = P_t25 * pi_hpc
        P_t4 = P_t3 * pi_b

        # HPT (unknown tau_hpt) and LPT (unknown tau_lpt)

        pi_hpt, eta_hpt = expand_real(T_t4, T_t45, e_t, f)
        pi_lpt, eta_lpt = expand_real(T_t45, T_t5, e_t, f)

        P_t45 = P_t4 * pi_hpt
        P_t5 = P_t45 * pi_lpt

        # mixer

        T_t6A, P_t6A, f_6A = mixer_real(alpha, f, T_t5, T_t13, P_t5, pi_mixer)

        # nozzle (same logic as cycle_pw814ga_real)
        P_t9 = P_t6A * pi_n

        if P_t9 / P0 <= 1:

            P_t9 = 1.0001 * P0   # keep the solver alive while it explores bad guesses

        V9, T9, P9, choked, mass_flux = nozzle_real(P_t9, T_t6A, P0, f_6A)

        m_dot9 = m_core * (1 + f + alpha)

        # the 5 rules (each should be 0)
        r1 = m_core * (1 + f) / (ref["m_core"] * (1 + ref["f"])) - (P_t4 / ref["P_t4"]) * (ref["T_t4"] / T_t4)**0.5 # HPT inlet choked
        r2 = m_core * (1 + f) / (ref["m_core"] * (1 + ref["f"])) - (P_t45 / ref["P_t45"]) * (ref["T_t45"] / T_t45)**0.5 # LPT inlet choked
        r3 = ((1+alpha)*(h(T_t13,0)-h(T0,0)) + (h(T_t25,0)-h(T_t13,0)) - eta_m*(1+f)*(h(T_t45,f)-h(T_t5,f))) / 1e5   # LP spool power balance
        r4 = P_t13 / P_t5 - 1   # mixer Pt16 = Pt6
        r5 = (m_dot9 - ref["A9"] * mass_flux) / ref["m_core"]   # nozzle area fixed

        thrust = m_dot9 * V9 + (P9 - P0) * ref["A9"]

        results = {

            "thrust": thrust, 
            "fuel_flow": m_core * f,
            "pi_f": pi_f, 
            "alpha": alpha,
            "m_core": m_core,
            "T_t4": T_t4,
            "T_t45": T_t45,
            "OPR": P_t3 / P0
            
            }
        
        return [r1, r2, r3, r4, r5], results

    x = fsolve(lambda x: engine(x)[0], guess)
    residuals, results = engine(x)

    if max(abs(r) for r in residuals) > 1e-6:

        raise RuntimeError(f"Off design did not converge at T_t4 = {T_t4:.1f} K")
        
    return results, list(x)

def throttle(inputs, ref, target_thrust, guess, low, high, off_func=off_design):

    """Find the T_t4 that gives target_thrust, and the engine state there."""

    def mismatch(T_t4):

        result, x = off_func(inputs, ref, T_t4, guess)
        return result["thrust"] - target_thrust

    T_t4 = brentq(mismatch, low, high)

    return off_design(inputs, ref, T_t4, guess)

def cycle_pw814ga_real(inputs):

    """Runs a full cycle analysis using real gas properties
    for the mixed exhaust PW814GA engine, in SI units.

    Inputs:
    - Freestream temperature, T0 [K]
    - Freestream pressure, P0 [Pa]
    - Engine bypass ratio, alpha
    - Fan pressure ratio, pi_f
    - Booster pressure ratio, pi_booster
    - Compressor polytropic efficiency, e_c
    - Fan polytropic efficiency, e_f
    - Overall pressure ratio, OPR
    - Turbine inlet stagnation temperature, T_t4 [K]
    - Fuel heat of reaction, H_b [J/kg]
    - Burner efficiency, eta_b
    - Burner pressure ratio, pi_b
    - Engine mechanical efficiency, eta_m
    - Turbine polytropic efficiency, e_t
    - Mixer pressure ratio, pi_mixer
    - Core nozzle pressure ratio, pi_n
    """

    T0 = inputs["T0"]
    P0 = inputs["P0"]
    alpha = inputs["alpha"]
    pi_f = inputs["pi_f"]
    pi_booster = inputs["pi_booster"]
    e_c = inputs["e_c"]
    e_f = inputs["e_f"]
    OPR = inputs["OPR"]
    T_t4 = inputs["T_t4"]
    H_b = inputs["H_b"]
    eta_b = inputs["eta_b"]
    pi_b = inputs["pi_b"]
    eta_m = inputs["eta_m"]
    e_t = inputs["e_t"]
    pi_mixer = inputs["pi_mixer"]
    pi_n = inputs["pi_n"]

    T_t2 = T0
    P_t2 = P0

    T_t13, eta_f = compress_real(T_t2, pi_f, e_f)
    P_t13 = P_t2 * pi_f

    T_t25, eta_booster = compress_real(T_t13, pi_booster, e_c)
    P_t25 = P_t13 * pi_booster

    pi_hpc = OPR / (pi_f * pi_booster)
    T_t3, eta_c = compress_real(T_t25, pi_hpc, e_c)
    P_t3 = P_t25 * pi_hpc

    f = burner_real(T_t3, T_t4, eta_b, H_b)

    P_t4 = P_t3 * pi_b

    hpt_work = h(T_t3, 0) - h(T_t25, 0)

    h_45 = h(T_t4, f) - hpt_work / (eta_m * (1 + f))
    T_t45 = T_from_h(h_45, f)

    pi_hpt, eta_hpt = expand_real(T_t4, T_t45, e_t, f)

    P_t45 = P_t4 * pi_hpt

    lpt_work = (1 + alpha) * (h(T_t13, 0) - h(T0, 0)) + (h(T_t25, 0) - h(T_t13, 0))

    h_5 = h(T_t45, f) - lpt_work / (eta_m * (1 + f))
    T_t5 = T_from_h(h_5, f)
    
    pi_lpt, eta_lpt = expand_real(T_t45, T_t5, e_t, f)
    
    P_t5 = P_t45 * pi_lpt

    T_t16 = T_t13
    P_t16 = P_t13

    T_t6A, P_t6A, f_6A = mixer_real(alpha, f, T_t5, T_t16, P_t5, pi_mixer)

    P_t9 = P_t6A * pi_n

    if P_t9 / P0 < 1:

        raise ValueError("Nozzle pressure below ambient: no flow possible")

    V9, T9, P9, choked, mass_flux = nozzle_real(P_t9, T_t6A, P0, f_6A)

    specific_thrust = (1 + f / (1 + alpha)) * (V9 + (P9 - P0) / mass_flux)

    specific_fuel_consumption = (f / (1 + alpha)) / specific_thrust

    results = {
        # front end
        "T_t13": T_t13,
        "P_t13": P_t13,
        "T_t25": T_t25,
        "P_t25": P_t25,
        "T_t3": T_t3,
        "P_t3": P_t3,
        # burner
        "f": f,
        "P_t4": P_t4,
        # turbines
        "T_t45": T_t45,
        "P_t45": P_t45,
        "T_t5": T_t5,
        "P_t5": P_t5,
        # mixer
        "Pt16_over_Pt6": P_t16 / P_t5,
        "T_t6A": T_t6A,
        "P_t6A": P_t6A,
        # nozzle
        "choked": choked,
        "T9": T9,
        "V9": V9,
        # performance
        "specific_thrust": specific_thrust,
        "specific_fuel_consumption": specific_fuel_consumption,
        
        "pi_hpt": pi_hpt,
        "P_t9": P_t9,
        "mass_flux": mass_flux,
    }


    return results