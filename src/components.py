from src.gas_properties import *
import math

def freestream(M0, gamma_cold):

    """Ram pressure and temperature ratios of incoming air
    
    Inputs: 
    - freestream Mach number, M0
    - specific heat ratio of the cold air, gamma_cold
    
    Output:
    - Ram temperature ratio, tau_r
    - Ram pressure ratio, pi_r
    """

    tau_r = 1 + 0.5*(gamma_cold - 1)*M0**2

    pi_r = tau_r**(gamma_cold/(gamma_cold - 1))

    return tau_r, pi_r

def compress(pi, e, gamma):

    """Returns temperature ratio and isentropic efficiency for compressing component (e.g. fan, compressor, booster)

    Inputs:
    - Component pressure ratio, pi
    - Component polytropic efficiency, e
    - Specific heat ratio across component, gamma

    Outputs:
    - Component temperature ratio, tau
    - Component isentropic efficiency, eta
    """

    tau = pi**((gamma - 1)/(gamma*e))

    eta = (pi**((gamma - 1)/gamma) - 1)/(tau - 1)

    return tau, eta

def burner(T_t3, T_t4, cp_c, cp_t, eta_b, H_b):

    """Returns fuel to air ratio
    
    Inputs:
    - Burner inlet stagnation temperature, T_t3
    - Burner outlet stagnation temperature, T_t4
    - Cold air specific heat capacity, cp_c
    - Hot exhaust specific heat capacity, cp_t
    - Burner efficiency, eta_b
    - Burner fuel heat of reaction, H_b
    
    Outputs:
    - Fuel to air ratio, f
    """

    f = (cp_c*T_t3 - cp_t*T_t4) / (cp_t * T_t4 - eta_b*H_b)

    return f

def expand(tau, e, gamma):

    """Returns pressure ratio and isentropic efficiency for turbine
    
    Inputs:
    - Component temperature ratio, tau
    - Component polytropic efficiency, e
    - Specific heat ratio across component, gamma
    
    Outputs:
    - Component pressure ratio, pi
    - Component isentropic efficiency, eta
    """

    pi = tau**(gamma/((gamma - 1)*e))

    eta = (1 - tau)/(1 - tau**(1/e))

    return pi, eta

def turbine_tau(T_t4, f, cp_t, eta_m, W):

    """Returns temperature ratio for turbine using power balance
        
    Inputs:
    - Turbine inlet stagnation temperature, T_t4
    - Fuel to air ratio, f
    - Hot exhaust specific heat capacity, cp_t
    - Engine mechanical efficiency, eta_m
    - Work needed for the spool per unit mass of core air, W
        
    Outputs:
    - Turbine temperature ratio, tau_t
    """

    tau_t = 1 - W / (eta_m * (1+f) * cp_t * T_t4)

    return tau_t

def nozzle(Pt_over_P, gamma):

    """Returns Tt/T and exit Mach number for nozzle
            
    Inputs:
    - Stagnation to static pressure ratio, Pt_over_P
    - Specific heat ratios, gamma
            
    Outputs:
    - Exit Mach number, M
    - Stagnation to static temperature ratio, Tt_over_T
    """

    M = (2/(gamma - 1) * (Pt_over_P**((gamma - 1)/gamma) - 1))**0.5

    Tt_over_T = 1 + 0.5*(gamma - 1)*M**2

    return M, Tt_over_T

def mixer(alpha_prime, T_t6, T_t16, cp_6, cp_16, R_6, R_16, P_t6, pi_m):

    """Returns mixer exit stagnation temperature and pressure
                
    Inputs:
    - Mass ratio of two incoming streams, alpha_prime
    - Core stream stagnation temperature, T_t6
    - Bypass stream stagnation temperature, T_t16
    - Core stream specific heat capacity, cp_6
    - Bypass stream specific heat capacity, cp_16
    - Core stream gas constant, R_6
    - Bypass stream gas constant, R_16
    - Core stream stagnation pressure, P_t6
    - Mixer pressure ratio, pi_m
                
    Outputs:
    - Mixed flow stagnation temperature, T_t6A
    - Mixed flow stagnation pressure, p_t6A
    - Mixed stream specific heat capacity, cp_6A
    - Mixed stream gas constant, R_6A
    - Mixed stream specific heat ratio, gamma_6A
    """
    

    cp_6A = (cp_6 + alpha_prime * cp_16) / (1 + alpha_prime)
    R_6A = (R_6 + alpha_prime * R_16) / (1 + alpha_prime)
    gamma_6A = cp_6A / (cp_6A - R_6A)

    T_t6A = (cp_6*T_t6 + alpha_prime*cp_16*T_t16) / ((1 + alpha_prime)*cp_6A)

    P_t6A = P_t6 * pi_m

    return T_t6A, P_t6A, cp_6A, R_6A, gamma_6A

def mass_flow_parameter(M, gamma, R):

    """Mass flow parameter: m_dot = A * Pt * MFP / sqrt(T_t).

    Inputs: Mach number M, ratio of specific heats gamma,
    gas constant R [J/(kg K)].

    Returns: MFP [kg K^0.5 / (N s)] in SI units.

    Source: Mattingly, Elements of Gas Turbine Propulsion, Eq. 3-13.
    """
    return M * (gamma / R)**0.5 * (1 + 0.5*(gamma - 1)*M**2) ** (-(gamma + 1) / (2*(gamma - 1)))

def compress_real(T_t_in, pi, e, f=0):

    """Calculates exit stagnation temperature and device
    isentropic efficiency using real gas properties.
    
    Inputs: Inlet stagnation temperature [K] T_t_in,
    device pressure ratio pi, device polytropic
    efficiency e, fuel fraction f (default to 0 since
    only pure air goes through compression devices)
    
    Returns: Exit stagnation temperature [K] T_t_out,
    device isentropic efficiency eta.
    
    Source: Mattingly Eqs. 6-30 and 6-33, pp. 365 to 366; tested against Example 6-2.
    """

    phi_out = phi(T_t_in, f) + R_gas(f) / e * math.log(pi)
    T_t_out = T_from_phi(phi_out, f)

    phi_out_ideal = phi(T_t_in, f) + R_gas(f) * math.log(pi)
    T_t_out_ideal = T_from_phi(phi_out_ideal, f)

    eta = (h(T_t_out_ideal, f) - h(T_t_in, f)) / (h(T_t_out, f) - h(T_t_in, f))

    return T_t_out, eta 

def expand_real(T_t_in, T_t_out, e, f):

    """Calculates turbine pressure ratio and
    isentropic efficiency using real gas properties.
        
    Inputs: Inlet stagnation temperature [K] T_t_in,
    exit stagnation temperature [K] T_t_out,
    device polytropic efficiency e, 
    fuel fraction f
        
    Returns: Turbine pressure ratio pi,
    device isentropic efficiency eta.
        
    Source: Mattingly Eqs. 6-39 and 6-41, pp. 365 to 367; tested against Example 6-3.
    """

    log_pi = (phi(T_t_out, f) - phi(T_t_in, f)) / (e * R_gas(f))
    pi = math.exp(log_pi)

    phi_out_ideal = phi(T_t_in, f) + R_gas(f) * math.log(pi)
    T_t_out_ideal = T_from_phi(phi_out_ideal, f)

    eta = (h(T_t_out, f) - h(T_t_in, f)) / (h(T_t_out_ideal, f) - h(T_t_in, f))

    return pi, eta

def burner_real(T_t_in, T_t_out, eta_b, H_b):

    """Calculates fuel-to-air ratio f
    using real gas properties.
            
    Inputs: Inlet stagnation temperature [K] T_t_in,
    exit stagnation temperature [K] T_t_out,
    burner efficiency eta_b, 
    fuel heat of reaction, H_b
            
    Returns: fuel-to-air ratio f.
            
    Source: Mattingly Eqs. 6-36, p. 366.
    """

    f = 0.02
    f_guess = 1

    while abs(f_guess - f) / f_guess > 1e-12:

        f_guess = f

        f = (h(T_t_out, f_guess) - h(T_t_in, 0)) / (eta_b * H_b - h(T_t_out, f))

    return f

def nozzle_critical(T_t, f):

    """Throat temperature and critical pressure ratio Pt/P* for
    real gas (exit Mach = 1). Returns T_star, Pt_over_P_star.
    """
    R = R_gas(f)

    def mismatch(T):

        cp_T = cp(T, f)
        gamma = cp_T / (cp_T - R)

        return 2 * (h(T_t, f) - h(T, f)) - gamma * R * T

    T_star = brentq(mismatch, 0.6 * T_t, T_t - 1e-6)
    Pt_over_P_star = math.exp((phi(T_t, f) - phi(T_star, f)) / R)

    return T_star, Pt_over_P_star

def nozzle_real(P_t, T_t, P0, f):

    """Calculates nozzle exit properties,
    mass flux, and determines if the nozzle
    is choked using real gas properties.
                
    Inputs: Stagnation pressure [Pa] P_t,
    stagnation temperature [K] T_t,
    outside static pressure [Pa] P0, 
    fuel-to-air ratio f
                
    Returns: exit velocity [m/s] V9,
    exit static temperature [K] T9,
    exit static pressure [Pa] P9,
    if the nozzle is choked or not (choked = 1 or 0)
    nozzle mass flux mass_flux.
                
    Source: Mattingly Eqs. 6-42, p. 368.
    """

    T_star, crit_ratio = nozzle_critical(T_t, f)

    if P_t / P0 >= crit_ratio:

        choked = 1
        T9 = T_star
        P9 = P_t / crit_ratio
        V9 = math.sqrt(2 * (h(T_t, f) - h(T9, f)))

    else:

        choked = 0
        P9 = P0
        phi_9 = phi(T_t, f) - R_gas(f) * math.log(P_t / P0)
        T9 = T_from_phi(phi_9, f)
        V9 = math.sqrt(2 * (h(T_t, f) - h(T9, f)))

    mass_flux = P9 / (R_gas(f) * T9) * V9

    return V9, T9, P9, choked, mass_flux

def mixer_real(alpha, f, T_t5, T_t16, P_t5, pi_m):

    """Calculates mixer exit properties
    using real gas properties.
                    
    Inputs: Bypass ratio alpha,
    fuel-to-air ratio f,
    core flow stagnation temperature [K] T_t5,
    bypass flow stagnation temperature [K] T_t16,
    core flow stagnation pressure [Pa] P_t5,
    mixer pressure ratio pi_m.
                    
    Returns: mixed flow stagnation temperature [K] T_t6A,
    mixed flow stagnation pressure [Pa] P_t6A,
    mixed flow fuel-to-air ratio f_6A.
                    
    Source: Mattingly Eqs. 7-74 and 2-72 using
    P_t6A = P_t5 * pi_m simplification.
    """

    f_6A = f / (1 + alpha)
    h_6A = ((1 + f) * h(T_t5, f) + alpha * h(T_t16, 0)) / (1 + f + alpha)
    T_t6A = T_from_h(h_6A, f_6A)
    P_t6A = P_t5 * pi_m

    return T_t6A, P_t6A, f_6A


