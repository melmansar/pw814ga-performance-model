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
    
    Source: Mattingly, Elements of Gas Turbine Propulsion, Eq. 2-76.
    """
    return M * (gamma / R)**0.5 * (1 + 0.5*(gamma - 1)*M**2) ** (-(gamma + 1) / (2*(gamma - 1)))