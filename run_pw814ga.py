from src.cycle import solve_pi_f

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
print("pi_f =", pi_f)