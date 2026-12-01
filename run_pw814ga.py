from src.cycle import solve_pi_f, calibrate_Tt4, cycle_pw814ga, reference_point, throttle, cycle_pw814ga_real, reference_point_real, off_design_real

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

pi_f = solve_pi_f(inputs)
print("pi_f =", pi_f)

T_t4 = calibrate_Tt4(inputs, 0.67208 / 68631.6)
inputs["T_t4"] = T_t4
inputs["pi_f"] = solve_pi_f(inputs)
r = cycle_pw814ga(inputs)

m_dot = 68631.6 / r["specific_thrust"]
fuel_flow = m_dot * r["f"] / (1 + inputs["alpha"])

print("Tt4       =", T_t4)
print("pi_f      =", inputs["pi_f"])
print("m_dot     =", m_dot)
print("fuel_flow =", fuel_flow)
print("Tt45      =", r["T_t45"])

ref = reference_point(inputs, 68631.586)

x = [ref["pi_f"], inputs["alpha"], ref["T_t5"] / ref["T_t45"], ref["m_core"]]

T_high = ref["T_t4"]

databank = {0.85: 0.5556127, 0.30: 0.1983288, 0.07: 0.0696408}

for fraction, fuel_real in databank.items():

    result, x = throttle(inputs, ref, fraction * 68631.586, x, 600, T_high)

    T_high = result["T_t4"]

    error = 100 * (result["fuel_flow"] - fuel_real) / fuel_real

    print(f"{fraction:.0%}: Tt4 = {result['T_t4']:.1f} K, "
          f"fuel = {result['fuel_flow']:.4f} kg/s, "
          f"databank = {fuel_real:.4f}, error = {error:+.1f}%")

inputs_real = dict(inputs)

inputs_real["T_t4"] = calibrate_Tt4(inputs_real, 0.6720777 / 68631.586, cycle_func=cycle_pw814ga_real)
inputs_real["pi_f"] = solve_pi_f(inputs_real, cycle_func=cycle_pw814ga_real)
r_real = cycle_pw814ga_real(inputs_real)

print("REAL GAS: Tt4 =", inputs_real["T_t4"], " pi_f =", inputs_real["pi_f"], " Tt45 =", r_real["T_t45"])

ref_r = reference_point_real(inputs_real, 68631.586)
x = [ref_r["pi_f"], inputs_real["alpha"],
     ref_r["T_t45"] / ref_r["T_t4"], ref_r["T_t5"] / ref_r["T_t45"], ref_r["m_core"]]
T_high = ref_r["T_t4"]

print("REAL GAS VALIDATION")

for fraction, fuel_real in databank.items():

    result, x = throttle(inputs_real, ref_r, fraction * 68631.586, x, 650, T_high, off_func=off_design_real)
    T_high = result["T_t4"]
    error = 100 * (result["fuel_flow"] - fuel_real) / fuel_real
    
    print(f"{fraction:.0%}: Tt4 = {result['T_t4']:.1f} K, "
          f"fuel = {result['fuel_flow']:.4f} kg/s, "
          f"databank = {fuel_real:.4f}, error = {error:+.1f}%")