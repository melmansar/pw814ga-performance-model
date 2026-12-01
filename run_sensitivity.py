"""One at a time sensitivity study for the real gas PW814GA model.

Each run sets one input to the end of its range, recalibrates at
takeoff, and predicts fuel flow at 85, 30 and 7% thrust.
Results are written to results/sensitivity.txt.
"""

from src.validation import validate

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
    "pi_mixer":   (0.97, 0.99, "NO SOURCE YET: placeholder range"),

}


def fmt(errors):

    return "  ".join(f"{e:+7.2f}" for e in errors)


lines = []
lines.append("SENSITIVITY STUDY: REAL GAS PW814GA MODEL")
lines.append("Error = (model - databank) / databank, in %, at 85 / 30 / 7% thrust.")
lines.append("Every run is recalibrated at takeoff first.")
lines.append("")
lines.append(f"{'case':28s} {'Tt4 [K]':>8s}     85%      30%       7%")

T_t4, errors = validate(NOMINAL)
lines.append(f"{'nominal':28s} {T_t4:8.1f}  {fmt(errors)}")
print(lines[-1])

for name, (low, high, source) in RANGES.items():

    for value in (low, high):

        if value == NOMINAL[name]:

            continue

        inputs = dict(NOMINAL)
        inputs[name] = value
        label = f"{name} = {value}"

        try:

            T_t4, errors = validate(inputs)
            lines.append(f"{label:28s} {T_t4:8.1f}  {fmt(errors)}")

        except Exception as error:

            lines.append(f"{label:28s}  did not converge ({error})")

        print(lines[-1])

lines.append("")
lines.append("Sources for the ranges:")

for name, (low, high, source) in RANGES.items():

    lines.append(f"  {name}: {low} to {high}, {source}")

with open("results/sensitivity.txt", "w") as file:
    
    file.write("\n".join(lines) + "\n")