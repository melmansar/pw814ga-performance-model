"""One at a time sensitivity study for the real gas PW814GA model.

Each run sets one input to the end of its range, recalibrates at
takeoff, and predicts fuel flow at 85, 30 and 7% thrust.
Results are written to results/sensitivity.txt.
"""

from src.validation import validate, NOMINAL, RANGES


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