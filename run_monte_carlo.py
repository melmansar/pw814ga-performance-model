"""Monte Carlo uncertainty study for the real gas PW814GA model.

Each run draws every uncertain input at random (uniform) within its
sourced range, recalibrates at takeoff, and predicts fuel flow at 85,
30 and 7% thrust. Results go to results/monte_carlo.csv and
results/monte_carlo_summary.txt.
"""

import numpy as np
from src.validation import validate, NOMINAL, RANGES

N_RUNS = 200
SEED = 1                      # fixed, so anyone can reproduce the exact runs
TOLERANCES = [5, 10, 20]      # %, set 6 November
POINTS = ["85%", "30%", "7%"]

rng = np.random.default_rng(SEED)
rows = []
failures = 0

for run in range(N_RUNS):

    inputs = dict(NOMINAL)

    for name, (low, high, source) in RANGES.items():

        inputs[name] = rng.uniform(low, high)

    try:

        T_t4, errors = validate(inputs)
        rows.append([inputs[name] for name in RANGES] + [T_t4] + list(errors))

    except Exception:

        failures += 1

    print(f"run {run + 1}/{N_RUNS} done ({failures} failed)")

data = np.array(rows)
header = ",".join(list(RANGES) + ["T_t4"] + [f"error_{p}" for p in POINTS])
np.savetxt("results/monte_carlo.csv", data, delimiter=",", header=header, comments="")

errors = data[:, -3:]
lines = ["MONTE CARLO STUDY: REAL GAS PW814GA MODEL",
         f"{len(data)} converged runs of {N_RUNS} (seed {SEED}); inputs uniform in RANGES.",
         "Error = (model - databank) / databank, in %.", "",
         f"{'point':6s} {'min':>8s} {'5th %':>8s} {'median':>8s} {'95th %':>8s} {'max':>8s}  within tolerance"]

for k, point in enumerate(POINTS):

    e = errors[:, k]
    p5, p50, p95 = np.percentile(e, [5, 50, 95])
    inside = 100 * np.mean(np.abs(e) <= TOLERANCES[k])
    lines.append(f"{point:6s} {e.min():8.2f} {p5:8.2f} {p50:8.2f} {p95:8.2f} {e.max():8.2f}"
                 f"  {inside:5.1f}% of runs (tol {TOLERANCES[k]}%)")

with open("results/monte_carlo_summary.txt", "w") as file:
    file.write("\n".join(lines) + "\n")
    
print("\n".join(lines))