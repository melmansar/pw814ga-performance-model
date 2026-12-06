"""Hero plot for the README: fuel flow error vs thrust setting for
both model versions, with the Monte Carlo 90% band and the tolerances
set before any results. Saves results/hero_plot.png.
"""

import numpy as np
import matplotlib.pyplot as plt

POINTS = ["7%", "30%", "85%"]            # left to right: idle to climb out
TOLERANCE = [20, 10, 5]                  # %, set 6 November
V1_CONSTANT_CP = [6.46, -2.91, 0.17]     # tests/test_cycle.py, constant cp regression
V2_REAL_GAS = [-33.48, -17.67, -1.45]    # tests/test_cycle.py, real gas regression

data = np.genfromtxt("results/monte_carlo.csv", delimiter=",", names=True)
mc = [data["error_7"], data["error_30"], data["error_85"]]
p5 = [np.percentile(e, 5) for e in mc]
p50 = [np.percentile(e, 50) for e in mc]
p95 = [np.percentile(e, 95) for e in mc]

BLUE, ORANGE, GRAY, INK = "#257de0", "#f47230", "#d9d9d9", "#333333"
x = np.arange(len(POINTS))

fig, ax = plt.subplots(figsize=(7, 4.2))

# tolerance: allowed zone at each thrust setting
for xi, tol in zip(x, TOLERANCE):
    ax.fill_between([xi - 0.35, xi + 0.35], -tol, tol, color=GRAY, alpha=0.6, lw=0)
ax.axhline(0, color=INK, lw=1)

# Monte Carlo 90% band (5th to 95th percentile) and median
ax.vlines(x + 0.12, p5, p95, color=BLUE, lw=6, alpha=0.3,
          label="Real gas, Monte Carlo 90% band")
ax.plot(x + 0.12, p50, "o", ms=8, mfc="white", mec=BLUE, mew=2,
        label="Real gas, Monte Carlo median")

# nominal results of both versions
ax.plot(x + 0.12, V2_REAL_GAS, "s", ms=8, color=BLUE, label="Real gas, nominal inputs")
ax.plot(x - 0.12, V1_CONSTANT_CP, "o", ms=8, color=ORANGE, label="Constant cp, nominal inputs")

ax.set_xticks(x, [f"{p} thrust" for p in POINTS])
ax.set_ylabel("Fuel flow error vs ICAO databank [%]")
ax.set_title("PW814GA model: predicted fuel flow at part power", loc="left", color=INK)
ax.text(x[-1] - 0.35, 5.8, "gray: tolerance, set before results", fontsize=8, color="#666666", va="bottom")
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
ax.grid(axis="y", color="#eeeeee")
ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8, loc="lower right")

fig.tight_layout()
fig.savefig("results/hero_plot.png", dpi=200)