PW814GA TURBOFAN PERFORMANCE MODEL
==================================

I built a cycle model of the Pratt & Whitney Canada PW814GA turbofan in
Python, calibrated it at takeoff to public ICAO data, and tested whether
it could predict fuel flow at three lower thrust settings it never saw.
It matches climb out within 1.5%, but at 30% and 7% thrust it misses the
tolerances I set before running anything, and I traced the miss to its
causes.

Main figure: results/hero_plot.png
  Error in predicted fuel flow compared with the ICAO databank. Gray
  boxes are the tolerances, set on 6 November 2026 before any results.
  Orange: first model (constant specific heats). Blue squares: second
  model (real gas properties) at nominal inputs. Light blue: Monte
  Carlo 90% band over the sourced input uncertainty.


THE ENGINE AND THE DATA
-----------------------

* Engine: PW814GA, a two spool, mixed exhaust turbofan of about 68.6 kN
  takeoff thrust.
* Data: ICAO Aircraft Engine Emissions Databank, issue 32B, row UID
  01P22PW141: rated thrust, bypass ratio 5.707, overall pressure ratio
  33.56, and fuel flow at 100, 85, 30 and 7% thrust, all at sea level
  static.
* Engine layout and limits: EASA type certificate data sheet IM.E.096,
  Issue 07: fan, 2 booster stages, 8 stage HP compressor, 2 stage HP
  turbine, 5 stage LP turbine.
* Exhaust: mixed, from the Pratt & Whitney PW800 product page.

Everything else (component efficiencies, pressure losses, the booster
pressure ratio, the mixer loss) is not published for this engine, so I
took typical values from Mattingly's Elements of Gas Turbine Propulsion
and gave each one a sourced range. Every number and its source is in
docs/assumptions-log.txt.


METHOD
------

1. Components. Fan, booster, HP compressor, burner, two turbines, mixer
   and a convergent nozzle, each written as its own function and unit
   tested. The first version used constant specific heats and was
   checked against Mattingly's worked Example 7-6 to within 0.1%. The
   second uses real gas properties (enthalpy and entropy functions that
   vary with temperature and fuel/air ratio, Mattingly Section 2-11),
   checked against Mattingly's gas tables and Examples 6-2 and 6-3.

2. Design point. The fan pressure ratio is solved so the bypass and
   core streams reach the mixer at equal pressure.

3. Calibration, at takeoff only. Two unknowns are tuned to two numbers:
   turbine inlet temperature to match the databank's specific fuel
   consumption, and air mass flow to match its thrust. The resulting
   temperature is an effective value, since the model has no turbine
   cooling air.

4. Off design. At a lower turbine inlet temperature the hardware stays
   fixed, and a solver finds the new balance: both turbine inlets
   choked, LP spool power balance, equal pressures at the mixer, and
   the flow fitting through the fixed nozzle area (Mattingly's fixed
   area turbine method). The turbine temperature is lowered until
   thrust reaches 85, 30 or 7% of takeoff, and the predicted fuel flow
   is compared with the databank.

5. Uncertainty. A one at a time sensitivity study and a 200 run Monte
   Carlo, with every uncertain input drawn from its sourced range and
   the model recalibrated each run.


RESULTS
-------

Error = (model - databank) / databank.

Thrust  Tolerance  Constant cp model  Real gas (nominal)  Real gas, Monte Carlo 90% band
85%     5%         +0.2%   pass       -1.4%   pass        -0.9% to +0.8%
30%     10%        -2.9%   pass       -17.7%  FAIL        -12.5% to +2.6%
7%      20%        +6.5%   pass       -33.5%  FAIL        -20.4% to +19.1%


WHAT THE RESULTS MEAN
---------------------

The first model passed partly by luck. Its constant specific heat burner
formula overstated the energy needed to heat the gas, so it predicted
too much fuel. Meanwhile, holding component efficiencies constant makes
the engine too efficient at part power, so it predicts too little. The
two errors cancelled. Switching to real gas properties removed the first
error and exposed the second.

The nominal inputs are the most optimistic engine the sources allow. I
set every efficiency and loss at the best technology level in
Mattingly's table before seeing any results. The Monte Carlo shows that
across the sourced ranges, the real engine sits inside the model's 90%
band at every point, and 75% of input combinations pass at 30% thrust.
So the model is consistent with the data, but it cannot be validated
more tightly than its inputs allow. I did not change the nominal inputs
after seeing this, since that would be tuning to the validation data.

What matters most at part power is pressure loss at the back of the
engine. The mixer and nozzle losses move the 30% result more than any
component efficiency. At low power the nozzle pressure ratio is close to
1, so a small pressure loss is a large share of the pressure that
actually drives the flow. The mixer loss is the most important input and
also the least well sourced.

Things I checked and ruled out: combustion efficiency at idle is about
99.6%, from the databank's own CO and HC emissions, so it explains less
than half a percent. A trial with generic compressor maps (NASA maps
from pyCycle) did not close the gap either, because on those maps fan
efficiency rises at part speed.

Full details: docs/validation-report.txt


WHAT I WOULD DO NEXT
--------------------

1. A full momentum mixer model (Mattingly Eqs. 7-69 to 7-81), so the
   mixing loss is calculated instead of assumed.
2. Turbine cooling air, which should also bring the calibrated HP
   turbine exit temperature below the 965 C limit. It currently sits
   6 C above.
3. A cross check of one operating point against NASA's pyCycle.
4. Component maps for this class of engine, if better ones than the
   generic NASA set can be found.


RUN IT YOURSELF
---------------

  git clone https://github.com/melmansar/pw814ga-performance-model.git
  cd pw814ga-performance-model
  pip install -r requirements.txt
  python -m pytest              (39 tests)
  python run_pw814ga.py         (calibration and both validations)
  python run_sensitivity.py     (one at a time sensitivity)
  python run_monte_carlo.py     (200 run Monte Carlo, about 20 minutes)
  python make_hero_plot.py      (the main figure)

Folders:
  src/        components, gas properties, cycles, off design, validation
  tests/      unit tests against Mattingly examples, hand calculations
              and regression values
  docs/       problem statement, assumptions log, validation report
  results/    sensitivity and Monte Carlo results, the main figure
  data/raw/   the ICAO databank spreadsheet, issue 32B


SOURCES
-------

* ICAO Aircraft Engine Emissions Databank, issue 32B, published by
  EASA. Row UID 01P22PW141.
* EASA Type Certificate Data Sheet IM.E.096, PW800 Series Engines,
  Issue 07, 8 October 2025.
* Pratt & Whitney, PW800 product page (accessed 10 November 2026).
  https://www.rtx.com/en/prattwhitney/products/business-aviation-engines/pw800
* Mattingly, J. D., Elements of Gas Turbine Propulsion, McGraw Hill,
  1996 (Tata McGraw Hill edition, 2005, sixth reprint 2013).
* NASA pyCycle (OpenMDAO), Apache 2.0 license, for the generic
  compressor maps used in the map trial.