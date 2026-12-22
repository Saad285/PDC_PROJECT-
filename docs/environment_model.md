# Environmental model (wind, temperature, humidity, fuel)

Implemented in `src/common/fg.c` (functions `emc_percent`, `damping`, `wind_factor`, `env_fill_tables`, `ignite_p`).
It extends the original propagation rule; **`env == 0` (no environment flag) reproduces the original model bit for
bit** (tests check 17646 / 126078 burned cells against the original repository).

> This is a **simplified probabilistic cellular-automaton model**, not Rothermel's model and **not validated against
> real fires**. Its purpose is to make the simulation respond to weather and fuel in physically plausible directions
> so that the parallel implementations compute a realistic, irregular workload. Do not use it for real decisions.

## 1. Where propagation is computed (the integration point)
There is exactly one place: `fg_step_rows()` in `src/common/fg.c`. Sequential, pthreads, OpenMP, MPI, hybrid, dynamic
load balancing and the ensemble all call it (they only differ in *which rows* each worker passes). The environment is
therefore integrated **inside the kernel**, through one function, `ignite_p()`; no parallel driver contains model code,
so all implementations necessarily apply identical rules. Everything remains a pure function of
(global cell, step, configuration), so results stay bit-identical across implementations.

## 2. Equations
For an UNBURNED cell and **one** burning neighbour at offset (di, dj):

```
p = p_h * k_fuel * eta(m_f / Mx_fuel) * p_wind(V * WAF_fuel, phi) * w_dist(di,dj) * p_slope          (clamped to [0,1])
```
A burning cell keeps burning with probability `p_cont = 1 - 1/tau`, `tau = 1 + load_fuel / load_shrub`.
Each of the 8 burning neighbours gets an independent random draw (hash of global row, column, step, neighbour), the
cell ignites if any draw succeeds (as in the original model).

| Term | Definition | Source / status |
|---|---|---|
| `p_h` | 0.58 | Alexandridis et al. (2008) via the original repository (constants not independently re-checked here) |
| `m_f` (dead fuel moisture, %) | equals the equilibrium moisture content EMC(T, RH): with `T_F = 1.8 T_C + 32`, `H` = RH %: `H<10: 0.03229 + 0.281073 H - 0.000578 H T_F`; `10<=H<50: 2.22749 + 0.160107 H - 0.014784 T_F`; `H>=50: 21.0606 + 0.005565 H^2 - 0.00035 H T_F - 0.483199 H`; clipped to 0..30 % | **Fosberg / Simard EMC regression.** Coefficients **verified against one secondary source** (MetricGate documentation of the Fosberg Fire Weather Index, read 2026-11-11). Primary sources (Simard 1968, Fosberg) could not be fetched (HTTP 403) - **check the coefficients and their validity range against Simard (1968) before citing**. The formula has small jumps at H=10 and H=50. |
| `eta` (moisture damping) | `r = min(1, m_f/Mx)`, `eta = 1 - 2r + 1.5 r^2 - 0.5 r^3` (0 at `r >= 1`, 1 at `r = 0`) | Same polynomial as in the Fosberg Fire Weather Index (verified in the same secondary source, there with Mx = 30 %). Using a **fuel-specific `Mx`** is our generalisation. Rothermel's own damping polynomial was **not** verified and is not used. |
| `p_wind` | **default (cosine):** `exp(c1 V_eff cos(phi))`; **published (`--wind-model alexandridis`):** `exp(c1 V_eff) exp(c2 V_eff (cos(phi) - 1))`; `c1 = 0.045`, `c2 = 0.131`, `V_eff` in m/s | The published form is Alexandridis et al. (2008) as used by the original repository. The default cosine form keeps the same head-fire factor `exp(c1 V)` but makes the flank factor 1 and the back factor `exp(-c1 V)`. **Why changed:** with the published form the flank factor is `exp((c1-c2)V) < 1` and, once moisture damping lowers the base probability, wind *extinguishes* marginal fires instead of elongating them (measured: RH 55 %, 30 km/h: area 1186 -> 246 cells; see section 5). The cosine form is our modelling choice, not a published equation. |
| `phi` | angle between the direction the wind blows **toward** and the spread direction (burning neighbour -> target cell) | geometry, tested for all 8 compass directions |
| `V_eff` | `V * WAF_fuel`, `V = km/h / 3.6` | `WAF`: **assumption** (canopy sheltering reduces wind at the fuel bed; concept from Albini & Baughman 1979, numeric values not verified) |
| `w_dist` | 1 (orthogonal), `1/sqrt(2)` (diagonal) | assumption: for a fixed time step the crossing probability scales ~1/distance |
| `p_slope` | `exp(0.078 atan(dE / L))`, `L = 30 m` or `30 sqrt(2) m` | Alexandridis et al. (2008) via the original repository, unchanged |

Direction convention: the wind direction is the **meteorological bearing the wind blows FROM** (N = 0, E = 90,
clockwise). Wind from N blows toward S and pushes the fire south. Rows grow southward, columns eastward.

## 3. Inputs, ranges, units
| Input | Range (enforced by the C parser and the UI) | Notes |
|---|---|---|
| wind speed | 0 - 100 km/h (`--wind-kmh`) | converted to m/s internally |
| wind direction | N, NE, E, SE, S, SW, W, NW or degrees (`--wind-from`) | meteorological "from" |
| temperature | -10 - 50 degC (`--temp`) | enters only through EMC (fuel drying) |
| relative humidity | 0 - 100 % (`--rh`) | lower RH -> lower EMC -> drier fuel -> higher `eta` |
| fuel type | `grass`, `shrub`, `forest`, `dense`, `mixed` (`--fuel`) | `mixed` = landscape from the original elevation/density layers (low = grass, mid = shrubs, high = forest or dense forest by density) |
| ignition location | row / column in % of the grid (`--ign`) | default = original position |
| wind model | `cosine` (default), `alexandridis` (`--wind-model`) | |

Temperature/humidity limits are our UI restrictions; the validity range of the EMC regression itself is **unverified**.

## 4. Fuel parameters (ASSUMPTIONS, not measurements)
Qualitative ordering follows the Anderson (1982) NFFL fuel models used as analogues (1 short grass, 5 brush, 8 closed
timber litter, 10 timber with understory). **The numeric values below were recalled, not verified against INT-122
(the PDF could not be fetched); the magnitudes of `k`, `WAF` are modelling assumptions.** They are table entries in
`FUEL[]` in `fg.c` and can be changed in one place.

| Fuel | load (kg/m2) | Mx (%) | k (relative spread) | WAF | mean burn time tau (steps) |
|---|---|---|---|---|---|
| Dry grass (NFFL 1) | 0.166 | 12 | 3.0 | 1.0 | 1.21 |
| Shrubs/bushes (NFFL 5) | 0.785 | 20 | 1.0 | 0.8 | 2.00 (= original p_cont 0.5) |
| Normal forest (NFFL 8) | 1.121 | 30 | 0.3 | 0.5 | 2.43 |
| Dense forest (NFFL 10) | 2.690 | 25 | 0.5 | 0.4 | 4.43 |

Meaning: dry grass ignites easily but has a low moisture of extinction (burns only when dry) and little fuel, so it
burns out quickly; forests have a high extinction moisture, burn longer (higher load) but ignite less readily; dense
forest burns longer than normal forest. In this CA a front can advance at most one cell per step, so long burn times
also raise the front speed.

## 5. Measured behaviour (tests/test_env.c, 5 seeds averaged, 300x300, identical terrain per pair)
All numbers below are copied from `results/env_test_output.txt` (403 checks, 0 failures).

* **Wind direction** (40 km/h): the burned-area centroid moves toward where the wind blows for all 8 compass points (+12.7 to +19.8 cells along-wind relative to calm).
* **Wind speed** (from W, RH 55 %): downwind (east) extent 29.0 / 34.0 / 49.2 / 54.6 / 61.0 cells and upwind (west) extent 35.2 / 24.8 / 20.4 / 9.0 / 9.0 at 0 / 15 / 30 / 45 / 60 km/h; area 1186 -> 2003 cells.
* **With vs against wind** (30 km/h): wind from W: east 62.0, west 39.2; wind from E: east 35.0, west 62.0.
* **Humidity** (shrubs, 25 degC, 20 km/h): RH 20 / 40 / 60 / 80 % -> EMC 4.3 / 7.5 / 10.5 / 15.9 %, area 13471 / 6920 / 894 / 129 cells.
* **Temperature** (shrubs, RH 30 %): 0 / 15 / 30 / 45 degC -> EMC 6.56 / 6.16 / 5.76 / 5.36 %, area 9439 / 9838 / 10858 / 11742 cells (a real but modest effect: the regression changes EMC by only ~1.2 points over 45 degC).
* **Fuels** (30 degC, RH 30 %, 20 km/h from W): dry grass 19081, shrubs 10858, dense forest 5246, normal forest 227 cells; dry grass front reaches 76 cells downwind vs 13 for normal forest. Under milder weather (20 degC, RH 50 %, 10 km/h) grass barely burns (209 cells; EMC above its extinction moisture limit) while dense forest burns 2670 cells.
* **Extremes:** dry grass at RH 100 % does not spread beyond the ignition disc (113 cells); dry/hot/windy grass front 76 cells downwind vs 25 for humid/cool/calm dense forest.
* **Published Alexandridis wind term** (RH 55 %, 30 km/h): area 246 vs 1186 calm - suppression instead of elongation, the reason for the default.
* **Parallel consistency:** `tests/run_tests.sh` section 3b: 148 comparisons on 4 weather/fuel configurations (including the published-wind variant); pthreads (1-8 threads), OpenMP (3 schedules), MPI (1-8 ranks, blocking and non-blocking halo, dynamic load balancing) and hybrid all gave the same checksum as the sequential code. Whole suite: 439 passed, 0 failed (`results/test_run_env.txt`).

## 6. Limitations and honesty notes
* Not Rothermel: no heat balance, no reaction intensity, no fuel particle geometry; the CA has a hard maximum front speed of 1 cell per step.
* Dead fuel moisture equals EMC (no time lag, no rain, no live fuel moisture); temperature acts only through EMC.
* Fuel table values, `k`, `WAF`, the burn-time rule and the distance factor are modelling assumptions (section 4); the cosine wind term is our choice.
* Constants `p_h`, `c1`, `c2`, `a` come from the original repository and were not re-derived from the paper in this work.
* The EMC regression coefficients are confirmed by one secondary source only; primary-source and validity-range check outstanding.
* Results are stochastic (hash-based random numbers): single runs differ from averages; tests average 5 seeds.
* Not validated against observed fire perimeters.

## 7. References
* Alexandridis, A. et al. (2008). A cellular automata model for forest fire spread prediction: the case of the wildfire that swept through Spetses Island in 1990. *Applied Mathematics and Computation* 204(1), 191-201.
* Simard, A.J. (1968). The moisture content of forest fuels - I. A review of the basic concepts. Forest Fire Research Institute Information Report FF-X-14 (EMC regression; not read directly).
* Fosberg, M.A. (1978). Weather in wildland fire management: the fire weather index (Fosberg Fire Weather Index; damping polynomial and EMC branches as documented at https://metricgate.com/docs/fosberg-fire-weather-index/).
* Anderson, H.E. (1982). Aids to determining fuel models for estimating fire behavior. USDA Forest Service INT-122 (fuel-model analogues; values not verified).
* Rothermel, R.C. (1972). A mathematical model for predicting fire spread in wildland fuels. USDA INT-115 (concept of moisture damping and moisture of extinction; formulas not used).
* Albini, F.A., Baughman, R.G. (1979). Estimating windspeeds for predicting wildland fire behavior. USDA INT-221 (concept of wind reduction under canopy; numeric WAF values are assumptions).
