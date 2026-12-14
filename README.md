## AMR Household Simulations - PROGRESS Study ##

A stochastic individual-based simulation of antimicrobial-resistant (ESBL)
colonisation spreading within households over the course of a longitudinal study.

The model follows an SIS-type structure: individuals can be colonised at
baseline, clear colonisation after a sampled carriage duration, and be
(re)colonised through an individual-level force of infection.
Both baseline colonisation and onward transmission include household-level random effects,
so that residents of the same household have correlated parameter values.

---

## Repository contents

- `amr-function.R` defines `amr_sim()`, the simulation function.
- `run-amr-function.R` runs `amr_sim()` across multiple simulations,
 parses the output, and produces plots (main analysis, baseline prevalence 20%).
- `run-amr-function-sensitivity.R` runs the same simulations with baseline prevalence
 drawn between 10% and 30% (sensitivity analysis).

---

## Requirements

- base R.
- `install.packages("scales")` required for plotting.
- `set.seed()` is called in the run script for reproducibility.

---

## Running the simulation

Put all files in the same folder, set it as the working directory, and run:

```r
source("run-amr-function.R")               # main analysis: prevalence 20%
source("run-amr-function-sensitivity.R")   # sensitivity analysis: prevalence 10-30%
```

Each script runs 100 simulations of 100 households for 350 days, prints a summary and draws the plots.

To run a single simulation from R:

```r
source("amr-function.R")

set.seed(1234)

ab   <- ab_table(duration_mu = 60)     # (a, b) pairs and the prevalence each sustains
pair <- pick_ab(ab, target = 0.2)      # one pair that keeps prevalence at 20%

result <- amr_sim(
  N_households = 100,
  prev_initial = 0.2,
  rho          = 0.2,
  a            = pair$a,
  b            = pair$b,
  days_study   = 350,
  duration_mu  = 60,
  duration_k   = 10
)
```

---

## What each function does

`amr-function.R` contains four functions:

| Function | What it does |
|----------|--------------|
| `steady_prev(a, b)` | Works out the prevalence that a given `a` and `b` would keep the population at in the long run. |
| `ab_table()` | Draws 10,000 (`a`, `b`) pairs from the protocol distributions and runs `steady_prev()` on each. Run once; takes about 20 seconds. |
| `pick_ab(tab, target)` | Picks one pair from that table whose long-run prevalence is within 0.01 of `target`. |
| `amr_sim()` | Runs one simulation: creates the households, colonises people on day 1, then simulates colonisation and clearance day by day. |

Both run scripts do the following:

1. Call `ab_table()` once.
2. For each of 100 simulations, set the baseline prevalence and draw a `rho` (0.1-0.3),
   pick a matching (`a`, `b`) pair with `pick_ab()`, and run `amr_sim()`.
   - `run-amr-function.R`: baseline prevalence fixed at 20% (the protocol value).
   - `run-amr-function-sensitivity.R`: baseline prevalence drawn uniformly between 10% and 30%
     for each simulation, since community prevalence is uncertain.
3. Collect colonised people, prevalence and new colonisation events per day.
4. Print a summary and plot prevalence and cumulative new colonisations over time.

---

## Model parameters

| Parameter      | Default | Description |
|----------------|---------|-------------|
| `N_households` | 100     | Number of households simulated. |
| `HH_SIZES`     | 2:6     | Household sizes (6 = "6 or more"). Set at the top of the function file. |
| `HH_PROBS`     | 0.269, 0.243, 0.239, 0.142, 0.107 | Share of households of each size, Singapore Census 2020. One-person households are excluded because the study enrols households with 2 or more members. |
| `prev_initial` | 0.2     | Population-average prevalence of ESBL colonisation at baseline. 20% in the main analysis; 10-30% in the sensitivity analysis. |
| `rho`          | 0.2     | How alike people in the same household are at baseline (0 to 1). 0 gives independent individual draws; higher values cluster carriage more strongly within households. Drawn between 0.1 and 0.3 in both run scripts. |
| `a`            | 0.0015  | Community rate of colonisation per day. One value per simulation, from `pick_ab()`. |
| `b`            | 0.005   | Extra rate per day for each colonised household member. One value per simulation, from `pick_ab()`. |
| `sigma_a_hh`   | 0.5     | SD of the household random effect on `a` (log scale). Controls how much households differ in their community rate. |
| `days_study`   | 350     | Number of days simulated. |
| `duration_mu`  | 60      | Mean duration of colonisation in days (negative binomial mean). |
| `duration_k`   | 10      | Negative binomial dispersion (size) parameter for carriage duration. |
| `alpha_1`, `alpha_2` | 2, 2000 | Beta shape parameters for `a`, used in `ab_table()`. |
| `beta_1`, `beta_2`   | 2, 600  | Beta shape parameters for `b`, used in `ab_table()`. |

---

## Model structure

**Household sizes.** Each household's size is drawn from `HH_SIZES` with probabilities `HH_PROBS`.

**Baseline colonisation.** Each household draws its own chance of colonisation per person
from a Beta distribution with mean `prev_initial`; `rho` sets how widely households differ.
Each member is then colonised with that household's chance. Some households end up with
several carriers and many with none, while the overall prevalence stays at `prev_initial`.

**Choosing `a` and `b`.** In each household, people get colonised (at rate `a + b × number
colonised`) and carriers clear (on average after `duration_mu` days). Prevalence settles where
these two balance. `steady_prev()` finds that level for a given `a` and `b`, and `pick_ab()`
chooses a pair whose level matches `prev_initial`, so prevalence stays stable during the study.
`a` and `b` still vary between simulations, because each simulation picks its own pair.

**Carriage duration.** Durations are drawn from a negative binomial with mean
`duration_mu` and dispersion `duration_k`. Baseline carriers additionally have
their already-elapsed carriage interval-censored via a uniform draw.

**Transmission (force of infection).** For each uncolonised individual on each
day, the force of infection is `a_hh + b * (number colonised in household)`,
where `a_hh` is `a` multiplied by a household random effect drawn once per household
(log scale, SD `sigma_a_hh`, average effect 1). The rate is converted to a daily
probability via `1 - exp(-foi)`, and new colonisation events are Bernoulli draws.
Newly colonised individuals are marked colonised for their sampled duration, capped
at the end of the study period.

---

## Output

`amr_sim()` returns a list with:

- `tm` — an (individuals x days) matrix of colonisation status (1 = colonised).
- `foi` — an (individuals x days) matrix of each person's daily probability of being
  colonised (0 on days they are already colonised).
- `events` — a vector of new colonisation events per day (length `days_study`).
- `population` — a table with one row per person: `individual_id`, `household_id` and
  `colonised` (status on day 1). Row order matches `tm` and `foi`.
- `params` — the `a` and `b` values used.

Both run scripts print:

- households with 2 or more colonised on day 1 (median [IQR]);
- new colonisation events per 100 households over 350 days (median [IQR]);
- new colonisation events per household per week (median [IQR]).

`run-amr-function-sensitivity.R` also prints the same numbers split by baseline
prevalence (10-15%, 15-20%, 20-25%, 25-30%).

---

## Reproducibility

Because the model is stochastic, set a seed before running (the run script does
this) and record it alongside any saved output so results can be regenerated
exactly.

---

## Contact

Dhairya Kansal — Saw Swee Hock School of Public Health — dhairya.kansal@u.nus.edu
