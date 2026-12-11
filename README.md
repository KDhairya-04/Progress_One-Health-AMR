## AMR Household Simulations - PROGRESS Study ##

A stochastic individual-based simulation of antimicrobial-resistant (ESBL)
colonisation spreading within households over the course of a longitudinal study.

The model follows an SIS-type structure: individuals can be colonised at
baseline, clear colonisation after a sampled carriage duration, and be
(re)colonised through an individual-level force of infection.
Baseline colonisation is clustered within households (beta-binomial, set by `rho`),
and onward transmission includes a household-level random effect on the community rate.
The transmission parameters `a` and `b` are chosen for each simulation so that they
sustain that simulation's baseline prevalence, so prevalence stays stable over the study.

This version is based on `amr-function.R` and `run-amr-func.R` by Thomas Crellen
(November 2026). The differences are listed under "Changes from the original version".

---

## Repository contents

- `amr-function-simple.R` defines the household size distribution and four functions:
  - `steady_prev()` works out the prevalence that a given (`a`, `b`) pair sustains.
  - `ab_table()` draws (`a`, `b`) pairs from the protocol distributions and stores the prevalence each sustains.
  - `pick_ab()` picks one pair whose sustained prevalence matches a target.
  - `amr_sim()` runs one simulation.
- `run-amr-func-simple.R` runs `amr_sim()` across multiple simulations,
  parses the output, prints a summary and produces plots.

---

## Requirements

- base R only (no extra packages; plots use base graphics).
- `set.seed()` is called in the run script for reproducibility.

---

## Running the simulation

Put both files in the same folder, set that folder as the working directory, and
source the run script, which loads the function file itself:

```r
setwd("path/to/folder")
source("run-amr-func-simple.R")
```

To run a single simulation by hand:

```r
source("amr-function-simple.R")

set.seed(1234)

ab   <- ab_table(duration_mu = 60, n_draws = 10000)   # about 20 seconds
pair <- pick_ab(ab, target = 0.2)                     # a pair that sustains 20% prevalence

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

If R reports `argument matches multiple formal arguments`, an older `amr_sim()` is
still loaded. Clear the workspace with `rm(list = ls())`, source
`amr-function-simple.R` again, and check with `args(amr_sim)` that `a` and `b` are listed.

---

## Model parameters

### Household sizes

Defined once at the top of `amr-function-simple.R` and used by both `steady_prev()` and `amr_sim()`.

| Object     | Value | Description |
|------------|-------|-------------|
| `HH_SIZES` | 2:6   | Household sizes. 6 stands for "6 or more". |
| `HH_PROBS` | 0.269, 0.243, 0.239, 0.142, 0.107 | Share of households of each size: Singapore Census 2020, one-person households excluded (the study enrols HCUs with two or more members) and the rest rescaled to sum to 1. Mean size 3.6. |

### `amr_sim()`

All parameters are arguments to `amr_sim()` with the defaults shown.

| Parameter      | Default | Description |
|----------------|---------|-------------|
| `N_households` | 100     | Number of households simulated. |
| `prev_initial` | 0.2     | Population-average prevalence of ESBL colonisation at baseline. The realised mean equals this value exactly. |
| `rho`          | 0.2     | Within-household correlation at baseline (0 to 1). If one member is colonised, the chance another member is colonised is `prev_initial + rho * (1 - prev_initial)`. 0 gives independent individual draws. |
| `a`            | 0.0015  | Community rate (per day). One value per simulation, normally taken from `pick_ab()`. |
| `b`            | 0.005   | Household rate per colonised household member (per day). One value per simulation, normally taken from `pick_ab()`. |
| `sigma_a_hh`   | 0.5     | SD of the household random effect on the community rate (log scale). The effect has mean 1, so it spreads households apart without raising the average rate. |
| `days_study`   | 350     | Number of days simulated. |
| `duration_mu`  | 60      | Mean duration of colonisation in days (negative binomial mean). |
| `duration_k`   | 10      | Negative binomial dispersion (size) parameter for carriage duration. |

### `ab_table()` and `pick_ab()`

| Parameter     | Default | Description |
|---------------|---------|-------------|
| `duration_mu` | 60      | Mean carriage duration used when working out sustained prevalence. Keep it the same as in `amr_sim()`. |
| `n_draws`     | 10000   | Number of (`a`, `b`) pairs drawn. |
| `alpha_1`     | 2       | Beta shape parameter 1 for `a`. |
| `alpha_2`     | 2000    | Beta shape parameter 2 for `a`. |
| `beta_1`      | 2       | Beta shape parameter 1 for `b`. |
| `beta_2`      | 600     | Beta shape parameter 2 for `b`. |
| `target`      | none    | (`pick_ab`) Prevalence the chosen pair must sustain. |
| `tol`         | 0.01    | (`pick_ab`) Allowed difference between the pair's sustained prevalence and `target`. |

### Run script settings (`run-amr-func-simple.R`)

| Setting        | Value       | Description |
|----------------|-------------|-------------|
| `N_sim`        | 100         | Number of simulations. |
| `N_households` | 100         | Households per simulation. |
| `N_days`       | 350         | Days per simulation. |
| `prev_range`   | 0.10 - 0.30 | Each simulation draws its baseline prevalence uniformly from this range. |
| `rho_range`    | 0.10 - 0.30 | Each simulation draws its `rho` uniformly from this range. |

---

## Model structure

**Household sizes.** Each household's size is drawn from `HH_SIZES` with
probabilities `HH_PROBS`.

**Baseline colonisation.** Each household draws its own per-person probability
`p_h ~ Beta(prev_initial * s, (1 - prev_initial) * s)`, with `s = 1/rho - 1`.
Each member is then colonised with probability `p_h`, so the number colonised in a
household follows a beta-binomial distribution. The mean of `p_h` is exactly
`prev_initial`, so the realised prevalence does not drift from the target;
`rho` sets how much households differ. With `rho = 0` every household uses
`prev_initial` and the model reduces to independent binomial draws.

**Choosing `a` and `b`.** In a household of size n, the number colonised K changes
each day: each uncolonised member is colonised with probability
`1 - exp(-(a + b*K))`, and each carrier clears with probability `1/duration_mu`.
`steady_prev()` solves for the long-run distribution of K under these rules
(the steady state of the household chain-binomial process) and averages over
household sizes to give the prevalence that (`a`, `b`) sustains. `ab_table()` does
this for many pairs drawn from `a ~ Beta(alpha_1, alpha_2)` and
`b ~ Beta(beta_1, beta_2)`, and `pick_ab()` keeps one whose sustained prevalence is
within `tol` of the simulation's baseline prevalence. Starting prevalence and the
transmission process therefore agree, and prevalence stays stable over the study.

**Carriage duration.** Durations are drawn from a negative binomial with mean
`duration_mu` and dispersion `duration_k`. Baseline carriers additionally have
their already-elapsed carriage interval-censored via a uniform draw.

**Transmission (force of infection).** For each uncolonised individual on each
day, the force of infection is `a_hh + b * (number colonised in household)`,
where `a_hh = a * exp(u_a_hh)` and `u_a_hh ~ Normal(-sigma_a_hh^2 / 2, sigma_a_hh)`
is drawn once per household and fixed for the whole run (mean of `exp(u_a_hh)` is 1).
Each person uses their own `a_hh`. The rate is converted to a daily probability via
`1 - exp(-foi)`, and new colonisation events are Bernoulli draws. Newly
colonised individuals are marked colonised from the next day for their sampled
duration, capped at the end of the study period.

---

## Output

`amr_sim()` returns a list with:

- `tm` — an (individuals x days) matrix of colonisation status (1 = colonised).
- `foi` — an (individuals x days) matrix of each person's daily probability of
  being colonised (0 on days the person is already colonised).
- `events` — a vector of new colonisation events per day (length `days_study`).
- `population` — a data frame with one row per person: `individual_id`,
  `household_id` and `colonised` (status on day 1). Row i matches row i of `tm` and `foi`.
- `params` — the `a` and `b` values used.

`run-amr-func-simple.R` prints:

- the share of households with 2 or more colonised on day 1;
- the range of mean prevalence over the study across simulations;
- new colonisation events per 100 households over 350 days (median [IQR]);
- new colonisation events per household per week (median [IQR]);
- the same event numbers split by baseline prevalence (10-15%, 15-20%, 20-25%, 25-30%);

and plots prevalence over time and cumulative new colonisations, one grey line per
simulation and the mean in black.

---

## Results (100 simulations, 100 households, 350 days, seed 1234)

- Households with 2 or more colonised on day 1: median 17% [IQR 14%, 23%]
  (about 15% if household members were independent).
- Prevalence stays at each simulation's starting level throughout the study.
- New colonisation events per 100 households: median 389 [IQR 321, 496],
  equivalent to 0.078 per household per week.
- By baseline prevalence (median events per 100 households; per household per week):

| Baseline prevalence | Events per 100 households | Per household per week |
|---------------------|---------------------------|------------------------|
| 10-15%              | 270                       | 0.054                  |
| 15-20%              | 347                       | 0.069                  |
| 20-25%              | 449                       | 0.090                  |
| 25-30%              | 561                       | 0.112                  |

At 0.078 events per household per week, about 260 HCUs give ~1,000 new colonisation
events over 350 days; 350 HCUs give ~1,360. These counts include every new
colonisation; with visits every 1-2 months some short episodes will be missed.

---

## Changes from the original version

1. **Household sizes:** Singapore Census 2020 sizes 2-6 instead of Poisson(`house_size`),
   which gave about 11% one-person and 9% seven-plus households.
2. **Baseline colonisation:** beta-binomial with `rho` instead of a logit-normal household
   effect (`sigma_hh`). Prevalence stays at the target (`sigma_hh = 1` gave about 24% for a 20% target).
3. **`a` and `b`:** one pair per simulation, matched to the baseline prevalence, instead of
   one draw per person. With per-person draws prevalence fell from about 24% to about 12%
   within two months.
4. **Uncertainty:** baseline prevalence (10-30%) and `rho` (0.1-0.3) are drawn per simulation.
5. **Household effect on `a`:** mean 1 (the original raised the average community rate by about 13%).
6. **Indexing fix:** `a_hh[population$household_id[uncolon_idx]]` changed to `a_hh[uncolon_idx]`,
   since `a_hh` is already one value per person.
7. **Outputs:** `foi` documented as the full people x days matrix; `population` and `params` added.
8. **Carriage duration defaults:** `duration_mu = 60`, `duration_k = 10` in the function, matching the run script.

---

## Reproducibility

Because the model is stochastic, set a seed before running (the run script does
this) and record it alongside any saved output so results can be regenerated
exactly. `ab_table()` uses random draws too, so call it after `set.seed()`.

---

## Contact

Original model: Thomas Crellen — Saw Swee Hock School of Public Health — thomas.crellen@nus.edu.sg
