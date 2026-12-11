## Household AMR survey simulation (simple version, v4)
## Function wrapper
## Same structure as Thomas Crellen's amr_sim() (November 2026).
##
## Changes from Thomas's version:
##   1. Household sizes drawn from the Singapore size distribution (2-6 people)
##      instead of Poisson(house_size).
##   2. Baseline colonisation: prevalence exactly prev_initial, with a household
##      effect set by rho (beta-binomial; rho = 0 means no household effect).
##   3. a_hh indexing fixed: each person uses their own value.
##   4. The household table is returned ($population).
## Changes in v2:
##   5. One (a, b) pair per simulation, chosen from pairs that keep prevalence
##      at the baseline level, so prevalence no longer falls
##      from 20% to ~11% during the study.
##   6. The household effect on a has mean 1, so it adds variation between
##      households without raising the average a.
## Changes in v3:
##   7. Baseline prevalence is uncertain: each simulation draws its own value
##      (e.g. uniform 10-30%) and uses an (a, b) pair that sustains it.
##      ab_table() computes the prevalence every (a, b) draw sustains, once;
##      pick_ab() then picks a pair matching each simulation's prevalence.
## Changes in v4 (run script only):
##   8. rho is also uncertain: each simulation draws its own value (0.1-0.3).

## -----------------------------------------------------------------------------
## Part 1. Find (a, b) pairs that keep prevalence at the baseline level
## For one household of size n, the number colonised K moves day to day:
## each uncolonised member is colonised with prob 1 - exp(-(a + b*K)),
## each carrier clears with prob 1/duration_mu. The long-run share of time
## at each K gives the prevalence that (a, b) can sustain.
## -----------------------------------------------------------------------------
steady_prev <- function(a, b, duration_mu = 60,
                        size_values = 2:6, size_probs = c(.269, .243, .239, .142, .107)) {
  mean_K <- sapply(size_values, function(n) {
    P <- matrix(0, n + 1, n + 1)                      # one-day transition matrix, K -> K'
    for (k in 0:n) {
      new  <- dbinom(0:(n - k), n - k, 1 - exp(-(a + b * k)))   # new colonisations
      lost <- dbinom(0:k, k, 1 / duration_mu)                    # clearances
      for (l in 0:k) P[k + 1, k - l + 0:(n - k) + 1] <- P[k + 1, k - l + 0:(n - k) + 1] + new * lost[l + 1]
    }
    A <- t(P) - diag(n + 1); A[n + 1, ] <- 1          # solve pi P = pi, sum(pi) = 1
    pi <- solve(A, c(rep(0, n), 1))
    sum(pi * (0:n))                                   # average number colonised
  })
  sum(size_probs * mean_K) / sum(size_probs * size_values)
}

## Draw (a, b) pairs from the protocol distributions and work out the
## prevalence each pair sustains. Run once; takes about 20 seconds.
ab_table <- function(duration_mu = 60, n_draws = 10000,
                     alpha_1 = 2, alpha_2 = 2000, beta_1 = 2, beta_2 = 600) {
  a <- rbeta(n_draws, alpha_1, alpha_2)               # protocol distribution for a
  b <- rbeta(n_draws, beta_1, beta_2)                 # protocol distribution for b
  prev <- mapply(steady_prev, a, b, MoreArgs = list(duration_mu = duration_mu))
  data.frame(a = a, b = b, prev = prev)
}

## Pick one (a, b) pair whose sustained prevalence is within tol of target
pick_ab <- function(tab, target, tol = 0.01) {
  ok <- which(abs(tab$prev - target) <= tol)
  if (length(ok) == 0) stop("No (a, b) pair sustains prevalence near ", target, "; increase n_draws")
  tab[ok[sample.int(length(ok), 1)], ]
}

## -----------------------------------------------------------------------------
## Part 2. One simulation
## -----------------------------------------------------------------------------
amr_sim <- function(  # Parameters for simulation
  N_households = 100,                             # Number of households
  size_values  = 2:6,                             # Possible household sizes
  size_probs   = c(.214, .230, .262, .167, .127), # Share of households of each size
  prev_initial = 0.2,  # Prevalence at baseline
  rho          = 0.2,  # How alike people in the same household are (0 = independent)
  a            = 0.0015, # Community rate (one value per simulation; from pick_ab())
  b            = 0.005,  # Household rate per colonised member (from pick_ab())
  sigma_a_hh   = 0.5,  # Household SD of the community rate (log scale)
  days_study   = 350,  # Days of simulation
  duration_mu  = 60,   # Mean duration of colonisation (days)
  duration_k   = 10    # Neg binom k param for duration
){

  ## Draw sampling distributions
  duration <- rnbinom(n = 1000, mu = duration_mu, size = duration_k)  # Duration of carriage
  individuals_per_household <- sample(size_values, N_households,
                                      replace = TRUE, prob = size_probs)  # Household sizes

  ######################
  ## Begin Simulation
  ######################

  ## Create households
  households <- vector("list", N_households)
  for (h in 1:N_households) {
    n <- individuals_per_household[h]

    ## Household's chance per person: drawn from a Beta distribution with
    ## mean prev_initial. rho controls how much households differ.
    if (rho > 0) {
      s   <- 1 / rho - 1
      p_h <- rbeta(1, prev_initial * s, (1 - prev_initial) * s)
    } else {
      p_h <- prev_initial
    }
    status <- rbinom(n = n, size = 1, prob = p_h)   # who is colonised on day 1

    households[[h]] <- data.frame(
      individual_id = paste0("H", h, "_I", 1:n),
      household_id  = h,
      colonised     = status
    )
  }
  population <- do.call(rbind, households)

  ## Carriers on day 1 are part-way through their carriage:
  ## days left = a random fraction of a full duration (at least 1 day)
  colon_idx <- which(population$colonised == 1)
  dur <- rep(0, nrow(population))
  dur_init <- pmax(1, rnbinom(n = length(colon_idx), mu = duration_mu, size = duration_k))
  dur[colon_idx] <- sapply(dur_init, function(x) sample(1:x, 1))

  ## Colonisation matrix (people x days) and daily probability matrix
  tm <- lambda <- matrix(nrow = nrow(population), ncol = days_study, data = 0)
  new_events <- c()

  ## Mark day-1 carriers as colonised for their remaining days
  for (i in colon_idx) {
    tm[i, 1:min(dur[i], days_study)] <- 1
  }

  ## Community rate for each person: a, times their household's effect (mean 1)
  u_a_hh <- rnorm(N_households, mean = -sigma_a_hh^2 / 2, sd = sigma_a_hh)  # one effect per household
  a_hh   <- a * exp(u_a_hh[population$household_id])                      # one value per person

  ## New transmission events, day by day
  for (d in 1:days_study) {
    uncolon_idx <- which(tm[, d] == 0)
    ## number colonised in each household today
    col_hh <- tapply(tm[, d], population$household_id, sum)
    col_x  <- col_hh[population$household_id[uncolon_idx]]
    ## force of infection: community part + household part
    foi <- a_hh[uncolon_idx] + b * col_x
    prob_infect <- 1 - exp(-foi)
    ## who gets colonised today
    events <- rbinom(n = length(uncolon_idx), size = 1, prob = prob_infect)
    new_events[d] <- sum(events)
    lambda[uncolon_idx, d] <- prob_infect
    ## colonised from tomorrow for their sampled duration
    if (sum(events) > 0) {
      new_colon_idx <- uncolon_idx[events == 1]
      dur_sample <- pmax(1, sample(duration, size = sum(events), replace = TRUE))
      for (j in seq_along(dur_sample)) {
        start_day <- d + 1
        if (start_day <= days_study) {
          end_day <- min(d + dur_sample[j], days_study)
          tm[new_colon_idx[j], start_day:end_day] <- 1
        }
      }
    }
  }

  ## Output
  out <- list()
  out[["tm"]]         <- tm          # people x days: 1 = colonised
  out[["foi"]]        <- lambda      # people x days: daily probability of being colonised (0 if already colonised)
  out[["events"]]     <- new_events  # new colonisations per day
  out[["population"]] <- population  # who lives in which household
  out[["params"]]     <- c(a = a, b = b)  # values used in this simulation
  return(out)
}

