## Household AMR survey simulation
## Run function
## Based on run-amr-func.R by Thomas Crellen (November 2026)

source("amr-function-simple (3).R")
set.seed(1234)

## Settings
N_sim        <- 100
N_households <- 100
N_days       <- 350
prev_range   <- c(0.10, 0.30)   # baseline prevalence, drawn uniformly per simulation
rho_range    <- c(0.10, 0.30)   # within-household correlation, drawn uniformly per simulation

## Prevalence sustained by each (a, b) draw (about 20 seconds)
ab <- ab_table(duration_mu = 60, n_draws = 10000)

## Simulations
lsim <- list()
prev_target <- rho_drawn <- c()
for (i in 1:N_sim) {
  prev_target[i] <- runif(1, prev_range[1], prev_range[2])
  rho_drawn[i]   <- runif(1, rho_range[1], rho_range[2])
  pair <- pick_ab(ab, prev_target[i], tol = 0.01)
  lsim[[i]] <- amr_sim(N_households = N_households,
                       days_study   = N_days,
                       prev_initial = prev_target[i],
                       rho          = rho_drawn[i],
                       a            = pair$a,
                       b            = pair$b,
                       duration_mu  = 60,
                       duration_k   = 10)
}

## Collect outputs
cases <- prev <- events <- matrix(nrow = N_sim, ncol = N_days, data = 0)
foi <- pop <- list()
N_pop <- c()
for (i in 1:N_sim) {
  cases[i, ]  <- colSums(lsim[[i]]$tm)
  N_pop[i]    <- nrow(lsim[[i]]$tm)
  prev[i, ]   <- cases[i, ] / N_pop[i]
  foi[[i]]    <- lsim[[i]]$foi
  events[i, ] <- lsim[[i]]$events
  pop[[i]]    <- lsim[[i]]$population
}

## Summary
q_high <- sapply(pop, function(p) mean(tapply(p$colonised, p$household_id, sum) >= 2))
tot <- rowSums(events)
per_hh_week <- tot / (N_households * N_days / 7)
cat("Households with 2+ colonised on day 1: median", round(median(q_high), 3),
    "[IQR", round(quantile(q_high, .25), 3), ",", round(quantile(q_high, .75), 3), "]\n")
cat("Mean prevalence over the study, range across simulations:",
    round(min(rowMeans(prev)), 3), "to", round(max(rowMeans(prev)), 3), "\n")
cat("New colonisations per", N_households, "households over", N_days, "days: median",
    median(tot), "[IQR", quantile(tot, .25), ",", quantile(tot, .75), "]\n")
cat("Per household per week: median", round(median(per_hh_week), 4),
    "[IQR", round(quantile(per_hh_week, .25), 4), ",", round(quantile(per_hh_week, .75), 4), "]\n")

## By baseline prevalence
band <- cut(prev_target, c(0.10, 0.15, 0.20, 0.25, 0.30), include.lowest = TRUE,
            labels = c("10-15%", "15-20%", "20-25%", "25-30%"))
print(aggregate(cbind(events = tot, per_hh_week = round(per_hh_week, 4)) ~ band, FUN = median))

## Weekly events
week_vec <- ceiling(1:N_days / 7)
weekly_df <- do.call(rbind, lapply(1:N_sim, function(i)
  data.frame(week = 1:max(week_vec), events = as.vector(tapply(events[i, ], week_vec, sum)),
             simulation = i, prev_baseline = prev_target[i], rho = rho_drawn[i])))

## Plots
prev_mean  <- colMeans(prev)
event_mean <- colMeans(events)
grey_line  <- adjustcolor("grey60", alpha.f = 0.7)
par(mar = c(4.8, 4.8, 2.2, 1.0), mfrow = c(2, 1))

plot(NA, xlim = c(1, N_days), ylim = c(0, max(prev) + 0.01), axes = FALSE,
     xaxs = "i", yaxs = "i", xlab = "", ylab = "")
for (j in 1:N_sim) lines(1:N_days, prev[j, ], lwd = 1.1, col = grey_line)
lines(1:N_days, prev_mean, lwd = 3.5)
abline(h = prev_range, lty = 2)
axis(1, lwd = 2, cex.axis = 1.25, at = c(1, seq(50, N_days, 50)))
axis(2, lwd = 2, cex.axis = 1.25, las = 2, at = seq(0, 0.5, 0.05), labels = seq(0, 50, 5))
title(xlab = "Time (days)", cex.lab = 1.45)
title(ylab = "Prevalence (%)", cex.lab = 1.45, line = 3.3)
title(main = "ESBL organism", cex.main = 1.4, line = 0.9)

cum_events <- t(apply(events, 1, cumsum))
plot(NA, xlim = c(1, N_days), ylim = c(0, max(cum_events) + 5), axes = FALSE,
     xaxs = "i", yaxs = "i", xlab = "", ylab = "")
for (j in 1:N_sim) lines(1:N_days, cum_events[j, ], lwd = 1.1, col = grey_line)
lines(1:N_days, cumsum(event_mean), lwd = 3.5)
axis(1, lwd = 2, cex.axis = 1.25, at = c(1, seq(50, N_days, 50)))
axis(2, lwd = 2, cex.axis = 1.25, las = 2)
title(xlab = "Time (days)", cex.lab = 1.45)
title(ylab = "Cumulative incidence", cex.lab = 1.45, line = 3.3)


## HCUs needed for ~1,000 new colonisation events
ev_per_hh <- rowSums(events) / N_households                    # per simulation
cat("Events per household:", round(median(ev_per_hh), 2), "[IQR",
    round(quantile(ev_per_hh, .25), 2), ",", round(quantile(ev_per_hh, .75), 2), "]\n")
cat("HCUs for a median of 1,000:", ceiling(1000 / median(ev_per_hh)), "\n")

## events per household within each simulation
hh_events <- lapply(lsim, function(s) {
  tm <- s$tm
  new <- tm[, -1] == 1 & tm[, -ncol(tm)] == 0                  # 0 -> 1 changes = new colonisations
  as.vector(tapply(rowSums(new), s$population$household_id, sum))
})
set.seed(1)
for (N in c(260, 300, 340, 350, 380)) {
  p <- mean(sapply(hh_events, function(x) sum(sample(x, N, replace = TRUE)) >= 1000))
  cat("N =", N, "HCUs: P(at least 1,000 events) =", round(p, 2), "\n")
}

## by baseline prevalence
print(round(1000 / tapply(ev_per_hh, band, median)))
