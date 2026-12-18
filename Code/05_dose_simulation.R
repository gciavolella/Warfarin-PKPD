##############################################
# 05 - Simulation of maintenance dosing regimens
# Question: which daily dose keeps PCA within the
# target range 33-50% (INR 2-3) at steady state,
# and how long does it take to get there?
##############################################
library(nlmixr2)
library(rxode2)
library(ggplot2)
library(MASS)     

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
set.seed(123)      # same virtual patients at every run
dir.create("figures", showWarnings = FALSE)
dir.create("results_sim", showWarnings = FALSE)

fit_pk_final <- readRDS("results_pk/fit_pk_final.rds")
fit_pd_final <- readRDS("results_pd/fit_pd_final.rds")

##############################################
# 1. Population parameters (log scale) from the two fits
##############################################
pk <- fit_pk_final$parFixedDf
pd <- fit_pd_final$parFixedDf

tka   <- pk["tka",   "Estimate"]
tCL   <- pk["tCL",   "Estimate"]
tV    <- pk["tV",    "Estimate"]
tkout <- pd["tkout", "Estimate"]
tE0   <- pd["tE0",   "Estimate"]
tIC50 <- pd["tIC50", "Estimate"]

##############################################
# 2. Virtual population
##############################################
n_sub <- 1000
d <- nlmixr2data::warfarin
wt_obs <- unique(d[, c("id", "wt")])$wt   # the 32 observed weights

# Random effects drawn from the estimated variance matrices.
# PK and PD are drawn separately because the two models were fitted
# one after the other, so no correlation between them was estimated.
# The PD matrix contains the eta.IC50 / eta.kout correlation.
Om_pk <- fit_pk_final$omega
Om_pd <- fit_pd_final$omega
eta_pk <- mvrnorm(n_sub, mu = rep(0, ncol(Om_pk)), Sigma = Om_pk)
eta_pd <- mvrnorm(n_sub, mu = rep(0, ncol(Om_pd)), Sigma = Om_pd)

# Individual parameters, built with the same formulas as in the models.
# Weight is resampled from the observed ones so the virtual patients
# cover a realistic range. The exponents are the fixed betas of the PK model.
pop <- data.frame(id = 1:n_sub,
                  wt = sample(wt_obs, n_sub, replace = TRUE))
pop$ka   <- exp(tka   + eta_pk[, "eta.ka"])
pop$CL   <- exp(tCL   + eta_pk[, "eta.CL"] + 0.75 * log(pop$wt / 70))
pop$V    <- exp(tV    + eta_pk[, "eta.V"]  + 1.00 * log(pop$wt / 70))
pop$E0   <- exp(tE0   + eta_pd[, "eta.E0"])
pop$IC50 <- exp(tIC50 + eta_pd[, "eta.IC50"])
pop$kout <- exp(tkout + eta_pd[, "eta.kout"])

##############################################
# 3. Combined PK/PD model for simulation
# Same equations as the fitted models, written for rxode2 because
# here I simulate instead of estimating.
# The absorption lag time is left out: less than an hour, and it
# changes nothing over days of dosing.
##############################################
sim.model <- rxode2({
  C   <- dblood / V              # plasma concentration
  kin <- E0 * kout               # production of clotting factors
  PCA(0) <- E0
  d/dt(dgut)   <- -ka * dgut
  d/dt(dblood) <-  ka * dgut - CL * dblood / V
  d/dt(PCA)    <-  kin * (1 - C / (IC50 + C)) - kout * PCA   # Imax = 1
})

##############################################
# 4. Simulate each regimen
##############################################
doses <- c(3.5, 5, 7.5, 8.5)   # mg once daily
t_end <- 15 * 24               # 15 days (steady state after about a week)

simulate_dose <- function(dose) {
  # event table: one dose a day for every subject, plus the times
  # at which I want the solution
  ev <- et(amt = dose, ii = 24, until = t_end - 24, cmt = "dgut", id = 1:n_sub) |>
    et(seq(0, t_end, by = 1))
  ev <- merge(as.data.frame(ev), pop, by = "id")   # individual parameters
  ev <- ev[order(ev$id, ev$time, -ev$evid), ]      # dose before observation
  s <- as.data.frame(rxSolve(sim.model, ev))
  s$dose <- paste(dose, "mg daily")
  s
}
sims <- do.call(rbind, lapply(doses, simulate_dose))

##############################################
# 5. Steady state: last dosing interval
# In window if the whole interval stays between 33 and 50%.
# Below 33% = over-anticoagulated (bleeding risk)
# Above 50% = under-treated (thrombosis risk)
##############################################
ss <- do.call(rbind, lapply(unique(sims$dose), function(dd) {
  s <- sims[sims$dose == dd & sims$time >= t_end - 24, ]
  pca_min <- tapply(s$PCA, s$id, min)
  pca_max <- tapply(s$PCA, s$id, max)
  data.frame(
    regimen   = dd,
    in_window = round(100 * mean(pca_min >= 33 & pca_max <= 50), 1),
    below_33  = round(100 * mean(pca_min < 33), 1),
    above_50  = round(100 * mean(pca_max > 50), 1)
  )
}))
print(ss, row.names = FALSE)
write.table(ss, "results_sim/dosing_simulation.txt", row.names = FALSE)

##############################################
# 6. Time to reach the target (first time PCA drops to 50%)
##############################################
below <- subset(sims, PCA <= 50)
t_first <- aggregate(time ~ id + dose, data = below, FUN = min)
tt <- aggregate(time ~ dose, data = t_first,
                FUN = function(x) round(median(x) / 24, 1))
names(tt)[2] <- "median_days_to_target"
print(tt, row.names = FALSE)

# number of subjects included in the median above: those who never
# reach 50% are dropped by aggregate(), so the median is computed
# on a subset when the dose is low
n_reached <- aggregate(id ~ dose, data = t_first, FUN = length)
names(n_reached)[2] <- "n_reached"
print(n_reached, row.names = FALSE)

##############################################
# 7. Plot
##############################################
q <- aggregate(PCA ~ time + dose, data = sims,
               FUN = function(x) quantile(x, c(0.05, 0.5, 0.95)))
q <- data.frame(time = q$time, dose = q$dose,
                p05 = q$PCA[, 1], p50 = q$PCA[, 2], p95 = q$PCA[, 3])

p <- ggplot(q, aes(time / 24, p50)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 33, ymax = 50,
           alpha = 0.15, fill = "darkgreen") +
  geom_ribbon(aes(ymin = p05, ymax = p95), alpha = 0.3, fill = "steelblue") +
  geom_line(colour = "steelblue4") +
  facet_wrap(~ dose, ncol = 1) +
  labs(x = "Time (days)", y = "PCA (% of normal)",
       caption = "Line: median; band: 5th-95th percentile; green: target PCA 33-50% (INR 2-3)")
print(p)
ggsave("figures/dosing_simulation.png", p, width = 7, height = 8)
