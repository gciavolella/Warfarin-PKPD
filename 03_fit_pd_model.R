####################
# 03 - PD model estimation and comparison
####################
library(nlmixr2)
library(ggplot2)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
source("model_pd.R")
source("utils.R")

d <- nlmixr2data::warfarin
ctrl <- saemControl(print = 0)
fit_pk_final <- readRDS("results_pk/fit_pk_final.rds")

# Individual PK parameters, one row per subject.
# Renamed with _i so they do not clash with the parameter names
# used inside the PD model.
pk_ind <- unique(as.data.frame(fit_pk_final)[, c("ID", "ka", "CL", "V", "lag")])
names(pk_ind) <- c("id", "ka_i", "CL_i", "V_i", "lag_i")

# PD dataset: dose records (needed to drive the PK equations) and
# PCA observations. The concentrations are not needed here, the model
# recomputes them from the individual PK parameters.
d_pd <- subset(d, evid == 1 | dvid == "pca")
d_pd <- merge(d_pd, pk_ind, by = "id")
# sort by subject and time, and put the dose before the observation
# when they fall at the same time
d_pd <- d_pd[order(d_pd$id, d_pd$time, -d_pd$evid), ]

# Estimate the models with SAEM
fit_pd_direct <- nlmixr2(pd.direct, d_pd, est = "saem", control = ctrl)
print(fit_pd_direct)
fit_pd_indirect <- nlmixr2(pd.indirect, d_pd, est = "saem", control = ctrl)
print(fit_pd_indirect)
fit_pd_indirect_corr <- nlmixr2(pd.indirect.corr, d_pd, est = "saem", control = ctrl)
print(fit_pd_indirect_corr)

# Save results of each model
save_fit(fit_pd_direct, "pd_direct", c("E0", "IC50"), "results_pd")
save_fit(fit_pd_indirect, "pd_indirect", c("E0", "IC50", "kout"), "results_pd")
save_fit(fit_pd_indirect_corr, "pd_indirect_corr", c("E0", "IC50", "kout"), "results_pd")

# Comparison table
fits <- list(direct = fit_pd_direct, turnover = fit_pd_indirect,
             turnover_corr = fit_pd_indirect_corr)
comparison <- data.frame(model = names(fits),
                         AIC = sapply(fits, AIC),
                         OFV = sapply(fits, function(f) f$objf))
print(comparison, row.names = FALSE)
write.table(comparison, "results_pd/model_comparison.txt", row.names = FALSE)

# eta.IC50 and eta.kout looked correlated with each other on the plots
# of the turnover model. Before estimating that correlation I checked
# whether a covariate explains it: none of the three does, the
# confidence band always includes zero slope.
check_cov(fit_pd_indirect, d_pd, c("eta.IC50", "eta.kout"))

# Save the final model for the next scripts
saveRDS(fit_pd_indirect_corr, "results_pd/fit_pd_final.rds")
