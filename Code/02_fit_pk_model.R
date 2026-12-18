#########################################
# 02 - PK model estimation and comparison
#########################################
library(nlmixr2)
library(ggplot2)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
source("model_pk.R")
source("utils.R")

d <- nlmixr2data::warfarin
d_pk <- subset(d, dvid == "cp")   # concentrations and dose records
ctrl <- saemControl(print = 0)

# Estimate the models with SAEM
fit_pk <- nlmixr2(one.compartment, d_pk, est = "saem", control = ctrl)
print(fit_pk)
fit_pk_wtVCL <- nlmixr2(one.compartment.wtVCL, d_pk, est = "saem", control = ctrl)
print(fit_pk_wtVCL)

# Save results of each model
pk_params <- c("ka", "CL", "V", "lag")
save_fit(fit_pk, "pk", pk_params, "results_pk")
save_fit(fit_pk_wtVCL, "pk_wtVCL", pk_params, "results_pk")

# Comparison table
fits <- list(base = fit_pk, weight_V_CL = fit_pk_wtVCL)
comparison <- data.frame(model = names(fits),
                         AIC = sapply(fits, AIC),
                         OFV = sapply(fits, function(f) f$objf))
print(comparison, row.names = FALSE)
write.table(comparison, "results_pk/model_comparison.txt", row.names = FALSE)

# Random effects against the covariates.
# On the base model this is what showed the trend with weight,
# on the final model it checks nothing is left.
check_cov(fit_pk, d_pk, c("eta.CL", "eta.V"))
check_cov(fit_pk_wtVCL, d_pk, c("eta.CL", "eta.V"))

# Save the final model for the next scripts
saveRDS(fit_pk_wtVCL, "results_pk/fit_pk_final.rds")
