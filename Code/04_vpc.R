#################################################
# 04 - Visual predictive check of the final models
#################################################
library(nlmixr2)
library(ggplot2)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
dir.create("figures", showWarnings = FALSE)

fit_pk_final <- readRDS("results_pk/fit_pk_final.rds")
fit_pd_final <- readRDS("results_pd/fit_pd_final.rds")

# The study is simulated 500 times with the estimated parameters.
# The bands are the confidence intervals of the simulated percentiles,
# the lines are the percentiles of the observed data.
vpc_pk <- vpcPlot(fit_pk_final, n = 500, show = list(obs_dv = TRUE)) +
  labs(x = "Time (h)", y = "Warfarin concentration (mg/L)")
print(vpc_pk)
ggsave("figures/vpc_pk.png", vpc_pk, width = 7, height = 5)

vpc_pd <- vpcPlot(fit_pd_final, n = 500, show = list(obs_dv = TRUE)) +
  labs(x = "Time (h)", y = "PCA (% of normal)")
print(vpc_pd)
ggsave("figures/vpc_pca.png", vpc_pd, width = 7, height = 5)

# Individual fits in the concentration/effect plane, to see whether
# the model reproduces the hysteresis loop of script 01.
# This is not a VPC, there is no simulation here: IPRED is the
# individual prediction of the final model.
fd <- as.data.frame(fit_pd_final)
ids <- head(unique(as.character(fd$ID)), 12)
p <- ggplot(subset(fd, as.character(ID) %in% ids), aes(C)) +
    geom_point(aes(y = 100 - DV), size = 1) +
    geom_path(aes(y = 100 - IPRED), colour = "red") +
    facet_wrap(~ ID) +
    labs(x = "Warfarin concentration (mg/L)", y = "Inhibition of PCA (100 - PCA, %)")
print(p)
ggsave("figures/fit_cp_vs_pca_i.png", p, width = 8, height = 6)
