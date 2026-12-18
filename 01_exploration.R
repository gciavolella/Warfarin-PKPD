######################
# 01 - Data exploration (warfarin)
######################
# id: subject | time: time after dose (h) | amt: dose (mg) |
# dv: warfarin concentration (mg/L) or PCA (%), depending on dvid |
# dvid: "cp" = concentration (dose records are labelled "cp" too),
#       "pca" = prothrombin complex activity |
# evid: 1 = dose, 0 = observation | wt: body weight (kg) |
# age: age (years) | sex: sex

library(nlmixr2)
library(ggplot2)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
dir.create("figures", showWarnings = FALSE)

d <- nlmixr2data::warfarin

length(unique(d$id))          # 32 subjects
summary(unique(d[, c("id", "wt", "age", "sex")]))

obs <- subset(d, evid == 0)   # observations only, no dose records

# concentration over time
p <- ggplot(subset(obs, dvid == "cp"), aes(time, dv, group = id)) +
    geom_line() + geom_point() +
    scale_y_log10() +
    labs(x = "Time (h)", y = "Warfarin concentration (mg/L)")
print(p)
ggsave("figures/data_cp.png", p, width = 7, height = 5)

# effect over time
p <- ggplot(subset(obs, dvid == "pca"), aes(time, dv, group = id)) +
    geom_line() + geom_point() +
    labs(x = "Time (h)", y = "PCA (% of normal)")
print(p)
ggsave("figures/data_pca.png", p, width = 7, height = 5)

#### concentration vs effect
# the two are measured at the same times, so I can put them side by side
cp  <- subset(obs, dvid == "cp")[, c("id", "time", "dv")]
pca <- subset(obs, dvid == "pca")[, c("id", "time", "dv")]
pp  <- merge(cp, pca, by = c("id", "time"), suffixes = c("_cp", "_pca"))
pp  <- pp[order(pp$id, pp$time), ]

# arrows follow time: if the curve does not retrace itself, the effect
# is not instantaneous (hysteresis)
p <- ggplot(pp, aes(dv_cp, 100 - dv_pca, group = id)) +
    geom_path(arrow = arrow(length = unit(0.15, "cm")), alpha = 0.6) +
    geom_point(size = 1) +
    labs(x = "Warfarin concentration (mg/L)", y = "Inhibition of PCA (100 - PCA, %)")
print(p)
ggsave("figures/data_cp_vs_pca_all.png", p, width = 7, height = 5)

# same thing per subject, easier to read
p <- ggplot(subset(pp, id <= 12), aes(dv_cp, 100 - dv_pca)) +
    geom_path(arrow = arrow(length = unit(0.15, "cm"))) +
    geom_point(size = 1) +
    facet_wrap(~ id) +
    labs(x = "Warfarin concentration (mg/L)", y = "Inhibition of PCA (100 - PCA, %)")
print(p)
ggsave("figures/data_cp_vs_pca_i.png", p, width = 7, height = 5)
