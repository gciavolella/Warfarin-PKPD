########################################
# Helper functions used by scripts 02 and 03
########################################

# Save criteria, parameters and diagnostic plots of a fit.
# params = names of the individual parameters to write out,
# they are not the same in the PK and the PD model.
save_fit <- function(fit, name, params, folder) {
  dir.create(folder, showWarnings = FALSE)
  crit <- data.frame(model = name, AIC = AIC(fit), BIC = BIC(fit), OFV = fit$objf)
  ind  <- unique(as.data.frame(fit)[, c("ID", params)])
  write.table(crit, file.path(folder, paste0(name, "_criteria.txt")), row.names = FALSE)
  write.table(fit$parFixedDf, file.path(folder, paste0(name, "_pop_param.txt")))
  write.table(fit$omega, file.path(folder, paste0(name, "_omega.txt")))
  write.table(ind, file.path(folder, paste0(name, "_ind_param.txt")), row.names = FALSE)

  pdf(file.path(folder, paste0(name, "_plots.pdf")), width = 8, height = 6)
  print(plot(fit))
  dev.off()
}

# Plot the random effects against the covariates.
# Run it on the base model to decide which covariate to add,
# and on the final model to check no trend is left.
check_cov <- function(fit, data, etas) {
  cov <- unique(data[, c("id", "wt", "age", "sex")])
  m <- merge(fit$eta, cov, by.x = "ID", by.y = "id")
  for (eta in etas) {
    print(ggplot(m, aes(x = wt, y = .data[[eta]])) + geom_point() +
            geom_smooth(method = "lm") + labs(x = "Weight (kg)", y = eta))
    print(ggplot(m, aes(x = age, y = .data[[eta]])) + geom_point() +
            geom_smooth(method = "lm") + labs(x = "Age (years)", y = eta))
    print(ggplot(m, aes(x = sex, y = .data[[eta]])) + geom_boxplot() +
            geom_point() + labs(x = "Sex", y = eta))
  }
}
