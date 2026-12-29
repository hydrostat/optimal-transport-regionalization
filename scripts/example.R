# Estimate dimensionless regional growth factors at an ungauged site.
# Run source("scripts/example.R") at the repository root with lmom installed.
# No data files are needed. The table is printed and no files are written.
local({
  source("R/estimators.R", local = TRUE)

  # Illustrative annual maxima (m^3/s). Include donors only, in weight order.
  donors <- list(
    A = c(82, 61, 95, 77, 112, 68, 87, 73, 140, 91, 103, 80),
    B = c(53, 70, 41, 66,  57, 88, 49, 76,  61, 55,  97, 64),
    C = c(95, 83, 79, 99, 121, 88, 73, 91, 112, 86, 134, 98)
  )
  weights <- c(A = 0.5, B = 0.3, C = 0.2)
  z <- otr_prepare(donors)
  u <- 1 - 1 / otr_T

  # The three primary methods are also included in the extended comparison.
  primary <- otr_estimate(z, weights, u)
  extended <- otr_mechanism(z, weights, u)
  fits <- c(primary, extended[c("OT-A", "OT-B")])

  # Use eligible estimates. A missing value signals an inadmissible estimate.
  # To obtain discharge, multiply by a separate estimate of the site's index flood.
  results <- do.call(rbind, lapply(names(fits), function(method) {
    fit <- fits[[method]]
    data.frame(method, years = otr_T, growth_factor = fit$estimate,
               pointwise = fit$pointwise, W2 = fit$W2, eligible = fit$eligible)
  }))
  print(results, row.names = FALSE)
  invisible(list(donors = donors, weights = weights, results = results))
})
