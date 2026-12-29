# Regional growth curves for annual maxima. Requires lmom.
# Prepare donor samples with otr_prepare(), then use otr_estimate() for
# HW, OT-S and OT-SR or otr_mechanism() to include OT-A and OT-B.
# u denotes non-exceedance probability. All growth factors are dimensionless.

otr_T <- c(10, 50, 100, 500, 1000)
otr_families <- c("GEV", "GNO", "PE3")
otr_xi_max <- 0.49
otr_shrinkage <- 0.75

# L-moments and distribution fitting -------------------------------------------

otr_prepare <- function(x) {
  # One vector per station. The caller must exclude the target from the fit.
  stopifnot(is.list(x), length(x) > 0, all(lengths(x) >= 4),
            all(vapply(x, function(a) all(is.finite(a)), logical(1))))
  m <- t(vapply(x, function(a) lmom::samlmu(a, nmom = 4, ratios = TRUE), numeric(4)))
  stopifnot(all(is.finite(m)), all(m[, 1] > 0), all(m[, 2] > 0))
  data.frame(
    cv = m[, 2] / m[, 1], t3 = m[, 3], t4 = m[, 4],
    xmin = vapply(seq_along(x), function(i) min(x[[i]]) / m[i, 1], numeric(1)),
    xmax = vapply(seq_along(x), function(i) max(x[[i]]) / m[i, 1], numeric(1))
  )
}

otr_fun <- function(prefix, f) {
  getExportedValue("lmom", paste0(prefix, tolower(f)))
}

# An undefined fit or quantile is retained as missing throughout the comparison.
otr_safe <- function(expr, n) {
  tryCatch({
    value <- suppressWarnings(expr)
    if (length(value) != n || any(!is.finite(value))) return(rep(NA_real_, n))
    unname(value)
  }, error = function(e) rep(NA_real_, n))
}

otr_fit <- function(f, cv, t3) {
  # With unit mean, L-scale equals L-CV.
  p <- otr_safe(otr_fun("pel", f)(c(1, cv, t3)), 3)
  if (anyNA(p) || p[2] <= 0) return(rep(NA_real_, 3))
  p
}

otr_select <- function(cv, t3, t4) {
  # Minimize absolute L-kurtosis discrepancy. Family order breaks exact ties.
  fits <- lapply(otr_families, function(f) otr_fit(f, cv, t3))
  distance <- vapply(seq_along(fits), function(i) {
    moments <- otr_safe(otr_fun("lmr", otr_families[i])(fits[[i]], nmom = 4), 4)
    abs(moments[4] - t4)
  }, numeric(1))
  if (!any(is.finite(distance))) {
    return(list(family = NA_character_, par = rep(NA_real_, 3)))
  }
  i <- which.min(replace(distance, !is.finite(distance), Inf))
  list(family = otr_families[i], par = fits[[i]])
}

otr_local <- function(z) {
  lapply(seq_len(nrow(z)), function(i) otr_select(z$cv[i], z$t3[i], z$t4[i]))
}

# GEV L-skewness with heavy-tail shape xi. The lmom shape is k = -xi.
otr_g <- function(xi) {
  if (xi == 0) return(2 * log(3) / log(2) - 3)
  2 * expm1(xi * log(3)) / expm1(xi * log(2)) - 3
}

otr_regular <- function(f, cv, t3) {
  if (is.na(f)) return(rep(NA_real_, 3))
  xi <- otr_xi_max
  requested <- if (f == "GEV") min(t3, otr_g(xi)) else t3
  p <- otr_fit(f, cv, requested)

  # Inversion in lmom is approximate. Enforce the ceiling while preserving
  # unit mean and the requested L-CV if the fitted shape crosses the limit.
  if (f == "GEV" && !anyNA(p) && p[3] < -xi) {
    scale <- cv * xi / (gamma(1 - xi) * expm1(xi * log(2)))
    p <- c(1 - scale * expm1(lgamma(1 - xi)) / xi, scale, -xi)
  }
  p
}

# Regional quantiles and diagnostics ------------------------------------------

otr_quant <- function(fits, w, u) {
  q <- vapply(fits, function(a) {
    if (is.na(a$family) || anyNA(a$par)) return(rep(NA_real_, length(u)))
    otr_safe(otr_fun("qua", a$family)(u, a$par), length(u))
  }, numeric(length(u)))
  as.vector(matrix(q, nrow = length(u)) %*% w)
}

otr_support <- function(f, p) {
  if (is.na(f) || anyNA(p)) return(c(lower = NA_real_, upper = NA_real_))
  k <- p[3]
  if (k == 0) return(c(lower = -Inf, upper = Inf))
  endpoint <- if (f == "PE3") p[1] - 2 * p[2] / k else p[1] + p[2] / k
  lower <- if (f == "PE3") k > 0 else k < 0
  if (lower) c(lower = endpoint, upper = Inf) else c(lower = -Inf, upper = endpoint)
}

# Historical P(X <= 0) diagnostic. An unresolved tail inversion remains NA.
# Its status does not determine design quantiles or second-moment eligibility.
otr_pzero <- function(fits, w, bounds) {
  if (anyNA(bounds)) return(list(p = NA_real_, status = "fit_failed"))
  if (bounds[1] >= 0) return(list(p = 0, status = "support"))
  if (bounds[2] <= 0) return(list(p = 1, status = "support"))
  if (length(fits) == 1L) {
    fit <- fits[[1]]
    return(list(p = otr_safe(otr_fun("cdf", fit$family)(0, fit$par), 1), status = "cdf"))
  }

  # Search on the logit scale and distinguish bounds from a resolved root.
  lo <- -700
  hi <- stats::qlogis(1 - .Machine$double.eps)
  fn <- function(v) otr_quant(fits, w, stats::plogis(v))
  a <- fn(lo)
  b <- fn(hi)
  failure <- list(p = NA_real_, status = "numerical_failure")
  if (!is.finite(a) || !is.finite(b)) return(failure)
  if (a >= 0) return(list(p = stats::plogis(lo), status = "upper_bound"))
  if (b <= 0) return(list(p = stats::plogis(hi), status = "lower_bound"))
  tryCatch({
    root <- stats::uniroot(fn, c(lo, hi), tol = 1e-9)$root
    list(p = stats::plogis(root), status = "root")
  }, error = function(e) failure)
}

otr_diagnose <- function(fits, w, z, u, hw = FALSE, diagnostics = TRUE) {
  q <- otr_quant(fits, w, u)
  valid <- vapply(fits, function(a) !is.na(a$family) && all(is.finite(a$par)), logical(1))
  w2 <- all(valid) && all(vapply(fits, function(a) {
    a$family != "GEV" || a$par[3] > -0.5
  }, logical(1)))
  point <- all(is.finite(q) & q > 0)
  eligible <- point && (hw || w2)
  # q retains pointwise values, including those excluded by the W2 criterion.
  ans <- list(q = q, estimate = if (eligible) q else rep(NA_real_, length(u)),
              eligible = eligible, W2 = w2, pointwise = point, fits = fits, weights = w)
  if (!diagnostics) return(ans)

  limits <- t(vapply(fits, function(a) otr_support(a$family, a$par), numeric(2)))
  bounds <- c(lower = sum(w * limits[, 1]), upper = sum(w * limits[, 2]))
  pn <- otr_pzero(fits, w, bounds)
  c(ans, list(
    bounds = bounds,
    regional_min_ok = if (anyNA(bounds) || anyNA(z$xmin)) NA else min(z$xmin) > bounds[1],
    regional_max_ok = if (anyNA(bounds) || anyNA(z$xmax)) NA else max(z$xmax) < bounds[2],
    local_min_fraction = if (hw) NA_real_ else mean(z$xmin > limits[, 1]),
    local_max_fraction = if (hw) NA_real_ else mean(z$xmax < limits[, 2]),
    pzero = pn$p, pzero_status = pn$status
  ))
}

# Estimators ------------------------------------------------------------------

# Keep each donor's selected family fixed when replacing L-moment ratios.
otr_refit <- function(local, cv, t3, cap = TRUE) {
  lapply(seq_along(local), function(i) {
    f <- local[[i]]$family
    par <- if (is.na(f)) rep(NA_real_, 3) else if (cap) {
      otr_regular(f, cv[i], t3[i])
    } else {
      otr_fit(f, cv[i], t3[i])
    }
    list(family = f, par = par)
  })
}

# z must contain donors only. A cached list from otr_local must use the same
# row order as z and weights, including rows with zero weight.
otr_estimate <- function(z, weights = rep(1, nrow(z)), u = 1 - 1 / otr_T,
                         local = NULL, diagnostics = TRUE) {
  stopifnot(nrow(z) > 0, all(c("cv", "t3", "t4", "xmin", "xmax") %in% names(z)),
            length(weights) == nrow(z), all(is.finite(weights) & weights >= 0),
            sum(weights) > 0, length(u) > 0, all(is.finite(u) & u > 0 & u < 1))
  if (!is.null(local)) stopifnot(length(local) == nrow(z))
  active <- weights > 0
  z <- z[active, , drop = FALSE]
  w <- weights[active] / sum(weights[active])
  stopifnot(all(is.finite(z$cv) & z$cv > 0), all(is.finite(z$t3)), all(is.finite(z$t4)))
  local <- if (is.null(local)) otr_local(z) else local[active]

  tbar <- sum(w * z$t3)
  regional <- otr_select(sum(w * z$cv), tbar, sum(w * z$t4))
  shrunk <- (1 - otr_shrinkage) * z$t3 + otr_shrinkage * tbar
  regular <- otr_refit(local, z$cv, shrunk)
  list(
    HW = otr_diagnose(list(regional), 1, z, u, TRUE, diagnostics),
    "OT-S" = otr_diagnose(local, w, z, u, FALSE, diagnostics),
    "OT-SR" = otr_diagnose(regular, w, z, u, FALSE, diagnostics)
  )
}

# OT-A shares regional L-CV and L-skewness. OT-B keeps local L-CV.
# SR-uncapped is a pointwise diagnostic only.
otr_mechanism <- function(z, weights = rep(1, nrow(z)), u = 1 - 1 / otr_T,
                          local = NULL, diagnostics = TRUE) {
  stopifnot(length(weights) == nrow(z), all(is.finite(weights) & weights >= 0),
            sum(weights) > 0)
  if (!is.null(local)) stopifnot(length(local) == nrow(z))
  active <- weights > 0
  z <- z[active, , drop = FALSE]
  w <- weights[active] / sum(weights[active])
  local <- if (is.null(local)) otr_local(z) else local[active]
  original <- otr_estimate(z, w, u, local, diagnostics)

  cv <- sum(w * z$cv)
  t3 <- sum(w * z$t3)
  regional_skew <- rep(t3, nrow(z))
  shrunk <- (1 - otr_shrinkage) * z$t3 + otr_shrinkage * t3
  a <- otr_refit(local, rep(cv, nrow(z)), regional_skew)
  b <- otr_refit(local, z$cv, regional_skew)
  uncapped <- otr_refit(local, z$cv, shrunk, cap = FALSE)
  c(original, list(
    "OT-A" = otr_diagnose(a, w, z, u, FALSE, diagnostics),
    "OT-B" = otr_diagnose(b, w, z, u, FALSE, diagnostics),
    "SR-uncapped" = otr_diagnose(uncapped, w, z, u, FALSE, diagnostics)
  ))
}

# L-moments of the pooled quantile curve. Pool L3 and L4 before forming ratios.
otr_aggregate_moments <- function(fit) {
  moments <- t(vapply(fit$fits, function(a) {
    if (is.na(a$family) || anyNA(a$par)) return(rep(NA_real_, 4))
    otr_safe(otr_fun("lmr", a$family)(a$par, nmom = 4), 4)
  }, numeric(4)))
  moments[, 3:4] <- moments[, 3:4] * moments[, 2]
  pooled <- colSums(moments * fit$weights)
  c(mean = pooled[1], cv = pooled[2] / pooled[1],
    t3 = pooled[3] / pooled[2], t4 = pooled[4] / pooled[2])
}
