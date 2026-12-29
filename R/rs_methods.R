# Rio Grande do Sul: regional scale, donor weights and predictive scores.
# Use with estimators.R. Only the distance calculation requires sf with s2.
# The station table must include n_ams and index_flood computed by station_id
# from the annual maxima. Areas are in km^2 and discharges are in m^3/s.

# Regional index floods -------------------------------------------------------

rs_fit_scale <- function(train) {
  stopifnot(all(train$in_rs65), all(is.finite(train$area_km2) & train$area_km2 > 0),
            all(is.finite(train$index_flood) & train$index_flood > 0))
  stats::lm(log(index_flood) ~ log(area_km2), data = train)
}

rs_predict_scale <- function(model, target) {
  # Direct back-transformation, without a bias adjustment.
  as.numeric(exp(stats::predict(model, newdata = target)))
}

rs_scale_metrics <- function(z, label) {
  error <- z$mu_loo - z$index_flood
  data.frame(
    region = label, n = nrow(z), RMSE = sqrt(mean(error^2)),
    MAE = mean(abs(error)), bias = mean(error),
    mean_relative_bias_pct = 100 * mean(error / z$index_flood),
    mean_absolute_relative_error_pct = 100 * mean(abs(error) / z$index_flood),
    RMSE_log = sqrt(mean((log(z$mu_loo) - log(z$index_flood))^2))
  )
}

rs_index_flood <- function(stations) {
  required <- c("station_id", "in_rs65", "historical_curve", "spatial_region",
                "analysis_region", "regional_eligible", "area_km2", "n_ams", "index_flood")
  stopifnot(all(required %in% names(stations)))
  regions <- paste0("R", 1:4)
  ids <- stations$station_id
  stopifnot(is.character(ids), !anyNA(ids), !anyDuplicated(ids),
            is.logical(stations$in_rs65), !anyNA(stations$in_rs65))
  region <- ifelse(stations$in_rs65, stations$historical_curve, stations$spatial_region)
  eligible <- region %in% regions
  stopifnot(identical(region, stations$analysis_region),
            identical(eligible, stations$regional_eligible),
            all(eligible[stations$in_rs65]),
            all(is.finite(stations$area_km2[eligible]) & stations$area_km2[eligible] > 0))

  train <- stations[stations$in_rs65, , drop = FALSE]
  train$mu_fitted <- train$mu_loo <- NA_real_
  full <- stats::setNames(vector("list", length(regions)), regions)
  loo <- stats::setNames(vector("list", nrow(train)), train$station_id)
  coefficients <- list()
  performance <- list()

  for (r in regions) {
    idx <- which(train$analysis_region == r)
    stopifnot(length(idx) >= 3L)
    z <- train[idx, , drop = FALSE]
    model <- rs_fit_scale(z)
    full[[r]] <- model
    fit <- summary(model)
    coefficients[[r]] <- data.frame(
      region = r, n = nrow(z), n_ams = sum(z$n_ams),
      a = exp(unname(stats::coef(model)[1])), b = unname(stats::coef(model)[2]),
      r2_log = fit$r.squared, r2_adj_log = fit$adj.r.squared,
      area_min = min(z$area_km2), area_max = max(z$area_km2)
    )
    train$mu_fitted[idx] <- rs_predict_scale(model, z)
    for (i in idx) {
      held_out <- rs_fit_scale(train[setdiff(idx, i), , drop = FALSE])
      loo[[train$station_id[i]]] <- held_out
      train$mu_loo[i] <- rs_predict_scale(held_out, train[i, , drop = FALSE])
    }
    performance[[r]] <- rs_scale_metrics(train[idx, ], r)
  }
  stopifnot(all(is.finite(train$mu_loo) & train$mu_loo > 0),
            all(is.finite(train$mu_fitted) & train$mu_fitted > 0))
  performance[["RS65"]] <- rs_scale_metrics(train, "RS65")

  # External targets use a full historical fit in both scenarios. A historical
  # target receives only its held-out prediction. Outside targets stay missing.
  predictions <- data.frame(station_id = ids, mu_scenario_I = NA_real_,
                            mu_scenario_II = NA_real_, area_extrapolation = NA)
  for (i in which(eligible)) {
    target <- stations[i, , drop = FALSE]
    donors <- train[train$analysis_region == region[i] & train$station_id != ids[i], ]
    if (stations$in_rs65[i]) {
      model <- loo[[ids[i]]]
    } else {
      model <- full[[region[i]]]
      predictions$mu_scenario_I[i] <- rs_predict_scale(model, target)
    }
    predictions$mu_scenario_II[i] <- rs_predict_scale(model, target)
    predictions$area_extrapolation[i] <- target$area_km2 < min(donors$area_km2) ||
                                        target$area_km2 > max(donors$area_km2)
  }
  stopifnot(all(is.finite(predictions$mu_scenario_II) == eligible),
            all(predictions$mu_scenario_II[eligible] > 0))
  list(coefficients = do.call(rbind, unname(coefficients)),
       performance = do.call(rbind, unname(performance)),
       training = train, predictions = predictions)
}

# Donor selection and weights -------------------------------------------------

rs_distance_km <- function(stations) {
  ids <- stations$station_id
  stopifnot(is.character(ids), !anyNA(ids), !anyDuplicated(ids),
            all(is.finite(stations$longitude_deg) & abs(stations$longitude_deg) <= 180),
            all(is.finite(stations$latitude_deg) & abs(stations$latitude_deg) <= 90))
  previous <- sf::sf_use_s2()
  if (!previous) {
    on.exit(sf::sf_use_s2(previous), add = TRUE)
    sf::sf_use_s2(TRUE)
  }
  points <- sf::st_as_sf(stations, coords = c("longitude_deg", "latitude_deg"), crs = 4326)
  distance <- matrix(as.numeric(sf::st_distance(points)) / 1000,
                     nrow = length(ids), dimnames = list(ids, ids))
  stopifnot(all(is.finite(distance)))
  distance
}

# pool_ids defines the scenario. Always remove the target before computing
# the median distance. Rule R restricts HW to the target's historical region.
rs_weights <- function(stations, target_id, pool_ids, rule, distance_km) {
  ids <- stations$station_id
  stopifnot(length(target_id) == 1L, target_id %in% ids, !anyDuplicated(ids),
            length(rule) == 1L, rule %in% c("R", "W0", "W1"),
            !anyDuplicated(pool_ids), all(pool_ids %in% ids),
            identical(rownames(distance_km), ids), identical(colnames(distance_km), ids),
            length(stations$n_ams) == length(ids))
  target <- match(target_id, ids)
  pool <- which(ids %in% pool_ids & ids != target_id)
  between <- distance_km[pool, pool, drop = FALSE]
  scale_km <- stats::median(between[upper.tri(between)])
  stopifnot(is.finite(scale_km), scale_km > 0)

  donors <- pool
  if (rule == "R") {
    stopifnot(isTRUE(stations$regional_eligible[target]))
    donors <- pool[which(stations$in_rs65[pool] &
                         stations$historical_curve[pool] == stations$analysis_region[target])]
  }
  stopifnot(length(donors) > 0, !(target %in% donors), all(stations$n_ams[donors] > 0))
  km <- unname(distance_km[donors, target])
  log_weight <- log(stations$n_ams[donors])
  if (rule == "W1") log_weight <- log_weight - 2 * km / scale_km
  w <- exp(log_weight - max(log_weight))
  w <- w / sum(w)
  stopifnot(all(w > 0), abs(sum(w) - 1) < 1e-12)
  data.frame(donor = ids[donors], w = unname(w), distance_km = km, geo_scale_km = scale_km)
}

# Use the already normalized regional weights, as in the historical HW-R fits.
rs_regional_hw <- function(z, w, u = 1 - 1 / otr_T) {
  stopifnot(nrow(z) == length(w), all(w > 0), abs(sum(w) - 1) < 1e-12)
  fit <- otr_select(sum(w * z$cv), sum(w * z$t3), sum(w * z$t4))
  otr_diagnose(list(fit), 1, z, u, hw = TRUE)
}

# Continuous ranked probability score ----------------------------------------

rs_grid <- function(m) {
  stopifnot(length(m) == 1L, is.finite(m), m > 0, m == as.integer(m))
  u <- (seq_len(m) - 0.5) / m
  list(p = sin(pi * u / 2)^2, dp = pi * sin(pi * u) / (2 * m))
}

rs_mean_crps <- function(q, grid, y) {
  if (length(q) != length(grid$p) || any(!is.finite(q)) || any(diff(q) < 0)) {
    return(NA_real_)
  }
  stopifnot(length(y) > 0L, all(is.finite(y)))
  y <- sort(y)
  k <- findInterval(q, y)
  prefix <- c(0, cumsum(y))
  below <- k * q - prefix[k + 1L]
  above <- prefix[length(y) + 1L] - prefix[k + 1L] - (length(y) - k) * q
  score <- 2 * sum(grid$dp * ((1 - grid$p) * below + grid$p * above) / length(y))
  if (is.finite(score) && score >= 0) score else NA_real_
}

rs_score <- function(qc, qf, y, coarse, fine) {
  a <- rs_mean_crps(qc, coarse, y)
  b <- rs_mean_crps(qf, fine, y)
  error <- abs(a - b)
  status <- if (!is.finite(error)) {
    "crps_numerical_failure"
  } else if (error > 1e-6 + 1e-4 * abs(b)) {
    "crps_not_converged"
  } else {
    "ok"
  }
  list(value = if (status == "ok") b else NA_real_,
       coarse = a, fine = b, error = error, status = status)
}

# Evaluate after fitting. The observed target mean is used for verification
# only. Check convergence before rescaling the dimensional score.
rs_evaluate <- function(fit, method, observations, scale_hat,
                        coarse = rs_grid(2048L), fine = rs_grid(8192L)) {
  stopifnot(length(method) == 1L, method %in% c("HW", "OT-S", "OT-SR", "OT-A", "OT-B"),
            length(observations) > 0L, all(is.finite(observations)),
            length(scale_hat) == 1L, is.na(scale_hat) || (is.finite(scale_hat) && scale_hat > 0))
  mu <- mean(observations)
  stopifnot(mu > 0)
  valid <- vapply(fit$fits, function(a) !is.na(a$family) && all(is.finite(a$par)), logical(1))
  status <- if (!all(valid)) {
    "fit_failed"
  } else if (method != "HW" && !fit$W2) {
    "W2_inadmissible"
  } else if (!fit$pointwise) {
    "invalid_return_quantiles"
  } else {
    "ok"
  }
  shape <- list(value = NA_real_, coarse = NA_real_, fine = NA_real_,
                error = NA_real_, status = status)
  scaled <- shape
  if (is.na(scale_hat)) scaled$status <- "no_index_flood"
  if (fit$eligible) {
    qc <- otr_quant(fit$fits, fit$weights, coarse$p)
    qf <- otr_quant(fit$fits, fit$weights, fine$p)
    shape <- rs_score(qc, qf, observations / mu, coarse, fine)
    if (is.finite(scale_hat)) {
      scaled <- rs_score(qc, qf, observations / scale_hat, coarse, fine)
    }
  }
  list(fit_status = status, shape = shape, scaled = scaled,
       crps_shape = shape$value, crps_dim = scaled$value * scale_hat,
       crps_dim_relative = scaled$value * scale_hat / mu)
}

# Callers choose the eligible set before averaging. Preserve missing scores.
rs_mean <- function(x) {
  if (length(x)) mean(x) else NA_real_
}

# Supply already aligned scores on the requested common or paired set.
rs_skill <- function(scores, reference) {
  stopifnot(length(scores) == length(reference))
  baseline <- rs_mean(reference)
  if (is.finite(baseline) && baseline > 0) 1 - rs_mean(scores) / baseline else NA_real_
}
