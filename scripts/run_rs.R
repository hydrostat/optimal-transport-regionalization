# Regional reanalysis
local({
  # Reanalyse annual flood maxima in Rio Grande do Sul. Run from the repository root.
  # Inputs: data/rs/stations.csv and annual_maxima.csv. Requires lmom, sf and s2.
  # Output: output/recomputed/rs/. No maps or synthetic experiments.
  # P0 diagnostics retain the historical inversion and its failure states.
  source("R/estimators.R", local = TRUE)
  source("R/rs_methods.R", local = TRUE)
  out <- "output/recomputed/rs"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_table <- function(x, name) {
    write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  }

  rs <- read.csv("data/rs/stations.csv", colClasses = c(station_id = "character"), na.strings = "")
  ams <- read.csv("data/rs/annual_maxima.csv", colClasses = c(station_id = "character"))
  rs <- rs[order(rs$station_id), ]
  ids <- rs$station_id
  stopifnot(nrow(rs) == 90, nrow(ams) == 4635, !anyDuplicated(ams[c("station_id", "water_year")]),
      setequal(ids, ams$station_id), sum(rs$in_rs65) == 65)
  samples <- split(ams$annual_maximum_m3_s, factor(ams$station_id, levels = ids))
  rs$n_ams <- lengths(samples)
  rs$index_flood <- vapply(samples, mean, numeric(1))
  stopifnot(sum(rs$n_ams[rs$in_rs65]) == 3357)
  scale_models <- rs_index_flood(rs)
  for (name in names(scale_models)) write_table(scale_models[[name]], paste0("index_flood_", name))
  p <- scale_models$predictions
  stopifnot(identical(ids, p$station_id), sum(is.finite(p$mu_scenario_I)) == 17,
      sum(is.finite(p$mu_scenario_II)) == 82)
  z <- otr_prepare(samples)
  local_fits <- otr_local(z)
  geo <- rs_distance_km(rs)
  coarse <- rs_grid(2048L)
  fine <- rs_grid(8192L)
  T <- otr_T
  configs <- c("HW-R", "HW-W0", "HW-W1", "OTS-W0", "OTS-W1", "OTSR-W0", "OTSR-W1")
  external <- which(!rs$in_rs65)
  control_methods <- c("HW", "OT-A", "OT-B", "OT-SR")

  # Verification is the only step here that uses the target observations.
  station_row <- function(f, m, j, scenario, wtype, weights) {
    scale_hat <- if (scenario == "I") p$mu_scenario_I[j] else p$mu_scenario_II[j]
    score <- rs_evaluate(f, m, samples[[j]], scale_hat, coarse, fine)
    a <- score$shape
    s <- score$scaled
    y <- samples[[j]] / rs$index_flood[j]
    w <- weights$w
    id <- paste0(gsub("-", "", m), "-", wtype)
    r <- data.frame(scenario = scenario, station_id = rs$station_id[j], config = id, method = m, weight = wtype,
        in_rs65 = rs$in_rs65[j], geo_scale_km = weights$geo_scale_km[1], region = rs$analysis_region[j],
        regional_eligible = rs$regional_eligible[j], n_ams = rs$n_ams[j],
        mu_observed = rs$index_flood[j], mu_predicted = scale_hat, area_extrapolation = p$area_extrapolation[j],
        donors = length(w), effective_donors = 1/sum(w^2), max_weight = max(w), top5_weight = sum(head(sort(w,
        decreasing = TRUE), 5)),
        eligible = f$eligible, W2 = f$W2, pointwise = f$pointwise, fit_status = score$fit_status,
        status_shape = a$status, status_dim = s$status, crps_shape = a$value, crps_dim = score$crps_dim,
        crps_dim_relative = score$crps_dim_relative, shape_coarse = a$coarse, shape_fine = a$fine,
        shape_error = a$error,
        dim_scaled_coarse = s$coarse, dim_scaled_fine = s$fine, dim_scaled_error = s$error,
        families = paste(vapply(f$fits, function(x) x$family, character(1)), collapse = ";"),
        support_lower = unname(f$bounds[1]), support_upper = unname(f$bounds[2]), pzero = f$pzero,
        pzero_status = f$pzero_status,
        donor_min_inside = f$regional_min_ok, donor_max_inside = f$regional_max_ok,
        local_min_fraction = f$local_min_fraction, local_max_fraction = f$local_max_fraction,
        target_min_inside = if (anyNA(f$bounds)) NA else min(y) > f$bounds[1],
        target_max_inside = if (anyNA(f$bounds)) NA else max(y) < f$bounds[2])
    for (t in seq_along(T)) {
      r[[paste0("q", T[t])]] <- f$estimate[t]
      r[[paste0("Q", T[t])]] <- f$estimate[t]*scale_hat
    }
    r
  }

  # I uses the historical pool for external targets. II excludes each target
  # before computing the distance scale and selecting regional donors.
  rows <- controls <- weights <- fits <- list()
  for (scenario in c("I", "II")) {
    targets <- if (scenario == "I") external else seq_along(ids)
    pool <- if (scenario == "I") ids[rs$in_rs65] else ids
    for (j in targets) {
      for (rule in c("R", "W0", "W1")) {
        if (rule == "R" && !rs$regional_eligible[j]) next
        ww <- rs_weights(rs, ids[j], pool, rule, geo)
        ix <- match(ww$donor, ids)
        stopifnot(!anyNA(ix), !(j %in% ix))
        weights[[length(weights) + 1L]] <- data.frame(scenario = scenario, station_id = ids[j],
            weight = rule, ww)
        donors <- z[ix, , drop = FALSE]
        if (rule == "R") {
          primary <- list(HW = rs_regional_hw(donors, ww$w))
        } else {
          stopifnot(length(ix) == ifelse(scenario == "I", 65, 89))
          primary <- otr_estimate(donors, ww$w, local = local_fits[ix])
          if (scenario == "II") fits[[paste(ids[j], rule, sep = "_")]] <- primary

          # Independent control branch. Compare the two shared estimators below.
          extended <- otr_mechanism(donors, ww$w, local = local_fits[ix])
          for (m in control_methods) {
            controls[[length(controls) + 1L]] <- station_row(extended[[m]], m, j, scenario, rule, ww)
          }
        }
        for (m in names(primary)) {
          rows[[length(rows) + 1L]] <- station_row(primary[[m]], m, j, scenario, rule, ww)
        }
      }
      message("Scenario ", scenario, " target ", ids[j])
    }
  }
  stations <- do.call(rbind, rows)
  control <- do.call(rbind, controls)
  weights <- do.call(rbind, weights)
  prior <- stations[stations$scenario == "I", ]
  current <- stations[stations$scenario == "II", ]
  stopifnot(nrow(prior) == 167, nrow(current) == 622, nrow(control) == 920,
      !anyDuplicated(stations[c("scenario", "station_id", "config")]),
      !anyDuplicated(control[c("scenario", "station_id", "config")]),
      setequal(stations$config, configs))
  write_table(stations, "station_results")
  write_table(control, "control_station_results")
  write_table(weights, "weights")

  # Available scores and common sets by domain. The second member is the reference.
  by_domain <- function(res, domains) {
    perf <- list()
    contrasts <- list()
    membership <- list()
    for (domain in domains) {
      unrestricted <- domain == domains[1]
      ids <- unique(res$station_id[unrestricted | res$regional_eligible])
      cfg <- if (unrestricted) configs[-1] else configs
      metric <- if (domain == domains[3]) "crps_dim" else "crps_shape"
      a <- res[res$station_id %in% ids & res$config %in% cfg,]
      counts <- tapply(is.finite(a[[metric]]), a$station_id, sum)
      common <- names(counts)[counts == length(cfg)]
      membership[[domain]] <- data.frame(domain = domain, station_id = ids, in_common = ids %in% common)
      for (c in cfg) {
        x <- a[a$config == c,]
        ok <- is.finite(x[[metric]])
        in_common <- x$station_id %in% common
        perf[[length(perf)+1L]] <- data.frame(domain = domain, config = c, potential = length(ids),
            eligible = sum(x$eligible),
            scored = sum(ok), common_n = length(common), crps_available = rs_mean(x[[metric]][ok]),
            crps_common = rs_mean(x[[metric]][in_common]),
            relative_dim_crps_common = if (domain == domains[3]) rs_mean(x$crps_dim_relative[in_common]) else NA_real_,
            neff_median = median(x$effective_donors), neff_min = min(x$effective_donors),
            max_weight_median = median(x$max_weight))
      }
      # Explicit paired contrasts: expansion, geography, and aggregation.
      pairs <- rbind(c("HW-W0", "HW-R"), c("HW-W1", "HW-W0"), c("OTS-W1", "OTS-W0"), c("OTSR-W1",
          "OTSR-W0"),
          c("OTS-W0", "HW-W0"), c("OTSR-W0", "HW-W0"), c("OTS-W1", "HW-W1"), c("OTSR-W1",
          "HW-W1"))
      for (i in seq_len(nrow(pairs))) {
        if (!all(pairs[i,] %in% cfg)) next
        x <- a[a$config == pairs[i, 1],]
        y <- a[a$config == pairs[i, 2],]
        y <- y[match(x$station_id, y$station_id),]
        ok <- is.finite(x[[metric]]) & is.finite(y[[metric]])
        both <- x$station_id %in% common
        skill <- function(k) rs_skill(x[[metric]][k], y[[metric]][k])
        contrasts[[length(contrasts)+1L]] <- data.frame(domain = domain, config = pairs[i, 1],
            reference = pairs[i, 2],
            common_n = sum(both), skill_common = skill(both), paired_n = sum(ok), skill_paired = skill(ok),
            mean_difference_paired = rs_mean(x[[metric]][ok]-y[[metric]][ok]))
      }
    }
    list(performance = do.call(rbind, perf), contrasts = do.call(rbind, contrasts),
        common_sites = do.call(rbind, membership))
  }
  one <- by_domain(prior, c("shape25", "shape17", "dim17"))
  two <- by_domain(current, c("shape90", "shape82", "dim82"))
  for (v in names(one)) {
    write_table(rbind(data.frame(scenario = "I", one[[v]]),
        data.frame(scenario = "II", two[[v]])), v)
  }

  # Compare scenarios for the same external targets. Scenario I is the reference.
  stopifnot(nrow(prior) == 167L, !anyDuplicated(prior[c("station_id", "config")]),
      setequal(prior$station_id, rs$station_id[external]))
  external_ii <- current[!current$in_rs65, ]
  paired <- merge(prior, external_ii, by = c("station_id", "config"), suffixes = c("_I", "_II"), sort = FALSE)
  stopifnot(nrow(paired) == 167L,
      isTRUE(all.equal(paired$mu_observed_I, paired$mu_observed_II, tolerance = 1e-8)),
      isTRUE(all.equal(paired$mu_predicted_I, paired$mu_predicted_II, tolerance = 1e-8)))
  # HW-R must remain unchanged for external targets; verify finite scores and quantiles.
  r <- paired[paired$config == "HW-R", ]
  for (v in c("crps_shape", "crps_dim", paste0("q", T))) {
    stopifnot(isTRUE(all.equal(r[[paste0(v, "_I")]], r[[paste0(v, "_II")]], tolerance = 1e-8)))
  }
  transfer <- list()
  transfer_sites <- list()
  for (domain in c("shape25", "shape17", "dim17")) {
    cfg <- if (domain == "shape25") configs[-1] else configs
    a <- paired[paired$config %in% cfg & (domain == "shape25" | paired$regional_eligible_II), ]
    metric <- if (domain == "dim17") "crps_dim" else "crps_shape"
    v1 <- paste0(metric, "_I")
    v2 <- paste0(metric, "_II")
    valid <- is.finite(a[[v1]]) & is.finite(a[[v2]])
    counts <- tapply(valid, a$station_id, sum)
    common <- names(counts)[counts == length(cfg)]
    transfer_sites[[domain]] <- data.frame(domain = domain, station_id = names(counts),
        in_common = names(counts) %in% common)
    for (id in cfg) {
      x <- a[a$config == id, ]
      ok <- is.finite(x[[v1]]) & is.finite(x[[v2]])
      k <- x$station_id %in% common
      m1 <- rs_mean(x[[v1]][k])
      m2 <- rs_mean(x[[v2]][k])
      p1 <- rs_mean(x[[v1]][ok])
      p2 <- rs_mean(x[[v2]][ok])
      transfer[[length(transfer)+1L]] <- data.frame(domain = domain, config = id, potential = nrow(x),
          common_n = sum(k), crps_I = m1, crps_II = m2,
          skill_common = if (is.finite(m1) && m1 > 0) 1-m2/m1 else NA_real_,
          paired_n = sum(ok), crps_I_paired = p1, crps_II_paired = p2,
          skill_paired = if (is.finite(p1) && p1 > 0) 1-p2/p1 else NA_real_)
    }
  }
  transfer <- do.call(rbind, transfer)
  write_table(transfer, "scenario_transfer")
  write_table(do.call(rbind, transfer_sites), "transfer_common_sites")

  # Donor and support diagnostics. Use the retained scenario II fits.
  rs$l_cv <- z$cv
  rs$t3 <- z$t3
  rs$t4 <- z$t4
  w <- weights[weights$scenario == "II", ]
  # 1. Identify actual inadmissible local fits from saved donor-level parameters.
  local_rows <- list()
  for (key in names(fits)) {
    f <- fits[[key]]
    if (is.null(f[['OT-S']])) next
    ids <- strsplit(key, '_', fixed = TRUE)[[1]]
    ww <- w[w$station_id == ids[1] & w$weight == ids[2],]
    s <- f[['OT-S']]
    r <- f[['OT-SR']]
    stopifnot(nrow(ww) == length(s$fits), length(s$fits) == length(r$fits), isTRUE(all.equal(ww$w,
        s$weights, tolerance = 1e-10)))
    bad <- which(vapply(s$fits, function(x) isTRUE(x$family == 'GEV' && x$par[3] <= -.5), logical(1)))
    for (i in bad) {
      donor <- rs[match(ww$donor[i], rs$station_id),]
      dd <- rs[match(ww$donor, rs$station_id),]
      tbar <- sum(ww$w*dd$t3)
      tr <- (1-otr_shrinkage)*donor$t3+otr_shrinkage*tbar
      # Diagnostic counterfactual: shrinkage alone, without the shape cap.
      shrink <- otr_fit('GEV', donor$l_cv, tr)
      local_rows[[length(local_rows)+1L]] <- data.frame(target = ids[1], weight = ids[2],
          donor = donor$station_id, n_ams = donor$n_ams, mu = donor$index_flood, cv = donor$l_cv, t3 = donor$t3,
          t4 = donor$t4, donor_weight = ww$w[i], regional_t3 = tbar, shrunk_t3 = tr,
          xi_original = -s$fits[[i]]$par[3], xi_shrink_only = -shrink[3],
          xi_regularized = -r$fits[[i]]$par[3],
          cap_needed = if (all(is.finite(shrink))) -shrink[3] > otr_xi_max else NA)
    }
  }
  stopifnot(length(local_rows) > 0)
  local_diag <- do.call(rbind, local_rows)
  write_table(local_diag, 'inadmissible_donors')
  a <- prior
  b <- current
  # 2. Matched quantile and CRPS differences. Only eligible saved predictions.
  pairs <- rbind(c('OTS-W0', 'HW-W0'), c('OTS-W1', 'HW-W1'), c('OTSR-W0', 'HW-W0'), c('OTSR-W1',
      'HW-W1'), c('OTSR-W0', 'OTS-W0'), c('OTSR-W1', 'OTS-W1'), c('HW-W0', 'HW-R'), c('HW-W1', 'HW-W0'),
      c('OTSR-W1', 'OTSR-W0'))
  qrows <- list()
  scores <- list()
  support <- list()
  perf <- list()
  for (s in c('I', 'II')) {
    d <- if (s == 'I') a else b
    for (i in seq_len(nrow(pairs))) {
      x <- d[d$config == pairs[i, 1],]
      y <- d[d$config == pairs[i, 2],]
      y <- y[match(x$station_id, y$station_id),]
      for (t in T) {
        v <- paste0('q', t)
        ok <- x$eligible & !is.na(y$eligible) & y$eligible & is.finite(x[[v]]) & is.finite(y[[v]]) & y[[v]] > 0
        if (any(ok)) qrows[[length(qrows)+1L]] <- data.frame(scenario = s, station_id = x$station_id[ok],
            config = pairs[i, 1], reference = pairs[i, 2], T = t, q = x[[v]][ok], q_ref = y[[v]][ok],
            delta_pct = 100*(x[[v]][ok]/y[[v]][ok]-1))
      }
      for (metric in c('crps_shape', 'crps_dim', 'crps_dim_relative')) {
        ok <- is.finite(x[[metric]]) & is.finite(y[[metric]])
        if (any(ok)) scores[[length(scores)+1L]] <- data.frame(scenario = s, station_id = x$station_id[ok],
            config = pairs[i, 1], reference = pairs[i, 2], metric = metric, score = x[[metric]][ok],
            score_ref = y[[metric]][ok], difference = x[[metric]][ok]-y[[metric]][ok])
      }
    }
    for (cfg in unique(d$config)) {
      x <- d[d$config == cfg,]
      e <- x[x$eligible,]
      exact <- e$pzero_status %in% c('support', 'cdf', 'root') & is.finite(e$pzero)
      support[[length(support)+1L]] <- data.frame(scenario = s, config = cfg, attempted = nrow(x),
          eligible = nrow(e), finite_lower = sum(is.finite(e$support_lower)),
          finite_upper = sum(is.finite(e$support_upper)),
          target_min_outside = sum(e$target_min_inside == FALSE, na.rm = TRUE),
          target_max_outside = sum(e$target_max_inside == FALSE, na.rm = TRUE),
          target_support_unknown = sum(is.na(e$target_min_inside) | is.na(e$target_max_inside)),
          pzero_exact_n = sum(exact), pzero_median = if (any(exact)) median(e$pzero[exact]) else NA,
          pzero_max = if (any(exact)) max(e$pzero[exact]) else NA,
          pzero_bounds = sum(e$pzero_status %in% c('upper_bound', 'lower_bound')),
          pzero_failure = sum(e$pzero_status == 'numerical_failure', na.rm = TRUE))
    }
    # Common sets for HW and OT-SR, plus all methods where possible.
    for (domain in c('shape_all', 'shape_regional', 'dim_regional', 'dim_relative_regional')) {
      metric <- switch (domain, shape_all = 'crps_shape', shape_regional = 'crps_shape', dim_regional = 'crps_dim',
          dim_relative_regional = 'crps_dim_relative')
      v <- if (domain == 'shape_all') d[d$config != 'HW-R',] else d[d$regional_eligible,]
      for (set in c('all_methods', 'HW_OTSR')) {
        u <- if (set == 'HW_OTSR') v[v$method != 'OT-S',] else v
        cfgs <- unique(u$config)
        counts <- tapply(is.finite(u[[metric]]), u$station_id, sum)
        common <- names(counts)[counts == length(cfgs)]
        for (cfg in cfgs) {
          x <- u[u$config == cfg,]
          ok <- x$station_id %in% common
          perf[[length(perf)+1L]] <- data.frame(scenario = s, domain = domain, set = set, config = cfg,
              potential = nrow(x), scored = sum(is.finite(x[[metric]])), common_n = sum(ok),
              mean_crps = if (any(ok)) mean(x[[metric]][ok]) else NA,
              neff_median = median(x$effective_donors))
        }
      }
    }
  }
  q <- do.call(rbind, qrows)
  sc <- do.call(rbind, scores)
  su <- do.call(rbind, support)
  pe <- do.call(rbind, perf)
  qsum <- do.call(rbind, lapply(split(q, interaction(q$scenario, q$config, q$reference, q$T,
      drop = TRUE)), function(x) data.frame(x[1, c('scenario', 'config', 'reference', 'T')], n = nrow(x),
      median = median(x$delta_pct), p05 = unname(quantile(x$delta_pct, .05)),
      p95 = unname(quantile(x$delta_pct, .95)), min = min(x$delta_pct), max = max(x$delta_pct),
      median_abs = median(abs(x$delta_pct)))))
  ssum <- do.call(rbind, lapply(split(sc, interaction(sc$scenario, sc$config, sc$reference, sc$metric,
      drop = TRUE)), function(x) data.frame(x[1, c('scenario', 'config', 'reference', 'metric')],
      n = nrow(x), mean_crps = mean(x$score), mean_reference = mean(x$score_ref), skill = rs_skill(x$score,
      x$score_ref))))
  write_table(q, 'quantile_station')
  write_table(qsum, 'quantile_summary')
  write_table(sc, 'crps_station')
  write_table(ssum, 'crps_contrasts')
  write_table(su, 'support')
  write_table(pe, 'integrated_performance')
  # Preserve probability bounds and numerical failures as separate categories.
  status <- do.call(rbind, lapply(c('I', 'II'), function(s) {
    d <- if (s == 'I') a else b
    x <- as.data.frame(table(config = d$config, eligible = d$eligible, pzero_status = d$pzero_status,
        useNA = 'ifany'))
    data.frame(scenario = s, x[x$Freq > 0,])
  }))
  write_table(status, 'pzero_status')
  write_table(su[c("scenario", "config", "attempted", "eligible", "finite_lower", "finite_upper",
      "target_min_outside", "target_max_outside", "target_support_unknown")],
      "admissibility")

  # Exploratory controls. Here the FIRST member is the reference.
  res <- control
  methods <- control_methods
  checks <- list()
  for (k in 1:2) {
    scenario <- c("I", "II")[k]
    old <- if (k == 1) prior else current
    now <- res[res$scenario == scenario & res$method %in% c("HW", "OT-SR"),]
    old <- old[old$config %in% unique(now$config),]
    x <- merge(now, old, by = c("station_id", "config"), suffixes = c("_new", "_old"))
    stopifnot(nrow(x) == nrow(now), nrow(old) == nrow(now))
    for (v in c("eligible", "W2", "pointwise", "crps_shape", "crps_dim", "crps_dim_relative", paste0("q",
        T), paste0("Q", T))) {
      checks[[length(checks)+1L]] <- data.frame(scenario = scenario, variable = v,
          pass = isTRUE(all.equal(x[[paste0(v, "_new")]], x[[paste0(v, "_old")]], tolerance = 1e-8)))
    }
  }
  checks <- do.call(rbind, checks)
  write_table(checks, "control_checks")
  stopifnot(all(checks$pass))
  perf <- contrasts <- quantiles <- membership <- list()
  pairs <- rbind(c("HW", "OT-A"), c("OT-A", "OT-B"), c("OT-B", "OT-SR"), c("HW", "OT-SR"), c("OT-SR",
      "OT-A"))
  for (scenario in c("I", "II")) for (wtype in c("W0", "W1")) {
    base <- res[res$scenario == scenario & res$weight == wtype,]
    for (domain in c("shape_all", "shape_regional", "dim_regional")) {
      a <- if (domain == "shape_all") base else base[base$regional_eligible,]
      metric <- if (domain == "dim_regional") "crps_dim" else "crps_shape"
      counts <- tapply(is.finite(a[[metric]]), a$station_id, sum)
      common <- names(counts)[counts == length(methods)]
      membership[[length(membership)+1L]] <- data.frame(scenario, weight = wtype, domain,
          station_id = names(counts), common = names(counts)%in%common)
      for (m in methods) {
        x <- a[a$method == m,]
        ok <- is.finite(x[[metric]])
        cc <- x$station_id%in%common
        perf[[length(perf)+1L]] <- data.frame(scenario, weight = wtype, domain, method = m,
            potential = nrow(x), eligible = sum(x$eligible), scored = sum(ok), common_n = sum(cc),
            crps_available = rs_mean(x[[metric]][ok]), crps_common = rs_mean(x[[metric]][cc]),
            relative_dim_common = if (domain == "dim_regional") rs_mean(x$crps_dim_relative[cc]) else NA_real_)
      }
      for (i in seq_len(nrow(pairs))) {
        x <- a[a$method == pairs[i, 1],]
        y <- a[a$method == pairs[i, 2],]
        y <- y[match(x$station_id, y$station_id),]
        ok <- is.finite(x[[metric]]) & is.finite(y[[metric]])
        cc <- x$station_id%in%common
        skill <- function(k) rs_skill(y[[metric]][k], x[[metric]][k])
        contrasts[[length(contrasts)+1L]] <- data.frame(scenario, weight = wtype, domain,
            reference = pairs[i, 1], method = pairs[i, 2], paired_n = sum(ok), common_n = sum(cc),
            skill_paired = skill(ok), skill_common = skill(cc),
            delta_common = rs_mean(y[[metric]][cc]-x[[metric]][cc]),
            delta_paired = rs_mean(y[[metric]][ok]-x[[metric]][ok]))
        if (domain == "shape_all") for (t in T) {
          v <- paste0("q", t)
          valid <- is.finite(x[[v]]) & x[[v]] > 0 & is.finite(y[[v]])
          d <- 100*(y[[v]][valid]/x[[v]][valid]-1)
          quantiles[[length(quantiles)+1L]] <- data.frame(scenario, weight = wtype, reference = pairs[i, 1],
              method = pairs[i, 2], T = t, n = sum(valid), mean_pct = rs_mean(d),
              median_pct = if (length(d)) median(d) else NA_real_,
              median_abs_pct = if (length(d)) median(abs(d)) else NA_real_,
              max_abs_pct = if (length(d)) max(abs(d)) else NA_real_)
        }
      }
    }
  }
  performance <- do.call(rbind, perf)
  comparison <- do.call(rbind, contrasts)
  quantile_comparison <- do.call(rbind, quantiles)
  write_table(performance, "control_performance")
  write_table(comparison, "control_contrasts")
  write_table(quantile_comparison, "control_quantile_contrasts")
  write_table(do.call(rbind, membership), "control_common_sites")
  message("RS analysis complete. Historical P0 only. Tables in ", out)
})
