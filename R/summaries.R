# Pure table transformations. Standard R only. All differences are second minus first.
# Primary inputs: five simulation tables and the population transfer benchmark.
primary_tables <- function(design, progress, perf, contrasts, diagnostics, pop) {
  tables <- list()
  save_table <- function(x, name) tables[[name]] <<- x
  check <- function(name, ok) {
    if (!isTRUE(ok)) stop(name, call. = FALSE)
    checks <<- rbind(checks, data.frame(test = name, pass = TRUE))
  }
  main <- subset(contrasts, mask == 'HW:OT-SR')
  checks <- data.frame(test = character(), pass = logical())
  check('complete design', nrow(design) == 216 && !anyDuplicated(design$config_id) && length(unique(design$population_id)) == 54 && identical(as.integer(table(design$block)),
      c(36L, 72L, 108L)))
  check('complete progress', nrow(progress) == 216 && !anyDuplicated(progress$config_id) && setequal(progress$config_id,
      design$config_id) && all(progress$networks %in% seq(1000, 5000,
      1000)) && all(progress$precision_met | progress$networks == 5000))
  check('unique result keys', nrow(perf) == 12960 && nrow(contrasts) == 3240 && nrow(diagnostics) == 648 && !anyDuplicated(perf[c('config_id',
      'mask', 'method', 'T')]) && !anyDuplicated(contrasts[c('config_id', 'mask',
      'T')]) && !anyDuplicated(diagnostics[c('config_id', 'method')]))
  check('population references', nrow(pop) == 810 && !anyDuplicated(pop[c('population_id', 'method',
      'T')]) && setequal(pop$population_id, design$population_id))
  check('MSE identities', all(abs(perf$mse-perf$transfer-perf$estimation-perf$cross) < 1e-7,
      na.rm = TRUE) && all(abs(perf$unit_mse-perf$unit_transfer-perf$unit_estimation-perf$unit_cross) < 1e-9,
      na.rm = TRUE))
  check('RMSE identities', all(abs(perf$rmse_relative^2-perf$mse) < 1e-7,
      na.rm = TRUE) && all(abs(perf$rmse_unit^2-perf$unit_mse) < 1e-9, na.rm = TRUE))
  check('contrast identities', all(abs(contrasts$delta-contrasts$rmse_second+contrasts$rmse_first) < 1e-9,
      na.rm = TRUE))
  main$target <- ifelse(main$T <= 100, .05, .10)
  main$met <- is.finite(main$mcse) & main$mcse <= main$target & main$networks >= 1000
  met <- aggregate(met~config_id, main, all)
  m <- merge(met, progress, by = 'config_id')
  check('precision flags', nrow(m) == 216 && all(m$met == m$precision_met))
  check('main complete coverage', nrow(main) == 1080 && all(main$coverage == 1) && all(is.finite(main$delta)))
  # Design metadata, with explicit grouping for expanded heterogeneity.
  design$level <- ifelse(design$block == 'B' & design$origin == '235C', 'expanded', ifelse(design$block == 'B',
      'original', 'not_applicable'))
  design$family <- ifelse(design$block == 'A', sub('.*_', '', design$population_id), 'mixed_or_GEV')
  meta <- design[c('config_id', 'population_id', 'block', 'centre', 'scenario', 'level', 'family',
      'n')]
  # Pairwise performance, second minus first, using exactly the same target mask.
  paired <- do.call(rbind, lapply(unique(contrasts$mask), function(mask) {
    pair <- strsplit(mask, ":", fixed = TRUE)[[1]]
    a <- perf[perf$mask == mask & perf$method == pair[1], ]
    b <- perf[perf$mask == mask & perf$method == pair[2], ]
    keys <- c("config_id", "mask", "T")
    x <- merge(a, b, by = keys, suffixes = c("_first", "_second"))
    x <- merge(x, contrasts[contrasts$mask == mask, ], by = keys)
    stopifnot(nrow(x) == 1080, all(abs(x$rmse_relative_first-x$rmse_first) < 1e-9, na.rm = TRUE),
        all(abs(x$rmse_relative_second-x$rmse_second) < 1e-9, na.rm = TRUE))
    x$delta_unit <- x$rmse_unit_second-x$rmse_unit_first
    x$delta_mse <- x$mse_second-x$mse_first
    x$delta_transfer <- x$transfer_second-x$transfer_first
    x$delta_estimation <- x$estimation_second-x$estimation_first
    x$delta_cross <- x$cross_second-x$cross_first
    x$delta_unit_mse <- x$unit_mse_second-x$unit_mse_first
    x$delta_unit_transfer <- x$unit_transfer_second-x$unit_transfer_first
    x$delta_unit_estimation <- x$unit_estimation_second-x$unit_estimation_first
    x$delta_unit_cross <- x$unit_cross_second-x$unit_cross_first
    x$lower_mc <- x$delta-1.96*x$mcse
    x$upper_mc <- x$delta+1.96*x$mcse
    x$favour_second <- as.numeric(x$delta < 0)
    x$resolved_gain <- as.numeric(x$upper_mc < 0)
    x$resolved_loss <- as.numeric(x$lower_mc > 0)
    x
  }))
  paired <- merge(paired, meta, by = 'config_id')
  save_table(paired, 'paired_configuration')
  # Equal configuration weights; means of RMSE, not pooled RMSE.
  metrics <- c('rmse_first', 'rmse_second', 'delta', 'delta_unit', 'coverage', 'mcse', 'favour_second',
      'resolved_gain', 'resolved_loss', 'bias_first', 'bias_second', 'delta_mse', 'delta_transfer', 'delta_estimation',
      'delta_cross', 'delta_unit_mse', 'delta_unit_transfer', 'delta_unit_estimation',
      'delta_unit_cross')
  summarise <- function(x, groups, vars) {
    g <- interaction(x[groups], drop = TRUE, lex.order = TRUE)
    do.call(rbind, lapply(split(x, g), function(a) {
      v <- vapply(a[vars], function(b) if (all(!is.finite(b))) NA_real_ else mean(b[is.finite(b)]),
          numeric(1))
      counts <- setNames(lapply(a[vars], function(b) sum(is.finite(b))), paste0(vars, '_valid'))
      data.frame(a[1, groups, drop = FALSE], configurations = nrow(a), as.list(v), counts, row.names = NULL)
    }))
  }
  save_table(summarise(paired, c('mask', 'block', 'T'), metrics), 'block_summary')
  save_table(summarise(paired, c('mask', 'block', 'n', 'T'), metrics), 'length_summary')
  save_table(summarise(paired, c('mask', 'block', 'centre', 'T'), metrics), 'centre_summary')
  save_table(summarise(subset(paired, block == 'B'), c('mask', 'scenario', 'level', 'T'), metrics),
      'parametric_summary')
  save_table(summarise(subset(paired, block == 'C'), c('mask', 'scenario', 'n', 'T'), metrics),
      'mixed_summary')
  save_table(summarise(subset(paired, block == 'A'), c('mask', 'family', 'n', 'T'), metrics),
      'homogeneous_summary')
  save_table(merge(main, merge(meta, progress, by = 'config_id'), by = 'config_id'), 'precision')
  # Own and pointwise results kept separate, including inadmissible OT-S extension.
  p <- merge(perf, meta, by = 'config_id')
  save_table(summarise(subset(p, mask %in% c('own', 'pointwise')), c('mask', 'method', 'block', 'n',
      'T'), c('rmse_relative', 'rmse_unit', 'bias', 'unit_bias', 'coverage')), 'own_pointwise_summary')
  # Population transfer benchmark: each population counted once, not once per n.
  pop <- merge(pop, unique(meta[c('population_id', 'block', 'centre', 'scenario', 'level', 'family')]),
      by = 'population_id')
  save_table(summarise(pop, c('block', 'method', 'T'), c('rmse_relative', 'rmse_unit', 'bias_relative',
      'availability')), 'population_summary')
  # Diagnostic denominators are those recorded by 240. Bounds are not exact p0.
  d <- merge(merge(diagnostics, progress, by = 'config_id'), meta, by = 'config_id')
  d$targets <- 20*d$networks
  d$availability <- d$eligible/d$targets
  d$pointwise_availability <- d$pointwise/d$targets
  indicators <- c('W2', 'min_ok', 'max_ok', 'local_min', 'local_max', 'p_failure', 'p_bound', 'p_gt_1e10',
      'p_gt_1e6', 'p_gt_1e4', 'p_gt_1e2')
  for (v in indicators) {
    den <- d[[paste0(v, '_n')]]
    d[[v]] <- ifelse(den > 0, d[[paste0(v, '_sum')]]/den, NA_real_)
    d[[paste0(v, '_known_fraction')]] <- den/d$targets
  }
  for (f in c('GEV', 'GNO', 'PE3')) d[[paste0('family_', f)]] <- d[[paste0('selected_',
      f)]]/rowSums(d[paste0('selected_', c('GEV', 'GNO', 'PE3'))])
  vars <- c('availability', 'pointwise_availability', indicators, paste0(indicators, '_known_fraction'),
      paste0('family_', c('GEV', 'GNO', 'PE3')))
  save_table(d, 'diagnostics_configuration')
  save_table(summarise(d, c('block', 'method', 'n'), vars), 'diagnostics_summary')
  save_table(summarise(d, 'method', vars), 'diagnostics_equal_weight')
  # negative counts are simulated observations <=0, duplicated across methods by 240.
  save_table(subset(d, method == 'HW')[c('config_id', 'negative', 'networks', 'n')],
      'nonpositive_simulated_observations')
  tables$checks <- checks
  tables
}

# Follow-up summaries use counts of finite configurations and a common mask
# for the sequential contrasts. Pair-specific estimates remain separate.
# Elementwise relative/absolute tolerance, with explicit NA symmetry.
values_agree <- function(x, y, tol = 1e-9) {
  if (length(x) != length(y)) return(FALSE)
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (!identical(is.na(x), is.na(y))) return(FALSE)
  ok <- !is.na(x)
  all(is.finite(x[ok]) & is.finite(y[ok]) &
      abs(x[ok]-y[ok]) <= tol*pmax(1, abs(x[ok]), abs(y[ok])))
}
ratio <- function(x, n) ifelse(n > 0, x/n, NA_real_)
mean_defined <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_

mechanism_means <- function(x, groups, vars) {
  if (!nrow(x)) return(data.frame())
  # All grouping fields passed here are nonmissing; rotation is used only in C.
  g <- interaction(x[groups], drop = TRUE, lex.order = TRUE)
  stopifnot(!anyNA(g))
  do.call(rbind, lapply(split(x, g), function(z) {
    val <- vapply(z[vars], mean_defined, numeric(1))
    known <- vapply(z[vars], function(a) sum(is.finite(a)), integer(1))
    data.frame(z[1, groups, drop = FALSE], configurations = nrow(z), as.list(val),
        as.list(setNames(known, paste0(vars, '_valid'))), row.names = NULL)
  }))
}

mechanism_tables <- function(common, paired) {
  tables <- list()
  write_table <- function(x, name) tables[[name]] <<- x
  check <- function(name, ok) if (!isTRUE(ok)) stop(name, call. = FALSE)
  stopifnot(nrow(common) == 3240, all(common$mask == "common_operational"),
      setequal(common$method, c("HW", "OT-A", "OT-B", "OT-SR")),
      !anyDuplicated(common[c("config_id", "method", "T")]),
      nrow(paired) == 11340, !anyDuplicated(paired[c("config_id", "mask", "T")]),
      setequal(common$config_id, paired$config_id))
  meta <- unique(common[c("config_id", "population_id", "block", "centre", "scenario",
      "level", "family", "rotation", "n")])
  stopifnot(nrow(meta) == 162, !anyDuplicated(meta$config_id),
      all(table(common$config_id, common$T) == 4),
      setequal(common$T, c(10, 50, 100, 500, 1000)))
  metric_names <- c('rmse', 'bias', 'mse', 'transfer', 'estimation', 'cross', 'est_bias', 'est_bias2',
      'est_variance')
  # Sequential differences use ONE common four-method mask, not mixed masks.
  steps <- list(c('HW', 'OT-A'), c('OT-A', 'OT-B'), c('OT-B', 'OT-SR'), c('HW', 'OT-SR'))
  seq_keys <- c('config_id', 'T')
  sequential <- do.call(rbind, lapply(seq_along(steps), function(i) {
    p <- steps[[i]]
    a <- common[common$method == p[1], c(seq_keys, 'targets', 'coverage', metric_names)]
    b <- common[common$method == p[2], c(seq_keys, 'targets', 'coverage', metric_names)]
    z <- merge(a, b, by = seq_keys, suffixes = c('_first', '_second'))
    stopifnot(nrow(z) == 810, all(z$targets_first == z$targets_second),
        all(z$coverage_first == z$coverage_second))
    ans <- data.frame(z[seq_keys], first = p[1], second = p[2], step = i, coverage = z$coverage_first)
    for (v in metric_names) ans[[paste0('delta_', v)]] <- z[[paste0(v, '_second')]]-z[[paste0(v,
        '_first')]]
    ans
  }))
  for (v in paste0('delta_', metric_names)) {
    z <- reshape(sequential[c(seq_keys, 'step', v)], idvar = seq_keys, timevar = 'step', direction = 'wide')
    check(paste('common mask telescoping', v), values_agree(z[[paste0(v, '.4')]],
        z[[paste0(v, '.1')]]+z[[paste0(v, '.2')]]+z[[paste0(v, '.3')]], 1e-8))
  }
  sequential <- merge(sequential, meta, by = 'config_id')
  write_table(sequential, 'sequential_configuration')

  # 4. Equal-configuration summaries ------------------------------------------
  # Mean configuration RMSE != sqrt(mean configuration MSE). Both retained as
  # distinct quantities where useful; inner configuration uses pooled targets.
  pair_vars <- c('rmse_first', 'rmse_second', 'delta', 'coverage', 'mcse', 'met', 'favour_second', 'resolved_gain',
      'resolved_loss',
      paste0('delta_', setdiff(metric_names, 'rmse')))
  # mean_defined accepts logical vectors (is.finite logical is supported).
  groupings <- list(block = c('block', 'T'), length = c('block', 'n', 'T'),
      population = c('block', 'population_id', 'T'), centre = c('block', 'centre', 'T'),
      scenario = c('block', 'scenario', 'level', 'T'), family = c('block', 'family', 'T'))
  for (nm in names(groupings)) {
    g <- groupings[[nm]]
    write_table(mechanism_means(paired, c('mask', g), pair_vars), paste0('paired_', nm))
    write_table(mechanism_means(common, c('method', g), c(metric_names, 'coverage')), paste0('common_',
        nm))
  }
  write_table(mechanism_means(subset(paired, block == 'C'), c('mask', 'centre', 'scenario', 'rotation', 'n',
      'T'), pair_vars), 'mixed_rotation')
  write_table(mechanism_means(sequential, c('step', 'first', 'second', 'block', 'n', 'T'),
      c('coverage', paste0('delta_', metric_names))), 'sequential_length')
  seq_summary <- mechanism_means(sequential, c('step', 'first', 'second', 'block', 'T'),
      c('coverage', paste0('delta_', metric_names)))
  write_table(seq_summary, 'sequential_block')
  # Explicit n-matched comparison of blocks: only 15 and 75 years in all blocks.
  write_table(mechanism_means(subset(paired, n %in% c(15, 75)), c('mask', 'block', 'T'), pair_vars),
      'paired_block_matched_lengths')
  tables
}
