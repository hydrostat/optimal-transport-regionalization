# Analyse completed production blocks without random sampling or fitting.
# Run at the repository root after both experiments. Requires the same R and
# lmom versions for provenance. Reads local blocks and sealed simulation tables.
# Writes output/recomputed/mechanisms/ and local target statistics in output/work/.
local({
  source("R/estimators.R", local = TRUE)
  source("R/simulation.R", local = TRUE)
  source("R/summaries.R", local = TRUE)
  primary_progress <- verify_production("primary")
  verify_production("mechanisms")
  in240 <- work_path("primary")
  in410 <- work_path("mechanisms")
  review <- "output/recomputed/mechanisms"
  write_table <- function(x, name) write_tables(setNames(list(x), name), review)
  read_review <- function(name) {
    read.csv(file.path(production_folder("mechanisms"), paste0(name, ".csv")))
  }
  checks <- data.frame(scope = character(), test = character(), pass = logical())
  check <- function(test, ok, scope = 'global') {
    checks <<- rbind(checks, data.frame(scope = scope, test = test, pass = isTRUE(ok)))
    if (!isTRUE(ok)) {
      write_table(checks, 'checks')
      stop(paste(scope, test), call. = FALSE)
    }
  }
  pop <- readRDS(file.path(in240, "population.rds"))
  mp <- readRDS(file.path(in410, "mechanism_population.rds"))
  stopifnot(identical(mp$design, followup_design(pop$design, primary_progress)))
  design <- mp$design
  reported_design <- read_review('design')
  progress <- read_review('progress')
  reported <- read_review('precision')
  prior_checks <- read_review('checks')
  methods <- c('HW', 'OT-S', 'OT-SR', 'OT-A', 'OT-B', 'SR-uncapped')
  returns <- otr_T
  specs <- readRDS(file.path(in410, "mask_specs.rds"))
  expected_specs <- mechanism_masks()
  check('mask definitions', identical(specs, expected_specs))
  labels <- vapply(specs, function(m) m$label, character(1))
  pair_indices <- which(lengths(lapply(specs, `[[`, 'k')) == 2)
  check('design keys', nrow(design) == 162 && length(unique(design$population_id)) == 54 &&
      !anyDuplicated(design$config_id) && !anyDuplicated(design[c('population_id', 'n')]) &&
      identical(as.integer(table(design$block)), c(18L, 36L, 108L)) &&
      identical(as.integer(design$original_index),
      which(pop$design$block == 'C' | pop$design$n %in% c(15, 75))) &&
      identical(as.character(design$config_id),
      as.character(pop$design$config_id[design$original_index])) &&
      isTRUE(all.equal(design, reported_design, check.attributes = FALSE, tolerance = 1e-12)))
  check('final progress keys', nrow(progress) == 162 && !anyDuplicated(progress$config_id) &&
      setequal(progress$config_id, design$config_id))
  progress <- progress[match(design$config_id, progress$config_id),]
  write_table(data.frame(networks = sum(progress$networks), expected = 489000,
      blocks = sum(progress$networks) / 100), "run_size")
  check('archived follow-up size and stopping criteria', sum(progress$networks) == 489000 &&
      all(progress$networks %in% seq(1000, 5000, 1000)) &&
      all(progress$networks >= design$archived_reps) &&
      all(progress$precision_met | progress$networks == 5000))
  check('reported checks', nrow(prior_checks) == 20412 && all(prior_checks$pass))
  check('reported contrast keys', nrow(reported) == 11340 &&
      !anyDuplicated(reported[c('config_id', 'mask', 'T')]) &&
      setequal(reported$mask, labels[pair_indices]))
  check('population keys', nrow(mp$references) == 32400 &&
      !anyDuplicated(mp$references[c('population_id', 'site_id', 'method', 'T')]))
  check('population returns', identical(as.numeric(pop$T), returns))
  design$level <- ifelse(design$block == 'B' & design$origin == '235C', 'expanded',
      ifelse(design$block == 'B', 'original', 'not_applicable'))
  design$family <- ifelse(design$block == 'A', sub('.*_', '', design$population_id),
      ifelse(design$block == 'B', 'GEV', 'mixed'))
  meta <- design[c('config_id', 'population_id', 'block', 'centre', 'scenario', 'level', 'family', 'rotation',
      'n')]
  block_paths <- file.path(in410, 'blocks')
  expected_files <- unlist(lapply(seq_len(nrow(design)), function(i)
      sprintf('%s_%03d.rds', design$config_id[i], seq_len(progress$networks[i]/100))))
  check('complete checkpoint inventory', length(expected_files) == 4890 &&
      setequal(expected_files, list.files(block_paths, pattern = '\\.rds$')))
  stat_names <- c('n', 'error', 'mse', 'transfer', 'estimation', 'cross', 'est_error', 'est_error2')
  diag_names <- c('cv', 't3', 'cov_cv_t3', 'pi_GEV', 'pi_GNO', 'pi_PE3', 's_GEV', 's_GNO', 's_PE3',
      'A_cap', 'SR_cap', 'A_cap_amount', 'SR_cap_amount', 'local_correct', 'HW_GEV',
      'negative')
  ref_key <- expand.grid(site_id = 1:20, T = returns, method = methods, KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE)

  # 2. Independent checkpoint audit and within-configuration aggregation ------
  # For each target j, MSE_est = (sum e_est / n_j)^2 + empirical variance.
  # Variance uses denominator n_j, not n_j-1, to retain the exact identity.
  # Aggregate these components using n_j / sum(n_j), never by pooling target means first.
  # Each configuration is processed once; raw loss arrays are released after use.
  performance_list <- precision_list <- target_list <- availability_list <-
    diagnostic_list <- audit_list <- replay_list <- vector('list', nrow(design))
  for (i in seq_len(nrow(design))) {
    id <- design$config_id[i]
    R <- progress$networks[i]
    message('Checking ', id, ' (', R, ' networks)')
    d <- mp$references[mp$references$population_id == design$population_id[i],]
    ix <- match(do.call(paste, ref_key), do.call(paste, d[c('site_id', 'T', 'method')]))
    check('population reference alignment', !anyNA(ix) && !anyDuplicated(ix), id)
    d <- d[ix,]
    truth <- array(d$truth, c(20, 5, 6))
    check('positive common truth', all(is.finite(truth) & truth > 0) &&
        all(vapply(2:6, function(k) values_agree(truth[,, 1], truth[,, k]), logical(1))), id)
    tr_ref <- list(eligible = array(100*(d$q_reference-d$truth)/d$truth, c(20, 5, 6)),
        pointwise = array(100*(d$q_pointwise-d$truth)/d$truth, c(20, 5, 6)))
    bfiles <- file.path(block_paths, sprintf('%s_%03d.rds', id, seq_len(R/100)))
    blocks <- lapply(bfiles, readRDS)
    accumulated <- lapply(specs, function(m) array(0, c(20, 5, length(m$k), 8)))
    avail <- array(0, c(20, 6, 3), dimnames = list(NULL, methods, c('eligible', 'pointwise', 'W2')))
    dg_sum <- dg_n <- matrix(0, 20, 16, dimnames = list(NULL, diag_names))
    count <- matrix(0, R, length(specs))
    loss <- array(0, c(R, 5, length(specs), 2))
    worst <- matrix(0, length(specs), 5, dimnames = list(labels, c('total', 'reference', 'cross', 'bias',
        'loss')))
    # Scaled maximum residual per identity, independently of 410's checks.csv.
    residual <- function(x, y) max(abs(x-y)/pmax(1, abs(x), abs(y)), 0)
    rr_audit <- list()
    for (bi in seq_along(blocks)) {
      b <- blocks[[bi]]
      rr <- (bi-1L)*100L+seq_len(100L)
      check('checkpoint index and replicate continuity',
          as.integer(b$i) == design$original_index[i] && as.integer(b$b) == bi &&
          identical(as.integer(b$reps), rr), paste(id, bi))
      check('checkpoint dimensions', identical(dim(b$counts), c(100L, 21L)) &&
          identical(dim(b$losses), c(100L, 5L, 21L, 2L)) &&
          identical(dim(b$availability), c(20L, 6L, 3L)) &&
          identical(dim(b$diagnostic_sum), c(20L, 16L)) &&
          identical(dim(b$diagnostic_n), c(20L, 16L)) &&
          length(b$sums) == length(specs), paste(id, bi))
      stopifnot(all(is.finite(b$counts) & b$counts >= 0 & b$counts <= 20 & b$counts == floor(b$counts)),
          all(is.finite(b$losses) & b$losses >= 0),
          all(is.finite(b$availability) & b$availability >= 0 & b$availability <= 100),
          all(b$availability[,, 'eligible'] <= b$availability[,, 'pointwise']),
          all(b$availability[, -1, 'eligible'] <= b$availability[, -1, 'W2']),
          all(is.finite(b$diagnostic_sum)),
          all(b$diagnostic_n >= 0 & b$diagnostic_n <= 100 & b$diagnostic_n == floor(b$diagnostic_n)))
      count[rr,] <- b$counts
      loss[rr,,,] <- b$losses
      avail <- avail+b$availability
      dg_sum <- dg_sum+b$diagnostic_sum
      dg_n <- dg_n+b$diagnostic_n
      for (l in seq_along(specs)) {
        m <- specs[[l]]
        z <- b$sums[[l]]
        stopifnot(identical(dim(z), c(20L, 5L, as.integer(length(m$k)), 8L)),
            identical(dimnames(z)[[3]], methods[m$k]),
            identical(dimnames(z)[[4]], stat_names), all(is.finite(z)))
        for (v in seq_along(m$k)) {
          n <- z[,, v, 1]
          e <- z[,, v, 2]
          mse <- z[,, v, 3]
          tr <- z[,, v, 4]
          est <- z[,, v, 5]
          cross <- z[,, v, 6]
          se <- z[,, v, 7]
          se2 <- z[,, v, 8]
          ok <- n > 0
          r <- tr_ref[[m$type]][,, m$k[v]]
          stopifnot(all(n >= 0 & n <= 100 & n == floor(n)), all(n == n[, 1]),
              all(n == z[,, 1, 1]), all(colSums(n) == sum(b$counts[, l])),
              all(n[, 1] <= b$availability[, m$k[v], m$type]),
              all(is.finite(r[ok])), all(mse >= 0 & tr >= 0 & est >= 0 & se2 >= 0),
              all(z[,, v,][rep(!ok, 8)] == 0))
          if (length(m$k) == 1) stopifnot(all(n[, 1] == b$availability[, m$k[v], m$type]))
          # Reconstruct transfer and interaction from the reference and signed estimation sums.
          var <- se2[ok]/n[ok]-(se[ok]/n[ok])^2
          stopifnot(values_agree(mse, tr+est+cross, 1e-8), values_agree(est, se2),
              values_agree(tr[ok], n[ok]*r[ok]^2), values_agree(cross[ok], 2*r[ok]*se[ok], 1e-8),
              values_agree(e[ok], n[ok]*r[ok]+se[ok], 1e-8),
              all(var >= -1e-9*pmax(1, se2[ok]/n[ok])))
          res <- c(residual(mse, tr+est+cross), residual(tr[ok], n[ok]*r[ok]^2),
              residual(cross[ok], 2*r[ok]*se[ok]), residual(e[ok], n[ok]*r[ok]+se[ok]), 0)
          if (v <= 2) {
            stopifnot(all(b$losses[b$counts[, l] == 0,, l, v] == 0))
            ls <- colSums(b$losses[,, l, v])
            stopifnot(values_agree(colSums(mse), ls))
            res[5] <- residual(colSums(mse), ls)
          }
          worst[l,] <- pmax(worst[l,], res)
        }
        accumulated[[l]] <- accumulated[[l]]+z
      }
      # Independent replay evidence without re-generating any network:
      # first and final archived block per configuration, all their 100 replicates.
      if (bi %in% unique(c(1L, design$archived_reps[i]/100))) {
        old <- readRDS(file.path(in240, 'blocks', sprintf('%s_%03d.rds', id, bi)))
        stopifnot(identical(as.integer(old$reps), rr), as.integer(old$i) == design$original_index[i])
        for (pl in c('HW:OT-SR', 'OT-S:OT-SR')) {
          l <- match(paste0('eligible:', pl), labels)
          p <- strsplit(pl, ':', fixed = TRUE)[[1]]
          for (v in 1:2) {
            x <- old$loss[old$loss$mask == pl & old$loss$method == p[v],]
            x <- x[match(as.vector(outer(rr, returns, paste)), paste(x$rep, x$T)),]
            old_n <- matrix(x$targets, 100, 5)
            old_loss <- matrix(ifelse(x$targets > 0, x$mse*x$targets, 0), 100, 5)
            ok <- !anyNA(old_n) && all(old_n == b$counts[, l]) &&
              values_agree(old_loss, b$losses[,, l, v], 1e-8)
            check(paste('240 archived paired losses', bi, pl, p[v]), ok, id)
            rr_audit[[length(rr_audit)+1L]] <- data.frame(config_id = id, block_id = bi,
                contrast = pl, method = p[v], networks = 100, pass = ok, max_scaled_residual = residual(old_loss,
                b$losses[,, l, v]))
          }
        }
      }
    }
    check('all checkpoint identities and bounds', TRUE, id)
    audit_list[[i]] <- data.frame(config_id = id, mask = labels, worst, check.names = FALSE)
    replay_list[[i]] <- do.call(rbind, rr_audit)
    # Pooled target metrics and empirical target-conditional bias/variance.
    tt <- pp <- list()
    for (l in seq_along(specs)) {
      m <- specs[[l]]
      z <- accumulated[[l]]
      for (v in seq_along(m$k)) for (t in seq_along(returns)) {
        a <- matrix(z[, t, v,], 20, 8, dimnames = list(NULL, stat_names))
        n <- a[, 'n']
        N <- sum(n)
        known <- n > 0
        tr <- tr_ref[[m$type]][, t, m$k[v]]
        b_est <- ratio(a[, 'est_error'], n)
        b2 <- b_est^2
        variance <- ratio(a[, 'est_error2'], n)-b2
        stopifnot(all(variance[known] >= -1e-9*pmax(1, ratio(a[known, 'est_error2'], n[known]))))
        # Do not truncate small negative roundoff: preserve exact decomposition.
        metrics <- data.frame(bias = ratio(a[, 'error'], n), mse = ratio(a[, 'mse'], n),
            transfer = ratio(a[, 'transfer'], n), estimation = ratio(a[, 'estimation'], n),
            cross = ratio(a[, 'cross'], n), est_bias = b_est, est_bias2 = b2, est_variance = variance)
        tt[[length(tt)+1L]] <- data.frame(config_id = id, mask = m$label, method = methods[m$k[v]],
            T = returns[t], site_id = 1:20, targets = n, coverage = n/R, transfer_error = tr, metrics)
        # An observation has equal weight within the configuration; configurations
        # will subsequently have equal weight. Zero counts contribute no loss.
        pooled <- vapply(metrics, function(x) if (N > 0)sum(x[known]*n[known])/N else NA_real_, numeric(1))
        pp[[length(pp)+1L]] <- data.frame(config_id = id, mask = m$label, method = methods[m$k[v]],
            T = returns[t], networks_total = R, targets = N, coverage = N/(20*R),
            rmse = sqrt(pooled['mse']), as.list(pooled), row.names = NULL)
      }
    }
    targets <- do.call(rbind, tt)
    perf <- do.call(rbind, pp)
    stopifnot(values_agree(perf$mse, perf$transfer+perf$estimation+perf$cross, 1e-8),
        values_agree(perf$estimation, perf$est_bias2+perf$est_variance, 1e-8))
    target_list[[i]] <- targets
    performance_list[[i]] <- perf
    # Recompute MCSE directly from independent network scores. Center both
    # numerator and denominator jointly using the exact derivative of sqrt(S/D).
    prec <- list()
    for (l in pair_indices) for (t in seq_along(returns)) {
      n <- count[, l]
      a <- loss[, t, l, 1]
      b <- loss[, t, l, 2]
      D <- sum(n)
      A <- sqrt(ratio(sum(a), D))
      B <- sqrt(ratio(sum(b), D))
      se <- NA_real_
      if (D > 0 && A > 0 && B > 0 && R > 1) {
        score <- b/(2*B)-a/(2*A)-(B-A)*n/2
        se <- sqrt(sum((score-mean(score))^2)/(R*(R-1)))/(D/R)
      }
      prec[[length(prec)+1L]] <- data.frame(config_id = id, mask = labels[l], T = returns[t],
          networks = sum(n > 0), networks_total = R, targets = D, coverage = D/(20*R),
          rmse_first = A, rmse_second = B, delta = B-A, mcse = se,
          met = sum(n > 0) >= 1000 && is.finite(se) && se <= ifelse(returns[t] <= 100, .05, .10))
    }
    precision_list[[i]] <- do.call(rbind, prec)
    av <- as.data.frame.table(avail, responseName = 'available', stringsAsFactors = FALSE)
    names(av)[1:3] <- c('site_id', 'method', 'criterion')
    # Array first axis is the ordered site index; use explicit integer site IDs.
    av$site_id <- rep(1:20, 18)
    availability_list[[i]] <- cbind(config_id = id, networks_total = R, av)
    dg <- ratio(dg_sum, dg_n)
    diagnostic_list[[i]] <- data.frame(config_id = id, site_id = 1:20, networks_total = R,
        dg, setNames(as.data.frame(dg_n), paste0(diag_names, '_known')), check.names = FALSE)
    rm(blocks, loss, count, accumulated, tt, pp, targets)
  }
  perf <- do.call(rbind, performance_list)
  precision <- do.call(rbind, precision_list)
  audit <- do.call(rbind, audit_list)
  write_table(audit, 'checkpoint_residuals')
  write_table(do.call(rbind, replay_list), 'archived_replay_audit')
  # Reconcile with every reported precision row, including flags and coverage.
  key <- c('config_id', 'mask', 'T')
  a <- merge(precision, reported, by = key, suffixes = c('_420', '_410'))
  check('precision row reconciliation', nrow(a) == 11340 && !anyDuplicated(a[key]))
  for (v in c('networks', 'networks_total', 'targets', 'coverage', 'rmse_first', 'rmse_second', 'delta',
      'mcse'))
  check(paste('independent precision', v), values_agree(a[[paste0(v, '_420')]], a[[paste0(v,
      '_410')]], 1e-8))
  check('precision flags', identical(a$met_420, a$met_410))
  primary <- subset(precision, (grepl('^eligible:', mask) & !grepl('SR-uncapped', mask)) |
      grepl('^pointwise:.*SR-uncapped', mask))
  flags <- aggregate(met~config_id, primary, all)
  check('stopping flags', all(flags$met == progress$precision_met[match(flags$config_id,
      progress$config_id)]))
  check('approved precision count', sum(precision$met) == 11078)
  write_table(precision, 'precision')
  write_table(subset(precision, !met), 'precision_pending')
  write_table(progress, 'progress')
  write_table(design, 'design')
  write_table(checks, 'checks')
  saveRDS(target_list, file.path(in410, "target_statistics.rds"))
  rm(target_list)

  # 3. Paired comparisons and sequential decomposition ------------------------
  perf <- merge(perf, meta, by = 'config_id')
  metric_names <- c('rmse', 'bias', 'mse', 'transfer', 'estimation', 'cross', 'est_bias', 'est_bias2',
      'est_variance')
  paired <- do.call(rbind, lapply(pair_indices, function(l) {
    m <- specs[[l]]
    x <- perf[perf$mask == m$label,]
    p <- merge(x[x$method == methods[m$k[1]], c(key, metric_names)],
        x[x$method == methods[m$k[2]], c(key, metric_names)], by = key, suffixes = c('_first',
        '_second'))
    z <- merge(p, precision[precision$mask == m$label,], by = key)
    # merge duplicates RMSE columns, use checkpoint-derived values after audit.
    stopifnot(values_agree(z$rmse_first.x, z$rmse_first.y), values_agree(z$rmse_second.x,
        z$rmse_second.y))
    z$rmse_first <- z$rmse_first.x
    z$rmse_second <- z$rmse_second.x
    z[c('rmse_first.x', 'rmse_first.y', 'rmse_second.x', 'rmse_second.y')] <- NULL
    for (v in metric_names) z[[paste0('delta_', v)]] <- z[[paste0(v, '_second')]]-z[[paste0(v,
        '_first')]]
    z$first <- methods[m$k[1]]
    z$second <- methods[m$k[2]]
    z$mask_type <- m$type
    z$lower_mc <- z$delta-1.96*z$mcse
    z$upper_mc <- z$delta+1.96*z$mcse
    z$favour_second <- as.numeric(z$delta < 0)
    z$resolved_gain <- as.numeric(z$upper_mc < 0)
    z$resolved_loss <- as.numeric(z$lower_mc > 0)
    z
  }))
  check('paired decomposition', values_agree(paired$delta, paired$delta_rmse) &&
      values_agree(paired$delta_mse,
      paired$delta_transfer+paired$delta_estimation+paired$delta_cross, 1e-8) &&
      values_agree(paired$delta_estimation, paired$delta_est_bias2+paired$delta_est_variance,
      1e-8))
  paired <- merge(paired, meta, by = 'config_id')
  write_table(perf, 'performance_configuration')
  write_table(paired, 'paired_configuration')
  # Match the original confirmatory HW:OT-SR contrast to the reduced 420 design.
  # Both masks have full coverage; 240 network weighting then equals 410 target weighting.
  previous_path <- file.path(production_folder("primary"), "paired_configuration.csv")
  stopifnot(file.exists(previous_path))
  previous <- read.csv(previous_path, stringsAsFactors = FALSE)
  previous <- previous[previous$mask == 'HW:OT-SR' & previous$config_id %in% design$config_id,]
  check('250 matched contrast keys', nrow(previous) == 810 &&
      !anyDuplicated(previous[c('config_id', 'T')]) && all(previous$coverage == 1))
  now <- subset(paired, mask == 'eligible:HW:OT-SR')
  check('420 main full coverage', all(now$coverage == 1))
  cols <- c('config_id', 'T', 'rmse_first', 'rmse_second', 'delta', 'mcse', 'coverage')
  comparison <- merge(previous[cols], now[cols], by = c('config_id', 'T'), suffixes = c('_250', '_420'))
  comparison$archived_reps <- design$archived_reps[match(comparison$config_id, design$config_id)]
  comparison$final_reps <- progress$networks[match(comparison$config_id, progress$config_id)]
  comparison$delta_change <- comparison$delta_420-comparison$delta_250
  same <- comparison$archived_reps == comparison$final_reps
  check('250 unchanged replication contrasts', values_agree(comparison$delta_250[same],
      comparison$delta_420[same], 1e-8))
  write_table(comparison, 'confirmatory_comparison')
  check("matched contrast coverage", nrow(comparison) == 810)
  common <- subset(perf, mask == "common_operational")
  write_table(common, "common_configuration")
  write_tables(mechanism_tables(common, paired), review)
  write_table(mechanism_means(subset(perf, grepl('^own:', mask)), c('method', 'block', 'n', 'T'),
      c(metric_names, 'coverage')), 'own_length')
  # 5. Population-only transfer and selected-family diagnostics ----------------
  # Population reference is computed once per population, not replicated over n.
  refs <- mp$references
  pm <- unique(meta[c('population_id', 'block', 'centre', 'scenario', 'level', 'family')])
  pop_rows <- list()
  for (id in pm$population_id) {
    r <- refs[refs$population_id == id,]
    for (m in specs) {
      # Align all components by target and T.
      ds <- lapply(methods[m$k], function(k) {
        x <- r[r$method == k,]
        x[order(x$site_id, x$T),]
      })
      ok <- Reduce('&', lapply(ds, function(x) x[[m$type]]))
      for (v in seq_along(ds)) for (t in returns) {
        x <- ds[[v]]
        a <- x$T == t
        valid <- a & ok
        e <- if (m$type == 'eligible') x$transfer_relative else x$pointwise_transfer_relative
        stopifnot(all(is.finite(e[valid])))
        pop_rows[[length(pop_rows)+1L]] <- data.frame(population_id = id, mask = m$label,
            method = methods[m$k[v]], T = t, coverage = sum(valid)/sum(a),
            bias = mean_defined(e[valid]), mse = mean_defined(e[valid]^2),
            rmse = sqrt(mean_defined(e[valid]^2)))
      }
    }
  }
  pop_perf <- merge(do.call(rbind, pop_rows), pm, by = 'population_id')
  write_table(pop_perf, 'population_performance')
  write_table(mechanism_means(pop_perf, c('mask', 'method', 'block', 'T'), c('coverage', 'bias', 'mse',
      'rmse')), 'population_transfer_block')
  pop_pair <- do.call(rbind, lapply(pair_indices, function(l) {
    m <- specs[[l]]
    d <- pop_perf[pop_perf$mask == m$label,]
    a <- d[d$method == methods[m$k[1]],]
    b <- d[d$method == methods[m$k[2]],]
    z <- merge(a, b, by = c('population_id', 'mask', 'T'), suffixes = c('_first', '_second'))
    data.frame(population_id = z$population_id, mask = z$mask, T = z$T, coverage = z$coverage_first,
        delta_rmse = z$rmse_second-z$rmse_first, delta_mse = z$mse_second-z$mse_first)
  }))
  pop_pair <- merge(pop_pair, pm, by = 'population_id')
  write_table(pop_pair, 'population_contrasts')
  write_table(mechanism_means(pop_pair, c('mask', 'block', 'T'), c('coverage', 'delta_rmse',
      'delta_mse')), 'population_contrasts_block')
  # Actual fitted population L-moments from 400, not recomputed distributions.
  mom <- unique(refs[c('population_id', 'site_id', 'method', 'mean', 'cv', 't3', 't4', 'eligible',
      'W2')])
  hw <- subset(mom, method == 'HW', select = c('population_id', 'site_id', 'mean', 'cv', 't3', 't4'))
  mom <- merge(mom, hw, by = c('population_id', 'site_id'), suffixes = c('', '_hw'))
  for (v in c('mean', 'cv', 't3', 't4')) mom[[paste0('delta_', v)]] <- mom[[v]]-mom[[paste0(v, '_hw')]]
  write_table(mom, 'population_moment_differences')
  donors <- mp$donors
  write_table(as.data.frame(table(true_family = donors$true_family,
      selected_family = donors$selected_family,
      useNA = 'ifany')), 'population_family_confusion')
  write_table(as.data.frame(table(population_id = donors$population_id, true_family = donors$true_family,
      selected_family = donors$selected_family, useNA = 'ifany')),
      'population_family_confusion_by_population')
  # 410 retained target-level marginal sums, not replicate-level family labels.
  # Report mean donor shares and accuracy, and threshold-triggered cap counts,
  # not a synthetic confusion matrix or probability of at least one capped donor.
  dg <- do.call(rbind, diagnostic_list)
  write_table(dg, 'diagnostics_target')
  diag_config <- do.call(rbind, lapply(split(dg, dg$config_id), function(z) {
    v <- vapply(diag_names, function(nm) {
      n <- z[[paste0(nm, '_known')]]
      ok <- n > 0
      if (any(ok)) sum(z[[nm]][ok]*n[ok])/sum(n[ok]) else NA_real_
    }, numeric(1))
    known <- vapply(diag_names, function(nm) sum(z[[paste0(nm, '_known')]])/sum(z$networks_total),
        numeric(1))
    data.frame(config_id = z$config_id[1], as.list(v), as.list(setNames(known, paste0(diag_names,
        '_known_fraction'))))
  }))
  for (v in c('local_correct', 'A_cap', 'SR_cap', 'A_cap_amount', 'SR_cap_amount'))
  diag_config[[paste0(v, '_per_donor')]] <- diag_config[[v]]/19
  for (f in c('GEV', 'GNO', 'PE3')) diag_config[[paste0('s_minus_pi_', f)]] <- diag_config[[paste0('s_',
      f)]]-diag_config[[paste0('pi_', f)]]
  diag_config <- merge(diag_config, meta, by = 'config_id')
  write_table(diag_config, 'diagnostics_configuration')
  diag_vars <- setdiff(names(diag_config), names(meta))
  write_table(mechanism_means(diag_config, c('block', 'n'), diag_vars), 'diagnostics_length')
  write_table(mechanism_means(diag_config, c('block', 'scenario', 'level', 'n'), diag_vars),
      'diagnostics_scenario')
  write_table(mechanism_means(diag_config, c('block', 'population_id', 'n'), diag_vars),
      'diagnostics_population')
  av <- do.call(rbind, availability_list)
  av$coverage <- av$available/av$networks_total
  write_table(av, 'availability_target')
  ac <- aggregate(cbind(available, networks_total)~config_id+method+criterion, av, sum)
  ac$coverage <- ac$available/ac$networks_total
  names(ac)[names(ac) == 'networks_total'] <- 'possible_targets'
  ac <- merge(ac, meta, by = 'config_id')
  write_table(ac, 'availability_configuration')
  write_table(mechanism_means(ac, c('block', 'n', 'method', 'criterion'), 'coverage'),
      'availability_length')
  write_table(checks, "checks")
  message("Follow-up analysis complete. Tables in ", review)
})
