# Synthetic populations and networks. Source estimators.R first.
# Site order, generator parameters (lmom k = -xi) and truth come from the
# frozen design. Only theoretical moments enter population family selection.

require_check <- function(label, ok) {
  if (!isTRUE(ok)) stop(label, call. = FALSE)
}

read_population <- function(folder = "data/synthetic") {
  sites <- read.csv(file.path(folder, "sites.csv"), stringsAsFactors = FALSE)
  design <- read.csv(file.path(folder, "design.csv"), stringsAsFactors = FALSE)
  check <- require_check
  qnames <- paste0("q", otr_T)
  u <- 1 - 1 / otr_T
  populations <- unique(sites[, c('population_id', 'block', 'centre', 'scenario', 'amplitude', 'rotation',
      'origin', 'source_population')])
  check('population counts', nrow(populations) == 54 && identical(as.integer(table(populations$block)),
      c(9L, 18L, 27L)))
  check('site counts and unique keys',
      nrow(sites) == 1080 && all(table(sites$population_id) == 20) && !anyDuplicated(sites[, c('population_id',
      'site_id')]))
  check('finite generator parameters', all(is.finite(as.matrix(sites[, c('location', 'scale',
      'shape')]))) && all(sites$scale > 0) && all(sites$family %in% otr_families))
  pars <- as.matrix(sites[, c('location', 'scale', 'shape')])
  stopifnot(identical(as.integer(sites$site_id), rep(1:20, 54)),
      identical(sites$population_id, rep(populations$population_id, each = 20)),
      identical(design$config_id, sprintf("C%03d", 1:216)),
      identical(design$population_id, rep(populations$population_id, each = 4)),
      identical(as.integer(design$n), rep(c(15L, 30L, 50L, 75L), 54)),
      all(design$initial_reps == 1000), all(design$sites == 20))
  for (v in names(populations)) {
    stopifnot(identical(design[[v]], rep(populations[[v]], each = 4)))
  }
  stored <- sites[c("t4", "mean", "q_eps")]
  m <- t(vapply(seq_len(nrow(sites)), function(i) otr_fun('lmr', sites$family[i])(pars[i,], nmom = 4),
      numeric(4)))
  sites$t4 <- m[, 4]
  sites$mean <- m[, 1]
  check('population L moments', max(abs(m[, 1]-1)) < 1e-7 &&
        max(abs(m[, 2]/m[, 1]-sites$cv)) < 1e-7 &&
        max(abs(m[, 3]-sites$t3)) < 1e-7 && all(is.finite(m)))
  check('generator W2', all(sites$family != 'GEV' | sites$shape > -.5))
  q <- t(vapply(seq_len(nrow(sites)), function(i) otr_fun('qua', sites$family[i])(u, pars[i,]),
      numeric(length(u))))
  check('archived truth reproduced',
      all(is.finite(q) & q > 0) && max(abs(q-as.matrix(sites[, qnames]))) < 1e-7)
  sites$q_eps <- vapply(seq_len(nrow(sites)), function(i) otr_fun('qua', sites$family[i])(1e-10,
      pars[i,]), numeric(1))
  check('generator negative probability tolerance', all(is.finite(sites$q_eps) & sites$q_eps >= 0))
  check('truth monotonicity', all(apply(q, 1, function(x) all(diff(x) > 0))))
  for (v in names(stored)) stopifnot(max(abs(stored[[v]] - sites[[v]])) < 1e-7)
  # Population references: selection uses theoretical moments, never true family labels.
  # Observed extrema do not exist here; support compatibility is NA by design.
  refs <- vector('list', 1080L*3L)
  k <- 0L
  for (id in populations$population_id) {
    d <- sites[sites$population_id == id,]
    z <- data.frame(cv = d$cv, t3 = d$t3, t4 = d$t4, xmin = NA_real_, xmax = NA_real_)
    local <- otr_local(z)
    for (j in seq_len(nrow(d))) {
      a <- otr_estimate(z[-j,], local = local[-j], diagnostics = TRUE)
      for (method in names(a)) {
        b <- a[[method]]
        k <- k+1L
        truth <- as.numeric(unlist(d[j, qnames], use.names = FALSE))
        refs[[k]] <- data.frame(population_id = id, site_id = d$site_id[j], method = method, T = otr_T,
            truth = truth, q_reference = b$estimate, q_pointwise = b$q, eligible = b$eligible, W2 = b$W2,
            transfer = b$estimate-truth, transfer_relative = 100*(b$estimate-truth)/truth,
            lower = b$bounds[[1]], upper = b$bounds[[2]], pzero = b$pzero, pzero_status = b$pzero_status,
            selected_families = paste(vapply(b$fits, function(x) x$family, character(1)), collapse = ';'))
      }
    }
  }
  references <- do.call(rbind, refs)
  check('reference count and keys', nrow(references) == 16200 && !anyDuplicated(references[, c('population_id',
      'site_id', 'method', 'T')]))
  check('reference eligibility semantics',
      all(is.finite(references$q_reference[references$eligible])) && all(is.na(references$q_reference[!references$eligible])) && all(references$W2[references$eligible & references$method != 'HW']))
  check('population HW and OT-SR availability', all(references$eligible[references$method != 'OT-S']))
  check('homogeneous population reference agreement',
      max(abs(references$transfer[references$population_id %in% populations$population_id[populations$block == 'A']])) < 1e-4)
  stopifnot(all(references$eligible))
  performance <- do.call(rbind, lapply(split(references, list(references$population_id,
      references$method, references$T), drop = TRUE),
      function(d) data.frame(population_id = d$population_id[1], method = d$method[1], T = d$T[1],
      availability = mean(d$eligible), bias_relative = mean(d$transfer_relative, na.rm = TRUE),
      rmse_relative = sqrt(mean(d$transfer_relative^2, na.rm = TRUE)), rmse_unit = sqrt(mean(d$transfer^2,
      na.rm = TRUE)))))
  list(sites = sites, populations = populations, design = design, T = otr_T,
      references = references, population_performance = performance)
}

followup_design <- function(design, progress) {
  check <- require_check
  stopifnot(!anyDuplicated(progress$config_id))
  check('completed confirmatory run', nrow(progress) == 216 && setequal(progress$config_id,
      design$config_id) && all(progress$networks %in% seq(1000, 5000,
      1000)) && all(progress$precision_met | progress$networks == 5000))
  selected <- which(design$block == 'C' | design$n %in% c(15, 75))
  mechanism_design <- cbind(original_index = selected, design[selected,])
  mechanism_design$archived_reps <- progress$networks[match(mechanism_design$config_id,
      progress$config_id)]
  check('mechanism design', nrow(mechanism_design) == 162 && identical(as.integer(table(mechanism_design$block)),
      c(18L, 36L, 108L)))
  mechanism_design
}

# Preserve leave-one-out donor diagnostics for the control comparisons.
mechanism_population <- function(pop, progress) {
  check <- require_check
  eq <- function(a, b, tol = 1e-8) isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE))
  md <- followup_design(pop$design, progress)
  rows <- list()
  donors <- list()
  h <- 0L
  k <- 0L
  qnames <- paste0('q', otr_T)
  for (id in pop$populations$population_id) {
    d <- pop$sites[pop$sites$population_id == id,]
    d <- d[order(d$site_id),]
    z <- data.frame(cv = d$cv, t3 = d$t3, t4 = d$t4, xmin = NA_real_, xmax = NA_real_)
    local <- otr_local(z)
    for (j in seq_len(nrow(d))) {
      zz <- z[-j,]
      ll <- local[-j]
      w <- rep(1/nrow(zz), nrow(zz))
      cv <- sum(w*zz$cv)
      t3 <- sum(w*zz$t3)
      fam <- vapply(ll, function(f) f$family, character(1))
      fits <- otr_mechanism(zz, local = ll)
      truth <- as.numeric(unlist(d[j, qnames], use.names = FALSE))
      for (m in names(fits)) {
        b <- fits[[m]]
        lm <- otr_aggregate_moments(b)
        h <- h+1L
        rows[[h]] <- data.frame(population_id = id, site_id = d$site_id[j], method = m, T = otr_T,
            truth = truth, q_reference = b$estimate, q_pointwise = b$q, eligible = b$eligible, W2 = b$W2,
            pointwise = b$pointwise,
            transfer = b$estimate-truth, transfer_relative = 100*(b$estimate-truth)/truth,
            pointwise_transfer_relative = 100*(b$q-truth)/truth,
            lower = b$bounds[[1]], upper = b$bounds[[2]], pzero = b$pzero, pzero_status = b$pzero_status,
            mean = lm[[1]], cv = lm[[2]], t3 = lm[[3]], t4 = lm[[4]],
            selected_families = paste(vapply(b$fits, function(f) f$family, character(1)), collapse = ';'))
      }
      k <- k+1L
      donors[[k]] <- data.frame(population_id = id, target = d$site_id[j], donor = d$site_id[-j],
          true_family = d$family[-j], selected_family = fam, w = w, cv = zz$cv, t3 = zz$t3, t4 = zz$t4,
          regional_cv = cv, regional_t3 = t3, cov_cv_t3 = sum(w*(zz$cv-cv)*(zz$t3-t3)),
          effective_weight = w*zz$cv/cv, shrunk_t3 = (1-otr_shrinkage)*zz$t3+otr_shrinkage*t3,
          A_cap = fam == 'GEV' & t3 > otr_g(otr_xi_max), B_cap = fam == 'GEV' & t3 > otr_g(otr_xi_max),
          SR_cap = fam == 'GEV' & ((1-otr_shrinkage)*zz$t3+otr_shrinkage*t3) > otr_g(otr_xi_max),
          A_cap_amount = ifelse(fam == 'GEV', pmax(0, t3-otr_g(otr_xi_max)), 0),
          SR_cap_amount = ifelse(fam == 'GEV', pmax(0,
          (1-otr_shrinkage)*zz$t3+otr_shrinkage*t3-otr_g(otr_xi_max)), 0))
    }
  }
  references <- do.call(rbind, rows)
  donor_details <- do.call(rbind, donors)
  check('population keys', nrow(references) == 32400 && !anyDuplicated(references[c('population_id', 'site_id',
      'method', 'T')]))
  keys <- c('population_id', 'site_id', 'method', 'T')
  compare <- merge(pop$references, references, by = keys, suffixes = c('.old', '.new'))
  check('original population references reproduced', nrow(compare) == 16200 && eq(compare$q_reference.old,
      compare$q_reference.new, 1e-10) && eq(compare$q_pointwise.old, compare$q_pointwise.new,
      1e-10) && identical(compare$eligible.old, compare$eligible.new))
  # Availability is an outcome, not a condition for accepting the analysis.
  check('eligibility semantics', all(is.finite(references$q_reference[references$eligible])) && all(is.na(references$q_reference[!references$eligible])))
  check('population mean preserved for valid fits',
      all(abs(references$mean[is.finite(references$mean)]-1) < 1e-6))
  mm <- unique(references[c('population_id', 'site_id', 'method', 'cv')])
  base <- mm[mm$method == 'HW', c('population_id', 'site_id', 'cv')]
  mm <- merge(mm, base, by = c('population_id', 'site_id'), suffixes = c('', '_hw'))
  check('population L-CV preserved', all(abs(mm$cv-mm$cv_hw) < 1e-6, na.rm = TRUE))
  list(design = md, references = references, donors = donor_details)
}

mechanism_masks <- function() {
  methods <- c("HW", "OT-S", "OT-SR", "OT-A", "OT-B", "SR-uncapped")
  pairs <- list(c('HW', 'OT-A'), c('OT-A', 'OT-B'), c('OT-B', 'OT-SR'), c('OT-S', 'OT-SR'), c('HW',
      'OT-SR'), c('OT-S', 'SR-uncapped'), c('SR-uncapped', 'OT-SR'))
  mask_specs <- c(lapply(seq_along(methods), function(k) list(label = paste0('own:', methods[k]), k = k,
      type = if (k == 6)'pointwise' else 'eligible')), unlist(lapply(pairs, function(p) lapply(c('eligible',
      'pointwise'), function(t) list(label = paste(c(t, p), collapse = ':'), k = match(p, methods), type = t))),
      recursive = FALSE))
  # Common four-method mask is supplementary, not the primary comparison.
  mask_specs <- c(mask_specs, list(list(label = 'common_operational', k = c(1, 3, 4, 5), type = 'eligible')))
  mask_specs
}

reference_arrays <- function(mp) {
  md <- mp$design
  methods <- c("HW", "OT-S", "OT-SR", "OT-A", "OT-B", "SR-uncapped")
  # Population arrays follow the original target, return period and method order.
  refs <- lapply(unique(md$population_id), function(id) {
    d <- mp$references[mp$references$population_id == id,]
    key <- expand.grid(site_id = 1:20, T = otr_T, method = methods, KEEP.OUT.ATTRS = FALSE)
    ix <- match(do.call(paste, key), do.call(paste, d[c('site_id', 'T', 'method')]))
    stopifnot(!anyNA(ix), !anyDuplicated(ix))
    lapply(d[ix, c('truth', 'q_reference', 'q_pointwise')], array, dim = c(20, 5, 6))
  })
  names(refs) <- unique(md$population_id)
  refs
}

# The offset is exclusive to primary smoke runs. The follow-up always
# uses the original design index and the production stream.
make_network <- function(pop, i, r, primary_smoke = FALSE) {
  design <- pop$design
  stopifnot(i %in% 1:216, r %in% 1:5000)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  offset <- if (primary_smoke) 2000000L else 0L
  set.seed(240000000L + 5000L * (i - 1L) + r + offset)
  d <- pop$sites[pop$sites$population_id == design$population_id[i],]
  d <- d[order(d$site_id),]
  x <- lapply(seq_len(20), function(j) otr_fun('qua', d$family[j])(runif(design$n[i]),
      as.numeric(unlist(d[j, c('location', 'scale', 'shape')], use.names = FALSE))))
  list(z = otr_prepare(x), negative = sum(vapply(x, function(a) sum(a <= 0), integer(1))))
}
# Statistics per network, with explicit common target masks for paired comparisons.
network <- function(pop, i, r, primary_smoke = FALSE, cache = TRUE) {
  design <- pop$design
  methods <- c("HW", "OT-S", "OT-SR")
  s <- make_network(pop, i, r, primary_smoke)
  z <- s$z
  local <- if (cache) otr_local(z) else NULL
  ref <- pop$references[pop$references$population_id == design$population_id[i],]
  q <- est <- tr <- truth <- array(NA_real_, c(20, 5, 3))
  eligible <- point <- matrix(FALSE, 20, 3)
  diag <- array(NA_real_, c(20, 3, 12), dimnames = list(NULL, methods, c('W2', 'min_ok', 'max_ok', 'local_min',
      'local_max', 'pzero', 'p_failure', 'p_bound', 'p_gt_1e10', 'p_gt_1e6', 'p_gt_1e4', 'p_gt_1e2')))
  fam <- matrix(0, 3, 3, dimnames = list(methods, otr_families))
  for (j in 1:20) {
    a <- otr_estimate(z[-j,], local = if (cache) local[-j] else NULL, diagnostics = TRUE)
    for (k in 1:3) {
      b <- a[[methods[k]]]
      d <- ref[ref$site_id == j & ref$method == methods[k],]
      d <- d[match(otr_T, d$T),]
      q[j,, k] <- b$q
      est[j,, k] <- b$estimate
      truth[j,, k] <- d$truth
      tr[j,, k] <- d$transfer
      eligible[j, k] <- b$eligible
      point[j, k] <- b$pointwise
      p <- b$pzero
      status <- b$pzero_status
      # Bounds are not exact probabilities. Threshold classification only if implied.
      gt <- function(t) {
        if (!is.finite(p)) return(NA_real_)
        if ((status == "upper_bound" && p > t) || (status == "lower_bound" && p <= t)) {
          return(NA_real_)
        }
        as.numeric(p > t)
      }
      diag[j, k,] <- c(b$W2, b$regional_min_ok, b$regional_max_ok, b$local_min_fraction,
          b$local_max_fraction, p, !is.finite(p), status %in% c('upper_bound', 'lower_bound'),
          vapply(c(1e-10, 1e-6, 1e-4, 1e-2), gt, numeric(1)))
      fam[k,] <- fam[k,]+as.numeric(table(factor(vapply(b$fits, function(f) f$family, character(1)),
          levels = otr_families)))
    }
  }
  # Keep network means, not target records. Each row corresponds to one T/method/mask.
  rows <- list()
  h <- 0L
  add <- function(mask, k, label, values) {
    for (t in 1:5) {
      d <- values[mask, t, k]-truth[mask, t, k]
      a <- tr[mask, t, k]
      b <- d-a
      scale <- 100/truth[mask, t, k]
      v <- function(x) if (length(x)) mean(x) else NA_real_
      h <<- h+1L
      rows[[h]] <<- data.frame(rep = r, mask = label, method = methods[k], T = otr_T[t], targets = sum(mask),
          bias = v(d*scale), mse = v((d*scale)^2), unit_bias = v(d), unit_mse = v(d^2), transfer = v((a*scale)^2),
          estimation = v((b*scale)^2), cross = v(2*a*b*scale^2), unit_transfer = v(a^2),
          unit_estimation = v(b^2), unit_cross = v(2*a*b))
    }
  }
  for (k in 1:3) {
    add(eligible[, k], k, 'own', est)
    add(point[, k], k, 'pointwise', q)
  }
  for (pair in list(c(1, 3), c(1, 2), c(2, 3))) {
    mask <- eligible[, pair[1]] & eligible[, pair[2]]
    label <- paste(methods[pair], collapse = ':')
    for (k in pair) add(mask, k, label, est)
  }
  ds <- do.call(rbind, lapply(1:3, function(k) {
    a <- diag[, k,]
    data.frame(rep = r, method = methods[k], eligible = sum(eligible[, k]), pointwise = sum(point[, k]),
        negative = s$negative,
        as.list(setNames(colSums(a, na.rm = TRUE), paste0(colnames(a), '_sum'))),
        as.list(setNames(colSums(!is.na(a)), paste0(colnames(a), '_n'))), as.list(setNames(fam[k,],
        paste0('selected_', otr_families))))
  }))
  list(loss = do.call(rbind, rows), diagnostics = ds)
}

# In the primary analysis, each network with coverage contributes equally.
contrast <- function(d, label) {
  pair <- strsplit(label, ':', fixed = TRUE)[[1]]
  do.call(rbind, lapply(otr_T, function(t) {
    a <- d[d$mask == label & d$method == pair[1] & d$T == t,]
    b <- d[d$mask == label & d$method == pair[2] & d$T == t,]
    stopifnot(identical(a$rep, b$rep), identical(a$targets, b$targets))
    ok <- is.finite(a$mse) & is.finite(b$mse)
    x <- a$mse[ok]
    y <- b$mse[ok]
    A <- sqrt(mean(x))
    B <- sqrt(mean(y))
    N <- length(x)
    se <- if (N >= 2 && A > 0 && B > 0) sd(y/(2*B)-x/(2*A))/sqrt(N) else NA_real_
    data.frame(mask = label, T = t, networks = N, coverage = sum(a$targets)/(20*nrow(a)), rmse_first = A,
        rmse_second = B, delta = B-A, mcse = se)
  }))
}
summary_config <- function(design, i, a) {
  d <- a$loss
  g <- split(d, list(d$mask, d$method, d$T), drop = TRUE)
  perf <- do.call(rbind, lapply(g, function(x) {
    v <- colMeans(x[, c('bias', 'mse', 'unit_bias', 'unit_mse', 'transfer', 'estimation', 'cross', 'unit_transfer',
        'unit_estimation', 'unit_cross')], na.rm = TRUE)
    data.frame(mask = x$mask[1], method = x$method[1], T = x$T[1], networks = sum(x$targets > 0),
        coverage = sum(x$targets)/(20*nrow(x)), rmse_relative = sqrt(v['mse']),
        rmse_unit = sqrt(v['unit_mse']), as.list(v), row.names = NULL)
  }))
  con <- do.call(rbind, lapply(c('HW:OT-SR', 'HW:OT-S', 'OT-S:OT-SR'), function(l) contrast(d, l)))
  dg <- do.call(rbind, lapply(split(a$diagnostics, a$diagnostics$method),
      function(x) data.frame(method = x$method[1], as.list(colSums(x[, setdiff(names(x), c('rep',
      'method')), drop = FALSE])), row.names = NULL)))
  main <- con[con$mask == 'HW:OT-SR',]
  met <- all(main$networks >= 1000 & is.finite(main$mcse) & main$mcse <= ifelse(main$T <= 100, .05, .10))
  list(performance = cbind(config_id = design$config_id[i], perf),
      contrasts = cbind(config_id = design$config_id[i], con),
      diagnostics = cbind(config_id = design$config_id[i], dg),
      progress = data.frame(config_id = design$config_id[i], networks = a$n, seconds = a$seconds,
      precision_met = met))
}

# Follow-up analysis. Keep target-level sums and network-level paired losses.
network410 <- function(pop, i, r) {
  methods <- c("HW", "OT-S", "OT-SR", "OT-A", "OT-B", "SR-uncapped")
  design <- pop$design
  s <- make_network(pop, i, r)
  z <- s$z
  local <- otr_local(z)
  q <- array(NA_real_, c(20, 5, 6))
  eligible <- point <- w2 <- matrix(FALSE, 20, 6)
  diag <- matrix(NA_real_, 20, 16)
  colnames(diag) <- c('cv', 't3', 'cov_cv_t3', 'pi_GEV', 'pi_GNO', 'pi_PE3', 's_GEV', 's_GNO', 's_PE3',
      'A_cap', 'SR_cap', 'A_cap_amount', 'SR_cap_amount', 'local_correct', 'HW_GEV', 'negative')
  true <- pop$sites[pop$sites$population_id == design$population_id[i],]
  true <- true[order(true$site_id),]
  for (j in 1:20) {
    zz <- z[-j,]
    ll <- local[-j]
    a <- otr_mechanism(zz, local = ll, diagnostics = FALSE)
    for (k in seq_along(methods)) {
      b <- a[[methods[k]]]
      q[j,, k] <- b$q
      eligible[j, k] <- b$eligible
      point[j, k] <- b$pointwise
      w2[j, k] <- b$W2
    }
    f <- vapply(ll, function(x) x$family, character(1))
    cv <- mean(zz$cv)
    t3 <- mean(zz$t3)
    shrunk <- (1-otr_shrinkage)*zz$t3+otr_shrinkage*t3
    pi <- vapply(otr_families, function(g) mean(f == g), numeric(1))
    sw <- vapply(otr_families, function(g) sum(zz$cv[f == g])/sum(zz$cv), numeric(1))
    cap_a <- ifelse(f == 'GEV', pmax(0, t3-otr_g(otr_xi_max)), 0)
    cap_sr <- ifelse(f == 'GEV', pmax(0, shrunk-otr_g(otr_xi_max)), 0)
    diag[j,] <- c(cv, t3, mean((zz$cv-cv)*(zz$t3-t3)), pi, sw, sum(cap_a > 0), sum(cap_sr > 0),
        sum(cap_a), sum(cap_sr), sum(f == true$family[-j]), a$HW$fits[[1]]$family == 'GEV', s$negative)
  }
  list(q = q, eligible = eligible, point = point, w2 = w2, diag = diag)
}

mechanism_block <- function(job, i, b, rr) {
  methods <- c("HW", "OT-S", "OT-SR", "OT-A", "OT-B", "SR-uncapped")
  size <- length(rr)
  mask_specs <- job$masks
  ref <- job$refs[[job$pop$design$population_id[i]]]
  tm <- proc.time()[3]
  # Arrays indexed by target, T, method within mask, statistic.
  sums <- lapply(mask_specs, function(m) array(0, c(20, 5, length(m$k), 8), dimnames = list(NULL, NULL,
      methods[m$k], c('n', 'error', 'mse', 'transfer', 'estimation', 'cross', 'est_error',
      'est_error2'))))
  losses <- array(0, c(size, 5, length(mask_specs), 2))
  counts <- array(0L, c(size, length(mask_specs)))
  availability <- array(0L, c(20, 6, 3), dimnames = list(NULL, methods, c('eligible', 'pointwise',
      'W2')))
  dg_sum <- dg_n <- matrix(0, 20, 16)
  for (h in seq_along(rr)) {
    a <- network410(job$pop, i, rr[h])
    availability <- availability+array(c(a$eligible, a$point, a$w2), dim(availability))
    dg_sum <- dg_sum+replace(a$diag, !is.finite(a$diag), 0)
    dg_n <- dg_n+is.finite(a$diag)
    for (l in seq_along(mask_specs)) {
      m <- mask_specs[[l]]
      valid <- if (m$type == 'eligible') a$eligible else a$point
      ok <- apply(valid[, m$k, drop = FALSE], 1, all)
      counts[h, l] <- sum(ok)
      if (!any(ok)) next
      for (v in seq_along(m$k)) {
        k <- m$k[v]
        truth <- ref$truth[,, k]
        q0 <- if (m$type == 'eligible') ref$q_reference[,, k] else ref$q_pointwise[,, k]
        e <- 100*(a$q[,, k]-truth)/truth
        tr <- 100*(q0-truth)/truth
        es <- e-tr
        stopifnot(all(is.finite(e[ok,])), all(is.finite(es[ok,])))
        vals <- list(matrix(1, 20, 5), e, e^2, tr^2, es^2, 2*tr*es, es, es^2)
        for (g in seq_along(vals)) sums[[l]][ok,, v, g] <- sums[[l]][ok,, v, g]+vals[[g]][ok,]
        if (v <= 2) losses[h,, l, v] <- colSums(e[ok,, drop = FALSE]^2)
      }
    }
  }
  result <- list(i = i, b = b, reps = rr, sums = sums, losses = losses, counts = counts,
      availability = availability, diagnostic_sum = dg_sum, diagnostic_n = dg_n,
      seconds = unname(proc.time()[3]-tm))
  checks <- check_block(result, mask_specs)
  if (!all(checks$pass)) {
    print(checks[!checks$pass,])
    stop('Checkpoint decomposition failed')
  }
  result
}

# Ratio-of-sums RMSE; independent networks are the sampling units.
# Zero-coverage networks contribute zero numerator and denominator.
paired_precision <- function(x, y, count) {
  N <- length(count)
  D <- sum(count)
  stopifnot(length(x) == N, length(y) == N, all(is.finite(x)), all(is.finite(y)),
      all(count >= 0 & count <= 20), all(x >= 0 & y >= 0),
      all(x[count == 0] == 0), all(y[count == 0] == 0))
  if (D == 0) return(c(A = NA_real_, B = NA_real_, se = NA_real_))
  A <- sqrt(sum(x)/D)
  B <- sqrt(sum(y)/D)
  # At zero RMSE the square-root delta method is nonregular.
  se <- NA_real_
  if (N >= 2 && A > 0 && B > 0) {
    influence <- ((y-B^2*count)/(2*B)-(x-A^2*count)/(2*A))/mean(count)
    se <- sd(influence)/sqrt(N)
  }
  c(A = A, B = B, se = se)
}
# Check accumulated identities at target level and reconcile paired losses.
check_block <- function(b, mask_specs) {
  rows <- list()
  add <- function(mask, test, residual, scale = 1) {
    error <- max(abs(residual), 0)
    tolerance <- 1e-9*max(abs(scale), 1)
    rows[[length(rows)+1L]] <<- data.frame(mask = mask, test = test,
        max_error = error, tolerance = tolerance,
        pass = is.finite(error) && error <= tolerance)
  }
  for (l in seq_along(mask_specs)) {
    m <- mask_specs[[l]]
    z <- b$sums[[l]]
    n <- z[,,, 1, drop = FALSE]
    total <- z[,,, 3, drop = FALSE]
    tr <- z[,,, 4, drop = FALSE]
    es <- z[,,, 5, drop = FALSE]
    cross <- z[,,, 6, drop = FALSE]
    first <- z[,,, 7, drop = FALSE]
    second <- z[,,, 8, drop = FALSE]
    add(m$label, 'total_decomposition', total-tr-es-cross, total)
    add(m$label, 'estimation_second_moment', es-second, es)
    ok <- n > 0
    bias2 <- (first[ok]/n[ok])^2
    variance <- second[ok]/n[ok]-bias2
    add(m$label, 'nonnegative_variance', pmin(variance, 0), second[ok]/n[ok])
    add(m$label, 'zero_count_sums', z[rep(!ok, 8)], 0)
    for (v in seq_along(m$k)) {
      add(m$label, 'target_counts', colSums(z[,, v, 1])-sum(b$counts[, l]))
      if (v <= 2) add(m$label, 'paired_loss_reconciliation',
          colSums(z[,, v, 3])-colSums(b$losses[,, l, v]), colSums(z[,, v, 3]))
    }
  }
  do.call(rbind, rows)
}

mechanism_precision <- function(design, i, a, mask_specs) {
  rr <- unlist(lapply(a, `[[`, "reps"))
  rows <- list()
  h <- 0L
  for (l in which(vapply(mask_specs, function(m) length(m$k) == 2,
      logical(1)))) for (t in seq_along(otr_T)) {
    x <- unlist(lapply(a, function(b) b$losses[, t, l, 1]))
    y <- unlist(lapply(a, function(b) b$losses[, t, l, 2]))
    count <- unlist(lapply(a, function(b) b$counts[, l]))
    N <- sum(count > 0)
    pp <- paired_precision(x, y, count)
    A <- unname(pp['A'])
    B <- unname(pp['B'])
    se <- unname(pp['se'])
    h <- h+1L
    rows[[h]] <- data.frame(config_id = design$config_id[i], mask = mask_specs[[l]]$label, T = otr_T[t],
        networks = N, networks_total = length(rr), targets = sum(count),
        coverage = sum(count)/(20*length(rr)), rmse_first = A, rmse_second = B, delta = B-A, mcse = se,
        met = N >= 1000 && is.finite(se) && se <= ifelse(otr_T[t] <= 100, .05, .10))
  }
  p <- do.call(rbind, rows)
  primary <- p[grepl('^eligible:', p$mask) & !grepl('SR-uncapped', p$mask) | grepl('^pointwise:.*SR-uncapped',
      p$mask),]
  checks <- do.call(rbind, lapply(a, function(b) {
    z <- check_block(b, mask_specs)
    z$block <- b$b
    z
  }))
  # Compact review: worst residual/tolerance ratio and all-block status.
  checks$ratio <- checks$max_error/checks$tolerance
  checks <- do.call(rbind, lapply(split(checks, list(checks$mask, checks$test), drop = TRUE),
      function(z) {
    w <- z[which.max(z$ratio),, drop = FALSE]
    w$pass <- all(z$pass)
    w
  }))
  checks$config_id <- design$config_id[i]
  list(checks = checks, precision = p, progress = data.frame(config_id = design$config_id[i],
      networks = length(rr), precision_met = all(primary$met), seconds = sum(vapply(a, `[[`, numeric(1),
      'seconds'))))
}

primary_summary <- function(design, i, a) {
  reps <- unlist(lapply(a, `[[`, "reps"))
  loss <- do.call(rbind, lapply(a, `[[`, "loss"))
  diagnostics <- do.call(rbind, lapply(a, `[[`, "diagnostics"))
  stopifnot(nrow(loss) == 60 * length(reps), nrow(diagnostics) == 3 * length(reps),
      identical(as.integer(loss$rep), rep(as.integer(reps), each = 60)),
      identical(as.integer(diagnostics$rep), rep(as.integer(reps), each = 3)))
  summary_config(design, i, list(n = length(reps), loss = loss, diagnostics = diagnostics,
      seconds = sum(vapply(a, `[[`, numeric(1), "seconds"))))
}

# Work directories and signatures are specific to this implementation.
# Initial and extend share production blocks. Smoke never does.
work_path <- function(stage, smoke = FALSE) {
  file.path("output/work", stage, if (smoke) "smoke" else "production")
}

file_ids <- function(paths) {
  if (!all(file.exists(paths))) stop("Missing required files: ", paste(paths[!file.exists(paths)], collapse = ", "))
  ids <- tools::md5sum(paths)
  if (!length(ids) || anyNA(ids)) stop("Missing or unreadable input or source file")
  ids
}

run_signature <- function(stage, smoke) {
  paths <- c("data/synthetic/sites.csv", "data/synthetic/design.csv",
      "R/estimators.R", "R/simulation.R", "R/summaries.R", "scripts/run_primary.R")
  if (stage == "mechanisms") {
    paths <- c(paths, "scripts/run_mechanisms.R", file.path(work_path("primary"), "complete.rds"))
  }
  list(stage = stage, smoke = smoke, md5 = file_ids(paths),
      R = R.version.string, lmom = as.character(utils::packageVersion("lmom")),
      periods = otr_T, shrinkage = otr_shrinkage, cap = otr_xi_max,
      block_size = if (smoke) 2L else 100L, limit = 5000L)
}

save_once <- function(x, path) {
  tmp <- tempfile("pending-", tmpdir = dirname(path))
  saveRDS(x, tmp)
  if (file.exists(path) || !file.rename(tmp, path)) stop("Cannot commit ", path)
}

write_tables <- function(tables, folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(folder, paste0(name, ".csv")),
        row.names = FALSE, fileEncoding = "UTF-8")
  }
}

block_path <- function(folder, id, b) {
  file.path(folder, "blocks", sprintf("%s_%03d.rds", id, b))
}

# Reject missing, out-of-order, unrecognised and excess checkpoints.
block_counts <- function(folder, ids, smoke) {
  paths <- list.files(file.path(folder, "blocks"), pattern = "\\.rds$")
  counts <- tabulate(match(sub("_.*", "", paths), ids), nbins = length(ids))
  stopifnot(all(counts <= (if (smoke) 2L else 50L)))
  expected <- unlist(lapply(seq_along(ids), function(j) {
    if (counts[j]) basename(block_path(folder, ids[j], seq_len(counts[j])))
  }))
  if (length(paths) != length(expected) || !all(paths %in% expected)) {
    stop("Unexpected block name or gap in checkpoint sequence")
  }
  counts
}

# Seal a complete production only after all checks and summaries have succeeded.
production_folder <- function(stage) {
  if (stage == "primary") return("output/recomputed/primary")
  "output/recomputed/mechanisms/simulation"
}

production_files <- function(stage) {
  extras <- if (stage == "primary") {
    c("paired_configuration.csv", "progress.csv", "checks.csv")
  } else c("design.csv", "precision.csv", "progress.csv", "checks.csv")
  c(file.path(work_path(stage), if (stage == "primary") "population.rds" else
      c("mechanism_population.rds", "mask_specs.rds")),
      file.path(production_folder(stage), extras))
}

verify_production <- function(stage) {
  folder <- work_path(stage)
  if (dir.exists(file.path(folder, "lock"))) stop("Production is still locked")
  if (!file.exists(file.path(folder, "complete.rds"))) stop("Incomplete production: ", stage)
  signature <- run_signature(stage, FALSE)
  seal <- readRDS(file.path(folder, "complete.rds"))
  stopifnot(identical(readRDS(file.path(folder, "manifest.rds")), signature),
      identical(seal$signature, signature),
      identical(seal$products, file_ids(production_files(stage))))
  p <- read.csv(file.path(production_folder(stage), "progress.csv"))
  stopifnot(!anyDuplicated(p$config_id), all(p$networks %in% seq(1000, 5000, 1000)),
      all(p$precision_met | p$networks == 5000),
      all(block_counts(folder, p$config_id, FALSE) * 100 == p$networks))
  p
}

replay_primary <- function(pop, folder) {
  design <- pop$design
  eq <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-10, check.attributes = FALSE))
  ids <- vapply(c("A", "B", "C"), function(b) which(design$block == b)[1], integer(1))
  do.call(rbind, lapply(ids, function(i) {
    saved <- readRDS(block_path(folder, design$config_id[i], 1L))
    stopifnot(saved$i == i, saved$b == 1, saved$reps[1] == 1)
    current <- network(pop, i, 1L)
    for (v in c("loss", "diagnostics")) {
      stopifnot(eq(current[[v]], saved[[v]][saved[[v]]$rep == 1, ]))
    }
    data.frame(config_id = design$config_id[i], rep = 1, loss_ok = TRUE, diagnostics_ok = TRUE)
  }))
}

simulate_block <- function(task, job) {
  i <- task[1]
  b <- task[2]
  size <- if (job$smoke) 2L else 100L
  rr <- (b - 1L) * size + seq_len(size)
  if (job$stage == "primary") {
    start <- proc.time()[3]
    draws <- lapply(rr, function(r) network(job$pop, i, r, job$smoke))
    result <- list(i = i, b = b, reps = rr,
        loss = do.call(rbind, lapply(draws, `[[`, "loss")),
        diagnostics = do.call(rbind, lapply(draws, `[[`, "diagnostics")),
        seconds = unname(proc.time()[3] - start))
  } else {
    result <- mechanism_block(job, i, b, rr)
  }
  save_once(result, block_path(job$folder, job$pop$design$config_id[i], b))
  invisible(NULL)
}

read_blocks <- function(job, i, count) {
  design <- job$pop$design
  size <- if (job$smoke) 2L else 100L
  a <- lapply(seq_len(count), function(b) {
    z <- readRDS(block_path(job$folder, design$config_id[i], b))
    stopifnot(z$i == i, z$b == b, length(z$reps) == size,
              all(z$reps == (b - 1L) * size + seq_len(size)))
    z
  })
  if (job$stage == "primary") return(primary_summary(design, i, a))
  x <- mechanism_precision(design, i, a, job$masks)
  stopifnot(all(x$checks$pass))
  x
}

# Resume only at a contiguous boundary. Precision is evaluated per independent
# network, at multiples of 1,000 after the initial allocation for that design.
run_blocks <- function(job, ids, initial, mode, workers, hours, started) {
  design <- job$pop$design
  count <- block_counts(job$folder, design$config_id[ids], job$smoke)
  if (mode == "extend" && any(count * 100 < initial)) stop("Finish initial mode first")
  cl <- NULL
  if (workers == 2L) {
    cl <- parallel::makeCluster(2L)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, {
      source("R/estimators.R")
      source("R/simulation.R")
      worker_block <- function(task) simulate_block(task, job)
      NULL
    })
    parallel::clusterExport(cl, "job", envir = environment())
  }
  if (job$smoke && job$stage == "primary") {
    a <- network(job$pop, ids[3], 1L, TRUE)
    b <- network(job$pop, ids[3], 1L, TRUE, cache = FALSE)
    stopifnot(isTRUE(all.equal(a, b, tolerance = 1e-10)))
    if (!is.null(cl)) {
      other <- parallel::clusterEvalQ(cl, network(job$pop, 1L, 1L, TRUE))
      ref <- network(job$pop, 1L, 1L, TRUE)
      stopifnot(all(vapply(other, identical, logical(1), y = ref)))
    }
  }
  rows <- vector("list", length(ids))
  for (j in seq_along(ids)) {
    i <- ids[j]
    repeat {
      if (job$smoke) {
        target <- 2L
      } else {
        n <- 100L * count[j]
        target <- initial[j] / 100
        if (mode == "extend" && n >= initial[j] && n < 5000L) {
          if (n %% 1000 == 0) {
            rows[[j]] <- read_blocks(job, i, count[j])
            if (rows[[j]]$progress$precision_met) break
          }
          target <- min(50, 10 * (floor(n / 1000) + 1))
        }
      }
      if (count[j] >= target) break
      if (as.numeric(difftime(Sys.time(), started, units = "hours")) >= hours) {
        saved <- data.frame(config_id = design$config_id[ids], blocks = count,
                            networks = count * (if (job$smoke) 2L else 100L))
        write_tables(list(at_timeout = saved), file.path(job$folder, "review"))
        message("Time budget reached. Resume in the same mode.")
        return(NULL)
      }
      bb <- seq.int(count[j] + 1, min(target, count[j] + workers))
      tasks <- lapply(bb, function(b) c(i, as.integer(b)))
      if (is.null(cl)) lapply(tasks, simulate_block, job = job) else
        parallel::clusterApply(cl, tasks, "worker_block")
      count[j] <- max(bb)
      rows[j] <- list(NULL)
      message(design$config_id[i], " saved through block ", count[j])
    }
    if (is.null(rows[[j]])) rows[[j]] <- read_blocks(job, i, count[j])
  }
  if (job$smoke && job$stage == "primary") {
    first <- readRDS(block_path(job$folder, design$config_id[ids[1]], 1))
    d <- first$loss
    stopifnot(isTRUE(all.equal(d[d$rep == 1, ], network(job$pop, ids[1], 1L, TRUE)$loss,
        check.attributes = FALSE)),
        all(abs(d$mse - d$transfer - d$estimation - d$cross) < 1e-7, na.rm = TRUE))
  }
  lapply(setNames(names(rows[[1]]), names(rows[[1]])), function(v) {
    do.call(rbind, lapply(rows, `[[`, v))
  })
}

run_experiment <- function(stage, mode, workers, hours) {
  started <- Sys.time()
  stopifnot(stage %in% c("primary", "mechanisms"), mode %in% c("smoke", "initial", "extend"),
      workers %in% 1:2, is.finite(hours), hours > 0, requireNamespace("lmom", quietly = TRUE))
  smoke <- mode == "smoke"
  folder <- work_path(stage, smoke)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(folder, "lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Cannot lock ", folder)
  on.exit({
    if (!length(list.files(lock, all.files = TRUE, no.. = TRUE))) unlink(lock, recursive = TRUE)
  }, add = TRUE)
  seal <- file.path(folder, "complete.rds")
  if (file.exists(seal)) stop("Production already completed")
  if (stage == "mechanisms") progress <- verify_production("primary")
  sig <- run_signature(stage, smoke)
  manifest <- file.path(folder, "manifest.rds")
  if (file.exists(manifest)) {
    stopifnot(identical(readRDS(manifest), sig))
  } else {
    if (mode == "extend" || length(setdiff(list.files(folder, all.files = TRUE, no.. = TRUE), "lock"))) {
      stop("Missing signature. Use a clean destination for a new run.")
    }
    save_once(sig, manifest)
  }
  dir.create(file.path(folder, "blocks"), showWarnings = FALSE)
  cache <- file.path(folder, if (stage == "primary") "population.rds" else
                     c("mechanism_population.rds", "mask_specs.rds"))
  cache_manifest <- file.path(folder, "reference_hashes.rds")
  if (file.exists(cache_manifest)) {
    stopifnot(identical(readRDS(cache_manifest), file_ids(cache)))
  } else if (length(list.files(file.path(folder, "blocks")))) {
    stop("Cannot resume blocks without reference hashes")
  }
  if (stage == "primary") {
    path <- file.path(folder, "population.rds")
    if (!file.exists(path)) save_once(read_population(), path)
    pop <- readRDS(path)
    design <- pop$design
    ids <- seq_len(nrow(design))
    initial <- design$initial_reps
    job <- list(stage = stage, folder = folder, pop = pop, smoke = smoke)
  } else {
    old <- work_path("primary")
    pop <- readRDS(file.path(old, "population.rds"))
    replay <- replay_primary(pop, old)
    path <- file.path(folder, "mechanism_population.rds")
    if (!file.exists(path)) save_once(mechanism_population(pop, progress), path)
    mp <- readRDS(path)
    design <- mp$design
    stopifnot(identical(design, followup_design(pop$design, progress)))
    ids <- design$original_index
    initial <- design$archived_reps
    masks <- mechanism_masks()
    path <- file.path(folder, "mask_specs.rds")
    if (!file.exists(path)) save_once(masks, path)
    stopifnot(identical(readRDS(path), masks))
    job <- list(stage = stage, folder = folder, pop = pop, smoke = smoke,
        masks = masks, refs = reference_arrays(mp))
  }
  if (smoke) {
    ix <- match(c("A", "B", "C"), design$block)
    ids <- ids[ix]
    initial <- initial[ix]
  }
  if (!file.exists(cache_manifest)) save_once(file_ids(cache), cache_manifest)
  result <- run_blocks(job, ids, initial, mode, workers, hours, started)
  if (is.null(result)) return(invisible(NULL))
  result$design <- design
  if (stage == "primary") result$population_performance <- pop$population_performance
  if (stage == "mechanisms") result$replay <- replay
  write_tables(result, file.path(folder, "review"))
  if (smoke) {
    stopifnot(all(result$progress$networks == 4))
    message("Smoke checks passed. Results in ", folder)
    return(invisible(NULL))
  }
  p <- result$progress
  if (!all(p$precision_met | p$networks == 5000)) {
    message("Initial allocation complete. Select extend to continue.")
    return(invisible(NULL))
  }
  stopifnot(identical(run_signature(stage, FALSE), sig),
      identical(readRDS(cache_manifest), file_ids(cache)),
      all(block_counts(folder, p$config_id, FALSE) * 100 == p$networks))
  if (stage == "primary") {
    summary <- primary_tables(design, p, result$performance, result$contrasts,
        result$diagnostics, result$population_performance)
    result <- c(result, summary)
  }
  write_tables(result, production_folder(stage))
  save_once(list(signature = sig, products = file_ids(production_files(stage))), seal)
  message("Completed ", stage, " production. Networks: ", sum(p$networks))
  invisible(NULL)
}
