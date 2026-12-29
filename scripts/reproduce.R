# Reproduce selected results from compact tables. Run at the repository root.
# Standard R only. No fitting, simulations or automatic use of local reruns.
# OTR_GROUP: auto (all available), synthetic, rs or all (requires both).
# OTR_PLOTS: yes (default) or no for numeric review. Output: output/paper/.
local({
  source("R/summaries.R", local = TRUE)
  group <- match.arg(Sys.getenv("OTR_GROUP", "auto"), c("auto", "synthetic", "rs", "all"))
  draw <- match.arg(Sys.getenv("OTR_PLOTS", "yes"), c("yes", "no")) == "yes"
  out <- "output/paper"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  read <- function(dir, name) {
    x <- read.csv(file.path(dir, paste0(name, ".csv")), check.names = FALSE)
    stopifnot(nrow(x) > 0, !anyDuplicated(names(x)))
    x
  }
  keep <- function(x, fields) x[strsplit(fields, " ", fixed = TRUE)[[1]]]
  save <- function(name, x) {
    stopifnot(nrow(x) > 0, !anyDuplicated(names(x)))
    write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  }
  periods <- c(10, 50, 100, 500, 1000)
  lengths_n <- c(15, 30, 50, 75)
  methods <- c("HW", "OT-A", "OT-B", "OT-SR")
  blocks <- c("A", "B", "C")
  pdir <- "precomputed/primary"
  mdir <- "precomputed/mechanisms"
  rdir <- "precomputed/rs"
  ready <- c(synthetic = file.exists(file.path(pdir, "progress.csv")) &&
               file.exists(file.path(mdir, "progress.csv")),
             rs = file.exists(file.path(rdir, "performance.csv")))
  run <- if (group == "auto") names(ready)[ready] else if (group == "all") names(ready) else group
  if (!length(run) || !all(ready[run])) stop("Required compact results unavailable. Check OTR_GROUP.")
  if (length(run) < 2) message("Partial reproduction: ", run, " only. Other outputs are untouched.")

  # Numerical exhibits --------------------------------------------------------
  if ("synthetic" %in% run) {
    primary <- function(v) read(pdir, v)
    follow <- function(v) read(mdir, v)
    design <- read("data/synthetic", "design")
    progress <- primary("progress")
    p <- primary_tables(design, progress, primary("performance"), primary("contrasts"),
                        primary("diagnostics"), primary("population_performance"))
    paired <- follow("paired_configuration")
    common <- follow("common_configuration")
    m <- mechanism_tables(common, paired)
    a <- subset(p$paired_configuration, mask == "HW:OT-SR")
    b <- subset(paired, mask == "eligible:HW:OT-SR")
    stopifnot(all(a$coverage == 1), all(b$coverage == 1))
    save("primary_design", merge(design, p$nonpositive_simulated_observations,
                                  by = c("config_id", "n")))
    save("primary_contrasts", subset(p$block_summary, mask == "HW:OT-SR"))
    save("primary_diagnostics", p$diagnostics_summary)
    pilot <- read("precomputed", "shrinkage")
    # Equal configuration weights, two distinct denominators in the source.
    sensitivity <- aggregate(value ~ metric + method + gamma + subset + weighting, pilot, mean)
    sensitivity$configurations <- as.integer(table(paste(pilot$metric, pilot$method))[
      paste(sensitivity$metric, sensitivity$method)])
    sensitivity$T_years <- ifelse(sensitivity$metric == "rmse_pct", 1000, NA)
    stopifnot(all(sensitivity$configurations == 96))
    save("shrinkage", sensitivity)
    md <- follow("design")
    mp <- follow("progress")
    overlap <- merge(md, mp, by = "config_id")
    stopifnot(all(design$config_id[overlap$original_index] == overlap$config_id),
              all(overlap$archived_reps == progress$networks[match(overlap$config_id, progress$config_id)]))
    overlap$additional <- overlap$networks - overlap$archived_reps
    stopifnot(all(overlap$additional >= 0), sum(overlap$archived_reps) == 236000,
              sum(overlap$additional) == 253000)
    save("overlap", overlap)
    save("confirmatory_comparison", follow("confirmatory_comparison"))
    save("matched_lengths", subset(m$paired_block_matched_lengths, mask == "eligible:HW:OT-SR"))
    save("mechanism_diagnostics", follow("diagnostics_length"))
    save("mechanism_availability", mechanism_means(follow("availability_configuration"),
         c("block", "n", "method", "criterion"), "coverage"))
    # Keep family counts separate from site-level moment differences.
    save("population_diagnostics", follow("population_moment_differences"))
    save("population_families", follow("population_family_confusion_by_population"))

    # Table 2. Average RMSE itself, once per population or configuration.
    pop <- subset(follow("population_performance"), mask == "common_operational")
    stopifnot(all(pop$coverage == 1), all(common$coverage == 1))
    pop_mean <- mechanism_means(pop, c("block", "method", "T"), "rmse")
    tab2 <- function(x, label) {
      d <- subset(x, T == 1000)
      data.frame(block = d$block, information = label, count = d$configurations,
                 method = d$method, rmse_pct = d$rmse)
    }
    save("table_2", rbind(tab2(pop_mean, "Population inputs"), tab2(m$common_block, "Finite records")))

    # S3 retains both experiments for each highlighted primary loss in C.
    x <- subset(a, T == 1000)
    y <- subset(b, T == 1000)
    x$met <- x$networks >= 1000 & is.finite(x$mcse) & x$mcse <= .10
    losses <- x$config_id[x$block == "C" & x$resolved_loss == 1]
    precision <- function(d, label) {
      z <- d[!d$met | d$config_id %in% losses, ]
      data.frame(experiment = label, keep(z, "config_id population_id mask T n networks delta mcse lower_mc upper_mc met resolved_loss"))
    }
    save("table_s3", rbind(precision(x, "Primary"), precision(y, "Follow-up")))
    s4 <- subset(m$common_block, T == 1000 | (block == "C" & T == 500))
    save("table_s4a", keep(s4, "block T method configurations mse transfer est_bias2 est_variance cross"))
    panel <- function(d, field) {
      d <- subset(d, block == "C" & T == 1000)
      data.frame(grouping = field, group = d[[field]], method = d$method,
                 configurations = d$configurations, rmse_pct = d$rmse)
    }
    save("table_s4b", rbind(panel(m$common_scenario, "scenario"), panel(m$common_centre, "centre")))

    f2 <- subset(p$length_summary, mask == "HW:OT-SR")
    f3 <- subset(m$paired_block, mask == "eligible:HW:OT-SR" & T == 1000)
    f4 <- subset(m$sequential_block, block == "C" & T == 1000 & step <= 3)
    f4 <- f4[order(f4$step), ]
    sa <- subset(p$homogeneous_summary, mask == "HW:OT-SR" & T == 1000)
    sc <- subset(a, block == "C" & T == 1000)
    s1 <- rbind(data.frame(block = "A", group = sa$family, population_id = NA_character_,
                           n = sa$n, count = sa$configurations, delta = sa$delta),
                data.frame(block = "C", group = sc$centre, population_id = sc$population_id,
                           n = sc$n, count = 1, delta = sc$delta))
    s2 <- subset(p$parametric_summary, mask == "HW:OT-SR" & T == 1000)
    s2 <- s2[order(s2$scenario, s2$level == "expanded"), ]
    s3 <- subset(m$common_length, block == "C" & T == 1000)
    stopifnot(nrow(f2) == 60, nrow(f3) == 3, nrow(f4) == 3, nrow(s1) == 120,
              nrow(s2) == 6, all(s2$configurations == 12), nrow(s3) == 16, all(s3$configurations == 27))
    save("figure_2", keep(f2, "block n T configurations delta"))
    save("figure_3", keep(f3, "block T configurations delta_transfer delta_est_bias2 delta_est_variance delta_cross delta_mse"))
    save("figure_4", keep(f4, "step first second configurations delta_rmse delta_transfer delta_est_bias2 delta_est_variance delta_cross delta_mse"))
    save("figure_s1", s1)
    save("figure_s2", keep(s2, "scenario level configurations delta delta_unit"))
    save("figure_s3", keep(s3, "method n configurations est_variance est_bias2 cross"))
  }

  if ("rs" %in% run) {
    rs <- function(v) read(rdir, v)
    g <- rs("station_groups")
    regions <- c(paste0("R", 1:4), "unassigned")
    counts <- function(group_name, field) {
      d <- g[g$group == group_name, ]
      v <- d[[field]][match(regions, d$analysis_region)]
      replace(v, is.na(v), 0)
    }
    t2 <- data.frame(region = regions, historical = counts("historical", "stations"),
                     historical_maxima = counts("historical", "annual_maxima"),
                     external = counts("external", "stations"),
                     external_maxima = counts("external", "annual_maxima"))
    t2$scale_available <- ifelse(t2$region == "unassigned", 0, t2$historical + t2$external)
    save("table_s2a", rbind(t2, data.frame(region = "Total", as.list(colSums(t2[-1])))))
    coef <- rs("index_flood_coefficients")
    loo <- rs("index_flood_performance")
    fit <- merge(coef, loo, by = c("region", "n"))
    stopifnot(nrow(fit) == 4)
    names(fit)[names(fit) == "RMSE"] <- "loo_rmse_m3_s"
    names(fit)[names(fit) == "mean_absolute_relative_error_pct"] <- "loo_mare_pct"
    save("table_s2b", keep(fit, "region n area_min area_max a b r2_log loo_rmse_m3_s loo_mare_pct"))

    # Available station means. Retain eligibility for the single-site OT-S
    # configurations but leave the three unpublished scores missing.
    scores <- rs("performance")
    table3 <- function(s, all_sites, regional, discharge) {
      configs <- c("HW-R", "HW-W0", "HW-W1", "OTSR-W0", "OTSR-W1", "OTS-W0", "OTS-W1")
      domain <- function(id) {
        x <- scores[scores$scenario == s & scores$domain == id, ]
        x[match(configs, x$config), ]
      }
      a <- domain(all_sites)
      r <- domain(regional)
      q <- domain(discharge)
      stopifnot(all(r$scored == q$scored))
      x <- data.frame(scenario = s, config = configs,
                      eligible = ifelse(configs == "HW-R", r$eligible, a$eligible),
                      candidates = ifelse(configs == "HW-R", r$potential, a$potential),
                      shape_all = a$crps_available, shape_regional = r$crps_available,
                      discharge_m3_s = q$crps_available)
      x[x$eligible == 1, 5:7] <- NA_real_
      x
    }
    save("table_3", rbind(table3("I", "shape25", "shape17", "dim17"),
                          table3("II", "shape90", "shape82", "dim82")))
    save("crps_contrasts", rs("crps_contrasts"))
    save("admissibility", rs("admissibility"))
    t5 <- subset(rs("scenario_transfer"), config %in% c("HW-W0", "HW-W1", "OTSR-W0", "OTSR-W1"))
    t5$skill_pct <- 100 * t5$skill_paired
    save("table_s5a", keep(t5, "domain config paired_n crps_I_paired crps_II_paired skill_pct"))
    u <- subset(rs("control_performance"), domain %in% c("shape_all", "dim_regional"))
    base <- subset(u, method == "HW")
    keys <- c("scenario", "weight", "domain", "common_n")
    base$hw <- base$crps_common
    v <- merge(u, base[c(keys, "hw")], by = keys)
    stopifnot(nrow(v) == 32, all(v$hw > 0))
    v$skill_pct <- 100 * (1 - v$crps_common / v$hw)
    save("table_s5b", keep(v, "scenario weight domain common_n method crps_common skill_pct"))

    q <- rs("quantile_summary")
    ctrl <- rs("control_quantile_contrasts")
    save("growth_factor_changes", rbind(
      data.frame(branch = "main", q[c("scenario", "config", "reference", "T", "n", "median", "median_abs")]),
      data.frame(branch = "controls", scenario = ctrl$scenario,
                 config = paste(gsub("-", "", ctrl$method), ctrl$weight, sep = "-"),
                 reference = paste(gsub("-", "", ctrl$reference), ctrl$weight, sep = "-"),
                 T = ctrl$T, n = ctrl$n, median = ctrl$median_pct, median_abs = ctrl$median_abs_pct)))
    f5 <- subset(q, scenario == "II" & paste(config, reference) %in%
                   c("HW-W1 HW-W0", "OTSR-W1 OTSR-W0", "OTSR-W0 HW-W0", "OTSR-W1 HW-W1"))
    stopifnot(nrow(f5) == 20, all(f5$n == 90))
    f5$panel <- ifelse(grepl("W0$", f5$reference) & grepl("W1$", f5$config), "weights", "method")
    f5$series <- ifelse(f5$panel == "weights", ifelse(f5$config == "HW-W1", "HW", "OT-SR"),
                        sub("^OTSR-", "", f5$config))
    f5$plotted_pct <- f5$median_abs
    save("figure_5", f5)
  }

  # Graphics use the values saved above. No filtering on effect size.
  ink <- "#17334B"
  palette4 <- c("#19669A", "#B84A10", "#00816B", "#775192")
  page <- function(id, width, height, layout, title, series, panels) {
    pdf(file.path(out, paste0("figure_", id, ".pdf")), width = width, height = height,
        family = "Helvetica", useDingbats = FALSE, title = title)
    on.exit(dev.off())
    par(mfrow = layout, oma = c(0.5, 0.6, 4.7, 0.7), mar = c(4, 4.5, 2.1, 1),
        col.axis = ink, col.lab = ink, col.main = ink, fg = ink, las = 1, bty = "l",
        mgp = c(2.45, .65, 0), tcl = -.25, cex = .92)
    panels()
    mtext(title, side = 3, outer = TRUE, line = 2.75, font = 2, col = ink, cex = 1.14)
    if (length(series)) {
      legend(grconvertX(.5, "ndc"), grconvertY(1 - .62/height, "ndc"),
             xjust = .5, yjust = .5, xpd = NA, legend = series, col = palette4[seq_along(series)],
             pch = c(16, 17, 15, 18)[seq_along(series)], horiz = TRUE, bty = "n", text.col = ink)
    }
  }
  line_panel <- function(d, x, y, by, groups, levels, title, ylab, limits = NULL, dots = FALSE) {
    if (is.null(limits)) limits <- range(c(0, d[[y]]))
    plot(NA, xlim = c(.65, length(levels) + .35), ylim = extendrange(limits, f = .09),
         xaxt = "n", xlab = if (x == "T") "Return period (years)" else "Record length (years)",
         ylab = ylab, main = title)
    axis(1, seq_along(levels), levels)
    abline(h = axTicks(2), col = "#E1E8EB")
    abline(h = 0, col = "#8596A3", lty = 2)
    for (i in seq_along(groups)) {
      z <- d[d[[by]] == groups[i], ]
      z <- z[order(z[[x]], z[[y]]), ]
      xx <- match(z[[x]], levels)
      if (dots) {
        xx <- xx + (i - 2) * .18 + ave(xx, xx, FUN = function(v) seq(-.06, .06, length.out = length(v)))
      } else stopifnot(identical(xx, seq_along(levels)))
      lines(xx, z[[y]], type = if (dots) "p" else "o", col = palette4[i],
            pch = c(16, 17, 15, 18)[i], lwd = 1.8, cex = .92)
    }
  }
  bars <- function(values, labels, title, unit) {
    par(mar = c(4, 8, 2, 1))
    y <- rev(seq_along(values))
    plot(NA, xlim = extendrange(c(0, values), f = .11), ylim = c(.4, length(y) + .6),
         yaxt = "n", xlab = unit, ylab = "", main = title, bty = "n")
    axis(2, at = y, labels = labels, tick = FALSE, cex.axis = .88)
    abline(v = axTicks(1), col = "#E1E8EB")
    rect(pmin(0, values), y - .28, pmax(0, values), y + .28,
         col = ifelse(values < 0, palette4[1], palette4[2]), border = NA)
    abline(v = 0, col = ink)
  }

  if (draw && "synthetic" %in% run) {
    page("2", 12, 4.9, c(1, 3), "OT-SR minus HW  /  Effect of record length",
         paste(lengths_n, "years"), function() {
      for (i in 1:3) line_panel(f2[f2$block == blocks[i], ], "T", "delta", "n", lengths_n, periods,
        c("A   Homogeneous", "B   Varying GEV", "C   Mixed families")[i], "RMSE change (pp)")
    })
    components <- c("delta_transfer", "delta_est_bias2", "delta_est_variance", "delta_cross")
    terms <- c("Transfer\u00b2", "Bias\u00b2", "Variance", "Cross")
    page("3", 13, 4.6, c(1, 3), "OT-SR minus HW  /  Change in MSE at 1,000 years", NULL, function() {
      for (id in blocks) {
        z <- f3[f3$block == id, ]
        bars(as.numeric(unlist(z[c(components, "delta_mse")])), c(terms, "Total"),
             paste("Block", id), "Change (pp\u00b2)")
      }
    })
    page("4", 12, 5.2, c(1, 2), "Mixed families  /  Successive changes at 1,000 years",
         terms, function() {
      steps <- paste(f4$second, "-", f4$first)
      bars(f4$delta_rmse, steps, "a    Relative RMSE", "Change (pp)")
      par(mar = c(4, 8, 2, 1))
      mat <- as.matrix(f4[components])
      plot(NA, xlim = extendrange(c(0, mat), f = .08), ylim = c(.5, 3.5), yaxt = "n",
           main = "b    MSE components", xlab = "Change (pp\u00b2)", ylab = "", bty = "n")
      axis(2, 1:3, rev(steps), tick = FALSE)
      abline(v = 0, col = ink)
      for (i in 1:4) {
        y <- 3:1 + (2.5-i)*.16
        segments(0, y, mat[, i], y, col = palette4[i], lwd = 2)
        points(mat[, i], y, col = palette4[i], pch = c(16, 17, 15, 18)[i])
      }
    })
    page("s1", 10, 5.3, c(1, 2), "OT-SR minus HW  /  Population variation at 1,000 years",
         NULL, function() {
      for (id in c("A", "C")) {
        d <- s1[s1$block == id, ]
        groups <- sort(unique(d$group))
        par(mar = c(5.4, 4.5, 2, 1))
        line_panel(d, "n", "delta", "group", groups, lengths_n,
                   if (id == "A") "a    Homogeneous family means" else "b    Mixed populations",
                   "RMSE change (pp)", dots = id == "C")
        legend("bottom", inset = c(0, -0.40), horiz = TRUE, bty = "n", xpd = NA,
               legend = sub("star", "*", groups), pch = c(16, 17, 15), col = palette4[1:3])
      }
    })
    page("s2", 11, 4.7, c(1, 2), "Varying GEV parameters  /  OT-SR minus HW at 1,000 years",
         NULL, function() {
      labs <- paste(s2$scenario, s2$level)
      bars(s2$delta, labs, "a    Relative RMSE", "Change (pp)")
      bars(s2$delta_unit, labs, "b    Growth factor RMSE", "Change (dimensionless)")
    })
    page("s3", 12, 5, c(1, 3), "Mixed families  /  MSE components at 1,000 years",
         methods, function() {
      for (i in 1:3) line_panel(s3, "n", c("est_variance", "est_bias2", "cross")[i],
        "method", methods, lengths_n, c("a    Variance", "b    Squared bias", "c    Cross term")[i],
        "Contribution (pp\u00b2)")
    })
  }
  if (draw && "rs" %in% run) {
    page("5", 10, 5.4, c(1, 2), "Scenario II  /  Sensitivity across 90 stations", NULL, function() {
      for (id in c("weights", "method")) {
        d <- f5[f5$panel == id, ]
        groups <- if (id == "weights") c("HW", "OT-SR") else c("W0", "W1")
        line_panel(d, "T", "plotted_pct", "series", groups, periods,
                   if (id == "weights") "a    W1 relative to W0" else "b    OT-SR relative to HW",
                   "Median absolute change (%)", range(c(0, f5$plotted_pct)))
        last <- d[d$T == 1000, ]
        labels <- sprintf("%s   %.3f%%", groups, last$plotted_pct[match(groups, last$series)])
        legend("topleft", labels, col = palette4[1:2], pch = c(16, 17), bty = "n", cex = .85)
      }
    })
  }
  message("Completed groups: ", paste(run, collapse = ", "), ". PDFs requested: ", draw)
})
