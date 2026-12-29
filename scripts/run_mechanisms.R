# Paired follow-up. Requires complete primary production, including local blocks.
# From the repository root, with lmom and standard R libraries.
# OTR_410_MODE = smoke, initial, or extend. Production can take many hours.
# OTR_WORKERS = 1 or 2. OTR_MAX_HOURS limits dispatch of new blocks.
# Local checkpoints: output/work/mechanisms/. Complete results: output/recomputed/mechanisms/.
# Use only one session per destination. Smoke and production are independent.
local({
  mode <- Sys.getenv("OTR_410_MODE")
  if (!nzchar(mode)) {
    message("Choose OTR_410_MODE explicitly: smoke, initial, or extend. No computation started.")
  } else {
    source("R/estimators.R", local = TRUE)
    source("R/simulation.R", local = TRUE)
    source("R/summaries.R", local = TRUE)
    run_experiment("mechanisms", mode, as.integer(Sys.getenv("OTR_WORKERS", "2")),
                   as.numeric(Sys.getenv("OTR_MAX_HOURS", "4")))
  }
})
