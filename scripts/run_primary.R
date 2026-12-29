# Confirmatory Monte Carlo and summaries. Requires data/synthetic/{sites,design}.csv.
# From the repository root, with lmom and standard R libraries.
# OTR_MODE = smoke, initial, or extend. Production can take many hours.
# OTR_WORKERS = 1 or 2. OTR_MAX_HOURS limits dispatch of new blocks.
# Local checkpoints: output/work/primary/. Complete results: output/recomputed/primary/.
# Use only one session per destination. Smoke and production are independent.
local({
  mode <- Sys.getenv("OTR_MODE")
  if (!nzchar(mode)) {
    message("Choose OTR_MODE explicitly: smoke, initial, or extend. No computation started.")
  } else {
    source("R/estimators.R", local = TRUE)
    source("R/simulation.R", local = TRUE)
    source("R/summaries.R", local = TRUE)
    run_experiment("primary", mode, as.integer(Sys.getenv("OTR_WORKERS", "2")),
                   as.numeric(Sys.getenv("OTR_MAX_HOURS", "4")))
  }
})
