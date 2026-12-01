# fsc2_model.R  Parse the fastsimcoal2 fit and register the reusable model
# Revision item G2.4 (Molecular Ecology resubmission). See admin_docs/PLAN.md WP3.
#
# Turns what 06_simulations/fsc2/scripts/ccad/fsc2_estimate.sh brought back from CCAD into (a) the
# parameter table for the manuscript, (b) the convergence evidence that says
# whether those numbers mean anything, and (c) a pointer to the REUSABLE MODEL.
#
# ON (b), WHICH IS THE PART THAT USUALLY GETS SKIPPED
# fsc2 returns a maximum-likelihood point for every run it is given, so a table
# of parameter values proves nothing on its own. In a founding-bottleneck model
# the founder size and the bottleneck duration are close to non-identifiable
# against each other -- many (size, duration) pairs give almost the same
# likelihood -- so independent starts can land far apart while all reporting a
# fine likelihood. This module therefore reports the spread of parameter
# estimates ACROSS runs alongside the best run's values, and flags any
# parameter whose across-run coefficient of variation says the data do not
# actually pin it down. A wide spread is a result to state, not a bug to hide.
#
# ON (c), THE DELIVERABLE THAT IS EASY TO LOSE
# The estimates are not the product. `06_simulations/fsc2/files/reusable/` is: the fitted
# demography in a form fastsimcoal2 can simulate from. The open question in
# admin_docs/PLAN.md ("Incertidumbre / significancia de los genes candidatos")
# needs to ask whether a PBS peak exceeds what DRIFT ALONE produces GIVEN this
# bottleneck, and only simulation under the fitted model can answer that. This
# module verifies that directory is complete and runnable rather than assuming
# the shell script left it in good shape.
#
# Inputs:  06_simulations/fsc2/files/OT_bestrun.bestlhoods
#          06_simulations/fsc2/files/OT_all_runs.tsv
#          06_simulations/fsc2/files/runs/run*/OT/OT.bestlhoods
#          06_simulations/fsc2/files/OT_model.json
#          06_simulations/fsc2/files/ppc/                      (posterior predictive)
# Outputs: 06_simulations/fsc2/files/fsc2_params.csv
#          06_simulations/fsc2/files/fsc2_convergence.csv
#          06_simulations/fsc2/files/fsc2_fit.rds
#          06_simulations/fsc2/results/fsc2_ppc.pdf

source("project_tools/config.R")

prefix   <- "OT"
best_f   <- file.path(dir_fsc2, paste0(prefix, "_bestrun.bestlhoods"))
model_f  <- file.path(dir_fsc2, paste0(prefix, "_model.json"))
if (!file.exists(best_f))
  stop("Missing input: ", best_f,
       "\nRun first: 06_simulations/fsc2/scripts/ccad/fsc2_estimate.sh on CCAD, then fetch ",
       dir_fsc2, " back (see admin_docs/pipeline.md)")

read_bestlhoods <- function(f) {
  ln <- readLines(f)
  ln <- ln[nzchar(trimws(ln))]
  nm <- strsplit(trimws(ln[1]), "\\s+")[[1]]
  vv <- suppressWarnings(as.numeric(strsplit(trimws(ln[2]), "\\s+")[[1]]))
  setNames(vv, nm)
}

best <- read_bestlhoods(best_f)

# --- across-run spread -------------------------------------------------------
run_files <- Sys.glob(file.path(dir_fsc2, "runs", "run*", prefix,
                                paste0(prefix, ".bestlhoods")))
runs <- lapply(run_files, function(f) tryCatch(read_bestlhoods(f), error = function(e) NULL))
runs <- Filter(Negate(is.null), runs)
message("Read ", length(runs), " converged runs out of ", length(run_files))

conv <- NULL
if (length(runs) >= 3) {
  nm  <- Reduce(intersect, lapply(runs, names))
  mat <- do.call(rbind, lapply(runs, function(r) r[nm]))
  # Restrict the spread summary to the runs that are genuinely competitive:
  # a run stuck in a bad optimum tells us about the optimiser, not the data.
  lh  <- mat[, "MaxEstLhood"]
  keep <- lh >= max(lh) - 2      # within 2 log-likelihood units of the best
  top  <- mat[keep, , drop = FALSE]
  conv <- data.frame(
    parameter = nm,
    best      = as.numeric(best[nm]),
    median_top_runs = apply(top, 2, stats::median),
    q025      = apply(top, 2, stats::quantile, 0.025),
    q975      = apply(top, 2, stats::quantile, 0.975),
    cv_top_runs = apply(top, 2, function(x)
      if (mean(x) == 0) NA_real_ else stats::sd(x) / abs(mean(x))),
    n_top_runs = sum(keep),
    stringsAsFactors = FALSE)
  conv$identifiable <- ifelse(is.na(conv$cv_top_runs), NA,
                              ifelse(conv$cv_top_runs < 0.25, "yes",
                                     ifelse(conv$cv_top_runs < 0.75, "weak", "NO")))
  out <- file.path(dir_fsc2, "fsc2_convergence.csv")
  write.csv(conv, out, row.names = FALSE)
  message("Saved: ", out)
  bad <- conv$parameter[which(conv$identifiable == "NO")]
  if (length(bad))
    message("NOTE: not pinned down by the data (report as such, do not quote a ",
            "point estimate): ", paste(bad, collapse = ", "))
} else {
  warning("Fewer than 3 converged runs: no convergence assessment possible. ",
          "Do not quote these parameter estimates.")
}

# --- parameter table ---------------------------------------------------------
model <- if (file.exists(model_f)) jsonlite::fromJSON(model_f) else list()
par_tbl <- data.frame(parameter = names(best), estimate = as.numeric(best),
                      stringsAsFactors = FALSE)
if (!is.null(conv))
  par_tbl <- merge(par_tbl, conv[, c("parameter", "q025", "q975",
                                     "cv_top_runs", "identifiable")],
                   by = "parameter", all.x = TRUE, sort = FALSE)
out <- file.path(dir_fsc2, "fsc2_params.csv")
write.csv(par_tbl, out, row.names = FALSE)
message("Saved: ", out)

# --- reusable model: verify, do not assume ----------------------------------
reuse <- file.path(dir_fsc2, "reusable")
need  <- c(paste0(prefix, "_best.par"), "simulate.sh", "README.txt")
have  <- file.exists(file.path(reuse, need))
if (!all(have)) {
  warning("REUSABLE MODEL INCOMPLETE in ", reuse, " - missing: ",
          paste(need[!have], collapse = ", "),
          "\nThe PBS null (see admin_docs/PLAN.md, open question on candidate ",
          "gene significance) depends on this directory, not on the parameter ",
          "table. Re-fetch it from the cluster before closing WP3.")
} else {
  message("Reusable model present and complete: ", reuse,
          "\n  simulate under the inferred demography with: ",
          file.path(reuse, "simulate.sh"), " <n_replicates>")
}

# --- posterior predictive check ---------------------------------------------
# Compare the SFS regenerated under the fitted model with the observed one. A
# model that cannot reproduce the spectrum it was fitted to has not been
# validated by having the best likelihood.
ppc_dir <- file.path(dir_fsc2, "ppc")
obs_f   <- Sys.glob(file.path(dir_fsc2, paste0(prefix, "_jointMAFpop*_*.obs")))
sim_f   <- Sys.glob(file.path(ppc_dir, "*", "*jointMAFpop*_*.obs"))

read_joint <- function(f) {
  ln <- readLines(f)
  ln <- ln[-(1:2)]
  m  <- do.call(rbind, lapply(strsplit(trimws(ln), "\\s+"),
                              function(x) suppressWarnings(as.numeric(x[-1]))))
  m[!is.finite(m)] <- 0
  m
}

ppc_ok <- NA
if (length(obs_f) && length(sim_f)) {
  pdf_out <- file.path(dir_fsc2_res, "fsc2_ppc.pdf")
  pdf(pdf_out, width = 9, height = 4)
  op <- par(mfrow = c(1, length(obs_f)), mar = c(4, 4, 3, 1))
  devs <- c()
  for (f in obs_f) {
    o <- read_joint(f)
    s_f <- grep(basename(f), sim_f, fixed = TRUE, value = TRUE)
    if (!length(s_f)) { plot.new(); next }
    s <- read_joint(s_f[1])
    n <- min(dim(o), dim(s))
    o <- o[seq_len(n[1]), seq_len(n[2])]; s <- s[seq_len(n[1]), seq_len(n[2])]
    # Compare the polymorphic mass only: the monomorphic cell dominates by
    # orders of magnitude and would hide any misfit in the spectrum shape.
    o[1, 1] <- 0; s[1, 1] <- 0
    o <- o / sum(o); s <- s / sum(s)
    plot(as.vector(o), as.vector(s), pch = 16, cex = 0.4, log = "xy",
         col = grDevices::adjustcolor("steelblue", 0.5),
         xlab = "observed (proportion)", ylab = "simulated (proportion)",
         main = sub(paste0("^", prefix, "_"), "", basename(f)))
    abline(0, 1, col = "red", lty = 2)
    devs <- c(devs, sum(abs(o - s)) / 2)   # total variation distance
  }
  par(op); dev.off()
  message("Saved: ", pdf_out)
  ppc_ok <- length(devs) > 0 && max(devs) < 0.15
  message(sprintf("Posterior predictive: max total-variation distance %.3f -> %s",
                  if (length(devs)) max(devs) else NA_real_,
                  ifelse(isTRUE(ppc_ok), "PASS", "FAIL - the fitted model does not regenerate the observed SFS")))
} else {
  warning("No posterior predictive simulations found under ", ppc_dir,
          " - the fit is NOT validated. Do not report a winning model on this basis.")
}

fit <- list(best = best, convergence = conv, params = par_tbl, model = model,
            ppc_pass = ppc_ok, reusable_dir = reuse, n_runs = length(runs))
saveRDS(fit, file.path(dir_fsc2, "fsc2_fit.rds"))
message("Saved: ", file.path(dir_fsc2, "fsc2_fit.rds"))
message("fsc2_model.R completed successfully")
