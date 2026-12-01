# abc_lda_plot.R  Visual model-adequacy check for one ABC round.
#
# One panel in LDA1-LDA2 space carrying three things:
#   1. the PRIOR cloud of every candidate scenario, coloured by scenario
#   2. the POSTERIOR cloud of the winning scenario (its parameters drawn from
#      the estimated 90% intervals) -- the same draws the posterior check uses
#   3. the OBSERVED dataset, as a single point
#
# What it is FOR. The prior check answers "are the observed statistics extreme?"
# one statistic at a time, and a round can pass it while the observed dataset
# still sits somewhere no simulation goes -- a discrepancy that only shows up
# jointly. This shows the joint geometry. Read it as: does the observed point
# land INSIDE the winner's posterior cloud, and is it anywhere near the clouds
# of the scenarios that lost? A winner whose posterior cloud misses the observed
# point is the least-bad member of a bad set, whatever its posterior probability.
#
# Inputs, all under 06_simulations/abc/files/<stage>/ (one folder per round -- see
# admin_docs/notes_wp3_abc_tree_diagram.md for the layout):
#   <stage>/lda_prior/refstats_S*.txt   one file per scenario, produced by
#                                       06_simulations/abc/scripts/ccad/abc_lda_dump.sh
#   <stage>/lda_post/refstats_S*.txt    the winner alone, posterior priors
#                                       (optional; layer 2 is skipped without it)
#   <stage>/run/statobs.txt             the observed summary statistics
#   <stage>/run/headerRF.txt            names the drawn parameters vs. the stats
#
# Outputs (written to <stage>/, not <stage>/run/ -- these are derived assets,
# not raw job output):
#   <stage>/lda_<stage>.png
#   <stage>/lda_<stage>_scores.csv
#   <stage>/lda_<stage>_panel_table.csv
#
# Usage (working directory = repo root, as always):
#   Rscript 06_simulations/abc/scripts/abc_lda_plot.R --stage R2 --winner 1
#
# NOTE FOR WHOEVER PICKS THIS UP FOR R4/R5. Nothing here is round-specific: the
# scenario count, the parameter names and the statistic set all come from the
# files. The only per-round input is --winner. See admin_docs/notes_wp3_abc_lda_plot.md.

source("project_tools/config.R")

# --- arguments ----------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1L]
}
stage  <- getarg("--stage",  "R2")
winner <- as.integer(getarg("--winner", "1"))
max_pts <- as.integer(getarg("--max-points", "3000"))   # per scenario, for the scatter

out_dir   <- file.path(dir_abc, stage)
run_dir   <- file.path(out_dir, "run")
prior_dir <- file.path(out_dir, "lda_prior")
# --post-sub picks an alternative posterior dump under lda_post/ (R3: tiU_rs_only,
# the narrowing that confirmed the winner, notes section 6.6.4); outputs then carry
# the same suffix so the canonical lda_<stage>.* files are not overwritten.
post_sub  <- getarg("--post-sub", "")
post_dir  <- file.path(out_dir, "lda_post", post_sub)
sfx       <- if (nzchar(post_sub)) paste0("_", post_sub) else ""
# statobs.txt is what DIYABC computes from the .snp; statobs_fixed.txt is the copy
# the driver hands abcranger. Same numbers, and which one a run directory
# carries depends on how far that stage was taken, so accept either rather than
# making the plot depend on housekeeping.
statobs_f <- file.path(run_dir, "statobs.txt")
if (!file.exists(statobs_f)) statobs_f <- file.path(run_dir, "statobs_fixed.txt")

prior_files <- sort(list.files(prior_dir, "^refstats_S[0-9]+[.]txt$", full.names = TRUE))
post_files  <- sort(list.files(post_dir,  "^refstats_S[0-9]+[.]txt$", full.names = TRUE))
if (!length(prior_files)) stop("no refstats_S*.txt in ", prior_dir,
  "\nRun first: bash 06_simulations/abc/scripts/ccad/abc_lda_dump.sh (WSL or cluster)")
if (!file.exists(statobs_f)) stop("missing input: ", statobs_f)

# --- reading DIYABC's text dumps ----------------------------------------------
# THE PARSING HAZARD, and why this is not a plain read.table. DIYABC writes a
# parameter a scenario does not use as an EMPTY field. A trailing unused
# parameter then just falls off the end, but a middle one shifts every later
# column left -- so in a multi-scenario dump the statistic named in the header
# is not the statistic in the column. That is why abc_lda_dump.sh dumps ONE
# SCENARIO AT A TIME (via abc_build.py --only-scenario) and this reads each
# file on its own header before binding on shared column names.
read_dump <- function(path) {
  # Parsed on ANY whitespace, deliberately. The scenario-relabelling awk in
  # abc_lda_dump.sh rewrites data rows with tabs but leaves the header row on
  # whatever DIYABC wrote, which is spaces -- so a sep="	" read finds one
  # column name against 56 data columns and dies with "more columns than column
  # names". Whitespace separation reads both halves the same way.
  df <- utils::read.table(path, header = TRUE, check.names = FALSE,
                          comment.char = "", stringsAsFactors = FALSE)
  names(df)[1] <- "scenario"
  df
}

# One file per scenario, each honest about its own columns; bind on the
# INTERSECTION, because scenarios declare different parameters and a union
# would reintroduce exactly the blank-field misalignment the dumps avoid.
read_many <- function(files) {
  parts  <- lapply(files, read_dump)
  common <- Reduce(intersect, lapply(parts, names))
  do.call(rbind, lapply(parts, function(d) d[, common, drop = FALSE]))
}
prior <- read_many(prior_files)

# Summary statistics are the columns that are NOT the scenario label and NOT a
# drawn parameter. Parameter names come from the header the round was built
# with, which is the only authority on which is which.
hdr <- readLines(file.path(run_dir, "headerRF.txt"), warn = FALSE)
i0  <- grep("^historical parameters priors", hdr)
i1  <- grep("^DRAW UNTIL", hdr)
if (!length(i0) || !length(i1)) stop("cannot locate the prior block in headerRF.txt")
par_names <- sub("^([^ ]+) .*$", "\\1", hdr[(i0 + 1):(i1 - 1)])
par_names <- par_names[grepl("^[A-Za-z]", par_names) & !grepl("[<>=]", par_names)]

stat_cols <- setdiff(names(prior), c("scenario", par_names))
# Constant or all-missing columns break lda(); drop them and say so.
keep <- vapply(prior[stat_cols], function(x) {
  x <- suppressWarnings(as.numeric(x)); sum(is.finite(x)) > 0 && stats::sd(x, na.rm = TRUE) > 0
}, logical(1))
if (any(!keep)) message("Dropping ", sum(!keep), " constant/empty statistics: ",
                        paste(utils::head(stat_cols[!keep], 8), collapse = ", "),
                        if (sum(!keep) > 8) " ..." else "")
stat_cols <- stat_cols[keep]
message("LDA on ", length(stat_cols), " summary statistics, ",
        nrow(prior), " prior draws, ", length(unique(prior$scenario)), " scenarios")

X <- as.data.frame(lapply(prior[stat_cols], as.numeric))
ok <- stats::complete.cases(X)
X  <- X[ok, , drop = FALSE]
g  <- factor(prior$scenario[ok])
if (nlevels(g) < 2) stop("the prior dump holds a single scenario; ",
                         "layer 1 needs them all (dump each with --only-scenario)")

fit <- MASS::lda(X, grouping = g)
proj <- function(df) {
  m <- as.data.frame(lapply(df[stat_cols], as.numeric))
  as.data.frame(stats::predict(fit, m)$x[, 1:2, drop = FALSE])
}

# --- the three layers ---------------------------------------------------------
sc_prior <- cbind(proj(prior[ok, , drop = FALSE]),
                  scenario = paste0("S", prior$scenario[ok]), layer = "prior")

# Thin for the scatter: 150k overplotted points hide exactly the structure the
# plot exists to show. The density contours below still use everything.
set.seed(1)
thin <- do.call(rbind, lapply(split(sc_prior, sc_prior$scenario), function(d)
  if (nrow(d) > max_pts) d[sample.int(nrow(d), max_pts), ] else d))

# statobs.txt is one header row of names and one row of values.
so_raw <- utils::read.table(statobs_f, header = TRUE, check.names = FALSE,
                            comment.char = "", stringsAsFactors = FALSE)
missing_stats <- setdiff(stat_cols, names(so_raw))
if (length(missing_stats))
  stop("statobs.txt lacks ", length(missing_stats), " of the statistics the LDA uses, ",
       "first: ", paste(utils::head(missing_stats, 5), collapse = ", "))
sc_obs <- cbind(proj(so_raw[1, , drop = FALSE]), scenario = "observed", layer = "observed")

sc_post <- NULL
if (length(post_files)) {
  post <- read_many(post_files)
  sc_post <- cbind(proj(post), scenario = paste0("S", winner), layer = "posterior")
  message("Posterior cloud: ", nrow(post), " draws from scenario ", winner)
} else {
  message("No refstats_S*.txt in ", post_dir, " -- layer 2 skipped. ",
          "It comes from the step-3 posterior-check run.")
}

# --- faceted layout -------------------------------------------------------
# One facet per candidate scenario, plus a final facet for the winner's
# posterior. EVERY facet carries the SAME gray background (the full pooled
# prior cloud, every scenario together) so a scenario's own distribution is
# read relative to the whole set, not in isolation -- an outlying scenario
# looks outlying, a central one looks central. The colored foreground in each
# facet is that facet's own draws, and the observed point (the diamond) is
# repeated identically in every panel because it is the one thing that never
# changes across scenarios.
#
# Layers with no "panel" column repeat automatically in every ggplot facet;
# that is what carries the gray background and the observed point without
# duplicating rows for each panel by hand.
panel_levels <- c(paste0("S", sort(unique(as.integer(sub("^S", "", sc_prior$scenario))))),
                  paste0("posterior (S", winner, ")"))

bg <- sc_prior  # the full prior cloud, undownsampled unless very large
if (nrow(bg) > 40000) bg <- bg[sample.int(nrow(bg), 40000), ]

fg <- thin
fg$panel <- factor(fg$scenario, levels = panel_levels)

if (!is.null(sc_post)) {
  post_panel <- sc_post
  post_panel$panel <- factor(paste0("posterior (S", winner, ")"), levels = panel_levels)
  fg <- rbind(fg, post_panel)
}
fg$panel <- factor(fg$panel, levels = panel_levels)

pal <- stats::setNames(grDevices::hcl.colors(length(panel_levels), "Dark 3"), panel_levels)

p <- ggplot2::ggplot() +
  ggplot2::geom_point(data = bg, ggplot2::aes(LD1, LD2),
                      colour = "grey75", size = 0.25, alpha = 0.15) +
  ggplot2::geom_point(data = fg, ggplot2::aes(LD1, LD2, colour = panel),
                      size = 0.45, alpha = 0.55) +
  ggplot2::scale_colour_manual(values = pal, guide = "none") +
  ggplot2::geom_point(data = sc_obs, ggplot2::aes(LD1, LD2),
                      shape = 23, size = 3, stroke = 1, fill = "white", colour = "black") +
  ggplot2::facet_wrap(~panel, ncol = min(4, length(panel_levels))) +
  ggplot2::labs(
    title = paste0(stage, ": each scenario's distribution against the full prior cloud"),
    subtitle = paste0("LDA fitted on ", length(stat_cols), " summary statistics; ",
                      "gray = every scenario pooled, colour = this panel, ",
                      "diamond = observed data (same point in every panel)"),
    x = "LD1", y = "LD2") +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(strip.background = ggplot2::element_rect(fill = "grey92"))

res_dir <- file.path(dir_abc_res, stage); dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
out_png <- file.path(res_dir, paste0("lda_", stage, sfx, ".png"))
ncol_facets <- min(4, length(panel_levels))
nrow_facets <- ceiling(length(panel_levels) / ncol_facets)
ggplot2::ggsave(out_png, p, width = 2.6 * ncol_facets + 1, height = 2.5 * nrow_facets + 0.8, dpi = 300)
message("Saved: ", out_png)

scores <- rbind(sc_prior, sc_post, sc_obs)
out_csv <- file.path(out_dir, paste0("lda_", stage, sfx, "_scores.csv"))
utils::write.csv(scores, out_csv, row.names = FALSE)
message("Saved: ", out_csv, " (", nrow(scores), " rows)")

# --- the number the plot is really reporting ----------------------------------
# Where the observed point falls in the posterior cloud, as a Mahalanobis
# distance and the fraction of posterior draws that are further out. Small
# fractions mean the observed data is in the tail of its own fitted model.
if (!is.null(sc_post)) {
  M  <- as.matrix(sc_post[, c("LD1", "LD2")])
  mu <- colMeans(M); S <- stats::cov(M)
  d_post <- stats::mahalanobis(M, mu, S)
  d_obs  <- stats::mahalanobis(as.matrix(sc_obs[, c("LD1", "LD2")]), mu, S)
  frac <- mean(d_post >= as.numeric(d_obs))
  message(sprintf(
    "Observed vs posterior cloud: Mahalanobis d2 = %.2f; %.1f%% of posterior draws lie further out",
    d_obs, 100 * frac))
}

# --- per-scenario table: how typical is the observed point under EACH scenario ---
# The same diagnostic used above for the posterior cloud, generalised to every
# panel: fit each scenario's own draws as a 2D normal in LD space and ask where
# the observed point falls in it. This is the numeric companion to the facets --
# a scenario whose panel visually contains the diamond should also show a high
# "pct farther" here, and one where the diamond sits in a corner should show a
# low one, whatever its forest vote.
panel_stats <- do.call(rbind, lapply(panel_levels, function(lv) {
  M <- if (grepl("^posterior", lv)) {
    if (is.null(sc_post)) return(NULL)
    as.matrix(sc_post[, c("LD1", "LD2")])
  } else {
    as.matrix(sc_prior[sc_prior$scenario == lv, c("LD1", "LD2"), drop = FALSE])
  }
  if (nrow(M) < 3) return(NULL)
  mu <- colMeans(M); S <- stats::cov(M)
  d2 <- tryCatch(as.numeric(stats::mahalanobis(as.matrix(sc_obs[, c("LD1","LD2")]), mu, S)),
                error = function(e) NA_real_)
  d_all <- tryCatch(stats::mahalanobis(M, mu, S), error = function(e) rep(NA_real_, nrow(M)))
  data.frame(panel = lv, n_draws = nrow(M),
            mahalanobis_d2_observed = round(d2, 3),
            pct_own_draws_farther = round(100 * mean(d_all >= d2, na.rm = TRUE), 1))
}))

# Fold in the forest vote and OOB class error when this stage_dir carries the
# real abcranger output (it does for every round actually sent to CCAD; it
# will not for a standalone LDA exploration run on a subset).
# Parsed by hand, not read.table: modelchoice_out.predictions' header has
# TWO-WORD column names ("selected model", "post proba") that read.table's
# whitespace tokenizer splits into extra header fields, so it counts 8 header
# tokens against 6 data columns and dies with "line 1 did not have 8 elements".
# The bash driver already works around exactly this by indexing fields from
# the end (winner_of/posterior_of in abc_diyabc.sh) rather than by name.
n_scen <- length(panel_levels) - 1L  # exclude the posterior panel
pred_f <- file.path(run_dir, "modelchoice_out.predictions")
if (file.exists(pred_f)) {
  pred_lines <- readLines(pred_f, warn = FALSE)
  # Row 1 is the header; row 2 is the OBSERVED dataset's own prediction (the
  # convention this whole pipeline uses -- see winner_of() in abc_diyabc.sh).
  fields <- as.numeric(strsplit(trimws(pred_lines[2]), "[[:space:]]+")[[1]])
  if (length(fields) >= n_scen) {
    votes <- fields[seq_len(n_scen)]
    vote_df <- data.frame(panel = paste0("S", seq_len(n_scen)), forest_vote = round(votes, 3))
    panel_stats <- merge(panel_stats, vote_df, by = "panel", all.x = TRUE)
  }
}
# The per-class confusion matrix is printed to abcranger's STDOUT (captured as
# abcranger.log by the driver), not to modelchoice_out.ooberror -- that file
# holds the OOB-error-vs-ntree convergence curve instead, a different number
# entirely. Both are looked for; abcranger.log wins when both exist.
oob_f <- file.path(run_dir, "modelchoice_out.confusion")
if (file.exists(oob_f)) {
  oob_lines <- readLines(oob_f, warn = FALSE)
  # Confusion-matrix rows are the ones literally beginning "predicted <k>";
  # there is no separate header row to skip over.
  conf_idx <- grep("^predicted", oob_lines)
  if (length(conf_idx) >= n_scen) {
    conf_idx <- conf_idx[seq_len(n_scen)]
    err <- vapply(oob_lines[conf_idx], function(ln) {
      f <- strsplit(trimws(ln), "[[:space:]]+")[[1]]
      as.numeric(f[length(f)])
    }, numeric(1), USE.NAMES = FALSE)
    err_df <- data.frame(panel = paste0("S", seq_len(n_scen)), oob_class_error = round(err, 3))
    panel_stats <- merge(panel_stats, err_df, by = "panel", all.x = TRUE)
  }
}

panel_stats <- panel_stats[match(panel_levels, panel_stats$panel), ]
out_tbl <- file.path(out_dir, paste0("lda_", stage, sfx, "_panel_table.csv"))
utils::write.csv(panel_stats, out_tbl, row.names = FALSE)
message("Saved: ", out_tbl)
message("
--- per-scenario table ---")
print(panel_stats, row.names = FALSE)
