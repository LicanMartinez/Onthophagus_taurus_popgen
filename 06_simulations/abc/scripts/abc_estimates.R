# abc_estimates.R  Collect the canonical ABC results (rounds R1-R3) into tables.
#
# Step 2 of the per-round pipeline (admin_docs/notes_wp3_abc_state.md section 6.1)
# leaves one estim_<param>.{predictions,oobstats,predweights} set per parameter in
# each round's run/ directory. This script reads them all, attaches the prior each
# parameter was drawn from (parsed from the round's headerRF.txt), and applies the
# identifiability criterion of section 6.4/6.5.3: the width of the 90% interval
# as a fraction of the width of the prior, IN THE PRIOR'S OWN SCALE (log for LU,
# linear for UN), cut at 0.70. NMAE is reported but does not decide -- a parameter
# drawn from a narrow prior has a small NMAE without the data saying anything.
#
# Only R1-R3 are canonical (decision D5 in admin_docs/PLAN.md). R4.x and R5 stay
# exploratory and are not read here.
#
# Inputs (06_simulations/abc/files/<stage>/run/, plus run/estim/ for R1):
#   estim_<p>.predictions  median and 5/95% quantiles of the posterior
#   estim_<p>.oobstats     prior NMAE and 90% coverage
#   headerRF.txt           prior of each parameter
#   modelchoice_out.{predictions,ooberror}
# Outputs (06_simulations/abc/files/):
#   abc_estimates_R1R3.csv      one row per round x parameter
#   abc_modelchoice_R1R3.csv    one row per round x scenario (votes, winner)
#   abc_bottlenecks_R2R3.csv    the founding events of Australia and North America
#
#   Rscript 06_simulations/abc/scripts/abc_estimates.R

source("project_tools/config.R")

# Round -> winning scenario and where its estimation files live. The winners are
# the model-choice results (R1 S4, R2 S1, R3 S4); R1's full estimation set is the
# Mulatona job 297675 copy under run/estim/.
rounds <- list(
  R1 = list(scen = 4, dir = file.path(dir_abc, "R1", "run", "estim")),
  R2 = list(scen = 1, dir = file.path(dir_abc, "R2", "run")),
  R3 = list(scen = 4, dir = file.path(dir_abc, "R3", "run"))
)

# Biological meaning of each parameter, for the tables and figures.
param_label <- c(
  N1 = "Ne Spain", N2 = "Ne France", N3 = "Ne Italy", N4 = "Ne Australia",
  N5 = "Ne North America", rs = "Italian fraction of France",
  tm1 = "France-Italy divergence", tm2 = "Spain-Italy divergence",
  ti = "Australia founding", tb = "Australia bottleneck end",
  Nb = "Australia founder Ne",
  tiA = "Australia founding", tbA = "Australia bottleneck end",
  NbA = "Australia founder Ne",
  tiU = "North America founding (from Australia)",
  tbU = "North America bottleneck end", NbU = "North America founder Ne")

read_priors <- function(header) {
  x <- readLines(header, warn = FALSE)
  m <- regmatches(x, regexec("^(\\S+) ([NTA]) (UN|LU|LN|NO)\\[([^,]+),([^,]+),", x))
  m <- m[lengths(m) == 6]
  data.frame(param = sapply(m, `[`, 2), kind = sapply(m, `[`, 3),
             shape = sapply(m, `[`, 4),
             prior_lo = as.numeric(sapply(m, `[`, 5)),
             prior_hi = as.numeric(sapply(m, `[`, 6)))
}

read_pred <- function(f) {
  v <- scan(f, skip = 2, quiet = TRUE)
  c(mean = v[1], median = v[2], q05 = v[3], q95 = v[4])
}

read_oob <- function(f) {
  x <- readLines(f, warn = FALSE)
  grab <- function(pat) {
    l <- grep(pat, x, value = TRUE)[1]
    as.numeric(sub(".*:\\s*", "", l))
  }
  # The "median taken as point estimate" block of the GLOBAL (prior) errors is the
  # one the notes quote; it is the second NMAE line of the file.
  nmae <- as.numeric(sub(".*:\\s*", "", grep("NMAE", x, value = TRUE)[2]))
  c(nmae = nmae, cover90 = grab("90% coverage"))
}

est <- do.call(rbind, lapply(names(rounds), function(st) {
  r <- rounds[[st]]
  pri <- read_priors(file.path(r$dir, "headerRF.txt"))
  pf <- list.files(r$dir, "^estim_.+[.]predictions$", full.names = TRUE)
  do.call(rbind, lapply(pf, function(f) {
    p <- sub("^estim_(.+)[.]predictions$", "\\1", basename(f))
    pr <- read_pred(f)
    oo <- read_oob(sub("predictions$", "oobstats", f))
    data.frame(stage = st, scenario = r$scen, param = p, t(pr), t(oo))
  })) |> merge(pri, by = "param", all.x = TRUE)
}))

# Identifiability: width of the 90% interval over width of the prior, in the
# prior's own scale.
est$rel_width <- with(est, ifelse(shape == "LU",
  (log(q95) - log(q05)) / (log(prior_hi) - log(prior_lo)),
  (q95 - q05) / (prior_hi - prior_lo)))
est$identified <- est$rel_width < 0.70
est$label <- unname(param_label[est$param])
est <- est[order(est$stage, est$param), c("stage", "scenario", "param", "label",
  "median", "q05", "q95", "mean", "shape", "prior_lo", "prior_hi", "rel_width",
  "identified", "nmae", "cover90")]
write.csv(est, file.path(dir_abc, "abc_estimates_R1R3.csv"), row.names = FALSE)

# --- model choice -------------------------------------------------------------
mc <- do.call(rbind, lapply(names(rounds), function(st) {
  d <- file.path(dir_abc, st, "run")
  x <- read.table(file.path(d, "modelchoice_out.predictions"), header = FALSE,
                  skip = 1, nrows = 1)
  nsc <- ncol(x) - 2
  # One OOB error per number of trees; the last line is the full forest.
  oob <- tail(scan(file.path(d, "modelchoice_out.ooberror"), quiet = TRUE), 1)
  data.frame(stage = st, scenario = seq_len(nsc), votes = unlist(x[1, 1:nsc]),
             winner = seq_len(nsc) == x[1, nsc + 1], post_proba = x[1, nsc + 2],
             oob_error = oob)
}))
write.csv(mc, file.path(dir_abc, "abc_modelchoice_R1R3.csv"), row.names = FALSE)

# --- founding events of the two invasions --------------------------------------
# R2 is the round that dates Australia alone; R3 re-estimates Australia's arm
# under the two-invasion model and dates North America. Times are generations
# before sampling (~2020), the same axis GONE uses -- so the GONE calibration
# compares them without any voltinism assumption.
bn <- est[est$param %in% c("ti", "tb", "Nb", "N4", "tiA", "tbA", "NbA",
                           "tiU", "tbU", "NbU", "N5"), ]
bn$range <- ifelse(bn$param %in% c("tiU", "tbU", "NbU", "N5"), "North America", "Australia")
bn$event <- sub("^(ti|tb|Nb|N)[AU]?[45]?$", "\\1", bn$param)
bn$event <- c(ti = "founding time (gen)", tb = "bottleneck end (gen)",
              Nb = "founder Ne", N = "current Ne")[bn$event]
write.csv(bn[order(bn$range, bn$stage, bn$param), ],
          file.path(dir_abc, "abc_bottlenecks_R2R3.csv"), row.names = FALSE)

message("ABC estimates:")
print(est[, c("stage", "param", "median", "q05", "q95", "rel_width", "identified")],
      row.names = FALSE, digits = 3)
message("Model choice winners:")
print(mc[mc$winner, ], row.names = FALSE)
