# bp_sets.R  Where each BayPass deme set lives in the repo (sourced by the shared scripts).
# demes9 is canonical (baypass/pop_contrasts/); demes7b failed (inflated null, zz_legacy/);
# the other configurations (demes9_r80mac3 included) are sensitivity checks (zz_exploratory/deme_sets/), and so is
# the cross-set table folder "comparisons". Remote/staging copies stay flat (<root>/<set>/).
bp_root <- "05_selection/scans/baypass"
bp_dir <- function(set, ...) {
  rel <- switch(set, demes9 = "pop_contrasts", demes7b = "zz_legacy/demes7b",
                file.path("zz_exploratory/deme_sets", set))
  file.path(bp_root, rel, ...)
}
