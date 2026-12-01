# scan_config.R  Light config for the harmonized genomic scans (runs on CCAD)
# project_tools/config.R loads sf, snpR, GOfuncR, ggtree... and the sample metadata,
# none of which the scans use and most of which CCAD lacks. This file evaluates
# ONLY the top-level assignments the scans need, taken from config.R itself, so the
# values still have a single source of truth. Needs dplyr (+ Matrix, ggplot2 in the
# scripts that use them).

suppressPackageStartupMessages(library(dplyr))
.need <- c("fst_clamp_opts", "fst_clamp", "clamp_tag", "clamp_sfx", "clamp_fst", "clamp_pbs",
           "params", "repeat_mask_opts", "repeat_mask", "mask_tag", "mask_var", "repeat_keep",
           "x_chrom", "path_sex", "females", "dir_allele_counts", "dir_pop_maf05", "dir_repeat_mask",
           "chrom_levels", "pbs_drop_chroms", "sf_chroms", "ana_dir")
local({
  for (e in parse("project_tools/config.R", keep.source = FALSE)) {
    if (is.call(e) && as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% .need)
      tryCatch(eval(e, globalenv()), error = function(err)
        message("scan_config: skipped ", as.character(e[[2]]), " (", conditionMessage(err), ")"))
  }
})
miss <- setdiff(.need[!.need %in% c("fst_clamp_opts", "clamp_sfx", "clamp_fst", "clamp_pbs", "clamp_tag")],
                ls(globalenv()))
if (length(miss)) stop("scan_config: not found in config.R: ", paste(miss, collapse = ", "))
