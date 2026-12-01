# deme_popmaps.R  Sample lists for every deme of every fastsimcoal2 arena
# Revision item G2.4 (Molecular Ecology resubmission). See admin_docs/PLAN.md WP3.
#
# WHY THIS EXISTS AS ITS OWN STEP
#   The fsc2 model-selection lane needs an observed joint SFS per ARENA, and an
#   arena is just a set of demes. Module 16 only ever produced per-site allele
#   counts for the three country-level populations that carry the PBS scan
#   (Italy, Australia, USA), so eight more groups have to be cut before any
#   5-deme or sub-population spectrum can exist.
#
#   The group labels CANNOT come from 00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_subcountries.txt: that file
#   predates the two hand-patched sites and has no Australia_Canberra and no
#   USA_Florida rows at all (checked 2026-08-30 -- it lists 8 labels, both
#   missing). They come from `points_subr` in 00_config.R, which is the KML
#   polygon join plus those two patches, and is the SAME source abc_design.R
#   uses to cut the DIYABC stages. Using anything else would mean the two model
#   selectors are not looking at the same populations.
#
# Inputs:  config: points_subr
# Outputs: 00_shared_preProcessingAndAnalysis/01_data/popmaps/demes/samples_<GROUP>.txt   (one sample ID per line)
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/demes/arenas.json           (arena -> ordered demes)

source("project_tools/config.R")

dir_pm <- dir_deme_popmaps
dir.create(dir_pm, recursive = TRUE, showWarnings = FALSE)

# --- Group definitions -------------------------------------------------------
# A group is one fsc2 deme. `level` says which column of points_subr labels it;
# Italy is pooled from its two metapopulations in the sub-population arenas so
# that the native reference is the same population in all three arenas.
groups <- list(
  Spain              = list(level = "Country", labels = "Spain"),
  France             = list(level = "Country", labels = "France"),
  Italy              = list(level = "Country", labels = "Italy"),
  Australia          = list(level = "Country", labels = "Australia"),
  USA                = list(level = "Country", labels = "USA"),
  Australia_West     = list(level = "Name",    labels = "Australia_West"),
  Australia_East     = list(level = "Name",    labels = "Australia_East"),
  Australia_Canberra = list(level = "Name",    labels = "Australia_Canberra"),
  USA_Florida        = list(level = "Name",    labels = "USA_Florida"),
  USA_east           = list(level = "Name",    labels = "USA_east"),
  USA_midWest        = list(level = "Name",    labels = "USA_midWest")
)

# --- Arenas ------------------------------------------------------------------
# DEME ORDER IS PART OF THE CONTRACT. fsc2_sfs.py --pops and the .tpl's deme
# indices must agree with this order, and fsc2 names its observed spectra by
# index (_jointMAFpopJ_I.obs), so reordering silently transposes the data.
# Likelihoods are comparable only WITHIN an arena -- never across.
arenas <- list(
  A0 = c("Italy", "Australia", "USA"),                       # existing control
  A1 = c("Spain", "France", "Italy", "Australia", "USA"),    # main
  A2 = c("Italy", "Australia_West", "Australia_East", "Australia_Canberra"),
  A3 = c("Italy", "USA_Florida", "USA_east", "USA_midWest")
)

# --- Write one sample list per group -----------------------------------------
n_by_group <- integer(0)
for (g in names(groups)) {
  spec <- groups[[g]]
  ids  <- points_subr$id[points_subr[[spec$level]] %in% spec$labels]
  if (length(ids) == 0)
    stop("Group '", g, "': no samples matched ", spec$level, " in ",
         paste(spec$labels, collapse = "/"),
         ".\nAvailable: ", paste(sort(unique(points_subr[[spec$level]])),
                                 collapse = ", "))
  out <- file.path(dir_pm, paste0("samples_", g, ".txt"))
  # "wb" => LF. bcftools -S reads this under WSL; a trailing \r makes every
  # sample name miss and bcftools reports "subsetting has removed all samples",
  # which is the same CRLF trap sweepfinder.sh documents for its popmap.
  con <- file(out, "wb"); writeLines(sort(ids), con); close(con)
  n_by_group[g] <- length(ids)
  message(sprintf("  %-20s %3d samples -> %s", g, length(ids), basename(out)))
}

# Every arena's demes must be disjoint, or a sample would contribute to two
# demes of the same spectrum and the joint SFS would be nonsense.
for (a in names(arenas)) {
  ids <- lapply(arenas[[a]], function(g)
    points_subr$id[points_subr[[groups[[g]]$level]] %in% groups[[g]]$labels])
  if (anyDuplicated(unlist(ids)))
    stop("Arena ", a, ": demes overlap -- a sample appears in more than one.")
  message(sprintf("  arena %s: %d demes, %d individuals (%s)",
                  a, length(ids), length(unlist(ids)),
                  paste(vapply(ids, length, 1L), collapse = "/")))
}

meta <- list(built = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
             arenas = arenas,
             n_by_group = as.list(n_by_group),
             # The three that module 16 already produced; fsc2_ac.sh reuses
             # their all_sites_ac.tsv instead of paying the whole-VCF pass again.
             reused_from_module_16 = c("Italy", "Australia", "USA"))
con <- file(file.path(dir_pm, "arenas.json"), "wb")
writeLines(jsonlite::toJSON(meta, auto_unbox = TRUE, pretty = TRUE), con)
close(con)
message("Saved: ", file.path(dir_pm, "arenas.json"))
message("deme_popmaps.R completed successfully")
