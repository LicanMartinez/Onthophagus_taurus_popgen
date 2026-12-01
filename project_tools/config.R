# =============================================================================
# config.R  Shared setup for all Onthophagus taurus analysis scripts
# =============================================================================
# Source this at the top of every analytical script:
#   source("project_tools/config.R")
# The working directory MUST be the repo root Onthophagus/ (where the .Rproj
# lives). Run scripts with, e.g.:
#   Rscript 02_structure/pca_global/scripts/pca_global.R      (from .../Onthophagus)
#
# This file is the single source of truth for: libraries, input/output paths,
# tunable parameters (`params`), colour palettes, the sample metadata, and the
# shared helper functions. Do NOT hardcode a path or a parameter in an
# individual script  add it here. Layout: one directory per branch of analysis
# (see REORG_PROTOCOL.md); 00_shared_preProcessingAndAnalysis/ is read-only for
# every other branch.
# =============================================================================

# --- Libraries ---------------------------------------------------------------
# dplyr is loaded LAST so its verbs (select / filter / rename / mutate) win over
# masks from GenomicRanges / IRanges / S4Vectors / DESeq2 on the search path.

suppressPackageStartupMessages({
  library(ggplot2)
  library(sf)
  library(gt)
  library(ggrepel)
  library(scales)
  library(ggh4x)
  library(stringr)
  library(pheatmap)
  library(ggtree)
  library(ggpubr)
  library(snpR)
  library(GenomicRanges)
  library(IRanges)
  library(GOfuncR)
  library(ggnewscale)
  library(tidyr)
})

# conflicted (if attached) errors on every masked base fn; drop it and rely on
# load-order masking + the dplyr-last rule.
if ("package:conflicted" %in% search()) {
  try(detach("package:conflicted", unload = TRUE), silent = TRUE)
}
suppressPackageStartupMessages(library(dplyr))

# Make pandoc discoverable for gtsave(.docx) when running head-less via Rscript.
# RStudio bundles pandoc but does not export it to the command-line environment,
# so auto-detect it and set RSTUDIO_PANDOC (honoured by gt / rmarkdown).
if (nchar(Sys.getenv("RSTUDIO_PANDOC")) == 0) {
  pandoc_candidates <- c(
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
    "C:/Program Files/RStudio/bin/quarto/bin/tools",
    "C:/Program Files/Quarto/bin/tools",
    Sys.getenv("QUARTO_PANDOC"))
  for (pc in pandoc_candidates) {
    if (nchar(pc) && file.exists(file.path(pc, "pandoc.exe"))) {
      Sys.setenv(RSTUDIO_PANDOC = pc)
      break
    }
  }
}

# --- Input paths (relative to the repo root) -------------------------------------

path_ods                <- "00_shared_preProcessingAndAnalysis/01_data/metadata/Specimens extracted_CDGenomics_.ods"
path_popmap_sites       <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_sites.txt"
path_subregions_kml     <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/Subregions.kml"
path_popmap_subcountries<- "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_subcountries.txt"   # written by 00_shared_preProcessingAndAnalysis/01_data/scripts/subregion_popmap.R

# Stacks `populations` output sets (external step; see 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations.sh)
dir_pop_maf05           <- "00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192"       # neutral (maf>=5%)
dir_pop_maf01           <- "00_shared_preProcessingAndAnalysis/02_populations/populations_maf1_R95_all192"       # selection (maf>=1%)
dir_pop_usa             <- "00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_usa103"    # intra-continental USA
dir_pop_aus             <- "00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_aus38"

# G1.1: one SNP per RAD locus (--write-single-snp), same maf/R filters as the
# neutral set, plus the LD-pruning grid built on top of it. See
# 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations_singleSNP.sh. NOTE this is an INDEPENDENT Stacks run:
# its 15,773 SNPs are NOT a subset of dir_pop_maf05's 43,527 -- the pruned lists
# index THIS set's markers only.
dir_pop_single          <- "00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192_singleSNP"

# G2.3/G2.4 (modules 21/22): the DIYABC export. R=1 (a SNP must be genotyped in
# EVERY individual) because DIYABC-RF has no missing-data code for SNPs -- it
# would treat a gap as a genotype. 192 individuals x 9,735 loci.
dir_pop_maf01_R1        <- "00_shared_preProcessingAndAnalysis/02_populations/populations_maf1_R100_all192"

# ADMIXTURE inputs (external step; see 02_structure/admixture/scripts/admixture.sh).
# NOTE (preserved quirk of OT_popgen_4): the per-K Q matrices are read from
# mac1_R95/, while the sample order (.nosex) and log-likelihood table are read
# from maf05_R95/. Both dirs contain the files, so this is reproduced as-is.
dir_admix_Q             <- "00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192"
# Reorg v2 (2026-10-14): ADMIXTURE/RADpainter products were moved OUT of the Stacks runs
# (rule 1: 02_structure must not write into 00_shared) into <analysis>/files/<dataset>/.
# dir_admix_Q is KEPT pointing at the mac1 Stacks run because neutral_noncoding.R reads
# populations.log through it. ADMIXTURE runs live one per SNP set in
# 02_structure/admixture/files/<set>_R95_all192/ (Q, P, logs, .nosex of that same run);
# OT_ADMIX_SET picks the set (maf5 = canonical structure set; mac1, mac2, maf1 = sensitivity).
# Until 2026-10-21 the "maf05" barplot read the mac1 Q files by mistake.
admix_set               <- Sys.getenv("OT_ADMIX_SET", "maf5")
dir_admix_set           <- function(set = admix_set)
  file.path("02_structure/admixture/files", paste0(set, "_R95_all192"))

# fineRADstructure / RADpainter (external step; see 02_structure/radpainter/scripts/radpainter.sh)
path_rp_chunkfile       <- "02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.out"
path_rp_mcmc            <- "02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.mcmc.xml"
path_rp_tree            <- "02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.mcmcTree.xml"
path_finestructure_lib  <- "project_tools/software/fineRADstructure/FinestructureLibrary.R"

# Gene models / annotation / GO
path_gtf                <- "00_shared_preProcessingAndAnalysis/01_data/genome_annotation/Otau3.gtf"                     # Davidson & Moczek 2024 models
path_best_hits          <- "00_shared_preProcessingAndAnalysis/01_data/genome_annotation/Otau_best_hits.txt"
path_go_idmapping       <- "00_shared_preProcessingAndAnalysis/01_data/genome_annotation/GO_terms/idmapping_2024_08_14.tsv"
path_uniref_uniques     <- "00_shared_preProcessingAndAnalysis/01_data/genome_annotation/uniref_uniques.txt"           # written by 11
path_selected_regions   <- "00_shared_preProcessingAndAnalysis/01_data/natural_selected_regions/selected_regions_branchs.txt"

# Repeat annotation (Davidson & Moczek 2024: RepeatModeler2 library + RepeatMasker 4.1.1 -s)
dir_davidson_dryad      <- "00_shared_preProcessingAndAnalysis/01_data/genome_annotation/PhilipDavidson2024_data/doi_10_5061_dryad_wdbrv15t8__v20240304"
path_repeats_gff        <- file.path(dir_davidson_dryad, "Otau_repeats.gff.gz")   # coordinates (family names only)
path_repeats_lib        <- file.path(dir_davidson_dryad, "Otau_repeats.fa")       # family -> class (#Class/Subclass in headers)

# RNAseq (external STAR step; see 00_shared_preProcessingAndAnalysis/00_preCalling/star/scripts/star.sh)
path_star_counts        <- "00_shared_preProcessingAndAnalysis/01_data/rnaseq_STAR_counts/all_samples_gene_counts_strR.tsv"

# --- WSL paths (external Linux tools) ----------------------------------------
# GONE, Stairway Plot 2 and SweepFinder2 are Linux binaries run from WSL, so
# anything an R module writes FOR them (a blueprint, a parameter file) has to
# carry WSL-side paths, not Windows ones. Kept here so no module hardcodes them.
#
# Third-party binaries are shared with the Bombus project rather than duplicated;
# the GONE binaries there were recompiled locally because the distributed ones
# segfault on WSL2.
wsl_analysis_root <- "/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus"
wsl_software      <- "/mnt/d/Lican/uni/Doctorado/Workspace/Bombus_popgen/0_SharedAnalysis/assets/software"
wsl_sp2_dir       <- file.path(wsl_software, "stairway_plot_v2.1.1/stairway_plot_es")
wsl_gone_dir      <- file.path(wsl_software, "GONE/Linux")
wsl_plink         <- file.path(wsl_software, "plink1.9/plink")

# Scratch on the WSL native filesystem. /mnt/d goes through the 9P bridge, which
# is punishingly slow for the many-small-file I/O that SP2 (~1200 java runs) and
# GONE generate -- and D: only has ~20 GB free. Heavy intermediates live here and
# only the small summaries get copied back to results/.
wsl_scratch       <- "/home/lican/ot_demog"

# --- Output paths ------------------------------------------------------------
# Publication-final figures/tables go to the manuscript assets dir; per-module
# intermediates and working outputs go to results/NN_*/.
#
# As of the Molecular Ecology revision (2026-07), all NEW figures/tables produced
# by the pipeline go to manuscript/Resubmission/assets/ (a sibling of
# manuscript/Submission/, which is now frozen as the record of the original
# submission). Do not write revision-era outputs back into Submission/assets/.

assets_dir <- "manuscript/Resubmission/assets"

# --- Fst/PBS clamp variant switch (revision item G1.2) ------------------------
# Reviewer 1 flagged negative Fst/PBS values in Fig 4. Negative Weir & Cockerham
# Fst is estimation noise, and the standard convention is to set it to 0 -- but
# WHERE to clamp changes the result, so the pipeline can produce each variant
# into its own results tree and the choice is made by comparing them.
#
#   OT_FST_CLAMP=none     (default) no clamping -- reproduces the submitted run
#                         byte-for-byte; every path below is unchanged.
#   OT_FST_CLAMP=fst      per-SNP Fst -> pmax(.,0) BEFORE the Gaussian smoothing
#                         (module 10) and on the Fst columns feeding PBS.
#   OT_FST_CLAMP=fst_pbs  the above, PLUS the three *_PBS columns clamped.
#                         NOTE this propagates into *_PBSn1 and *_PBE, which are
#                         derived from *_PBS (and from median(*_PBS)).
#
# Set it per-run, never by editing this file:
#   OT_FST_CLAMP=fst Rscript 05_selection/scans/other_metrics/zz_legacy_v0/fst_pbs/scripts/selection_scan.R
fst_clamp_opts <- c("none", "fst", "fst_pbs")
fst_clamp <- Sys.getenv("OT_FST_CLAMP", "none")
if (!fst_clamp %in% fst_clamp_opts) {
  stop("OT_FST_CLAMP must be one of: ", paste(fst_clamp_opts, collapse = ", "),
       " (got '", fst_clamp, "')")
}

# Suffix appended to the clamp-dependent output dirs / asset filenames. Empty
# for the default, so the canonical paths stay exactly as they were.
clamp_sfx <- if (identical(fst_clamp, "none")) "" else paste0("__", fst_clamp)

# Directory tag: all three variants are marked, none is the unmarked default
# (so a script that forgets the switch cannot read one variant under another's name).
clamp_tag <- c(none = "_clampNone", fst = "_clampFst", fst_pbs = "_clampFstPbs")[[fst_clamp]]

# sfx("candidates.rds") -> "candidates__fst.rds" when a clamp is active.
sfx <- function(fname) {
  if (!nzchar(clamp_sfx)) return(fname)
  ext <- tools::file_ext(fname)
  if (!nzchar(ext)) return(paste0(fname, clamp_sfx))
  sub(paste0("\\.", ext, "$"), paste0(clamp_sfx, ".", ext), fname)
}

# Per-analysis layout (reorg v2, 2026-10-14): <branch>/<analysis>/{scripts,files,results}.
# dir_<x> = files/ (anything a script reads back: .rds, tables, tool outputs);
# dir_<x>_res = results/ (figures and documents only a person looks at). The dir_<x>
# names are unchanged from the branch-level layout, so readers did not have to change.
# ana_dir() builds both handles (and creates them) for new analyses.
ana_dir <- function(branch, analysis, variant = NULL) {
  base <- file.path(branch, analysis)
  sub_ <- if (is.null(variant)) character(0) else variant   # no %||%: base R < 4.4
  d <- list(files   = do.call(file.path, as.list(c(base, "files",   sub_))),
            results = do.call(file.path, as.list(c(base, "results", sub_))))
  for (p in d) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  d
}

dir_chr5_sex <- "01_samples/chr5_sex_check/files"; dir_chr5_sex_res <- "01_samples/chr5_sex_check/results"
dir_geo_maps <- "01_samples/geo_maps/files"
dir_admixture <- "02_structure/admixture/files"; dir_admixture_res <- "02_structure/admixture/results"
dir_snpr <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects"
dir_pca_global <- "02_structure/pca_global/files"; dir_pca_global_res <- "02_structure/pca_global/results"
dir_summary_stats <- "03_summaryStats/summary_stats_global/files"; dir_summary_stats_res <- "03_summaryStats/summary_stats_global/results"
dir_radpainter <- "02_structure/radpainter/files"; dir_radpainter_res <- "02_structure/radpainter/results"
dir_intracont_usa <- "02_structure/intracont_usa/files"; dir_intracont_usa_res <- "02_structure/intracont_usa/results"
dir_intracont_aus <- "02_structure/intracont_australia/files"; dir_intracont_aus_res <- "02_structure/intracont_australia/results"
dir_neutral_composite <- "02_structure/neutral_composite/files"; dir_neutral_composite_res <- "02_structure/neutral_composite/results"
dir_gene_models <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models"
dir_go_enrichment <- "05_selection/zz_legacy_geneLevel/GO_enrichment/files"; dir_go_enrichment_res <- "05_selection/zz_legacy_geneLevel/GO_enrichment/results"
dir_rnaseq_de <- "05_selection/transcriptomics/zz_legacy/files"; dir_rnaseq_de_res <- "05_selection/transcriptomics/zz_legacy/results"
# sweepfinder variants = sweepfinder.sh TAG (Xexcl, Xhap, *_no5). The paper figures still read
# Xdiploid: the pre-D6 run, chr8 counted as DIPLOID (was the unmarked sweepfinder/ dir).
dir_sweepfinder <- "05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/files/Xdiploid"; dir_sweepfinder_res <- "05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/results/Xdiploid"
dir_sweepfinder_grid <- "05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/files/grid"

# Clamp-dependent (see the G1.2 switch above): these three hold PBS-derived
# products, so each clamp variant gets its own tree and nothing is overwritten.
clamp_var <- sub("^_", "", clamp_tag)   # variant subdir: clampNone | clampFst | clampFstPbs
dir_selection_scan <- file.path("05_selection/scans/other_metrics/zz_legacy_v0/fst_pbs/files", clamp_var); dir_selection_scan_res <- file.path("05_selection/scans/other_metrics/zz_legacy_v0/fst_pbs/results", clamp_var)
dir_gene_pbs <- file.path("05_selection/zz_legacy_geneLevel/gene_level_pbs/files", clamp_var); dir_gene_pbs_res <- file.path("05_selection/zz_legacy_geneLevel/gene_level_pbs/results", clamp_var)
dir_pbs_candidates <- file.path("05_selection/zz_legacy_geneLevel/pbs_candidates/files", clamp_var); dir_pbs_candidates_res <- file.path("05_selection/zz_legacy_geneLevel/pbs_candidates/results", clamp_var)

# Revision-era modules (Molecular Ecology resubmission)
dir_ld_prune <- "02_structure/ld_prune_robustness/files"; dir_ld_prune_res <- "02_structure/ld_prune_robustness/results" # G1.1 LD-pruning robustness of structure
dir_seq_qc <- "01_samples/seq_qc/files"          # G1.3 sequencing/coverage QC
dir_summary_stats_ci <- "03_summaryStats/summary_stats_ci/files" # G1.6 bootstrap CIs on diversity
dir_neutral_noncoding  <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding"   # G2.2 coding-excluded neutral set
dir_sfs  <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/sfs"        # G2.1 folded SFS + SP2 blueprints
# Per-population allele counts (CHROM POS AC AN) at every mac1_R95 site, from
# allele_counts.sh (WSL). Read by neutral_noncoding.R, folded_sfs.R, sweepfinder.sh
# and fsc2_ac.sh -- which is why it is basal and not inside 05_selection.
dir_allele_counts <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts"
# Repeat-overlap tables for every SNP set + per-window repeat density (repeat_mask.R)
dir_repeat_mask <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/repeat_mask"
# Per-deme sample lists + arenas.json (deme_popmaps.R). Read by GONE (04) and fsc2/DIYABC (06).
dir_deme_popmaps  <- "00_shared_preProcessingAndAnalysis/01_data/popmaps/demes"
dir_gone  <- "04_demography/gone/files/countries"              # G2.1a recent Ne (LD-based)
dir_gone_subpops <- "04_demography/gone/files/subpops"     # G2.1a/D2 GONE per deme (Wahlund test)
dir_gone_calib <- "04_demography/gone/files/calib"         # D2: cM/Mb calibrated by the ABC founding times
# OT_GONE_TAG ("_noX" default | "" | _noX_no5) points the subpops/calib dirs at a chromosome-subset variant.
# Canonical = _noX (2026-10-14): GONE assumes diploid autosomes, chr8 is the X (D6). "" = pre-D6 run with chr8.
gone_tag <- Sys.getenv("OT_GONE_TAG", "_noX")
dir_gone_subpops <- paste0(dir_gone_subpops, gone_tag); dir_gone_calib <- paste0(dir_gone_calib, gone_tag)
# Figures of each GONE variant: same variant tag under gone/results/ (reorg v2)
dir_gone_res <- sub("/files/", "/results/", dir_gone, fixed = TRUE)
dir_gone_subpops_res <- sub("/files/", "/results/", dir_gone_subpops, fixed = TRUE)
dir_gone_calib_res <- sub("/files/", "/results/", dir_gone_calib, fixed = TRUE)
dir_stairway  <- "04_demography/stairway_sp2/zz_legacy/out"  # LEGACY 2026-10-12: replaced by GONE calibrated with ABC (D2-bis);      # G2.1b Ne trajectory (SFS-based)
# G2.3/G2.4. Both 21_* modules (design + model choice) share one tree because
# they are two halves of one artefact: the headers/priors that were simulated
# and the votes that came back must never drift apart.
dir_abc  <- "06_simulations/abc/files"; dir_abc_res <- "06_simulations/abc/results"     # G2.3 DIYABC-RF nested model choice
dir_fsc2  <- "06_simulations/fsc2/files"; dir_fsc2_res <- "06_simulations/fsc2/results" # G2.4 fastsimcoal2 parameter estimation
dir_consensus <- "04_demography/consensus/files"; dir_consensus_res <- "04_demography/consensus/results" # ABC x GONE x fsc2 on common axes
dir_convergence  <- "05_selection/zz_legacy_geneLevel/convergence/files"; dir_convergence_res <- "05_selection/zz_legacy_geneLevel/convergence/results"        # G1.9/G2.4 parallel convergence vs genomic non-homology
dir_overnight <- "project_tools/out/overnight"      # unattended-batch logs + REPORT.md
dir_pcadapt <- "05_selection/scans/other_metrics/pcadapt/files"; dir_pcadapt_res <- "05_selection/scans/other_metrics/pcadapt"   # pcadapt intra-USA scan (figures loose, as in scans/)

for (d in c(dir_geo_maps, dir_admixture, dir_snpr, dir_pca_global, dir_summary_stats, dir_radpainter, dir_intracont_usa, dir_intracont_aus,
            dir_neutral_composite, dir_selection_scan, dir_gene_models, dir_gene_pbs, dir_pbs_candidates, dir_go_enrichment, dir_rnaseq_de, dir_sweepfinder, dir_sweepfinder_grid,
            dir_ld_prune, dir_seq_qc, dir_summary_stats_ci, dir_neutral_noncoding, dir_sfs, dir_gone, dir_gone_subpops, dir_gone_calib, dir_stairway,
            dir_abc, dir_fsc2, dir_consensus, dir_consensus_res, dir_convergence, dir_overnight, dir_repeat_mask, dir_pcadapt,
            dir_chr5_sex, dir_chr5_sex_res, dir_summary_stats_res, dir_admixture_res, dir_pca_global_res,
            dir_radpainter_res, dir_intracont_usa_res, dir_intracont_aus_res, dir_neutral_composite_res, dir_ld_prune_res,
            dir_abc_res, dir_fsc2_res, dir_gone_res, dir_gone_subpops_res, dir_gone_calib_res,
            dir_go_enrichment_res, dir_rnaseq_de_res, dir_sweepfinder_res, dir_selection_scan_res,
            dir_gene_pbs_res, dir_pbs_candidates_res, dir_convergence_res)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Clamp-aware: a variant run writes "PCA_global__fst.pdf", so an exploratory
# clamp run can never silently overwrite the canonical manuscript asset.
# Module figures/tables go to their branch out/ dir (file.path(dir_<x>, fname));
# manuscript/Resubmission/assets/ holds only the renderers' figures/ and tables/.

# --- Pipeline parameters (single source of truth) ----------------------------
# Modify tunables here, NOT inside individual modules.

params <- list(
  # Harmonized genomic scans (D8, 2026-10-15; 05_selection/scans/README.md):
  # one grid per sigma for every track. Gaussian tracks: sd = sigma, cut at 3 sigma.
  # Fixed tracks (CLR, LD, Tajima's D): centre +/- scan_fixed_radius * sigma.
  scan_sigmas_kb    = c(10, 25, 50, 100),
  scan_step_frac    = 0.5,     # step = sigma / 2
  scan_fixed_radius = 2,       # fixed windows: radius 2 sigma (width 4 sigma)
  scan_min_sites    = 5,       # windows with fewer sites -> NA
  scan_mac          = 2,       # sites: global minor-allele count >= 2 (no maf filter)
  scan_n_null       = 20000,   # bootstrap null windows per compartment
  dcms_n_perm       = 2000,    # circular-rotation permutations (as B. dahlbomii)
  dcms_fdr          = 0.05,

  # pcadapt intra-USA scan (05_selection/scans/other_metrics/pcadapt/). K from the scree/score
  # plots (K_max PCs are fitted first); LD clumping in SNP-count windows so the PCs
  # are not driven by linked blocks; maf computed within North America.
  pcadapt_K          = 2,
  pcadapt_K_max      = 10,
  pcadapt_clump_size = 200,
  pcadapt_clump_thr  = 0.1,
  pcadapt_maf        = 0.05,
  pcadapt_fdr        = 0.05,
  pcadapt_gene_flank = 25000,   # SNP -> gene model if within body +/- flank (bp)

  # LEGACY selection-scan kernel (zz_legacy_v0/; still feeds
  # gene-level PBS): snpR Gaussian, sigma=50 kb, step=2*sigma, triple-sigma extent.
  sigma_kb       = 50,
  gaussian       = TRUE,
  triple_sigma   = TRUE,
  n_snps_window  = 10,     # min SNPs/window kept in the window-level PBS (module 10)

  # Gene-level kernel transfer of PBS/Fst onto gene models (module 12).
  sigma_gene     = 50000,  # bp; 3*sigma extent, Gaussian dnorm weights
  min_snps_gene  = 10,     # min SNPs/gene to retain a gene-level estimate
  pbs_window     = "gaussian",

  # Candidate detection (module 13): a gene is flagged when its per-chromosome
  # standardised gene-level PBS exceeds this many SDs.
  pbs_sd_cut     = 3,

  # GO enrichment (module 14): GOfuncR Wilcoxon rank-sum.
  go_n_randsets  = 1000,
  go_fwer_cut    = 0.4,

  # Convergence / non-homology (module 23). Candidate genes closer together than
  # the full extent of the module-12 kernel (3*sigma_gene) are supported by the
  # same SNPs, so counting them as separate hits inflates any overlap. They are
  # merged into one locus before the invasive ranges are compared.
  conv_merge_bp  = 150000,  # = 3 * sigma_gene; keep in sync if sigma_gene moves
  conv_go_fwer   = 0.2,     # FWER cut for calling a GO term enriched in a population

  # RNAseq (module 15): drop genes with total raw count below this.
  rna_min_rowsum = 15,

  # Reproducibility seeds for the stochastic steps.
  seed_hex       = 1,      # hexagonal map sampling (module 01)
  seed_go        = 1,      # GOfuncR randsets (module 14)

  # --- Revision (Molecular Ecology resubmission) -----------------------------

  # G1.2: recorded here so every saved object carries the clamp it was built
  # with. Set it via the OT_FST_CLAMP env var, not by editing this value.
  fst_clamp      = fst_clamp,

  # G1.1 (module 03b): LD-pruning grid. Tags map to the plink --indep-pairwise
  # r^2 thresholds used in populations_singleSNP.sh; `ld_prune_ref` is the
  # threshold the module recommends / reports as primary in the manuscript.
  ld_prune_tags  = c(r01 = 0.1, r02 = 0.2, r05 = 0.5),
  ld_prune_ref   = "r02",
  ld_knn         = 5,      # k for the k-NN group-purity separation metric

  # G1.6: block bootstrap over RAD loci for the diversity confidence intervals.
  n_boots        = 1000,
  seed_boot      = 1,

  # G2.2 (module 17): a SNP is called "coding" and dropped from the neutral set
  # if it falls within a gene model +/- this flank (bp). The flank is there
  # because selection drags linked neutral sites along with it.
  coding_flank   = 5000,

  # Mean callable sites per RAD locus, from gstacks/gstacks.log ("mean number of sites
  # per locus"). Used to turn a retained-locus count into L (total callable
  # sites) for the Stairway Plot theta scaling -- see module 18.
  sites_per_locus = 267.7,

  # G2.1b (modules 18/20) Stairway Plot 2.
  # Project the SFS down to this fraction of each population's maximum chromosome
  # count (hypergeometric projection), so that variable missingness across sites
  # does not distort the low-frequency tail.
  sfs_project_frac = 0.9,
  # mu and generation time are DOCUMENTED PLACEHOLDERS, not settled values:
  # mu ~ per-site per-generation, insect default (Drosophila/Heliconius ~2.8e-9);
  # O. taurus is broadly univoltine, so 1 generation/year.
  # Neither affects the SHAPE of the trajectory -- both only scale the axes
  # (Ne prop. 1/(mu*L), time prop. gen/mu), so they can be re-scaled
  # analytically afterwards without re-running SP2.
  sp2_mu         = 2.8e-9,
  sp2_gen        = 1,
  sp2_ninput     = 200,
  sp2_pct_train  = 0.67,

  # G2.1a (module 19) GONE.
  # O. taurus has no linkage map, so cM/Mb is genuinely unknown. The grid is a
  # SENSITIVITY BRACKET spanning the values measured in Coleoptera, run in full
  # for every population -- never a claim that one value is "the right" one.
  # The time axis scales inversely with cM/Mb, so the trajectory shape and the
  # between-population comparison are robust to the choice (Wooldridge et al.
  # 2025, Mol Ecol 34:e17362, Fig. S5).
  #   1.7 = floor from the obligate crossover (50 cM x 10 chromosomes / 290.9 Mb;
  #         method of Halford et al. 2025, Evol Appl 18:e70074)
  #   3   = primary; between Tribolium castaneum transferred (2.0-2.9; Zhong,
  #         Pai & Yan 2004, J Hered 95:53 -- n=10 chromosomes, as in O. taurus)
  #         and Dendroctonus transferred (3.06 = 89.1 cM per linkage group x 10
  #         chromosomes / 290.9 Mb; own rate 4.78; Pushman et al. 2025, G3 15:jkaf101),
  #         just above the Coleoptera order mean of 2.48 (Wilfert, Gadau &
  #         Schmid-Hempel 2007, Heredity 98:189)
  #   4.9 = ceiling measured in Coleoptera (Ips typographus, 4.89;
  #         Nadachowska-Brzyska et al. 2026, G3 16:jkag017)
  # The GONE default cMMb=1 derives from a review of MAMMALS (Dumont & Payseur
  # 2008) and is not used. 8.7 was dropped: it is Bombus terrestris
  # (Hymenoptera), 1.8x above the highest value ever measured in a beetle.
  # Genome: 290.86 Mb, 2n = 20 (Nadolski et al. 2026, GBE 18:evag023).
  gone_cmmb      = 3,      # reference rate of the GONE runs (subpops/countries exist at 3, 1.7, 4.9 only)
  gone_cmmb_canon = 3.25,  # manuscript rate (D2-ter, 2026-10-23): joint calibration optimum, inside the 1.7-4.9 literature range
  admix_canon = "r02",  # ADMIXTURE set of the manuscript (Lican 2026-10-24): maf5, one SNP per locus, pruned at r2 0.2 (ld_prune_robustness/files/admixture/r02)
  gone_cmmb_sens = c(1.7, 4.9),  # literature sensitivity range (obligate-crossover floor, highest beetle rate)
  gone_cmmb_core = c(2.0, 3.7),  # core range plotted (2026-10-27): Tribolium (2.0) and Dendroctonus (3.06-3.7) maps transferred per chromosome to 290.9 Mb; GONE README
  gone_min_n     = 15,     # GONE is unreliable below this many diploids
  gone_pops      = c("Italy", "Australia", "USA"),

  # Module 19b: GONE per DEME rather than per country. D2 discarded GONE at the
  # country level; one cause it never tested is the Wahlund effect -- GONE
  # assumes one panmictic population, and Australia (West/East/Canberra) and
  # the USA (Florida/East/Midwest) are both structured. The deme labels are the
  # fsc2/DIYABC ones (00_shared_preProcessingAndAnalysis/01_data/popmaps/demes/samples_<GROUP>.txt, built from
  # points_subr), so all three demographic methods look at the same samples.
  # Keep in sync with GONE_SUBPOPS in 04_demography/gone/scripts/gone.sh.
  gone_subpops   = c("Australia_West", "Australia_East", "Australia_Canberra",
                     "USA_Florida", "USA_east", "USA_midWest",
                     "Spain", "France", "Italy",
                     # aggregated invaded ranges, run through the SAME 19b
                     # pipeline as the demes: the Wahlund contrast is then
                     # deme vs. its own pool, nothing else differing.
                     "Australia", "USA"),
  # Calendar anchors for the 19b plots. Sampling ~2020 is the same convention
  # the ABC invasion priors use (no per-site collection year is recorded).
  # Voltinism brackets the generation <-> year conversion: ~1 gen/yr in Europe
  # and the northern USA, 2-2.5 on the eastern US front (Rohner & Moczek 2020,
  # Evolution 74:2059). Introduction dates: Australia stocked 1965-1975, SW
  # Australia (Manjimup = the West deme) 1974; North America first recorded in
  # Florida 1971 -- a MINIMUM age, arrival may be earlier (Pokhrel et al. 2020).
  # No deme-specific dates exist for Canberra, East NSW or the Midwest.
  sampling_year  = 2020,
  gen_per_year   = c(1, 2.5),
  intro_years    = list(Australia = c(1965, 1975), Australia_West = c(1974, 1974),
                        USA = c(1971, 1971)),

  # D2 calibration (gone_calib.slurm + gone_calib.R): GONE re-run on the two
  # aggregated invaded ranges over a fine cM/Mb grid, and the bottleneck dated in
  # each run by a sliding window of L generations (L odd): the window whose
  # log10 Ne falls most from its older to its more recent edge marks the
  # bottleneck, dated at its centre generation. L = 11 was read off the 19b plots
  # (the drops take ~12-16 generations at cM/Mb 1.7-3, ~5-8 at 4.9); 7 and 15 are
  # the sensitivity. The cM/Mb adopted is the one whose dates match the ABC
  # founding times (R3 tiU; Australia's ti/tiA is not identified, so it falls back
  # on intro_years x gen_per_year).
  gone_cmmb_calib = seq(1, 6, by = 0.25),
  gone_calib_L    = c(11, 7, 15),     # first = primary
  gone_calib_gmax = 200,              # oldest generation a window may reach

  # --- G2.3 / G2.4 (modules 21, 22): DIYABC-RF + fastsimcoal2 ----------------
  # Four NESTED rounds, each conditioned on the winner of the previous one
  # (admin_docs/PLAN.md WP3):
  #   R1 native-range topology  -> R1b native Ne history
  #   R2  source of Australia    -> R3 source of North America
  #   R4a/R4b number of introductions within each invaded range
  # DIYABC-RF does the MODEL CHOICE; fastsimcoal2 estimates the PARAMETERS of
  # the winner. The same scenario set goes through both, so a disagreement
  # between them is visible instead of being averaged away.

  # MAF applied when a stage's SNP subset is cut out of the 192-individual
  # export. Matches the MAF the export itself was made under.
  abc_maf        = 0.01,

  # Reference-table size per round (number of simulated datasets) and the
  # random forest size. Raiskin et al. / Collin et al. 2021 show the RF is
  # stable from ~1e5 simulations; the 2024 exploratory run used 1e4-2e4, which
  # is why its Ne-change round came back with a 38% out-of-bag error.
  abc_n_reftable = 100000,
  abc_n_trees    = 1000,
  abc_seed       = 1,

  # Priors in DIYABC notation: name -> list(type, lower, upper, distribution).
  # type: N = effective size (diploids), T = time (GENERATIONS), A = admixture
  # rate.  distribution: "UN" uniform, "LU" log-uniform.
  #
  # WHY LOG-UNIFORM ON THE DEEP PARAMETERS (changed 2026-08-20, after job
  # 406631). That job drew tm1 ~ UN[100,100000] and tm2 ~ UN[100,200000]. Those
  # BOUNDS are defensible: the literature ceiling for intraspecific European
  # insect divergence is ~130 ka (admin_docs/notes_divergence_priors.md). The
  # SHAPE was not. A uniform over three orders of magnitude puts half its mass
  # above 100,000 generations, and there Fst = 1 - exp(-t/2N) ~ 0.63. The
  # reference tables duly came back with a median simulated Fst of 0.44 against
  # 0.22 observed, and no scenario in any native round passed the model check.
  # Log-uniform spreads mass evenly across orders of magnitude -- which is the
  # whole point of a prior spanning them -- without narrowing the range, so it
  # survives review better than truncating would.
  #
  # WHY TIMES ARE IN GENERATIONS AND ARE NOT CONVERTED FROM YEARS.
  # Voltinism is not uniform across the populations this model separates.
  # Rohner & Moczek 2020 (Evolution 74:2059-2072) report ~2-2.5 generations/yr
  # on the eastern North American expansion front, ~1/yr in the northern USA,
  # and that European populations do not produce a second filial generation in
  # the lab. No single value is honest, and the native range -- where the
  # divergence priors apply -- is the one hinting at univoltinism. So the
  # uncertainty goes INTO the priors, which are wide enough to span 1-2.5/yr:
  #   native divergences  LU[500, 250000] gen = 200 yr - 250 ka at 1/yr, or
  #                                             200 yr - 100 ka at 2.5/yr.
  #                       The LGM window (19-26.5 ka; Clark et al. 2009,
  #                       Science 325:710) sits mid-scale at 19,000-66,000 gen.
  #                       The ceiling is the Last Interglacial, MIS 5/6 = 130 ka
  #                       (Lisiecki & Raymo 2005, Paleoceanography 20:PA1003).
  #   invasion times      UN[45, 150] gen = 45-60 yr at 1-2.5 gen/yr. Australia
  #                       was stocked in 1965-1975, North America first detected
  #                       in Florida in 1971, sampling ~2020. The previous
  #                       UN[45,60] silently assumed 1 gen/yr for every range.
  abc_priors = list(
    # current effective sizes: native, source and ghost populations
    N1  = list("N", 100, 100000, "LU"), N2  = list("N", 100, 100000, "LU"),
    N3  = list("N", 100, 100000, "LU"), N4  = list("N", 100, 100000, "LU"),
    N5  = list("N", 100, 100000, "LU"), Ng  = list("N", 100, 100000, "LU"),
    # transient admixture pool: the population that exists only between the
    # forming of a mixed consignment and its release (R2 scenario 6). DIYABC's
    # `split` dissolves the derived population, so a three-source mixture has
    # to be built as two nested splits through an intermediate deme, and every
    # declared deme needs an Ne of its own.
    Np  = list("N", 100, 100000, "LU"),
    # current effective sizes of the INVADED-RANGE demes (rounds 4a/4b only).
    # Deliberately a separate, much narrower box than N1..N5. The observed
    # among-deme Fst of ~0.02 accumulated over ~50-140 generations implies Ne of
    # order 1e3 (Fst ~ t/2N), whereas the shared N prior put its mass near 5e4.
    # That is why R4a/R4b simulated sub-populations that were simultaneously too
    # diverse (heterozygosity ~2x observed) and too similar (Fst 2-5x too low).
    Nd2 = list("N",  50,  10000, "LU"), Nd3 = list("N",  50,  10000, "LU"),
    Nd4 = list("N",  50,  10000, "LU"),
    # ancestral / post-change native sizes. Used only by the RETIRED round 1b
    # (out-of-bag error 0.49); kept so build_R1b still resolves.
    Na1 = list("N", 100, 100000, "LU"), Na2 = list("N", 100, 100000, "LU"),
    Na3 = list("N", 100, 100000, "LU"), Nanc = list("N", 100, 200000, "LU"),
    # founding bottleneck sizes
    Nb  = list("N",   2,   2000, "LU"), NbA = list("N",   2,   2000, "LU"),
    NbU = list("N",   2,   2000, "LU"),
    Nb2 = list("N",   2,   2000, "LU"), Nb3 = list("N",   2,   2000, "LU"),
    Nb4 = list("N",   2,   2000, "LU"),
    # native-range divergence times
    tm1 = list("T",  500, 250000, "LU"), tm2  = list("T",  500, 250000, "LU"),
    tv1 = list("T",  500,  50000, "LU"), tanc = list("T", 1000, 400000, "LU"),
    # divergence of the unsampled ("ghost") source, held above tm2 by the
    # header's condition block, hence the higher ceiling
    tg  = list("T", 1000, 400000, "LU"),
    # invasion times (documented events; see the note above)
    ti  = list("T",  45,    150, "UN"), tiA = list("T",  45,    150, "UN"),
    tiU = list("T",  40,    145, "UN"), ti2 = list("T",  45,    150, "UN"),
    # R4 (per-deme Australian source, one sub-round per deme): the two
    # non-focal demes' own founding-from-Italy time (same box as `ti`, kept as
    # a separate name so both can be drawn independently within one header),
    # and the translocation time for a focal deme whose source is another
    # already-founded Australian deme rather than a native population --
    # bounded strictly more recent than `ti`/`tiO`, since the receiving deme
    # has to already exist. See build_R4 in abc_build.py.
    tiO = list("T",  45,    150, "UN"), tt  = list("T",   5,     45, "UN"),
    # R4 again: Italy and Spain are the only two native populations sampled in
    # this subset (no France), and every DIYABC scenario tree has to close to
    # ONE ancestral population -- with no native-topology chain to do it (R4
    # does not need R1's Spain/France/Italy relationships), Italy and Spain
    # need a merge of their own. Same box as tm1/tm2 (native divergence).
    tm  = list("T",  500, 250000, "LU"),
    # pooling time of a three-source consignment, one per invaded range: held
    # above the introduction it fed, and in the same window, because a pool
    # assembled for shipping is contemporaneous with the shipping
    tiU2 = list("T", 40,    145, "UN"),
    # R5 (internal structure of the North American invasion). `tiM` is the
    # time of a SECOND, independent introduction -- the one scenario S1
    # posits, at the midWest end -- so it shares tiU's box: both are the same
    # kind of event (a consignment arriving from Australia) and giving them
    # different windows would decide the round by prior volume rather than by
    # data. `ta` is the time the two expanding fronts MEET and form the
    # eastern contact zone by admixture; it shares ts1/ts2's box for the same
    # reason -- it is S1's counterpart to the serial scenarios' dispersal
    # steps, and matched prior volume is what makes the three-way vote mean
    # something. See build_R5 in abc_build.py.
    tiM = list("T",  40,    145, "UN"), ta  = list("T",   2,    140, "UN"),
    # post-founding contractions
    tb  = list("T",   1,     50, "UN"), tbA = list("T",   1,     50, "UN"),
    tbU = list("T",   1,     50, "UN"),
    # R4j: un tiempo de cuello/expansion POR deme australiana, donde R4
    # compartia un unico `tb` entre las tres. Entre tb_d y su entrada al arbol
    # la deme tiene tamano Nb_d, y de tb_d al presente tiene Nd_d -- o sea
    # tb_d ES la fecha de la expansion post-fundacion de esa deme, que es una
    # de las cantidades que R4j existe para medir. Con un tb compartido esa
    # fecha no se puede separar entre demes. Sufijos 2/3/4 = West/East/
    # Canberra, la misma convencion que Nd2/Nd3/Nd4 y Nb2/Nb3/Nb4.
    tb2 = list("T",   1,     50, "UN"), tb3 = list("T",   1,     50, "UN"),
    tb4 = list("T",   1,     50, "UN"),
    # R4j: un tiempo por ARISTA POSIBLE del arbol, no por rango ni por deme.
    # Con 3 demes australianas y merges puros hay 9 aristas posibles y cada
    # topologia usa 3; nombrarlas asi deja que la condicion "el padre tiene que
    # existir cuando el hijo se desprende" se declare por par de aristas
    # encadenables y se evalue SOLO donde las dos existen -- que es siempre
    # donde el orden es correcto. Entre dos introducciones independientes desde
    # Italia no se declara nada, que es lo que deja libre a la estrella. Ver
    # build_R4j. Convencion: t<padre><hijo>, I=Italia W/E/C las demes.
    # Aristas desde Italia: la ventana de invasion documentada (1965-75).
    tiW = list("T",  45,    150, "UN"), tiE = list("T",  45,    150, "UN"),
    tiC = list("T",  45,    150, "UN"),
    # Aristas intra-australianas (translocaciones): acotadas por encima por la
    # arista desde Italia a traves del bloque de condiciones, no por el prior.
    tWE = list("T",   2,    140, "UN"), tWC = list("T",   2,    140, "UN"),
    tEW = list("T",   2,    140, "UN"), tEC = list("T",   2,    140, "UN"),
    tCW = list("T",   2,    140, "UN"), tCE = list("T",   2,    140, "UN"),
    # within-range spread times, bounded above by the invasion times through
    # the header's condition block
    ts1 = list("T",   2,    140, "UN"), ts2 = list("T",   2,    140, "UN"),
    # admixture rates
    rs  = list("A", 0.01, 0.99, "UN"), ra = list("A", 0.05, 0.95, "UN"),
    ru  = list("A", 0.05, 0.95, "UN"),
    # second rate of a three-source mixture: the share of the pool above that
    # comes from the sampled native population rather than from the ghost
    rb  = list("A", 0.05, 0.95, "UN")
  ),

  # fastsimcoal2 (module 22). 100 ECM cycles x 100k coalescent simulations per
  # likelihood evaluation is the author-recommended setting; 50 independent
  # runs from different starting points, because the composite likelihood
  # surface is multimodal and a single run lands in a local optimum.
  fsc_n_sims     = 100000,
  fsc_n_cycles   = 100,
  fsc_n_runs     = 50,
  fsc_n_boot     = 100     # parametric bootstrap replicates for the CIs
)

# Selection-scan derived params
sigma_selected        <- params$sigma_kb
step_selected         <- 2 * params$sigma_kb
gaussian_selected     <- params$gaussian
triple.sigma_selected <- params$triple_sigma

# --- Repeat-mask switch (multi-metric selection WP) ---------------------------
# repeat_mask.R (2026-10-12): masking every annotated repeat removes 31% of the
# maf1 SNPs (genome is 52.5% repeats); low-complexity (simple repeats +
# low-complexity; no satellites annotated) removes 0.9%. Canonical = low_complexity,
# `all` is the sensitivity run, `none` reproduces the pre-mask scans.
#   OT_REPEAT_MASK=all Rscript 05_selection/scans/other_metrics/zz_legacy_v0/fst_pairs/scripts/fst_pairs_scan.R
repeat_mask_opts <- c("none", "low_complexity", "all")
repeat_mask <- Sys.getenv("OT_REPEAT_MASK", "low_complexity")
if (!repeat_mask %in% repeat_mask_opts) {
  stop("OT_REPEAT_MASK must be one of: ", paste(repeat_mask_opts, collapse = ", "),
       " (got '", repeat_mask, "')")
}
mask_tag <- c(none = "_maskNone", low_complexity = "_maskLowComp", all = "_maskAll")[[repeat_mask]]

# Keep-vector for a snpR object built from SNP set `set` ("maf1" | "maf5" | "mac1"),
# matched on CHROM + position against repeat_mask.R's flag table.
repeat_keep <- function(snp_meta, set, level = repeat_mask) {
  if (identical(level, "none")) return(rep(TRUE, nrow(snp_meta)))
  fl <- read.table(file.path(dir_repeat_mask, paste0("snp_repeat_flags_", set, ".tsv")),
                   sep = "\t", header = TRUE, colClasses = c(CHROM = "character", locus = "character"))
  col <- if (identical(level, "all")) "any" else "lowcomp"
  masked <- paste(fl$CHROM, fl$POS)[fl[[col]]]
  !paste(snp_meta$CHROM, snp_meta$position) %in% masked
}

# Pairwise contrasts read in the multi-metric scan. Focal = one per lineage under
# ABC R3 (North America founded from Australia); test = is an Italy~Spain peak
# Italian and inherited by the invaders?
# --- X chromosome ---------------------------------------------------------------
# The X is chr8 (D6 in admin_docs/PLAN.md; recorded sex: males het 0.017 vs
# females 0.147 on chr8). An earlier "chr5 = X" call, built on sex inferred from
# chr5 itself, was wrong: the chr5 high-het group is a native-range haplotype
# (both sexes), not sex.
#
# X treatment (D6, approved by Lican 2026-10-13):
#   - allele-count stats (Fst, PBS, pi, Tajima's D, SFS, SweepFinder2): males
#     haploid -> 1 copy per male, 2 per female; male het calls on the X -> missing.
#     snpR cannot do mixed ploidy, so the X goes through x_allele_counts() below
#     and a counts-based estimator (Hudson Fst, ratio of averages per window).
#   - genotype stats (Ho, Fis, LD): females only (females()).
#   - empirical p on the X is computed against the X's own distribution
#     (Ne_X ~ 3/4 Ne_A: higher baseline Fst, lower pi).
#   - the X is NOT excluded (Australian candidates of the submission sit there).
x_chrom <- "chr8"
path_sex <- "01_samples/chr5_sex_check/files/ind_het_chr5.tsv"   # column `sex` = recorded sex (Specimens extracted.xlsx)
females <- function(sample_meta) {
  sx <- read.table(path_sex, sep = "\t", header = TRUE)
  sample_meta$sampID %in% sx$sample[sx$sex == "F"]
}

# Per-population allele counts on the X with haploid males.
# vcf: a Stacks populations.snps.vcf; returns long data.frame
#   CHROM POS pop alt n   (alt copies, total called copies)
# Female 0/0,0/1,1/1 -> 0,1,2 of 2; male 0/0 -> 0 of 1, 1/1 -> 1 of 1, 0/1 -> missing.
x_allele_counts <- function(vcf, chroms = x_chrom,
                            popmap = "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_countries.txt") {
  l <- readLines(vcf)
  hdr <- strsplit(grep("^#CHROM", l, value = TRUE), "\t", fixed = TRUE)[[1]]
  l <- l[!startsWith(l, "#")]
  l <- l[sub("\t.*", "", l) %in% chroms]
  f <- strsplit(l, "\t", fixed = TRUE)
  gt <- do.call(rbind, lapply(f, function(x) substr(x[10:length(x)], 1, 3)))
  samples <- hdr[10:length(hdr)]
  sx <- read.table(path_sex, sep = "\t", header = TRUE)
  male <- sx$sex[match(samples, sx$sample)] == "M"
  if (anyNA(male)) stop("Samples without recorded sex: ", paste(samples[is.na(male)], collapse = ", "))
  pm <- read.table(popmap, col.names = c("sample", "pop"))
  pop <- pm$pop[match(samples, pm$sample)]
  alt <- matrix(NA_real_, nrow(gt), ncol(gt)); n <- alt
  hom_ref <- gt == "0/0"; hom_alt <- gt == "1/1"; het <- gt == "0/1" | gt == "1/0"
  fm <- matrix(!male, nrow(gt), ncol(gt), byrow = TRUE)
  alt[hom_ref] <- 0; alt[hom_alt & fm] <- 2; alt[hom_alt & !fm] <- 1; alt[het & fm] <- 1
  n[(hom_ref | hom_alt) & fm] <- 2; n[(hom_ref | hom_alt) & !fm] <- 1; n[het & fm] <- 2
  out <- lapply(sort(unique(pop)), function(p) {
    j <- which(pop == p)
    data.frame(CHROM = vapply(f, `[`, "", 1), POS = as.integer(vapply(f, `[`, "", 2)),
               pop = p, alt = rowSums(alt[, j, drop = FALSE], na.rm = TRUE),
               n = rowSums(n[, j, drop = FALSE], na.rm = TRUE))
  })
  do.call(rbind, out)
}

# The Gaussian window kernel (snpr_windows(), smooth_gauss()) lives in
# 05_selection/scans/other_metrics/zz_legacy_v0/shared_scripts/window_kernel.R -- only the scans use it.

fst_focal_pairs <-c("Australia~USA", "Australia~Italy", "Italy~Spain")
fst_test_pairs  <- c("Australia~Spain", "Spain~USA", "France~Spain", "France~Italy")
fst_outlier_p   <- 0.01   # empirical upper-tail p for an outlier window

mask_var <- sub("^_", "", mask_tag)   # variant subdir: maskNone | maskLowComp | maskAll
dir_fst_pairs <- file.path("05_selection/scans/other_metrics/zz_legacy_v0/fst_pairs/files", mask_var); dir_fst_pairs_res <- file.path("05_selection/scans/other_metrics/zz_legacy_v0/fst_pairs/results", mask_var)
for (d in c(dir_fst_pairs, dir_fst_pairs_res)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# --- Chromosome ordering (used by the PBS Manhattan / factor levels) ----------
# IU_Otau_3.0: chr1..chr20 (with the odd "Schr6") plus ScKx7SY_* scaffolds.
chrom_levels <- c(paste0("chr", 1:5), "Schr6", paste0("chr", 7:20),
                  paste0("ScKx7SY_", 1:50))

# Scaffolds/chromosomes excluded from the PBS scan/plots in OT_popgen_4.
pbs_drop_chroms <- c(".base", "chr9", "chr4",
                     "ScKx7SY_13", "ScKx7SY_20", "ScKx7SY_22",
                     "ScKx7SY_25", "ScKx7SY_26", "ScKx7SY_30")

# Chromosomes scanned by the SweepFinder2 CLR module (sweepfinder.sh /
# sweepfinder_gene_grid.R / sweepfinder_clr.R): the 11 chromosome-level
# scaffolds also used for the PBS Manhattan, minus chr4/chr9 (too few SNPs in
# some population subsets for SF2's scan to run -- see sweepfinder.sh).
# NOTE: 05_selection/scans/other_metrics/zz_legacy_v0/sweepfinder/scripts/sweepfinder.sh's CHROMS variable is a separate bash literal
# (that script cannot source this file) -- keep the two lists in sync.
sf_chroms <- c(paste0("chr", 1:3), "chr5", "Schr6", paste0("chr", c(7, 8, 10, 11)))

# --- Colour palettes ---------------------------------------------------------

global_pca_cols <- c("#FF4040", "#FFB90F", "#FFFF00", "#8A2BE2", "#66CD00")
names(global_pca_cols) <- c("Spain", "France", "Italy", "Australia", "North America")

admix_cols <- c("#EE0000", "#1874CD", "#FF7F24", "#9A32CD", "#FFFF00",
                "#008B00", "#FF6EB4", "#8B5A2B", "#00CD00")
names(admix_cols) <- paste0("pop", 1:9)

aus_region_cols <- c("East" = "#E066FF", "Canberra" = "#C71585", "West" = "#68228A")
usa_region_cols <- c("East" = "#32CD32", "Florida" = "darkgreen", "Mid-West" = "#7FFF00")

# Named, not positional: the `country` column is a character in every module that
# uses this, so ggplot would otherwise map by alphabetical order and the mapping
# would silently follow whichever levels happen to be present. (This is the same
# defect that rotated the Australia region colours -- see CHANGELOG 2026-08-22.)
pbs_country_cols <- c("Australia" = "#9A32CD", "Italy" = "orange3",
                      "NorthAmerica" = "#008B00")
pop_de_cols      <- c("#008B00", "#9A32CD")              # NC, WA (RNAseq)

# =============================================================================
# Sample metadata (assembled once; used by nearly every module)
# =============================================================================

# sample -> collection site
samples_sites <-
  readODS::read_ods(path_ods) %>%
  dplyr::select(c("ID", "Locality")) %>%
  dplyr::mutate(id = paste0(ID, "_sorted_algn")) %>%
  dplyr::rename(site = Locality)

# collection site -> coordinates (second sheet)
sites_coords <-
  readODS::read_ods(path_ods, sheet = "sites", col_names = FALSE) %>%
  dplyr::filter(!is.na(...2)) %>%
  `colnames<-`(.[1, ]) %>%
  dplyr::slice(-1)

# sample + site coordinates
full_sites <-
  dplyr::full_join(samples_sites, sites_coords) %>%
  dplyr::mutate(ID = as.character(ID)) %>%
  `rownames<-`(.$id)

# site-level popmap (id -> pop_name)
pops <-
  read.csv(path_popmap_sites, sep = "\t", header = FALSE) %>%
  `names<-`(c("id", "pop_name"))

# metapopulation polygons
subr <- sf::st_read(path_subregions_kml, quiet = TRUE) %>% sf::st_as_sf()

# sample points (sf)
points <-
  sf::st_as_sf(full_sites, coords = c("lon", "lat")) %>%
  `st_crs<-`(sf::st_crs(subr))

# assign each sample to a metapopulation (Name) + Country + Continent
points_subr <-
  sf::st_join(points, subr) %>%
  sf::st_drop_geometry() %>%
  dplyr::select(c("id", "Name", "site")) %>%
  dplyr::mutate(
    Name = ifelse(site == "UF Santa Fe River Ranch", "USA_Florida",
           ifelse(site == "Jerrabomberra, ACT", "Australia_Canberra", Name)),
    Country = ifelse(grepl("USA", Name), "USA",
              ifelse(grepl("Australia", Name), "Australia",
              ifelse(grepl("Italy", Name), "Italy", Name))),
    Continent = ifelse(grepl("USA", Name), "North America",
                ifelse(grepl("Australia", Name), "Australia", "Europe"))) %>%
  as.data.frame() %>%
  `rownames<-`(.$id)

# per-sample coordinates (X/Y) for the intra-continental map panels
samples_coords <-
  points %>%
  sf::st_coordinates() %>%
  cbind(points %>% sf::st_drop_geometry()) %>%
  dplyr::rename(sampID = id)

# =============================================================================
# Helper functions
# =============================================================================

# Import a Stacks `populations` VCF into snpR and attach the metapopulation
# metadata (points_subr) + normalise CHROM ('.'-> '_'). Returns the snpRdata.
import_snps <- function(vcf_path) {
  obj <- snpR::read_vcf(vcf_path)
  obj@sample.meta <-
    obj@sample.meta %>%
    dplyr::left_join(points_subr %>% dplyr::rename(sampID = id), by = "sampID")
  obj@snp.meta <-
    obj@snp.meta %>%
    dplyr::mutate(CHROM = gsub("\\.", "_", CHROM))
  obj
}

# --- Global PCA (modules 04 and 03b) -----------------------------------------
# Factored out of pca_global.R so the LD-pruning robustness check (03b) runs
# EXACTLY the same PCA and the same plot on its pruned sets; any visual
# difference between the published figure and the pruned panels is then a
# property of the data, not of the plotting code.

run_global_pca <- function(obj) snpR::plot_clusters(obj, facets = "Country")

# `pca` is the object returned by run_global_pca(). `title` is used by 03b's
# multi-panel figure; module 04 leaves it NULL for the publication figure.
global_pca_plot <- function(pca, title = NULL) {
  pca$data$pca %>%
    dplyr::mutate(Country = ifelse(Country == "USA", "North America", Country)) %>%
    dplyr::mutate(Country = factor(Country, levels = c("Spain", "France", "Italy",
                                                       "Australia", "North America"))) %>%
    ggplot(aes(PC1, PC2)) +
    stat_ellipse(level = 0.95, linewidth = 0.5, aes(col = Country), show.legend = FALSE) +
    geom_point(aes(fill = Country), pch = 21, size = 1.6, alpha = 0.7) +
    scale_fill_manual(values = global_pca_cols) +
    scale_color_manual(values = global_pca_cols) +
    theme_bw() +
    labs(fill = NULL, title = title,
         x = paste0("PC1 (", round(pca$pca_loadings[1], 2), " %)"),
         y = paste0("PC2 (", round(pca$pca_loadings[2], 2), " %)")) +
    guides(fill = guide_legend(override.aes = list(size = 3))) +
    theme(legend.position = "top", legend.direction = "horizontal",
          legend.justification = "left",
          legend.margin = margin(t = -2, r = 0, b = -5, l = 0),
          legend.spacing = unit(0, "mm")) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE))
}

# --- G1.2 clamp helpers -------------------------------------------------------
# Both are identity functions under the default OT_FST_CLAMP=none, so the
# canonical pipeline is unaffected.

# Negative Weir & Cockerham Fst is estimation noise; the convention is 0.
clamp_fst <- function(x) if (params$fst_clamp %in% c("fst", "fst_pbs")) pmax(x, 0) else x

# Negative PBS is a real (if often noisy) quantity -- a population branch
# shorter than expected -- so clamping it is a stronger claim than clamping Fst,
# and it is only applied under the explicit `fst_pbs` variant.
clamp_pbs <- function(x) if (identical(params$fst_clamp, "fst_pbs")) pmax(x, 0) else x

# PBS from three pairwise Fst columns (Australia~Italy, Italy~USA, Australia~USA).
# Adds T_*, *_PBS, *_PBSn1, *_PBE for Italy / Australia / NorthAmerica.
# `df` must contain the three named Fst columns.
add_pbs_columns <- function(df) {
  df %>%
    dplyr::mutate(
      # clamp_fst() also guards the -log(1-Fst) blow-up as Fst -> 1 from below.
      T_it.au = -log(1 - clamp_fst(`Australia~Italy`)),
      T_it.us = -log(1 - clamp_fst(`Italy~USA`)),
      T_au.us = -log(1 - clamp_fst(`Australia~USA`)),

      Italy_PBS        = clamp_pbs((T_it.au + T_it.us - T_au.us) / 2),
      Australia_PBS    = clamp_pbs((T_it.au + T_au.us - T_it.us) / 2),
      NorthAmerica_PBS = clamp_pbs((T_au.us + T_it.us - T_it.au) / 2),

      Italy_PBSn1        = Italy_PBS        / (1 + Italy_PBS + Australia_PBS + NorthAmerica_PBS),
      Australia_PBSn1    = Australia_PBS    / (1 + Italy_PBS + Australia_PBS + NorthAmerica_PBS),
      NorthAmerica_PBSn1 = NorthAmerica_PBS / (1 + Italy_PBS + Australia_PBS + NorthAmerica_PBS),

      Italy_PBE        = Italy_PBS        - (T_au.us * median(Italy_PBS, na.rm = TRUE))        / median(T_au.us, na.rm = TRUE),
      Australia_PBE    = Australia_PBS    - (T_it.us * median(Australia_PBS, na.rm = TRUE))    / median(T_it.us, na.rm = TRUE),
      NorthAmerica_PBE = NorthAmerica_PBS - (T_it.au * median(NorthAmerica_PBS, na.rm = TRUE)) / median(T_it.au, na.rm = TRUE)
    )
}

# Gaussian-kernel transfer of per-SNP statistics onto gene models (module 12).
# `snps_gr`: GRanges of SNPs with one mcols column per statistic in `stat_cols`.
# `models_gr`: GRanges of gene models with an `id` column. Returns a data.frame
# with id, one weighted-mean column per statistic, and n_snps. sigma in bp.
kernel_transfer_to_genes <- function(snps_gr, models_gr, stat_cols, sigma) {
  gene_mid <- (start(models_gr) + end(models_gr)) / 2
  max_distance <- 3 * sigma
  genes_gr_mid <- GRanges(
    seqnames = seqnames(models_gr),
    ranges   = IRanges(start = gene_mid - max_distance, end = gene_mid + max_distance),
    id       = models_gr$id
  )
  hits <- findOverlaps(genes_gr_mid, snps_gr)
  distances <- GenomicRanges::distance(
    GRanges(seqnames = seqnames(genes_gr_mid[queryHits(hits)]),
            ranges   = IRanges(start = gene_mid[queryHits(hits)],
                               end   = gene_mid[queryHits(hits)])),
    snps_gr[subjectHits(hits)]
  )
  weights <- dnorm(distances, sd = sigma)
  hit_df <- data.frame(id = genes_gr_mid$id[queryHits(hits)], weight = weights)
  for (s in stat_cols) hit_df[[s]] <- mcols(snps_gr)[[s]][subjectHits(hits)]
  hit_df %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(stat_cols),
                                   ~ weighted.mean(., w = weight, na.rm = TRUE)),
                     n_snps = dplyr::n(), .groups = "drop") %>%
    dplyr::right_join(data.frame(id = models_gr$id), by = "id") %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(stat_cols), ~ ifelse(is.na(.), 0, .)))
}

if (nzchar(clamp_sfx)) {
  message("config.R: Fst/PBS clamp variant '", fst_clamp,
          "' active -> writing to 05_selection/*/files/", sub("^_", "", clamp_tag))
}
message("config.R loaded successfully")
