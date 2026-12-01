# *Onthophagus taurus* Population Genomics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24729874.svg)](https://doi.org/10.5281/zenodo.24729874)

Reproducible analysis code, sample metadata, and publication figures and tables for:

> **Migration History and Genomic Signals of Adaptation in Two Serial Invasions of the Bull-Headed Dung Beetle, *Onthophagus taurus***  
> Lican E. Martínez, Anna L. M. Macagno, Armin P. Moczek, and Eduardo E. Zattara  
> *Molecular Ecology* (revised manuscript)

---

## Overview

This repository contains the complete population genomics pipeline analyzing ddRADseq data from **192 individuals** of *Onthophagus taurus* sampled across its native European range (Spain = 10, France = 11, Italy = 30) and two parallel 20th-century invasions into Australia (n = 38) and North America (USA, n = 103). The workflow covers:

1. **Read alignment, variant calling, and quality control** against the *O. taurus* reference genome `IU_Otau_3.0` (RefSeq `GCF_036711975.1`).
2. **Neutral population structure** (fineRADstructure/RADpainter, ADMIXTURE, global and within-range PCA, LD-pruning sensitivity, and characterization of a large chromosome 5 inversion haploblock).
3. **Genetic diversity and differentiation** (autosomal diversity summary statistics with block-bootstrap 95% confidence intervals, rarefied allelic richness, private alleles, pairwise $F_{ST}$, and Edwards' distance across regions and demes).
4. **Demographic history reconstruction** integrating Approximate Bayesian Computation with Random Forests (DIYABC-RF, rounds R1–R3), site-frequency-spectrum likelihood profiling (fastsimcoal2), and linkage-disequilibrium effective population size trajectories (GONE) within a unified consensus framework.
5. **Branch-specific selection scans** using Zero-phase Component Analysis (ZCA) decomposition of BayPass $X^T X$ on ten genetic demes (`demes10`, with Italy split into its two RADpainter clusters), empirical compartment-specific $p$-values (autosomes and chr5 against autosomes; X chromosome chr8 against chr8), RAD-tag local score peak calling, robustness testing, and candidate validation with RNA-seq variants.

---

## Data Availability

- **Raw ddRADseq reads:** NCBI BioProject **[`PRJNA1337670`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1337670)**
- **Reference genome:** *Onthophagus taurus* `IU_Otau_3.0` (NCBI RefSeq [`GCF_036711975.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_036711975.1/))
- **Gene models:** 18,389 BRAKER2 gene models from Davidson & Moczek (2024)
- **Sample metadata and population maps:** Included in [`00_shared_preProcessingAndAnalysis/01_data/`](00_shared_preProcessingAndAnalysis/01_data/)

Large raw and intermediate genomic files (FASTQ, BAM, VCF, Stacks catalogs, serialized `.rds` objects, BayPass raw chains, DIYABC-RF reference tables) are excluded from Git via `.gitignore` and can be regenerated from the archived reads using the scripts provided here.

---

## Repository Structure

The codebase is organized by biological analysis branch. All analytical scripts are designed to be run with the **repository root** as the working directory (matching `Onthophagus.Rproj`).

```text
Onthophagus_taurus_popgen/
├── project_tools/                              # Shared configuration (config.R) & pipeline orchestrator (run_all.R)
├── 00_shared_preProcessingAndAnalysis/         # Read-only upstream layer consumed by all downstream branches
│   ├── 00_preCalling/                          # BWA-MEM + Stacks (gstacks) and STAR alignment scripts
│   ├── 01_data/                                # Sample metadata, coordinates, population maps, deme definitions
│   ├── 02_populations/                         # Stacks `populations` filtering scripts (maf5, maf1, mac1, mac2_R90)
│   └── 03_furtherProcessing/                   # snpR objects, allele counts, repeat mask, neutral noncoding sites, SFS
├── 01_samples/                                 # Sampling maps, sequencing QC, and sex-chromosome (chr8) check
├── 02_structure/                               # Global & within-range PCA, ADMIXTURE, RADpainter, LD pruning, chr5 inversion
├── 03_summaryStats/                            # Regional & deme-level genetic diversity, pairwise Fst, block-bootstrap CIs
├── 04_demography/                              # Recent Ne trajectories (GONE) and ABC × fastsimcoal2 × GONE consensus
├── 05_selection/                               # BayPass ZCA branch scans (demes10), local score peaks, robustness, RNA-seq SNPs
├── 06_simulations/                             # DIYABC-RF (R1–R3) model choice & parameter estimation; fastsimcoal2 SFS models
└── manuscript/Resubmission/assets/             # Final manuscript figures (PNG), tables (TSV), and asset rendering scripts
```

---

## Mapping to Manuscript Figures and Tables

All final manuscript tables (`.tsv`) and figures (`.png`) are included in [`manuscript/Resubmission/assets/`](manuscript/Resubmission/assets/).

### Main Figures

| Figure | File (`manuscript/Resubmission/assets/figures/`) | Primary Generating Script(s) |
|---|---|---|
| **Figure 1** | `Figure1_coancestry_ADMIXTURE.png` | `02_structure/radpainter/scripts/radpainter_thesis.R` |
| **Figure 2** | `Figure2_PCA_ABC_history.png` | `manuscript/Resubmission/assets/scripts/fig_pca_abc.R`, `_abc_history.R` |
| **Figure 3** | `Figure3_withinRange_PCA_maps.png` | `02_structure/intracont_{australia,usa}/scripts/`, `02_structure/neutral_composite/scripts/neutral_composite.R` |
| **Figure 4** | `Figure4_GONE_ABC_demography.png` | `04_demography/consensus/scripts/consensus_fig4.R` |
| **Figure 5** | `Figure5_branch_scans.png` | `05_selection/scans/baypass/shared_scripts/c2_panel.R`, `pop_branches_demes10/scripts/branch_figures.R` |

### Main Tables

| Table | File (`manuscript/Resubmission/assets/tables/`) | Primary Generating Script(s) |
|---|---|---|
| **Table 1** | `Table1_diversity_regions.tsv` | `03_summaryStats/summary_stats_global/scripts/summary_stats_global.R`, `summary_stats_ci/scripts/summary_stats_ci.R` |
| **Table 2** | `Table2_diversity_demes.tsv` | `03_summaryStats/summary_stats_demes/scripts/summary_stats_demes.R` |
| **Table 3** | `Table3_branch_peaks.tsv` | `05_selection/scans/baypass/pop_branches_demes10/scripts/branch_peak_tables.R` |

### Supplementary Figures & Tables

| Item | File (`manuscript/Resubmission/assets/`) | Primary Generating Script(s) |
|---|---|---|
| **Figure S1** | `figures/FigureS1_ADMIXTURE.png` | `manuscript/Resubmission/assets/scripts/figS_admixture_K.R` |
| **Figure S2** | `figures/FigureS2_ABC_modelchoice.png` | `manuscript/Resubmission/assets/scripts/fig_abc_thesis.R`, `06_simulations/abc/scripts/abc_plot_scenarios.R` |
| **Figure S3** | `figures/FigureS3_ADMIXTURE_withinRange.png` | `02_structure/admixture_intracont/scripts/admixture_intracont.{sh,R}` |
| **Figures S4–S6** | `figures/FigureS4_chr5_native_Fst.png`, `FigureS5_chr5_PCA.png`, `FigureS6_chr5_karyotypes.png` | `02_structure/chr5_inversion/scripts/{chr5_local_pca,chr5_karyotype_tracks,chr5_inversion_tests}.R` |
| **Figure S7** | `figures/FigureS7_ABC_posteriors.png` | `manuscript/Resubmission/assets/scripts/fig_abc.R` |
| **Figure S8** | `figures/FigureS8_fsc2_profile.png` | `04_demography/consensus/scripts/consensus_fsc2_profile_fig.R` |
| **Figures S9–S10** | `figures/FigureS9_GONE_calibration.png`, `FigureS10_GONE_ABC_fsc2_Australian_clusters.png` | `04_demography/consensus/scripts/consensus_ms_figures.R` |
| **Figure S11** | `figures/FigureS11_peak_zooms.png` | `05_selection/scans/baypass/shared_scripts/c2_zooms.R`, `pop_branches_demes10/scripts/branch_figures.R` |
| **Figure S12** | `figures/FigureS12_RNA_candidates.png` | `05_selection/scans/baypass/pop_branches_demes10/RNA_candidatesOnly/scripts/rna_candidates_structures.R` |
| **Table S1** | `tables/TableS1_sampling.tsv` | `manuscript/Resubmission/assets/scripts/tables_sampling_genes.R` |
| **Table S2** | `tables/TableS2_sequencing_QC.tsv` | `01_samples/seq_qc/scripts/seq_qc.R`, `manuscript/Resubmission/assets/scripts/table_seq_qc.R` |
| **Table S3** | `tables/TableS3_SNP_datasets.tsv` | Compiled from Stacks `populations` logs, VCF counts, GONE, and scan site filters |
| **Table S4** | `tables/TableS4_ABC_modelchoice.tsv`, `TableS4_ABC_estimates.tsv` | `06_simulations/abc/scripts/abc_estimates.R`, `manuscript/Resubmission/assets/scripts/fig_abc.R` |
| **Table S5** | `tables/TableS5_peak_robustness.tsv` | `05_selection/scans/baypass/pop_branches_demes10/scripts/branch_robustness.R` |
| **Table S6** | `tables/TableS6_peak_window_genes.tsv` | `manuscript/Resubmission/assets/scripts/tables_sampling_genes.R` |

---

## Software Dependencies

- **R** (≥ 4.3.1): `snpR`, `tidyverse` (`dplyr`, `tidyr`, `ggplot2`, `readr`, `purrr`, `stringr`), `data.table`, `sf`, `rnaturalearth`, `patchwork`, `cowplot`, `ape`, `ggtree`, `vcfR`, `scales`, `viridis`, `abcranger` / `abc`, `MASS`, `readODS`, `readxl`
- **Python** (≥ 3.9): `numpy`, `pandas`, `scipy` (for ABC/fastsimcoal2 input builders and SFS utilities)
- **Bioinformatics / Population Genetics CLI tools**:
  - `BWA-MEM` & `SAMtools` (read mapping)
  - `Stacks` v2.64 (`gstacks`, `populations`)
  - `PLINK` v1.9 (LD pruning, format conversion)
  - `ADMIXTURE` v1.3.0
  - `fineRADstructure` / `RADpainter`
  - `DIYABC-RF` (`diyabc-RF-linux-v1.1.27` + `abcranger`)
  - `fastsimcoal2` (`fsc28`)
  - `GONE`
  - `BayPass` v2.4+
  - `STAR` & `bcftools` / `snpEff` (RNA-seq variant calling for candidate validation)

---

## Running the Pipeline

1. Open `Onthophagus.Rproj` in RStudio or set your working directory to the repository root.
2. Central paths, parameters, and color palettes are defined in [`project_tools/config.R`](project_tools/config.R) (and [`05_selection/scans/shared_scripts/scan_config.R`](05_selection/scans/shared_scripts/scan_config.R) for HPC-safe selection scripts).
3. Individual R modules can be run directly from the repository root, e.g.:
   ```bash
   Rscript 02_structure/pca_global/scripts/pca_global.R
   Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_zca.R
   ```
   Or orchestrated via [`project_tools/run_all.R`](project_tools/run_all.R) (`--only <script_id>`, `--from <script_id>`).
4. Compute-intensive steps (Stacks, ADMIXTURE, RADpainter, GONE, DIYABC-RF, fastsimcoal2, BayPass) include both shell scripts (`.sh`) and SLURM batch scripts (`scripts/ccad/*.slurm`) used on HPC clusters.

---

## Funding

This work was supported by National Science Foundation (NSF) grants **IOS 1256689** and **IOS 1901680**.

## Citation

If you use code or data from this repository, please cite the accompanying *Molecular Ecology* paper and the Zenodo software archive: https://doi.org/10.5281/zenodo.24729874.
