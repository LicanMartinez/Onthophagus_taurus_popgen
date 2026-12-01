# pca_global.R  Global PCA (5 populations) on the maf>=5% dataset
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_maf05.rds
# Outputs: <assets>/PCA_global_maf05_small.{pdf,svg}
#          02_structure/pca_global/files/pca.rds

source("project_tools/config.R")

snp_in <- file.path(dir_snpr, "snps_maf05.rds")
if (!file.exists(snp_in)) stop("Missing input: ", snp_in,
  "\nRun first: Rscript 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/import_snps.R")
snps_maf05 <- readRDS(snp_in)

# run_global_pca() / global_pca_plot() live in config.R so that the LD-pruning
# robustness check (ld_prune_robustness.R, revision item G1.1) runs the identical
# PCA on its pruned sets. Behaviour here is unchanged.
pca      <- run_global_pca(snps_maf05)
pca_plot <- global_pca_plot(pca)

ggsave(file.path(dir_pca_global_res, "PCA_global_maf05_small.pdf"), plot = pca_plot, device = "pdf",
       width = 9, height = 10, units = "cm")
ggsave(file.path(dir_pca_global_res, "PCA_global_maf05_small.svg"), plot = pca_plot, device = "svg",
       width = 8, height = 10, units = "cm")
message("Saved: ", file.path(dir_pca_global_res, "PCA_global_maf05_small.pdf"))

out <- file.path(dir_pca_global, "pca.rds")
saveRDS(list(pca = pca, pca_plot = pca_plot), out)
message("Saved: ", out)
message("pca_global.R completed successfully")
