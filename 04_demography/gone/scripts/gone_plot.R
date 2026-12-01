# gone_plot.R  Parse and plot GONE recent-Ne trajectories
# Inputs:  04_demography/gone/files/countries/Output_Ne_<POP>_cM<X>   (written by 04_demography/gone/scripts/gone.sh)
# Outputs: 04_demography/gone/files/countries/ne_recent.csv
#          04_demography/gone/results/countries/gone_trajectories.png
#          04_demography/gone/files/countries/gone_summary.csv

source("project_tools/config.R")

ne_files <- list.files(dir_gone, pattern = "^Output_Ne_", full.names = TRUE)
if (!length(ne_files)) stop("No Output_Ne_* files in ", dir_gone,
  "\nRun first: bash 04_demography/gone/scripts/gone.sh (in WSL)")

# File name carries the run: Output_Ne_<POP>_cM<VALUE>
parse_one <- function(path) {
  tag  <- sub("^Output_Ne_", "", basename(path))
  pop  <- sub("_cM.*$", "", tag)
  cmmb <- as.numeric(sub("^.*_cM", "", tag))

  # Line 1 is prose ("Ne averages over N independent estimates."), line 2 is the
  # header, and only rows whose first field is an integer are data.
  ln <- readLines(path, warn = FALSE)
  ln <- ln[grepl("^[0-9]+\\s", ln)]
  if (!length(ln)) return(NULL)
  df <- utils::read.table(text = paste(ln, collapse = "\n"), sep = "\t",
                          col.names = c("generation", "Ne"))
  df$pop  <- pop
  df$cMMb <- cmmb
  df$tag  <- tag
  df
}

ne <- dplyr::bind_rows(lapply(ne_files, parse_one))
if (!nrow(ne)) stop("Parsed no Ne rows from ", length(ne_files), " files.")

# GONE's estimates degrade in the deeper generations; the recent window is the
# part that speaks to a 1960s-70s introduction, so the plot is truncated there.
ne_recent <- ne %>% dplyr::filter(generation <= 150)

out_csv <- file.path(dir_gone, "ne_recent.csv")
write.csv(ne_recent, out_csv, row.names = FALSE)
message("Saved: ", out_csv, " (", nrow(ne_recent), " rows, ",
        length(unique(ne_recent$tag)), " runs)")

# --- plot ---------------------------------------------------------------------
# Colour = population, linetype = cM/Mb, so the sensitivity runs read as variants
# of the same population rather than as separate populations.
pop_cols <- c(Italy = unname(global_pca_cols["Italy"]),
              Australia = unname(global_pca_cols["Australia"]),
              USA = unname(global_pca_cols["North America"]))

p <- ggplot(ne_recent, aes(x = generation, y = Ne,
                           colour = pop, linetype = factor(cMMb), group = tag)) +
  geom_line(linewidth = 0.8) +
  scale_y_log10(labels = scales::comma) +
  scale_colour_manual(values = pop_cols, name = "Population") +
  scale_linetype_discrete(name = "cM/Mb") +
  labs(x = "Generations before present", y = expression(N[e])) +
  theme_bw(base_size = 11)

out_png <- file.path(dir_gone_res, "gone_trajectories.png")
ggsave(out_png, p, width = 18, height = 11, units = "cm", dpi = 300, bg = "white")
message("Saved: ", out_png)

# --- headline numbers for the overnight report --------------------------------
gone_summary <- ne_recent %>%
  dplyr::group_by(pop, cMMb) %>%
  dplyr::summarise(
    Ne_gen1     = Ne[which.min(generation)],
    Ne_gen50    = Ne[which.min(abs(generation - 50))],
    Ne_gen100   = Ne[which.min(abs(generation - 100))],
    Ne_min      = min(Ne), Ne_max = max(Ne),
    .groups = "drop") %>%
  dplyr::mutate(fold_decline = Ne_max / Ne_gen1)

out_sum <- file.path(dir_gone, "gone_summary.csv")
write.csv(gone_summary, out_sum, row.names = FALSE)
message("Saved: ", out_sum)
print(as.data.frame(gone_summary))

message("gone_plot.R completed successfully")
