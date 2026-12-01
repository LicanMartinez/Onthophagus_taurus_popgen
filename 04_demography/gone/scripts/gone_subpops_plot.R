# gone_subpops_plot.R  GONE Ne(t) per deme -- the Wahlund test of decision D2
# -----------------------------------------------------------------------------
# D2 (admin_docs/PLAN.md) discarded GONE at the COUNTRY level: Italy ran to
# Ne ~4 M and no trajectory survived the cM/Mb self-consistency test. GONE
# assumes one panmictic population; Australia and the USA are three demes each,
# so pooling them is a Wahlund mixture. This module reads the per-DEME runs of
# `GONE_SET=subpops bash 04_demography/gone/scripts/gone.sh` and asks whether splitting the
# structure out rescues the method.
#
# Inputs:  04_demography/gone/files/subpops/Output_Ne_<DEME>_cM<X>   (gone.sh, subpops)
#          04_demography/gone/files/subpops/gone_snp_counts.tsv
#          00_shared_preProcessingAndAnalysis/01_data/popmaps/demes/samples_<DEME>.txt          (n per deme)
#          04_demography/gone/files/countries/Output_Ne_<COUNTRY>_cM<X>           (D2 baseline, optional)
# Outputs: 04_demography/gone/files/subpops/ne_subpops.csv
#          04_demography/gone/results/subpops/gone_subpops_gen.png
#          04_demography/gone/results/subpops/gone_subpops_calendar.png
#          04_demography/gone/files/subpops/gone_subpops_summary.csv
#
# TIME AXIS. GONE reports generations, and two unknowns stretch them:
#   - cM/Mb (no linkage map exists for O. taurus): generations are on the
#     cMMb = 3 scale; the 1.7 / 4.9 runs show how far the axis can slide.
#   - voltinism: 1 gen/yr (Europe, northern USA) to 2.5 (eastern US front;
#     Rohner & Moczek 2020). So each introduction is drawn as a BAND from its
#     date at 1 gen/yr to the same date at 2.5 gen/yr, never as a single line.
# Below ~10 generations nothing is measured: with hc = 0.05 the loosest linkage
# GONE uses informs about 1/(2c) = 10 generations back, so generations 1-9 are
# model extrapolation. They are drawn (an artefact there should be visible),
# but shaded.

source("project_tools/config.R")

GEN_MAX    <- 150
GEN_MEAS   <- 10                      # 1/(2*hc), hc = 0.05
CMMB_REF   <- params$gone_cmmb        # 3: the scale generations are reported on
YEAR0      <- params$sampling_year
GPY        <- params$gen_per_year     # c(1, 2.5)

if (!dir.exists(dir_gone_subpops) ||
    !length(list.files(dir_gone_subpops, pattern = "^Output_Ne_")))
  stop("No Output_Ne_* files in ", dir_gone_subpops,
       "\nRun first (in WSL): GONE_SET=subpops bash 04_demography/gone/scripts/gone.sh")

# --- Deme metadata -----------------------------------------------------------
demes <- data.frame(
  pop   = params$gone_subpops,
  range = c(rep("Australia", 3), rep("North America", 3), rep("Europe", 3),
            "Australia", "North America"),
  deme  = c("West", "East", "Canberra", "Florida", "East", "Mid-West",
            "Spain", "France", "Italy", "all demes pooled", "all demes pooled"),
  stringsAsFactors = FALSE)
demes$col <- c(aus_region_cols[c("West", "East", "Canberra")],
               usa_region_cols[c("Florida", "East", "Mid-West")],
               global_pca_cols[c("Spain", "France", "Italy")],
               global_pca_cols[c("Australia", "North America")])
demes$n <- vapply(demes$pop, function(p) {
  f <- file.path(dir_deme_popmaps, paste0("samples_", p, ".txt"))
  if (file.exists(f)) sum(nzchar(trimws(readLines(f, warn = FALSE)))) else NA_integer_
}, integer(1))
demes$low_n <- !is.na(demes$n) & demes$n < params$gone_min_n
demes$panel <- sprintf("%s: %s (n = %s%s)", demes$range, demes$deme, demes$n,
                       ifelse(demes$low_n, ", below 15", ""))

snp_counts <- file.path(dir_gone_subpops, "gone_snp_counts.tsv")
if (file.exists(snp_counts)) {
  sc <- read.delim(snp_counts, stringsAsFactors = FALSE)
  demes$snps <- sc$snps_after_genic_and_monomorphic_filter[match(demes$pop, sc$pop)]
} else demes$snps <- NA

# --- Parse --------------------------------------------------------------------
# File name carries the run: Output_Ne_<POP>_cM<VALUE>; POP may contain "_".
# Line 1 is prose, line 2 the header; only rows starting with an integer are data.
read_gone <- function(path) {
  tag  <- sub("^Output_Ne_", "", basename(path))
  pop  <- sub("_cM[0-9.]+$", "", tag)
  cmmb <- as.numeric(sub("^.*_cM", "", tag))
  ln   <- readLines(path, warn = FALSE)
  ln   <- ln[grepl("^[0-9]+\\s", ln)]
  if (!length(ln)) return(NULL)
  df <- utils::read.table(text = paste(ln, collapse = "\n"),
                          col.names = c("generation", "Ne"))
  df$pop <- pop; df$cMMb <- cmmb; df$tag <- tag
  df
}
read_dir <- function(d) {
  f <- list.files(d, pattern = "^Output_Ne_", full.names = TRUE)
  dplyr::bind_rows(lapply(f, read_gone))
}

ne_all <- read_dir(dir_gone_subpops) %>% dplyr::filter(pop %in% demes$pop)
if (!nrow(ne_all)) stop("Parsed no Ne rows for the demes in params$gone_subpops.")
missing <- setdiff(outer(demes$pop, c(CMMB_REF, params$gone_cmmb_sens),
                         function(p, c) paste0(p, "_cM", c)), unique(ne_all$tag))
if (length(missing))
  message("NOTE: runs not (yet) available: ", paste(missing, collapse = ", "))

ne_all <- ne_all %>%
  dplyr::left_join(demes[, c("pop", "range", "deme", "panel", "col")], by = "pop") %>%
  dplyr::mutate(panel = factor(panel, levels = demes$panel))

ne_win <- ne_all %>% dplyr::filter(generation <= GEN_MAX)
out_csv <- file.path(dir_gone_subpops, "ne_subpops.csv")
write.csv(ne_win, out_csv, row.names = FALSE)
message("Saved: ", out_csv, " (", nrow(ne_win), " rows, ",
        length(unique(ne_win$tag)), " runs)")

# --- cM/Mb self-consistency (the D2 test, now as code) -------------------------
# If cM/Mb only rescales time, a trajectory run at cMMb = x, with its generation
# axis multiplied by x / 3, must land on the cMMb = 3 trajectory. (Comparing Ne
# at the SAME raw generation would penalise exactly the shift that is allowed.)
# Metric: per pair of cM/Mb values, the median |delta log10 Ne| over a common
# grid of generations 10-150 on the cMMb = 3 scale; the deme's score is the
# worst pair. D2's country-level values: 0.62 (neutral set), USA alone 0.29.
consistency <- function(df) {
  grid <- seq(GEN_MEAS, GEN_MAX, by = 1)
  cms  <- sort(unique(df$cMMb))
  if (length(cms) < 2) return(NA_real_)
  curves <- lapply(cms, function(cm) {
    d <- df[df$cMMb == cm, ]
    g <- d$generation * cm / CMMB_REF
    ok <- grid >= min(g) & grid <= max(g)
    out <- rep(NA_real_, length(grid))
    out[ok] <- stats::approx(log10(g), log10(d$Ne), xout = log10(grid[ok]))$y
    out
  })
  pairs <- utils::combn(seq_along(cms), 2)
  max(apply(pairs, 2, function(ij)
    stats::median(abs(curves[[ij[1]]] - curves[[ij[2]]]), na.rm = TRUE)))
}

cons <- ne_all %>% dplyr::group_by(pop) %>%
  dplyr::group_modify(~ data.frame(cmmb_inconsistency = consistency(.x))) %>%
  dplyr::ungroup()

# Same metric on D2's country-level runs, so the comparison is computed rather
# than quoted. Absent files are simply skipped.
country <- read_dir(dir_gone)
cons_country <- if (nrow(country)) {
  country %>% dplyr::group_by(pop) %>%
    dplyr::group_modify(~ data.frame(country_inconsistency = consistency(.x))) %>%
    dplyr::ungroup()
} else data.frame(pop = character(), country_inconsistency = numeric())
deme_country <- c(Australia_West = "Australia", Australia_East = "Australia",
                  Australia_Canberra = "Australia", USA_Florida = "USA",
                  USA_east = "USA", USA_midWest = "USA", Spain = "Spain",
                  France = "France", Italy = "Italy",
                  Australia = "Australia", USA = "USA")

# --- Introduction bands ----------------------------------------------------------
# generation = (YEAR0 - year) * gen_per_year + 1, so generation 1 = sampling.
# Band = earliest date at the fastest voltinism to latest date at the slowest.
intro_for <- function(pop) {
  key <- if (pop %in% names(params$intro_years)) pop else
         if (grepl("^Australia", pop)) "Australia" else
         if (grepl("^USA", pop)) "USA" else NA
  if (is.na(key)) return(NULL)
  yrs <- params$intro_years[[key]]
  data.frame(pop = pop,
             xmin = (YEAR0 - max(yrs)) * min(GPY) + 1,
             xmax = (YEAR0 - min(yrs)) * max(GPY) + 1,
             year_min = min(yrs), year_max = max(yrs))
}
bands <- dplyr::bind_rows(lapply(demes$pop, intro_for)) %>%
  dplyr::left_join(demes[, c("pop", "panel")], by = "pop") %>%
  dplyr::mutate(panel = factor(panel, levels = demes$panel))
message("Introduction bands (generations, cMMb = ", CMMB_REF, " scale):")
print(as.data.frame(bands[, c("pop", "year_min", "year_max", "xmin", "xmax")]))

# --- Figure A: generations ---------------------------------------------------------
cm_lty <- setNames(c("solid", "22", "62"),
                   c(CMMB_REF, sort(params$gone_cmmb_sens)))
deme_cols <- setNames(demes$col, demes$pop)

p_gen <- ggplot(ne_win, aes(generation, Ne, group = tag)) +
  annotate("rect", xmin = 1, xmax = GEN_MEAS, ymin = 0, ymax = Inf,
           fill = "grey85", alpha = 0.6) +
  geom_rect(data = bands, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf),
            fill = "#B2182B", alpha = 0.12) +
  geom_line(colour = "grey15", linewidth = 1.25,
            aes(linetype = factor(cMMb))) +                 # outline: pale palette
  geom_line(aes(colour = pop, linetype = factor(cMMb)), linewidth = 0.8) +
  scale_colour_manual(values = deme_cols, guide = "none") +
  scale_linetype_manual(values = cm_lty, name = "cM/Mb") +
  scale_x_continuous(limits = c(1, GEN_MAX), breaks = c(1, 10, 25, 50, 75, 100, 125, 150),
                     expand = c(0, 0)) +
  scale_y_log10(labels = scales::label_comma()) +
  annotation_logticks(sides = "l", linewidth = 0.3) +
  facet_wrap(~ panel, ncol = 3) +
  labs(x = paste0("Generations before sampling (cM/Mb = ", CMMB_REF, " scale)"),
       y = expression(N[e]),
       title = expression(italic("Onthophagus taurus")~"— GONE"~N[e](t)~"per deme"),
       subtitle = paste0(
         "Grey: generations 1-", GEN_MEAS - 1, " are extrapolation (hc = 0.05).  ",
         "Red band: introduction at 1-2.5 gen/yr (Australia 1965-75, West 1974; ",
         "N. America first record 1971).")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        strip.text = element_text(face = "bold", size = 8),
        plot.subtitle = element_text(size = 7.5))

out_gen <- file.path(dir_gone_subpops_res, "gone_subpops_gen.png")
ggsave(out_gen, p_gen, width = 24, height = 26, units = "cm", dpi = 300, bg = "white")
message("Saved: ", out_gen)

# --- Figure B: calendar years (cMMb = 3, 1 gen/yr) -----------------------------------
cal <- ne_all %>%
  dplyr::filter(cMMb == CMMB_REF) %>%
  dplyr::mutate(year = YEAR0 - (generation - 1) / min(GPY)) %>%
  dplyr::filter(year >= YEAR0 - GEN_MAX)
vl <- dplyr::bind_rows(lapply(demes$pop, function(p) {
  b <- intro_for(p); if (is.null(b)) return(NULL)
  data.frame(pop = p, year = unique(c(b$year_min, b$year_max)))
})) %>%
  dplyr::left_join(demes[, c("pop", "panel")], by = "pop") %>%
  dplyr::mutate(panel = factor(panel, levels = demes$panel))

p_cal <- ggplot(cal, aes(year, Ne)) +
  annotate("rect", xmin = YEAR0 - (GEN_MEAS - 1), xmax = YEAR0, ymin = 0, ymax = Inf,
           fill = "grey85", alpha = 0.6) +
  geom_vline(data = vl, aes(xintercept = year), linetype = "dashed", colour = "grey35") +
  geom_line(colour = "grey15", linewidth = 1.25) +
  geom_line(aes(colour = pop), linewidth = 0.8) +
  scale_colour_manual(values = deme_cols, guide = "none") +
  scale_x_continuous(limits = c(YEAR0 - GEN_MAX, YEAR0),
                     breaks = seq(1870, YEAR0, by = 25), expand = c(0, 0)) +
  scale_y_log10(labels = scales::label_comma()) +
  annotation_logticks(sides = "l", linewidth = 0.3) +
  facet_wrap(~ panel, ncol = 3) +
  labs(x = "Year", y = expression(N[e]),
       title = expression(italic("Onthophagus taurus")~"— GONE"~N[e](t)~"per deme, calendar axis"),
       subtitle = paste0("cM/Mb = ", CMMB_REF, ", 1 generation/year, sampling = ", YEAR0,
                         ". At 2.5 gen/yr the same curve compresses into the last ",
                         round(GEN_MAX / max(GPY)), " years. Dashed: introduction dates.")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", size = 8),
        plot.subtitle = element_text(size = 7.5))

out_cal <- file.path(dir_gone_subpops_res, "gone_subpops_calendar.png")
ggsave(out_cal, p_cal, width = 24, height = 26, units = "cm", dpi = 300, bg = "white")
message("Saved: ", out_cal)

# --- Summary table ------------------------------------------------------------------
ne_at <- function(d, g) d$Ne[which.min(abs(d$generation - g))]
summ <- ne_all %>%
  dplyr::filter(cMMb == CMMB_REF) %>%
  dplyr::group_by(pop) %>%
  dplyr::summarise(
    Ne_gen1   = ne_at(dplyr::cur_data(), 1),
    Ne_gen10  = ne_at(dplyr::cur_data(), 10),
    Ne_gen25  = ne_at(dplyr::cur_data(), 25),
    Ne_gen50  = ne_at(dplyr::cur_data(), 50),
    Ne_gen100 = ne_at(dplyr::cur_data(), 100),
    Ne_gen150 = ne_at(dplyr::cur_data(), 150),
    Ne_min_10_150 = min(Ne[generation >= GEN_MEAS & generation <= GEN_MAX]),
    gen_of_min    = generation[generation >= GEN_MEAS & generation <= GEN_MAX][
                      which.min(Ne[generation >= GEN_MEAS & generation <= GEN_MAX])],
    Ne_max_10_150 = max(Ne[generation >= GEN_MEAS & generation <= GEN_MAX]),
    .groups = "drop") %>%
  dplyr::mutate(max_over_min = Ne_max_10_150 / Ne_min_10_150) %>%
  dplyr::left_join(cons, by = "pop") %>%
  dplyr::mutate(country = deme_country[pop]) %>%
  dplyr::left_join(cons_country, by = c("country" = "pop")) %>%
  dplyr::right_join(demes[, c("pop", "range", "deme", "n", "low_n", "snps")], by = "pop") %>%
  dplyr::relocate(range, deme, pop, n, low_n, snps) %>%
  dplyr::arrange(match(pop, demes$pop))

out_sum <- file.path(dir_gone_subpops, "gone_subpops_summary.csv")
write.csv(summ, out_sum, row.names = FALSE)
message("Saved: ", out_sum)
print(as.data.frame(summ), digits = 3)

message("gone_subpops_plot.R completed successfully")
