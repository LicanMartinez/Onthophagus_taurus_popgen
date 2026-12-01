# gone_calib.R  Calibrate GONE's cM/Mb against the ABC founding times (D2 reopened).
#
# The problem D2 left open: GONE needs a recombination rate, none has been
# measured in any scarab, and changing cM/Mb slides the whole Ne trajectory in
# time (and reshapes it). With cM/Mb = 3 the Australian and North American
# bottlenecks fell on the documented introductions; with 1.7 or 4.9 they moved
# by decades. The way out (Lican, 2026-10-05): date the bottleneck with a method
# that does NOT depend on recombination -- DIYABC-RF -- and keep the cM/Mb whose
# GONE trajectory puts the bottleneck at that date.
#
# Both methods count GENERATIONS BEFORE SAMPLING, so the comparison needs no
# voltinism assumption. Only the fallback for Australia (whose founding time
# ABC does not identify) goes through calendar years x generations per year.
#
# Dating the bottleneck in one GONE run (criterion set by Lican): slide a window
# of L generations (L odd) along the trajectory; in each, Delta = log10 Ne at the
# older edge - log10 Ne at the recent edge, i.e. the DROP towards the present
# (a recovery is negative and never wins). The window with the largest Delta is
# the bottleneck and its centre generation is the date. Windows must lie wholly
# in the measured zone, generation >= 10 (1/(2 hc), hc = 0.05; below that GONE
# extrapolates) and <= params$gone_calib_gmax. L = 11 primary, 7 and 15 as
# sensitivity (params$gone_calib_L).
#
# Inputs:
#   04_demography/gone/files/calib/Output_Ne_<POP>_cM<X>   (gone_calib.slurm, job 432099)
#   04_demography/gone/files/calib/verify.tsv              (cMMb applied on every chromosome)
#   06_simulations/abc/files/abc_bottlenecks_R2R3.csv      (abc_estimates.R)
# Outputs (04_demography/gone/files/calib/):
#   gone_calib_dates.csv    one row per pop x cM/Mb x L: bottleneck date, Delta, Ne at the bottleneck
#   gone_calib_scores.csv   one row per cM/Mb x L: distance to the ABC targets, per pop and joint
#   gone_calib_choice.csv   the adopted cM/Mb and the range compatible with the ABC 90% CI
#   fig_gone_calib.{png,pdf}
#
#   Rscript 04_demography/gone/scripts/gone_calib.R

source("project_tools/config.R")

# GONE_CALIB_DIR overrides where runs are read and results written -- used once to
# test the window rule on the 19b runs (job 430750) before the grid existed.
dir_gone_calib <- Sys.getenv("GONE_CALIB_DIR", dir_gone_calib)
dir_gone_calib_res <- sub("/files/", "/results/", dir_gone_calib, fixed = TRUE)
dir.create(dir_gone_calib_res, recursive = TRUE, showWarnings = FALSE)

GEN_MEAS <- 10                                   # 1/(2 hc), hc = 0.05
L_ALL    <- params$gone_calib_L
L_MAIN   <- L_ALL[1]
GMAX     <- params$gone_calib_gmax
stopifnot(all(L_ALL %% 2 == 1))

# --- GONE runs ----------------------------------------------------------------
# Same reader as gone_subpops_plot.R: line 1 is prose, line 2 the header; only
# rows that start with an integer are data. Tag = <POP>_cM<VALUE>.
read_gone <- function(path) {
  tag <- sub("^Output_Ne_", "", basename(path))
  ln  <- readLines(path, warn = FALSE)
  ln  <- ln[grepl("^[0-9]+\\s", ln)]
  if (!length(ln)) return(NULL)
  df <- utils::read.table(text = paste(ln, collapse = "\n"), col.names = c("generation", "Ne"))
  df$pop  <- sub("_cM[0-9.]+$", "", tag)
  df$cMMb <- as.numeric(sub("^.*_cM", "", tag))
  df
}
files <- list.files(dir_gone_calib, "^Output_Ne_", full.names = TRUE)
if (!length(files)) stop("No Output_Ne_* in ", dir_gone_calib,
  "\nRun gone_calib.slurm on Serafin and download out_calib/ there first.")
ne <- dplyr::bind_rows(lapply(files, read_gone))

verify_f <- file.path(dir_gone_calib, "verify.tsv")
if (file.exists(verify_f)) {
  v <- read.delim(verify_f, header = FALSE, col.names = c("tag", "status", "chrom"))
  if (any(v$status != "OK")) warning("GONE runs not OK (cM/Mb not applied?): ",
                                     paste(v$tag[v$status != "OK"], collapse = ", "))
  message("verify.tsv: ", sum(v$status == "OK"), "/", nrow(v), " runs OK")
}

# --- sliding-window bottleneck date -------------------------------------------
bottleneck <- function(d, L) {
  d <- d[order(d$generation), ]
  h <- (L - 1) / 2
  centres <- (GEN_MEAS + h):(GMAX - h)
  lne <- setNames(log10(d$Ne), d$generation)
  delta <- vapply(centres, function(c)
    lne[[as.character(c + h)]] - lne[[as.character(c - h)]], numeric(1))
  i <- which.max(delta)
  c0 <- centres[i]
  # Ne at the bottleneck: the trough reached after the drop starts, measured
  # zone only (from the window's centre to generation 10).
  after <- d[d$generation >= GEN_MEAS & d$generation <= c0, ]
  data.frame(L = L, gen_bottleneck = c0, delta_log10 = delta[i],
             Ne_before = d$Ne[d$generation == c0 + h],
             Ne_bottleneck = min(after$Ne),
             gen_trough = after$generation[which.min(after$Ne)])
}
dates <- ne |>
  dplyr::group_by(pop, cMMb) |>
  dplyr::group_modify(~ dplyr::bind_rows(lapply(L_ALL, function(L) bottleneck(.x, L)))) |>
  dplyr::ungroup()
write.csv(dates, file.path(dir_gone_calib, "gone_calib_dates.csv"), row.names = FALSE)

# --- ABC targets (generations before sampling) ----------------------------------
abc <- read.csv(file.path(dir_abc, "abc_bottlenecks_R2R3.csv"), stringsAsFactors = FALSE)
pick <- function(stage, param) abc[abc$stage == stage & abc$param == param, ]
tiU <- pick("R3", "tiU")
# Australia: use ABC only if it identifies the founding time; otherwise the
# documented stocking window x the voltinism bracket.
ti_aus <- rbind(pick("R2", "ti"), pick("R3", "tiA"))
if (any(ti_aus$identified)) {
  a <- ti_aus[ti_aus$identified, ][1, ]
  aus_target <- data.frame(pop = "Australia", median = a$median, lo = a$q05, hi = a$q95,
                           source = paste0("ABC ", a$stage, " ", a$param))
} else {
  yrs <- params$sampling_year - rev(params$intro_years$Australia)   # 45, 55
  lo <- min(yrs) * min(params$gen_per_year); hi <- max(yrs) * max(params$gen_per_year)
  aus_target <- data.frame(pop = "Australia", median = sqrt(lo * hi), lo = lo, hi = hi,
                           source = sprintf("stocking %d-%d x %g-%g gen/yr (ABC ti not identified)",
                                            params$intro_years$Australia[1], params$intro_years$Australia[2],
                                            min(params$gen_per_year), max(params$gen_per_year)))
}
targets <- rbind(
  data.frame(pop = "USA", median = tiU$median, lo = tiU$q05, hi = tiU$q95,
             source = "ABC R3 tiU (identified)"),
  aus_target)
print(targets, row.names = FALSE)

# Distance of a GONE date to a target, in log generations, in units of the
# target's 90% half-interval on the side the date falls: |z| <= 1 means the GONE
# bottleneck lies inside the ABC 90% interval.
zscore <- function(g, t) {
  side <- ifelse(g >= t$median, log(t$hi) - log(t$median), log(t$median) - log(t$lo))
  (log(g) - log(t$median)) / side
}
dates$z <- NA_real_
for (p in targets$pop) {
  k <- dates$pop == p
  dates$z[k] <- zscore(dates$gen_bottleneck[k], targets[targets$pop == p, ])
}
scores <- dates |>
  dplyr::select(pop, cMMb, L, gen_bottleneck, z) |>
  tidyr::pivot_wider(names_from = pop, values_from = c(gen_bottleneck, z)) |>
  dplyr::mutate(z_joint = sqrt((z_USA^2 + z_Australia^2) / 2),
                both_inside = abs(z_USA) <= 1 & abs(z_Australia) <= 1,
                usa_inside  = abs(z_USA) <= 1) |>
  dplyr::arrange(L, cMMb)
write.csv(scores, file.path(dir_gone_calib, "gone_calib_scores.csv"), row.names = FALSE)

choice <- scores |>
  dplyr::group_by(L) |>
  dplyr::summarise(
    cMMb_best      = cMMb[which.min(z_joint)],
    z_joint_best   = min(z_joint),
    cMMb_best_usa  = cMMb[which.min(abs(z_USA))],
    both_inside_lo = if (any(both_inside)) min(cMMb[both_inside]) else NA,
    both_inside_hi = if (any(both_inside)) max(cMMb[both_inside]) else NA,
    n_both_inside  = sum(both_inside),
    usa_inside_lo  = if (any(usa_inside)) min(cMMb[usa_inside]) else NA,
    usa_inside_hi  = if (any(usa_inside)) max(cMMb[usa_inside]) else NA,
    .groups = "drop") |>
  dplyr::mutate(primary = L == L_MAIN)
write.csv(choice, file.path(dir_gone_calib, "gone_calib_choice.csv"), row.names = FALSE)
message("Calibration choice:"); print(as.data.frame(choice), row.names = FALSE)

# --- figure ---------------------------------------------------------------------
best <- choice$cMMb_best[choice$primary]
pop_lab  <- c(Australia = "Australia", USA = "North America")
pop_cols <- c(Australia = unname(global_pca_cols["Australia"]),
              USA = unname(global_pca_cols["North America"]))

d_main <- dates[dates$L == L_MAIN, ]
d_sens <- dates |> dplyr::group_by(pop, cMMb) |>
  dplyr::summarise(lo = min(gen_bottleneck), hi = max(gen_bottleneck), .groups = "drop")
compat <- choice[choice$primary, ]

HW <- min(diff(sort(unique(scores$cMMb)))) / 2   # half grid step (0.125 on the 0.25 grid; dense grid 2026-10-26)
pA <- ggplot() +
  geom_rect(data = targets, aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi, fill = pop),
            alpha = 0.15) +
  geom_hline(data = targets, aes(yintercept = median, colour = pop), linetype = "dashed",
             linewidth = 0.4) +
  geom_rect(data = with(scores[scores$L == L_MAIN & scores$both_inside, ],
                        data.frame(lo = cMMb - HW, hi = cMMb + HW)),
            aes(xmin = lo, xmax = hi, ymin = 0, ymax = Inf), fill = "grey50", alpha = 0.15,
            inherit.aes = FALSE) +
  geom_linerange(data = d_sens, aes(x = cMMb, ymin = lo, ymax = hi, colour = pop),
                 linewidth = 0.4, alpha = 0.6,
                 position = position_dodge(width = 0.1)) +
  geom_line(data = d_main, aes(cMMb, gen_bottleneck, colour = pop), linewidth = 0.6) +
  geom_point(data = d_main, aes(cMMb, gen_bottleneck, colour = pop), size = 1.6) +
  scale_colour_manual(values = pop_cols, labels = pop_lab, name = NULL) +
  scale_fill_manual(values = pop_cols, labels = pop_lab, name = NULL) +
  scale_y_log10(breaks = c(10, 20, 50, 100, 200)) +
  scale_x_continuous(breaks = seq(1, 6, 0.5)) +
  labs(x = "cM/Mb used by GONE",
       y = "Bottleneck date in GONE\n(generations ago)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

traj <- ne[ne$cMMb == best & ne$generation <= GMAX, ]
nb <- abc[abc$param %in% c("NbU", "NbA") & abc$stage == "R3", ]
nb$pop <- ifelse(nb$param == "NbU", "USA", "Australia")
nb$x <- targets$median[match(nb$pop, targets$pop)]
pB <- ggplot() +
  annotate("rect", xmin = 1, xmax = GEN_MEAS, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_rect(data = targets, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, fill = pop),
            alpha = 0.12) +
  geom_step(data = traj, aes(generation, Ne, colour = pop), linewidth = 0.7, direction = "vh") +
  geom_pointrange(data = nb, aes(x = x, y = median, ymin = q05, ymax = q95, colour = pop),
                  shape = 21, fill = "white", size = 0.3) +
  geom_vline(data = d_main[d_main$cMMb == best, ],
             aes(xintercept = gen_bottleneck, colour = pop), linetype = "dotted") +
  scale_colour_manual(values = pop_cols, labels = pop_lab, name = NULL) +
  scale_fill_manual(values = pop_cols, labels = pop_lab, name = NULL) +
  scale_x_continuous(breaks = c(1, 10, 25, 50, 75, 100, 150, 200)) +
  scale_y_log10(labels = scales::label_comma()) +
  labs(x = sprintf("Generations before sampling (GONE, cM/Mb = %g)", best),
       y = expression(N[e])) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", panel.grid.minor = element_blank())

# Panel B (trajectory + ABC) became the canonical Fig_demography (fig_demography.R);
# this figure keeps only the calibration panel and is the supplementary justification.
# The vertical line marks the cM/Mb used in Figure 4 (the joint optimum). The axis shows only the coleopteran range
# (D2-quater, Lican 2026-10-26): 1.7 = obligate-crossover floor, 4.9 = highest beetle measure (Ips); the grid points
# inside it are 1.75-4.75. The scores and the optimum above still use the whole grid.
CM_RANGE <- c(1.7, 4.9)
in_range <- function(p) { for (i in seq_along(p$layers)) { dd <- p$layers[[i]]$data
  if (is.data.frame(dd) && "cMMb" %in% names(dd)) p$layers[[i]]$data <- dd[dd$cMMb >= CM_RANGE[1] & dd$cMMb <= CM_RANGE[2], ]
  if (is.data.frame(dd) && all(c("lo", "hi") %in% names(dd)) && !"pop" %in% names(dd))   # both-inside band
    p$layers[[i]]$data <- dd[dd$lo + HW >= CM_RANGE[1] & dd$hi - HW <= CM_RANGE[2], ] }
  p + scale_x_continuous(breaks = seq(2, 4.5, 0.5), limits = CM_RANGE, expand = c(0.02, 0)) }
for (v in list(list(cm = best, sfx = ""))) {
  fig <- in_range(pA) + geom_vline(xintercept = v$cm, linewidth = 0.4)
  for (ext in c("png", "pdf", "svg"))
    ggsave(file.path(dir_gone_calib_res, paste0("fig_gone_calib", v$sfx, ".", ext)), fig,
           width = 17, height = 9.5, units = "cm", dpi = 400, bg = "white", device = if (ext == "svg") svglite::svglite else NULL)
}
message("Wrote ", file.path(dir_gone_calib_res, "fig_gone_calib.png"))
