# admixture.R  ADMIXTURE CV-error curve + K=2..8 ancestry barplot, for one SNP set
# Run:     OT_ADMIX_SET=<maf5|mac1|mac2|maf1> Rscript 02_structure/admixture/scripts/admixture.R
# Inputs:  02_structure/admixture/files/<set>_R95_all192/admixture.{2..9}.Q, admixture.nosex,
#          log{1..9}.out (CV error); config: points_subr, pops, sites_coords, admix_cols
# Outputs: 02_structure/admixture/results/<set>/Admixture_<set>_R95_cv_curve.pdf
#          02_structure/admixture/results/<set>/Admixture_plot_<set>_R95_k2-8.{pdf,svg}
#          02_structure/admixture/files/<set>_R95_all192/admixture_long.rds
# (External ADMIXTURE step: see 02_structure/admixture/scripts/admixture.sh)

source("project_tools/config.R")

set_dir <- dir_admix_set()
res_dir <- file.path(dir_admixture_res, admix_set)
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
path_nosex <- file.path(set_dir, "admixture.nosex")
stopifnot(file.exists(path_nosex))
dir_admix_Q_files <- set_dir

samples <-
  read.csv(path_nosex, sep = "\t", header = FALSE) %>%
  dplyr::select(2) %>% unlist() %>% c()

k.select <- 9
in.ls <- list(); long.ls <- list()
for (i in 2:k.select) {
  qf <- file.path(dir_admix_Q_files, paste0("admixture.", i, ".Q"))
  if (!file.exists(qf)) stop("Missing Q matrix: ", qf,
    "\nRun first: bash 02_structure/admixture/scripts/admixture.sh")
  x <- read.csv(sep = " ", qf, header = FALSE)
  colnames(x) <- paste0("pop", 1:i)
  x$id <- samples
  x$k  <- paste0("k = ", i)
  in.ls[[i - 1]]   <- x
  long.ls[[i - 1]] <- tidyr::pivot_longer(x, cols = 1:i)
}
names(in.ls) <- paste0("K=", 2:k.select)
names(long.ls) <- paste0("K=", 2:k.select)

long.df <-
  dplyr::bind_rows(long.ls) %>%
  dplyr::right_join(pops) %>%
  dplyr::right_join(points_subr) %>%
  dplyr::right_join(sites_coords, "site") %>%
  dplyr::mutate(Name = ifelse(Name == "USA_midWest", "USA_mid-West",
                       ifelse(Name == "USA_east", "USA_East", Name))) %>%
  dplyr::mutate(
    sub_pop_usa.aus = ifelse(Name %in% c("USA_mid-West", "USA_East", "Australia_East"),
                             pop_name, Name),
    continent = ifelse(Name %in% c("USA_mid-West", "USA_East", "USA_Florida"), "North America",
                ifelse(Name %in% c("Australia_East", "Australia_West", "Australia_Canberra"),
                       "Australia", "Europe")) %>%
      as.factor() %>% relevel("Europe"))

cols <- admix_cols

# --- CV-error curve ------------------------------------------------------------
cv <- do.call(rbind, lapply(1:9, function(k) {
  l <- grep("^CV error", readLines(file.path(set_dir, paste0("log", k, ".out"))), value = TRUE)
  data.frame(k = k, cv = as.numeric(sub(".*: ", "", l)))
}))
cv_p <-
  ggplot(cv, aes(k, cv)) + theme_bw() +
  geom_line() + geom_point(size = 3) +
  geom_point(data = cv[which.min(cv$cv), ], col = "red", size = 4) +
  scale_x_continuous(breaks = 1:9) + labs(x = "K", y = "Cross-validation error")
f_cv <- file.path(res_dir, paste0("Admixture_", admix_set, "_R95_cv_curve.pdf"))
ggsave(f_cv, plot = cv_p, device = "pdf", units = "cm", width = 12, height = 6)
message("Saved: ", f_cv)

# --- ancestry barplot (K = 2..8) ---------------------------------------------
adm.p <-
  long.df %>%
  dplyr::filter(k %in% paste0("k = ", c(2:8))) %>%
  dplyr::mutate(Name = gsub("Australia_", "", Name) %>%
                  gsub("USA_", "", .) %>% gsub("_North", "", .) %>% gsub("_South", "", .)) %>%
  dplyr::mutate(ID = gsub("_sorted_algn", "", id),
                Name = gsub("_", "\n", Name)) %>%
  dplyr::mutate(Name = factor(Name, levels = c("mid-West", "East", "Florida", "Canberra",
                                               "West", "Italy", "France", "Spain")[8:1] %>%
                                gsub("_", "\n", .))) %>%
  dplyr::mutate(continent = factor(continent, levels = c("North America", "Europe", "Australia"))) %>%
  dplyr::mutate(n_blank = as.numeric(as.factor(sub_pop_usa.aus))) %>%
  dplyr::mutate(sub_pop_usa.aus_blank = strrep(" ", times = n_blank)) %>%
  ggplot() +
  theme_classic() +
  geom_col(aes(id, value, fill = name), col = "gray10",
           position = "stack", width = 1, lwd = 0.1) +
  ggh4x::facet_nested(k ~ continent + Name, scales = "free", switch = "y", space = "free") +
  scale_fill_manual(values = cols) +
  labs(fill = "Pop", x = NULL) +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(),
        axis.line = element_blank(), axis.ticks.y = element_blank(),
        strip.text.x = element_text(size = 10, margin = margin(.25, 0, .25, 0, "cm"), vjust = 0.5),
        strip.text.y = element_text(size = 13),
        legend.position = "none", legend.direction = "horizontal",
        axis.text.x = element_blank(), axis.ticks = element_blank(),
        panel.spacing = unit(0.2, "lines"))

f_bar <- file.path(res_dir, paste0("Admixture_plot_", admix_set, "_R95_k2-8"))
ggsave(paste0(f_bar, ".pdf"), adm.p, device = "pdf", units = "cm", width = 30, height = 12)
ggsave(paste0(f_bar, ".svg"), adm.p, device = "svg", units = "cm", width = 30, height = 12)
message("Saved: ", f_bar, ".pdf")

out <- file.path(set_dir, "admixture_long.rds")
saveRDS(long.df, out)
message("Saved: ", out)
message("admixture.R completed successfully")
