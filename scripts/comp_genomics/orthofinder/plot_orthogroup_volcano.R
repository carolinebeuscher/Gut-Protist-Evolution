#!/usr/bin/env Rscript
# Draws HA vs FL volcano plots of orthogroup gene counts, one panel per
# lineage.
#
# Input:  directory with {lineage}/{lineage}_orthogroups.tsv
#         (orthogroup_stats.py output)
# Output: volcano plot figure (.png/.pdf/.svg, from the file extension)
#
# Usage:
#     Rscript plot_orthogroup_volcano.R <orthogroup_stats_dir> <output.png> \
#         [alpha] [top_n] [lineage ...]
#
# x = log2fc (positive = more in HA)
# y = -log10(BH p) 
# alpha (default 0.05) sets the dashed line
# top_n (default 5) significant orthogroups are labelled per lineage.

suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
})

BIN_COLOURS <- c("Not significant" = "#D9D9D9",
                 "FL only"         = "#A63603",
                 "FL higher"       = "#FDAE6B",
                 "HA higher"       = "#86B6EF",
                 "HA only"         = "#184F95")
INK <- "#0b0b0b"; MUTED <- "#52514e"; GRID <- "#e4e3df"

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript plot_orthogroup_volcano.R <orthogroup_stats_dir> <output.png|pdf|svg> [alpha] [top_n] [lineage ...]")
}
stats_dir <- args[1]
outfile   <- args[2]
alpha     <- if (length(args) >= 3) as.numeric(args[3]) else 0.05
top_n     <- if (length(args) >= 4) as.integer(args[4]) else 5L
lineages  <- if (length(args) >= 5) args[5:length(args)] else NULL
if (is.na(alpha) || is.na(top_n)) stop("alpha must be a number and top_n a whole number")

files <- Sys.glob(file.path(stats_dir, "*", "*_orthogroups.tsv"))
files <- files[basename(files) == paste0(basename(dirname(files)), "_orthogroups.tsv")]
names(files) <- basename(dirname(files))
if (!is.null(lineages)) {
    missing <- setdiff(lineages, names(files))
    if (length(missing) > 0) stop("no {lineage}_orthogroups.tsv for: ", paste(missing, collapse = ", "))
    files <- files[lineages]
}
if (length(files) == 0) stop("no {lineage}/{lineage}_orthogroups.tsv files under ", stats_dir)

### Data ###

read_lineage <- function(lineage, path) {
    df <- read_tsv(path, show_col_types = FALSE, na = c("", "NA", "nan"),
                   col_types = cols(.default = col_character()))
    need <- c("orthogroup", "p_value_bh", "significant_bh", "log2fc", "HA_max", "FL_max")
    if (nrow(df) == 0 || !all(need %in% names(df))) {
        message("skipping ", lineage, ": no tested orthogroups")
        return(NULL)
    }
    df %>% transmute(lineage = lineage, orthogroup, significant_bh,
                     p_bh   = as.numeric(p_value_bh),
                     log2fc = as.numeric(log2fc),
                     HA_max = as.numeric(HA_max), FL_max = as.numeric(FL_max))
}

og_all <- bind_rows(Map(read_lineage, names(files), files))
if (nrow(og_all) == 0) stop("no tested orthogroups in any lineage")
n_tested <- og_all %>% count(lineage, name = "n_tested")   # same count as gain/loss plot
og <- og_all %>% filter(!is.na(p_bh), !is.na(log2fc))
n_na <- nrow(og_all) - nrow(og)
if (n_na > 0) message(n_na, " orthogroup(s) with NA p or log2fc not plotted")

P_FLOOR <- 1e-6   # orthogroup_stats.py writes p to 6 decimals; 0 means < 5e-7
og <- og %>%
    mutate(capped   = p_bh == 0,
           neglog_p = -log10(pmax(p_bh, P_FLOOR)),
           bin = case_when(
               significant_bh != "yes" | log2fc == 0 ~ "Not significant",
               log2fc < 0 & HA_max == 0              ~ "FL only",
               log2fc < 0                            ~ "FL higher",
               log2fc > 0 & FL_max == 0              ~ "HA only",
               TRUE                                  ~ "HA higher"),
           bin = factor(bin, levels = names(BIN_COLOURS)))

lin_order <- intersect(names(files), og$lineage)
panel_lab <- og %>%
    group_by(lineage) %>%
    summarise(n_sig = sum(bin != "Not significant"), .groups = "drop") %>%
    left_join(n_tested, by = "lineage") %>%
    mutate(lab = sprintf("%s  (%s tested, %s significant)", lineage,
                         format(n_tested, big.mark = ","),
                         format(n_sig, big.mark = ",")))
og <- og %>%
    left_join(panel_lab, by = "lineage") %>%
    mutate(lab = factor(lab, levels = panel_lab$lab[match(lin_order, panel_lab$lineage)]))

labels_df <- og %>%
    filter(bin != "Not significant") %>%
    group_by(lineage) %>%
    slice_max(abs(log2fc), n = top_n, with_ties = FALSE) %>%
    ungroup()

for (l in lin_order) {
    message(sprintf("%-15s %s", l,
                    paste(sprintf("%s=%d", levels(og$bin),
                                  as.integer(table(og$bin[og$lineage == l]))), collapse = "  ")))
}

### Plot ###

p <- ggplot(og, aes(x = log2fc, y = neglog_p)) +
    # grey first so significant points sit on top
    geom_point(data = filter(og, bin == "Not significant"),
               aes(colour = bin), size = 0.5, alpha = 0.5) +
    geom_point(data = filter(og, bin != "Not significant", !capped),
               aes(colour = bin), size = 0.8, alpha = 0.8) +
    geom_point(data = filter(og, bin != "Not significant", capped),
               aes(colour = bin), shape = 17, size = 1.2, alpha = 0.8) +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = MUTED, linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = MUTED, linewidth = 0.3) +
    scale_colour_manual(values = BIN_COLOURS, drop = FALSE, name = NULL) +
    facet_wrap(~ lab, ncol = 1, scales = "free_y") +
    labs(x = "log2 fold change (HA / FL)", y = expression(-log[10]~"BH-adjusted p"),
         title = "HA vs FL orthogroup copy number by lineage",
         subtitle = sprintf(paste0("Mann-Whitney on per-species gene counts; dashed line = BH p %g",
                                   "%s"), alpha,
                            if (any(og$capped)) "; triangles = BH p < 5e-7 (shown at 1e-6)" else "")) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          strip.text = element_text(colour = INK, face = "bold", hjust = 0, size = 10),
          plot.title = element_text(colour = INK, size = 12),
          plot.subtitle = element_text(colour = MUTED, size = 8.5),
          plot.title.position = "plot",
          legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 3, alpha = 1, shape = 16)))

if (top_n > 0 && nrow(labels_df) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(data = labels_df, aes(label = orthogroup),
                                          size = 2.4, colour = INK, max.overlaps = Inf,
                                          min.segment.length = 0, segment.colour = MUTED,
                                          segment.size = 0.2)
    } else {
        p <- p + geom_text(data = labels_df, aes(label = orthogroup),
                           size = 2.4, colour = INK, vjust = -0.6, check_overlap = TRUE)
    }
}

height <- 2.6 * length(lin_order) + 1.2
ggsave(outfile, p, width = 7.5, height = height, dpi = 300, bg = "white")
message("Wrote ", outfile)
