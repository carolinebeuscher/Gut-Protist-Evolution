#!/usr/bin/env Rscript
# Plots the pairwise overlap of candidate HGT domain lists between lineages as
# a lower-triangle heatmap.
#
# Input:  table_overlap.tsv (hgt_tables_summary.py)
# Output: figure (.pdf/.png/.svg, from the file extension)
#
# Usage:
#     Rscript plot_hgt_overlap.R <table_overlap.tsv> <output.pdf|png|svg> \
#         [lineage ...]
#
# Fill = log2(observed / expected shared domains)
# labels = shared domains
# stars = fold enrichment and BH significance


suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
})

INK <- "#0b0b0b"; MUTED <- "#52514e"

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript plot_hgt_overlap.R <table_overlap.tsv> <output.pdf|png|svg> [lineage ...]")
}
overlap_file <- args[1]
outfile      <- args[2]

overlap <- read_tsv(overlap_file, show_col_types = FALSE, na = "NA")
need <- c("lineage_a", "lineage_b", "shared_domains", "expected_domains", "p_bh")
if (!all(need %in% names(overlap))) {
    stop(overlap_file, ": missing ", paste(setdiff(need, names(overlap)), collapse = ", "))
}

lineages <- if (length(args) >= 3) args[3:length(args)] else
    unique(as.vector(t(as.matrix(overlap[, c("lineage_a", "lineage_b")]))))
overlap <- filter(overlap, lineage_a %in% lineages, lineage_b %in% lineages)
if (nrow(overlap) == 0) stop("no pairs left for these lineages")

### Data ###

stars <- function(p) {
    case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")
}

plot_df <- overlap %>%
    mutate(
        a = factor(lineage_a, levels = lineages),
        b = factor(lineage_b, levels = lineages),
        # put every pair in the lower triangle, without the empty first row / last column
        x = factor(ifelse(as.integer(a) < as.integer(b), lineage_a, lineage_b),
                   levels = head(lineages, -1)),
        y = factor(ifelse(as.integer(a) < as.integer(b), lineage_b, lineage_a),
                   levels = rev(tail(lineages, -1))),
        # only colour significant pairs, so a single shared domain doesn't look like strong enrichment
        log2_enrich = ifelse(shared_domains > 0 & expected_domains > 0 & p_bh < 0.05,
                             log2(shared_domains / expected_domains), NA),
        label = paste0(shared_domains,
                       ifelse(shared_domains == 0 | expected_domains == 0, "",
                              paste0(" (", formatC(shared_domains / expected_domains,
                                                   format = "f", digits = 1), "×)")),
                       "\n", stars(p_bh))
    )

### Plot ###

p <- ggplot(plot_df, aes(x = x, y = y, fill = log2_enrich)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = label), size = 3.6, lineheight = 0.9, colour = INK) +
    scale_fill_gradient(low = "#fef3c7", high = "#d97706", na.value = "grey90",
                        name = "log2(observed /\nexpected)") +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    coord_equal() +
    labs(x = NULL, y = NULL,
         title = "Shared candidate HGT domains between lineages",
         subtitle = "shared domains (fold enrichment over chance); grey = not significant",
         caption = paste0("Hypergeometric test, BH-adjusted: * < 0.05, ** < 0.01, *** < 0.001\n",
                          "Lists: mean HA alien score >= 0.2, % HA genes sig. vs neighbours > 0")) +
    theme_minimal(base_size = 11) +
    theme(panel.grid    = element_blank(),
          axis.text.x   = element_text(angle = 30, hjust = 1, colour = INK),
          axis.text.y   = element_text(colour = INK),
          plot.title    = element_text(colour = INK, size = 12),
          plot.subtitle = element_text(colour = MUTED, size = 8.5),
          plot.title.position = "plot",
          plot.caption  = element_text(colour = MUTED, size = 8, hjust = 0),
          plot.caption.position = "plot",
          legend.title  = element_text(size = 9))

n <- length(lineages)
width  <- 1.4 * n + 3.5
height <- 1.4 * n + 1.5
if (grepl("\\.pdf$", outfile, ignore.case = TRUE)) {
    # WinAnsi includes the multiplication sign; the default ISOLatin1 encoding doesn't render it
    ggsave(outfile, p, width = width, height = height, bg = "white",
           device = grDevices::pdf, encoding = "WinAnsi")
} else {
    ggsave(outfile, p, width = width, height = height, dpi = 300, bg = "white")
}
message("Wrote ", outfile)
