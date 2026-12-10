#!/usr/bin/env Rscript
# Plots histograms of gene alien scores for each taxonomic group, plus one
# overlay of all groups, with the alien-score threshold marked.
#   --density plots density instead of gene counts.
#
# Input:  text file listing *_alien.tsv or *_alien_ipr.tsv paths,
#         grouping_key.tsv
# Output: in outdir: <group>.png/.pdf per group, all_groups_overlay.png/.pdf,
#         alien_histogram_summary.tsv
#
# Usage:
#     Rscript plot_alien_hist_by_group.R <alien_paths.txt> <grouping_key.tsv> \
#         <outdir> [threshold] [bins] [--density]
#

suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
})

GROUP_ORDER <- c("Ciliates", "Apicomplexa", "Stramenopiles", "Amoebozoa", "Metamonada", "Other")
GROUP_COLOURS <- c(
    Ciliates      = "#0072B2",
    Metamonada    = "#CC79A7",
    Stramenopiles = "#009E73",
    Amoebozoa     = "#D55E00",
    Apicomplexa   = "#E69F00",
    Other         = "#999999"
)
INK <- "#0b0b0b"; MUTED <- "#52514e"; GRID <- "#e4e3df"; LINE <- "#C0392B"

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
density <- "--density" %in% args
args <- args[args != "--density"]
if (length(args) < 3) {
    stop("Usage: Rscript plot_alien_hist_by_group.R <alien_paths.txt> <grouping_key.tsv> ",
         "<outdir> [threshold] [bins] [--density]")
}
paths_file <- args[1]
key_file   <- args[2]
outdir     <- args[3]
threshold  <- if (length(args) >= 4) as.numeric(args[4]) else 0.2
bins       <- if (length(args) >= 5) as.integer(args[5]) else 50L
if (is.na(threshold)) stop("threshold must be a number")
if (is.na(bins) || bins < 1) stop("bins must be a positive whole number")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

### Groups ###

key <- read_tsv(key_file, show_col_types = FALSE, na = character(),
                col_types = cols(.default = col_character()))
for (col in c("phylum", "clade_1", "clade_2")) if (!col %in% names(key)) key[[col]] <- ""
sample_groups <- key %>%
    transmute(sample = trimws(sample_id),
              group = case_when(
                  trimws(phylum)  == "Apicomplexa"   ~ "Apicomplexa",
                  trimws(clade_1) == "Amoebozoa"     ~ "Amoebozoa",
                  trimws(clade_1) == "Metamonada"    ~ "Metamonada",
                  trimws(phylum)  == "Ciliophora"    ~ "Ciliates",
                  trimws(clade_2) == "Stramenopiles" ~ "Stramenopiles",
                  TRUE                               ~ "Other")) %>%
    distinct(sample, .keep_all = TRUE)

### Scores ###

paths <- trimws(readLines(paths_file))
paths <- paths[paths != ""]
found <- file.exists(paths)
for (p in paths[!found]) warning(p, " not found - skipping", call. = FALSE)
paths <- paths[found]
samples <- sub("(_alien_ipr|_alien)\\.tsv$", "", basename(paths))

unmapped <- setdiff(samples, sample_groups$sample)
if (length(unmapped) > 0) {
    warning(length(unmapped), " sample(s) not in ", key_file, " - excluded: ",
            paste(sort(unmapped), collapse = ", "), call. = FALSE)
}
keep <- samples %in% sample_groups$sample
paths <- paths[keep]; samples <- samples[keep]
if (length(paths) == 0) stop("no alien files with a sample in ", key_file)

read_scores <- function(path, sample) {
    df <- read_tsv(path, show_col_types = FALSE, col_select = any_of("alien_score"),
                   col_types = cols(.default = col_character()), progress = FALSE)
    if (!"alien_score" %in% names(df)) {
        warning(path, ": no alien_score column - skipping", call. = FALSE)
        return(NULL)
    }
    s <- suppressWarnings(as.numeric(df$alien_score))
    tibble(sample = sample, alien_score = s[!is.na(s)])
}
message("Reading ", length(paths), " alien files...")
scores <- bind_rows(Map(read_scores, paths, samples)) %>%
    left_join(sample_groups, by = "sample")
if (nrow(scores) == 0) stop("no alien scores loaded")

groups_present <- GROUP_ORDER[GROUP_ORDER %in% scores$group]
scores <- scores %>% mutate(group = factor(group, levels = groups_present))

### Summary ###

summ <- scores %>%
    group_by(group) %>%
    summarise(n_genes             = n(),
              n_above_threshold   = sum(alien_score > threshold),
              pct_above_threshold = round(100 * n_above_threshold / n_genes, 2),
              median_alien_score  = round(median(alien_score), 4),
              mean_alien_score    = round(mean(alien_score), 4),
              min_alien_score     = round(min(alien_score), 4),
              max_alien_score     = round(max(alien_score), 4),
              .groups = "drop")
write_tsv(summ, file.path(outdir, "alien_histogram_summary.tsv"))
print(as.data.frame(summ), row.names = FALSE)

### Plots ###

breaks <- seq(min(scores$alien_score), max(scores$alien_score), length.out = bins + 1)
if (length(unique(breaks)) < 2) breaks <- c(breaks[1] - 0.5, breaks[1] + 0.5)
y_aes  <- if (density) aes(y = after_stat(density)) else aes(y = after_stat(count))
y_lab  <- if (density) "Density" else "Genes"

base_theme <- theme_minimal(base_size = 11) +
    theme(panel.grid.major = element_line(colour = GRID, linewidth = 0.4),
          panel.grid.minor = element_blank(),
          axis.text        = element_text(colour = MUTED),
          axis.title       = element_text(colour = INK),
          plot.title       = element_text(colour = INK, size = 12),
          plot.subtitle    = element_text(colour = MUTED, size = 9),
          plot.title.position = "plot")

threshold_line <- geom_vline(xintercept = threshold, colour = LINE,
                             linetype = "dashed", linewidth = 0.6)

save_both <- function(p, stem, width, height) {
    for (ext in c("png", "pdf")) {
        out <- file.path(outdir, paste0(stem, ".", ext))
        ggsave(out, p, width = width, height = height, dpi = 300, bg = "white")
    }
    message("Wrote ", file.path(outdir, paste0(stem, ".{png,pdf}")))
}

for (g in groups_present) {
    s <- summ[summ$group == g, ]
    p <- ggplot(filter(scores, group == g), aes(x = alien_score)) +
        geom_histogram(y_aes, breaks = breaks, fill = GROUP_COLOURS[[g]], colour = "white",
                       linewidth = 0.15) +
        threshold_line +
        scale_x_continuous(limits = range(breaks)) +
        scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.05))) +
        labs(x = "Alien score", y = y_lab,
             title = sprintf("%s alien scores", g),
             subtitle = sprintf("%s genes from %d samples;  %.2f%% above %g (dashed line)",
                                format(s$n_genes, big.mark = ","),
                                n_distinct(scores$sample[scores$group == g]),
                                s$pct_above_threshold, threshold)) +
        base_theme
    save_both(p, g, width = 7, height = 4.5)
}

legend_labels <- with(summ, setNames(
    sprintf("%s (n = %s, %.1f%% > %g)", group, format(n_genes, big.mark = ",", trim = TRUE),
            pct_above_threshold, threshold),
    as.character(group)))

p <- ggplot(scores, aes(x = alien_score, colour = group)) +
    geom_step(y_aes, stat = "bin", breaks = breaks, direction = "mid", linewidth = 0.7) +
    threshold_line +
    scale_colour_manual(values = GROUP_COLOURS[groups_present], labels = legend_labels,
                        name = NULL) +
    scale_x_continuous(limits = range(breaks)) +
    scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Alien score", y = y_lab,
         title = "Alien score distribution of genes by group",
         subtitle = sprintf("dashed line = alien score threshold (%g)", threshold)) +
    base_theme +
    theme(legend.text = element_text(colour = INK, size = 9))
save_both(p, "all_groups_overlay", width = 9.5, height = 5)
