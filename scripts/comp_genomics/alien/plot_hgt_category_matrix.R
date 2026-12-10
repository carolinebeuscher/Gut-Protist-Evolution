#!/usr/bin/env Rscript
# Plots candidate HGT domains as a functional category x lineage dot matrix.
#
# Input:  table_category_summary.tsv (hgt_tables_summary.py),
#         category_order.tsv (curated row order)
# Output: figure (.pdf/.png/.svg, from the file extension)
#
# Usage:
#     Rscript plot_hgt_category_matrix.R <table_category_summary.tsv> \
#         <category_order.tsv> <output.pdf|png|svg> [lineage ...]
#
# Dot number/size = candidate domains in that category
# color = mean HA alien score of those domains.

suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
})

# sequential blue ramp (light -> dark), as in the dbCAN / InterPro figures
BLUES <- c("#86b6ef", "#3987e5", "#256abf", "#184f95", "#0d366b")
INK   <- "#0b0b0b"; MUTED <- "#52514e"; GRID <- "#e4e3df"

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    stop("Usage: Rscript plot_hgt_category_matrix.R <table_category_summary.tsv> ",
         "<category_order.tsv> <output.pdf|png|svg> [lineage ...]")
}
summary_file <- args[1]
order_file   <- args[2]
outfile      <- args[3]
lineages     <- if (length(args) >= 4) args[4:length(args)] else NULL

summ <- read_tsv(summary_file, show_col_types = FALSE, na = "NA")
need <- c("lineage", "category", "n_domains", "n_lineage_domains", "mean_alien_score")
if (!all(need %in% names(summ))) {
    stop(summary_file, ": missing ", paste(setdiff(need, names(summ)), collapse = ", "))
}

cat_order <- read_tsv(order_file, show_col_types = FALSE, na = character(),
                      col_types = cols(.default = col_character()))
CATEGORY_ORDER <- cat_order$name[cat_order$column == "category"]
NOT_PLOTTED    <- cat_order$name[tolower(cat_order$plot) == "no"]

unknown <- setdiff(summ$category, CATEGORY_ORDER)
if (length(unknown) > 0) {
    stop("categories not in ", order_file, ": ", paste(unknown, collapse = ", "))
}

if (is.null(lineages)) {
    lineages <- unique(summ$lineage)
} else {
    missing <- setdiff(lineages, summ$lineage)
    if (length(missing) > 0) stop("not in ", summary_file, ": ", paste(missing, collapse = ", "))
    summ <- filter(summ, lineage %in% lineages)
}

### Data ###

# n_lineage_domains counts each domain once, even if it is listed under two categories
totals <- summ %>% distinct(lineage, n = n_lineage_domains)
lin_labels <- with(totals[match(lineages, totals$lineage), ],
                   sprintf("%s\n%d domains", lineage, n))

agg <- summ %>% filter(!category %in% NOT_PLOTTED)
rows <- CATEGORY_ORDER[CATEGORY_ORDER %in% agg$category & !CATEGORY_ORDER %in% NOT_PLOTTED]
agg <- agg %>%
    mutate(lineage  = factor(lineage, levels = lineages),
           category = factor(category, levels = rev(rows)))

### Plot ###

score_lim <- range(agg$mean_alien_score, na.rm = TRUE)
if (diff(score_lim) == 0) score_lim <- score_lim + c(-0.05, 0.05)

p <- ggplot(agg, aes(x = lineage, y = category)) +
    geom_point(aes(size = n_domains, fill = mean_alien_score),
               shape = 21, colour = "white", stroke = 0.8) +
    geom_text(aes(label = n_domains), colour = "white", fontface = "bold", size = 3.4) +
    scale_x_discrete(labels = setNames(lin_labels, lineages), position = "top", drop = FALSE) +
    scale_y_discrete(limits = levels(agg$category)) +
    scale_fill_gradientn(colours = BLUES, limits = score_lim,
                         name = "mean HA\nalien score") +
    # minimum size so the number fits; same scale up to 13 as the dbCAN /
    # InterPro figures, so small dots are comparable across figures
    scale_size_continuous(range = c(7, 15), limits = c(1, max(13, max(agg$n_domains))),
                          guide = "none") +
    labs(x = NULL, y = NULL,
         title = "Candidate HGT domains by functional category",
         subtitle = "number = candidate domains in the category; colour = their mean HA alien score") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.major = element_line(colour = GRID, linewidth = 0.4),
          panel.grid.minor = element_blank(),
          axis.text.x.top  = element_text(colour = MUTED, size = 10),
          axis.text.y      = element_text(colour = INK, size = 11),
          plot.title       = element_text(colour = INK, size = 12),
          plot.subtitle    = element_text(colour = MUTED, size = 8.5),
          plot.title.position = "plot",
          legend.title     = element_text(size = 9),
          legend.key.height = unit(1.2, "cm"))

width  <- 1.6 * length(lineages) + 5.2
height <- 0.55 * length(rows) + 2
ggsave(outfile, p, width = width, height = height, dpi = 300, bg = "white")
message("Wrote ", outfile)
