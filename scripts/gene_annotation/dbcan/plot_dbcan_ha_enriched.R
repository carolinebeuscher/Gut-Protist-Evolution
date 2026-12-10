#!/usr/bin/env Rscript
# Plots HA-enriched CAZyme families as a CAZy class x lineage dot matrix, and
# writes the matching supplementary table.
#
# Input:  directory of per-lineage dbcan_stats.py tables
#         ({lineage}_dbcan_stats.tsv)
# Output: figure (.pdf/.png/.svg, from the file extension) and a same-named
#         .tsv listing every HA-enriched family with its class and stats
#
# Usage:
#     Rscript plot_dbcan_ha_enriched.R <stats_dir> <output.pdf|png|svg> \
#         [min_n_ha] [lineage ...]
#
# A family is HA-enriched if it is BH-significant with log2fc > 0, or found only
# in HA species (in >= min_n_ha of them, default 3). Dot number/size = number of
# enriched families, colour = max log2FC, filled = at least one BH-significant.
# Stops if the tables use the old FL/HA log2fc direction.

suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
})

PSEUDOCOUNT <- 0.01   # same as dbcan_stats.py

# writes a figure saying there is nothing to plot, so a pipeline rule that
# expects this file still finishes
placeholder_plot <- function(outfile, title, msg) {
    p <- ggplot() +
        annotate("text", x = 0, y = 0, label = msg, colour = "#52514e", size = 4) +
        labs(title = title) +
        theme_void() +
        theme(plot.title = element_text(colour = "#0b0b0b", size = 12),
              plot.title.position = "plot")
    ggsave(outfile, p, width = 7, height = 3, bg = "white")
    message("Wrote placeholder ", outfile, ": ", msg)
}

CLASS_LABELS <- c(
    GH  = "Glycoside hydrolases (GH)",
    GT  = "Glycosyltransferases (GT)",
    PL  = "Polysaccharide lyases (PL)",
    CE  = "Carbohydrate esterases (CE)",
    AA  = "Auxiliary activities (AA)",
    CBM = "Carbohydrate-binding modules (CBM)",
    Other = "Other"
)

# sequential blue ramp (light -> dark), as in the InterPro figure
BLUES <- c("#86b6ef", "#3987e5", "#256abf", "#184f95", "#0d366b")
INK   <- "#0b0b0b"; MUTED <- "#52514e"; GRID <- "#e4e3df"

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript plot_dbcan_ha_enriched.R <stats_dir> <output.pdf|png|svg> [min_n_ha] [lineage ...]")
}
stats_dir <- args[1]
outfile   <- args[2]
min_n_ha  <- if (length(args) >= 3) as.integer(args[3]) else 3L
lineages  <- if (length(args) >= 4) args[4:length(args)] else NULL
if (is.na(min_n_ha)) stop("min_n_ha must be a whole number")

files <- list.files(stats_dir, pattern = "_dbcan_stats\\.tsv$", full.names = TRUE)
files <- files[!grepl("^all_lineages_", basename(files))]
names(files) <- sub("_dbcan_stats\\.tsv$", "", basename(files))
if (!is.null(lineages)) {
    missing <- setdiff(lineages, names(files))
    if (length(missing) > 0) stop("no stats file for: ", paste(missing, collapse = ", "))
    files <- files[lineages]
}
if (length(files) == 0) stop("no *_dbcan_stats.tsv files in ", stats_dir)

### Data ###

read_lineage <- function(lineage, path) {
    df <- read_tsv(path, show_col_types = FALSE, na = c("", "NA", "nan"),
                   col_types = cols(.default = col_character()))
    need <- c("cazyme_family_id", "n_FL", "n_HA", "mean_FL", "mean_HA",
              "log2fc", "significant_bh")
    if (nrow(df) == 0 || !all(need %in% names(df))) {
        message("skipping ", lineage, ": no rows or no FL/HA columns")
        return(NULL)
    }
    df %>%
        transmute(lineage = lineage,
                  family  = cazyme_family_id,
                  n_FL    = as.integer(n_FL),
                  n_HA    = as.integer(n_HA),
                  mean_FL = as.numeric(mean_FL),
                  mean_HA = as.numeric(mean_HA),
                  log2fc  = as.numeric(log2fc),
                  p_bh    = as.numeric(if ("mw_pvalue_bh" %in% names(df)) mw_pvalue_bh else NA),
                  significant_bh)
}

all_stats <- bind_rows(Map(read_lineage, names(files), files))
tsv_out <- sub("\\.[^.]+$", ".tsv", outfile)
TSV_COLS <- c("lineage", "family", "cazy_class", "category", "n_FL", "n_HA", "mean_FL",
              "mean_HA", "log2fc", "log2fc_ha_only", "p_bh")
nothing_to_plot <- function(msg) {
    write_tsv(as_tibble(setNames(rep(list(character()), length(TSV_COLS)), TSV_COLS)), tsv_out)
    placeholder_plot(outfile, "HA-enriched CAZyme families by CAZy class", msg)
    quit(save = "no", status = 0)
}
if (nrow(all_stats) == 0) nothing_to_plot("No lineage has both FL and HA species")

# log2fc must be HA over FL (current dbcan_stats.py); old tables were FL/HA
flipped <- all_stats %>%
    filter(!is.na(log2fc), !is.na(mean_HA), !is.na(mean_FL), mean_HA != mean_FL,
           (log2fc > 0) != (mean_HA > mean_FL))
if (nrow(flipped) > 0) {
    stop(nrow(flipped), " rows have log2fc pointing the opposite way to mean_HA vs ",
         "mean_FL (e.g. ", flipped$lineage[1], " ", flipped$family[1], "). ",
         "These look like old FL/HA tables: rerun dbcan_stats.")
}

# species per lineage with >= 1 CAZyme: largest n in that lineage's table
lineage_n <- all_stats %>%
    group_by(lineage) %>%
    summarise(FL = max(n_FL, na.rm = TRUE), HA = max(n_HA, na.rm = TRUE), .groups = "drop")

cazy_class <- function(family) {
    first <- sub("[+].*$", "", family)              # first module
    cls   <- sub("^([A-Za-z]+).*$", "\\1", first)   # GH13_11 -> GH
    ifelse(cls %in% names(CLASS_LABELS), cls, "Other")
}

hits <- all_stats %>%
    mutate(category = case_when(
        significant_bh == "yes" & !is.na(log2fc) & log2fc > 0 ~ "BH-significant",
        n_FL == 0 & n_HA >= min_n_ha                          ~ "HA only",
        TRUE                                                  ~ NA_character_)) %>%
    filter(!is.na(category)) %>%
    mutate(log2fc_plot = ifelse(category == "HA only",
                                log2((mean_HA + PSEUDOCOUNT) / PSEUDOCOUNT), log2fc),
           class       = cazy_class(family),
           class_label = CLASS_LABELS[class])

for (l in names(files)) {
    h <- filter(hits, lineage == l)
    message(sprintf("%-15s %3d BH-significant HA-enriched, %3d HA only (n_HA >= %d)",
                    l, sum(h$category == "BH-significant"),
                    sum(h$category == "HA only"), min_n_ha))
}
if (nrow(hits) == 0) nothing_to_plot("No CAZyme families pass the filters")

hits %>%
    mutate(class = factor(class, levels = names(CLASS_LABELS))) %>%
    arrange(class, lineage, desc(log2fc_plot)) %>%
    transmute(lineage, family, cazy_class = as.character(class), category,
              n_FL, n_HA, mean_FL, mean_HA,
              log2fc, log2fc_ha_only = ifelse(category == "HA only", log2fc_plot, NA),
              p_bh) %>%
    write_tsv(tsv_out, na = "NA")
message("Wrote ", tsv_out)

### Summarise: class x lineage ###

lin_order <- names(files)[names(files) %in% lineage_n$lineage]
lin_labels <- with(lineage_n[match(lin_order, lineage_n$lineage), ],
                   sprintf("%s\nFL=%d, HA=%d", lineage, FL, HA))

agg <- hits %>%
    group_by(class_label, lineage) %>%
    summarise(n = n(), max_fc = max(log2fc_plot),
              any_sig = any(category == "BH-significant"), .groups = "drop") %>%
    mutate(lineage     = factor(lineage, levels = lin_order),
           class_label = factor(class_label,
                                levels = rev(unname(CLASS_LABELS[CLASS_LABELS %in% class_label]))))

### Plot ###

fc_lim <- c(0, max(agg$max_fc))
p <- ggplot(agg, aes(x = lineage, y = class_label)) +
    # significant: filled dot, white rim, white number
    geom_point(data = filter(agg, any_sig),
               aes(size = n, fill = max_fc), shape = 21, colour = "white", stroke = 0.8) +
    geom_text(data = filter(agg, any_sig), aes(label = n),
              colour = "white", fontface = "bold", size = 3.4) +
    # not significant (HA only): hollow dot, coloured rim, dark number
    geom_point(data = filter(agg, !any_sig),
               aes(size = n, colour = max_fc), shape = 21, fill = "white", stroke = 1.6) +
    geom_text(data = filter(agg, !any_sig), aes(label = n),
              colour = INK, fontface = "bold", size = 3.4) +
    scale_x_discrete(labels = setNames(lin_labels, lin_order), position = "top",
                     drop = FALSE) +
    # fixed order: filled and hollow dots are separate layers, so without
    # limits a class found only in one layer would be put out of order
    scale_y_discrete(limits = levels(agg$class_label)) +
    scale_fill_gradientn(colours = BLUES, limits = fc_lim,
                         aesthetics = c("fill", "colour"),
                         name = "max log2FC\n(HA / FL)") +
    # minimum size so the number fits; same scale up to 13 families as the
    # InterPro figure, so dot sizes are comparable across figures
    scale_size_continuous(range = c(7, 15), limits = c(1, max(13, max(agg$n))),
                          guide = "none") +
    labs(x = NULL, y = NULL,
         title = "HA-enriched CAZyme families by CAZy class",
         subtitle = sprintf(paste0("number = CAZyme families (BH-significant with log2FC > 0, ",
                                   "or found only in HA, >= %d species)\n",
                                   "filled = >= 1 family BH-significant;  ",
                                   "hollow = HA only (not testable)"), min_n_ha)) +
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

width  <- 1.6 * length(lin_order) + 4.2
height <- 0.55 * nlevels(agg$class_label) + 2
ggsave(outfile, p, width = width, height = height, dpi = 300, bg = "white")
message("Wrote ", outfile)
