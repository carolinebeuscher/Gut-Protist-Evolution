#!/usr/bin/env Rscript
# Plots HA-enriched InterPro domains as functional-category x lineage dot
# matrices (all domains, and surface-protein subtypes), plus the tables behind
# them.
#
# Input:  directory of per-lineage interpro_sum_stats.py tables
#         ({lineage}_mannwhitney.tsv), domain_categories.tsv and
#         category_order.tsv (curated)
# Output: in outdir: fig_all_domains_summary.{pdf,png},
#         fig_surface_convergence_summary.{pdf,png},
#         interpro_HA_enriched_all_lineages.tsv, filtering_summary.tsv,
#         filtered/<lineage>_filtered.tsv (and uncategorised_domains.tsv if any)
#
# Usage:
#     Rscript plot_interpro_ha_enriched.R <stats_dir> <domain_categories.tsv> \
#         <category_order.tsv> <outdir> [min_log2fc] [min_sig] [lineage ...] \
#         [--allow-uncategorised]
#
# A domain is HA-enriched if log2fc >= min_log2fc (default 2); lineages with at
# least min_sig (default 10) such domains that are also BH-significant keep only
# the significant ones. The script stops if any enriched domain is missing from
# domain_categories.tsv unless --allow-uncategorised is given.



suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
})

# sequential blue ramp (light -> dark), as in plot_dbcan_ha_enriched.R
BLUES <- c("#86b6ef", "#3987e5", "#256abf", "#184f95", "#0d366b")
INK   <- "#0b0b0b"; MUTED <- "#52514e"; GRID <- "#e4e3df"

FIGURES <- c(fig_surface_convergence_summary = "HA-enriched surface-protein domains by lineage",
             fig_all_domains_summary = "All HA-enriched InterPro domains by functional category")

# writes a figure saying there is nothing to plot, so a pipeline rule that
# expects this file still finishes
placeholder_plot <- function(outfile, title, msg) {
    p <- ggplot() +
        annotate("text", x = 0, y = 0, label = msg, colour = MUTED, size = 4) +
        labs(title = title) +
        theme_void() +
        theme(plot.title = element_text(colour = INK, size = 12),
              plot.title.position = "plot")
    ggsave(outfile, p, width = 7, height = 3, bg = "white")
    message("Wrote placeholder ", outfile, ": ", msg)
}

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
allow_uncat <- "--allow-uncategorised" %in% args
args <- args[args != "--allow-uncategorised"]
if (length(args) < 4) {
    stop("Usage: Rscript plot_interpro_ha_enriched.R <stats_dir> <domain_categories.tsv> ",
         "<category_order.tsv> <outdir> [min_log2fc] [min_sig] [lineage ...] [--allow-uncategorised]")
}
stats_dir  <- args[1]
cat_file   <- args[2]
order_file <- args[3]
outdir     <- args[4]
min_log2fc <- if (length(args) >= 5) as.numeric(args[5]) else 2
min_sig    <- if (length(args) >= 6) as.integer(args[6]) else 10L
lineages   <- if (length(args) >= 7) args[7:length(args)] else NULL
if (is.na(min_log2fc)) stop("min_log2fc must be a number")
if (is.na(min_sig))    stop("min_sig must be a whole number")

files <- list.files(stats_dir, pattern = "_mannwhitney\\.tsv$", full.names = TRUE)
files <- files[!grepl("^all_lineages_", basename(files))]
names(files) <- sub("_mannwhitney\\.tsv$", "", basename(files))
if (!is.null(lineages)) {
    missing <- setdiff(lineages, names(files))
    if (length(missing) > 0) stop("no stats file for: ", paste(missing, collapse = ", "))
    files <- files[lineages]
}
if (length(files) == 0) stop("no *_mannwhitney.tsv files in ", stats_dir)

dir.create(file.path(outdir, "filtered"), recursive = TRUE, showWarnings = FALSE)

### Category inputs ###

cat_order <- read_tsv(order_file, show_col_types = FALSE, na = character(),
                      col_types = cols(.default = col_character()))
bad <- setdiff(cat_order$column, c("category", "surface_category"))
if (length(bad) > 0) stop(order_file, ": 'column' must be category or surface_category, found ",
                          paste(bad, collapse = ", "))
CATEGORY_ORDER <- cat_order$name[cat_order$column == "category"]
SURFACE_ORDER  <- cat_order$name[cat_order$column == "surface_category"]
NOT_PLOTTED    <- cat_order$name[tolower(cat_order$plot) == "no"]

domain_cats <- read_tsv(cat_file, show_col_types = FALSE, na = character(),
                        col_types = cols(.default = col_character())) %>%
    select(domain_name, category, surface_category) %>%
    distinct(domain_name, .keep_all = TRUE)

### Filter each lineage ###

# all columns read as text so the filtered tables keep the stats file's values
read_lineage <- function(lineage, path) {
    df <- read_tsv(path, show_col_types = FALSE, na = character(), quote = "",
                   col_types = cols(.default = col_character()))
    need <- c("domain_id", "domain_name", "n_FL", "n_HA", "log2fc", "significant_bh")
    if (!all(need %in% names(df)) || nrow(df) == 0) {
        # interpro_sum_stats writes an empty table (with other labels) when a
        # lineage does not have both FL and HA species, e.g. after BUSCO filtering
        n_cols <- grep("^n_", names(df), value = TRUE)
        reason <- if (nrow(df) == 0 && all(need %in% names(df))) "no rows" else
            sprintf("needs both FL and HA species (found %s)",
                    if (length(n_cols)) paste(n_cols, collapse = ", ") else "no n_ columns")
        warning(lineage, " skipped: ", reason, call. = FALSE, immediate. = TRUE)
        return(list(summary = tibble(lineage = lineage, tested = nrow(df),
                                     filter = paste("skipped:", reason))))
    }
    fc <- suppressWarnings(as.numeric(df$log2fc))
    passed <- df[!is.na(fc) & fc >= min_log2fc, ]
    sig    <- passed[passed$significant_bh == "yes", ]
    sig_only <- nrow(sig) >= min_sig
    kept <- if (sig_only) sig else passed
    kept <- kept[, setdiff(names(kept), "note")]
    write_tsv(kept, file.path(outdir, "filtered", paste0(lineage, "_filtered.tsv")),
              na = "", quote = "none", escape = "none")

    n_fl <- suppressWarnings(as.integer(df$n_FL)); n_hl <- suppressWarnings(as.integer(df$n_HA))
    list(kept = mutate(kept, lineage = lineage, .before = 1),
         summary = tibble(lineage = lineage, tested = nrow(df),
                          log2fc_pass = nrow(passed), and_bh_significant = nrow(sig),
                          filter = if (sig_only) "log2fc + BH-significant" else "log2fc only",
                          kept = nrow(kept)),
         n = tibble(lineage = lineage, FL = max(n_fl, na.rm = TRUE), HA = max(n_hl, na.rm = TRUE)))
}

res <- Map(read_lineage, names(files), files)
summary_tbl <- bind_rows(lapply(res, `[[`, "summary"))
names(summary_tbl)[names(summary_tbl) == "log2fc_pass"] <- sprintf("log2fc_ge_%g", min_log2fc)
write_tsv(summary_tbl, file.path(outdir, "filtering_summary.tsv"))
print(as.data.frame(summary_tbl), row.names = FALSE)
lineage_n <- bind_rows(lapply(res, `[[`, "n"))
nothing_to_plot <- function(msg) {
    write_tsv(tibble(lineage = character(), domain_id = character()),
              file.path(outdir, "interpro_HA_enriched_all_lineages.tsv"))
    for (stem in names(FIGURES)) for (ext in c("pdf", "png")) {
        placeholder_plot(file.path(outdir, paste0(stem, ".", ext)), FIGURES[[stem]], msg)
    }
    quit(save = "no", status = 0)
}
if (nrow(lineage_n) == 0) nothing_to_plot("No lineage has both FL and HA species")

hits <- bind_rows(lapply(res, `[[`, "kept"))
if (nrow(hits) == 0) nothing_to_plot("No domains passed the filter in any lineage")

### Categories ###

hits <- left_join(hits, domain_cats, by = "domain_name")
uncat <- hits %>% filter(is.na(category)) %>% distinct(domain_id, domain_name)
if (nrow(uncat) > 0) {
    uncat_file <- file.path(outdir, "uncategorised_domains.tsv")
    write_tsv(mutate(uncat, category = "", surface_category = ""), uncat_file)
    msg <- sprintf("%d domains are not in %s; listed in %s", nrow(uncat), cat_file, uncat_file)
    if (!allow_uncat) stop(msg, ". Add them (drop domain_id) or rerun with --allow-uncategorised.")
    warning(msg, " -> counted as 'Unknown function'", call. = FALSE)
    hits <- hits %>% mutate(category = coalesce(category, "Unknown function"),
                            surface_category = coalesce(surface_category, ""))
}
unknown <- union(setdiff(hits$category, CATEGORY_ORDER),
                 setdiff(hits$surface_category, c(SURFACE_ORDER, "")))
if (length(unknown) > 0) stop("categories not in ", order_file, ": ", paste(unknown, collapse = ", "))

# a single FL genome means the Mann-Whitney test can't reach significance
hits <- hits %>%
    mutate(log2fc = as.numeric(log2fc),
           n_FL_num = as.integer(n_FL),
           significant_bh = ifelse(n_FL_num > 1, significant_bh, "not testable (n_FL=1)"))

### Supplementary table ###

table_cols <- c("lineage", "domain_id", "domain_name", "category", "surface_category", "log2fc",
                "n_FL", "n_HA", "mean_FL", "mean_HA", "median_FL", "median_HA",
                "min_FL", "min_HA", "max_FL", "max_HA", "pi_enrichment",
                "mw_statistic", "mw_pvalue", "mw_pvalue_bh", "significant_bh",
                "superfamily", "go_terms")
hits %>%
    arrange(lineage, desc(log2fc)) %>%
    select(any_of(table_cols)) %>%
    write_tsv(file.path(outdir, "interpro_HA_enriched_all_lineages.tsv"),
              na = "", quote = "none", escape = "none")
message("Wrote ", file.path(outdir, "interpro_HA_enriched_all_lineages.tsv"))

### Plot ###

lin_order  <- names(files)[names(files) %in% lineage_n$lineage]  # skipped lineages left out
lin_labels <- with(lineage_n[match(lin_order, lineage_n$lineage), ],
                   sprintf("%s\nFL=%d, HA=%d", lineage, FL, HA))
# same colour scale in both figures
fc_lim <- c(min_log2fc, max(max(hits$log2fc), min_log2fc + 1))

dot_matrix <- function(col, order, title, stem) {
    agg <- hits %>%
        filter(.data[[col]] %in% order) %>%
        group_by(row = .data[[col]], lineage) %>%
        summarise(n = n(), max_fc = max(log2fc),
                  any_sig = any(significant_bh == "yes"), .groups = "drop")
    if (nrow(agg) == 0) {
        for (ext in c("pdf", "png")) {
            placeholder_plot(file.path(outdir, paste0(stem, ".", ext)), title,
                             "No HA-enriched domains in these categories")
        }
        return(invisible(NULL))
    }
    rows <- order[order %in% agg$row]
    agg <- agg %>% mutate(lineage = factor(lineage, levels = lin_order),
                          row     = factor(row, levels = rev(rows)))

    p <- ggplot(agg, aes(x = lineage, y = row)) +
        # significant: filled dot, white rim, white number
        geom_point(data = filter(agg, any_sig),
                   aes(size = n, fill = max_fc), shape = 21, colour = "white", stroke = 0.8) +
        geom_text(data = filter(agg, any_sig), aes(label = n),
                  colour = "white", fontface = "bold", size = 3.4) +
        # not significant / not testable: hollow dot, coloured rim, dark number
        geom_point(data = filter(agg, !any_sig),
                   aes(size = n, colour = max_fc), shape = 21, fill = "white", stroke = 1.6) +
        geom_text(data = filter(agg, !any_sig), aes(label = n),
                  colour = INK, fontface = "bold", size = 3.4) +
        scale_x_discrete(labels = setNames(lin_labels, lin_order), position = "top",
                         drop = FALSE) +
        # fixed order: filled and hollow dots are separate layers, so without
        # limits a row found only in one layer would be put out of order
        scale_y_discrete(limits = levels(agg$row)) +
        scale_fill_gradientn(colours = BLUES, limits = fc_lim,
                             aesthetics = c("fill", "colour"),
                             name = "max log2FC\n(HA / FL)") +
        # same size scale as the dbCAN figure, so dot sizes are comparable
        scale_size_continuous(range = c(7, 15), limits = c(1, max(13, max(agg$n))),
                              guide = "none") +
        labs(x = NULL, y = NULL, title = title,
             subtitle = sprintf(paste0("number = InterPro entries (log2FC >= %g)\n",
                                       "filled = >= 1 entry BH-significant;  ",
                                       "hollow = not significant / not testable (n_FL = 1)"),
                                min_log2fc)) +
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

    width  <- 1.6 * length(lin_order) + 5.2
    height <- 0.55 * length(rows) + 2
    for (ext in c("pdf", "png")) {
        out <- file.path(outdir, paste0(stem, ".", ext))
        ggsave(out, p, width = width, height = height, dpi = 300, bg = "white")
        message("Wrote ", out)
    }
}

dot_matrix("surface_category", SURFACE_ORDER,
           "HA-enriched surface-protein domains by lineage", "fig_surface_convergence_summary")
dot_matrix("category", setdiff(CATEGORY_ORDER, NOT_PLOTTED),
           "All HA-enriched InterPro domains by functional category", "fig_all_domains_summary")
