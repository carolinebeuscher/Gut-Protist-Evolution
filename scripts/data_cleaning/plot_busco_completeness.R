#!/usr/bin/env Rscript
# Plots BUSCO % complete for every sample as a sorted bar chart, coloured by
# taxonomic group, with a cutoff line and removed samples marked.
#   bars       = %_complete, one per sample, sorted low -> high
#   bar fill   = taxonomic group (from grouping_key.tsv)
#   red line   = the cutoff
#   black "x"  = samples in removed_samples.txt (only if that file is given)
#
#
# Input:  busco_summary.tsv (sum_busco.sh), grouping_key.tsv; optional
#         removed_samples.txt (filter_busco.py)
# Output: bar chart (.pdf/.png/.svg, from the file extension)
#
# Usage:
#     Rscript plot_busco_completeness.R \
#         busco_summary.tsv grouping_key.tsv busco.pdf \
#         [cutoff] [removed_samples.txt]




suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
})

GROUP_COLOURS <- c(
    "Ciliates"            = "#0072B2",
    "Metamonada"          = "#CC79A7",
    "Stramenopiles"       = "#009E73",
    "Amoebozoa"           = "#D55E00",
    "Apicomplexa"         = "#E69F00",
    "Other"               = "#999999",
    "Not in grouping key" = "#DDDDDD"
)

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    stop("Usage: Rscript plot_busco_completeness.R <busco_summary.tsv> <grouping_key.tsv> <output.pdf|png|svg> [cutoff] [removed_samples.txt]")
}
summary_file <- args[1]
key_file     <- args[2]
outfile      <- args[3]
cutoff       <- if (length(args) >= 4) as.numeric(args[4]) else 0.2
removed_file <- if (length(args) >= 5) args[5] else NA

if (is.na(cutoff)) stop("cutoff must be a number")
cutoff_pct <- if (cutoff <= 1) cutoff * 100 else cutoff

### Data ###

busco <- read_tsv(summary_file, show_col_types = FALSE)
need  <- c("inputfile_name", "%_complete")
if (!all(need %in% names(busco))) {
    stop("busco_summary.tsv needs columns: ", paste(need, collapse = ", "))
}

key <- read_tsv(key_file, show_col_types = FALSE,
                col_types = cols(.default = col_character()))
need_key <- c("sample_id", "phylum", "clade_1", "clade_2")
if (!all(need_key %in% names(key))) {
    stop("grouping_key.tsv needs columns: ", paste(need_key, collapse = ", "))
}
key <- key %>%
    transmute(sample = sample_id,
              group = case_when(
                  phylum  %in% "Apicomplexa"   ~ "Apicomplexa",
                  clade_1 %in% "Amoebozoa"     ~ "Amoebozoa",
                  clade_1 %in% "Metamonada"    ~ "Metamonada",
                  phylum  %in% "Ciliophora"    ~ "Ciliates",
                  clade_2 %in% "Stramenopiles" ~ "Stramenopiles",
                  TRUE                         ~ "Other")) %>%
    distinct(sample, .keep_all = TRUE)

# "short_summary.specific.<sample>.txt" -> "<sample>"
# (also drops a lineage tag, e.g. "short_summary.specific.eukaryota_odb12.<sample>.txt")
busco <- busco %>%
    mutate(
        sample = sub("^short_summary\\.specific\\.", "", inputfile_name),
        sample = sub("\\.txt$", "", sample),
        sample = sub("^[^.]*_odb[0-9]+\\.", "", sample),
        pct_complete = as.numeric(`%_complete`)
    ) %>%
    filter(!is.na(pct_complete)) %>%
    left_join(key, by = "sample") %>%
    mutate(group = ifelse(is.na(group), "Not in grouping key", group),
           group = factor(group, levels = names(GROUP_COLOURS))) %>%
    arrange(pct_complete) %>%
    mutate(sample = factor(sample, levels = sample))

not_in_key <- as.character(busco$sample[busco$group == "Not in grouping key"])
if (length(not_in_key) > 0) {
    warning("not in grouping_key.tsv (shown as 'Not in grouping key'): ",
            paste(not_in_key, collapse = ", "))
}

removed <- character(0)
if (!is.na(removed_file)) {
    if (!file.exists(removed_file)) stop("not found: ", removed_file)
    removed <- trimws(readLines(removed_file, warn = FALSE))
    removed <- removed[removed != ""]
    missing <- setdiff(removed, as.character(busco$sample))
    if (length(missing) > 0) {
        warning("in removed_samples.txt but not in busco_summary.tsv: ",
                paste(missing, collapse = ", "))
    }
}
busco <- busco %>% mutate(pipeline_removed = as.character(sample) %in% removed)

n_below <- sum(busco$pct_complete < cutoff_pct)
message(sprintf("%d samples; %d below %g%% complete", nrow(busco), n_below, cutoff_pct))
counts <- table(droplevels(busco$group))
message(paste(sprintf("  %s: %d", names(counts), as.integer(counts)), collapse = "\n"))
if (!is.na(removed_file)) {
    message(sprintf("%d removed by the pipeline (removed_samples.txt)",
                    sum(busco$pipeline_removed)))
}

### Plot ###

groups_present <- levels(droplevels(busco$group))

p <- ggplot(busco, aes(x = sample, y = pct_complete, fill = group)) +
    geom_col(width = 0.8) +
    geom_hline(yintercept = cutoff_pct, colour = "red", linetype = "dashed",
               linewidth = 0.6) +
    annotate("text", x = 1, y = cutoff_pct, label = sprintf(" cutoff %g%%", cutoff_pct),
             hjust = 0, vjust = -0.5, colour = "red", size = 3) +
    scale_fill_manual(values = GROUP_COLOURS[groups_present], name = NULL) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
    coord_flip() +
    labs(x = NULL, y = "% complete BUSCOs",
         title = "BUSCO completeness by sample",
         subtitle = sprintf("%d of %d samples below %g%%",
                            n_below, nrow(busco), cutoff_pct)) +
    theme_bw(base_size = 10) +
    theme(axis.text.y = element_text(size = 6),
          legend.position = "top",
          legend.box = "vertical",
          legend.margin = margin(0, 0, 0, 0),
          panel.grid.major.y = element_blank()) +
    guides(fill = guide_legend(nrow = 2, order = 1))

if (any(busco$pipeline_removed)) {
    p <- p +
        geom_point(data = filter(busco, pipeline_removed),
                   aes(x = sample, y = pct_complete + 2, shape = "Removed by pipeline"),
                   inherit.aes = FALSE, size = 2) +
        scale_shape_manual(values = c("Removed by pipeline" = 4), name = NULL) +
        guides(shape = guide_legend(order = 2))
}

height <- max(4, 0.12 * nrow(busco) + 1.5)
ggsave(outfile, p, width = 7.5, height = height, limitsize = FALSE)
message("Wrote ", outfile)
