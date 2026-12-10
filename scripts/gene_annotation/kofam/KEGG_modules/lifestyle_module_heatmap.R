#!/usr/bin/env Rscript
# Plots a heatmap of % functional per KEGG module across FL aerobic, FL
# anaerobic and HA anaerobic species.
#
# Input:  {prefix}_all_modules.tsv from lifestyle_module_stats.py
# Output: heatmap figure (.pdf/.png/.svg, from the file extension)
#
# Usage:
#     Rscript lifestyle_module_heatmap.R \
#         lifestyle_stats/all_all_modules.tsv \
#         module_heatmap.pdf \
#         [alpha]
#
# edit MODULE_BLOCKS to change which modules are shown and in
# what order.
# "*" = FL anaerobic vs HA anaerobic BH-significant.
# "†" = aerobic vs anaerobic BH-significant (alpha default 0.05).
#

suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})

### Modules to plot: block name -> c(module_id = "slide label") ###

MODULE_BLOCKS <- list(
    "Sterols" = c(
        M00101 = "Cholesterol biosynthesis",
        M00917 = "Phytosterol biosynthesis",
        M00102 = "Ergosterol biosynthesis",
        M00107 = "Cholesterol => pregnenolone",
        M00104 = "Bile acid biosynthesis"
    ),
    "Branched-chain amino acids" = c(
        M00019 = "Valine/isoleucine biosynthesis",
        M00535 = "Isoleucine biosynthesis (pyruvate)",
        M00570 = "Isoleucine biosynthesis (threonine)",
        M00432 = "Leucine biosynthesis",
        M00036 = "Leucine degradation"
    )
)

GROUP_COLS <- c(
    "FL aerobic"   = "FLaer",
    "FL anaerobic" = "FLanaer",
    "HA anaerobic" = "HAanaer"
)

### Arguments ###

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript lifestyle_module_heatmap.R <all_modules.tsv> <output.pdf|png|svg> [alpha]")
}
infile  <- args[1]
outfile <- args[2]
alpha   <- if (length(args) >= 3) as.numeric(args[3]) else 0.05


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

### Data ###

if (!file.exists(infile) || file.size(infile) == 0) {
    # lifestyle_module_stats writes empty files when there are no key-pathway modules
    placeholder_plot(outfile, "KEGG module completeness by lifestyle",
                     "No lifestyle module stats (no key-pathway modules)")
    quit(save = "no", status = 0)
}
stats <- read_tsv(infile, col_types = cols(.default = col_character()))

blocks <- bind_rows(lapply(names(MODULE_BLOCKS), function(b) {
    tibble(module_id = names(MODULE_BLOCKS[[b]]),
           label     = unname(MODULE_BLOCKS[[b]]),
           block     = b)
}))

missing <- setdiff(blocks$module_id, stats$module_id)
if (length(missing) > 0) {
    warning("Modules not found in input, skipped: ", paste(missing, collapse = ", "))
    blocks <- filter(blocks, !module_id %in% missing)
}
if (nrow(blocks) == 0) {
    placeholder_plot(outfile, "KEGG module completeness by lifestyle",
                     "None of the modules in MODULE_BLOCKS are in the input")
    quit(save = "no", status = 0)
}

# Column labels carry the sample size, e.g. "FL anaerobic\n(n = 6)"
n_per_group <- sapply(GROUP_COLS, function(g) stats[[paste0(g, "_n")]][1])
col_labels  <- setNames(paste0(names(GROUP_COLS), "\n(n = ", n_per_group, ")"),
                        names(GROUP_COLS))

plot_df <- stats %>%
    inner_join(blocks, by = "module_id") %>%
    select(module_id, label, block, FLanaer_vs_HAanaer_p_bh, aero_p_bh,
           all_of(paste0(GROUP_COLS, "_pct_functional"))) %>%
    pivot_longer(ends_with("_pct_functional"),
                 names_to = "group", values_to = "pct") %>%
    mutate(
        group = names(GROUP_COLS)[match(sub("_pct_functional$", "", group), GROUP_COLS)],
        group = factor(col_labels[group], levels = col_labels),
        pct   = suppressWarnings(as.numeric(pct)),
        sig   = group == col_labels["HA anaerobic"] &
                as.numeric(FLanaer_vs_HAanaer_p_bh) < alpha,
        o2_sig = group == col_labels["FL aerobic"] &
                 as.numeric(aero_p_bh) < alpha,
        cell_text = ifelse(is.na(pct), "NA",
                           paste0(round(pct), ifelse(sig, "†", ""),
                                  ifelse(o2_sig, "*", ""))),
        block = factor(block, levels = names(MODULE_BLOCKS)),
        # first module in each block on top
        label = factor(label, levels = rev(blocks$label))
    )

### Plot ###

p <- ggplot(plot_df, aes(x = group, y = label, fill = pct)) +
    geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(aes(label = cell_text, colour = pct > 55), size = 3.6) +
    scale_fill_gradient(low = "#f1f5f9", high = "#1e3a8a",
                        limits = c(0, 100), na.value = "grey85",
                        name = "% genomes\nfunctional") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"),
                        guide = "none", na.value = "grey15") +
    scale_x_discrete(position = "top") +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = NULL, y = NULL,
         caption = paste0("* Aerobic vs anaerobic, Fisher's exact test, BH-adjusted p < ", alpha, "\n",
                          "† FL anaerobic vs HA anaerobic, Fisher's exact test, BH-adjusted p < ", alpha)) +
    theme_minimal(base_size = 12) +
    theme(
        panel.grid         = element_blank(),
        strip.placement    = "outside",
        strip.text.y.left  = element_text(angle = 90, face = "bold"),
        axis.text.x.top    = element_text(face = "bold"),
        axis.text.y        = element_text(colour = "grey15"),
        panel.spacing.y    = unit(0.8, "lines"),
        plot.caption       = element_text(colour = "grey40", size = 9, hjust = 0)
    )

n_rows <- nrow(blocks)
if (grepl("\\.pdf$", outfile, ignore.case = TRUE)) {
    # The pdf() device's default ISOLatin1 encoding has no "\u2020" (it prints as
    # "."); WinAnsi does. cairo_pdf would also work but needs XQuartz on macOS.
    ggsave(outfile, p, width = 7.5, height = 1.6 + 0.38 * n_rows, bg = "white",
           device = grDevices::pdf, encoding = "WinAnsi")
} else {
    ggsave(outfile, p, width = 7.5, height = 1.6 + 0.38 * n_rows, bg = "white")
}
message("Wrote ", outfile)
