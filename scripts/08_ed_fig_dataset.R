# =============================================================================
# 08_ed_fig_dataset.R
# Extended Data figure: coverage of the field data (a, b) and bulk density at paired sites (c, d)
# =============================================================================
# Runs 08_supp_fig_data_coverage.R and 08_supp_fig_bulk_density.R, which also write their own figures and the
# numbers behind each panel (.csv), and places their panels on one 180 x 170 mm page.
#   Rscript scripts/08_ed_fig_dataset.R [c_dat csv] [out dir]
# Output: <out dir>/data_coverage_bulk_density.png and .pdf (.svg where cairo_pdf is unavailable)
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
a   <- commandArgs(TRUE)
csv <- if (length(a) >= 1) a[1] else "./data_inputs/c_dat_analysis_ready.csv"
out <- if (length(a) >= 2) a[2] else "./figures"

panels <- function(script) {
  e <- new.env()
  e$script_args <- c(csv, out)
  sys.source(file.path("./scripts", script), envir = e)
  e
}
cov <- panels("08_supp_fig_data_coverage.R")
bd  <- panels("08_supp_fig_bulk_density.R")

H <- 62                                                   # panel c is square, H mm a side
bottom <- (bd$pa | bd$pb) + plot_layout(widths = unit(c(H, 1), c("mm", "null")), guides = "collect")
fig <- (cov$pa / cov$pb / bottom) + plot_layout(heights = c(1.05, 0.8, 1.45)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 8))
fig[[3]] <- fig[[3]] & theme(legend.position = "bottom")

stem <- file.path(out, "data_coverage_bulk_density")
ggsave(paste0(stem, ".png"), fig, width = 180, height = 170, units = "mm", dpi = 300, device = ragg::agg_png)
try(ggsave(paste0(stem, ".pdf"), fig, width = 180, height = 170, units = "mm", device = cairo_pdf), silent = TRUE)
if (!file.exists(paste0(stem, ".pdf"))) {                 # cairo_pdf needs XQuartz on macOS
  message("PDF not written; writing SVG")
  ggsave(paste0(stem, ".svg"), fig, width = 180, height = 170, units = "mm", device = svglite::svglite)
}
message("Wrote ", stem, ".png")
