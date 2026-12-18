# Panels c and d of Extended Data Fig. 6: bulk density at agricultural and restored sites, data only (no model).
# Run from the repository root (08_ed_fig_dataset.R runs it with the same arguments):
#   Rscript scripts/08_supp_fig_bulk_density.R ./data_inputs/c_dat_analysis_ready.csv ./figures
# The numbers for the legend are written to the summary CSV.
#
# Selection rule (01_soc_data_preparation.R, "BULK DENSITY COLUMN GUIDE"):
#   keep a paired comparison only if Ctrl_BD_source == "original_study" AND Aban_BD_source == "original_study", i.e.
#   both values reported by the original study and neither flagged in *_BD_problematic (a value repeated for every
#   layer of a multi-depth profile). Ctrl = agricultural site, Aban = restored site.
#   The rule identifies values reported by the original study, not values measured at each site: some studies report
#   one value for both sites.
# Relative difference (%) = (Aban_BD - Ctrl_BD) / Ctrl_BD * 100, per paired comparison; "lower" = Aban_BD < Ctrl_BD.
# Transition = lu_start (C cropland, P pasture) x lu_end (F forest, O open vegetation), the two variables used by the
#   model.
#
# STUDY COUNTS (the file has no study identifier column):
#   studies_url          unique URL, rows without a URL counted as one study
#   studies_title        unique title (lower case, spaces collapsed; URL, then authors and year, where the title is
#                        missing)
#   studies_merged       studies_title keeping only letters and digits; study-level statistics use it
#   studies_first_author_year
# DUPLICATED RECORDS: rows that repeat another kept row in all 15 data fields of KEYS are plotted, flagged in
#   duplicate_of_obs, and the summary has one row without them.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
a <- if (exists("script_args")) script_args else commandArgs(TRUE)   # script_args: set by 08_ed_fig_dataset.R
f <- if (length(a) >= 1) a[1] else "./data_inputs/c_dat_analysis_ready.csv"
out <- if (length(a) >= 2) a[2] else "./figures"
v <- "final"                                        # file suffix
OPEN <- "open vegetation"                           # label of restored cover "O"

# ---- data -------------------------------------------------------------------------------------------------------
d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
message(nrow(d), " rows in ", f)
keep <- d$Ctrl_BD_source == "original_study" & d$Aban_BD_source == "original_study"
keep_raw <- !is.na(d$Ctrl_BD_raw) & !is.na(d$Aban_BD_raw) & d$Ctrl_BD_problematic %in% FALSE & d$Aban_BD_problematic %in% FALSE
if (!identical(keep, !d$bd_gap_filled) || !identical(keep, keep_raw))
  warning("the three definitions of reported bulk density select different rows; Ctrl/Aban_BD_source is used")
s <- d[keep, ]
stopifnot(!anyDuplicated(s$obs),
          all(abs(s$Ctrl_BD - s$Ctrl_BD_raw) < 1e-9), all(abs(s$Aban_BD - s$Aban_BD_raw) < 1e-9),
          all(s$Ctrl_BD.units == "g/cm3"), all(s$Aban_BD.units == "g/cm3"))

nz <- function(x) !is.na(x) & trimws(x) != ""
norm <- function(x) gsub("\\s+", " ", tolower(trimws(x)))
study_keys <- function(x) {
  x$study_url <- ifelse(nz(x$URL), trimws(x$URL), "(no URL)")
  x$study_title <- ifelse(nz(x$Title), norm(x$Title), ifelse(nz(x$URL), norm(x$URL), paste(norm(x$Authors), x$Year)))
  x$study_merged <- gsub("[^a-z0-9]", "", x$study_title)
  x$study_author_year <- paste(tolower(trimws(sub("[,;].*$", "", x$Authors))), x$Year)
  x
}
s <- study_keys(s)

TR <- c("C F" = "Cropland to forest", "C O" = paste("Cropland to", OPEN),
        "P F" = "Pasture to forest", "P O" = paste("Pasture to", OPEN))
s$transition_code <- paste0(s$lu_start, "-", s$lu_end)
s$transition <- factor(TR[paste(s$lu_start, s$lu_end)], levels = TR)
stopifnot(!anyNA(s$transition), all(s$Aban_LUC[s$lu_end == "O"] %in% c("G", "S", "?")))
s$rel <- (s$Aban_BD - s$Ctrl_BD) / s$Ctrl_BD * 100

# duplicated records: identical in all 15 data fields
KEYS <- c("LAT", "LONG", "LUC", "MGMT", "depth1", "depth2", "AGE", "Ctrl_SOM", "Ctrl_SOC", "Ctrl_stock",
          "Aban_SOM", "Aban_SOC", "Aban_stock", "Ctrl_BD_raw", "Aban_BD_raw")
dkey <- do.call(paste, c(lapply(KEYS, function(k) as.character(s[[k]])), sep = "|"))
first <- s$obs[match(dkey, dkey)]
s$duplicate_of_obs <- ifelse(first != s$obs, first, NA)
message(sum(!is.na(s$duplicate_of_obs)), " kept rows repeat another kept row in all 15 data fields")

# ---- numbers reported in the legend -------------------------------------------------------------------------------
summ <- function(x, g) {
  sm <- tapply(x$rel, x$study_merged, mean)                   # mean relative difference of each study
  data.frame(
    group = g, comparisons = nrow(x),
    studies_url = length(unique(x$study_url)), studies_title = length(unique(x$study_title)),
    studies_merged = length(unique(x$study_merged)), studies_first_author_year = length(unique(x$study_author_year)),
    mean_rel_diff_pct = mean(x$rel), median_rel_diff_pct = median(x$rel),
    q25_rel_diff_pct = unname(quantile(x$rel, 0.25)), q75_rel_diff_pct = unname(quantile(x$rel, 0.75)),
    n_pairs_lower = sum(x$Aban_BD < x$Ctrl_BD), n_pairs_equal = sum(x$Aban_BD == x$Ctrl_BD),
    n_pairs_higher = sum(x$Aban_BD > x$Ctrl_BD),
    pct_pairs_lower = 100 * mean(x$Aban_BD < x$Ctrl_BD), pct_pairs_equal = 100 * mean(x$Aban_BD == x$Ctrl_BD),
    pct_pairs_higher = 100 * mean(x$Aban_BD > x$Ctrl_BD),
    mean_agricultural_bd_g_cm3 = mean(x$Ctrl_BD), mean_restored_bd_g_cm3 = mean(x$Aban_BD),
    mean_diff_bd_g_cm3 = mean(x$Aban_BD - x$Ctrl_BD),
    rel_diff_of_means_pct = (mean(x$Aban_BD) / mean(x$Ctrl_BD) - 1) * 100,
    median_study_mean_rel_diff_pct = median(sm), pct_studies_mean_lower = 100 * mean(sm < 0),
    largest_study_share_pct = 100 * max(table(x$study_merged)) / nrow(x))
}
LV <- c("All transitions", unname(TR))
st <- rbind(summ(s, LV[1]), do.call(rbind, lapply(TR, function(t) summ(s[s$transition == t, ], t))))
stopifnot(sum(st$comparisons[-1]) == st$comparisons[1])

# ---- style ---------------------------------------------------------------------------------------------------------
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(plot.title = element_text(size = 7.5, hjust = 0.5), plot.tag = element_text(face = "bold", size = 9),
        axis.text = element_text(colour = "black"), legend.title = element_blank(), legend.background = element_blank(),
        legend.key.width = unit(6, "mm"), legend.key.height = unit(2.8, "mm"), legend.text = element_text(size = 6))
# Agricultural land use keeps the manuscript colours (cropland #d95f02, pasture #7570b3, as in 03_bayes_analysis.R);
# the restored cover is shown by a darker (forest) or lighter (open vegetation) shade of that colour.
COL <- setNames(c("#d95f02", "#fd8d3c", "#7570b3", "#9e9ac8"), TR)
COL_ALL <- "grey45"

# ---- panel A: restored versus agricultural bulk density -------------------------------------------------------------
set.seed(20261030)
pa_dat <- s[sample(nrow(s)), ]                      # random drawing order, so no transition is always drawn on top
LIM <- c(0.2, 2.4)                                  # same limits on both axes; the panel is made square below
XLAB_A <- expression("Agricultural site bulk density (g cm"^{-3}*")")
if (!all(s$Ctrl_BD > LIM[1] & s$Ctrl_BD < LIM[2] & s$Aban_BD > LIM[1] & s$Aban_BD < LIM[2])) warning("bulk density outside the axis limits")
pa <- ggplot(pa_dat, aes(Ctrl_BD, Aban_BD, colour = transition)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = "black") +
  geom_point(size = 0.9, alpha = 0.7, stroke = 0) +
  scale_colour_manual(values = COL, limits = unname(TR), breaks = unname(TR)) +
  scale_x_continuous(limits = LIM, breaks = seq(0.5, 2, 0.5), expand = c(0, 0)) +
  scale_y_continuous(limits = LIM, breaks = seq(0.5, 2, 0.5), expand = c(0, 0)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1))) +
  labs(x = XLAB_A, y = expression("Restored site bulk density (g cm"^{-3}*")")) + th

# ---- panel B: relative difference by transition, median marked ------------------------------------------------------
XL <- c(-60, 60)                                    # comparisons outside this range are drawn at the limit as triangles
rows <- rev(LV)                                     # "All transitions" at the top
lab_n <- setNames(sprintf("%s (%s)", LV, format(st$comparisons, big.mark = ",", trim = TRUE)), LV)
pb_dat <- rbind(data.frame(obs = s$obs, group = LV[1], rel = s$rel),
                data.frame(obs = s$obs, group = as.character(s$transition), rel = s$rel))
pb_dat$row <- match(pb_dat$group, rows)
pb_dat$y <- pb_dat$row + runif(nrow(pb_dat), -0.3, 0.3)
pb_dat$x <- pmin(pmax(pb_dat$rel, XL[1]), XL[2])
pb_dat$outside <- pb_dat$rel < XL[1] | pb_dat$rel > XL[2]
med <- data.frame(group = st$group, median = st$median_rel_diff_pct, row = match(st$group, rows))
pb <- ggplot(pb_dat) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey40") +
  geom_point(data = pb_dat[!pb_dat$outside, ], aes(x, y, colour = group), size = 0.7, alpha = 0.6, stroke = 0,
             show.legend = FALSE) +
  geom_point(data = pb_dat[pb_dat$outside, ], aes(x, y, colour = group), shape = 2, size = 1.1, stroke = 0.4,
             show.legend = FALSE) +
  geom_segment(data = med, aes(x = median, xend = median, y = row - 0.4, yend = row + 0.4), linewidth = 0.8, colour = "black") +
  scale_colour_manual(values = c(COL, setNames(COL_ALL, LV[1]))) +
  scale_x_continuous(limits = XL, breaks = seq(-60, 60, 20), labels = function(x) gsub("-", "−", x),
                     expand = expansion(add = 3)) +
  scale_y_continuous(breaks = seq_along(rows), labels = lab_n[rows], expand = c(0, 0.3)) +
  labs(x = "Relative difference in bulk density,\nrestored minus agricultural (%)", y = NULL) + th

# ---- layout: panel A square, panels A and B of equal height ----------------------------------------------------------
# The heights of everything except the panels (tags, axes, titles, legend) are measured on the output device; the panel
# height is what remains of 88 mm, and panel A is given the same width in mm. Panel B takes the rest of 180 mm.
# Both x-axis titles are drawn from the top of the same row; the superscript in the panel A title lowers its first line
# by the height difference computed below, so the panel B title is lowered by the same amount.
W <- 180; HT <- 88
build <- function(H) (pa | pb) + plot_layout(widths = unit(c(H, 1), c("mm", "null")), guides = "collect") +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
tmp <- tempfile(fileext = ".png")
ragg::agg_png(tmp, width = W, height = HT, units = "mm", res = 300)
gp <- grid::gpar(fontsize = 7, fontfamily = "Helvetica")
hpt <- function(lab) grid::convertHeight(grid::grobHeight(grid::textGrob(lab, gp = gp)), "pt", valueOnly = TRUE)
rise_pt <- hpt(XLAB_A) - hpt(expression("Agricultural site bulk density (g cm)"))
stopifnot(rise_pt > 1, rise_pt < 3)
pb <- pb + theme(axis.title.x = element_text(margin = margin(t = 3.5 / 2 + rise_pt)))   # theme_classic default t = half_line / 2
fixed_mm <- sum(grid::convertHeight(patchworkGrob(build(60))$heights, "mm", valueOnly = TRUE))
invisible(dev.off()); unlink(tmp)
H <- HT - fixed_mm
stopifnot(H > 50, H < 80)
p <- build(H)
ggsave(file.path(out, "Supplementary Figure bulk density.pdf"), p, width = W, height = HT, units = "mm", device = cairo_pdf)
ggsave(file.path(out, "Supplementary Figure bulk density.png"), p, width = W, height = HT, units = "mm", dpi = 300,
       device = ragg::agg_png)

# ---- every plotted number -------------------------------------------------------------------------------------------
stopifnot(identical(pb_dat$obs[pb_dat$group != LV[1]], s$obs), identical(pb_dat$obs[pb_dat$group == LV[1]], s$obs))
pairs <- data.frame(obs = s$obs, study_merged = s$study_merged, study_url = s$study_url, study_title = s$study_title,
                    Year = s$Year, LUC = s$LUC, transition_code = s$transition_code, transition = s$transition,
                    MGMT = s$MGMT, AGE = s$AGE, depth1_cm = s$depth1, depth2_cm = s$depth2,
                    agricultural_bd_g_cm3 = s$Ctrl_BD, restored_bd_g_cm3 = s$Aban_BD,                 # panel A x, y
                    rel_diff_pct = s$rel,                                                             # panel B value
                    rel_diff_pct_plotted = pmin(pmax(s$rel, XL[1]), XL[2]),                           # panel B x
                    outside_panelB_axis = s$rel < XL[1] | s$rel > XL[2],                              # open triangle
                    panelB_y_transition_row = pb_dat$y[pb_dat$group != LV[1]],                       # pb_dat keeps the row order of s
                    panelB_y_all_row = pb_dat$y[pb_dat$group == LV[1]],
                    identical_bd = s$Aban_BD == s$Ctrl_BD, duplicate_of_obs = s$duplicate_of_obs)
write.csv(pairs, file.path(out, sprintf("bulk_density_pairs_%s.csv", v)), row.names = FALSE)

st$plotted <- TRUE
st$panelB_median_marker_x <- st$median_rel_diff_pct
st$panelB_row_from_bottom <- match(st$group, rows)
st$n_outside_panelB_axis <- sapply(st$group, function(g) {x <- if (g == LV[1]) s$rel else s$rel[s$transition == g]; sum(x < XL[1] | x > XL[2])})
nd <- summ(s[is.na(s$duplicate_of_obs), ], "All transitions without the 4 duplicated rows")
nd$plotted <- FALSE; nd$panelB_median_marker_x <- NA; nd$panelB_row_from_bottom <- NA
nd$n_outside_panelB_axis <- sum(abs(s$rel[is.na(s$duplicate_of_obs)]) > 60)
write.csv(rbind(st, nd), file.path(out, sprintf("bulk_density_summary_%s.csv", v)), row.names = FALSE)

# one row per study (merged title), for checking the study counts
studies <- do.call(rbind, lapply(split(s, s$study_merged), function(x) data.frame(
  study_merged = x$study_merged[1], first_author_year = x$study_author_year[1],
  title = if (any(nz(x$Title))) x$Title[nz(x$Title)][1] else x$Authors[1],
  title_spellings = length(unique(x$Title[nz(x$Title)])),
  urls = paste(sort(unique(x$study_url)), collapse = " | "), n_url_keys = length(unique(x$study_url)),
  comparisons = nrow(x), transitions = paste(sort(unique(x$transition_code)), collapse = ", "),
  mean_rel_diff_pct = mean(x$rel), median_rel_diff_pct = median(x$rel),
  pct_pairs_lower = 100 * mean(x$Aban_BD < x$Ctrl_BD), pairs_identical_bd = sum(x$Aban_BD == x$Ctrl_BD),
  rows_duplicating_another_row = sum(!is.na(x$duplicate_of_obs)))))
studies <- studies[order(-studies$comparisons, studies$study_merged), ]
write.csv(studies, file.path(out, sprintf("bulk_density_studies_%s.csv", v)), row.names = FALSE)

# ---- console checks -------------------------------------------------------------------------------------------------
cat("Rows in file:", nrow(d), "| both sites from the original study:", nrow(s), "| gap-filled at one or both sites:",
    sum(!keep), sprintf("(%.1f%%)", 100 * mean(!keep)), "\n")
cat("Source combinations (agricultural / restored):\n"); print(table(d$Ctrl_BD_source, d$Aban_BD_source))
nourl <- s$study_url == "(no URL)"
only_nourl <- setdiff(unique(s$study_merged[nourl]), unique(s$study_merged[!nourl]))
extra <- sum(tapply(s$study_url[!nourl], s$study_merged[!nourl], function(u) length(unique(u))) - 1)
cat(sprintf("Studies: by URL %d = %d (merged title) - %d studies with no URL + 1 group + %d extra URL strings; by title %d; by first author and year %d\n",
            st$studies_url[1], st$studies_merged[1], length(only_nourl), extra, st$studies_title[1], st$studies_first_author_year[1]))

cat("Rows without a URL:", sum(nourl), "from", length(unique(s$study_merged[nourl])), "studies\n")
cat("Studies with more than one URL string:", paste(studies$first_author_year[studies$n_url_keys > 1 & !grepl("(no URL)", studies$urls, fixed = TRUE)], collapse = "; "), "\n")
df <- study_keys(d)
cat("Full file, studies: by URL", length(unique(df$study_url)), "| by title", length(unique(df$study_title)),
    "| by merged title", length(unique(df$study_merged)), "\n")
cat("Duplicated rows (obs = repeats obs):", paste(s$obs[!is.na(s$duplicate_of_obs)], "=", s$duplicate_of_obs[!is.na(s$duplicate_of_obs)], collapse = "; "), "\n")
cat("Pairs with identical bulk density:", sum(pairs$identical_bd), "| studies in which every pair is identical:",
    paste(studies$title[studies$pairs_identical_bd == studies$comparisons], collapse = " || "), "\n")
cat(sprintf("Panel height %.2f mm (panel A %.2f x %.2f mm)\n", H, H, H))
cat("Panel B x range", XL, ": comparisons outside =", sum(pairs$outside_panelB_axis), "(", sum(s$rel < XL[1]), "below,",
    sum(s$rel > XL[2]), "above; range", round(min(s$rel), 1), "to", round(max(s$rel), 1), "%)\n")
ext <- s[s$rel < XL[1] | s$rel > XL[2], ]
print(data.frame(obs = ext$obs, transition = ext$transition_code, depth = paste0(ext$depth1, "-", ext$depth2, " cm"),
                 ag = ext$Ctrl_BD, re = ext$Aban_BD, rel = round(ext$rel, 1), title = substr(ext$Title, 1, 60))[order(ext$rel), ],
      row.names = FALSE)
print(format(rbind(st, nd)[, c(1:6, 7:8, 11, 14:15, 18:21, 22:24)], digits = 3), row.names = FALSE)
