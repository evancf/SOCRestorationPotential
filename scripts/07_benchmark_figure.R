# =============================================================================
# 07_benchmark_figure.R
# Extended Data Fig. 1: the field data of this study, independent chronosequences and time series
# =============================================================================
# Reads the outputs of 07_benchmark_independent_data.R (data_output/benchmark/) and the analysis-ready data of 03,
# and writes, in figures/, "Supplementary Figure independent data" (.pdf vector with embedded fonts, .png 600 dpi),
# its legend text with the numbers, and the age-class means and ratios (.csv). No model is used. All panels show
# cropland restored to natural vegetation (the land use of the GSOCS-LULCC records used), layers within 0-30 cm.
#   Rscript scripts/07_benchmark_figure.R [in_dir] [out_dir] [c_dat csv]
# Nature Extended Data: at most 180 mm wide and 170 mm high, text 5-7 pt, panel letters 8 pt bold lowercase.
#
#   a     SOC relative to the agricultural reference in this study's paired comparisons (with their rolling mean, as
#         in Fig. 1B) and in the chronosequences and paired sites of GSOCS-LULCC studies not in our database, and SOC
#         relative to the first sampling in the GSOCS-LULCC time series (lines join the samplings of one plot).
#   b, c  Cropland to forest and cropland to open vegetation: geometric means by age class (symbol size
#         from the log of the number of layers), with 95% intervals from resamples of studies.
#   d     SOC in the independent chronosequences and in the time series relative to SOC in this study's data:
#         geometric mean, over the age classes both have, of the ratio of the class means in b and c, with 95%
#         intervals from resamples of studies.
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE)
in_dir  <- if (length(args) >= 1) args[1] else "./data_output/benchmark"
out_dir <- if (length(args) >= 2) args[2] else "./figures"
c_file  <- if (length(args) >= 3) args[3] else "./data_inputs/c_dat_analysis_ready.csv"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

recs  <- read.csv(file.path(in_dir, "benchmark_records.csv"))
ts    <- read.csv(file.path(in_dir, "benchmark_time_series.csv"))
c_dat <- read.csv(c_file, stringsAsFactors = FALSE)

# ----------------------------------------------------------------------------- style
FONT  <- "Arial"
OC    <- "#d95f02"; OC_PT <- "#f4c29f"   # cropland, as in Fig. 1B
IND   <- "grey45"                        # independent chronosequences and paired sites
TOP   <- 30                              # layers within 0-30 cm
NB    <- 2000                            # resamples of studies
MIN_TS <- 3                              # time series enter b-d only for transitions with at least this many studies
BRK   <- c(0, 10, 20, 30, 50, Inf); CLS <- c("0–10", "10–20", "20–30", "30–50", ">50")
lw    <- function(pt) pt / 2.845         # line width: points to mm
pt_mm <- 1 / ggplot2::.pt
f2    <- function(x) formatC(x, format = "f", digits = 2)
big   <- function(x) formatC(x, format = "d", big.mark = ",")

th <- theme_classic(base_size = 7, base_family = FONT) +
  theme(plot.tag = element_text(size = 8, face = "bold"), plot.tag.position = c(0, 1),
        axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 7),
        axis.line = element_line(linewidth = lw(0.5)), axis.ticks = element_line(linewidth = lw(0.5), colour = "black"),
        axis.ticks.length = unit(1.2, "mm"), legend.position = "none", plot.margin = margin(6, 6, 2, 2))
pct_lab <- function(x) ifelse(abs(x - 1) < 1e-9, "No change", sub("-", "−", sprintf("%+.0f%%", 100 * (x - 1)), fixed = TRUE))
y_title <- "Percent change in SOC"
corner  <- function(label) annotate("text", x = -Inf, y = Inf, label = label, hjust = -0.08, vjust = 1.3, size = 7 * pt_mm, family = FONT)

# ----------------------------------------------------------------------------- data: cropland, layers within 0-30 cm
# Time series: stock at each sampling / stock at the first, summed over the layers of each plot within 0-30 cm
tsr <- merge(ts[ts$bot <= TOP, c("fid", "study", "plot_id", "t")], recs[, c("fid", "s0", "s1", "transition")], by = "fid")
tsr <- aggregate(cbind(s0, s1) ~ study + plot_id + t + transition, data = tsr, FUN = sum)
tsr$ratio <- tsr$s1 / tsr$s0; tsr$roth <- tsr$study %in% c(201, 361)   # the two Rothamsted studies of GSOCS-LULCC
ours <- c_dat[c_dat$lu_start == "C" & suppressWarnings(as.numeric(c_dat$depth2)) <= TOP, ]
ind  <- recs[recs$design != "Repeated-sampling" & recs$bot <= TOP, ]
pts <- rbind(
  data.frame(set = "This study", tr = ifelse(ours$lu_end == "F", "forest", "open"),
             study = ifelse(is.na(ours$Title) | ours$Title == "", ours$Authors, ours$Title),
             t = ours$AGE, ratio = ours$Aban_c_dens_av / ours$Ctrl_c_dens_av),
  data.frame(set = "Independent", tr = ifelse(ind$transition == "cropland to forest", "forest", "open"),
             study = as.character(ind$study), t = ind$t, ratio = ind$s1 / ind$s0),
  data.frame(set = "Time series", tr = ifelse(tsr$transition == "cropland to forest", "forest", "open"),
             study = as.character(tsr$study), t = tsr$t, ratio = tsr$ratio))
pts <- pts[is.finite(log(pts$ratio)), ]
pts$class <- cut(pts$t, BRK, CLS, right = FALSE)

# ----------------------------------------------------------------------------- age-class means and ratios
# Mean log ratio and mean age by age class, and the mean log ratio over resamples of studies (within each data set
# and transition)
set.seed(7)
boot_cls <- function(d) {
  st <- factor(d$study)
  S <- tapply(log(d$ratio), list(st, d$class), sum);    S[is.na(S)] <- 0
  N <- tapply(log(d$ratio), list(st, d$class), length); N[is.na(N)] <- 0
  bs <- t(replicate(NB, { w <- tabulate(sample(nlevels(st), replace = TRUE), nlevels(st)); c((w %*% S) / (w %*% N)) }))
  list(est = colSums(S) / colSums(N), bs = bs, n = colSums(N), ns = colSums(N > 0), age = tapply(d$t, d$class, mean))
}
B <- list()
for (s in unique(pts$set)) for (r in c("forest", "open")) B[[paste(s, r)]] <- boot_cls(pts[pts$set == s & pts$tr == r, ])
summ <- do.call(rbind, lapply(names(B), function(k) { b <- B[[k]]; q <- apply(b$bs, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
  data.frame(set = sub(" (forest|open)$", "", k), tr = sub(".* ", "", k), class = factor(CLS, CLS), age = as.numeric(b$age),
             layers = b$n, studies = b$ns, gm = exp(b$est), lo = exp(q[1, ]), hi = exp(q[2, ])) }))
summ <- summ[summ$layers > 0, ]
summ$lo[summ$studies < 2] <- NA; summ$hi[summ$studies < 2] <- NA   # no interval from a single study
ts_studies <- sapply(c(forest = "forest", open = "open"), function(r) length(unique(pts$study[pts$set == "Time series" & pts$tr == r])))
ts_ok <- ts_studies >= MIN_TS
summ <- summ[summ$set != "Time series" | ts_ok[summ$tr], ]
# SOC (relative to the agricultural reference or first sampling) in a relative to b: geometric mean over the age
# classes both have of the ratio of their geometric means
level_ratio <- function(a, b) {
  ok <- a$n > 0 & b$n > 0
  g  <- function(ma, mb) if (is.matrix(ma)) exp(rowMeans(ma[, ok, drop = FALSE] - mb[, ok, drop = FALSE])) else exp(mean(ma[ok] - mb[ok]))
  rb <- g(a$bs, b$bs)
  c(ratio = g(a$est, b$est), lo = unname(quantile(rb, 0.025, na.rm = TRUE)), hi = unname(quantile(rb, 0.975, na.rm = TRUE)))
}
rat <- do.call(rbind, lapply(c("forest", "open"), function(r) rbind(
  data.frame(tr = r, comparison = "Independent chronosequences / this study",
             t(level_ratio(B[[paste("Independent", r)]], B[[paste("This study", r)]]))),
  if (ts_ok[[r]]) data.frame(tr = r, comparison = "Time series / this study",
             t(level_ratio(B[[paste("Time series", r)]], B[[paste("This study", r)]]))))))
write.csv(summ, file.path(out_dir, "Supplementary Figure independent data classes.csv"), row.names = FALSE)
write.csv(rat,  file.path(out_dir, "Supplementary Figure independent data ratios.csv"), row.names = FALSE)

# ----------------------------------------------------------------------------- a: all data, with the rolling mean
# Rolling mean as in 03 (same code, window, replicates and seed), on this study's cropland layers within 0-30 cm
window_size <- 75
nboot       <- 2000
movfun <- function(dat, idx, window_size) {
  d <- dat[idx, ]
  d$AGE <- d$AGE + rnorm(nrow(d), mean = 0, sd = 1)
  d <- d[order(d$AGE), ]
  resp <- d$Aban_c_dens_av / d$Ctrl_c_dens_av
  zoo::rollapply(resp, width = window_size, FUN = mean,
                 fill = NA, align = "center")
}
set.seed(101)
boot_crop <- boot::boot(ours, statistic = function(d,i) movfun(d, i, window_size), R = nboot)
roll <- data.frame(AGE = sort(ours$AGE), ratio = apply(boot_crop$t, 2, mean, na.rm = TRUE))
tr_l <- rbind(tsr[, c("plot_id", "t", "ratio")], data.frame(plot_id = unique(tsr$plot_id), t = 0, ratio = 1))
tr_l <- tr_l[order(tr_l$plot_id, tr_l$t), ]
clip <- function(v) pmax(0.2, pmin(8, v))
pa <- ggplot() +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = lw(0.5)) +
  geom_point(data = pts[pts$set == "This study", ], aes(t, clip(ratio)), colour = OC_PT, alpha = 0.5, size = 0.6, shape = 16) +
  geom_point(data = pts[pts$set == "Independent", ], aes(t, clip(ratio)), colour = IND, size = 0.7, shape = 1, stroke = lw(0.5)) +
  geom_line(data = roll, aes(AGE, ratio), colour = OC, linewidth = lw(1.3), na.rm = TRUE) +
  geom_line(data = tr_l, aes(t, ratio, group = plot_id), linewidth = lw(0.6)) +
  geom_point(data = tsr[!tsr$roth, ], aes(t, ratio), shape = 24, fill = "white", size = 1.0, stroke = lw(0.9)) +
  geom_point(data = tsr[tsr$roth, ], aes(t, ratio), shape = 23, fill = "black", size = 1.2, stroke = lw(0.6)) +
  scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = c("−75%", "−50%", "No change", "+100%", "+400%", ">+800%")) +
  scale_x_continuous(breaks = seq(0, 200, 50), expand = c(0.01, 0)) +
  labs(x = "Years since restoration", y = y_title) + th

# ----------------------------------------------------------------------------- b, c: age-class means
# Side by side within each age class; symbol area grows with the log of the number of layers; bars clipped at the axis
SETS <- c("This study", "Independent", "Time series")
YL   <- c(0.75, 2.5); YB <- c(0.75, 1, 1.25, 1.5, 2)
n_size <- function(n) 0.7 + 0.75 * log10(n)          # point size from the number of layers
panel_cls <- function(r, label) {
  s <- summ[summ$tr == r, ]
  s$x <- as.numeric(s$class) + c(-0.25, 0, 0.25)[match(s$set, SETS)]
  s$lo <- pmax(s$lo, YL[1]); s$hi <- pmin(s$hi, YL[2])
  ggplot(s) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = lw(0.5)) +
    geom_errorbar(aes(x, ymin = lo, ymax = hi, colour = set), width = 0, linewidth = lw(0.8), na.rm = TRUE) +
    geom_point(aes(x, gm, colour = set, fill = set, shape = set, size = n_size(layers)), stroke = lw(0.8)) +
    corner(label) +
    scale_colour_manual(values = c(`This study` = OC, Independent = IND, `Time series` = "black")) +
    scale_fill_manual(values = c(`This study` = OC, Independent = "white", `Time series` = "black")) +
    scale_shape_manual(values = c(`This study` = 21, Independent = 21, `Time series` = 23)) +
    scale_size_identity() +
    scale_x_continuous(breaks = seq_along(CLS) - 0.5, labels = head(BRK, -1), limits = c(0.5, length(CLS) + 0.5),
                       expand = c(0, 0)) +   # ticks at the class limits; each class lies between two ticks
    scale_y_log10(limits = YL, breaks = YB, labels = pct_lab, expand = c(0, 0)) +
    labs(x = "Years since restoration", y = y_title) + th
}
pb <- panel_cls("forest", "Cropland → forest")
pc <- panel_cls("open", "Cropland → open") + theme(axis.title.y = element_blank(), axis.text.y = element_blank())

# ----------------------------------------------------------------------------- d: ratios
rr <- rat
rr$row <- ifelse(grepl("^Independent", rr$comparison), "Independent", "Time series")
rr$col <- ifelse(grepl("^Independent", rr$comparison), IND, "black")
rr$shape <- ifelse(grepl("^Independent", rr$comparison), 21, 23)
heads <- c(forest = "→ forest", open = "→ open")
lab <- character(0); ypos <- numeric(0); y <- 0; rr$y <- NA
for (r in names(heads)) {                            # header, then its two rows, from the top down
  y <- y - 1; lab <- c(lab, sprintf('bold("%s")', heads[[r]])); ypos <- c(ypos, y)
  for (i in which(rr$tr == r)) { y <- y - 1; rr$y[i] <- y; lab <- c(lab, sprintf('"%s"', rr$row[i])); ypos <- c(ypos, y) }
  y <- y - 0.5
}
k  <- max(1.6, rr$hi, 1 / rr$lo) * 1.08; xr <- c(1 / k, k)          # symmetric about 1 on the log scale
xb <- c(0.5, 0.75, 1, 1.5, 2); xb <- xb[xb >= xr[1] & xb <= xr[2]]
pd <- ggplot(rr) +
  geom_vline(xintercept = 1, linewidth = lw(0.5), colour = "grey60") +
  geom_errorbar(aes(xmin = lo, xmax = hi, y = y, colour = col), orientation = "y", width = 0, linewidth = lw(0.8)) +
  geom_point(aes(ratio, y, colour = col, fill = ifelse(shape == 21, "white", "black"), shape = shape), size = 1.5, stroke = lw(0.8)) +
  scale_shape_identity() + scale_fill_identity() + scale_colour_identity() +
  scale_x_log10(limits = xr, breaks = xb, labels = format(xb, drop0trailing = TRUE, trim = TRUE), expand = c(0, 0)) +
  scale_y_continuous(breaks = ypos, labels = parse(text = lab), limits = c(min(ypos) - 0.6, -0.4), expand = c(0, 0)) +
  labs(x = "Ratio to this study", y = NULL) + th +
  theme(axis.text.y = element_text(hjust = 0, size = 6), axis.ticks.y = element_blank(), axis.line.y = element_blank())

# ----------------------------------------------------------------------------- legend row, drawn in mm
text_mm <- function(x) {                              # width of 6-pt text, from the font metrics of the PNG device
  ragg::agg_png(tempfile(fileext = ".png"), width = 10, height = 10, units = "cm", res = 300)
  on.exit(grDevices::dev.off())
  vapply(x, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = grid::gpar(fontsize = 6,
         fontfamily = FONT))), "mm", valueOnly = TRUE), 0)
}
legend_row <- function(items, width, gap = 5) {      # items: line (col, lwd, lty) or point (shape, col, fill, size)
  out <- list(); x <- 0
  for (it in items) {
    w <- if (it$type == "line") 5 else 3; xm <- x + w / 2
    if (it$type == "line") out <- c(out, annotate("segment", x = x, xend = x + w, y = 0.5, yend = 0.5, colour = it$col, linewidth = it$lwd))
    if (it$type == "point") for (p in it$pt) out <- c(out, annotate("point", x = xm + p$dx, y = 0.5, shape = p$shape, colour = p$col,
                                                                    fill = p$fill, size = p$size, stroke = lw(0.8)))
    out <- c(out, annotate("text", x = x + w + 1, y = 0.5, label = it$label, hjust = 0, size = 6 * pt_mm, family = FONT))
    x <- x + w + 1 + text_mm(it$label) * 1.05 + gap
  }
  ggplot() + out + scale_x_continuous(limits = c(-(width - x) / 2, x + (width - x) / 2), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + coord_cartesian(clip = "off") + theme_void(base_family = FONT)
}
P <- function(shape, col, fill, size, dx = 0) list(shape = shape, col = col, fill = fill, size = size, dx = dx)
leg <- legend_row(list(
  list(type = "point", label = "This study", pt = list(P(21, OC, OC, 1.4))),
  list(type = "line", label = "its rolling mean", col = OC, lwd = lw(1.3)),
  list(type = "point", label = "Independent chronosequences and paired sites", pt = list(P(21, IND, "white", 1.4))),
  list(type = "point", label = "     Time series (Rothamsted, other sites)", pt = list(P(23, "black", "black", 1.2, 0), P(24, "black", "white", 1.0, 2.8))),
  list(type = "point", label = "            n = 1, 10, 100", pt = list(P(21, "black", "white", n_size(1), 0), P(21, "black", "white", n_size(10), 2.2),
                                                                     P(21, "black", "white", n_size(100), 5)))),
  width = 180)

pdf_dev <- function(...) grDevices::cairo_pdf(..., symbolfamily = grDevices::cairoSymbolFont(FONT))   # plotmath in Arial
save_fig <- function(p, stem, w, h) {
  ggsave(paste0(stem, ".png"), p, width = w, height = h, units = "mm", dpi = 600, device = ragg::agg_png)
  try(ggsave(paste0(stem, ".pdf"), p, width = w, height = h, units = "mm", device = pdf_dev), silent = TRUE)
  if (!file.exists(paste0(stem, ".pdf"))) {   # cairo_pdf needs XQuartz on macOS; the SVG is the vector version then
    message("PDF not written; writing SVG")
    ggsave(paste0(stem, ".svg"), p, width = w, height = h, units = "mm", device = svglite::svglite)
  }
}

# ----------------------------------------------------------------------------- figure
fig <- (pa | pb | pc | pd) / leg + plot_layout(widths = c(1.05, 1, 1, 0.5), heights = c(1, 0.06)) &
  plot_annotation(tag_levels = list(c("a", "b", "c", "d", ""))) & theme(text = element_text(family = FONT))
stem <- file.path(out_dir, "Supplementary Figure independent data")
save_fig(fig, stem, 180, 55)

# ----------------------------------------------------------------------------- legend text with the numbers
n_of <- function(s, r = c("forest", "open")) { d <- pts[pts$set == s & pts$tr %in% r, ]; c(nrow(d), length(unique(d$study))) }
rt <- function(r, k) { x <- rat[rat$tr == r, ][k, ]; sprintf("%s (95%% interval %s–%s)", f2(x$ratio), f2(x$lo), f2(x$hi)) }
no <- n_of("This study"); ni <- n_of("Independent"); nt <- n_of("Time series")
tr_name <- c(forest = "cropland to forest", open = "cropland to open vegetation")
ts_rt <- paste(sapply(names(ts_ok)[ts_ok], function(r) paste(tr_name[[r]], rt(r, 2))), collapse = " and ")
ts_out <- paste(sprintf("%s (%d studies)", tr_name[!ts_ok], ts_studies[!ts_ok]), collapse = " and ")
legend <- paste0(
  "Extended Data Fig. 1 | Soil organic carbon in this study's data, in independent chronosequences and in time series. ",
  "Cropland restored to natural vegetation, layers within 0–30 cm. a, SOC at restored sites relative to their ",
  "agricultural reference in this study's paired comparisons (orange points, ", big(no[1]), " records from ", no[2],
  " studies; line, rolling mean of ", window_size, " records over ", big(nboot), " bootstrap resamples, as in Fig. 1B) ",
  "and in chronosequences and paired sites of the GSOCS-LULCC v2.2 compilation (ref.) that are not in our database (grey ",
  "circles, ", ni[1], " layers from ", ni[2], " studies), and SOC relative to the first sampling in its time series, in ",
  "which the same plot was sampled again (black symbols, ", length(unique(tsr$plot_id)), " plots from ", nt[2], " studies; ",
  "lines join the samplings of one plot). The Rothamsted time series are the wildernesses, arable land abandoned in 1881 ",
  "and 1883 that became woodland (ref.), and arable land converted to grassland (ref.), sampled at 0–23 cm. Values ",
  "outside the axis range are drawn at its limit. b, c, Geometric means of the data of a by age class (",
  paste(CLS, collapse = ", "), " yr) for cropland restored to forest (b) and to open vegetation (c; natural grassland in GSOCS-LULCC); symbol ",
  "area increases with the logarithm of the number of layers; bars, 95% intervals from ", big(NB), " resamples of studies ",
  "(none where a class has one study), clipped at the axis limits. d, Ratios to this study's data of the means of b and c, ",
  "averaged over the age classes both have (geometric mean), with 95% intervals from ", big(NB), " resamples of studies: ",
  "SOC relative to the agricultural reference in the independent chronosequences (circles; cropland to forest ",
  rt("forest", 1), ", cropland to open vegetation ", rt("open", 1), "), and SOC relative to the first sampling in the time ",
  "series (diamonds; ", ts_rt, "), each divided by SOC relative to the agricultural ",
  "reference in this study's data, which come from chronosequences and paired sites. Time series enter b-d only for ",
  "transitions with at least ", MIN_TS, " studies", if (any(!ts_ok)) paste0("; those of ", ts_out, " are shown in a only"), ". ",
  "The time-series intervals are approximate: ", sum(ts_studies[ts_ok]), " studies contribute, and replicates in which an ",
  "age class has no time series are omitted.")
writeLines(legend, paste0(stem, " legend.txt"))
message("Wrote ", stem, " with its legend")
