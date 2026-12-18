# Panels a and b of Extended Data Fig. 6: coverage of the field data by time since restoration (a) and by the bottom
# depth of the deepest soil layer of each study included in the analysis (b). Data only: no model is fitted.
# Run from the repository root (08_ed_fig_dataset.R runs it with the same arguments):
#   Rscript scripts/08_supp_fig_data_coverage.R ./data_inputs/c_dat_analysis_ready.csv ./figures [model|all]
#   model (default): the rows of the model (03_bayes_analysis.R drops rows without Aban_c_dens_av, Ctrl_c_dens_av,
#     clay, nitrogen or irrigation). all: all rows of the file; outputs then carry the suffix "_all".
#   The key-number table and the row-mapping table always report both row sets.
# One row is one paired comparison: one depth layer of a restored site compared with the same layer at its
# agricultural reference site.
#
# How each row was assigned (columns set in 01_soc_data_preparation.R, sections 10a and 13):
#   former land use  lu_start  "C" cropland (Ctrl_LUC "C"); "P" pasture (Ctrl_LUC "P", plus Ctrl_LUC "P/C", pasture
#                              or cropland)
#   restored cover   lu_end    "F" forest (Aban_LUC "F"); "O" open vegetation (Aban_LUC "G" grassland or "S" shrubland).
#                              Rows with Aban_LUC "?" were assigned in data preparation from missing_lu_end.csv by
#                              title; lu_end is used as it is
#   management       MGMT      "N" natural regrowth (MGMT_raw "N", plus "?", uncertain, which the model assigns to
#                              natural); "A" active restoration (MGMT_raw "A", plus "N+A", natural regrowth with assisted
#                              planting). Grazed sites ("G") were removed in data preparation
#   The script stops if lu_start, lu_end or MGMT disagree with these rules applied to Ctrl_LUC, Aban_LUC and MGMT_raw.
# Study = publication, identified by its title (Title; for rows without a title, the full citation in Authors),
#   compared after removing case and punctuation. URL is not used; URL-based counts are written to the key-number
#   table for comparison.
# Profile = Profile_ID (the depth layers of one sampled profile; 01_soc_data_preparation.R, section 7). Profile_ID is
#   missing for rows without a title; for these the profile is the citation, coordinates, LUC and AGE1.
#   Sensitivity: the key-number table also groups profiles by study, coord_id, AGE, LUC and MGMT_raw.
# Age classes include their upper limit, (0,10], (10,20], ..., (90,100], and one open class >100 years (101-200 years),
#   so that "older than 50 years" means AGE > 50. The open class is drawn after a break in the x axis, centred at 117 on
#   the plotting scale and labelled ">100"; the number above it is its count (natural regrowth + active restoration).
# Depth classes use the bottom (depth2) of the deepest layer of a study's profiles within a transition: <=30, 31-49,
#   50-99 and >=100 cm (no depth2 value lies between 30 and 31 cm or between 45 and 50 cm), so a study sampled to 0-30 cm
#   is in <=30 cm and the 50 and 100 cm thresholds are class limits ("at least 50 cm" = 50-99 plus >=100). A study with
#   several transitions is counted once in each. Layers that a study sampled but that are not in the analysis file are
#   not counted (one known case: the Eucalyptus plantation study in Hawaii has 30-45 cm layers in the raw database only).

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
a <- if (exists("script_args")) script_args else commandArgs(TRUE)   # script_args: set by 08_ed_fig_dataset.R
f <- if (length(a) >= 1) a[1] else "./data_inputs/c_dat_analysis_ready.csv"
out <- if (length(a) >= 2) a[2] else "./figures"; rows_used <- if (length(a) > 2) a[3] else "model"
stopifnot(rows_used %in% c("model", "all"))
stem <- file.path(out, paste0("Supplementary Figure data coverage", if (rows_used == "all") "_all" else ""))
raw <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
message(nrow(raw), " rows in ", f)

# ---- transition, management, study and profile of each row -------------------------------------------------------
TR <- c("C F" = "Cropland to forest", "C O" = "Cropland to open vegetation",
        "P F" = "Pasture to forest", "P O" = "Pasture to open vegetation")
MG <- c(N = "Natural regrowth", A = "Active restoration")
norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
prep <- function(d) {
  exp_start <- unname(c(C = "C", P = "P", "P/C" = "P")[d$Ctrl_LUC])
  exp_end <- ifelse(d$Aban_LUC == "?", d$lu_end, unname(c(F = "F", G = "O", S = "O")[d$Aban_LUC]))
  exp_mg <- unname(c(N = "N", "?" = "N", A = "A", "N+A" = "A")[d$MGMT_raw])
  stopifnot(identical(exp_start, d$lu_start), identical(exp_end, d$lu_end), identical(exp_mg, d$MGMT))
  d$transition <- factor(TR[paste(d$lu_start, d$lu_end)], levels = TR)
  d$management <- factor(MG[d$MGMT], levels = MG)
  stopifnot(!anyNA(d$transition), !anyNA(d$management), !anyNA(d$AGE), !anyNA(d$depth2))
  d$study <- ifelse(is.na(d$Title), paste0("citation:", norm(d$Authors)), norm(d$Title))
  d$profile <- ifelse(is.na(d$Profile_ID), paste("np", d$study, d$LAT, d$LONG, d$LUC, d$AGE1), paste("id", d$Profile_ID))
  d$profile_alt <- paste(d$study, d$coord_id, d$AGE, d$LUC, d$MGMT_raw)
  d
}
in_model <- with(raw, !(is.na(Aban_c_dens_av) | is.na(Ctrl_c_dens_av) | is.na(clay) | is.na(nitrogen) |
                        is.na(irrigation)))
message(sum(!in_model), " row(s) without carbon density or covariates, left out of the model as in 03_bayes_analysis.R")
sets <- list(model = prep(raw[in_model, ]), all = prep(raw))
d <- sets[[rows_used]]
N <- nrow(d)
rows_note <- sprintf("%s rows (%s)", rows_used, format(N, big.mark = ","))

map_of <- function(x) aggregate(list(n = rep(1L, nrow(x))),
  list(LUC = x$LUC, Ctrl_LUC = x$Ctrl_LUC, Aban_LUC = x$Aban_LUC, lu_start = x$lu_start, lu_end = x$lu_end,
       MGMT_raw = x$MGMT_raw, MGMT = x$MGMT, transition = x$transition, management = x$management), length)
mapping <- merge(map_of(sets$all), map_of(sets$model), by = c("LUC", "Ctrl_LUC", "Aban_LUC", "lu_start", "lu_end",
                 "MGMT_raw", "MGMT", "transition", "management"), all.x = TRUE, suffixes = c("_all", "_model"))
names(mapping)[names(mapping) == "n_all"] <- "n_comparisons_all"
names(mapping)[names(mapping) == "n_model"] <- "n_comparisons_model"
mapping$n_comparisons_model[is.na(mapping$n_comparisons_model)] <- 0L
mapping <- mapping[order(mapping$transition, mapping$management, -mapping$n_comparisons_all),
                   c(1:9, match(c("n_comparisons_model", "n_comparisons_all"), names(mapping)))]

# ---- panel A: paired comparisons by 10-year age class --------------------------------------------------------------
lo <- seq(0, 100, 10)
age_lab <- c(paste0(lo[-11], "-", lo[-1]), ">100")
X_OPEN <- 117                                             # plotting position of the open class (>100 years)
age_class <- function(x) factor(age_lab[cut(x, c(lo, Inf), right = TRUE, include.lowest = TRUE, labels = FALSE)],
                                levels = age_lab)
d$age_class <- age_class(d$AGE)
A <- expand.grid(age_class = factor(age_lab, levels = age_lab), management = factor(MG, levels = MG),
                 transition = factor(TR, levels = TR))
key_a <- function(x) paste(x$transition, x$management, x$age_class)
A$n_comparisons <- as.integer(table(key_a(d))[key_a(A)]); A$n_comparisons[is.na(A$n_comparisons)] <- 0L
A$n_studies <- sapply(key_a(A), function(k) length(unique(d$study[key_a(d) == k])))
A$x <- c(seq(5, 95, 10), X_OPEN)[as.integer(A$age_class)]
A$class_total <- ave(A$n_comparisons, A$transition, A$age_class, FUN = sum)   # natural + active in the class
A_open <- unique(A[A$age_class == ">100", c("transition", "x", "class_total")])

# ---- panel B: studies by the deepest layer of their profiles, per transition -----------------------------------------
dep_lab <- c("≤30", "31–49", "50–99", "≥100")
dep_rule <- c("depth2 <= 30", "30 < depth2 < 50", "50 <= depth2 < 100", "depth2 >= 100")
if (any(d$depth2 > 30 & d$depth2 < 31)) warning("depth2 values between 30 and 31 cm fall in class 31-49")
dep_class <- function(z) factor(dep_lab[ifelse(z <= 30, 1, ifelse(z < 50, 2, ifelse(z < 100, 3, 4)))], levels = dep_lab)
g <- paste(d$study, d$transition)
st_tr <- d[!duplicated(g), c("study", "transition")]
k <- paste(st_tr$study, st_tr$transition)
st_tr$max_depth <- as.numeric(tapply(d$depth2, g, max)[k])
st_tr$n_comparisons <- as.integer(table(g)[k])
st_tr$depth_class <- dep_class(st_tr$max_depth)
B <- expand.grid(depth_class = factor(dep_lab, levels = dep_lab), transition = factor(TR, levels = TR))
key_b <- function(x) paste(x$transition, x$depth_class)
B$n_studies <- as.integer(table(key_b(st_tr))[key_b(B)]); B$n_studies[is.na(B$n_studies)] <- 0L
B$n_comparisons <- sapply(key_b(B), function(k) sum(st_tr$n_comparisons[key_b(st_tr) == k]))

# ---- key numbers, for the model rows and for all rows -------------------------------------------------------------
key_numbers <- function(d) {
  d$profile_max <- ave(d$depth2, d$profile, FUN = max)
  d$profile_alt_max <- ave(d$depth2, d$profile_alt, FUN = max)
  d$study_max <- ave(d$depth2, d$study, FUN = max)
  kn <- list()
  add <- function(metric, x, definition) kn[[length(kn) + 1]] <<- data.frame(metric = metric,
    n_comparisons = sum(x), percent = round(100 * mean(x), 2), n_studies_by_title = length(unique(d$study[x])),
    n_studies_by_url = length(unique(d$URL[x])), n_profiles = length(unique(d$profile[x])), definition = definition)
  add("all paired comparisons", rep(TRUE, nrow(d)), "rows of the analysis file")
  add("younger than 70 years", d$AGE < 70, "AGE < 70")
  add("70 years or younger", d$AGE <= 70, "AGE <= 70 (left of the 70-year line in panel A)")
  add("older than 50 years", d$AGE > 50, "AGE > 50")
  add("older than 100 years", d$AGE > 100, "AGE > 100 (the >100 class in panel A)")
  for (thr in c(100, 60, 50)) {
    add(paste0("in profiles sampled to at least ", thr, " cm"), d$profile_max >= thr,
        paste0("all layers of profiles (Profile_ID) whose deepest layer bottom (depth2) is >= ", thr, " cm"))
    add(paste0("in profiles sampled to at least ", thr, " cm, alternative profile definition"), d$profile_alt_max >= thr,
        paste0("as above, profiles grouped by study, coord_id, AGE, LUC and MGMT_raw instead of Profile_ID"))
    add(paste0("layers reaching at least ", thr, " cm"), d$depth2 >= thr,
        paste0("layers with bottom depth2 >= ", thr, " cm"))
    add(paste0("in studies with a profile sampled to at least ", thr, " cm"), d$study_max >= thr,
        paste0("all layers of studies whose deepest layer bottom is >= ", thr, " cm"))
  }
  st_all <- tapply(d$depth2, d$study, max)               # deepest layer of each study, transitions pooled
  for (j in seq_along(dep_lab)) add(paste0("in studies whose deepest layer is ", dep_lab[j], " cm (all transitions)"),
    d$study %in% names(st_all)[dep_class(st_all) == dep_lab[j]], paste0("all layers of studies with ", dep_rule[j]))
  for (tr in TR) add(paste0(tr, ", older than 100 years"), d$transition == tr & d$AGE > 100,
                     "AGE > 100, within transition")
  for (tr in TR) add(paste0(tr, ", in profiles sampled to at least 100 cm"), d$transition == tr & d$profile_max >= 100,
                     "within transition")
  for (tr in TR) for (mg in MG) add(paste0(tr, ", ", tolower(mg)), d$transition == tr & d$management == mg,
                                    "all comparisons of the transition and management")
  kn <- do.call(rbind, kn)
  rbind(kn, data.frame(metric = c("median time since restoration (years)", "maximum time since restoration (years)",
                                  "sites (unique coord_id)"),
    n_comparisons = c(median(d$AGE), max(d$AGE), length(unique(d$coord_id))), percent = NA,
    n_studies_by_title = NA, n_studies_by_url = NA, n_profiles = NA,
    definition = c("AGE (value, not a count)", "AGE (value, not a count)", "coord_id (count of sites)")))
}
k_mod <- key_numbers(sets$model); k_all <- key_numbers(sets$all)
stopifnot(identical(k_mod$metric, k_all$metric))
num <- c("n_comparisons", "percent", "n_studies_by_title", "n_studies_by_url", "n_profiles")
kn <- cbind(k_mod["metric"], setNames(k_mod[num], paste0("model_", num)), setNames(k_all[num], paste0("all_", num)),
            k_mod["definition"])

# ---- figure --------------------------------------------------------------------------------------------------------
NAT <- "#66a61e"; ACT <- "#e6ab02"
LW <- 7 / 22                                              # axis line width of theme_classic(base_size = 7)
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(plot.title = element_text(size = 7.5, hjust = 0.5), plot.tag = element_text(face = "bold", size = 9),
        axis.text = element_text(colour = "black"), legend.title = element_blank(), legend.background = element_blank(),
        legend.key.width = unit(2.8, "mm"), legend.key.height = unit(2.8, "mm"), legend.text = element_text(size = 6),
        strip.background = element_blank(), strip.text = element_text(size = 7), panel.spacing.x = unit(4, "mm"))

y_max <- max(A$class_total)
hb <- 0.025 * y_max * 1.05                                # half-height of the axis-break marks (under 1 mm)
x_lab <- c("0", rep("", 4), "50", "", "70", "", "", "100", ">100")
pa <- ggplot(A, aes(x, n_comparisons, fill = management)) +
  geom_col(width = 10, position = position_stack(reverse = TRUE), colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = c(50, 70, 100), linewidth = 0.25, linetype = "dashed", colour = "grey30") +
  geom_text(data = A_open, aes(x, class_total, label = class_total), inherit.aes = FALSE,
            vjust = -0.5, size = 1.9, colour = "grey30") +
  annotate("segment", x = c(0, 108.5), xend = c(106.5, 122), y = 0, yend = 0, linewidth = LW) +      # broken x axis
  annotate("segment", x = c(105.8, 107.8), xend = c(107.2, 109.2), y = -hb, yend = hb, linewidth = LW) +
  facet_wrap(~ transition, nrow = 1) +
  scale_fill_manual(values = setNames(c(NAT, ACT), MG)) +
  scale_x_continuous(breaks = c(lo, X_OPEN), labels = x_lab, expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  coord_cartesian(xlim = c(0, 122), ylim = c(0, y_max), clip = "off") +
  labs(x = "Time since restoration (years)", y = "Number of paired comparisons") +
  th + theme(axis.line.x = element_blank(), legend.position = "top", legend.justification = "right",
             legend.margin = margin(0, 0, -2, 0))

pb <- ggplot(B, aes(depth_class, n_studies)) +
  geom_col(width = 0.7, fill = "grey55") +
  geom_text(aes(label = n_studies), vjust = -0.5, size = 1.9, colour = "grey30") +
  facet_wrap(~ transition, nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Bottom depth of the deepest layer (cm)", y = "Number of studies") + th

p <- (pa / pb) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "A")
ggsave(paste0(stem, ".pdf"), p, width = 180, height = 105, units = "mm", device = cairo_pdf)
ggsave(paste0(stem, ".png"), p, width = 180, height = 105, units = "mm", dpi = 300, device = ragg::agg_png)

# ---- tables --------------------------------------------------------------------------------------------------------
lower <- lo[as.integer(A$age_class)]
plotted <- rbind(
  data.frame(panel = "A", transition = A$transition, management = A$management, class = A$age_class,
             class_definition = ifelse(A$age_class == ">100", "AGE > 100 (101-200 years)",
                                       paste(lower, "< AGE <=", lower + 10)),
             class_unit = "years", plotted_quantity = "paired comparisons", plotted_value = A$n_comparisons,
             n_comparisons = A$n_comparisons, n_studies = A$n_studies,
             number_printed_above_bar = ifelse(A$age_class == ">100", A$class_total, NA), rows = rows_note),
  data.frame(panel = "B", transition = B$transition, management = "all", class = B$depth_class,
             class_definition = paste0("deepest layer of the study's profiles in this transition: ",
                                       dep_rule[as.integer(B$depth_class)]),
             class_unit = "cm", plotted_quantity = "studies", plotted_value = B$n_studies,
             n_comparisons = B$n_comparisons, n_studies = B$n_studies, number_printed_above_bar = B$n_studies,
             rows = rows_note))
plotted$class_definition[plotted$panel == "A" & plotted$class == "0-10"] <- "0 <= AGE <= 10"
write.csv(plotted, paste0(stem, "_plotted_numbers.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(kn, paste0(stem, "_key_numbers.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(mapping, paste0(stem, "_row_mapping.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---- console summary, for the caption -------------------------------------------------------------------------------
st_all <- tapply(d$depth2, d$study, max)
cat("figure rows:", rows_note, "| rows", N, "| studies by title", length(st_all), "| unique URL", length(unique(d$URL)),
    "| sites", length(unique(d$coord_id)), "\n")
print(table(dep_class(st_all)))
print(kn[, 1:7], row.names = FALSE)
print(aggregate(n_comparisons ~ transition + management, A, sum))
print(A_open, row.names = FALSE)
