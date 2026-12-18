# =============================================================================
# 07_sensitivity_analyses.R
# =============================================================================
# Sensitivity analyses and region-block cross-validation for the primary model
# of 03_bayes_analysis.R.
#
# Each sensitivity run refits the primary model with one change:
#   se         observation precision includes each record's reported sampling
#              variance (from its SE or SD)
#   m_weak     weakly informative prior on the curve shape exponent
#   m_fixed    shape exponent fixed at 1 (exponential approach to C_max)
#   max_lu     C_max offsets by starting land use and by end land cover
#   bd_noage   restored-site bulk density gap-filled without stand age
#   design     records with fewer than 3 replicates on either side, or with an
#              age range rather than a single age, excluded
#   pooled     active and passive restoration pooled within each transition
#   no_gridded priors from gridded products (Sanderman et al., SoilGrids) replaced
#              by weak priors (the weak-prior fit of 03, Section 6)
# For each run the script reports global SOC gains for the land-sparing
# scenarios at 50, 100 and 200 years (0-100 cm, mean level over sites and
# studies), the SOC debt (as in 06: the stock after 100 years of natural regrowth,
# averaged over cropland and pasture starts, minus the agricultural stock, over
# HYDE 2010 cropland and pasture) and the active-minus-passive contrasts, next
# to the primary model.
#
# The region-block cross-validation refits the primary model with all
# studies of one region held out, for six regions, and scores the held-out
# log ratios of restored to reference SOC.
#
# The small-study and reporting tests relate the residuals of the primary model
# to the precision, size and reporting of each record and to publication year.
#
# Inputs: everything 03 produces (sourced below; its fits load from cache),
# and the scenario fractions and gridded covariates written by 05 and 06.
# Outputs:
#   ./figures/table_sensitivity_analyses.csv
#   ./figures/table_block_cv.csv
#   ./figures/cv_by_age.png, .pdf
#   ./figures/model_checks.png, .pdf
#   ./figures/table_publication_bias.csv
#   ./data_output/bayes_output_<run>.RData   (cached fits)
# =============================================================================


# =============================================================================
# SECTION 1 — SETUP
# =============================================================================
# Sourcing 03 provides c_dat, sc_df, jags_data, build_jags_data(),
# make_inits(), drop_sparse_types(), variables_to_sample, the MCMC settings,
# the primary posterior (mod_samp) and post_pred_perc_change().

source("./scripts/03_bayes_analysis.R")
ipak(c("rjags", "lme4", "parallel", "terra"))

# Set refit_sens <- TRUE to refit the runs below even if cached files exist
refit_sens <- FALSE
n_cores    <- n_chains   # chains are run in parallel, one per core

dir.create("./data_output", showWarnings = FALSE)


# =============================================================================
# SECTION 2 — MODEL AND DATA VARIANTS
# =============================================================================
# Model variants are written from the primary model text by exact text
# substitution, so they differ from it only where stated.

model_primary <- paste(readLines("./scripts/bayes_script.txt"), collapse = "\n")

write_model_variant <- function(name, from, to) {
  txt <- model_primary
  for (k in seq_along(from)) {
    stopifnot(grepl(from[k], txt, fixed = TRUE))
    txt <- sub(from[k], to[k], txt, fixed = TRUE)
  }
  f <- sprintf("./scripts/bayes_script_%s.txt", name)
  writeLines(txt, f)
  f
}

# Observation precision with each record's sampling variance added
model_se <- write_model_variant("se",
  c("c_init_tau[init_lu_for_tau[i]])", "c_final_tau[final_lu_for_tau[i]])"),
  c("1 / (pow(c_init_sd[init_lu_for_tau[i]], 2) + init_se2[i]))",
    "1 / (pow(c_final_sd[final_lu_for_tau[i]], 2) + final_se2[i]))"))

# Curve shape exponent: weak prior, or fixed at exp(0) = 1
model_m_weak  <- write_model_variant("m_weak",  "m_val[i] ~ dnorm(1.1, 5)", "m_val[i] ~ dnorm(0, 0.25)")
model_m_fixed <- write_model_variant("m_fixed", "m_val[i] ~ dnorm(1.1, 5)", "m_val[i] <- 0")

# C_max offsets for pasture start and open end (cropland and forest are the
# reference levels)
model_max_lu <- write_model_variant("max_lu",
  c("      u[final_coord[i]] +\n      v_study[final_title[i]]",
    "  beta_max_mat       ~ dnorm(prior_max_mat,       prior_tau_max_mat)\n"),
  c("      u[final_coord[i]] +\n      v_study[final_title[i]] +\n      beta_max_lu_start[final_lu_start[i]] +\n      beta_max_lu_end[final_lu_end[i]]",
    paste0("  beta_max_mat       ~ dnorm(prior_max_mat,       prior_tau_max_mat)\n",
           "  beta_max_lu_start[1] <- 0\n  beta_max_lu_start[2] ~ dnorm(0, 1)\n",
           "  beta_max_lu_end[1] <- 0\n  beta_max_lu_end[2] ~ dnorm(0, 1)\n")))

# Sampling variance of each record on the log scale (squared coefficient of
# variation of the stock), aligned with c_init_obs and c_final_obs by the same
# reshaping as build_jags_data(); records without SE or SD take the median.
record_se2 <- function(dat) {
  cv2 <- function(stock, se, sd, n) {
    n  <- suppressWarnings(as.numeric(n))
    se <- ifelse(!is.na(se) & se > 0, se, ifelse(!is.na(sd) & sd > 0 & !is.na(n) & n > 0, sd / sqrt(n), NA))
    cv <- se / stock
    cv[!is.finite(cv) | cv <= 0] <- NA
    cv^2
  }
  fill_med <- function(x) { x[is.na(x)] <- median(x, na.rm = TRUE); x }
  dat$init_id <- dat %>% dplyr::select(coord_id, depth_avg, Authors, Year, lu_start) %>%
    apply(1, function(x) paste(x, collapse = "")) %>% as.factor() %>% as.numeric()
  dat$final_id <- dat %>% dplyr::select(coord_id, depth_avg, Authors, Year, lu_start, AGE, lu_end, MGMT) %>%
    apply(1, function(x) paste(x, collapse = "")) %>% as.factor() %>% as.numeric()
  dat <- dat %>% mutate(title_id = as.numeric(as.factor(coalesce(Title, Authors))))
  dat <- dat[order(dat$final_id), ]
  # Rows repeating a whole comparison (same reference and restored values) are separate plots
  # with equal values; pair_copy keeps them apart
  dat <- dat %>% group_by(final_id, across(starts_with("Ctrl")), across(starts_with("Aban"))) %>%
    mutate(pair_copy = row_number()) %>% ungroup() %>% as.data.frame()
  i_dat <- dat %>% dplyr::select(-starts_with("Aban"), -contains("accrual"), -contains("Perc_change"),
                                 -contains("Cum_Aban"), -starts_with("SE"), -starts_with("SD"),
                                 -obs, -starts_with("AGE"), -final_id)
  i_dat <- i_dat[!duplicated(i_dat %>% dplyr::select(init_id, starts_with("Ctrl"))), ]   # one row per measurement, as 03
  f_dat <- dat %>% dplyr::select(-starts_with("Ctrl"), -contains("accrual"), -contains("Perc_change"),
                                 -contains("Cum_Ctrl"), -starts_with("SE"), -starts_with("SD"), -obs)
  f_dat <- f_dat[!duplicated(f_dat %>% dplyr::select(final_id, starts_with("Aban"), pair_copy)), ]
  list(init_se2  = fill_med(cv2(i_dat$Ctrl_stock_computed, i_dat$Ctrl_stock_computed_SE,
                                i_dat$Ctrl_stock_computed_SD, i_dat$Ctrl_sample.n.)),
       final_se2 = fill_med(cv2(f_dat$Aban_stock_computed, f_dat$Aban_stock_computed_SE,
                                f_dat$Aban_stock_computed_SD, f_dat$Aban_sample.n.)))
}

# Restored-site bulk density gap-filled without stand age: the bulk density
# model of 01 (observed BD ~ SoilGrids BD + log age + (1 | study)) refitted
# without the age term, used to rescale carbon density for the records whose
# restored BD was gap-filled and whose stock was computed from concentration.
data_bd_noage <- function(dat) {
  fit_rows <- !dat$Aban_BD_problematic %in% TRUE & !is.na(dat$Aban_BD_raw) & !is.na(dat$bd_SG)
  md <- dat[fit_rows, ] %>% mutate(Title = factor(Title))
  m_noage <- lmer(Aban_BD_raw ~ bd_SG + (1 | Title), data = md, REML = FALSE)
  bd_noage <- predict(m_noage, newdata = dat %>% mutate(Title = factor(Title)),
                      re.form = NA, allow.new.levels = TRUE)
  stock_reported <- !is.na(suppressWarnings(as.numeric(dat$Aban_stock))) &
    abs(dat$Aban_stock_computed - suppressWarnings(as.numeric(dat$Aban_stock))) < 1e-8
  filled <- dat$Aban_BD_source == "model_soilgrids_climate" & !stock_reported
  dat$Aban_c_dens_av <- dat$Aban_c_dens_av * ifelse(filled, bd_noage / dat$Aban_BD, 1)
  dat
}

# Design criteria: at least 3 replicates on each side (where reported) and a
# single stand age
data_design <- function(dat) {
  n_a <- suppressWarnings(as.numeric(dat$Aban_sample.n.))
  n_c <- suppressWarnings(as.numeric(dat$Ctrl_sample.n.))
  unreplicated <- (!is.na(n_a) & n_a < 3) | (!is.na(n_c) & n_c < 3)
  age_range    <- !is.na(dat$AGE2) & !is.na(dat$AGE1) & dat$AGE2 != dat$AGE1
  dat[!unreplicated & !age_range, ] %>% drop_sparse_types()
}

# Active and passive restoration pooled: four types (C F, C O, P F, P O)
data_pooled <- function(dat) dat %>% mutate(MGMT = "N")

# Reference filter: references out of cultivation for at most max_years when sampled (the primary
# data allow 5), from the unfiltered table written by 01 with MAX_YEARS_OUT=Inf
data_ref_years <- function(max_years) {
  read.csv("./data_inputs/c_dat_analysis_ready_refInf.csv", stringsAsFactors = FALSE) %>%
    filter(!is.na(Aban_c_dens_av), !is.na(Ctrl_c_dens_av), !is.na(clay), !is.na(nitrogen), !is.na(irrigation)) %>%
    filter(!ref_not_cultivated | ref_years_out_of_cultivation <= max_years) %>% drop_sparse_types()
}

# A run without some transition types indexes the rest 1, 2, ...; renumber them
# as the primary model's types, which the scenario totals and contrasts use
# (the pooled types C F N, ..., P O N become 2, 4, 6, 8)
as_primary_types <- function(samp, dat) {
  v <- coda::varnames(samp)
  i <- grep("^(beta_r_intercept|m_val)\\[\\d+\\]$", v)
  v[i] <- sprintf("%s[%d]", sub("\\[.*", "", v[i]),
                  match(type_labels(dat)[as.integer(sub(".*\\[(\\d+)\\]", "\\1", v[i]))], type_labels(c_dat)))
  coda::varnames(samp) <- v
  samp
}


# =============================================================================
# SECTION 3 — FITTING
# =============================================================================
# Each run has 3 chains, fitted and checked as the primary (fit_chains() in 03).
# max_rhat() reports convergence of the C_max, shape and SD parameters.

check_params <- "^(beta_max_|m_val|c_init_sd|c_final_sd|site_sd|study_sd)"
max_rhat <- function(ch) {
  ch <- lapply(ch, as.matrix)
  keep <- grepl(check_params, colnames(ch[[1]])) & apply(ch[[1]], 2, sd) > 0
  max(gelman.diag(mcmc.list(lapply(ch, function(x) mcmc(x[, keep]))), autoburnin = FALSE,
                  multivariate = FALSE)$psrf[, 1], na.rm = TRUE)
}

fit_model <- function(model_file, jd, inits_drop = character(0), monitor = variables_to_sample)
  fit_chains(model_file, jd, n = 3, monitor = monitor, inits_drop = inits_drop)

run_variant <- function(name, dat, model_file = "./scripts/bayes_script.txt",
                        jd_extra = function(jd) list(), inits_drop = character(0),
                        monitor = variables_to_sample) {
  outfile <- sprintf("./data_output/bayes_output_%s.RData", name)
  if (!refit_sens && file.exists(outfile)) {
    message("Loading cached sensitivity run ", name, " from ", outfile)
    load(outfile)
    return(as_primary_types(samp, dat))
  }
  message("\n-- Sensitivity run: ", name, " (", nrow(dat), " rows) --")
  jd <- build_jags_data(dat)
  jd <- c(jd, jd_extra(jd))
  samp <- fit_model(model_file, jd, inits_drop, monitor)
  save(samp, jd, file = outfile)
  as_primary_types(samp, dat)
}

# Land-cover index of the restored record (1 forest, 2 open) from the transition
# type, whose levels are ordered C F A, C F N, C O A, C O N, P F A, ...
lu_end_index <- function(jd) list(final_lu_end = ifelse(jd$final_type %in% c(1, 2, 5, 6), 1, 2))

sens_samp <- list(
  se       = run_variant("se", c_dat, model_se, jd_extra = function(jd) record_se2(c_dat)),
  m_weak   = run_variant("m_weak", c_dat, model_m_weak),
  m_fixed  = run_variant("m_fixed", c_dat, model_m_fixed, inits_drop = "m_val"),
  max_lu   = run_variant("max_lu", c_dat, model_max_lu, jd_extra = lu_end_index,
                         monitor = c(variables_to_sample, "beta_max_lu_start", "beta_max_lu_end")),
  bd_noage = run_variant("bd_noage", data_bd_noage(c_dat)),
  design   = run_variant("design", data_design(c_dat)),
  pooled   = run_variant("pooled", data_pooled(c_dat)),
  ref0     = run_variant("ref0", data_ref_years(0)),
  ref2     = run_variant("ref2", data_ref_years(2)),
  refInf   = run_variant("refInf", data_ref_years(Inf)),
  no_gridded = mod_samp_wp
)


# =============================================================================
# SECTION 4 — GLOBAL SOC GAINS
# =============================================================================
# Scenario totals as in 06 (both sparing = cropland sparing + pasture
# sparing), computed per posterior draw directly on the 12.5 arcmin grid used
# by 05: SOC density is integrated over each SoilGrids interval to 100 cm
# (Gauss-Legendre in log depth), corrected for coarse fragments, and weighted
# by the scenario fractions and cell area. Restored stocks use the forest
# transition in forest-biome cells and the open transition elsewhere.
# Intercepts are the mean-level (_marg) nodes. Draws are those 06 uses.

sg_lo <- c(0.1, 5, 15, 30, 60); sg_hi <- c(5, 15, 30, 60, 100)
sg_iv <- c("0_5", "5_15", "15_30", "30_60", "60_100")

# fracs: cropland and pasture fractions (the sparing scenarios by default)
build_pixel_table <- function(fracs = NULL) {
  gee   <- "./data_inputs/raster/via_gee"
  cache <- "./data_inputs/raster/agg_cache"
  tmpl  <- rast("./data_output/uncertainty/contemporary/stock_map_1/stock_map_adj_init_crop_0_100.tif")
  if (is.null(fracs)) {
    crop_spar <- resample(rast(file.path(cache, "crop_sparing_frac_f10.tif")),
                          rast(file.path(cache, "abandon_frac_f10.tif")), method = "bilinear")
    past_spar <- rast("./data_inputs/raster/pasture_sparing_hotspot_frac_Hayek.tif")
    past_spar[is.na(past_spar)] <- 0
    past_spar <- resample(past_spar, crop_spar, method = "bilinear")
    fracs <- list(crop_sparing = crop_spar, pasture_sparing = past_spar)
  }
  area <- values(cellSize(tmpl, unit = "ha"))[, 1]
  W <- sapply(fracs, function(r)
    values(resample(r, tmpl, method = "bilinear"))[, 1] * area / 1e9)
  forest <- values(resample(rast(file.path(cache, "forest_mask_f10.tif")), tmpl, method = "near") >= 1)[, 1]
  keep <- which(rowSums(W > 0, na.rm = TRUE) > 0)
  v <- function(f) { x <- values(rast(file.path(gee, f)))[keep, 1]; x[!is.finite(x)] <- NA; x }
  list(W = W[keep, , drop = FALSE], forest = forest[keep] %in% TRUE,
       map = v("map_agg25.tif"), mat = v("mat_agg25.tif"), irrigation = v("irrigation_agg25.tif"),
       clay = sapply(sg_iv, function(i) v(sprintf("clay_%scm_mean_agg25.tif", i))),
       nitrogen = sapply(sg_iv, function(i) v(sprintf("nitrogen_%scm_mean_agg25.tif", i))),
       cfc = sapply(sg_iv, function(i) v(sprintf("cfc_%s_agg25.tif", i))))
}

gl_nodes <- function(k) {   # Gauss-Legendre nodes and weights on [-1, 1]
  i <- seq_len(k - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, k, k); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = rev(e$values), w = rev(2 * e$vectors[1, ]^2))
}

# Global gain (Pg C, 0-100 cm) for one posterior draw b (named vector).
# mean_start = TRUE uses the restored stock averaged over cropland and pasture starts (as 06's SOC debt)
global_gain <- function(b, pt, ages = c(50, 100, 200), k = 8, mean_start = FALSE) {
  p  <- function(nm) if (nm %in% names(b)) unname(b[[nm]]) else 0
  gl <- gl_nodes(k)
  zd <- function(x) (log(x) - sc_df["depth", "center"]) / sc_df["depth", "scale"]
  mp <- pt$map; mt <- pt$mat; n <- length(mp)
  stocks <- list()
  for (s in 1:2) {
    lu <- c("C", "P")[s]
    init <- matrix(0, n, 5)
    fin  <- setNames(lapply(c("FN", "ON"), function(.) setNames(lapply(ages, function(.) matrix(0, n, 5)), ages)), c("FN", "ON"))
    deep <- p(sprintf("beta_init_depth_deep[%d]", s)) + p("beta_init_depth_deep_mat") * mt + p("beta_init_depth_deep_map") * mp
    for (j in 1:5) {
      a <- log(sg_lo[j]); bb <- log(sg_hi[j])
      u <- (bb - a) / 2 * gl$x + (a + bb) / 2; wq <- (bb - a) / 2 * gl$w * exp(u); z <- zd(exp(u))
      i0 <- p(sprintf("beta_init_intercept_marg[%d]", s)) + p(sprintf("beta_init_clay[%d]", s)) * pt$clay[, j] +
        p(sprintf("beta_init_nitrogen[%d]", s)) * pt$nitrogen[, j] + p(sprintf("beta_init_map_mat[%d]", s)) * mp * mt +
        p(sprintf("beta_init_irrigation[%d]", s)) * pt$irrigation + p(sprintf("beta_init_map[%d]", s)) * mp +
        p(sprintf("beta_init_mat[%d]", s)) * mt
      I <- exp(outer(i0, rep(1, k)) + outer(rep(1, n), p(sprintf("beta_init_depth[%d]", s)) * z) +
                 outer(deep, pmax(0, z - zd(30))))
      init[, j] <- I %*% wq
      r0 <- p(sprintf("beta_r_clay[%d]", s)) * pt$clay[, j] + p(sprintf("beta_r_nitrogen[%d]", s)) * pt$nitrogen[, j] +
        p(sprintf("beta_r_map_mat[%d]", s)) * mp * mt + p(sprintf("beta_r_map[%d]", s)) * mp + p(sprintf("beta_r_mat[%d]", s)) * mt
      m0 <- p("beta_max_intercept_marg") + p("beta_max_clay") * pt$clay[, j] + p("beta_max_nitrogen") * pt$nitrogen[, j] +
        p("beta_max_map_mat") * mp * mt + p("beta_max_map") * mp + p("beta_max_mat") * mt +
        p(sprintf("beta_max_lu_start[%d]", s))
      for (end in c("FN", "ON")) {
        ti <- c(C = 0, P = 4)[[lu]] + if (end == "FN") 2 else 4
        M <- exp(outer(m0 + p(sprintf("beta_max_lu_end[%d]", if (end == "FN") 1 else 2)), rep(1, k)) +
                   outer(rep(1, n), p("beta_max_depth") * z))
        R <- exp(outer(r0 + p(sprintf("beta_r_intercept[%d]", ti)), rep(1, k)) + outer(rep(1, n), p(sprintf("beta_r_depth[%d]", s)) * z))
        em <- exp(p(sprintf("m_val[%d]", ti)))
        for (ag in ages) fin[[end]][[as.character(ag)]][, j] <- (I + (M - I) * (1 - exp(-ag / R))^em) %*% wq
      }
    }
    stocks[[lu]] <- list(init = init, fin = fin)
  }
  tot <- function(m) rowSums(m * pt$cfc)
  fin_tot <- function(lu, ag) ifelse(pt$forest, tot(stocks[[lu]]$fin$FN[[as.character(ag)]]), tot(stocks[[lu]]$fin$ON[[as.character(ag)]]))
  out <- NULL
  for (ag in ages) {
    g <- sapply(c(crop_sparing = "C", pasture_sparing = "P"), function(lu) {
      w <- pt$W[, if (lu == "C") "crop_sparing" else "pasture_sparing"]
      fin <- if (mean_start) (fin_tot("C", ag) + fin_tot("P", ag)) / 2 else fin_tot(lu, ag)
      sum(fin * w, na.rm = TRUE) - sum(tot(stocks[[lu]]$init) * w, na.rm = TRUE)
    })
    out <- rbind(out, data.frame(age = ag, scenario = c(names(g), "both_sparing"), delta = c(g, sum(g))))
  }
  out
}

pt <- build_pixel_table()
gain_summary <- function(samp) {
  ms <- as.matrix(samp)
  draws <- seq(1, nrow(ms), by = 10)
  gd <- mclapply(draws, function(i) global_gain(ms[i, ], pt), mc.cores = n_cores)
  if (!all(sapply(gd, is.data.frame))) stop("Global gains failed for some draws")
  gd <- do.call(rbind, gd)
  gd %>% group_by(age, scenario) %>%
    summarise(gain = sprintf("%.1f [%.1f, %.1f]", median(delta), quantile(delta, 0.025), quantile(delta, 0.975)),
              .groups = "drop")
}

# SOC debt (Pg C, 0-100 cm): global_gain() at 100 years over HYDE 2010 cropland and pasture
pt_hyde <- build_pixel_table(list(crop_sparing = rast("./data_inputs/raster/cropland_frac_2010_HYDE.tif"),
                                  pasture_sparing = rast("./data_inputs/raster/pasture_frac_2010_HYDE.tif")))
debt_summary <- function(samp) {
  ms <- as.matrix(samp)
  draws <- seq(1, nrow(ms), by = 10)
  d <- unlist(mclapply(draws, function(i) {
    g <- global_gain(ms[i, ], pt_hyde, ages = 100, mean_start = TRUE)
    g$delta[g$scenario == "both_sparing"]
  }, mc.cores = n_cores))
  sprintf("%.0f [%.0f, %.0f]", median(d), quantile(d, 0.025), quantile(d, 0.975))
}


# =============================================================================
# SECTION 5 — CONTRASTS AND SENSITIVITY TABLE
# =============================================================================
# Active-minus-passive contrasts (percentage points at 15 cm) use 03's
# post_pred_perc_change() on each run's draws; types absent from a run are NA.

contrast_summary <- function(samp, ages = c(10, 100)) {
  ms_df_primary <- ms_df
  on.exit(ms_df <<- ms_df_primary)
  ms_df <<- as.data.frame(as.matrix(samp))
  pairs <- tibble(contrast = c("C→F", "C→O", "P→F", "P→O"), lu_act = c(1, 3, 5, 7), lu_nat = c(2, 4, 6, 8))
  map_dfr(ages, function(age_val) pmap_dfr(pairs, function(contrast, lu_act, lu_nat) {
    ok <- all(sprintf("beta_r_intercept[%d]", c(lu_act, lu_nat)) %in% names(ms_df))
    d  <- if (ok) post_pred_perc_change(depth = 15, age = age_val, lu = lu_act) -
      post_pred_perc_change(depth = 15, age = age_val, lu = lu_nat) else NA
    tibble(age = age_val, contrast = contrast,
           value = if (ok) sprintf("%.1f [%.1f, %.1f]", median(d), quantile(d, 0.025), quantile(d, 0.975)) else NA_character_)
  }))
}

run_labels <- c(primary = "Primary model", se = "Reported sampling variance",
                m_weak = "Weak prior on curve shape", m_fixed = "Exponential curve (shape fixed at 1)",
                max_lu = "C_max by start land use and end land cover",
                bd_noage = "Restored BD gap-filled without age",
                design = "Replicated, single-age records only",
                pooled = "Active and passive restoration pooled",
                ref0 = "References never out of cultivation", ref2 = "References at most 2 yr out of cultivation",
                refInf = "No limit on reference time out of cultivation",
                no_gridded = "No priors from gridded products")
all_samp <- c(list(primary = mod_samp), sens_samp)
run_rows <- c(primary = nrow(c_dat), se = nrow(c_dat), m_weak = nrow(c_dat), m_fixed = nrow(c_dat),
              max_lu = nrow(c_dat), bd_noage = nrow(c_dat), design = nrow(data_design(c_dat)),
              pooled = nrow(c_dat), ref0 = nrow(data_ref_years(0)), ref2 = nrow(data_ref_years(2)),
              refInf = nrow(data_ref_years(Inf)), no_gridded = nrow(c_dat))

sens_table <- map_dfr(names(all_samp), function(nm) {
  g <- gain_summary(all_samp[[nm]]) %>%
    mutate(col = paste0(scenario, "_", age, "yr")) %>% dplyr::select(col, gain) %>%
    pivot_wider(names_from = col, values_from = gain)
  ct <- contrast_summary(all_samp[[nm]]) %>%
    mutate(col = paste0(contrast, " ", age, "yr")) %>% dplyr::select(col, value) %>%
    pivot_wider(names_from = col, values_from = value)
  tibble(run = run_labels[[nm]], rows = run_rows[[nm]], max_rhat = round(max_rhat(all_samp[[nm]]), 3)) %>%
    bind_cols(g, tibble(soc_debt_100yr = debt_summary(all_samp[[nm]])), ct)
})
write.csv(sens_table, "./figures/table_sensitivity_analyses.csv", row.names = FALSE)


# =============================================================================
# SECTION 6 — REGION-BLOCK CROSS-VALIDATION
# =============================================================================
# Whole studies are held out by region: studies with median |latitude| below
# 23.5 form the tropical block; the others are grouped by their most common
# region (North America, Europe, China, Russia, other). Held-out observations
# are set to NA, so the site and study offsets of unseen sites and studies are
# drawn from their priors, and the model monitors the predicted means of the
# held-out restored records (ho_final), their references (ho_ref) and the
# held-out reference records (ho_init).
#
# Each held-out restored record is scored as log(restored / reference): the
# observed restored log SOC minus the mean of its reference records, against
# the predicted ho_final - ho_ref plus observation noise. Reported per block
# and overall: summed log predictive density (elpd), 50% and 95% interval
# coverage, and the study-weighted mean error (observed - predicted median);
# also by mean annual temperature and by restoration age of the held-out record.

cv_names <- c("tropical", "North America", "Europe", "China", "Russia", "other extratropical")
cv_blocks <- c_dat %>%
  mutate(title_id = as.numeric(as.factor(coalesce(Title, Authors)))) %>%
  group_by(title_id) %>%
  summarise(region = names(sort(table(Region), decreasing = TRUE))[1],
            alat = median(abs(as.numeric(LAT))), .groups = "drop") %>%
  mutate(block = case_when(alat < 23.5 ~ 1L, region == "North America" ~ 2L, grepl("^Europe", region) ~ 3L,
                           region == "China" ~ 4L, region == "Russia" ~ 5L, TRUE ~ 6L))

model_cv <- write_model_variant("cv", "\n}\n",
  paste0("\n  for(k in 1:n_ho_final){\n",
         "    ho_final[k] <- c_final_true[ho_final_id[k]]\n",
         "    ho_ref[k] <- c_init_true[init_compare_id[ho_final_id[k]]]\n  }\n",
         "  for(k in 1:n_ho_init){\n    ho_init[k] <- c_init_true[ho_init_id[k]]\n  }\n}\n"))

jd_full <- build_jags_data(c_dat)
cv_monitor <- c(grep("^(beta_|m_val|c_init_sd|c_final_sd|site_sd|study_sd)", variables_to_sample, value = TRUE),
                "ho_final", "ho_ref", "ho_init")
lme <- function(l) { m <- apply(l, 2, max); m + log(colMeans(exp(sweep(l, 2, m)))) }

cv_records <- map_dfr(1:6, function(k) {
  out_t <- cv_blocks$title_id[cv_blocks$block == k]
  hi <- which(jd_full$init_title[jd_full$init_id] %in% out_t)
  hf <- which(jd_full$final_title[jd_full$final_id] %in% out_t)
  jd <- jd_full
  jd$c_init_obs[hi] <- NA; jd$c_final_obs[hf] <- NA
  jd$ho_final_id <- unique(jd$final_id[hf]); jd$n_ho_final <- length(jd$ho_final_id)
  jd$ho_init_id  <- unique(jd$init_id[hi]);  jd$n_ho_init  <- length(jd$ho_init_id)
  outfile <- sprintf("./data_output/bayes_output_cv_block%d.RData", k)
  if (!refit_sens && file.exists(outfile)) {
    load(outfile)
  } else {
    message("\n-- Cross-validation: block ", k, " (", cv_names[k], "), ", length(out_t), " studies held out --")
    samp <- fit_model(model_cv, jd, monitor = cv_monitor)
    save(samp, file = outfile)
  }
  ms <- as.matrix(samp)
  fid <- jd$final_id[hf]; kf <- match(fid, jd$ho_final_id)
  mu  <- ms[, sprintf("ho_final[%d]", kf), drop = FALSE] - ms[, sprintf("ho_ref[%d]", kf), drop = FALSE]
  cid <- jd$init_compare_id[fid]
  ref_mean <- tapply(jd_full$c_init_obs[hi], jd$init_id[hi], mean)
  n_ref    <- tapply(jd_full$c_init_obs[hi], jd$init_id[hi], length)
  has_ref  <- as.character(cid) %in% names(ref_mean)
  s_f <- ms[, sprintf("c_final_sd[%d]", jd$final_lu_for_tau[hf]), drop = FALSE]
  s_i <- ms[, sprintf("c_init_sd[%d]", jd$init_lu_for_tau[hi][match(cid, jd$init_id[hi])]), drop = FALSE]
  s   <- sqrt(s_f^2 + sweep(s_i^2, 2, n_ref[as.character(cid)], `/`))
  y   <- jd_full$c_final_obs[hf] - ref_mean[as.character(cid)]
  set.seed(k)
  l   <- dnorm(rep(y, each = nrow(mu)), mu, s, log = TRUE); dim(l) <- dim(mu)
  q   <- apply(mu + s * matrix(rnorm(length(mu)), nrow(mu)), 2, quantile, c(0.025, 0.25, 0.5, 0.75, 0.975))
  tibble(block = cv_names[k], study = jd$final_title[fid], y = y, lpd = lme(l), pred = q[3, ],
         in50 = y >= q[2, ] & y <= q[4, ], in95 = y >= q[1, ] & y <= q[5, ],
         age = jd$final_age[fid], mat = jd$final_mat[fid] * sc_df["mat", "scale"] + sc_df["mat", "center"],
         depth = exp(jd$final_depth[fid] * sc_df["depth", "scale"] + sc_df["depth", "center"]))[has_ref, ]
})

swm <- function(x, s) mean(tapply(x, s, mean))   # study-weighted mean
age_lab <- c("0-10", "10-20", "20-30", "30-50", "> 50")
depth_lab <- c("< 30", "30-60", "60-100", ">= 100")   # layer midpoint
cv_table <- bind_rows(
  cv_records %>% group_by(group = block),
  cv_records %>% mutate(group = "all blocks"),
  cv_records %>% mutate(group = paste0("MAT ", cut(mat, c(-Inf, 8, 14, 20, Inf), c("< 8", "8-14", "14-20", "> 20")), " °C")),
  cv_records %>% mutate(group = paste0("age ", cut(age, c(0, 10, 20, 30, 50, Inf), age_lab, right = FALSE), " yr")),
  cv_records %>% mutate(group = paste0("depth ", cut(depth, c(0, 30, 60, 100, Inf), depth_lab, right = FALSE), " cm"))
) %>%
  group_by(group) %>%
  summarise(studies = n_distinct(paste(block, study)), records = n(), elpd = round(sum(lpd), 1),
            coverage_50 = round(mean(in50), 3), coverage_95 = round(mean(in95), 3),
            mean_error = round(swm(y - pred, paste(block, study)), 3), .groups = "drop") %>%
  arrange(match(group, c(cv_names, "all blocks", paste0("MAT ", c("< 8", "8-14", "14-20", "> 20"), " °C"), paste0("age ", age_lab, " yr"), paste0("depth ", depth_lab, " cm"))))
write.csv(cv_table, "./figures/table_block_cv.csv", row.names = FALSE)

# Held-out error and interval coverage by restoration age: study-weighted mean
# error with 95% intervals from resamples of studies, and the share of held-out
# records inside their 50% and 95% predictive intervals
set.seed(1)
cv_age <- cv_records %>%
  mutate(age_class = cut(age, c(0, 10, 20, 30, 50, Inf), age_lab, right = FALSE), sid = paste(block, study), err = y - pred) %>%
  group_by(age_class) %>%
  group_modify(function(d, ...) {
    sp <- split(d$err, d$sid)
    bs <- replicate(2000, mean(vapply(sample(sp, replace = TRUE), mean, 0)))
    tibble(err = swm(d$err, d$sid), lo = quantile(bs, 0.025), hi = quantile(bs, 0.975),
           cov50 = mean(d$in50), cov95 = mean(d$in95))
  }) %>% ungroup()
th_cv <- theme_classic(base_size = 7) +
  theme(axis.text = element_text(size = 6, colour = "black"), plot.tag = element_text(size = 8, face = "bold"),
        legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 6),
        legend.key.height = unit(2.5, "mm"), legend.margin = margin(0, 0, -4, 0))
p_err <- ggplot(cv_age, aes(age_class, exp(err))) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.25) +
  geom_errorbar(aes(ymin = exp(lo), ymax = exp(hi)), width = 0, linewidth = 0.35) +
  geom_point(size = 1.5) +
  scale_y_log10(limits = c(0.8, 1.25), breaks = c(0.8, 0.9, 1, 1.1, 1.25)) +
  labs(x = "Years since restoration", y = "Observed / predicted\n(held-out regions)") + th_cv
p_cov <- cv_age %>%
  pivot_longer(c(cov50, cov95), names_to = "interval", values_to = "coverage") %>%
  mutate(interval = ifelse(interval == "cov50", "50% interval", "95% interval"), nominal = ifelse(interval == "50% interval", 0.5, 0.95)) %>%
  ggplot(aes(age_class, coverage, colour = interval, group = interval)) +
  geom_hline(aes(yintercept = nominal, colour = interval), linetype = "dashed", linewidth = 0.25) +
  geom_line(linewidth = 0.35) + geom_point(size = 1.5) +
  scale_colour_manual(values = c("50% interval" = "grey55", "95% interval" = "black")) +
  scale_y_continuous(limits = c(0.4, 1), labels = scales::percent) +
  labs(x = "Years since restoration", y = "Held-out records inside\npredictive interval") + th_cv
p_cv <- (p_err | p_cov) + plot_annotation(tag_levels = "a")
for (dev in c("png", "pdf")) ggsave(paste0("./figures/cv_by_age.", dev), p_cv, width = 120, height = 55, units = "mm", dpi = 600)

# Model checks (Extended Data): residual variogram and map of mean residuals per site (p_variog, p_map
# from 03) above the held-out error and interval coverage by restoration age
p_v <- p_variog + theme(plot.title = element_blank(), axis.title = element_text(size = 7),
                        axis.text = element_text(size = 6, colour = "black"))
for (i in seq_along(p_v$layers)) if (inherits(p_v$layers[[i]]$geom, "GeomText")) p_v$layers[[i]]$aes_params$size <- 2.1
p_m <- p_map + theme(plot.title = element_blank(), legend.title = element_text(size = 6), legend.text = element_text(size = 6))
p_checks <- ((p_v | p_m) + plot_layout(widths = c(1, 2))) / (p_err | p_cov) + plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 8))
for (dev in c("png", "pdf")) ggsave(paste0("./figures/model_checks.", dev), p_checks, width = 180, height = 120, units = "mm", dpi = 300,
                                         device = if (dev == "pdf") cairo_pdf else "png")


# =============================================================================
# SECTION 7 — SMALL-STUDY AND REPORTING TESTS
# =============================================================================
# Whether the change in SOC reported by a study is associated with its size,
# precision or reporting. For each restored record, the residual is the observed
# log ratio of restored to reference SOC (the restored record minus the mean of
# its reference records) minus the fitted log ratio (posterior mean of
# c_final_true minus c_init_true of its reference). Site and study offsets enter
# both terms of the fitted ratio and cancel, so a study that reports larger or
# smaller changes than the model expects keeps that departure in its residuals.
# Each characteristic is regressed on the residuals with standard errors
# clustered by study.

ipak("sandwich")
num <- function(x) suppressWarnings(as.numeric(x))
ms_pb <- as.matrix(mod_samp)
col_pb <- function(p, k) ms_pb[, sprintf("%s[%d]", p, k), drop = FALSE]
fit_lr <- colMeans(col_pb("c_final_true", seq_len(max(jags_data$final_id))) -
                   col_pb("c_init_true", jags_data$init_compare_id))[jags_data$final_id]
ref_mean <- tapply(jags_data$c_init_obs, jags_data$init_id, mean)
resid_lr <- jags_data$c_final_obs - ref_mean[as.character(jags_data$init_compare_id[jags_data$final_id])] - fit_lr
rm(ms_pb)

# Sampling CV^2 of each stock from its reported SE, or SD and n (as in record_se2())
cv2 <- function(stock, se, sd, n) {
  n <- num(n); se <- num(se); sd <- num(sd)
  se <- ifelse(!is.na(se) & se > 0, se, ifelse(!is.na(sd) & sd > 0 & !is.na(n) & n > 0, sd / sqrt(n), NA))
  cv <- se / num(stock); cv[!is.finite(cv) | cv <= 0] <- NA
  cv^2
}
ref_row <- match(jags_data$init_compare_id[jags_data$final_id], jags_data$init_id)
n_rep <- pmin(num(final_dat$Aban_sample.n.), num(init_dat$Ctrl_sample.n.)[ref_row])
se_lr <- sqrt(cv2(final_dat$Aban_stock_computed, final_dat$Aban_stock_computed_SE,
                  final_dat$Aban_stock_computed_SD, final_dat$Aban_sample.n.) +
              cv2(init_dat$Ctrl_stock_computed, init_dat$Ctrl_stock_computed_SE,
                  init_dat$Ctrl_stock_computed_SD, init_dat$Ctrl_sample.n.)[ref_row])
dg <- trimws(tolower(final_dat$Graph.digitized))   # "yes", or the figure or variables digitized
pb <- data.frame(
  resid = resid_lr, study = jags_data$final_title[jags_data$final_id], se = se_lr, inv_sqrt_n = 1 / sqrt(n_rep),
  complete = !is.na(se_lr) & !is.na(n_rep),
  digitized = ifelse(is.na(dg) | dg == "" | dg == "no" | grepl("^table", dg), FALSE,
                     ifelse(dg == "yes" | grepl("^fig|stock|soc \\(", dg), TRUE, NA)),
  bd_gap_filled = final_dat$bd_gap_filled %in% TRUE,
  age_range = !is.na(final_dat$AGE1) & !is.na(final_dat$AGE2) & final_dat$AGE1 != final_dat$AGE2,
  decade = (num(final_dat$Year) - 2000) / 10)

pb_test <- function(term, label) {
  d <- pb[complete.cases(pb[, c("resid", term)]), ]
  m <- lm(reformulate(term, "resid"), d)
  se <- sqrt(sandwich::vcovCL(m, cluster = d$study)[2, 2]); b <- coef(m)[[2]]
  tibble(test = label, records = nrow(d), studies = n_distinct(d$study),
         estimate = round(b, 3), se = round(se, 3), p = round(2 * pnorm(-abs(b / se)), 3),
         change_pct = round(100 * (exp(b) - 1), 1))
}
table_pb <- bind_rows(
  pb_test("se",            "Standard error of the log ratio (per unit)"),
  pb_test("inv_sqrt_n",    "1 / sqrt(replicates) (per unit)"),
  pb_test("complete",      "Complete reporting (SE or SD and n at both sites)"),
  pb_test("digitized",     "Values digitized from figures"),
  pb_test("bd_gap_filled", "Bulk density gap-filled"),
  pb_test("age_range",     "Stand age given as a range"),
  pb_test("decade",        "Publication year (per decade)"))
write.csv(table_pb, "./figures/table_publication_bias.csv", row.names = FALSE)
print(as.data.frame(table_pb))
