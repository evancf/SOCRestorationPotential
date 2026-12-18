# =============================================================================
# 07_benchmark_independent_data.R
# Independent field data for the Supplementary figure of 07_benchmark_figure.R
# =============================================================================
# Selects soil organic carbon (SOC) records of cropland restored to natural vegetation from studies that
# are not in the restoration database:
#   GSOCS-LULCC v2.2 (Shuai et al. 2026, Sci. Data; Zenodo 10.5281/zenodo.20774640, CC BY 4.0), cropland
#   to forest and cropland to natural grassland, downloaded from Zenodo if not in data_inputs/benchmark/.
#   The records include the Rothamsted wildernesses (study 201; Poulton et al. 2003, Glob. Change Biol.
#   9: 942), arable land abandoned in 1881-1883 and resampled in 1904, 1964-1965 and 1999.
# Studies whose title, or one of whose sites (within 0.02 deg), is in the restoration database are left
# out. Records from repeated sampling of the same plot (time series) are grouped into plots.
#
# Run from the repository root: Rscript scripts/07_benchmark_independent_data.R
# Options as key=value, e.g. rothamsted_in_gsocs=0. Then: Rscript scripts/07_benchmark_figure.R
#
# Outputs (data_output/benchmark/): benchmark_records.csv (selected records), benchmark_time_series.csv
# (time-series records with their plot), benchmark_excluded_studies.csv, benchmark_log.txt.
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
})

# ----------------------------------------------------------------------------- settings
cfg <- list(
  gsocs_csv       = "./data_inputs/benchmark/GSOCS-LULCC-V2.2.csv",
  gsocs_url       = "https://zenodo.org/api/records/20774640/files/GSOCS-LULCC-V2.2.csv/content",
  gsocs_md5       = "3799941935170adfb483f73706c1598c",
  workbook        = "./data_inputs/Global_data_cleaned_region_261111b.xlsx",
  c_dat           = "./data_inputs/c_dat_analysis_ready.csv",
  overlap_list    = "",            # optional CSV (gsocs_study_id) replacing the overlap search
  out_dir         = "./data_output/benchmark",
  rothamsted_in_gsocs = 1          # 1: study 201 among the records; 0: left out; 2: studies 201 and 188 both kept
)
for (a in commandArgs(TRUE)) {                       # key=value overrides
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) == 2 && kv[1] %in% names(cfg))
    cfg[[kv[1]]] <- if (is.numeric(cfg[[kv[1]]])) as.numeric(kv[2]) else kv[2]
}
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
log_lines <- character(0)
say <- function(...) { s <- paste0(...); message(s); log_lines <<- c(log_lines, s) }
say("07_benchmark_independent_data.R, run ", format(Sys.time(), "%Y-%m-%d %H:%M"))

# ----------------------------------------------------------------------------- 1. GSOCS records
if (!file.exists(cfg$gsocs_csv)) {
  dir.create(dirname(cfg$gsocs_csv), recursive = TRUE, showWarnings = FALSE)
  download.file(cfg$gsocs_url, cfg$gsocs_csv, mode = "wb")
}
if (unname(tools::md5sum(cfg$gsocs_csv)) != cfg$gsocs_md5) stop(cfg$gsocs_csv, " is not GSOCS-LULCC v2.2 as published on Zenodo (MD5 differs)")
g_raw <- read.csv(cfg$gsocs_csv, fileEncoding = "cp1252", check.names = FALSE, stringsAsFactors = FALSE)
col <- function(name) {                              # GSOCS headers carry irregular spaces
  nn <- trimws(gsub("\\s+", " ", names(g_raw)))
  hit <- which(nn == name)
  if (!length(hit)) hit <- which(startsWith(nn, name))
  if (length(hit) != 1) stop("GSOCS column not found uniquely: ", name)
  g_raw[[hit]]
}
num <- function(x) suppressWarnings(as.numeric(x))
g <- data.frame(
  fid = col("FID"), study = col("ID"), title = col("Title"), country = trimws(col("Location")),
  lat = num(col("Latitude")), lon = num(col("Longitude")), map_mm = num(col("MAP (mm)")),
  design = trimws(col("Study design")), top = num(col("Upper depth (cm)")), bot = num(col("Lower depth (cm)")),
  luc = trimws(col("Land use change")), mgmt_end = trimws(col("Management status end")),
  t = num(col("No. of year after land use change")), s0 = num(col("SOCS start (t/ha)")),
  s1 = num(col("SOCS end (t/ha)")), s0_src = trimws(col("Source of SOCS start")),
  s1_src = trimws(col("Source of SOCS end")), soil_type = trimws(col("Soil type")),
  stringsAsFactors = FALSE)
say("GSOCS-LULCC v2.2: ", nrow(g), " records, ", length(unique(g$study)), " studies")
step <- function(d, what) { say(sprintf("  %-78s %5d records %4d studies", what, nrow(d), length(unique(d$study)))); d }

# Rothamsted wildernesses (study 201): the samples of 1904 were taken 21-23 yr after abandonment on the plots that
# became woodland. GSOCS-LULCC codes them by their cover at sampling (grassland); they are assigned to cropland to
# forest, so that each plot is one series. The sections of Broadbalk kept as grassland are coded as managed and
# are left out by the rule below, like all managed grassland.
roth_1904 <- g$study == 201 & g$fid %in% c(1706, 1707, 1712, 1713)
g$luc[roth_1904] <- "Cropland to Forest"
g$pair <- ifelse(g$luc == "Cropland to Forest", "CF",
          ifelse(g$luc == "Cropland to Grassland" & g$mgmt_end == "Natural", "CO", NA))
g <- step(g[!is.na(g$pair), ], "cropland to forest, and cropland to grassland with natural end")
ok <- with(g, !is.na(top) & !is.na(bot) & !is.na(t) & !is.na(s0) & !is.na(s1) & !is.na(lat) & !is.na(lon) &
             s0 > 0 & s1 > 0 & t > 0 & bot > top)
g <- step(g[ok, ], "complete numeric fields, positive stocks and time, lower > upper depth")
g <- step(g[g$bot <= 100, ], "layers within 0-100 cm")
g <- step(g[!g$soil_type %in% "Histosols", ], "Histosols removed")
key <- c("study", "lat", "lon", "top", "bot", "t", "s0", "s1", "luc", "design", "pair")
g <- step(g[!duplicated(g[, key]), ], "exact duplicates removed (same study, site, layer, age and stocks)")
# Rothamsted: study 188 repeats the samples of study 201 (Poulton et al. 2003) as a chronosequence.
drop_r <- switch(as.character(cfg$rothamsted_in_gsocs), "0" = c(188, 201), "1" = 188, integer(0))
if (length(drop_r)) g <- step(g[!g$study %in% drop_r, ], paste0("Rothamsted: study ", paste(drop_r, collapse = " and "),
                                                                 if (identical(drop_r, 188)) " removed (repeats study 201)" else " removed"))
key2 <- c("lat", "lon", "top", "bot", "t", "s0", "s1", "pair")
dup2 <- duplicated(g[, key2])
if (any(dup2)) say("  NOTE: ", sum(dup2), " records repeat another study's site, layer, age and stocks: ",
                   paste(unique(g$study[dup2]), collapse = ", "), " (removed)")
g <- g[!dup2, ]

# ----------------------------------------------------------------------------- 2. studies also in our database
norm_title <- function(x) gsub("[^a-z0-9]", "", tolower(enc2utf8(as.character(x))))   # letters outside a-z dropped
parse_coord <- function(x) {                          # numbers, or ranges "a-b" / "a to b" read as midpoints
  if (is.numeric(x)) return(x)
  x <- trimws(as.character(x)); out <- num(x)
  m <- regmatches(x, regexec("^(-?[0-9]+\\.?[0-9]*)\\s*(-|–|to)\\s*(-?[0-9]+\\.?[0-9]*)$", x))
  rng <- vapply(m, function(z) if (length(z) == 4) mean(num(z[c(2, 4)])) else NA_real_, 0)
  ifelse(is.na(out), rng, out)
}
wb <- read_excel(cfg$workbook, sheet = 1, col_types = "text", .name_repair = "minimal")
cd <- read.csv(cfg$c_dat, stringsAsFactors = FALSE)
ours <- rbind(data.frame(title = wb$Title, lat = parse_coord(wb$LAT), lon = parse_coord(wb$LONG)),
              data.frame(title = cd$Title, lat = parse_coord(cd$LAT_clean), lon = parse_coord(cd$LONG_clean)))
ours$norm <- norm_title(ours$title)
our_norm <- unique(ours$norm[nchar(ours$norm) > 0])
our_k60  <- unique(substr(our_norm[nchar(our_norm) >= 40], 1, 60))
our_xy   <- unique(ours[!is.na(ours$lat) & !is.na(ours$lon), c("lat", "lon")])
say("Restoration database: ", length(our_norm), " titles, ", nrow(our_xy), " sites with numeric coordinates")

st <- unique(g[, c("study", "title")])
st$norm <- norm_title(st$title)
st$title_match <- st$norm %in% our_norm | (nchar(st$norm) >= 40 & substr(st$norm, 1, 60) %in% our_k60)
near <- function(la, lo) any(sqrt((our_xy$lat - la)^2 + ((our_xy$lon - lo) * cos(la * pi / 180))^2) < 0.02)
gs <- unique(g[, c("study", "lat", "lon")])
gs$near <- mapply(near, gs$lat, gs$lon)
st$site_within_0.02deg <- st$study %in% gs$study[gs$near]
st$excluded <- st$title_match | st$site_within_0.02deg
if (nzchar(cfg$overlap_list)) {
  ids <- read.csv(cfg$overlap_list)$gsocs_study_id
  st$excluded <- st$study %in% ids
  say("  overlap taken from ", cfg$overlap_list, " (", length(ids), " study IDs)")
}
write.csv(st[st$excluded, c("study", "title", "title_match", "site_within_0.02deg")],
          file.path(cfg$out_dir, "benchmark_excluded_studies.csv"), row.names = FALSE)
g <- step(g[!g$study %in% st$study[st$excluded], ],
          "studies whose title or a site (within 0.02 deg) is in the restoration database removed")
g$transition <- ifelse(g$pair == "CF", "cropland to forest", "cropland to grassland")
for (tr in unique(g$transition)) say(sprintf("    %-24s %4d layers, %3d studies", tr,
  sum(g$transition == tr), length(unique(g$study[g$transition == tr]))))


# ----------------------------------------------------------------------------- 3. time series
# Repeated-sampling studies: one plot through time is the layers at the same place that were sampled at the same
# ages. (GSOCS-LULCC gives the last sampling as the end year of every record, so the start year does not identify a
# plot.)
g <- g[order(g$transition, g$study, g$fid), ]
g$time_series <- g$design == "Repeated-sampling"
g$plot_id <- NA
if (any(g$time_series)) {
  lk  <- paste(g$study, g$lat, g$lon, g$top, g$bot, g$s0)                                    # one layer of one plot
  sig <- tapply(g$t[g$time_series], lk[g$time_series], function(v) paste(sort(unique(v)), collapse = "-"))
  g$plot_id[g$time_series] <- paste(g$study, g$lat, g$lon, sig[lk])[g$time_series]
}
g$ts_group <- ifelse(!g$time_series, NA, ifelse(g$study == 201, "Rothamsted wildernesses",
                     ifelse(g$study == 361, "Rothamsted, cropland to grassland", "Other sites")))   # 361: Johnston et al. 2009
ts <- g[g$time_series, ]
say("Time series: ", nrow(ts), " layers, ", length(unique(ts$plot_id)), " plots in ", length(unique(ts$study)),
    " studies; chronosequences and paired sites: ", sum(!g$time_series), " layers in ",
    length(unique(g$study[!g$time_series])), " studies")

# ----------------------------------------------------------------------------- 4. write
write.csv(g[, c("fid", "study", "title", "country", "lat", "lon", "transition", "design", "top", "bot", "t",
                "s0", "s1", "s0_src", "s1_src")], file.path(cfg$out_dir, "benchmark_records.csv"), row.names = FALSE)
write.csv(ts[, c("fid", "study", "ts_group", "plot_id", "transition", "top", "bot", "t")],
          file.path(cfg$out_dir, "benchmark_time_series.csv"), row.names = FALSE)
writeLines(log_lines, file.path(cfg$out_dir, "benchmark_log.txt"))
