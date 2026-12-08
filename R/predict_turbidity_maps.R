# ==============================================================================
# predict_turbidity_maps.R
# Vistula River turbidity from Sentinel-2 - map prediction for many dates
#
# Author : Abbas Anali (MSc thesis, University of Milan)
# Purpose: Apply a trained Random Forest turbidity model to Sentinel-2 L2A
#          tiles (exported from Google Earth Engine) and produce, per date:
#            - a turbidity map (GeoTIFF, NTU)
#            - a longitudinal profile table (statistics per 0.001 deg latitude bin)
#
# Method (per tile, processed in windows to keep memory low):
#   1. Mask the tile with a river corridor buffer.
#   2. Set GEE nodata pixels (B02 = B03 = B04 = 0) to NA.
#   3. Decide the reflectance scale ONCE per tile (DN x 0.0001 or reflectance).
#   4. 3 x 3 mean filter on the raw bands (reduces noise and mixed-pixel effects).
#   5. Fixed water mask (NDWI > 0, B08 < 0.20, B11 < 0.15).
#   6. Build the same 20 features as in model training (10 bands + 10 indices).
#   7. Predict turbidity with the Random Forest model (chunked).
#   8. Write sparse predictions to a compressed GeoTIFF.
#
# Inputs (not included in this repository):
#   data/tiles/                 Sentinel-2 tiles, one or more per date,
#                               10 bands B02..B12, date (YYYY-MM-DD) in file name
#   data/river_buffer.shp       river corridor polygon
#   models/rf_turbidity.rds     trained Random Forest model (randomForest / caret)
#
# Outputs:
#   outputs/maps/turbidity_map_<date>.tif
#   outputs/profiles/profile_<date>.rds
#   outputs/longitudinal_summary.csv, tile_scale_log.csv, processing_errors.csv
#
# R packages: terra, randomForest, dplyr, stringr
# ==============================================================================

suppressPackageStartupMessages({
  library(terra)
  library(randomForest)
  library(dplyr)
  library(stringr)
})

# 0. Test mode: 1 = run only the first date; NULL = run all dates
TEST_N_DATES <- NULL

# 1. Paths and settings (relative to the project folder)
base_dir      <- "."
temp_dir      <- file.path(base_dir, "temp/terra_temp")
input_dir     <- file.path(base_dir, "data/tiles")
output_maps   <- file.path(base_dir, "outputs/maps")
profile_dir   <- file.path(base_dir, "outputs/profiles")
summary_csv   <- file.path(base_dir, "outputs/longitudinal_summary.csv")
error_log_csv <- file.path(base_dir, "outputs/processing_errors.csv")
scale_log_csv <- file.path(base_dir, "outputs/tile_scale_log.csv")

dir.create(temp_dir,    showWarnings = FALSE, recursive = TRUE)
dir.create(output_maps, showWarnings = FALSE, recursive = TRUE)
dir.create(profile_dir, showWarnings = FALSE, recursive = TRUE)
terraOptions(tempdir = temp_dir, memfrac = 0.60, verbose = FALSE)

model_path  <- file.path(base_dir, "models/rf_turbidity.rds")
buffer_path <- file.path(base_dir, "data/river_buffer.shp")

VALIDATED_SOUTH_BOUND <- 52.2214   # southern limit of the validated model domain (latitude)
SCALE_FACTOR  <- 0.0001            # Sentinel-2 L2A DN -> surface reflectance
EPS           <- 1e-6              # avoids division by zero in band ratios
FOCAL_W       <- matrix(1, 3, 3)
BAND_NAMES    <- c("B02","B03","B04","B05","B06","B07","B08","B8A","B11","B12")
FEATURE_NAMES <- c(BAND_NAMES, "NDWI","MNDWI","NDVI","NDCI","NDTI",
                   "Blue_Green","Green_Red","Red_Green","RedEdge_Red","NIR_Red")
CHUNK_SIZE    <- 200000            # pixels per prediction chunk
WIN           <- 1024L             # window size in pixels

tick <- function(label, t0) {
  message(sprintf("      [%s] %.1f s", label, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# 2. Load model + buffer, check that the model features match this script
if (!file.exists(model_path))  stop(paste("Model file not found:", model_path))
if (!file.exists(buffer_path)) stop(paste("Buffer file not found:", buffer_path))

message(">>> Loading Random Forest model...")
rf_model <- readRDS(model_path)
message(">>> Model class: ", paste(class(rf_model), collapse = ", "))

get_model_vars <- function(m) {
  if (inherits(m, "train")) m <- m$finalModel
  v <- NULL
  if (!is.null(m$importance)) v <- rownames(m$importance)
  if (is.null(v) && !is.null(m$xNames)) v <- m$xNames
  v
}
model_vars <- get_model_vars(rf_model)
if (is.null(model_vars)) {
  message(">>> WARNING: could not read feature names from the model. Check manually.")
} else {
  miss_in_script  <- setdiff(model_vars, FEATURE_NAMES)
  extra_in_script <- setdiff(FEATURE_NAMES, model_vars)
  if (length(miss_in_script) > 0) {
    stop("Model needs features not built by this script: ", paste(miss_in_script, collapse = ", "))
  }
  if (length(extra_in_script) > 0) {
    message(">>> NOTE: script builds features the model does not use: ",
            paste(extra_in_script, collapse = ", "))
  }
  message(">>> Model features OK (", length(model_vars), "): ", paste(model_vars, collapse = ", "))
}

buf_all <- vect(buffer_path)

# 3. Find tiles and parse dates from file names
all_tif_files <- list.files(input_dir, pattern = "\\.tif$", full.names = TRUE, ignore.case = TRUE)
if (length(all_tif_files) == 0) stop(paste("No tif files found in:\n", input_dir))

date_regex <- "(?<!\\d)((?:19|20)\\d{2})-?(\\d{2})-?(\\d{2})(?!\\d)"
mm <- str_match(basename(all_tif_files), date_regex)
file_tbl <- data.frame(
  file = all_tif_files,
  Date = ifelse(is.na(mm[, 1]), NA_character_, paste(mm[, 2], mm[, 3], mm[, 4], sep = "-")),
  stringsAsFactors = FALSE
)
file_tbl <- file_tbl[!is.na(file_tbl$Date), ]
dates_available <- sort(unique(file_tbl$Date))
message(sprintf(">>> %d files across %d dates", nrow(file_tbl), length(dates_available)))

dates_to_run <- if (is.null(TEST_N_DATES)) dates_available else head(dates_available, TEST_N_DATES)
if (!is.null(TEST_N_DATES)) {
  message(sprintf(">>> TEST MODE: running only %d date(s): %s",
                  length(dates_to_run), paste(dates_to_run, collapse = ", ")))
}

scale_log <- list()

# 4. Process ONE tile window by window. Returns data.frame(x, y, turbidity) or NULL
process_tile <- function(tile_file, current_date) {
  t_tile <- Sys.time()
  r <- rast(tile_file)
  if (nlyr(r) < 10) stop(sprintf("Tile %s has %d bands (expected 10)", basename(tile_file), nlyr(r)))
  if (nlyr(r) > 10) message(sprintf("      WARNING: %d bands found, using the first 10 as B02..B12", nlyr(r)))
  names(r)[1:10] <- BAND_NAMES
  r <- r[[BAND_NAMES]]

  buf <- buf_all
  if (!same.crs(buf, r)) buf <- project(buf, crs(r))
  buf_tile <- tryCatch(crop(buf, ext(r)), error = function(e) NULL)
  if (is.null(buf_tile) || nrow(buf_tile) == 0) {
    message("      tile does not overlap the corridor: skipped")
    return(NULL)
  }

  # Reflectance scale decided once for the whole tile (consistent across windows)
  t0 <- Sys.time()
  mx_tile <- global(r[["B04"]], "max", na.rm = TRUE)[1, 1]
  tick("tile B04 max", t0)
  if (is.na(mx_tile) || mx_tile <= 0) {
    message("      tile B04 is empty or all zero: skipped")
    return(NULL)
  }
  scale_tile <- if (mx_tile > 2) SCALE_FACTOR else 1
  message(sprintf("      tile B04 max = %.4f -> scale = %s", mx_tile,
                  ifelse(scale_tile == 1, "1 (already reflectance)", "0.0001 (DN)")))
  scale_log[[length(scale_log) + 1]] <<- data.frame(
    Date = current_date, tile = basename(tile_file),
    B04_max = mx_tile, scale = scale_tile, stringsAsFactors = FALSE
  )

  nr <- nrow(r); nc <- ncol(r)
  rs <- res(r)
  row_starts <- seq(1L, nr, by = WIN)
  col_starts <- seq(1L, nc, by = WIN)
  message(sprintf("      tile %s x %s cells -> up to %d windows",
                  format(nr, big.mark = ","), format(nc, big.mark = ","),
                  length(row_starts) * length(col_starts)))

  pts_list  <- list()
  n_win     <- 0L
  n_empty   <- 0L    # windows with no valid (non-nodata) pixels
  n_bright  <- 0L    # windows whose scaled B04 max > 1 (unusual, check)
  t_read <- 0; t_focal <- 0; t_feat <- 0; t_rf <- 0

  for (i in row_starts) {
    for (j in col_starts) {
      i2 <- min(i + WIN - 1L, nr)
      j2 <- min(j + WIN - 1L, nc)

      x1 <- xFromCol(r, j)  - rs[1] / 2
      x2 <- xFromCol(r, j2) + rs[1] / 2
      y2 <- yFromRow(r, i)  + rs[2] / 2
      y1 <- yFromRow(r, i2) - rs[2] / 2
      e_core <- ext(x1, x2, y1, y2)
      e_marg <- extend(e_core, max(rs))   # 1-pixel margin for the focal filter

      bw <- tryCatch(crop(buf_tile, e_marg), error = function(e) NULL)
      if (is.null(bw) || nrow(bw) == 0) next

      # Read + mask window
      t0 <- Sys.time()
      rw <- crop(r, e_marg)
      rw <- mask(rw, bw)

      # GEE nodata (all visible bands = 0) -> NA BEFORE the focal filter,
      # so edge water pixels are not averaged with zeros
      nod <- (rw[["B02"]] == 0) & (rw[["B03"]] == 0) & (rw[["B04"]] == 0)
      rw  <- mask(rw, nod, maskvalues = 1)

      mx <- global(rw[["B04"]], "max", na.rm = TRUE)[1, 1]
      if (is.na(mx)) { n_empty <- n_empty + 1L; next }

      rw <- rw * scale_tile
      if (mx * scale_tile > 1) n_bright <- n_bright + 1L
      t_read <- t_read + as.numeric(difftime(Sys.time(), t0, units = "secs"))

      # 3 x 3 mean filter on raw bands (with margin), then crop to the core window
      t0 <- Sys.time()
      sm <- focal(rw, w = FOCAL_W, fun = "mean", na.policy = "omit", na.rm = TRUE)
      names(sm) <- BAND_NAMES
      core <- crop(sm, e_core)
      t_focal <- t_focal + as.numeric(difftime(Sys.time(), t0, units = "secs"))

      # Fixed water mask; features only for water cells
      t0 <- Sys.time()
      b03 <- core[["B03"]]; b08 <- core[["B08"]]; b11 <- core[["B11"]]
      ndwi_r      <- (b03 - b08) / (b03 + b08 + EPS)
      water_mask  <- (ndwi_r > 0.0) & (b08 < 0.20) & (b11 < 0.15)
      water_cells <- which(values(water_mask, mat = FALSE) == 1)
      if (length(water_cells) == 0) next

      df_b <- as.data.frame(terra::extract(core, water_cells))
      if ("ID" %in% names(df_b)) df_b$ID <- NULL
      df_b <- df_b[, BAND_NAMES, drop = FALSE]

      # Spectral indices and band ratios (same definitions as in model training)
      df_w <- df_b
      df_w$NDWI        <- (df_b$B03 - df_b$B08) / (df_b$B03 + df_b$B08 + EPS)
      df_w$MNDWI       <- (df_b$B03 - df_b$B11) / (df_b$B03 + df_b$B11 + EPS)
      df_w$NDVI        <- (df_b$B08 - df_b$B04) / (df_b$B08 + df_b$B04 + EPS)
      df_w$NDCI        <- (df_b$B05 - df_b$B04) / (df_b$B05 + df_b$B04 + EPS)
      df_w$NDTI        <- (df_b$B04 - df_b$B03) / (df_b$B04 + df_b$B03 + EPS)
      df_w$Blue_Green  <- df_b$B02 / (df_b$B03 + EPS)
      df_w$Green_Red   <- df_b$B03 / (df_b$B04 + EPS)
      df_w$Red_Green   <- df_b$B04 / (df_b$B03 + EPS)
      df_w$RedEdge_Red <- df_b$B05 / (df_b$B04 + EPS)
      df_w$NIR_Red     <- df_b$B08 / (df_b$B04 + EPS)
      df_w <- df_w[, FEATURE_NAMES, drop = FALSE]

      ok <- stats::complete.cases(df_w)
      if (!any(ok)) next
      water_cells <- water_cells[ok]
      df_w        <- df_w[ok, , drop = FALSE]
      xy          <- xyFromCell(core, water_cells)
      t_feat <- t_feat + as.numeric(difftime(Sys.time(), t0, units = "secs"))

      # Random Forest prediction (chunked to limit memory)
      t0 <- Sys.time()
      n <- nrow(df_w)
      preds <- numeric(n)
      for (s in seq(1, n, by = CHUNK_SIZE)) {
        e <- min(s + CHUNK_SIZE - 1, n)
        preds[s:e] <- as.numeric(predict(rf_model, newdata = df_w[s:e, , drop = FALSE]))
      }
      t_rf <- t_rf + as.numeric(difftime(Sys.time(), t0, units = "secs"))

      pts_list[[length(pts_list) + 1]] <- data.frame(x = xy[, 1], y = xy[, 2], turbidity = preds)
      n_win <- n_win + 1L
    }
  }

  message(sprintf("      windows: empty/nodata skipped = %d | scaled B04 max > 1 = %d",
                  n_empty, n_bright))
  if (n_bright > 0) {
    message("      NOTE: some windows have reflectance B04 > 1 (cloud/bright target or scale problem). Check.")
  }

  if (length(pts_list) == 0) {
    message("      no water pixels in this tile")
    return(NULL)
  }

  pts <- bind_rows(pts_list)
  message(sprintf("      %d windows with water | %s water pixels", n_win, format(nrow(pts), big.mark = ",")))
  message(sprintf("      time: read+mask %.1f s | focal %.1f s | features %.1f s | RF %.1f s | tile total %.1f s",
                  t_read, t_focal, t_feat, t_rf,
                  as.numeric(difftime(Sys.time(), t_tile, units = "secs"))))
  pts
}

# 5. Write sparse points (x, y, value) as a GeoTIFF, row block by row block
write_sparse_raster <- function(df, ref_file, out_tif) {
  ref <- rast(ref_file)
  rs  <- res(ref)
  e_pts <- ext(min(df$x) - rs[1], max(df$x) + rs[1], min(df$y) - rs[2], max(df$y) + rs[2])
  e_al  <- align(e_pts, ref, snap = "out")
  tmpl  <- rast(extent = e_al, resolution = rs, crs = crs(ref))
  names(tmpl) <- "Turbidity_NTU"
  nc <- ncol(tmpl)

  cells <- cellFromXY(tmpl, cbind(df$x, df$y))
  keep  <- !is.na(cells)
  cells <- cells[keep]
  vals  <- df$turbidity[keep]
  ord   <- order(cells)
  cells <- cells[ord]
  vals  <- vals[ord]

  tmp_out <- sub("\\.tif$", "_tmp.tif", out_tif)
  b <- writeStart(tmpl, tmp_out, overwrite = TRUE, datatype = "FLT4S",
                  gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES"))
  for (k in seq_len(b$n)) {
    lo <- (b$row[k] - 1) * nc + 1
    hi <- (b$row[k] + b$nrows[k] - 1) * nc
    a  <- findInterval(lo - 1, cells) + 1
    z  <- findInterval(hi, cells)
    v  <- rep(NA_real_, b$nrows[k] * nc)
    if (z >= a) v[cells[a:z] - lo + 1] <- vals[a:z]
    writeValues(tmpl, v, b$row[k], b$nrows[k])
  }
  tmpl <- writeStop(tmpl)

  if (!file.rename(tmp_out, out_tif)) {
    file.copy(tmp_out, out_tif, overwrite = TRUE)
    unlink(tmp_out)
  }
  invisible(TRUE)
}

# 6. Process one date (all tiles) -> map + longitudinal profile
process_single_date <- function(current_date, out_map_tif, profile_rds) {
  t_date <- Sys.time()
  shards <- file_tbl$file[file_tbl$Date == current_date]
  message(sprintf("   - %d tile(s) for this date", length(shards)))

  pts_list <- list()
  for (i in seq_along(shards)) {
    message(sprintf("   - Tile %d/%d: %s", i, length(shards), basename(shards[i])))
    res <- process_tile(shards[i], current_date)
    if (!is.null(res)) pts_list[[length(pts_list) + 1]] <- res
    gc(verbose = FALSE)
  }

  if (length(pts_list) == 0) {
    message("   WARNING: no valid water pixels on this date.")
    saveRDS(NULL, profile_rds)
    return(NULL)
  }

  pts <- bind_rows(pts_list)
  message(sprintf("   - Total water pixels for %s: %s", current_date, format(nrow(pts), big.mark = ",")))

  t6 <- Sys.time()
  write_sparse_raster(pts, shards[1], out_map_tif)
  tick("write raster", t6)

  ref <- rast(shards[1])
  ll  <- project(cbind(pts$x, pts$y), from = crs(ref), to = "EPSG:4326")
  pts$latitude <- ll[, 2]

  prof_data <- pts %>%
    mutate(lat_bin = round(latitude, 3)) %>%
    group_by(lat_bin) %>%
    summarise(
      mean_turbidity   = mean(turbidity, na.rm = TRUE),
      median_turbidity = median(turbidity, na.rm = TRUE),
      min_turbidity    = min(turbidity, na.rm = TRUE),
      max_turbidity    = max(turbidity, na.rm = TRUE),
      q25              = quantile(turbidity, 0.25, na.rm = TRUE),
      q75              = quantile(turbidity, 0.75, na.rm = TRUE),
      pixel_count      = n(),
      .groups          = "drop"
    ) %>%
    mutate(
      Date = current_date,
      Year = as.integer(substr(current_date, 1, 4)),
      within_validated_domain = lat_bin >= VALIDATED_SOUTH_BOUND
    )
  saveRDS(prof_data, profile_rds)

  time_taken <- round(as.numeric(difftime(Sys.time(), t_date, units = "secs")), 1)
  message(sprintf("OK: date %s finished in %s seconds.", current_date, time_taken))
  return(prof_data)
}

# 7. Main loop (finished dates are skipped -> the script can be stopped and restarted)
error_rows <- list()
for (k in seq_along(dates_to_run)) {
  current_date <- dates_to_run[k]
  out_map_tif  <- file.path(output_maps, paste0("turbidity_map_", current_date, ".tif"))
  profile_rds  <- file.path(profile_dir,  paste0("profile_", current_date, ".rds"))

  # Skip finished dates, including "no water" dates (profile = NULL, no map)
  if (file.exists(profile_rds)) {
    pr <- readRDS(profile_rds)
    if (is.null(pr) || file.exists(out_map_tif)) {
      message(sprintf("[%d/%d] %s already complete (skip).", k, length(dates_to_run), current_date))
      next
    }
  }

  message(sprintf("\n[%d/%d] Processing date: %s", k, length(dates_to_run), current_date))
  res <- tryCatch({
    process_single_date(current_date, out_map_tif, profile_rds)
    list(status = "ok")
  }, error = function(e) {
    list(status = "error", message = conditionMessage(e))
  })

  if (identical(res$status, "error")) {
    message(sprintf("ERROR on %s: %s", current_date, res$message))
    error_rows[[length(error_rows) + 1]] <- data.frame(
      Date = current_date, error_message = res$message, stringsAsFactors = FALSE
    )
  }
  suppressWarnings(tmpFiles(current = TRUE, remove = TRUE))
  gc(verbose = FALSE)
}

# 8. Merge profiles + logs
rds_files <- list.files(profile_dir, pattern = "^profile_.*\\.rds$", full.names = TRUE)
profiles  <- Filter(Negate(is.null), lapply(rds_files, readRDS))
if (length(profiles) > 0) {
  combined_df <- bind_rows(profiles) %>% arrange(Date, lat_bin)
  write.csv(combined_df, summary_csv, row.names = FALSE)
  message(sprintf("\nDone. Summary table (%d dates) saved to:\n%s",
                  length(unique(combined_df$Date)), summary_csv))
}
if (length(scale_log) > 0) {
  sl <- bind_rows(scale_log)
  if (file.exists(scale_log_csv)) {
    old <- read.csv(scale_log_csv, stringsAsFactors = FALSE)
    sl  <- distinct(bind_rows(old, sl), Date, tile, .keep_all = TRUE)
  }
  write.csv(sl, scale_log_csv, row.names = FALSE)
  message(sprintf("Tile scale log saved to:\n%s", scale_log_csv))
}
if (length(error_rows) > 0) {
  write.csv(bind_rows(error_rows), error_log_csv, row.names = FALSE)
  message(sprintf("Errors saved to:\n%s", error_log_csv))
}
