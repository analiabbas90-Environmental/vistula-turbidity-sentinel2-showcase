# ==============================================================================
# train_validate_rf_buffered_loso.R
# Vistula River turbidity from Sentinel-2 - Random Forest training and validation
#
# Author : Abbas Anali (MSc thesis, University of Milan)
# Purpose: Train Random Forest models that predict in-situ turbidity (NTU) from
#          Sentinel-2 L2A match-ups (10 bands + 10 spectral indices) and
#          validate them with designs of increasing strictness:
#            1. image-grouped 80/20 split (no image in both train and test)
#            2. leave-one-station-out (LOSO)
#            3. BUFFERED LOSO: all records within BUFFER_RADIUS_M of the test
#               station are removed from training (headline design; avoids
#               spatial leakage between nearby stations)
#            4. temporal hold-out (train <= 2022, test 2023-2024)
#            5. 20 repeated image-grouped splits (spread of the metrics)
#          Two model types are compared:
#            RF_raw        RF on turbidity (NTU)
#            RF_log_smear  RF on log(turbidity), back-transformed with the
#                          Duan smearing factor (from out-of-bag residuals)
#          Finally, the models are trained on all records for mapping
#          (see predict_turbidity_maps.R).
#
# Input (not included in this repository; in-situ data belong to the provider):
#   data/matchups.csv  one row per match-up with the columns
#     record_id, image_id, sampling_date, latitude, longitude, turbidity,
#     B02 B03 B04 B05 B06 B07 B08 B8A B11 B12,
#     NDWI MNDWI NDVI NDCI NDTI Blue_Green Green_Red Red_Green RedEdge_Red NIR_Red
#
# Outputs (outputs/validation/):
#   predictions_long_all_validations.csv, model_metrics_raw_vs_log.csv,
#   table_per_station.csv, repeated_image_splits_*.csv,
#   plot_observed_vs_predicted_buffered_LOSO.png, plot_repeated_splits_R2.png,
#   models/rf_turbidity.rds (raw), models/rf_turbidity_log.rds (log),
#   final_model_info.csv, feature_importance_final.csv, summary.txt
#
# R packages: randomForest, dplyr, ggplot2
# ==============================================================================

BASE_DIR  <- "."
DATA_FILE <- file.path(BASE_DIR, "data", "matchups.csv")
OUT_DIR   <- file.path(BASE_DIR, "outputs", "validation")
MODEL_DIR <- file.path(BASE_DIR, "models")
dir.create(OUT_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(MODEL_DIR, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------
# 0. packages
# ------------------------------------------------------------
suppressPackageStartupMessages({
  library(randomForest)
  library(dplyr)
  library(ggplot2)
})

# ------------------------------------------------------------
# 1. settings
# ------------------------------------------------------------
SEED            <- 42
NTREE_MAIN      <- 1000
NTREE_LOSO      <- 500
MTRY_FINAL      <- 3      # selected beforehand by image-grouped cross-validation
MIN_STATION_N   <- 5      # stations with fewer records are not used as LOSO test folds
MIN_N_R2        <- 100    # per-station R2 reported only for N >= 100
BUFFER_RADIUS_M <- 1000   # buffered LOSO radius
N_REPEATS       <- 20     # repeated image-grouped splits

predictors <- c(
  "B02", "B03", "B04", "B05", "B06", "B07", "B08", "B8A", "B11", "B12",
  "NDWI", "MNDWI", "NDVI", "NDCI", "NDTI",
  "Blue_Green", "Green_Red", "Red_Green", "RedEdge_Red", "NIR_Red"
)
MODELS_PLOT <- c("RF_raw", "RF_log_smear")

# ------------------------------------------------------------
# 2. helper functions
# ------------------------------------------------------------
calc_metrics <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]
  n <- length(obs)
  r2 <- NA_real_; slope <- NA_real_; intercept <- NA_real_
  if (n > 2 && var(obs) > 0) {
    r2 <- 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
    cf <- coef(lm(pred ~ obs))
    intercept <- unname(cf[1]); slope <- unname(cf[2])
  }
  data.frame(
    N         = n,
    R2        = round(r2, 3),
    RMSE      = round(sqrt(mean((obs - pred)^2)), 2),
    MAE       = round(mean(abs(obs - pred)), 2),
    Bias      = round(mean(pred - obs), 2),
    Slope     = round(slope, 3),          # slope < 1 = range compression
    Intercept = round(intercept, 2),
    Mean_obs  = round(mean(obs), 1),
    Mean_pred = round(mean(pred), 1),
    SD_obs    = round(if (n > 1) sd(obs) else NA_real_, 2),
    SD_pred   = round(if (n > 1) sd(pred) else NA_real_, 2),
    SD_ratio  = round(if (n > 1 && sd(obs) > 0) sd(pred) / sd(obs) else NA_real_, 3),
    stringsAsFactors = FALSE
  )
}

haversine_m <- function(lon1, lat1, lon2, lat2) {
  R  <- 6371000
  p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  dp <- (lat2 - lat1) * pi / 180; dl <- (lon2 - lon1) * pi / 180
  a  <- sin(dp / 2)^2 + cos(p1) * cos(p2) * sin(dl / 2)^2
  2 * R * atan2(sqrt(a), sqrt(1 - a))
}

# fit raw and log models with the same seed
fit_both <- function(train, ntree, importance = FALSE) {
  set.seed(SEED)
  rf_raw <- randomForest(x = train[, predictors], y = train$turbidity,
                         ntree = ntree, mtry = MTRY_FINAL, importance = importance)
  set.seed(SEED)
  rf_log <- randomForest(x = train[, predictors], y = log(train$turbidity),
                         ntree = ntree, mtry = MTRY_FINAL, importance = importance)
  # Duan smearing factor from out-of-bag residuals on the log scale
  smear <- mean(exp(log(train$turbidity) - rf_log$predicted), na.rm = TRUE)
  list(raw = rf_raw, log = rf_log, smear = smear)
}

pred_both <- function(m, newdata) {
  p_log <- predict(m$log, newdata[, predictors])
  data.frame(RF_raw       = predict(m$raw, newdata[, predictors]),
             RF_log_naive = exp(p_log),              # = median on the original scale
             RF_log_smear = exp(p_log) * m$smear)    # = mean on the original scale
}

to_long <- function(pred_df, d, validation) {
  do.call(rbind, lapply(names(pred_df), function(mn) {
    data.frame(validation = validation, model = mn, record_id = d$record_id,
               station = d$station_id, year = d$sampling_year,
               obs = d$turbidity, pred = pred_df[[mn]], stringsAsFactors = FALSE)
  }))
}

# ------------------------------------------------------------
# 3. load data
# ------------------------------------------------------------
if (!file.exists(DATA_FILE)) stop("Input file not found: ", DATA_FILE)

df <- read.csv(DATA_FILE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
cat("Rows loaded:", nrow(df), "| unique images:", length(unique(df$image_id)), "\n")

needed <- c("record_id", "turbidity", "longitude", "latitude", "image_id", "sampling_date", predictors)
missing_cols <- setdiff(needed, names(df))
if (length(missing_cols) > 0) stop("Missing columns: ", paste(missing_cols, collapse = ", "))

df$sampling_year <- as.numeric(substr(df$sampling_date, 1, 4))
# station id from coordinates rounded to 0.001 deg (records of one station share it)
df$station_id    <- paste0("ST_", round(df$longitude, 3), "_", round(df$latitude, 3))

df_A <- df[complete.cases(df[, c("turbidity", "longitude", "latitude", predictors)]), ]
if (any(duplicated(df_A$record_id))) stop("Duplicated record_id in input.")
if (any(df_A$turbidity <= 0)) stop("Turbidity <= 0 found: log model not possible.")
cat("Modelling rows:", nrow(df_A), "| images:", length(unique(df_A$image_id)), "\n")

st_counts <- df_A %>% count(station_id, name = "N") %>% arrange(desc(N))
stations  <- st_counts$station_id[st_counts$N >= MIN_STATION_N]

LOSO_NAME <- paste0("LOSO_", length(stations), "_stations")
BUF_NAME  <- paste0("LOSO_buffered_", BUFFER_RADIUS_M, "m")

# ------------------------------------------------------------
# 4. image-grouped split
# ------------------------------------------------------------
set.seed(SEED)
all_images   <- unique(df_A$image_id)
train_images <- sample(all_images, size = floor(0.80 * length(all_images)))
cat("Image split:", length(train_images), "train /", length(all_images) - length(train_images), "test images\n")

# ------------------------------------------------------------
# 5. validations (raw + log models)
# ------------------------------------------------------------
pred_all <- list()

cat("\n[1/5] image-grouped 80/20 split ...\n")
tr <- df_A[df_A$image_id %in% train_images, ]
te <- df_A[!df_A$image_id %in% train_images, ]
m_split <- fit_both(tr, NTREE_MAIN, importance = TRUE)
pred_all$split <- to_long(pred_both(m_split, te), te, "image_split_80_20")

cat("[2/5] LOSO + buffered LOSO over", length(stations), "stations ...\n")
for (st in stations) {
  cat("   ", st, "\n")
  test_st <- df_A[df_A$station_id == st, ]
  # plain LOSO: all other stations in training
  m_l <- fit_both(df_A[df_A$station_id != st, ], NTREE_LOSO)
  pred_all[[paste0("loso_", st)]] <- to_long(pred_both(m_l, test_st), test_st, LOSO_NAME)
  # buffered LOSO: drop every record within BUFFER_RADIUS_M of the test station
  dist_m <- haversine_m(df_A$longitude, df_A$latitude, mean(test_st$longitude), mean(test_st$latitude))
  m_b <- fit_both(df_A[dist_m > BUFFER_RADIUS_M, ], NTREE_LOSO)
  pred_all[[paste0("buf_", st)]] <- to_long(pred_both(m_b, test_st), test_st, BUF_NAME)
}

cat("[3/5] temporal hold-out (train 2019-2022, test 2023-2024) ...\n")
tr_t <- df_A[df_A$sampling_year <= 2022, ]
te_t <- df_A[df_A$sampling_year >= 2023, ]
if (nrow(te_t) > 0) {
  m_t <- fit_both(tr_t, NTREE_MAIN)
  pt  <- to_long(pred_both(m_t, te_t), te_t, "temporal_2023_2024")
  pred_all$temporal <- pt
  for (yr in c(2023, 2024)) {
    sub <- pt[pt$year == yr, ]
    if (nrow(sub) >= 5 * 3) {
      sub$validation <- paste0("temporal_year_", yr)
      pred_all[[paste0("temporal_", yr)]] <- sub
    }
  }
}

pred_long <- do.call(rbind, pred_all)
rownames(pred_long) <- NULL
write.csv(pred_long, file.path(OUT_DIR, "predictions_long_all_validations.csv"), row.names = FALSE)

VAL_LEVELS <- c("image_split_80_20", LOSO_NAME, BUF_NAME,
                "temporal_2023_2024", "temporal_year_2023", "temporal_year_2024")

metrics <- pred_long %>%
  group_by(validation, model) %>%
  group_modify(~ calc_metrics(.x$obs, .x$pred)) %>%
  ungroup() %>%
  mutate(validation = factor(validation, levels = VAL_LEVELS)) %>%
  arrange(validation, model) %>%
  mutate(validation = as.character(validation))
write.csv(metrics, file.path(OUT_DIR, "model_metrics_raw_vs_log.csv"), row.names = FALSE)
cat("\n================ METRICS ================\n")
print(as.data.frame(metrics[, c("validation", "model", "N", "R2", "RMSE", "MAE", "Bias", "Slope", "SD_ratio")]))

# ------------------------------------------------------------
# 6. per-station table (LOSO designs)
# ------------------------------------------------------------
station_tab <- pred_long %>%
  filter(validation %in% c(LOSO_NAME, BUF_NAME)) %>%
  group_by(validation, model, station) %>%
  group_modify(~ calc_metrics(.x$obs, .x$pred)) %>%
  ungroup() %>%
  mutate(R2_reported = ifelse(N >= MIN_N_R2, R2, NA_real_)) %>%
  arrange(validation, model, desc(N))
write.csv(station_tab, file.path(OUT_DIR, "table_per_station.csv"), row.names = FALSE)

buf_long <- pred_long %>% filter(validation == BUF_NAME, model %in% MODELS_PLOT)
p_ovp <- ggplot(buf_long, aes(x = obs, y = pred)) +
  geom_point(alpha = 0.4, size = 1.4, colour = "#2c7fb8") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "red") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.7) +
  facet_wrap(~ model) +
  coord_equal() +
  theme_bw(base_size = 12) +
  labs(title = paste0("Observed vs predicted turbidity (buffered LOSO ", BUFFER_RADIUS_M, " m)"),
       subtitle = "Red dashed = 1:1 line; black = fitted line (slope < 1 = range compression)",
       x = "In-situ turbidity (NTU)", y = "Predicted turbidity (NTU)")
ggsave(file.path(OUT_DIR, "plot_observed_vs_predicted_buffered_LOSO.png"), p_ovp, width = 11, height = 5.5, dpi = 300)

# ------------------------------------------------------------
# 7. repeated image-grouped splits
# ------------------------------------------------------------
cat("\n[4/5] repeated image-grouped splits (", N_REPEATS, ") ...\n")
rep_res <- data.frame()
for (r in seq_len(N_REPEATS)) {
  set.seed(SEED + r)
  tr_img <- sample(all_images, size = floor(0.80 * length(all_images)))
  tr_r <- df_A[df_A$image_id %in% tr_img, ]
  te_r <- df_A[!df_A$image_id %in% tr_img, ]
  m_r  <- fit_both(tr_r, NTREE_LOSO)
  p_r  <- pred_both(m_r, te_r)
  for (mn in names(p_r)) {
    rep_res <- rbind(rep_res, cbind(data.frame(repeat_id = r, model = mn, stringsAsFactors = FALSE),
                                    calc_metrics(te_r$turbidity, p_r[[mn]])))
  }
}
write.csv(rep_res, file.path(OUT_DIR, "repeated_image_splits_all.csv"), row.names = FALSE)

rep_summary <- rep_res %>%
  group_by(model) %>%
  summarise(n_repeats  = n(),
            R2_mean    = round(mean(R2), 3),  R2_sd = round(sd(R2), 3),
            R2_q025    = round(quantile(R2, 0.025), 3), R2_q975 = round(quantile(R2, 0.975), 3),
            RMSE_mean  = round(mean(RMSE), 2), RMSE_sd = round(sd(RMSE), 2),
            Bias_mean  = round(mean(Bias), 2),
            Slope_mean = round(mean(Slope), 3),
            SD_ratio_mean = round(mean(SD_ratio), 3), .groups = "drop")
write.csv(rep_summary, file.path(OUT_DIR, "repeated_image_splits_summary.csv"), row.names = FALSE)

p_rep <- ggplot(rep_res, aes(x = model, y = R2)) +
  geom_boxplot(fill = "#9ecae1", outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6, size = 1.6) +
  theme_bw(base_size = 12) +
  labs(title = paste0("R2 over ", N_REPEATS, " repeated image-grouped 80/20 splits"),
       x = NULL, y = "Test R2")
ggsave(file.path(OUT_DIR, "plot_repeated_splits_R2.png"), p_rep, width = 6.5, height = 4.5, dpi = 300)

# ------------------------------------------------------------
# 8. FINAL models on all records (used for mapping)
# ------------------------------------------------------------
cat("[5/5] final models on all", nrow(df_A), "rows ...\n")
m_final <- fit_both(df_A, NTREE_MAIN, importance = TRUE)
saveRDS(m_final$raw, file.path(MODEL_DIR, "rf_turbidity.rds"))
saveRDS(m_final$log, file.path(MODEL_DIR, "rf_turbidity_log.rds"))

oob_raw <- calc_metrics(df_A$turbidity, m_final$raw$predicted)
oob_log <- calc_metrics(df_A$turbidity, exp(m_final$log$predicted) * m_final$smear)

final_info <- data.frame(
  item = c("training_rows", "training_images", "predictors", "ntree", "mtry",
           "log_smearing_factor",
           "OOB_R2_raw (not grouped, optimistic)", "OOB_R2_log_smear (not grouped, optimistic)"),
  value = c(nrow(df_A), length(unique(df_A$image_id)), paste(predictors, collapse = " "),
            NTREE_MAIN, MTRY_FINAL, sprintf("%.5f", m_final$smear),
            oob_raw$R2, oob_log$R2),
  stringsAsFactors = FALSE
)
write.csv(final_info, file.path(OUT_DIR, "final_model_info.csv"), row.names = FALSE)

imp_raw <- as.data.frame(importance(m_final$raw)); imp_raw$Feature <- rownames(imp_raw)
imp_log <- as.data.frame(importance(m_final$log)); imp_log$Feature <- rownames(imp_log)
imp_final <- merge(imp_raw[, c("Feature", "%IncMSE")], imp_log[, c("Feature", "%IncMSE")],
                   by = "Feature", suffixes = c("_raw", "_log"))
imp_final <- imp_final[order(-imp_final$`%IncMSE_raw`), ]
write.csv(imp_final, file.path(OUT_DIR, "feature_importance_final.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 9. text summary
# ------------------------------------------------------------
fmt_m <- function(r) sprintf("  %-24s %-13s N=%4d R2=%6.3f RMSE=%6.2f MAE=%6.2f Bias=%6.2f Slope=%6.3f SDratio=%5.3f",
                             r$validation, r$model, r$N, r$R2, r$RMSE, r$MAE, r$Bias, r$Slope, r$SD_ratio)

summary_lines <- c(
  "train_validate_rf_buffered_loso.R",
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  sprintf("Rows=%d images=%d stations(N>=%d)=%d | mtry=%d | buffer=%d m",
          nrow(df_A), length(all_images), MIN_STATION_N, length(stations), MTRY_FINAL, BUFFER_RADIUS_M),
  "",
  "METRICS (Slope = slope of predicted ~ observed; SDratio = SD(pred)/SD(obs)):",
  sapply(seq_len(nrow(metrics)), function(i) fmt_m(metrics[i, ])),
  "",
  paste0("REPEATED IMAGE-GROUPED SPLITS (", N_REPEATS, " repeats):"),
  sapply(seq_len(nrow(rep_summary)), function(i) {
    r <- rep_summary[i, ]
    sprintf("  %-13s R2 mean=%.3f SD=%.3f 95%%=[%.3f, %.3f] | RMSE mean=%.2f",
            r$model, r$R2_mean, r$R2_sd, r$R2_q025, r$R2_q975, r$RMSE_mean)
  }),
  "",
  "FINAL MODELS (trained on all rows):",
  sprintf("  raw OOB R2=%.3f | log OOB R2=%.3f (OOB is not image-grouped -> optimistic)", oob_raw$R2, oob_log$R2),
  "",
  paste("All outputs in:", OUT_DIR)
)
writeLines(summary_lines, file.path(OUT_DIR, "summary.txt"), useBytes = TRUE)
cat("\n", paste(summary_lines, collapse = "\n"), "\n")

