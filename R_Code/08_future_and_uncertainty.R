# =============================================================================
# Macoma (Limecola) balthica: projection, uncertainty and extrapolation, following the
# workflow of Dragonetti et al. (2026, Conserv. Biol. 40: e70339):
#   biomod2 ensemble (median) + coefficient of variation as uncertainty;
#   algorithms kept only if held-out Boyce >= 0.5; MESS for extrapolation;
#   scenario projections and change in suitable area (as BIOMOD_RangeSize).
#
# Adapted to an intertidal species:
#   A. 2015 ensemble (elevation, grain size, salinity), leave-one-basin-out filter.
#   B. MESS for each held-out basin: is the Ems failure an extrapolation problem?
#   C. "Future" = illustrative sea-level-rise scenarios (+0.25 m, +0.80 m), applied as a
#      loss of elevation relative to the tide with NO sediment accretion and all other
#      variables fixed: a worst case for a static flat, not a forecast.
#   D. A projection that can be checked: trained on 2009-2011, projected to 2020-2022
#      with year-matched salinity, compared with what was observed.
# Dispersal: M. balthica has pelagic larvae that connect tidal basins, so full dispersal
# within the study area is assumed (no dispersal buffer as in Dragonetti et al.).
#
# Author: Mitra Naeimi
# Run from the project root:  Rscript R_Code/08_future_and_uncertainty.R
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)
  library(biomod2)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
source("R_Code/sdm_helpers.R")
out <- "outputs/future_uncertainty"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(2015)

sp_id  <- 59
preds  <- c("elevation", "median_grain_size", "salinity")
# ANN is left out: it failed in every run with salinity (05-07, "single value predicted").
algos  <- c("GLM", "GAM", "GBM", "RF", "MAXNET", "XGBOOST")
slr    <- c(low = 0.25, high = 0.80)   # illustrative; check against KNMI'23 before citing


# ---- 1. Data 2009-2022 with year-matched salinity ---------------------------
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))
pa <- samples[samples$year %in% 2009:2022, ]
pa$present <- as.integer(pa$sample_id %in% biota$sample_id[biota$sibes_id == sp_id])
dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
pa$elevation <- extract(dem, as.matrix(pa[, c("x", "y")]))[, 1]

sal <- rast("data/env/cmems_salinity_wadden_2009_2022.nc")
sal_year <- format(time(sal), "%Y")
pa$salinity <- NA_real_
for (y in unique(pa$year)) {
  i <- which(pa$year == y)
  pa$salinity[i] <- nearest_water(mean(sal[[sal_year == as.character(y)]]),
                                  as.matrix(pa[i, c("x", "y")]))$value
}
pa <- pa[complete.cases(pa[, preds]), ]
d  <- pa[pa$year == 2015, ]
cat("2015 records:", nrow(d), " presences:", sum(d$present), "\n")


# ---- 2. A. Ensemble 2015: leave-one-basin-out filter + full models ----------
bm_data <- BIOMOD_FormatingData(resp.var = d$present, expl.var = d[, preds],
                                resp.xy = d[, c("x", "y")], resp.name = "Mac2015")
basins <- sort(unique(d$tidal_basin_name))
cv_tab <- sapply(basins, function(b) d$tidal_basin_name != b)
colnames(cv_tab) <- paste0("_allData_RUN", seq_along(basins))
cv_tab <- cbind(cv_tab, "_allData_allRun" = TRUE)

bm_mod <- BIOMOD_Modeling(bm.format = bm_data, modeling.id = "future", models = algos,
                          CV.strategy = "user.defined", CV.user.table = cv_tab,
                          CV.do.full.models = TRUE,
                          metric.eval = c("TSS", "AUCroc", "BOYCE"),
                          var.import = 0, seed.val = 2015)
ev <- get_evaluations(bm_mod)
held <- ev[ev$run != "allRun" & ev$metric.eval == "BOYCE", ]
boyce_algo <- tapply(held$validation, held$algo, mean, na.rm = TRUE)
kept <- names(boyce_algo)[boyce_algo >= 0.5]
cat("\nMean held-out Boyce per algorithm:\n"); print(round(boyce_algo, 3))
cat("Algorithms kept (Boyce >= 0.5):", paste(kept, collapse = ", "), "\n")

full_models <- get_built_models(bm_mod, run = "allRun", algo = kept)

# Ensemble = median of the kept full models; uncertainty = coefficient of variation.
project_df <- function(env, name) {
  pr <- BIOMOD_Projection(bm.mod = bm_mod, proj.name = name, new.env = env[, preds],
                          new.env.xy = env[, c("x", "y")], models.chosen = full_models,
                          build.clamping.mask = FALSE)
  p <- get_predictions(pr)
  w <- tapply(p$pred, list(p$points, p$algo), mean) / 1000
  data.frame(median = apply(w, 1, median),
             cv = apply(w, 1, sd) / pmax(apply(w, 1, mean), 1e-6))
}
cur <- project_df(d, "current")
th  <- best_threshold(d$present, cur$median)
cur$suitable <- cur$median >= th
cat("\nPresence threshold (max TSS, 2015):", th, "\n")
cat("Uncertainty (CV across algorithms): median", round(median(cur$cv), 3),
    " 95th percentile", round(quantile(cur$cv, 0.95), 3), "\n")


# ---- 3. B. MESS for each held-out basin --------------------------------------
mess_basin <- do.call(rbind, lapply(basins, function(b) {
  m <- mess_points(d[d$tidal_basin_name != b, preds], d[d$tidal_basin_name == b, preds])
  data.frame(basin = b, n = nrow(m), share_negative = round(mean(m$mess < 0), 3),
             median_mess = round(median(m$mess), 1),
             main_variable = names(sort(table(m$most_dissimilar), decreasing = TRUE))[1])
}))
cat("\nB. MESS, held-out basin vs the other eleven (negative = extrapolation):\n")
print(mess_basin, row.names = FALSE)
write.csv(mess_basin, file.path(out, "mess_by_heldout_basin.csv"), row.names = FALSE)


# ---- 4. C. Sea-level-rise scenarios ------------------------------------------
scen_rows <- list(); scen_pred <- list()
for (s in names(slr)) {
  fut <- d; fut$elevation <- fut$elevation - slr[[s]]
  pf  <- project_df(fut, paste0("slr_", s))
  pf$suitable <- pf$median >= th
  m   <- mess_points(d[, preds], fut[, preds])
  lost <- sum(cur$suitable & !pf$suitable); gained <- sum(!cur$suitable & pf$suitable)
  n_cur <- sum(cur$suitable)
  scen_rows[[s]] <- data.frame(
    scenario = paste0(s, " (+", slr[[s]], " m)"),
    suitable_now = n_cur, suitable_future = sum(pf$suitable),
    lost = lost, gained = gained, stable = sum(cur$suitable & pf$suitable),
    pct_lost = round(100 * lost / n_cur, 1), pct_gained = round(100 * gained / n_cur, 1),
    pct_change = round(100 * (sum(pf$suitable) - n_cur) / n_cur, 1),
    median_cv = round(median(pf$cv), 3),
    pct_stations_extrapolated = round(100 * mean(m$mess < 0), 1))
  scen_pred[[s]] <- pf
}
scen <- do.call(rbind, scen_rows); rownames(scen) <- NULL
cat("\nC. Sea-level-rise scenarios (stations, threshold from 2015):\n"); print(scen, row.names = FALSE)
write.csv(scen, file.path(out, "slr_range_change.csv"), row.names = FALSE)

# Change per basin, high scenario
d$change_high <- ifelse(cur$suitable & !scen_pred$high$suitable, "lost",
                 ifelse(!cur$suitable & scen_pred$high$suitable, "gained",
                 ifelse(cur$suitable, "stable suitable", "stable unsuitable")))
cat("\nHigh scenario, stations per basin:\n")
print(table(d$tidal_basin_name, d$change_high))


# ---- 5. D. A checkable projection: 2009-2011 -> 2020-2022 --------------------
early <- pa[pa$year %in% 2009:2011, ]; late <- pa[pa$year %in% 2020:2022, ]
bmT <- BIOMOD_FormatingData(resp.var = early$present, expl.var = early[, preds],
                            resp.xy = early[, c("x", "y")], resp.name = "MacEarly")
mT  <- BIOMOD_Modeling(bm.format = bmT, modeling.id = "early", models = kept,
                       CV.strategy = "random", CV.nb.rep = 1, CV.perc = 0.8,
                       CV.do.full.models = TRUE, metric.eval = c("TSS"),
                       var.import = 0, seed.val = 2015)
projT <- function(env, name) {
  pr <- BIOMOD_Projection(bm.mod = mT, proj.name = name, new.env = env[, preds],
                          new.env.xy = env[, c("x", "y")],
                          models.chosen = get_built_models(mT, run = "allRun"),
                          build.clamping.mask = FALSE)
  p <- get_predictions(pr)
  apply(tapply(p$pred, list(p$points, p$algo), mean) / 1000, 1, median)
}
pE <- projT(early, "early"); pL <- projT(late, "late")
thT <- best_threshold(early$present, pE)
check <- data.frame(
  period = c("2009-2011", "2020-2022"),
  observed_prevalence = c(mean(early$present), mean(late$present)),
  predicted_mean_suitability = c(mean(pE), mean(pL)),
  predicted_share_suitable = c(mean(pE >= thT), mean(pL >= thT)),
  AUC = c(auc(early$present, pE), auc(late$present, pL)))
check[, -1] <- round(check[, -1], 3)
cat("\nD. Projection 2009-2011 -> 2020-2022, predicted vs observed:\n"); print(check, row.names = FALSE)
write.csv(check, file.path(out, "checkable_projection.csv"), row.names = FALSE)

bas <- merge(aggregate(cbind(obs_early = present) ~ tidal_basin_name, early, mean),
             aggregate(cbind(obs_late = present) ~ tidal_basin_name, late, mean))
bas <- merge(bas, aggregate(cbind(pred_early = pE) ~ tidal_basin_name, early, mean))
bas <- merge(bas, aggregate(cbind(pred_late = pL) ~ tidal_basin_name, late, mean))
bas$obs_change  <- bas$obs_late - bas$obs_early
bas$pred_change <- bas$pred_late - bas$pred_early
bas[, -1] <- round(bas[, -1], 3)
r_change <- cor(bas$obs_change, bas$pred_change, method = "spearman")
cat("\nChange per basin, observed vs predicted (Spearman r =", round(r_change, 2), "):\n")
print(bas[order(bas$obs_change), ], row.names = FALSE)
write.csv(bas, file.path(out, "checkable_projection_by_basin.csv"), row.names = FALSE)


# ---- 6. Figures -------------------------------------------------------------
lat_asp <- 1 / cos(53.3 * pi / 180)
pal <- colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(100)
col_of <- function(p, mx = 1) pal[pmax(1, ceiling(pmin(p / mx, 1) * 100))]
png(file.path(out, "maps_median_cv_slr.png"), width = 2400, height = 2000, res = 200)
par(mfrow = c(4, 1), mar = c(2, 2, 2, 1))
plot(d$x, d$y, col = col_of(cur$median), pch = 16, cex = 0.35, asp = lat_asp,
     main = "2015 ensemble median (suitability)", xlab = "", ylab = "")
plot(d$x, d$y, col = col_of(cur$cv, quantile(cur$cv, 0.99)), pch = 16, cex = 0.35, asp = lat_asp,
     main = "Uncertainty: coefficient of variation across algorithms", xlab = "", ylab = "")
cols <- c("lost" = "red", "gained" = "darkgreen", "stable suitable" = "steelblue",
          "stable unsuitable" = "grey85")
plot(d$x, d$y, col = cols[d$change_high], pch = 16, cex = 0.35, asp = lat_asp,
     main = paste0("High sea-level scenario (+", slr[["high"]], " m, no accretion)"),
     xlab = "", ylab = "")
legend("bottomright", legend = names(cols), col = cols, pch = 16, bty = "n", cex = 0.8)
mfut <- mess_points(d[, preds], transform(d, elevation = elevation - slr[["high"]])[, preds])
plot(d$x, d$y, col = ifelse(mfut$mess < 0, "orange", "grey85"), pch = 16, cex = 0.35,
     asp = lat_asp, main = "MESS, high scenario: orange = extrapolation", xlab = "", ylab = "")
dev.off()

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("\nFinished. Results in", out, "\n")
