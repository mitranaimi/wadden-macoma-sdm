# =============================================================================
# Macoma (Limecola) balthica: does MEASURED salinity explain the failure in the Ems-Dollard?
# Repeats the tests of 06_biomod2_salinity.R with salinity from Rijkswaterstaat monitoring
# stations (downloaded by R_Code/download_rws_salinity.py) instead of only the 7-km model.
#
# Salinity per SIBES station and year, two versions:
#   idw    : inverse-distance weighting (power 2) of the station annual means.
#   hybrid : Copernicus annual mean (nearest water cell) + IDW of the station residuals
#            (RWS minus Copernicus at the stations); the model fills gaps, the stations
#            correct its bias (a simple form of regression kriging).
# Both are checked by leave-one-station-out cross-validation.
# Distances are straight lines, not along water around islands: a known limitation.
#
# Author: Mitra Naeimi
# Run from the project root:  Rscript R_Code/09_rws_salinity.R
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)
  library(usdm)
  library(biomod2)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
source("R_Code/sdm_helpers.R")
out <- "outputs/rws_salinity"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(2015)

sp_id       <- 59
algos       <- c("GLM", "GAM", "GBM", "RF", "MAXNET", "XGBOOST")   # ANN fails with salinity
all_years   <- 2009:2022
train_years <- 2009:2014
min_n       <- 6        # station-years with fewer measurements are not used
kx <- cos(53.3 * pi / 180) * 111; ky <- 111

idw <- function(xs, ys, vs, x, y, p = 2) {
  sapply(seq_along(x), function(i) {
    dd <- sqrt(((xs - x[i]) * kx)^2 + ((ys - y[i]) * ky)^2)
    if (any(dd < 0.01)) return(vs[which.min(dd)])
    w <- 1 / dd^p; sum(w * vs) / sum(w)
  })
}


# ---- 1. Station annual means and Copernicus at the stations ------------------
rws <- read.csv("data/env/rws_salinity_2009_2022.csv")
sts <- read.csv("data/env/rws_salinity_stations.csv")
rws$year <- as.integer(substr(rws$time, 1, 4))
# The continuous sensor at Eemshaven (2017-2022) reports salinity x1000 (e.g. 27500 for 27.5);
# all other stations report practical salinity. Rescale values above 100.
rws$salinity <- ifelse(rws$salinity > 100, rws$salinity / 1000, rws$salinity)
stopifnot(max(rws$salinity) < 45)
ann <- aggregate(salinity ~ code + year, rws, function(z) c(n = length(z), mean = mean(z)))
ann <- data.frame(code = ann$code, year = ann$year, n = ann$salinity[, "n"],
                  sal = ann$salinity[, "mean"])
ann <- merge(ann[ann$n >= min_n, ], sts, by = "code")

cm <- rast("data/env/cmems_salinity_wadden_2009_2022.nc")
cm_year <- format(time(cm), "%Y")
cm_mean <- lapply(setNames(all_years, all_years), function(y) mean(cm[[cm_year == as.character(y)]]))
ann$cmems <- NA_real_
for (y in all_years) {
  i <- which(ann$year == y)
  if (length(i)) ann$cmems[i] <- nearest_water(cm_mean[[as.character(y)]],
                                               as.matrix(ann[i, c("lon", "lat")]))$value
}
ann$resid <- ann$sal - ann$cmems
write.csv(ann, file.path(out, "station_annual_means.csv"), row.names = FALSE)
cat("Stations per year:\n"); print(table(ann$year))
cat("\n2015, measured vs Copernicus at the stations:\n")
print(ann[ann$year == 2015, c("code", "n", "sal", "cmems", "resid")][order(ann$lon[ann$year == 2015]), ],
      row.names = FALSE, digits = 3)


# ---- 2. Leave-one-station-out check of the two interpolations ---------------
loso <- do.call(rbind, lapply(all_years, function(y) {
  a <- ann[ann$year == y, ]
  do.call(rbind, lapply(seq_len(nrow(a)), function(k) {
    tr <- a[-k, ]
    data.frame(year = y, code = a$code[k], obs = a$sal[k],
               idw = idw(tr$lon, tr$lat, tr$sal, a$lon[k], a$lat[k]),
               hybrid = a$cmems[k] + idw(tr$lon, tr$lat, tr$resid, a$lon[k], a$lat[k]),
               cmems = a$cmems[k])
  }))
}))
rmse <- function(e) sqrt(mean(e^2))
cv_tab <- data.frame(method = c("Copernicus only", "IDW of stations", "hybrid"),
                     RMSE = c(rmse(loso$cmems - loso$obs), rmse(loso$idw - loso$obs),
                              rmse(loso$hybrid - loso$obs)),
                     bias = c(mean(loso$cmems - loso$obs), mean(loso$idw - loso$obs),
                              mean(loso$hybrid - loso$obs)))
cv_tab[, -1] <- round(cv_tab[, -1], 2)
cat("\nLeave-one-station-out error of the salinity layers (all years):\n"); print(cv_tab, row.names = FALSE)
write.csv(cv_tab, file.path(out, "interpolation_loso.csv"), row.names = FALSE)
write.csv(loso, file.path(out, "interpolation_loso_points.csv"), row.names = FALSE)


# ---- 3. SIBES stations with salinity (Copernicus, IDW, hybrid) ----------------
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))
pa <- samples[samples$year %in% all_years, ]
pa$present <- as.integer(pa$sample_id %in% biota$sample_id[biota$sibes_id == sp_id])
dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
pa$elevation <- extract(dem, as.matrix(pa[, c("x", "y")]))[, 1]
pa$sal_cmems <- pa$sal_idw <- pa$sal_hybrid <- NA_real_
for (y in all_years) {
  i <- which(pa$year == y); a <- ann[ann$year == y, ]
  pa$sal_cmems[i]  <- nearest_water(cm_mean[[as.character(y)]], as.matrix(pa[i, c("x", "y")]))$value
  pa$sal_idw[i]    <- idw(a$lon, a$lat, a$sal, pa$x[i], pa$y[i])
  pa$sal_hybrid[i] <- pa$sal_cmems[i] + idw(a$lon, a$lat, a$resid, pa$x[i], pa$y[i])
}
base <- c("elevation", "median_grain_size")
pa <- pa[complete.cases(pa[, c(base, "sal_cmems", "sal_idw", "sal_hybrid")]), ]
d15 <- pa[pa$year == 2015, ]

basin_sal <- aggregate(cbind(sal_cmems, sal_idw, sal_hybrid) ~ tidal_basin_name, d15, mean)
basin_sal <- basin_sal[order(basin_sal$sal_hybrid), ]
basin_sal[, -1] <- round(basin_sal[, -1], 2)
cat("\nMean 2015 salinity per basin, three layers:\n"); print(basin_sal, row.names = FALSE)
write.csv(basin_sal, file.path(out, "salinity_by_basin_2015.csv"), row.names = FALSE)
cat("\nVIF, hybrid set:\n"); print(vif(d15[, c(base, "sal_hybrid")]))


# ---- 4. A. Spatial test 2015: four predictor sets -----------------------------
runs <- list(noSal  = base,
             cmems  = c(base, "sal_cmems"),
             idw    = c(base, "sal_idw"),
             hybrid = c(base, "sal_hybrid"))
res <- lapply(names(runs), function(k) lobo_ensemble(d15, runs[[k]], algos, paste0("rws_", k)))
names(res) <- names(runs)

spatial <- Reduce(function(a, b) merge(a, b, by = "basin"),
                  lapply(names(res), function(k) setNames(res[[k]]$ensemble[, c("basin", "AUC")],
                                                          c("basin", paste0("AUC_", k)))))
spatial <- merge(basin_sal[, c("tidal_basin_name", "sal_hybrid")], spatial,
                 by.x = "tidal_basin_name", by.y = "basin")
spatial <- spatial[order(spatial$sal_hybrid), ]
spatial[, -1] <- round(spatial[, -1], 3)
cat("\nA. Leave-one-basin-out ensemble AUC, by basin (ordered by measured salinity):\n")
print(spatial, row.names = FALSE)
write.csv(spatial, file.path(out, "spatial_lobo_auc.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(names(res), function(k) data.frame(
  set = k, AUC = mean(res[[k]]$ensemble$AUC), TSS = mean(res[[k]]$ensemble$TSS),
  Boyce = mean(res[[k]]$ensemble$Boyce, na.rm = TRUE),
  AUC_ems = mean(res[[k]]$ensemble$AUC[res[[k]]$ensemble$basin %in% c("Upper Ems", "Dollard", "Lower Ems")]))))
summ[, -1] <- round(summ[, -1], 3)
cat("\nMean over 12 held-out basins (AUC_ems = mean of the three Ems basins):\n"); print(summ, row.names = FALSE)
write.csv(summ, file.path(out, "spatial_summary.csv"), row.names = FALSE)

vi <- do.call(rbind, lapply(res, `[[`, "varimp"))
cat("\nVariable importance:\n"); print(vi, row.names = FALSE)
write.csv(vi, file.path(out, "variable_importance.csv"), row.names = FALSE)

# Extrapolation check for the hybrid layer
mess_basin <- do.call(rbind, lapply(sort(unique(d15$tidal_basin_name)), function(b) {
  p <- c(base, "sal_hybrid")
  m <- mess_points(d15[d15$tidal_basin_name != b, p], d15[d15$tidal_basin_name == b, p])
  data.frame(basin = b, share_negative = round(mean(m$mess < 0), 3))
}))
cat("\nMESS with measured (hybrid) salinity, share of stations extrapolated:\n")
print(mess_basin, row.names = FALSE)
write.csv(mess_basin, file.path(out, "mess_hybrid.csv"), row.names = FALSE)


# ---- 5. B. Temporal test: train 2009-2014, test 2015-2022 --------------------
temporal_run <- function(preds, label) {
  bm <- BIOMOD_FormatingData(resp.var = pa$present, expl.var = pa[, preds],
                             resp.xy = pa[, c("x", "y")], resp.name = paste0("T", label))
  cv <- matrix(pa$year %in% train_years, ncol = 1, dimnames = list(NULL, "_allData_RUN1"))
  m <- BIOMOD_Modeling(bm.format = bm, modeling.id = paste0("T", label), models = algos,
                       CV.strategy = "user.defined", CV.user.table = cv,
                       CV.do.full.models = FALSE, metric.eval = c("TSS"),
                       var.import = 0, seed.val = 2015)
  p <- get_predictions(m)
  pe <- apply(tapply(p$pred, list(p$points, p$algo), mean) / 1000, 1, median)
  test <- !(pa$year %in% train_years)
  ems  <- pa$tidal_basin_name %in% c("Upper Ems", "Dollard", "Lower Ems")
  data.frame(set = label,
             AUC_all_test = auc(pa$present[test], pe[test]),
             AUC_ems = auc(pa$present[test & ems], pe[test & ems]),
             AUC_others = auc(pa$present[test & !ems], pe[test & !ems]))
}
temporal <- rbind(temporal_run(base, "noSal"),
                  temporal_run(c(base, "sal_cmems"), "cmems"),
                  temporal_run(c(base, "sal_hybrid"), "hybrid"))
temporal[, -1] <- round(temporal[, -1], 3)
cat("\nB. Temporal transfer (train 2009-2014, test 2015-2022, ensemble median):\n")
print(temporal, row.names = FALSE)
write.csv(temporal, file.path(out, "temporal.csv"), row.names = FALSE)


# ---- 6. Figure --------------------------------------------------------------
png(file.path(out, "auc_by_basin_salinity_layers.png"), width = 2200, height = 1100, res = 200)
par(mar = c(9, 4, 3, 1))
m <- t(as.matrix(spatial[, c("AUC_noSal", "AUC_cmems", "AUC_idw", "AUC_hybrid")]))
colnames(m) <- paste0(spatial$tidal_basin_name, " (", spatial$sal_hybrid, ")")
barplot(m, beside = TRUE, las = 2, ylim = c(0, 1),
        col = c("grey70", "lightblue", "orange", "darkblue"), ylab = "AUC (held-out basin)",
        legend.text = c("no salinity", "Copernicus 7 km", "stations IDW", "hybrid"),
        args.legend = list(x = "topleft", bty = "n", ncol = 2, cex = 0.8),
        main = "Leave-one-basin-out AUC; basins ordered by measured salinity (2015)")
abline(h = 0.5, lty = 2)
dev.off()

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("\nFinished. Results in", out, "\n")
