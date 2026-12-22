# =============================================================================
# Macoma (Limecola) balthica: does salinity explain the failure in the Ems-Dollard?
# Same biomod2 workflow as 05_biomod2_ensemble.R, run WITHOUT and WITH salinity.
#
#   A. Spatial test, 2015: leave-one-basin-out (12 basins), 7 algorithms + ensemble.
#   B. Temporal test: models trained on 2009-2014, tested on each year 2015-2022,
#      with year-matched salinity. Every basin is in the training data here, so the
#      Ems salinity range is not an extrapolation (unlike test A for Upper Ems).
#
# Salinity: Copernicus Marine NWSHELF_MULTIYEAR_PHY_004_009
#   (cmems_mod_nws_phy-s_my_7km-3D_P1M-m, surface, monthly, ~7 km), annual mean,
#   taken from the nearest water cell because many intertidal stations lie in cells
#   the ocean model treats as land.
#
# Author: Mitra Naeimi
# Run from the project root:  Rscript R_Code/06_biomod2_salinity.R
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)
  library(usdm)
  library(biomod2)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
source("R_Code/sdm_helpers.R")
out <- "outputs/biomod2_salinity"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(2015)

sp_id       <- 59
algos       <- c("GLM", "GAM", "GBM", "RF", "MAXNET", "ANN", "XGBOOST")
all_years   <- 2009:2022
train_years <- 2009:2014


# ---- 1. Presence-absence table, 2009-2022 ------------------------------------
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))
pa <- samples[samples$year %in% all_years, ]
pa$present <- as.integer(pa$sample_id %in% biota$sample_id[biota$sibes_id == sp_id])

dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
pa$elevation <- extract(dem, as.matrix(pa[, c("x", "y")]))[, 1]


# ---- 2. Annual mean salinity per station and year ---------------------------
sal <- rast("data/env/cmems_salinity_wadden_2009_2022.nc")
sal_year <- format(time(sal), "%Y")
pa$salinity <- NA_real_
pa$sal_dist_km <- NA_real_
for (y in all_years) {
  i  <- which(pa$year == y)
  nw <- nearest_water(mean(sal[[sal_year == as.character(y)]]), as.matrix(pa[i, c("x", "y")]))
  pa$salinity[i]    <- nw$value
  pa$sal_dist_km[i] <- nw$dist_km
}

base  <- c("elevation", "median_grain_size")
withS <- c(base, "salinity")
pa <- pa[complete.cases(pa[, withS]), ]

cat("Distance from station to the salinity cell (km):\n")
print(round(quantile(pa$sal_dist_km, c(0, .25, .5, .75, .95, 1)), 1))

basin_sal <- aggregate(salinity ~ tidal_basin_name, data = pa[pa$year == 2015, ], FUN = mean)
basin_sal <- basin_sal[order(basin_sal$salinity), ]
cat("\nMean salinity 2015 by basin:\n"); print(basin_sal, row.names = FALSE)
write.csv(basin_sal, file.path(out, "salinity_by_basin_2015.csv"), row.names = FALSE)

d15 <- pa[pa$year == 2015, ]
cat("\nVIF with salinity (2015):\n"); print(vif(d15[, withS]))


# ---- 3. A. Spatial test 2015: without vs with salinity ----------------------
A0 <- lobo_ensemble(d15, base,  algos, "noSal")
A1 <- lobo_ensemble(d15, withS, algos, "withSal")

spatial <- merge(A0$ensemble[, c("basin", "n_test", "AUC", "TSS", "Boyce")],
                 A1$ensemble[, c("basin", "AUC", "TSS", "Boyce")],
                 by = "basin", suffixes = c("_noSal", "_withSal"))
spatial <- merge(basin_sal, spatial, by.x = "tidal_basin_name", by.y = "basin")
spatial$dAUC <- spatial$AUC_withSal - spatial$AUC_noSal
spatial <- spatial[order(spatial$salinity), ]
spatial[, -1] <- round(spatial[, -1], 3)
cat("\nA. Leave-one-basin-out ensemble, without vs with salinity:\n")
print(spatial, row.names = FALSE)
write.csv(spatial, file.path(out, "spatial_lobo_noSal_vs_withSal.csv"), row.names = FALSE)

# Is the test basin's salinity outside the range of the training basins?
spatial$outside_training_range <- sapply(spatial$tidal_basin_name, function(b) {
  s_test <- d15$salinity[d15$tidal_basin_name == b]
  s_tr   <- d15$salinity[d15$tidal_basin_name != b]
  mean(s_test < min(s_tr) | s_test > max(s_tr))
})
cat("\nShare of test stations outside the training salinity range:\n")
print(spatial[, c("tidal_basin_name", "outside_training_range")], row.names = FALSE)

single <- rbind(A0$single, A1$single)
write.csv(single, file.path(out, "spatial_single_models.csv"), row.names = FALSE)
cat("\nSingle models (mean over held-out basins):\n"); print(single, row.names = FALSE)

vi <- rbind(A0$varimp, A1$varimp)
cat("\nVariable importance:\n"); print(vi, row.names = FALSE)
write.csv(vi, file.path(out, "variable_importance.csv"), row.names = FALSE)


# ---- 4. B. Temporal test: train 2009-2014, test 2015-2022 --------------------
temporal_run <- function(preds, label) {
  bm_data <- BIOMOD_FormatingData(resp.var = pa$present, expl.var = pa[, preds],
                                  resp.xy = pa[, c("x", "y")], resp.name = paste0("T", label))
  cv_tab <- matrix(pa$year %in% train_years, ncol = 1,
                   dimnames = list(NULL, "_allData_RUN1"))
  m <- BIOMOD_Modeling(bm.format = bm_data, modeling.id = paste0("T", label), models = algos,
                       CV.strategy = "user.defined", CV.user.table = cv_tab,
                       CV.do.full.models = FALSE, metric.eval = c("TSS", "AUCroc"),
                       var.import = 0, seed.val = 2015)
  p <- get_predictions(m)
  p_wide <- tapply(p$pred, list(p$points, p$algo), mean) / 1000
  p_ens  <- rowMeans(p_wide)                 # unweighted: no held-out data left to weight with
  cal <- pa$year %in% train_years
  th  <- best_threshold(pa$present[cal], p_ens[cal])
  res <- do.call(rbind, lapply(setdiff(all_years, train_years), function(y) {
    i <- pa$year == y
    data.frame(set = label, year = y, n = sum(i),
               AUC = auc(pa$present[i], p_ens[i]),
               TSS = tss_at(pa$present[i], p_ens[i], th),
               obs_prev = mean(pa$present[i]), pred_prev = mean(p_ens[i]))
  }))
  # Ems basins only
  ems <- pa$tidal_basin_name %in% c("Upper Ems", "Dollard", "Lower Ems") & !cal
  res_ems <- data.frame(set = label,
                        AUC_ems_all_test_years = auc(pa$present[ems], p_ens[ems]),
                        AUC_other_basins = auc(pa$present[!ems & !cal], p_ens[!ems & !cal]))
  list(years = res, ems = res_ems)
}
B0 <- temporal_run(base,  "noSal")
B1 <- temporal_run(withS, "withSal")

temporal <- merge(B0$years[, c("year", "n", "obs_prev", "AUC", "TSS", "pred_prev")],
                  B1$years[, c("year", "AUC", "TSS", "pred_prev")],
                  by = "year", suffixes = c("_noSal", "_withSal"))
temporal[, -1] <- round(temporal[, -1], 3)
cat("\nB. Temporal transfer (train 2009-2014), ensemble:\n"); print(temporal, row.names = FALSE)
write.csv(temporal, file.path(out, "temporal_noSal_vs_withSal.csv"), row.names = FALSE)

ems_tab <- rbind(B0$ems, B1$ems); ems_tab[, -1] <- round(ems_tab[, -1], 3)
cat("\nB. Temporal test, Ems basins vs others (2015-2022 pooled):\n"); print(ems_tab, row.names = FALSE)
write.csv(ems_tab, file.path(out, "temporal_ems_vs_others.csv"), row.names = FALSE)


# ---- 5. Figure: AUC per basin, without vs with salinity ---------------------
png(file.path(out, "lobo_auc_noSal_vs_withSal.png"), width = 2000, height = 1100, res = 200)
par(mar = c(9, 4, 3, 1))
m <- rbind(spatial$AUC_noSal, spatial$AUC_withSal)
colnames(m) <- paste0(spatial$tidal_basin_name, " (", round(spatial$salinity, 1), ")")
barplot(m, beside = TRUE, las = 2, ylim = c(0, 1), col = c("grey60", "steelblue"),
        ylab = "AUC (held-out basin)", legend.text = c("without salinity", "with salinity"),
        args.legend = list(x = "topright", bty = "n"),
        main = "Leave-one-basin-out ensemble, basins ordered by salinity (2015)")
abline(h = 0.5, lty = 2)
dev.off()

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("\nFinished. Results in", out, "\n")
