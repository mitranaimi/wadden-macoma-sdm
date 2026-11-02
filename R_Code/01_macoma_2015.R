# =============================================================================
# Macoma (Limecola) balthica in the Dutch Wadden Sea, SIBES 2015
# Presence-absence SDM with sediment and intertidal elevation,
# evaluated with random and leave-one-basin-out cross-validation.
#
# Data:
#   SIBES (NIOZ), CC BY 4.0, https://doi.org/10.25850/nioz/7b.b.ug
#   EMODnet Bathymetry DTM 2024 (m relative to LAT), EMODnet ERDDAP
#     griddap/bathymetry_dtm_2024, lon 4.7-7.3, lat 52.85-53.6
#
# Author: Mitra Naeimi
# Run from the project root:  Rscript R_Code/01_macoma_2015.R
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)
  library(usdm)
  library(sdm)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
dir.create("outputs", showWarnings = FALSE)
set.seed(2015)

sp_id   <- 59      # Macoma balthica in species.csv
yr      <- 2015
min_n   <- 20      # bins with fewer samples are drawn in light grey
lat_asp <- 1 / cos(53.3 * pi / 180)   # aspect ratio for lon/lat maps


# ---- 1. Read data -----------------------------------------------------------
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
species <- read.csv("data/species.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))

sp_name <- species$name[species$sibes_id == sp_id]
cat("Species:", sp_name, " Year:", yr, "\n")
cat("Samples per year:\n"); print(table(samples$year))


# ---- 2. Presence-absence table for one species and one year -----------------
s_yr <- samples[samples$year == yr, ]
sp   <- biota[biota$sibes_id == sp_id, ]

# all.x = TRUE keeps every sample of the year; samples without the species get NA
pa <- merge(s_yr, sp, by = "sample_id", all.x = TRUE)
pa$present <- ifelse(is.na(pa$abundance_m2), 0, 1)
cat("\nAbsent (0) / present (1):\n"); print(table(pa$present))


# ---- 3. Add intertidal elevation from EMODnet -------------------------------
dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
pa$elevation <- extract(dem, as.matrix(pa[, c("x", "y")]))[, 1]

cat("\nElevation (m above LAT):\n"); print(summary(pa$elevation))
cat("Stations below LAT:", sum(pa$elevation < 0, na.rm = TRUE),
    " above 3 m:", sum(pa$elevation > 3, na.rm = TRUE), "\n")


# ---- 4. Exploratory figures -------------------------------------------------
# Prevalence (proportion of samples with the species) per bin of a variable,
# with the number of samples above each bar.
prev_barplot <- function(v, breaks, xlab, main, file, include.lowest = FALSE) {
  bins <- cut(v, breaks = breaks, include.lowest = include.lowest)
  prev <- tapply(pa$present, bins, mean)
  n    <- table(bins)
  png(file, width = 2000, height = 1100, res = 200)
  par(mar = c(7, 4, 3, 1))
  b <- barplot(prev, las = 2, ylim = c(0, 1.1), ylab = "Proportion present",
               main = main, col = ifelse(n < min_n, "grey90", "grey60"))
  text(b, prev + 0.05, labels = n, cex = 0.6)
  mtext(xlab, side = 1, line = 5.5)
  mtext(paste0("numbers = samples per bin; light grey = fewer than ", min_n),
        side = 3, line = 0.2, cex = 0.7)
  dev.off()
}

# 4a. Map of stations and presences
png("outputs/fig1_map.png", width = 2000, height = 1100, res = 200)
plot(s_yr$x, s_yr$y, pch = ".", col = "grey60", asp = lat_asp,
     xlab = "Longitude", ylab = "Latitude",
     main = paste0(sp_name, ", SIBES ", yr))
points(pa$x[pa$present == 1], pa$y[pa$present == 1], col = "red", pch = 16, cex = 0.3)
legend("bottomright", legend = c("sampled", "present"),
       col = c("grey60", "red"), pch = c(15, 16), bty = "n")
dev.off()

# 4b-4d. Prevalence by grain size, mud and elevation
prev_barplot(pa$median_grain_size, seq(0, 380, by = 20), "Median grain size (µm)",
             paste(sp_name, yr, ": prevalence by grain size"), "outputs/fig2_grain_size.png")
prev_barplot(pa$percentage_mud, seq(0, 80, by = 5), "Mud content (%)",
             paste(sp_name, yr, ": prevalence by mud content"), "outputs/fig3_mud.png",
             include.lowest = TRUE)   # keeps samples with exactly 0 % mud
prev_barplot(pa$elevation, seq(-3.5, 5.5, by = 0.25), "Elevation above LAT (m)",
             paste(sp_name, yr, ": prevalence by elevation"), "outputs/fig4_elevation.png")

# 4e. Elevation map with stations
png("outputs/fig5_dem.png", width = 2000, height = 1100, res = 200)
plot(dem, range = c(-3, 3), main = "EMODnet DTM 2024: intertidal range (m above LAT)")
points(s_yr$x, s_yr$y, pch = ".", col = "black")
dev.off()


# ---- 5. Collinearity --------------------------------------------------------
r_gs_mud <- cor(pa$median_grain_size, pa$percentage_mud, use = "complete.obs")
r_gs_el  <- cor(pa$median_grain_size, pa$elevation, use = "complete.obs")
cat("\nr(grain size, mud)       =", round(r_gs_mud, 2), "\n")
cat("r(grain size, elevation) =", round(r_gs_el, 2), "\n")
print(vif(pa[, c("median_grain_size", "percentage_mud", "elevation")]))
# Decision: |r| > 0.7 between grain size and mud, so mud is dropped;
# grain size and elevation are kept.


# ---- 6. SDM with random cross-validation ------------------------------------
preds <- c("median_grain_size", "elevation")
d <- pa[complete.cases(pa[, preds]), c("present", preds, "x", "y", "tidal_basin_name")]
cat("\nRecords used in the model:", nrow(d), "\n")

sd_all <- sdmData(present ~ median_grain_size + elevation + coords(x + y),
                  train = d[, c("present", preds, "x", "y")])
m_cv <- sdm(present ~ ., data = sd_all, methods = c("glm", "rf", "brt"),
            replication = "cv", cv.folds = 5, n = 2)
print(m_cv)

ev_cv <- merge(getModelInfo(m_cv)[, c("modelID", "method")],
               getEvaluation(m_cv, stat = c("AUC", "TSS"), opt = 2), by = "modelID")
cv_mean <- aggregate(cbind(AUC, TSS) ~ method, data = ev_cv, FUN = mean)
cat("\nRandom CV, mean per method:\n"); print(cv_mean)

vi <- getVarImp(m_cv)
print(vi)
png("outputs/fig6_varimp.png", width = 1600, height = 1000, res = 200)
par(mar = c(5, 11, 2, 1))   # room for the long variable names
print(plot(vi))
dev.off()

png("outputs/fig7_response_curves.png", width = 2000, height = 1000, res = 200)
print(rcurve(m_cv))
dev.off()


# ---- 7. Spatial transferability: leave-one-basin-out ------------------------
# Each tidal basin is used once as an independent test area;
# the model is trained on all other basins.
basins <- sort(unique(d$tidal_basin_name))
res <- list()
for (b in basins) {
  tr <- d[d$tidal_basin_name != b, c("present", preds, "x", "y")]
  te <- d[d$tidal_basin_name == b, c("present", preds, "x", "y")]
  sdb <- sdmData(present ~ median_grain_size + elevation + coords(x + y),
                 train = tr, test = te)
  mb  <- sdm(present ~ ., data = sdb, methods = c("glm", "rf", "brt"))
  ev  <- merge(getModelInfo(mb)[, c("modelID", "method")],
               getEvaluation(mb, wtest = "test.indep", stat = c("AUC", "TSS"), opt = 2),
               by = "modelID")
  ev$basin     <- b
  ev$n_test    <- nrow(te)
  ev$prev_test <- round(mean(te$present), 2)
  res[[b]] <- ev
  cat("LOBO done:", b, "\n")
}
res <- do.call(rbind, res)
rownames(res) <- NULL
write.csv(res, "outputs/lobo_basins.csv", row.names = FALSE)

# Simple mean: every basin counts the same. Weighted mean: by number of test samples.
lobo <- data.frame(
  method       = sort(unique(res$method)),
  AUC_mean     = tapply(res$AUC, res$method, mean),
  TSS_mean     = tapply(res$TSS, res$method, mean),
  AUC_weighted = sapply(split(res, res$method), function(z) weighted.mean(z$AUC, z$n_test)),
  TSS_weighted = sapply(split(res, res$method), function(z) weighted.mean(z$TSS, z$n_test))
)
summary_tab <- merge(setNames(cv_mean, c("method", "AUC_randomCV", "TSS_randomCV")),
                     lobo, by = "method")
summary_tab[, -1] <- round(summary_tab[, -1], 3)
cat("\nRandom CV vs leave-one-basin-out:\n"); print(summary_tab)
write.csv(summary_tab, "outputs/evaluation_summary.csv", row.names = FALSE)

# AUC per basin and method
png("outputs/fig8_lobo_auc.png", width = 2000, height = 1100, res = 200)
par(mar = c(9, 4, 3, 1))
auc_mat <- tapply(res$AUC, list(res$method, res$basin), mean)
barplot(auc_mat, beside = TRUE, las = 2, ylim = c(0, 1), ylab = "AUC (test basin)",
        legend.text = rownames(auc_mat), args.legend = list(x = "topright", bty = "n", ncol = 3),
        main = paste(sp_name, yr, ": leave-one-basin-out AUC"))
abline(h = 0.5, lty = 2)
dev.off()


# ---- 8. Session info --------------------------------------------------------
writeLines(capture.output(sessionInfo()), "outputs/sessionInfo.txt")
cat("\nFinished. Results in outputs/\n")
