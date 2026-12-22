# =============================================================================
# Macoma (Limecola) balthica, SIBES 2015: naive vs expert-informed variable selection,
# following the design of Mancini et al. (2025, J. Biogeogr. 52: e70037).
#
#   Naive set:  generic "marine bioclimatic" variables derived automatically from monthly
#               surface temperature and salinity (Copernicus Marine, ~7 km), the analogue of
#               the 19 WorldClim/CHELSA variables; selected only by VIF < 3.
#   Expert set: elevation (emersion time), median grain size (burrowing deposit feeder),
#               salinity (estuarine tolerance); see docs/VARIABLE_SELECTION.md.
#
# Both sets go through the same biomod2 leave-one-basin-out ensemble (05/06). Compared:
# held-out AUC/TSS/Boyce, variable importance, response curves and Schoener's D between
# the two predicted suitability surfaces.
#
# Author: Mitra Naeimi
# Run from the project root:  Rscript R_Code/07_naive_vs_expert.R
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)
  library(usdm)
  library(biomod2)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
source("R_Code/sdm_helpers.R")
out <- "outputs/naive_vs_expert"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(2015)

sp_id <- 59
yr    <- 2015
algos <- c("GLM", "GAM", "GBM", "RF", "MAXNET", "ANN", "XGBOOST")


# ---- 1. Presence-absence table, 2015 ----------------------------------------
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))
d <- samples[samples$year == yr, ]
d$present <- as.integer(d$sample_id %in% biota$sample_id[biota$sibes_id == sp_id])
dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
d$elevation <- extract(dem, as.matrix(d[, c("x", "y")]))[, 1]


# ---- 2. Naive "marine bioclimatic" variables from monthly T and S -----------
# Computed per model cell for 2015, then taken from the nearest water cell.
monthly <- function(file) {
  r <- rast(file); r[[format(time(r), "%Y") == as.character(yr)]]
}
tmp <- monthly("data/env/cmems_temperature_wadden_2009_2022.nc")
sal <- monthly("data/env/cmems_salinity_wadden_2009_2022.nc")

quarter_mean <- function(r, months) mean(r[[months]])
warm_q <- 7:9; cold_q <- 1:3       # warmest and coldest quarter in the southern North Sea

bio <- c(
  T_mean      = mean(tmp),
  T_max       = max(tmp),
  T_min       = min(tmp),
  T_range     = max(tmp) - min(tmp),
  T_season    = stdev(tmp),
  T_warmQ     = quarter_mean(tmp, warm_q),
  T_coldQ     = quarter_mean(tmp, cold_q),
  S_mean      = mean(sal),
  S_max       = max(sal),
  S_min       = min(sal),
  S_range     = max(sal) - min(sal),
  S_season    = stdev(sal),
  S_warmQ     = quarter_mean(sal, warm_q),
  S_coldQ     = quarter_mean(sal, cold_q)
)
naive_all <- names(bio)
xy <- as.matrix(d[, c("x", "y")])
for (v in naive_all) d[[v]] <- nearest_water(bio[[v]], xy)$value
d$salinity <- d$S_mean            # expert salinity = annual mean

expert <- c("elevation", "median_grain_size", "salinity")
d <- d[complete.cases(d[, c(expert, naive_all)]), ]
cat("Records:", nrow(d), " presences:", sum(d$present), "\n")

cat("\nNaive candidates (", length(naive_all), "), VIF < 3:\n")
v_naive <- vifstep(d[, naive_all], th = 3)
print(v_naive)
naive <- setdiff(naive_all, v_naive@excluded)
cat("Naive variables kept:", paste(naive, collapse = ", "), "\n")
cat("Distinct values per naive variable:\n"); print(sapply(d[, naive, drop = FALSE], function(z) length(unique(z))))

cat("\nExpert variables, VIF:\n"); print(vif(d[, expert]))


# ---- 3. Same biomod2 leave-one-basin-out ensemble for both sets --------------
N <- lobo_ensemble(d, naive,  algos, "naive")
E <- lobo_ensemble(d, expert, algos, "expert")

basin_tab <- merge(N$ensemble[, c("basin", "n_test", "AUC", "TSS", "Boyce")],
                   E$ensemble[, c("basin", "AUC", "TSS", "Boyce")],
                   by = "basin", suffixes = c("_naive", "_expert"))
basin_tab[, -1] <- round(basin_tab[, -1], 3)
cat("\nHeld-out basin, naive vs expert ensemble:\n"); print(basin_tab, row.names = FALSE)
write.csv(basin_tab, file.path(out, "lobo_naive_vs_expert.csv"), row.names = FALSE)

summ <- data.frame(
  set   = c("naive", "expert"),
  n_var = c(length(naive), length(expert)),
  AUC   = c(mean(N$ensemble$AUC), mean(E$ensemble$AUC)),
  TSS   = c(mean(N$ensemble$TSS), mean(E$ensemble$TSS)),
  Boyce = c(mean(N$ensemble$Boyce, na.rm = TRUE), mean(E$ensemble$Boyce, na.rm = TRUE)))
summ[, 3:5] <- round(summ[, 3:5], 3)
cat("\nMean over the 12 held-out basins:\n"); print(summ, row.names = FALSE)
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)

write.csv(rbind(N$single, E$single), file.path(out, "single_models.csv"), row.names = FALSE)
vi <- rbind(N$varimp, E$varimp)
vi <- vi[order(vi$set, -vi$var.imp), ]
cat("\nVariable importance:\n"); print(vi, row.names = FALSE)
write.csv(vi, file.path(out, "variable_importance.csv"), row.names = FALSE)


# ---- 4. How different are the two predictions? -----------------------------
pN <- N$held_pred; pE <- E$held_pred
D  <- schoener_d(pN, pE)
r  <- cor(pN, pE, method = "spearman", use = "complete.obs")
cat("\nSchoener's D between naive and expert predictions:", round(D, 3),
    "  Spearman r:", round(r, 3), "\n")
writeLines(c(paste("Schoener_D", round(D, 3)), paste("Spearman_r", round(r, 3))),
           file.path(out, "similarity.txt"))

# Where do they disagree most? Mean prediction per basin for each set
by_basin <- aggregate(cbind(naive = pN, expert = pE, observed = d$present) ~ tidal_basin_name,
                      data = d, FUN = mean)
by_basin[, -1] <- round(by_basin[, -1], 3)
cat("\nMean predicted suitability and observed prevalence per basin:\n")
print(by_basin[order(by_basin$observed), ], row.names = FALSE)
write.csv(by_basin, file.path(out, "prediction_by_basin.csv"), row.names = FALSE)


# ---- 5. Figures -------------------------------------------------------------
lat_asp <- 1 / cos(53.3 * pi / 180)
pal <- colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(100)
col_of <- function(p) pal[pmax(1, ceiling(p * 100))]

png(file.path(out, "maps_naive_vs_expert.png"), width = 2400, height = 1500, res = 200)
par(mfrow = c(3, 1), mar = c(2, 2, 2, 1))
plot(d$x, d$y, col = ifelse(d$present == 1, "red", "grey80"), pch = 16, cex = 0.35, asp = lat_asp,
     main = "Observed 2015 (red = present)", xlab = "", ylab = "")
plot(d$x, d$y, col = col_of(pN), pch = 16, cex = 0.35, asp = lat_asp,
     main = paste0("Naive set (", paste(naive, collapse = ", "), "): held-out prediction"),
     xlab = "", ylab = "")
plot(d$x, d$y, col = col_of(pE), pch = 16, cex = 0.35, asp = lat_asp,
     main = "Expert set (elevation, grain size, salinity): held-out prediction", xlab = "", ylab = "")
dev.off()

png(file.path(out, "auc_by_basin_naive_vs_expert.png"), width = 2000, height = 1100, res = 200)
par(mar = c(9, 4, 3, 1))
m <- rbind(basin_tab$AUC_naive, basin_tab$AUC_expert); colnames(m) <- basin_tab$basin
barplot(m, beside = TRUE, las = 2, ylim = c(0, 1), col = c("orange", "steelblue"),
        ylab = "AUC (held-out basin)", legend.text = c("naive", "expert"),
        args.legend = list(x = "topright", bty = "n"), main = "Naive vs expert-informed variables")
abline(h = 0.5, lty = 2)
dev.off()

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("\nFinished. Results in", out, "\n")
