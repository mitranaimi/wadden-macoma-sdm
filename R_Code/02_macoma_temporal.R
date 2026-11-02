# =============================================================================
# Macoma (Limecola) balthica in the Dutch Wadden Sea, SIBES 2009-2022
# Temporal part: annual prevalence, position on the elevation and sediment gradients,
# and transfer of a model trained on earlier years to later years.
#
# Needs the same data as 01_macoma_2015.R.
# Run from the project root:  Rscript R_Code/02_macoma_temporal.R
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)
  library(sdm)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
dir.create("outputs", showWarnings = FALSE)
set.seed(2022)

sp_id       <- 59
# 2008 is excluded from all analyses: sediment was sampled on a 1,000-m grid only
# (78 % of samples without sediment data) and the Ems-Dollard was not sampled
# (Bijleveld et al. 2025), so 2008 is not comparable with later years.
all_years   <- 2009:2022
train_years <- 2009:2014
test_years  <- 2015:2022
n_boot      <- 500         # bootstrap resamples for the confidence intervals

# AUC as the probability that a random presence gets a higher prediction than a random absence
auc <- function(obs, pred) {
  r  <- rank(pred)
  n1 <- sum(obs == 1); n0 <- sum(obs == 0)
  (sum(r[obs == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
# TSS at the threshold that maximises sensitivity + specificity
tss <- function(obs, pred) {
  th <- sort(unique(round(pred, 3)))
  max(sapply(th, function(t) {
    sens <- mean(pred[obs == 1] >= t); spec <- mean(pred[obs == 0] < t)
    sens + spec - 1
  }))
}


# ---- 1. Presence-absence table for all years --------------------------------
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
species <- read.csv("data/species.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))
samples <- samples[samples$year %in% all_years, ]
sp_name <- species$name[species$sibes_id == sp_id]

pa <- samples
pa$present <- as.integer(pa$sample_id %in% biota$sample_id[biota$sibes_id == sp_id])

dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
pa$elevation <- extract(dem, as.matrix(pa[, c("x", "y")]))[, 1]

# Data coverage per year
coverage <- aggregate(cbind(n = 1, grid = sampling_type == "grid",
                            no_sediment = is.na(median_grain_size), present = present) ~ year,
                      data = transform(pa, n = 1), FUN = sum)
coverage$prevalence <- round(coverage$present / coverage$n, 3)
cat("Coverage per year:\n"); print(coverage)
write.csv(coverage, "outputs/temporal_coverage.csv", row.names = FALSE)


# ---- 2. Annual prevalence ---------------------------------------------------
# Sampling effort is not constant: in 2020 only half of the grid was sampled, and the
# number of random stations doubled from 2014. To separate real change from changes in
# where we looked, prevalence is also computed on "core" grid stations sampled in at
# least 11 of the 14 years.
grid <- pa[pa$sampling_type == "grid", ]
n_years_station <- table(grid$sampling_station_id)
core_ids <- as.integer(names(n_years_station)[n_years_station >= 11])
core <- grid[grid$sampling_station_id %in% core_ids, ]

prev_ci <- function(x) {
  p <- mean(x); n <- length(x); se <- sqrt(p * (1 - p) / n)
  c(prev = p, lo = p - 1.96 * se, hi = p + 1.96 * se, n = n)
}
prev_all  <- t(sapply(split(pa$present,   pa$year),   prev_ci))
prev_core <- t(sapply(split(core$present, core$year), prev_ci))
years <- as.integer(rownames(prev_all))

annual <- data.frame(year = years,
                     prev_all = round(prev_all[, "prev"], 3), n_all = prev_all[, "n"],
                     prev_core = round(prev_core[, "prev"], 3), n_core = prev_core[, "n"])
cat("\nAnnual prevalence (all samples and core grid stations):\n"); print(annual)
write.csv(annual, "outputs/temporal_prevalence.csv", row.names = FALSE)

png("outputs/fig9_prevalence_by_year.png", width = 2000, height = 1100, res = 200)
par(mar = c(4, 4, 3, 1))
plot(years, prev_all[, "prev"], type = "n", ylim = c(0, 0.8), xaxt = "n",
     xlab = "Year", ylab = "Proportion of stations with the species",
     main = paste(sp_name, ": annual prevalence, SIBES"))
axis(1, at = years, las = 2)
arrows(years, prev_core[, "lo"], years, prev_core[, "hi"], angle = 90, code = 3,
       length = 0.03, col = "grey40")
lines(years, prev_all[, "prev"],  type = "b", pch = 16, col = "grey60")
lines(years, prev_core[, "prev"], type = "b", pch = 16, col = "black")
points(2020, prev_core[years == 2020, "prev"], pch = 1, cex = 2, col = "red")
legend("bottomright", bty = "n",
       legend = c("all samples", paste0("core grid stations (n = ", length(core_ids), ")"),
                  "2020: half of the grid sampled"),
       col = c("grey60", "black", "red"), pch = c(16, 16, 1), lty = c(1, 1, NA))
dev.off()


# ---- 3. Where on the elevation and sediment gradient is the species found? ----
# A quadratic logistic regression was tried first, but its "optimum" was unstable
# (no peak inside the data range in several years). A more robust measure is used:
# the mean elevation (or grain size) of stations WITH the species, compared with the
# mean of ALL sampled stations of that year (the habitat that was available).
# A shift of the first line while the second stays flat means the species moved
# along the gradient, not that sampling moved. Intervals: 95 % bootstrap.
centroid <- function(v, present) {
  ok <- !is.na(v); v <- v[ok]; present <- present[ok]
  if (sum(present) < 30) return(c(pres = NA, lo = NA, hi = NA, all = NA))
  vp   <- v[present == 1]
  boot <- replicate(n_boot, mean(sample(vp, replace = TRUE)))
  c(pres = mean(vp), lo = unname(quantile(boot, 0.025)),
    hi = unname(quantile(boot, 0.975)), all = mean(v))
}
cen_el <- t(sapply(years, function(y) with(pa[pa$year == y, ], centroid(elevation, present))))
cen_gs <- t(sapply(years, function(y) with(pa[pa$year == y, ], centroid(median_grain_size, present))))
niche <- data.frame(year = years,
                    elev_presence = round(cen_el[, "pres"], 2), elev_all = round(cen_el[, "all"], 2),
                    gs_presence = round(cen_gs[, "pres"], 1), gs_all = round(cen_gs[, "all"], 1))
cat("\nMean elevation and grain size: stations with the species vs all stations:\n"); print(niche)
write.csv(niche, "outputs/temporal_niche_position.csv", row.names = FALSE)

# Is the species less concentrated on its preferred habitat in years when it is widespread?
# Caution: part of this link follows from the measure itself (see README).
cat("\nPrevalence (core stations) vs elevation difference (presence - all):\n")
print(cor.test(prev_core[, "prev"], niche$elev_presence - niche$elev_all))
cat("Prevalence (core stations) vs grain-size difference (presence - all):\n")
print(cor.test(prev_core[, "prev"], niche$gs_presence - niche$gs_all))

png("outputs/fig10_niche_position_by_year.png", width = 2000, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
plot(years, cen_el[, "pres"], type = "b", pch = 16,
     ylim = range(cen_el[, c("lo", "hi", "all")], na.rm = TRUE), xaxt = "n",
     xlab = "Year", ylab = "Mean elevation (m above LAT)", main = "Elevation")
axis(1, at = years, las = 2)
arrows(years, cen_el[, "lo"], years, cen_el[, "hi"], angle = 90, code = 3, length = 0.03)
lines(years, cen_el[, "all"], type = "b", pch = 1, lty = 2, col = "grey50")
legend("topright", bty = "n", legend = c("stations with the species", "all sampled stations"),
       pch = c(16, 1), lty = c(1, 2), col = c("black", "grey50"))
plot(years, cen_gs[, "pres"], type = "b", pch = 16,
     ylim = range(cen_gs[, c("lo", "hi", "all")], na.rm = TRUE), xaxt = "n",
     xlab = "Year", ylab = "Mean median grain size (µm)",
     main = "Grain size")
axis(1, at = years, las = 2)
arrows(years, cen_gs[, "lo"], years, cen_gs[, "hi"], angle = 90, code = 3, length = 0.03)
lines(years, cen_gs[, "all"], type = "b", pch = 1, lty = 2, col = "grey50")
dev.off()


# ---- 4. Temporal transfer: train on 2009-2014, test on each year 2015-2022 --
preds <- c("median_grain_size", "elevation")
d <- pa[complete.cases(pa[, preds]), c("present", preds, "x", "y", "year")]
tr <- d[d$year %in% train_years, c("present", preds, "x", "y")]
cat("\nTraining records (", min(train_years), "-", max(train_years), "):", nrow(tr), "\n")

sd_tr <- sdmData(present ~ median_grain_size + elevation + coords(x + y), train = tr)
m_t   <- sdm(present ~ ., data = sd_tr, methods = c("glm", "rf", "brt"))
meth  <- getModelInfo(m_t)$method

res_t <- list()
for (y in test_years) {
  te <- d[d$year == y, c("present", preds)]
  p  <- as.data.frame(predict(m_t, newdata = te))
  for (k in seq_along(meth)) {
    res_t[[paste(y, meth[k])]] <- data.frame(
      year = y, method = meth[k], n = nrow(te),
      AUC = round(auc(te$present, p[[k]]), 3),
      TSS = round(tss(te$present, p[[k]]), 3),
      prev_observed  = round(mean(te$present), 3),
      prev_predicted = round(mean(p[[k]]), 3))
  }
  cat("Temporal test done:", y, "\n")
}
res_t <- do.call(rbind, res_t)
rownames(res_t) <- NULL
cat("\nTemporal transfer (trained on", min(train_years), "-", max(train_years), "):\n")
print(res_t)
print(aggregate(cbind(AUC, TSS) ~ method, data = res_t, FUN = mean))
write.csv(res_t, "outputs/temporal_transfer.csv", row.names = FALSE)

png("outputs/fig11_temporal_transfer.png", width = 2000, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
cols <- c(glm = "grey20", rf = "grey55", brt = "steelblue")
plot(NA, xlim = range(test_years), ylim = c(0.5, 0.85), xaxt = "n",
     xlab = "Test year", ylab = "AUC", main = paste0("Trained on ", min(train_years), "-", max(train_years)))
axis(1, at = test_years, las = 2)
for (mm in names(cols)) {
  z <- res_t[res_t$method == mm, ]
  lines(z$year, z$AUC, type = "b", pch = 16, col = cols[mm])
}
legend("bottomleft", legend = names(cols), col = cols, pch = 16, lty = 1, bty = "n", horiz = TRUE)
z <- res_t[res_t$method == "glm", ]
plot(z$year, z$prev_observed, type = "b", pch = 16, ylim = c(0, 0.8), xaxt = "n",
     xlab = "Test year", ylab = "Proportion present", main = "Observed vs predicted prevalence")
axis(1, at = test_years, las = 2)
for (mm in names(cols)) {
  zz <- res_t[res_t$method == mm, ]
  lines(zz$year, zz$prev_predicted, lty = 2, col = cols[mm])
}
legend("bottomleft", legend = c("observed", "predicted (dashed)"), lty = c(1, 2),
       pch = c(16, NA), bty = "n")
dev.off()

writeLines(capture.output(sessionInfo()), "outputs/sessionInfo_temporal.txt")
cat("\nFinished.\n")
