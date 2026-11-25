# =============================================================================
# Macoma balthica, SIBES 2015: does a presence model also predict abundance and biomass?
#
# Question (Bijleveld et al. 2018, Sci. Rep. 8: presence-absence of marine
# macrozoobenthos does not generally predict abundance and biomass): for this
# species, with the same two predictors (grain size, elevation), how well do we
# predict (A) presence, (B) how many / how much where it occurs, (C) density
# over all stations (two-part "hurdle" model), and (D) does the predicted
# probability of presence rank stations by abundance and biomass?
#
# Validation: random 5-fold cross-validation and leave-one-basin-out.
#
# Data: SIBES (NIOZ), CC BY 4.0, https://doi.org/10.25850/nioz/7b.b.ug
#       EMODnet Bathymetry DTM 2024 (elevation, m relative to LAT)
# Author: Mitra Naeimi (code written with an AI coding assistant)
# Run from the project root:  Rscript R_Code/04_macoma_abundance.R
# =============================================================================

suppressPackageStartupMessages({
  library(terra)
  library(randomForest)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
dir.create("outputs", showWarnings = FALSE)
set.seed(2015)

sp_id <- 59; yr <- 2015
preds <- c("median_grain_size", "elevation")


# ---- 1. Data: one row per station, abundance and biomass (0 where absent) ----
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))
pa <- merge(samples[samples$year == yr, ], biota[biota$sibes_id == sp_id, ],
            by = "sample_id", all.x = TRUE)
pa$present   <- ifelse(is.na(pa$abundance_m2), 0, 1)
pa$abundance <- ifelse(is.na(pa$abundance_m2), 0, pa$abundance_m2)   # individuals per m2
pa$biomass   <- ifelse(is.na(pa$afdm_m2), 0, pa$afdm_m2)             # g AFDM per m2
dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
pa$elevation <- extract(dem, as.matrix(pa[, c("x", "y")]))[, 1]
d <- pa[complete.cases(pa[, preds]), c("present", "abundance", "biomass", preds, "tidal_basin_name")]
d$fold <- sample(rep(1:5, length.out = nrow(d)))
cat("Stations:", nrow(d), " present:", sum(d$present), "\n")
cat("Present stations: abundance per m2 (median, mean, max):",
    round(median(d$abundance[d$present == 1])), round(mean(d$abundance[d$present == 1])),
    round(max(d$abundance)), "\n")


# ---- 2. Models for one train / test split ------------------------------------
# GLM terms: grain size and elevation, both with a quadratic term (the hump shape seen in the data)
f_glm <- ~ median_grain_size + I(median_grain_size^2) + elevation + I(elevation^2)

fit_predict <- function(tr, te) {
  out <- list()
  # (A) presence
  tr$pf <- factor(tr$present)
  out$p_rf  <- predict(randomForest(pf ~ median_grain_size + elevation, tr, ntree = 500),
                       te, type = "prob")[, "1"]
  out$p_glm <- predict(glm(update(f_glm, present ~ .), binomial, tr), te, type = "response")
  # (B) amount where present, on the log scale; (C) hurdle = P(present) * E(amount | present)
  for (resp in c("abundance", "biomass")) {
    pos <- tr[tr$present == 1 & tr[[resp]] > 0, ]
    pos$ly <- log(pos[[resp]])
    rf <- randomForest(ly ~ median_grain_size + elevation, pos, ntree = 500)
    gl <- lm(update(f_glm, ly ~ .), pos)
    smear_rf  <- mean(exp(pos$ly - predict(rf)))       # Duan smearing factor for back-transformation
    smear_glm <- mean(exp(residuals(gl)))
    out[[paste0(resp, "_pos_rf")]]  <- predict(rf, te)
    out[[paste0(resp, "_pos_glm")]] <- predict(gl, te)
    out[[paste0(resp, "_hurdle_rf")]]  <- out$p_rf  * exp(out[[paste0(resp, "_pos_rf")]])  * smear_rf
    out[[paste0(resp, "_hurdle_glm")]] <- out$p_glm * exp(out[[paste0(resp, "_pos_glm")]]) * smear_glm
    # direct model of density over all stations (zeros included), log(1 + y)
    tr$ly1 <- log1p(tr[[resp]])
    out[[paste0(resp, "_direct_rf")]] <-
      predict(randomForest(ly1 ~ median_grain_size + elevation, tr, ntree = 500), te)
  }
  as.data.frame(out)
}


# ---- 3. Metrics on a set of test predictions ---------------------------------
auc <- function(score, y) {            # rank-based AUC (Mann-Whitney)
  r <- rank(score); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
rho <- function(a, b) if (length(a) >= 20) suppressWarnings(cor(a, b, method = "spearman")) else NA
metrics <- function(te, pr) {
  m <- c(n = nrow(te), n_present = sum(te$present),
         AUC_rf = auc(pr$p_rf, te$present), AUC_glm = auc(pr$p_glm, te$present))
  for (resp in c("abundance", "biomass")) {
    y <- te[[resp]]; pos <- te$present == 1 & y > 0
    for (l in c("rf", "glm")) {
      m[paste0(resp, "_pos_rho_", l)]    <- rho(pr[[paste0(resp, "_pos_", l)]][pos], y[pos])        # amount, where present
      m[paste0(resp, "_pos_R2log_", l)]  <- if (sum(pos) >= 20) 1 - sum((log(y[pos]) - pr[[paste0(resp, "_pos_", l)]][pos])^2) /
                                                 sum((log(y[pos]) - mean(log(y[pos])))^2) else NA
      m[paste0(resp, "_hurdle_rho_", l)] <- rho(pr[[paste0(resp, "_hurdle_", l)]], y)               # all stations
      m[paste0(resp, "_pres_rho_all_", l)] <- rho(pr[[paste0("p_", l)]], y)                         # P(present) as a proxy, all stations
      m[paste0(resp, "_pres_rho_pos_", l)] <- rho(pr[[paste0("p_", l)]][pos], y[pos])               # P(present) as a proxy, occupied stations only
    }
    m[paste0(resp, "_direct_rho_rf")] <- rho(pr[[paste0(resp, "_direct_rf")]], y)
  }
  m
}


# ---- 4. Random 5-fold CV (predictions pooled over folds) ---------------------
preds_cv <- vector("list", 5)
for (k in 1:5) {
  te <- d[d$fold == k, ]
  preds_cv[[k]] <- cbind(te, fit_predict(d[d$fold != k, ], te))
}
cv_all <- do.call(rbind, preds_cv)
cv_res <- metrics(cv_all, cv_all[, setdiff(names(cv_all), names(d))])
cat("\nRandom CV done.\n")


# ---- 5. Leave-one-basin-out ---------------------------------------------------
basins <- sort(unique(d$tidal_basin_name))
lobo_pred <- list(); lobo_res <- list()
for (b in basins) {
  te <- d[d$tidal_basin_name == b, ]
  pr <- fit_predict(d[d$tidal_basin_name != b, ], te)
  lobo_pred[[b]] <- cbind(te, pr)
  lobo_res[[b]]  <- c(metrics(te, pr))
  cat("LOBO done:", b, "\n")
}
lobo_res <- data.frame(basin = basins, do.call(rbind, lobo_res), row.names = NULL)
write.csv(lobo_res, "outputs/abundance_lobo_basins.csv", row.names = FALSE)
lobo_all <- do.call(rbind, lobo_pred)

# summary: random CV, LOBO mean (every basin equal), LOBO pooled (all held-out predictions together)
pooled <- metrics(lobo_all, lobo_all[, setdiff(names(lobo_all), names(d))])
num <- lobo_res[, -1]
summ <- data.frame(metric = names(cv_res), randomCV = cv_res,
                   LOBO_mean_over_basins = colMeans(num[, names(cv_res)], na.rm = TRUE),
                   LOBO_pooled = pooled[names(cv_res)])
summ[, -1] <- round(summ[, -1], 3)
write.csv(summ, "outputs/abundance_summary.csv", row.names = FALSE)
cat("\nSummary (key rows):\n")
print(summ[grepl("^(AUC|abundance_hurdle|abundance_pres|abundance_pos|abundance_direct|biomass_hurdle|biomass_pres|biomass_pos|biomass_direct)", summ$metric), ], row.names = FALSE)


# ---- 6. Figure 12: does the presence probability rank abundance and biomass? -
# Held-out (leave-one-basin-out) predictions pooled; stations grouped in deciles of P(present).
png("outputs/fig12_presence_vs_abundance.png", width = 2200, height = 1100, res = 200)
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
dec <- cut(lobo_all$p_rf, quantile(lobo_all$p_rf, 0:10 / 10), include.lowest = TRUE, labels = FALSE)
for (resp in c("abundance", "biomass")) {
  y <- lobo_all[[resp]]
  m_all <- tapply(y, dec, mean); m_occ <- tapply(y[lobo_all$present == 1], dec[lobo_all$present == 1], mean)
  yl <- if (resp == "abundance") "Mean abundance (individuals per m2)" else "Mean biomass (g AFDM per m2)"
  plot(1:10, m_all, type = "b", pch = 19, log = "y", xlab = "Decile of predicted probability of presence (held-out basin)",
       ylab = yl, ylim = range(c(m_all, m_occ), na.rm = TRUE), main = paste("Macoma 2015:", resp))
  lines(1:10, m_occ, type = "b", pch = 1, lty = 2)
  legend("topleft", bty = "n", legend = c("all stations", "occupied stations only"), pch = c(19, 1), lty = c(1, 2))
}
dev.off()

# Figure 13: per basin, presence AUC next to rank correlation with abundance of the hurdle model
png("outputs/fig13_auc_vs_abundance_by_basin.png", width = 2200, height = 1100, res = 200)
par(mar = c(9, 4, 3, 1))
mat <- rbind(AUC_presence = lobo_res$AUC_rf, Spearman_abundance = lobo_res$abundance_hurdle_rho_rf,
             Spearman_biomass = lobo_res$biomass_hurdle_rho_rf)
colnames(mat) <- lobo_res$basin
barplot(mat, beside = TRUE, las = 2, ylim = c(-0.2, 1), ylab = "AUC or Spearman correlation (test basin)",
        legend.text = rownames(mat), args.legend = list(x = "topright", bty = "n"),
        col = c("grey20", "grey55", "grey85"), main = "Macoma 2015: leave-one-basin-out, random forest")
abline(h = 0)
dev.off()

writeLines(capture.output(sessionInfo()), "outputs/sessionInfo_abundance.txt")
cat("\nFinished. Results in outputs/\n")
