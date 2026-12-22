# =============================================================================
# Macoma (Limecola) balthica, SIBES 2015: ensemble SDM following the workflow of
# Marcolin et al. (2025, J. Biogeogr. 52: e70019) and
# Mancini et al. (2025, J. Biogeogr. 52: e70037):
#   expert-informed predictors -> VIF < 3 -> several algorithms in biomod2 ->
#   spatial-block validation (here: one tidal basin per block) -> models with
#   TSS >= threshold kept -> weighted ensemble -> ensemble validated on the
#   held-out blocks -> TSS-optimal threshold, Boyce index, response curves.
# Differences from the papers: true presence-absence data (no background points),
# blocks are the 12 tidal basins (leave-one-basin-out), default model settings.
#
# Author: Mitra Naeimi
# Run from the project root:  Rscript R_Code/05_biomod2_ensemble.R
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)
  library(usdm)
  library(biomod2)
})

if (basename(getwd()) != "sibes_project") setwd("~/Desktop/phd_mitra/sibes_project")
out <- "outputs/biomod2"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(2015)

sp_id      <- 59                      # Macoma balthica in species.csv
yr         <- 2015
algos      <- c("GLM", "GAM", "GBM", "RF", "MAXNET", "ANN", "XGBOOST")
tss_thresh <- 0.5                     # quality filter used in both papers


# ---- 1. Presence-absence table (same as 01_macoma_2015.R) -------------------
samples <- read.csv("data/samples.csv")
biota   <- read.csv("data/biota.csv")
samples$year <- as.integer(substr(samples$date, 1, 4))

s_yr <- samples[samples$year == yr, ]
sp   <- biota[biota$sibes_id == sp_id, ]
pa   <- merge(s_yr, sp, by = "sample_id", all.x = TRUE)
pa$present <- ifelse(is.na(pa$abundance_m2), 0, 1)

dem <- rast("data/env/emodnet_dtm2024_wadden.nc")
pa$elevation <- extract(dem, as.matrix(pa[, c("x", "y")]))[, 1]


# ---- 2. Expert-informed candidates, then VIF < 3 ----------------------------
# Candidates and the reasons for them: docs/VARIABLE_SELECTION.md
cand <- c("elevation", "median_grain_size", "percentage_mud")
d <- pa[complete.cases(pa[, cand]), c("present", cand, "x", "y", "tidal_basin_name")]
cat("Records:", nrow(d), " presences:", sum(d$present), "\n")

v <- vifstep(d[, cand], th = 3)
print(v)
preds <- setdiff(cand, v@excluded)
cat("Predictors kept:", paste(preds, collapse = ", "), "\n")


# ---- 3. biomod2 data and leave-one-basin-out blocks -------------------------
bm_data <- BIOMOD_FormatingData(
  resp.var  = d$present,
  expl.var  = d[, preds],
  resp.xy   = d[, c("x", "y")],
  resp.name = "Macoma"
)

# One column per basin: TRUE = used for calibration, FALSE = held out.
basins <- sort(unique(d$tidal_basin_name))
cv_tab <- sapply(basins, function(b) d$tidal_basin_name != b)
colnames(cv_tab) <- paste0("_allData_RUN", seq_along(basins))
run_basin <- setNames(basins, colnames(cv_tab))
cv_tab <- cbind(cv_tab, "_allData_allRun" = TRUE)   # full model on all data


# ---- 4. Single models -------------------------------------------------------
bm_mod <- BIOMOD_Modeling(
  bm.format         = bm_data,
  modeling.id       = "lobo",
  models            = algos,
  CV.strategy       = "user.defined",
  CV.user.table     = cv_tab,
  CV.do.full.models = TRUE,
  metric.eval       = c("TSS", "AUCroc", "BOYCE"),
  var.import        = 3,
  seed.val          = 2015
)

ev <- get_evaluations(bm_mod)
ev$basin <- run_basin[paste0("_allData_", ev$run)]
write.csv(ev, file.path(out, "single_model_evaluations.csv"), row.names = FALSE)

# Held-out performance per algorithm (mean over the 12 basins)
held <- ev[ev$run != "allRun", ]
single_summary <- aggregate(validation ~ algo + metric.eval, data = held,
                            FUN = function(z) round(mean(z, na.rm = TRUE), 3))
single_summary <- reshape(single_summary, idvar = "algo", timevar = "metric.eval",
                          direction = "wide")
cat("\nSingle models, mean over held-out basins:\n"); print(single_summary)
write.csv(single_summary, file.path(out, "single_model_summary.csv"), row.names = FALSE)


# ---- 5. Ensemble validated on the held-out basins ---------------------------
# Lesson from the first run: filtering on TSS of the CALIBRATION data kept only RF and
# XGBOOST, which fit the training data almost perfectly (RF calibration TSS ~0.98) but
# transfer no better than the others. So, as in the papers, models are judged on
# held-out data. For each test basin, every algorithm gets a weight equal to its mean
# held-out TSS over the OTHER 11 basins (the test basin is never used to weight or
# select). The papers' rule keeps only algorithms with held-out TSS >= 0.5; we report
# how many pass and also build the ensemble from all algorithms weighted by held-out TSS.
# Presence threshold: maximises TSS on the calibration data of that run.
pred_all <- get_predictions(bm_mod)             # predictions on all records, 0-1000
tss_val  <- ev[ev$metric.eval == "TSS" & ev$run != "allRun", ]

tss_at <- function(obs, p, th) {
  pr <- p >= th
  sens <- sum(pr & obs == 1) / sum(obs == 1)
  spec <- sum(!pr & obs == 0) / sum(obs == 0)
  sens + spec - 1
}
best_threshold <- function(obs, p) {
  ths <- seq(0.01, 0.99, by = 0.01)
  ths[which.max(sapply(ths, function(t) tss_at(obs, p, t)))]
}
# Continuous Boyce index (Hirzel et al. 2006): Spearman correlation between
# suitability class and the predicted-to-expected ratio, moving window of width 0.1.
boyce <- function(p_all, p_pres, w = 0.1, step = 0.01) {
  lo <- seq(min(p_all), max(p_all) - w, by = step)
  pe <- sapply(lo, function(a) {
    e <- mean(p_all >= a & p_all < a + w)
    o <- mean(p_pres >= a & p_pres < a + w)
    if (e == 0) NA else o / e
  })
  ok <- !is.na(pe)
  if (sum(ok) < 3) return(NA)
  cor(lo[ok] + w / 2, pe[ok], method = "spearman")
}
auc <- function(obs, p) {
  r <- rank(p); n1 <- sum(obs == 1); n0 <- sum(obs == 0)
  (sum(r[obs == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

ens_rows <- list()
for (run in names(run_basin)) {
  r_short <- sub("_allData_", "", run)
  others  <- tss_val[tss_val$run != r_short, ]
  w_algo  <- tapply(others$validation, others$algo, mean, na.rm = TRUE)
  n_pass  <- sum(w_algo >= tss_thresh)
  w_algo  <- pmax(w_algo, 0)

  p_runs <- pred_all[pred_all$run == r_short, ]
  p_wide <- tapply(p_runs$pred, list(p_runs$points, p_runs$algo), mean) / 1000
  w      <- w_algo[colnames(p_wide)]
  p_ens  <- as.vector(p_wide %*% w / sum(w))

  cal  <- cv_tab[, run]
  th   <- best_threshold(d$present[cal], p_ens[cal])
  obs  <- d$present[!cal]; pt <- p_ens[!cal]
  ens_rows[[run]] <- data.frame(basin = run_basin[run], n_pass_0.5 = n_pass,
                                n_test = length(obs), prevalence = round(mean(obs), 2),
                                AUC = auc(obs, pt), TSS = tss_at(obs, pt, th),
                                Boyce = boyce(pt, pt[obs == 1]), threshold = th)
}
ens <- do.call(rbind, ens_rows); rownames(ens) <- NULL
ens[, c("AUC", "TSS", "Boyce")] <- round(ens[, c("AUC", "TSS", "Boyce")], 3)
cat("\nEnsemble, per held-out basin:\n"); print(ens)
write.csv(ens, file.path(out, "ensemble_lobo_basins.csv"), row.names = FALSE)

cmp <- rbind(
  data.frame(model = single_summary$algo, AUC = single_summary$validation.AUCroc,
             TSS = single_summary$validation.TSS, Boyce = single_summary$validation.BOYCE),
  data.frame(model = "ENSEMBLE", AUC = round(mean(ens$AUC), 3),
             TSS = round(mean(ens$TSS), 3), Boyce = round(mean(ens$Boyce, na.rm = TRUE), 3)))
cat("\nMean over the 12 held-out basins, single models vs ensemble:\n"); print(cmp)
write.csv(cmp, file.path(out, "single_vs_ensemble.csv"), row.names = FALSE)


# ---- 6. Final ensemble for interpretation -----------------------------------
# All leave-one-basin-out models (12 runs x 7 algorithms), weighted by their held-out TSS.
bm_em <- BIOMOD_EnsembleModeling(
  bm.mod                = bm_mod,
  models.chosen         = setdiff(get_built_models(bm_mod),
                                  get_built_models(bm_mod, run = "allRun")),
  em.by                 = "all",
  em.algo               = c("EMwmean"),
  metric.select         = "TSS",
  metric.select.dataset = "validation",
  metric.select.thresh  = 0,
  metric.eval           = c("TSS", "AUCroc", "BOYCE"),
  var.import            = 3,
  seed.val              = 2015
)
em_ev <- get_evaluations(bm_em)
cat("\nFinal ensemble, evaluated on all data (not independent):\n")
print(em_ev[, c("full.name", "metric.eval", "cutoff", "calibration")])
write.csv(em_ev, file.path(out, "ensemble_full_evaluations.csv"), row.names = FALSE)


# ---- 7. Variable importance and response curves -----------------------------
vi <- get_variables_importance(bm_em)
vi_mean <- aggregate(var.imp ~ expl.var + algo, data = vi, FUN = mean)
cat("\nVariable importance (ensemble):\n"); print(vi_mean)
write.csv(vi_mean, file.path(out, "variable_importance.csv"), row.names = FALSE)

png(file.path(out, "response_curves.png"), width = 2000, height = 1000, res = 200)
print(bm_PlotResponseCurves(bm_em, models.chosen = get_built_models(bm_em),
                            fixed.var = "median", do.plot = FALSE)$plot)
dev.off()


# ---- 8. Comparison table and figure -----------------------------------------
old <- read.csv("outputs/evaluation_summary.csv")   # from 01_macoma_2015.R (sdm)
cat("\nEarlier sdm results (GLM/RF/BRT):\n"); print(old)

png(file.path(out, "ensemble_lobo_auc.png"), width = 2000, height = 1100, res = 200)
par(mar = c(9, 4, 3, 1))
barplot(ens$AUC, names.arg = ens$basin, las = 2, ylim = c(0, 1),
        ylab = "AUC (held-out basin)", col = "steelblue",
        main = "biomod2 ensemble: leave-one-basin-out")
abline(h = 0.5, lty = 2)
dev.off()


# ---- 9. Session info --------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("\nFinished. Results in", out, "\n")
