# =============================================================================
# Shared helpers for the biomod2 scripts (05, 06).
# =============================================================================

# TSS at a given probability threshold
tss_at <- function(obs, p, th) {
  pr <- p >= th
  sens <- sum(pr & obs == 1) / sum(obs == 1)
  spec <- sum(!pr & obs == 0) / sum(obs == 0)
  sens + spec - 1
}

# Threshold that maximises TSS
best_threshold <- function(obs, p) {
  ths <- seq(0.01, 0.99, by = 0.01)
  ths[which.max(sapply(ths, function(t) tss_at(obs, p, t)))]
}

# Continuous Boyce index (Hirzel et al. 2006): Spearman correlation between
# suitability class and the predicted-to-expected ratio, moving window of width 0.1.
boyce <- function(p_all, p_pres, w = 0.1, step = 0.01) {
  if (diff(range(p_all)) <= w) return(NA)   # predictions almost constant: index undefined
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

# AUC (Mann-Whitney)
auc <- function(obs, p) {
  r <- rank(p); n1 <- sum(obs == 1); n0 <- sum(obs == 0)
  (sum(r[obs == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Value of a coarse raster at each point, taken from the nearest non-NA cell
# (many intertidal stations fall in cells that the ocean model treats as land).
# Returns the value and the distance (km) to that cell.
nearest_water <- function(r, xy, lat0 = 53.3) {
  wc <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
  kx <- cos(lat0 * pi / 180) * 111; ky <- 111
  idx <- sapply(seq_len(nrow(xy)), function(i)
    which.min(((wc$x - xy[i, 1]) * kx)^2 + ((wc$y - xy[i, 2]) * ky)^2))
  dist <- sqrt(((wc$x[idx] - xy[, 1]) * kx)^2 + ((wc$y[idx] - xy[, 2]) * ky)^2)
  data.frame(value = wc[idx, 3], dist_km = dist)
}

# biomod2 leave-one-basin-out: single models + ensemble scored on each held-out basin.
# Ensemble weights for a test basin = mean held-out TSS of each algorithm over the
# OTHER basins (the test basin is never used to weight); presence threshold chosen on
# the calibration data of that run.
lobo_ensemble <- function(d, preds, algos, label, seed = 2015) {
  bm_data <- BIOMOD_FormatingData(resp.var = d$present, expl.var = d[, preds, drop = FALSE],
                                  resp.xy = d[, c("x", "y")], resp.name = label)
  basins <- sort(unique(d$tidal_basin_name))
  cv_tab <- sapply(basins, function(b) d$tidal_basin_name != b)
  colnames(cv_tab) <- paste0("_allData_RUN", seq_along(basins))
  run_basin <- setNames(basins, colnames(cv_tab))

  bm_mod <- BIOMOD_Modeling(bm.format = bm_data, modeling.id = label, models = algos,
                            CV.strategy = "user.defined", CV.user.table = cv_tab,
                            CV.do.full.models = FALSE,
                            metric.eval = c("TSS", "AUCroc", "BOYCE"),
                            var.import = 3, seed.val = seed)
  ev <- get_evaluations(bm_mod)
  ev$basin <- run_basin[paste0("_allData_", ev$run)]
  pred_all <- get_predictions(bm_mod)
  tss_val  <- ev[ev$metric.eval == "TSS", ]

  rows <- list()
  held_pred <- rep(NA_real_, nrow(d))     # each station predicted by the model that did not see its basin
  for (run in names(run_basin)) {
    r_short <- sub("_allData_", "", run)
    others  <- tss_val[tss_val$run != r_short, ]
    w_algo  <- pmax(tapply(others$validation, others$algo, mean, na.rm = TRUE), 0)
    p_runs  <- pred_all[pred_all$run == r_short, ]
    p_wide  <- tapply(p_runs$pred, list(p_runs$points, p_runs$algo), mean) / 1000
    p_ens   <- as.vector(p_wide %*% w_algo[colnames(p_wide)] / sum(w_algo[colnames(p_wide)]))
    cal <- cv_tab[, run]
    th  <- best_threshold(d$present[cal], p_ens[cal])
    obs <- d$present[!cal]; pt <- p_ens[!cal]
    held_pred[!cal] <- pt
    rows[[run]] <- data.frame(set = label, basin = run_basin[run], n_test = length(obs),
                              AUC = auc(obs, pt), TSS = tss_at(obs, pt, th),
                              Boyce = boyce(pt, pt[obs == 1]))
  }
  ens <- do.call(rbind, rows); rownames(ens) <- NULL

  single <- aggregate(validation ~ algo + metric.eval, data = ev, FUN = mean, na.rm = TRUE)
  single <- reshape(single, idvar = "algo", timevar = "metric.eval", direction = "wide")
  single$set <- label

  vi <- get_variables_importance(bm_mod)
  vi <- aggregate(var.imp ~ expl.var, data = vi, FUN = mean)
  vi$set <- label

  list(model = bm_mod, eval = ev, ensemble = ens, single = single, varimp = vi,
       held_pred = held_pred)
}

# Schoener's D between two suitability surfaces over the same points (0 = no overlap, 1 = identical),
# as used for niche similarity in Mancini et al. (2025)
schoener_d <- function(p1, p2) {
  ok <- !is.na(p1) & !is.na(p2)
  1 - 0.5 * sum(abs(p1[ok] / sum(p1[ok]) - p2[ok] / sum(p2[ok])))
}

# Multivariate environmental similarity surface (MESS; Elith et al. 2010) for points.
# ref: data.frame of training values; new: data.frame of values to project to (same columns).
# Negative values = at least one variable outside the training range (extrapolation).
mess_points <- function(ref, new) {
  per_var <- sapply(names(ref), function(v) {
    r <- ref[[v]]; p <- new[[v]]
    mn <- min(r); mx <- max(r); rg <- mx - mn
    f <- sapply(p, function(z) 100 * mean(r < z))
    ifelse(f == 0, (p - mn) / rg * 100,
    ifelse(f <= 50, 2 * f,
    ifelse(f < 100, 2 * (100 - f), (mx - p) / rg * 100)))
  })
  if (is.null(dim(per_var))) per_var <- matrix(per_var, nrow = 1)
  data.frame(mess = apply(per_var, 1, min),
             most_dissimilar = names(ref)[apply(per_var, 1, which.min)])
}
