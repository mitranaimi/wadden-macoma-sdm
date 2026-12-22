# biomod2 run 4: projection, uncertainty and extrapolation (workflow of Dragonetti et al. 2026)

Script: `R_Code/08_future_and_uncertainty.R`. Outputs: `outputs/future_uncertainty/`.
Predictors: elevation, median grain size, salinity (2015). Six algorithms (ANN left out, it failed with salinity).

## A. Ensemble and uncertainty (2015)
* Mean held-out Boyce (leave-one-basin-out): GLM 0.70, GAM 0.69, GBM 0.68, RF 0.71, MAXNET 0.80, XGBOOST 0.69.
  All pass the Boyce >= 0.5 rule; the ensemble is the median of the six full models.
* Presence threshold (max TSS) 0.49. Coefficient of variation across algorithms: median 0.25, 95th percentile 0.57.

## B. MESS for each held-out basin
Almost no extrapolation: the share of stations with negative MESS is 0-1.3 % in every basin except Vlie (7 %),
and **0 % in Upper Ems**. The failure in the Ems is not caused by environmental conditions outside the training
range; the model sees familiar values there but the species responds differently (consistent with run 2: a
missing or too coarse variable, not extrapolation).

## C. Sea-level-rise scenarios (illustrative; no sediment accretion; other variables fixed)

| Scenario | Suitable stations now | After | Lost | Gained | Change |
|---|---|---|---|---|---|
| +0.25 m | 1,844 | 1,356 | 495 | 7 | −26.5 % |
| +0.80 m | 1,844 | 425 | 1,438 | 19 | −77.0 % |

* The loss comes from the hump-shaped elevation response (optimum ~2 m above LAT): lowering every station
  moves it away from the optimum. Only Dollard gains a few stations.
* MESS reports 0 % extrapolation, because training already contains a few stations down to −3.3 m. The models
  have very few data at such low elevations, so MESS (a range check) understates the uncertainty here; the
  coefficient of variation rises from 0.24 (+0.25 m) to 0.40 (+0.80 m).
* This is a worst case for a static flat, not a forecast: Wadden Sea flats accrete sediment, and new high
  areas are not represented by the existing sampling grid. The +0.25 m and +0.80 m values are illustrative and
  must be checked against KNMI'23 before being cited.

## D. A projection that can be checked: 2009-2011 → 2020-2022

| Period | Observed prevalence | Predicted share suitable | AUC |
|---|---|---|---|
| 2009-2011 (training) | 0.383 | 0.383 | 0.81 |
| 2020-2022 (projection) | 0.439 | 0.396 | 0.74 |

* Observed prevalence rose by 5.6 points; the model projected +1.3 points.
* Per basin, the **direction** of change is partly right (Spearman r = 0.64 between observed and predicted
  change), but the **size** is far too small: Dollard fell by 28 points, the model projected −1.5;
  Eierlandse Gat rose by 17 points, the model projected +9.
* With slowly changing predictors (sediment, a fixed elevation grid, annual salinity) the model cannot
  reproduce real changes in occupancy. Projections of change from such a model should be read as changes in
  habitat suitability, not as changes in where the species will be.
