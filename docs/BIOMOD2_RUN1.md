# biomod2 run 1 (2015, two predictors): results and lessons

Script: `R_Code/05_biomod2_ensemble.R` (biomod2 4.3.4.8). Workflow after Marcolin et al. (2025) and Mancini et al. (2025).
Blocks = the 12 tidal basins (leave-one-basin-out). 4,071 stations, 1,993 presences, true absences.

1. **VIF < 3** removed mud content (collinear with grain size); kept elevation and median grain size (VIF 1.22).
2. **Seven algorithms** (GLM, GAM, GBM, RF, MAXNET, ANN, XGBOOST), mean over held-out basins:

| Model | AUC | TSS | Boyce |
|---|---|---|---|
| ANN | 0.641 | 0.145 | 0.627 |
| GAM | 0.711 | 0.246 | 0.676 |
| GBM | 0.714 | 0.237 | 0.644 |
| GLM | 0.710 | 0.194 | 0.698 |
| MAXNET | 0.720 | 0.228 | 0.777 |
| RF | 0.649 | 0.209 | 0.654 |
| XGBOOST | 0.697 | 0.239 | 0.728 |
| **Ensemble** (weights = held-out TSS on the other 11 basins) | 0.707 | 0.242 | **0.784** |

3. **No algorithm passes the papers' rule (held-out TSS >= 0.5).** With two predictors the models discriminate only
   moderately; the rule would leave no ensemble.
4. **Filtering on calibration TSS is misleading:** RF has calibration TSS 0.98 but held-out TSS 0.21; XGBOOST 0.53 vs 0.24.
   A calibration filter keeps exactly the models that overfit. Weights and selection must come from held-out data.
5. **The ensemble is not better on AUC or TSS than the best single models, but has the highest Boyce index** (0.78):
   it ranks suitability more consistently.
6. **Same failure as before:** Dollard (AUC 0.50) and Upper Ems (AUC 0.48) are at chance level; Lower Ems is weak (0.67).
7. **Variable importance:** elevation 0.78, grain size 0.16. Response curves peak at about 2 m above LAT and 100-140 µm,
   matching the raw prevalence figures.
8. TSS here uses a threshold chosen on the calibration data, so it is lower than the TSS in `01_macoma_2015.R`
   (where `sdm` chose the threshold on the test data itself, which is optimistic).

Next (run 2): add salinity and test whether transfer to the Ems-Dollard improves; build a "naive" set of all
available layers and compare with the expert set (variable importance, Schoener's D).
