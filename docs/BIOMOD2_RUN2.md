# biomod2 run 2: does salinity explain the failure in the Ems-Dollard?

Script: `R_Code/06_biomod2_salinity.R` (helpers in `R_Code/sdm_helpers.R`). Outputs: `outputs/biomod2_salinity/`.
Salinity: Copernicus Marine NWSHELF_MULTIYEAR_PHY_004_009, surface, monthly, ~7 km, annual mean, value of the
nearest water cell (median distance from a station 10.7 km, max 35 km). VIF with salinity: all < 1.5.

## Salinity gradient (2015, basin means)
Upper Ems 27.8, Dollard 28.4, Lower Ems 30.9, Schild 31.9, the other eight basins 32.2-32.9.
The three basins where the model failed are the three least saline.

## A. Spatial test, 2015 (leave-one-basin-out ensemble)

| Basin | Salinity | AUC without | AUC with | Change |
|---|---|---|---|---|
| Upper Ems | 27.8 | 0.478 | 0.553 | +0.075 |
| Dollard | 28.4 | 0.503 | 0.608 | +0.104 |
| Lower Ems | 30.9 | 0.668 | 0.619 | -0.049 |
| other nine basins | 31.9-32.9 | 0.70-0.84 | 0.71-0.82 | -0.02 to +0.04 |

* Salinity gives the two largest gains exactly in the two least saline basins, but Upper Ems stays close to chance.
* Lower Ems gets worse.
* Extrapolation is not the explanation: with the nearest-cell assignment, Ems stations share model cells, so the
  salinity values of a held-out Ems basin lie within the training range. The limit is the 7-km model itself: the
  layer has only ~25 distinct values and cannot resolve the estuarine gradient inside the basins.
* Variable importance with salinity: elevation 0.72, grain size 0.21, salinity 0.20.
* ANN failed in every run with salinity ("single value predicted", unscaled inputs); the ensemble with salinity
  therefore uses six algorithms. ANN was the weakest algorithm without salinity (AUC 0.64).

## B. Temporal test (train 2009-2014, test each year 2015-2022, year-matched salinity)

| | Mean AUC | Mean TSS | Ems basins, AUC (pooled) | Other basins, AUC |
|---|---|---|---|---|
| Without salinity | 0.730 | 0.342 | 0.642 | 0.759 |
| With salinity | 0.740 | 0.364 | 0.651 | 0.748 |

* A small overall gain (+0.01 AUC), almost nothing in the Ems basins (+0.01).
* Predicted prevalence is still flat (0.48-0.52) while observed prevalence varies (0.33-0.51); with salinity it
  even correlates negatively with observed prevalence (r = -0.31). Annual salinity does not explain good and bad years.

## Conclusion
Salinity from a 7-km ocean model points in the expected direction (largest gains in the two least saline basins)
but is too coarse to repair transfer to the Ems-Dollard. The hypothesis is neither confirmed nor rejected; it needs
salinity at the scale of the tidal flats (e.g. Rijkswaterstaat station data or a high-resolution Wadden Sea model).
Year-to-year changes need year-level drivers (winter temperature, recruitment), not salinity.
