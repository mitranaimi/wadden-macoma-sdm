# biomod2 run 3: naive vs expert-informed variables (design of Mancini et al. 2025)

Script: `R_Code/07_naive_vs_expert.R`. Outputs: `outputs/naive_vs_expert/`. SIBES 2015, 4,071 stations.

* **Naive set:** 14 "marine bioclimatic" variables derived automatically from monthly surface temperature and
  salinity (Copernicus Marine, ~7 km; annual mean, min, max, range, seasonality, warmest and coldest quarter),
  reduced by VIF < 3 only. Kept: **mean annual temperature (T_mean) and salinity range (S_range)**, each with only
  25 distinct values.
* **Expert set:** elevation, median grain size, annual mean salinity (reasons in `VARIABLE_SELECTION.md`).
* Same leave-one-basin-out ensemble for both. ANN failed in all 12 expert runs (as in run 2), so the expert
  ensemble uses six algorithms.

## Results (mean over 12 held-out basins)

| Set | Variables | AUC | TSS | Boyce |
|---|---|---|---|---|
| Naive | T_mean, S_range | 0.532 | 0.004 | −0.58 |
| Expert | elevation, grain size, salinity | **0.725** | **0.227** | **0.87** |

* The naive model **does not transfer at all**: AUC ~0.5 and TSS 0 in eleven of twelve basins; Boyce negative
  where defined, and undefined in five basins because predictions are almost constant within the basin.
* Yet at the **basin level** the naive predictions follow observed prevalence (r = 0.79, expert r = 0.70): the
  naive variables describe *which part of the Wadden Sea* a station is in, not *where on the flat* the species lives.
* Schoener's D between the two prediction surfaces 0.83, Spearman r 0.53: broadly similar regional pattern,
  very different local pattern (see `maps_naive_vs_expert.png`: blocky regional colours for naive, the
  elevation-driven band along the barrier islands for expert).
* Variable importance: naive T_mean 0.64, S_range 0.56; expert elevation 0.72, grain size 0.21, salinity 0.20.

## Comparison with Mancini et al. (2025), and a limit of this design
Mancini found similar predictive performance but different variables and maps. Here the naive model also loses
performance. This should not be read as a stronger version of their result: in this design the naive variables
all come from a 7-km ocean model, while the expert set contains station-level elevation and grain size, so
**variable choice and spatial resolution are confounded**. A fair test would give both sets the same resolution.
The result mainly shows that variables which do not vary at the scale of the stations cannot discriminate within
a basin, which is expected (e.g. Guisan & Thuiller 2005).
