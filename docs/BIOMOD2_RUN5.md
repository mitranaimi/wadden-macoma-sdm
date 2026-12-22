# Run 5: measured salinity (Rijkswaterstaat) instead of the 7-km model

Scripts: `R_Code/download_rws_salinity.py` (Rijkswaterstaat Waterwebservices DDAPI 2.0, SALNTT, surface water,
2009-2022) and `R_Code/09_rws_salinity.R`. Outputs: `outputs/rws_salinity/`.

## Data
* 18 stations with data in 2009-2022; 8-9 stations with >= 6 measurements per year (16 in 2009). No station
  between Ameland (5.7° E) and the Ems mouth (6.7° E) in most years.
* The Eemshaven continuous sensor (2017-2022) reports salinity x1000; rescaled.
* 2015 station means: Groote Gat noord (Dollard) 15.1, Bocht van Watum (Ems) 21.0, Doove Balg west (near the
  Den Oever sluices) 26.3, the other stations 29-32. **Copernicus overestimates salinity by 4.6 on average and by
  12.7 in the Dollard** (27.8 vs 15.1).

## Salinity layers (leave-one-station-out, all years)

| Layer | RMSE | Bias |
|---|---|---|
| Copernicus only | 5.86 | +4.56 |
| IDW of stations | 3.75 | −0.07 |
| Hybrid (Copernicus + IDW of station residuals) | **3.39** | −0.01 |

## A. Spatial test 2015 (leave-one-basin-out ensemble, AUC)

| Basin | Salinity (hybrid) | No salinity | Copernicus | IDW | Hybrid |
|---|---|---|---|---|---|
| Dollard | 16.3 | 0.50 | 0.61 | 0.57 | **0.66** |
| Upper Ems | 20.6 | 0.48 | 0.55 | 0.49 | 0.51 |
| Lower Ems | 29.0 | 0.67 | 0.62 | 0.72 | **0.73** |
| Mean of 12 basins | | 0.707 | 0.725 | 0.723 | **0.733** |
| Mean of 3 Ems basins | | 0.550 | 0.593 | 0.591 | **0.635** |

* Measured salinity improves the Dollard (+0.16) and, unlike the 7-km layer, also the Lower Ems (+0.07).
* **Upper Ems stays at chance level** with every layer.
* MESS: with measured salinity, 73 % of Dollard stations are outside the training range when the Dollard is held
  out (it is the only basin that fresh), so the Dollard gain is achieved under extrapolation. Vlie: 40 %.

## B. Temporal test (train 2009-2014, test 2015-2022)

| Set | AUC all | AUC Ems basins | AUC other basins |
|---|---|---|---|
| No salinity | 0.730 | 0.623 | 0.758 |
| Copernicus | 0.738 | 0.652 | 0.749 |
| Hybrid | **0.746** | **0.664** | 0.757 |

## Conclusion
Measured salinity supports the hypothesis better than the 7-km model: the gain is concentrated in the Ems
basins (spatial +0.085, temporal +0.04) and the other basins are unchanged. It does not repair Upper Ems, so
salinity is part of the explanation, not all of it. Possible further factors (not tested): the very high
turbidity and fine-sediment dynamics of the Ems estuary, dredging and port activity, and the sparse station
network (straight-line interpolation with 8-9 stations).
