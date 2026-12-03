# Where does *Macoma balthica* live on the Wadden Sea mudflats?

A presence–absence species distribution model for the Baltic tellin *Macoma* (*Limecola*) *balthica*
in the Dutch Wadden Sea, built on the open SIBES monitoring data (NIOZ) and intertidal elevation from
EMODnet, with tests of how well the model transfers between tidal basins and between years.

**Status:** one species; spatial analysis for 2015 and temporal analysis for 2009–2022. Work in progress.

![One-page summary](outputs/poster.png)

**[Interactive map: year-by-year presence and absence, 2008–2022](https://mitranaimi.github.io/wadden-macoma-sdm/)** (source: `docs/index.html`)

**[3D view: seafloor elevation with all 2015 stations](https://mitranaimi.github.io/wadden-macoma-sdm/3d.html)** (source: `docs/3d.html`, data from `R_Code/03_export_3d.R`)

![Distribution of Macoma balthica in 2015](outputs/fig1_map.png)

## Question

Which environmental conditions explain where *M. balthica* occurs on the intertidal flats? Does a
model trained in one part of the Wadden Sea predict the species correctly in another part, and does a
model trained on earlier years predict later years?

## Data

| Source | What | Used here |
|---|---|---|
| **SIBES** (Synoptic Intertidal BEnthic Survey, NIOZ) | Macrozoobenthos and sediment at ~4,100 stations per year, 2008–2022 | 2015: 4,138 stations, presence or true absence of *M. balthica* (`sibes_id` 59), median grain size, mud content, tidal basin |
| **EMODnet Bathymetry DTM 2024** | Gridded elevation, ~115 m, metres relative to Lowest Astronomical Tide (LAT) | Elevation extracted at each station |

SIBES records only presences in the species table. Absences were built from the station table: every
station sampled in 2015 without a *M. balthica* record is an absence. This gives **true absences**
rather than pseudo-absences: 2,028 presences and 2,110 absences (prevalence 49 %).

## Methods

1. **Exploration:** prevalence (proportion of stations with the species) in bins of grain size, mud
   content and elevation, with the number of stations per bin shown on each figure.
2. **Collinearity:** grain size and mud content are strongly correlated (r = −0.84), so mud content was
   dropped. Grain size and elevation are only moderately correlated (r = −0.43) and both were kept.
3. **Models:** GLM, random forest (RF) and boosted regression trees (BRT) with the
   [`sdm`](https://CRAN.R-project.org/package=sdm) package in R; 4,071 stations with complete data.
4. **Evaluation:**
   * random 5-fold cross-validation, repeated twice;
   * **leave-one-basin-out:** each of the 12 tidal basins is used once as an independent test area,
     with the model trained on the other 11. This tests spatial transferability, because neighbouring
     stations on the sampling grid are not independent.

## Results

### Prevalence peaks at intermediate elevation and fine sand

| Grain size | Elevation |
|---|---|
| ![](outputs/fig2_grain_size.png) | ![](outputs/fig4_elevation.png) |

* Prevalence is highest at a median grain size of **100–140 µm** (~75 %) and lowest in coarser sand
  of 160–260 µm (~33–40 %). Mud content shows the same pattern, with a peak at 20–30 % mud.
* Prevalence rises from ~15 % on low flats (0–0.5 m above LAT) to **76–81 % at 1.5–2.25 m**, and falls
  again on the highest flats (2.25–3.25 m: ~30–63 %).
* Bins with fewer than 20 stations (light grey) are not interpreted.

### Elevation is the dominant predictor

![Variable importance](outputs/fig6_varimp.png)

Elevation had a relative importance of ~53–80 % (depending on the metric), about two to three times
that of grain size (~22 %).

### Model performance and transferability

| Method | AUC random CV | AUC leave-one-basin-out (mean) | AUC leave-one-basin-out (weighted by n) |
|---|---|---|---|
| GLM | 0.75 | 0.71 | 0.76 |
| RF  | 0.74 | 0.66 | 0.69 |
| BRT | 0.78 | 0.71 | 0.75 |

![AUC per test basin](outputs/fig8_lobo_auc.png)

* Under random cross-validation BRT performed best. When whole basins were held out, the simple GLM
  transferred as well as BRT, and RF transferred worst. Part of the advantage of the flexible models
  under random CV seems to come from local structure that does not carry over to new areas.
* The model transfers reasonably to most basins (AUC ~0.65–0.84) but **fails in the Ems-Dollard estuary**:
  AUC 0.43–0.52 in Upper Ems and 0.49–0.58 in Dollard, i.e. no better than chance.
* Sample-weighted means are close to random CV because the large basins (e.g. Vlie, 1,237 stations)
  are predicted well, while the basins where the model fails are small. Both means are reported.

## Temporal analysis, 2009–2022 (`R_Code/02_macoma_temporal.R`)

### Data coverage

* **2008 is excluded from all analyses.** By design, sediment was sampled only on a 1,000-m grid that
  year (78 % of samples without sediment data), and the Ems-Dollard estuary was not sampled
  (Bijleveld et al. 2025), so 2008 is not comparable with later years.
* **2020:** only half of the sampling grid was visited (1,684 grid stations instead of ~3,450).
* From 2014 the number of additional random stations doubled (~350 to ~700).

To separate real change from changes in where samples were taken, prevalence was also computed on
**core grid stations** sampled in at least 11 of the 14 years.

### Prevalence rose, fell and fluctuated

![Annual prevalence](outputs/fig9_prevalence_by_year.png)

* Prevalence rose from **31 % in 2009 to 58 % in 2013–2014**, fell to **34 % in 2017**, and fluctuated
  between 40 % and 51 % afterwards.
* All samples and core grid stations give almost the same curve, so the changes are not an artefact of
  the sampling design. The 2020 value (half grid) is in line with the other years.

### The species sits higher and on finer sediment than the average flat, most clearly in poor years

![Niche position](outputs/fig10_niche_position_by_year.png)

* In every year the stations with *M. balthica* were on average **0.11–0.35 m higher** and
  **2–13 µm finer** than all sampled stations.
* This difference was **smallest in years of high prevalence** (2013, 2018, 2020) and largest in years of
  low prevalence (2009, 2017): the correlation between prevalence and the elevation difference across
  the 14 years is r = −0.70 (p = 0.006; grain size: r = 0.59, p = 0.03).
* **Caution:** part of this correlation is expected from the measure itself. When a species occupies
  more stations, the mean of occupied stations moves towards the mean of all stations even if the
  preference does not change. A null model is needed before reading this as expansion into less
  suitable habitat in good years.
* The mean elevation of all stations is higher in 2020 (1.27 m) because only a 1,000-m grid was sampled.

### A model of the earlier years ranks stations well later, but cannot predict good and bad years

Models (GLM, RF, BRT) were trained on 2009–2014 (23,176 records) and tested on each year 2015–2022.

![Temporal transfer](outputs/fig11_temporal_transfer.png)

| Method | Mean AUC 2015–2022 | Range |
|---|---|---|
| GLM | 0.71 | 0.63–0.75 |
| RF  | 0.71 | 0.66–0.76 |
| BRT | 0.72 | 0.66–0.77 |

* Discrimination in later years (AUC ~0.71) is similar to the spatial test, i.e. the elevation and
  sediment preferences are fairly stable over time. It was weakest in 2018 and 2020.
* The **predicted prevalence is flat (~0.47 every year)**, while the observed prevalence varied
  between 0.33 and 0.51. Elevation is a single 2024 grid and sediment changes little, so the model has no
  information about what makes one year better than another. Year-to-year changes in occurrence are
  driven by something not in the model (for example recruitment success, winter temperature or
  predation).

## Presence versus abundance and biomass (`R_Code/04_macoma_abundance.R`)

The SIBES group has shown that occupancy of macrozoobenthos species does not generally predict their abundance and
biomass (Bijleveld et al. 2018, *Sci. Rep.* 8; 16 species, compared at aggregated scales: years and basins). I ask a related
but different, station-level question for one species: with the same two predictors (grain size, elevation) and the 2015
stations, how far does a presence model also predict abundance and biomass of *M. balthica*? Four questions, each answered with random forest and with a
GLM (quadratic terms): (A) presence; (B) the amount (log abundance or log biomass) at occupied stations; (C) density over
all stations from a two-part model, P(present) × expected amount; (D) does the predicted **probability of presence**
alone rank stations by abundance and biomass? Validation: random 5-fold CV and leave-one-basin-out (pooled held-out
predictions). Rank correlations are Spearman's ρ.

| Result (random CV / leave-one-basin-out, pooled) | Random forest | GLM |
|---|---|---|
| (A) Presence, AUC | 0.73 / 0.70 | 0.75 / 0.73 |
| Abundance, all stations: ρ with P(present) | 0.46 / 0.41 | 0.51 / 0.47 |
| Abundance, all stations: ρ with two-part model | 0.50 / 0.45 | 0.49 / 0.48 |
| (B) Abundance, occupied stations only: ρ with amount model | 0.40 / 0.36 | 0.45 / 0.43 |
| Abundance, occupied stations only: ρ with P(present) | 0.38 / 0.35 | 0.45 / 0.43 |
| Biomass, all stations: ρ with P(present) | 0.40 / 0.34 | 0.42 / 0.38 |
| (B) Biomass, occupied stations only: ρ with amount model | 0.14 / 0.03 | 0.20 / 0.00 |

![Presence probability and abundance or biomass](outputs/fig12_presence_vs_abundance.png)

* **Presence ranks abundance moderately and biomass less well.** At all stations ρ is about 0.4–0.5 for abundance and
  0.35–0.4 for biomass. A large part of this simply comes from separating empty from occupied stations.
* **Among occupied stations the picture is weaker.** Abundance is ranked moderately (ρ ≈ 0.4), but a model built for
  abundance is no better than the presence probability itself (GLM 0.43 vs 0.43 on held-out basins). Biomass at
  occupied stations is hardly predictable from grain size and elevation (ρ ≤ 0.2, about 0 on held-out basins).
* **The amount models explain little.** R² on the log scale is 0.13–0.16 for abundance with random CV, and when
  basins are held out the per-basin R² is on average below zero, i.e. worse than predicting the mean.
* **It fails where presence fails.** In Dollard and Upper Ems the rank correlation with abundance is negative
  (`outputs/fig13_auc_vs_abundance_by_basin.png`); the GLM again transfers at least as well as the random forest.
* This is in line with the group's message that occupancy predicts abundance only partly and biomass worse, but the scale differs
  (stations, not yearly or basin means) and with two predictors, one species and one year it is not a test of their result.

Caveats: the amount models use only occupied stations with biomass above zero; abundance is very skewed (median 115,
mean 247, maximum 9,008 individuals per m² at occupied stations), so a few dense stations matter and ranks are used;
counts come from small cores and are noisy; elevation is from 2024 (see Limitations); the back-transformation of the
log models uses a smearing factor. Tables: `outputs/abundance_summary.csv`, `outputs/abundance_lobo_basins.csv`.

Reading notes and a roadmap of what I would do next: [`docs/READING_NOTES.md`](docs/READING_NOTES.md), [`docs/ROADMAP.md`](docs/ROADMAP.md).

## Interpretation (hypotheses, not tested here)

* Elevation is a proxy for emersion time. Low flats are submerged longer and the highest flats are dry
  longer; either may be less suitable for *M. balthica*.
* The Ems-Dollard is an estuary with lower and more variable salinity. A model that knows only sediment
  and elevation cannot represent this, which may explain the failure to transfer there.

## Limitations

* **2017 and 2018** were sampled but, according to the SIBES data paper, not processed in the laboratory at the time (lack of funding) and processed years later. Both years are complete in the data I used (about 99 % of samples have biota records), but 2017 has the lowest mean number of taxa per sample (6.5) and the lowest total abundance of 2009–2022, and 2018 is among the highest (8.5 taxa), so I read the 2017 dip and the 2018 rise with caution; they may be partly real (weak and then strong recruitment) and partly an effect of late processing.
* The spatial model and the basin test use one year (2015) only.
* **Elevation is from 2024**, while the survey is from 2015; flats and channels move, so some stations
  may have a different elevation today. The grid (~115 m) is coarse near channels: 2.4 % of stations
  fall below LAT or above 3 m. They were kept.
* Only two predictors. Salinity, inundation time, currents, food and predation are not included, and
  AUC ~0.75 means much of the variation is unexplained.
* Response curves of RF/BRT are flat outside the main data range (below ~0 m and above ~2.5 m
  elevation); these parts are extrapolation and do not show the decline seen in the raw data above 2.25 m.
* Stations within a basin are still spatially autocorrelated; leave-one-basin-out tests transfer
  between basins, not within them.

## Next steps

1. **Drivers of good and bad years:** add year-varying covariates (e.g. winter temperature, recruitment) to explain the fluctuations in prevalence.
2. **Salinity:** add a salinity or estuarine-gradient variable and test whether transfer to the Ems-Dollard improves.
3. **Year-matched elevation:** use Rijkswaterstaat *vaklodingen* (20 m, repeated surveys) instead of a single 2024 grid.
4. **Abundance and biomass:** a first comparison is done above (two predictors, one species, one year); next: more predictors and years, other species, and the community.
5. **Other species:** the script takes the species id and year as parameters.
6. **Null model** for the link between prevalence and niche position (randomly reassigning presences within each year at the observed prevalence).

## Reproduce

```
sibes_project/
├── R_Code/01_macoma_2015.R     # spatial analysis 2015, from raw data to figures
├── R_Code/02_macoma_temporal.R # temporal analysis 2009-2022
├── data/                       # not in the repository, see below
│   ├── samples.csv  biota.csv  species.csv
│   └── env/emodnet_dtm2024_wadden.nc
└── outputs/                    # figures, tables, sessionInfo.txt
```

Download the data (~25 MB):

```bash
mkdir -p data/env
B="https://doi.nioz.nl/dataset/95a5d109-1c31-4f1c-b6af-e0ef3892d83b/resource"
curl -L -o data/samples.csv "$B/fb62c1db-4f16-4753-a5ce-6f48f3dcbf7c/download/samples.csv"
curl -L -o data/biota.csv   "$B/21c5c418-0165-4361-b65b-a59877897677/download/biota.csv"
curl -L -o data/species.csv "$B/5de9ee94-8025-4dd7-b462-b4b937ae0068/download/species.csv"
curl -L -o data/env/emodnet_dtm2024_wadden.nc "https://erddap.emodnet.eu/erddap/griddap/bathymetry_dtm_2024.nc?elevation%5B(52.85):1:(53.6)%5D%5B(4.7):1:(7.3)%5D"
```

Then, from the project folder:

```bash
Rscript R_Code/01_macoma_2015.R
Rscript R_Code/02_macoma_temporal.R
Rscript R_Code/04_macoma_abundance.R   # presence versus abundance and biomass (needs randomForest, about 4 minutes)
```

R 4.6 with `sdm`, `terra`, `usdm`, `randomForest` and `gbm`. Each script takes about 5–10 minutes.

## Data sources and licences

* SIBES data: NIOZ, CC BY 4.0, <https://doi.org/10.25850/nioz/7b.b.ug>.
  Data paper: Bijleveld, A. I. et al. (2025). SIBES: Long-term and large-scale monitoring of intertidal
  macrozoobenthos and sediment in the Dutch Wadden Sea. *Scientific Data*.
  <https://doi.org/10.1038/s41597-025-04540-9>
* EMODnet Bathymetry Consortium: EMODnet Digital Bathymetry (DTM 2024), accessed through
  EMODnet ERDDAP (`bathymetry_dtm_2024`).
* Naimi, B. & Araújo, M. B. (2016). sdm: a reproducible and extensible R platform for species
  distribution modelling. *Ecography*, 39, 368–375.

## Author

Mitra Naeimi, PhD (Remote Sensing and GIS) · ORCID [0009-0003-3341-2263](https://orcid.org/0009-0003-3341-2263)

The analysis code was developed with the help of an AI coding assistant. Licence for the code: MIT.
