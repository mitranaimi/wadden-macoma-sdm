# Reading notes

The sources behind this analysis, how closely each has been read so far, and what it changed. These notes were drafted with
the help of an AI assistant, like the code. They are short on purpose and only state what the texts say.

| Source | Read how closely | What I took from it |
|---|---|---|
| Bijleveld et al. (2025), *SIBES: Long-term and large-scale monitoring of intertidal macrozoobenthos and sediment in the Dutch Wadden Sea*, Scientific Data 12:239 | Most sections (not the references) | Sampling design (500 m grid plus random stations, revisited yearly), changes that matter for trends (2008 sediment on a 1,000 m grid and no Ems-Dollard; 2020 half grid; random stations doubled from 2014; 2017–2018 samples not processed at the time), deep-burrowing species under-sampled. |
| Bijleveld et al. (2018), *Presence-absence of marine macrozoobenthos does not generally predict abundance and biomass*, Scientific Reports 8 | Summary of the open-access text (AI-assisted); to be read in full | Sixteen species, 2008–2015. Occupancy and abundance or biomass were compared at three aggregated scales (yearly for the whole Wadden Sea, yearly within basins, between basins within a year). Abundance–occupancy was generally positive but strong for only five species; biomass–occupancy was much weaker and sometimes negative; relations were weaker at local scales. *L. balthica* belongs to the planktonic-larvae species with stronger relations than limited-dispersal species. Conclusion: no generic relationship. |
| Beukema, Dekker & Drent (2017), *Parallel changes of Limecola (Macoma) balthica populations in the Dutch Wadden Sea*, Marine Ecology Progress Series 585:71–79 (NIOZ repository postprint) | Abstract and parts of introduction, methods and results | Annual recruitment (spat per m² in late summer) was synchronous between four distant areas, with a long-term decline and failures around 2005–2008; recruitment in earlier decades was higher after cold winters, linked to predation on very small post-larvae; adult survival was not synchronous; adult density and biomass changed in parallel and were low from about 2005. Year-to-year changes in stock were moderate, with long runs up or down. |
| Dekker & Beukema (2007), long-term variability in productivity of *M. balthica* on Dutch tidal flats (Marine Ecology Progress Series) | Search summary of the abstract only (full text not retrieved) | Productivity ratio higher on high near-coast flats than on low off-shore flats, in line with higher mortality on high flats. |

## What this changed in my analysis

* **Scale of the abundance question.** The 2018 paper works with aggregated occupancy (per year or basin). My abundance
  analysis is a station-level question for one species, so it is related but not the same test. I changed the README
  wording accordingly.
* **Good and bad years.** Recruitment is synchronous across the Wadden Sea, so I should expect a *shared* year effect
  across basins, which a model that only sees sediment and elevation cannot represent. This supports adding year
  effects and a recruitment proxy (see `ROADMAP.md`).
* **Runs, not jumps.** Stock changes are described as long runs up or down, which fits the rise from 31 % (2009) to
  58 % (2013–14) and the later fall in my prevalence curve, and suggests using the previous year as a predictor.

## Not read yet

Other work from the group on spatial structure and food-web links of *M. balthica*, and the published work on
recruitment and temperature after 2010. I would read these first if I joined.
