# Expert-informed variable selection for *Macoma balthica*

Following the approach of Mancini et al. (2025, *J. Biogeogr.* 52: e70037): candidate predictors are chosen
from the biology of the species first, and only then filtered for collinearity (VIF < 3, `usdm::vifstep`).

| Variable | Why it should matter (hypothesis) | Available now? | Source |
|---|---|---|---|
| **Elevation** (m above LAT) | Proxy for emersion time. *M. balthica* feeds when submerged (deposit and suspension feeding), so very high flats leave too little feeding time; low flats are exposed to more predation and disturbance. Expect a hump-shaped response. | Yes | EMODnet DTM 2024 |
| **Median grain size** (µm) | Burrowing infaunal bivalve of fine sandy and muddy sediments; deposit feeding needs organic-rich fine sediment. Expect highest occurrence on fine sand. | Yes | SIBES |
| **Mud content** (%) | Same mechanism as grain size; strongly correlated with it (r = −0.84), so only one of the two can be kept. | Yes (dropped by VIF) | SIBES |
| **Salinity** | Estuarine tolerance limit; may explain the transfer failure in the Ems-Dollard. | Not yet | Copernicus Marine / Rijkswaterstaat |
| **Winter water temperature** | Mild winters are linked to poor recruitment (year-level driver). | Not yet | Rijkswaterstaat / Copernicus Marine |

Variables deliberately **not** used: generic bioclimatic layers (air temperature, precipitation). At the scale of
one tidal system they hardly vary between stations, and they do not describe the conditions an infaunal
bivalve experiences.

Run 1 (this script) uses the variables available now. Runs with salinity and a "naive" set of all available
layers follow when those layers are downloaded.
