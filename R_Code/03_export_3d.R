# Export elevation grid and 2015 stations for the interactive 3D view (docs/3d.html)
library(terra); library(jsonlite)
r  <- rast("data/env/emodnet_dtm2024_wadden.nc")
ra <- aggregate(r, fact = 4, fun = "mean", na.rm = TRUE)
# keep only the surface within 6 km of any SIBES station (the rest of the grid is noisy or empty)
s  <- read.csv("data/samples.csv"); s <- s[!is.na(s$x) & !is.na(s$y), ]
pt <- vect(unique(round(s[, c("x", "y")], 3)), geom = c("x", "y"), crs = "EPSG:4326")
mk <- rasterize(buffer(pt, 6000), ra, field = 1, background = NA)
ra <- mask(ra, mk)
z  <- as.matrix(ra, wide = TRUE)
z  <- round(pmin(pmax(z, -12), 6), 1)          # clip for display: -12 m to +6 m rel. LAT
lon <- xFromCol(ra, 1:ncol(ra)); lat <- yFromRow(ra, 1:nrow(ra))
km_x <- (lon - 4.7) * 111.32 * cos(53.2 * pi / 180); km_y <- (lat - 52.85) * 110.57
p <- readRDS("pa15.rds"); p <- p[!is.na(p$elevation), ]
write_json(list(x = round(km_x, 2), y = round(rev(km_y), 2), z = z[nrow(z):1, ],
                px = round((p$x - 4.7) * 111.32 * cos(53.2 * pi / 180), 2),
                py = round((p$y - 52.85) * 110.57, 2), pz = p$elevation, pres = p$present),
           "docs/3d_data.json", digits = NA, auto_unbox = FALSE, na = "null")
