# ncr: Interactive Exploratory Visualization of NetCDF & GrADS in Base R

`ncr` is a lightweight, GrADS- and NCL-inspired S3 wrapper around `RNetCDF`, `fields`, and `maps` for rapid exploratory slicing and visualization of NetCDF (including regional curvilinear grids) and binary GrADS (`.ctl`, little- and big-endian) datasets in base R graphics.

## Requirements

- **R** with base graphics (`graphics`, `grDevices`, `stats`, `utils`)
- **Required packages**:
  - `RNetCDF` — NetCDF file I/O and CF time decoding (binary GrADS files are read natively in base R)
  - `fields` — Colorbars (`image.plot(legend.only = TRUE)`) and curvilinear interpolation
  - `maps` — World coastlines overlay
- **Optional packages**:
  - `mapdata` — High-resolution and regional coastlines (`map = "hires"`, `map = "japan"`, etc.)
  - `knitr`, `rmarkdown` — Building vignettes

## Installation

Install from a local source checkout:

```r
install.packages(".", repos = NULL, type = "source")
```

Or directly from GitHub with `pak`:

```r
# install.packages("pak")
pak::pak("tenomoto/ncr")
```

## Example

Layer 850 hPa temperature (shaded, converted from K to °C with lazy arithmetic), 500 hPa geopotential height (contours), and 850 hPa wind vectors from the bundled JRA-3Q reanalysis sample:

```r
library(ncr)

nc <- nc_open(system.file("extdata", "jra3q_1969120100.nc", package = "ncr"))

nc_set(lon = 80:200, lat = 10:70)
plot(nc["T_p", lev = 850] - 273.15,
     contour = FALSE,
     main = "850 hPa Temp [deg C], 500 hPa Z [m], and 850 hPa Wind",
     sub = "JRA-3Q 1969-12-01 00:00 UTC")
contour(nc, "z_p", lev = 500, add = TRUE, col = "navy", lwd = 1.3)
nc_vector(nc["u_p", lev = 850], nc["v_p", lev = 850],
          skip = 4, col = "gray15", add = TRUE)
nc_reset()
nc_close(nc)
```

![850 hPa temperature, 500 hPa geopotential height, and 850 hPa wind over East Asia and the North Pacific](man/figures/synoptic-example.png)

## Documentation

See the Quarto documentation ([`docs/index.qmd`](docs/index.qmd) / [`docs/index.html`](docs/index.html)) for the full **Overview**, **Tutorial** (NetCDF & GrADS datasets, 2D maps, projections, vertical cross-sections, 1D profiles, and real-data El Niño Hovmöller diagrams), and **API Reference**, or open the package vignette with `vignette("ncr")`.

## License

BSD 2-Clause License (`BSD_2_clause + file LICENSE`).
