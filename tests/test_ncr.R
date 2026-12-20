library(ncr)

# 1. Generate synthetic 4D dataset and open
f <- nc_example()
stopifnot(file.exists(f))

nc <- nc_open(f)
stopifnot(inherits(nc, "ncr"))
stopifnot(all(c("temp", "u", "v", "slp") %in% names(nc)))

meta <- nc_meta(nc)
stopifnot(inherits(meta, "ncr_meta"))
print(nc)
summary(nc)

# 2. Global state defaults and updates
nc_reset()
st <- nc_get()
stopifnot(identical(st$time, 1L))
stopifnot(identical(st$proj, "lonlat"))
stopifnot(identical(st$map, TRUE))
stopifnot(identical(st$col, "RdYlBu"))

nc_set(map = FALSE, col = "-RdYlBu")
stopifnot(identical(nc_get()$map, FALSE))
stopifnot(identical(nc_get()$col, "-RdYlBu"))
nc_reset()
stopifnot(identical(nc_get()$map, TRUE))
stopifnot(identical(nc_get()$col, "RdYlBu"))

# 2b. Reversed colour map "-PaletteName" and global state col
lc_pos <- ncr:::.compute_levels_cols(c(0, 10), nlevels = 5, col = "RdYlBu")
lc_neg <- ncr:::.compute_levels_cols(c(0, 10), nlevels = 5, col = "-RdYlBu")
lc_dsh <- ncr:::.compute_levels_cols(c(0, 10), nlevels = 5, col = "-")
stopifnot(identical(lc_pos$cols, rev(lc_neg$cols)))
stopifnot(identical(lc_neg$cols, lc_dsh$cols))

lc_v1 <- ncr:::.compute_levels_cols(c(0, 10), nlevels = 5, col = "Viridis")
lc_v2 <- ncr:::.compute_levels_cols(c(0, 10), nlevels = 5, col = "-Viridis")
stopifnot(identical(lc_v1$cols, rev(lc_v2$cols)))

nc_set(col = "-Viridis")
lc_st <- ncr:::.compute_levels_cols(c(0, 10), nlevels = 5, col = NULL)
stopifnot(identical(lc_st$cols, lc_v2$cols))
nc_reset()

# 3. Slicing syntax: $, [, nc_slice
s1 <- nc$temp
s2 <- nc["temp"]
stopifnot(inherits(s1, "ncr_slice"))
stopifnot(identical(dim(s1$z), c(36L, 17L)))
stopifnot(identical(s1$z, s2$z))
print(s1)

# Slice at 500 hPa and time step 3
s500 <- nc["temp", lev = 500, time = 3]
stopifnot(s500$fixed_dims[[1]]$vals == 500)

# 3a. Integral slices i, j, k, t
sk2 <- nc["temp", k = 2, t = 3]
stopifnot(identical(sk2$fixed_coords$lev, nc$lev[2]))
stopifnot(identical(sk2$fixed_coords$time, nc$time[3]))
s_ij <- nc["temp", i = 1:10, j = 2:8, k = 2, t = 1]
stopifnot(identical(dim(s_ij$z), c(10L, 7L)))
stopifnot(identical(s_ij$x, nc$lon[1:10]))

nc_set(i = 1:12, j = 3:9, k = 2, t = 2)
s_ij_st <- nc$temp
stopifnot(identical(dim(s_ij_st$z), c(12L, 7L)))
stopifnot(identical(s_ij_st$fixed_coords$lev, nc$lev[2]))
nc_reset()

# 3a-lazy. Verify lazy slicing avoids reading until needed
s_lazy_leaf <- nc$temp
stopifnot(isTRUE(.subset2(s_lazy_leaf, "lazy")))
stopifnot(is.null(.subset2(s_lazy_leaf, "cache")$realized))
s_lazy_expr <- nc$temp - 273.15
stopifnot(isTRUE(.subset2(s_lazy_expr, "lazy")))
stopifnot(is.null(.subset2(s_lazy_leaf, "cache")$realized))

# Slice by timestamp string
s_time <- nc["temp", time = "2026-01-02 00:00:00"]
stopifnot(inherits(s_time, "ncr_slice"))

# 3b. Arithmetic, Math, and Summary operations on ncr_slice
t_c <- nc$temp - 273.15
stopifnot(inherits(t_c, "ncr_slice"))
stopifnot(identical(dim(t_c$z), dim(s1$z)))
stopifnot(max(abs(t_c$z - (s1$z - 273.15))) < 1e-10)
stopifnot(identical(range(t_c), range(t_c$z)))

dt <- nc["temp", lev = 500] - nc["temp", lev = 850]
stopifnot(inherits(dt, "ncr_slice") && identical(dt$units, "K"))

spd <- sqrt(nc$u^2 + nc$v^2)
stopifnot(inherits(spd, "ncr_slice") && all(spd$z >= 0))

# Stateful slicing via nc_set (both c() and : range syntax)
nc_set(lon = 100:200, lat = 0:60, lev = 850, time = 2)
s_sub <- nc$temp
stopifnot(all(s_sub$x >= 100 & s_sub$x <= 200))
stopifnot(all(s_sub$y >= 0 & s_sub$y <= 60))
stopifnot(identical(s_sub$z, nc["temp", lon = c(100, 200), lat = c(0, 60), lev = 850, time = 2]$z))
stopifnot(identical(nc["temp", lon = 140, lev = 1000:300]$y, nc["temp", lon = 140, lev = c(1000, 300)]$y))
nc_reset()

# Vector slice and scalar + vector slice
vec <- nc[c("u", "v"), lev = 850]
stopifnot(isTRUE(vec$is_vector) && isTRUE(vec$has_uv))
sv <- nc[c("temp", "u", "v"), lev = 850]
stopifnot(!isTRUE(sv$is_vector) && isTRUE(sv$has_uv))

# 4. Projections and pressure/altitude conversion
z_km <- pres2alt(c(1000, 500, 100))
p_back <- alt2pres(z_km)
stopifnot(max(abs(p_back - c(1000, 500, 100))) < 1e-8)

for (p in c("lonlat", "mercator", "robinson", "mollweide",
            "orthographic", "stereographic", "npstere", "spstere", "lambert")) {
  pr <- nc_project(c(120, 140, 160), c(20, 35, 50), proj = p, lon0 = 140, lat0 = 35)
  stopifnot(length(pr$x) == 3L && length(pr$y) == 3L)
}

# 5. Graphics rendering tests on offscreen PDF device
pdf_file <- tempfile(fileext = ".pdf")
grDevices::pdf(pdf_file, width = 8, height = 5)

# 2D filled & line contour maps
plot(nc, "temp")
plot(nc, "temp", map = FALSE)
plot(nc, "temp", map = list(x = c(130, 145, 145, 130), y = c(30, 30, 45, 45)))
contour(nc, "temp", lev = 500, filled = FALSE)
contour(nc$temp, lev = 500, filled = FALSE)
contour(nc$temp, filled = TRUE)

# Vectors and scalar + vector overlay
plot(nc, c("u", "v"), lev = 850, skip = 2)
plot(nc, "temp", uv = c("u", "v"), lev = 850, skip = 2)
plot(nc$slp, contour = TRUE)
points(nc[c("u", "v"), lev = 1000], skip = 2)
drawvec(nc$lon, nc$lat, nc["u", lev = 850]$z, nc["v", lev = 850]$z, skip = 2, col = "navy")
nc_vector(nc["u", lev = 850], nc["v", lev = 850], skip = 2, col = "navy", add = TRUE)
nc_vector(nc[c("u", "v"), lev = 500], skip = 2, add = TRUE)
nc_vector(nc, c("u", "v"), lev = 500, skip = 2)
nc_vector(nc$u, nc$v, lev = 500, skip = 2)

# Coordinate variable access and arithmetic + lazy slicing in plot()
stopifnot(is.numeric(nc$lon), is.numeric(nc$lat), is.numeric(nc$lev), inherits(nc$time, "POSIXct"))
leaf_tp <- nc$temp
expr_tp <- leaf_tp - 273.15
stopifnot(is.null(.subset2(leaf_tp, "cache")$realized))
t_c <- plot(expr_tp, lev = 850, col = "-RdYlBu")
# leaf_tp was never sliced at default lev = 1; only sliced once at lev = 850!
stopifnot(is.null(.subset2(leaf_tp, "cache")$realized))
stopifnot(abs(t_c$fixed_coords$lev - 850) < 1e-6)
t_k2 <- plot(nc$temp - 273.15, k = 2)
stopifnot(identical(t_k2$fixed_coords$lev, nc$lev[2]))
spd_500 <- plot(sqrt(nc$u^2 + nc$v^2), lev = 500)
stopifnot(abs(spd_500$fixed_coords$lev - 500) < 1e-6)

# Map projections
plot(nc, "temp", proj = "orthographic", lon0 = 140, lat0 = 30, uv = c("u", "v"), skip = 2)
plot(nc, "temp", proj = "robinson")
plot(nc, "temp", proj = "npstere")
plot(nc, "temp", proj = "npstere", lat = c(30, 90))
plot(nc, "temp", proj = "spstere", lat = c(-90, -30))
plot(nc, "temp", proj = "lambert", lon = c(100, 180), lat = c(15, 65))

# Hovmoeller diagrams (time on Y reversed by default, optional override, and time on X)
nc_hovmoeller(nc, "temp", lat = 0, time_axis = "y")
usr_hov_y <- graphics::par("usr")
stopifnot(usr_hov_y[3L] > usr_hov_y[4L])

nc_hovmoeller(nc, "temp", lat = 0, time_axis = "y", time_rev = FALSE)
usr_hov_y_up <- graphics::par("usr")
stopifnot(usr_hov_y_up[3L] < usr_hov_y_up[4L])

nc_hovmoeller(nc, "temp", lat = 0, time_axis = "x")
usr_hov_x <- graphics::par("usr")
stopifnot(usr_hov_x[1L] < usr_hov_x[2L], usr_hov_x[3L] < usr_hov_x[4L])

nc_hovmoeller(nc, "temp", lat = 0, time_axis = "x", time_rev = TRUE)
usr_hov_x_rev <- graphics::par("usr")
stopifnot(usr_hov_x_rev[1L] > usr_hov_x_rev[2L])

plot(nc["temp", lat = 0, time = NULL])
usr_hov_slice <- graphics::par("usr")
stopifnot(usr_hov_slice[3L] > usr_hov_slice[4L])

# Vertical cross-sections (log-pressure and linear pressure, with dual pressure/height axes)
nc_xsection(nc, "temp", lon = 140, zlog = TRUE)
nc_xsection(nc, "u", lon = 140, zlog = FALSE)

# 1D vertical profile and time series
plot(nc["temp", lon = 140, lat = 35, lev = NULL])
plot(nc["temp", lon = 140, lat = 35, time = NULL])
ti <- ncr:::.time_axis_info(as.POSIXct(c("2026-11-15 00:00:00", "2026-11-16 00:00:00"), tz = "UTC"))
stopifnot(identical(ti$fmt, "%Y%m%d %H"), any(grepl("^[0-9]{8} [0-9]{2}$", ti$labels)))

grDevices::dev.off()
stopifnot(file.exists(pdf_file) && file.info(pdf_file)$size > 0)

# 6. Regional projected NetCDF (CF grid_mapping + 2D lon/lat)
f_reg <- tempfile(fileext = ".nc")
nc_r <- RNetCDF::create.nc(f_reg)
nx_r <- 25L; ny_r <- 20L
RNetCDF::dim.def.nc(nc_r, "x", nx_r)
RNetCDF::dim.def.nc(nc_r, "y", ny_r)
RNetCDF::var.def.nc(nc_r, "x", "NC_DOUBLE", "x")
RNetCDF::var.def.nc(nc_r, "y", "NC_DOUBLE", "y")
RNetCDF::att.put.nc(nc_r, "x", "units", "NC_CHAR", "m")
RNetCDF::att.put.nc(nc_r, "x", "standard_name", "NC_CHAR", "projection_x_coordinate")
RNetCDF::att.put.nc(nc_r, "y", "units", "NC_CHAR", "m")
RNetCDF::att.put.nc(nc_r, "y", "standard_name", "NC_CHAR", "projection_y_coordinate")
RNetCDF::var.def.nc(nc_r, "lon", "NC_DOUBLE", c("x", "y"))
RNetCDF::var.def.nc(nc_r, "lat", "NC_DOUBLE", c("x", "y"))
RNetCDF::att.put.nc(nc_r, "lon", "units", "NC_CHAR", "degrees_east")
RNetCDF::att.put.nc(nc_r, "lat", "units", "NC_CHAR", "degrees_north")
RNetCDF::var.def.nc(nc_r, "crs", "NC_INT", NA)
RNetCDF::att.put.nc(nc_r, "crs", "grid_mapping_name", "NC_CHAR", "lambert_conformal_conic")
RNetCDF::var.def.nc(nc_r, "temp", "NC_DOUBLE", c("x", "y"))
RNetCDF::att.put.nc(nc_r, "temp", "units", "NC_CHAR", "K")
RNetCDF::att.put.nc(nc_r, "temp", "grid_mapping", "NC_CHAR", "crs")
RNetCDF::var.def.nc(nc_r, "u", "NC_DOUBLE", c("x", "y"))
RNetCDF::att.put.nc(nc_r, "u", "units", "NC_CHAR", "m/s")
RNetCDF::var.def.nc(nc_r, "v", "NC_DOUBLE", c("x", "y"))
RNetCDF::att.put.nc(nc_r, "v", "units", "NC_CHAR", "m/s")

xv_r <- seq(0, 2.4e6, length.out = nx_r)
yv_r <- seq(0, 1.9e6, length.out = ny_r)
RNetCDF::var.put.nc(nc_r, "x", xv_r)
RNetCDF::var.put.nc(nc_r, "y", yv_r)
lon2_r <- outer(xv_r, yv_r, function(xx, yy) 125 + (xx - 1.2e6) / 1.0e5 * (1 + 0.1 * (yy - 0.95e6) / 1e6))
lat2_r <- outer(xv_r, yv_r, function(xx, yy) 28 + (yy - 0.95e6) / 1.1e5 - 0.5 * ((xx - 1.2e6) / 1.2e6)^2)
RNetCDF::var.put.nc(nc_r, "lon", lon2_r)
RNetCDF::var.put.nc(nc_r, "lat", lat2_r)
RNetCDF::var.put.nc(nc_r, "crs", 0L)
RNetCDF::var.put.nc(nc_r, "temp", 290 - 0.5 * (lat2_r - 28))
RNetCDF::var.put.nc(nc_r, "u", matrix(10, nx_r, ny_r))
RNetCDF::var.put.nc(nc_r, "v", matrix(3, nx_r, ny_r))
RNetCDF::close.nc(nc_r)

nc_reg <- nc_open(f_reg)
stopifnot(!("lon" %in% names(nc_reg)), !("lat" %in% names(nc_reg)), !("crs" %in% names(nc_reg)))
stopifnot(is.matrix(nc_reg$lon), is.matrix(nc_reg$lat))
sr_deg <- nc_reg["temp", lon = 128:142, lat = 28:40]
stopifnot(isTRUE(sr_deg$is_projected), !is.null(sr_deg$lon2d), !is.null(sr_deg$lat2d))
pdf_reg <- tempfile(fileext = ".pdf")
grDevices::pdf(pdf_reg, width = 7, height = 5)
plot(nc_reg$temp - 273.15, contour = TRUE, uv = nc_reg[c("u", "v")], skip = 3)
plot(nc_reg, "temp", proj = "lonlat", contour = TRUE, uv = c("u", "v"), skip = 3)
plot(nc_reg, "temp", proj = "orthographic", lon0 = 135, lat0 = 35)
grDevices::dev.off()
stopifnot(file.exists(pdf_reg) && file.info(pdf_reg)$size > 0)
nc_close(nc_reg)
unlink(c(f_reg, pdf_reg))

# 7. Binary GrADS support (both endians, sequential, yrev/zrev, template, and real NOAA ERSST v5)
f_gl <- nc_example(format = "grads", endian = "little")
f_gb <- nc_example(format = "grads", endian = "big")
gl <- nc_open(f_gl)
gb <- nc_open(f_gb)
stopifnot(inherits(gl, "ncr"), inherits(gb, "ncr"))
stopifnot(identical(gl$env$backend, "grads"), identical(gb$env$backend, "grads"))
stopifnot(identical(names(gl), c("temp", "u", "v", "slp")))
print(gl)
summary(gl)

# Exact agreement across NetCDF, little-endian GrADS, and big-endian GrADS
stopifnot(max(abs(gl["temp", lev = 500, time = 4]$z - nc["temp", lev = 500, time = 4]$z)) < 1e-4)
stopifnot(max(abs(gb["temp", lev = 500, time = 4]$z - nc["temp", lev = 500, time = 4]$z)) < 1e-4)
stopifnot(max(abs(gl["slp", time = 7]$z - nc["slp", time = 7]$z)) < 1e-4)
stopifnot(max(abs(gb["slp", time = 7]$z - nc["slp", time = 7]$z)) < 1e-4)
stopifnot(max(abs(gb["u", lon = 140, lev = NULL, time = 3]$z - nc["u", lon = 140, lev = NULL, time = 3]$z)) < 1e-4)
stopifnot(max(abs(gb["temp", lat = 0, lev = 500, time = NULL]$z - nc["temp", lat = 0, lev = 500, time = NULL]$z)) < 1e-4)

# GrADS OPTIONS big_endian sequential yrev zrev + UNDEF masking
tmp_dir <- tempfile("ncr_grads_opts_")
dir.create(tmp_dir)
grd_seq <- file.path(tmp_dir, "seq_test.grd")
ctl_seq <- file.path(tmp_dir, "seq_test.ctl")
nx_g <- 6L; ny_g <- 4L; nz_g <- 3L; nt_g <- 2L
a_true <- array(seq_len(nx_g * ny_g * nz_g * nt_g), dim = c(nx_g, ny_g, nz_g, nt_g))
a_true[2L, 3L, 1L, 1L] <- NA_real_
undef_g <- -999.0
con_s <- file(grd_seq, open = "wb")
rec_nbytes <- as.integer(nx_g * ny_g * 4L)
for (ti in seq_len(nt_g)) {
  # zrev: write levels in reversed order (nz_g .. 1)
  for (ki in rev(seq_len(nz_g))) {
    mat <- a_true[, , ki, ti]
    # yrev: write rows in reversed order (ny_g .. 1)
    mat_rev <- mat[, rev(seq_len(ny_g)), drop = FALSE]
    v_out <- as.vector(mat_rev)
    v_out[is.na(v_out)] <- undef_g
    writeBin(rec_nbytes, con_s, size = 4L, endian = "big")
    writeBin(v_out, con_s, size = 4L, endian = "big")
    writeBin(rec_nbytes, con_s, size = 4L, endian = "big")
  }
}
close(con_s)
writeLines(c(
  "DSET ^seq_test.grd",
  "TITLE Sequential Big-Endian yrev zrev Test",
  "OPTIONS big_endian sequential yrev zrev",
  "UNDEF -999.0",
  "XDEF 6 LINEAR 120 5",
  "YDEF 4 LINEAR 20 5",
  "ZDEF 3 LEVELS 1000 500 200",
  "TDEF 2 LINEAR 00Z01JAN2026 1dy",
  "VARS 1",
  "val 3 99 Test Field [K]",
  "ENDVARS"
), ctl_seq)
gs <- nc_open(ctl_seq)
s_gs <- gs["val", lev = 1000, time = 1]$z
stopifnot(is.na(s_gs[2L, 3L]))
stopifnot(max(abs(s_gs - a_true[, , 1L, 1L]), na.rm = TRUE) < 1e-4)
s_gs2 <- gs["val", lev = 200, time = 2]$z
stopifnot(max(abs(s_gs2 - a_true[, , 3L, 2L])) < 1e-4)
nc_close(gs)

# GrADS OPTIONS template (multi-file %y4%m2%d2)
for (d_i in 1:2) {
  fp <- file.path(tmp_dir, sprintf("tmpl_2026010%d.grd", d_i))
  con_t <- file(fp, open = "wb")
  writeBin(rep(as.numeric(d_i * 10), nx_g * ny_g), con_t, size = 4L, endian = "little")
  close(con_t)
}
ctl_tmpl <- file.path(tmp_dir, "tmpl.ctl")
writeLines(c(
  "DSET ^tmpl_%y4%m2%d2.grd",
  "OPTIONS little_endian template",
  "UNDEF -9.99e+33",
  "XDEF 6 LINEAR 120 5",
  "YDEF 4 LINEAR 20 5",
  "ZDEF 1 LINEAR 1 1",
  "TDEF 2 LINEAR 00Z01JAN2026 1dy",
  "VARS 1",
  "v 0 99 Template Var [1]",
  "ENDVARS"
), ctl_tmpl)
gt <- nc_open(ctl_tmpl)
stopifnot(all(gt["v", time = 1]$z == 10), all(gt["v", time = 2]$z == 20))
nc_close(gt)

# Non-binary DTYPE must error cleanly
ctl_grib <- file.path(tmp_dir, "bad_grib.ctl")
writeLines(c(
  "DSET ^dummy.grb",
  "DTYPE grib2",
  "UNDEF -9.99e+33",
  "XDEF 6 LINEAR 120 5",
  "YDEF 4 LINEAR 20 5",
  "ZDEF 1 LINEAR 1 1",
  "TDEF 1 LINEAR 00Z01JAN2026 1dy",
  "VARS 1",
  "v 0 99 Dummy",
  "ENDVARS"
), ctl_grib)
err_grib <- tryCatch({ nc_open(ctl_grib); FALSE }, error = function(e) grepl("DTYPE", conditionMessage(e)))
stopifnot(isTRUE(err_grib))

# Real bundled NOAA ERSST v5 GrADS sample (1997-1998 Tropical Pacific El Nino)
ersst_ctl <- system.file("extdata", "ersst_v5_1997_1998.ctl", package = "ncr")
stopifnot(nzchar(ersst_ctl), file.exists(ersst_ctl))
ersst <- nc_open(ersst_ctl)
stopifnot(identical(names(ersst), c("sst", "ssta")), length(ersst$time) == 24L)
stopifnot(any(is.na(ersst["sst", time = "1997-12-01"]$z)))
stopifnot(max(ersst["ssta", time = "1997-12-01"]$z, na.rm = TRUE) > 3.5)
pdf_g <- tempfile(fileext = ".pdf")
grDevices::pdf(pdf_g, width = 8, height = 5)
plot(ersst, "ssta", time = "1997-12-01")
nc_hovmoeller(ersst, "ssta", lat = 0)
usr_ersst_hov <- graphics::par("usr")
stopifnot(usr_ersst_hov[3L] > usr_ersst_hov[4L])
plot(ersst["ssta", lon = 210, lat = 0, time = NULL])
nc_xsection(gb, "temp", lon = 140)
grDevices::dev.off()
stopifnot(file.exists(pdf_g) && file.info(pdf_g)$size > 0)
nc_close(ersst)
nc_close(gl)
nc_close(gb)
unlink(c(f_gl, sub("\\.ctl$", ".grd", f_gl), f_gb, sub("\\.ctl$", ".grd", f_gb), pdf_g))
unlink(tmp_dir, recursive = TRUE)

# 8. Close handle cleanly
nc_close(nc)
stopifnot(isTRUE(nc$env$closed))
unlink(c(f, pdf_file))
cat("All ncr tests passed!\n")
