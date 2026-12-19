#' Project Geographic Coordinates to Map Projection Coordinates
#'
#' Transforms longitude and latitude (in degrees) into projected `(x, y)`
#' coordinates in base R without external C projection libraries, avoiding binary
#' symbol conflicts with `RNetCDF`.
#'
#' @param lon,lat Numeric vectors of longitude and latitude in degrees.
#' @param proj Character string specifying the projection:
#'   * `"lonlat"` (or `"eqc"`): Equidistant cylindrical (unprojected lon/lat).
#'   * `"mercator"`: Mercator projection.
#'   * `"robinson"`: Robinson pseudocylindrical projection.
#'   * `"mollweide"`: Mollweide equal-area pseudocylindrical projection.
#'   * `"orthographic"` (or `"ortho"`): Orthographic globe projection.
#'   * `"stereographic"` (or `"stere"`): Azimuthal stereographic projection.
#'   * `"npstere"`: North Polar stereographic (`lat0 = 90`).
#'   * `"spstere"`: South Polar stereographic (`lat0 = -90`).
#'   * `"lambert"` (or `"lcc"`): Lambert Conformal Conic projection.
#' @param lon0,lat0 Numeric center longitude and latitude in degrees. If `NULL`,
#'   sensible defaults are chosen from the data domain.
#' @return A list with numeric vectors `x` and `y` (invisible points outside the
#'   projection horizon are set to `NA`), plus resolved `proj`, `lon0`, and
#'   `lat0`.
#' @examples
#' pts <- nc_project(c(120, 140, 160), c(20, 35, 50), proj = "orthographic",
#'                   lon0 = 140, lat0 = 35)
#' str(pts)
#' @export
nc_project <- function(lon, lat, proj = "lonlat", lon0 = NULL, lat0 = NULL) {
  proj <- tolower(trimws(as.character(proj)[1L]))
  if (proj %in% c("cylindrical", "equirectangular", "eqc", "none", "")) {
    proj <- "lonlat"
  } else if (proj == "ortho") {
    proj <- "orthographic"
  } else if (proj == "stere") {
    proj <- "stereographic"
  } else if (proj == "lcc") {
    proj <- "lambert"
  }

  if (proj == "npstere") {
    proj <- "stereographic"
    if (is.null(lat0)) lat0 <- 90
  } else if (proj == "spstere") {
    proj <- "stereographic"
    if (is.null(lat0)) lat0 <- -90
  }

  if (is.null(lon0)) {
    lon0 <- if (any(!is.na(lon))) mean(range(lon, na.rm = TRUE)) else 0
  }
  if (is.null(lat0)) {
    lat0 <- if (proj == "stereographic") {
      if (any(!is.na(lat)) && mean(lat, na.rm = TRUE) < 0) -90 else 90
    } else if (proj == "lambert") {
      if (any(!is.na(lat))) {
        m <- mean(range(lat, na.rm = TRUE))
        if (abs(m) < 10) 35 else m
      } else {
        35
      }
    } else if (proj == "orthographic") {
      if (any(!is.na(lat))) mean(range(lat, na.rm = TRUE)) else 20
    } else {
      0
    }
  }

  n <- max(length(lon), length(lat))
  if (length(lon) != n) lon <- rep_len(lon, n)
  if (length(lat) != n) lat <- rep_len(lat, n)

  if (proj == "lonlat") {
    return(list(x = lon, y = lat, proj = proj, lon0 = lon0, lat0 = lat0))
  }

  deg2rad <- pi / 180
  # Wrap (lon - lon0) to [-180, 180]
  dlon_deg <- ((lon - lon0 + 180) %% 360) - 180
  lam <- dlon_deg * deg2rad
  phi <- pmax(pmin(lat, 89.999), -89.999) * deg2rad
  phi0 <- lat0 * deg2rad

  if (proj == "mercator") {
    phi_m <- pmax(pmin(lat, 85), -85) * deg2rad
    x <- lam
    y <- log(tan(pi / 4 + phi_m / 2))
  } else if (proj == "robinson") {
    # Standard Robinson projection lookup table (0 to 90 deg by 5 deg)
    lat_tab <- seq(0, 90, by = 5)
    xl_tab  <- c(1.0000, 0.9986, 0.9954, 0.9900, 0.9822, 0.9730, 0.9600,
                 0.9427, 0.9216, 0.8962, 0.8679, 0.8350, 0.7986, 0.7597,
                 0.7186, 0.6732, 0.6213, 0.5722, 0.5322)
    yl_tab  <- c(0.0000, 0.0620, 0.1240, 0.1860, 0.2480, 0.3100, 0.3720,
                 0.4340, 0.4958, 0.5571, 0.6176, 0.6769, 0.7346, 0.7903,
                 0.8435, 0.8936, 0.9394, 0.9761, 1.0000)
    abs_lat <- pmin(abs(lat), 90)
    xl <- stats::approx(lat_tab, xl_tab, xout = abs_lat, rule = 2)$y
    yl <- stats::approx(lat_tab, yl_tab, xout = abs_lat, rule = 2)$y
    x <- 0.8487 * xl * lam
    y <- 1.3523 * sign(lat) * yl
  } else if (proj == "mollweide") {
    theta <- phi
    for (iter in 1:6) {
      denom <- 2 + 2 * cos(2 * theta)
      denom[abs(denom) < 1e-12] <- 1e-12
      theta <- theta - (2 * theta + sin(2 * theta) - pi * sin(phi)) / denom
    }
    x <- (2 * sqrt(2) / pi) * lam * cos(theta)
    y <- sqrt(2) * sin(theta)
  } else if (proj == "orthographic") {
    cos_c <- sin(phi0) * sin(phi) + cos(phi0) * cos(phi) * cos(lam)
    vis <- !is.na(cos_c) & (cos_c >= -1e-6)
    x <- ifelse(vis, cos(phi) * sin(lam), NA_real_)
    y <- ifelse(vis, cos(phi0) * sin(phi) - sin(phi0) * cos(phi) * cos(lam), NA_real_)
  } else if (proj == "stereographic") {
    cos_c <- sin(phi0) * sin(phi) + cos(phi0) * cos(phi) * cos(lam)
    # Clip polar stereographic at the centered hemisphere; general stereographic at cos_c > -0.5
    min_cos <- if (abs(lat0) >= 89) -1e-6 else -0.5
    vis <- !is.na(cos_c) & (cos_c > min_cos)
    k <- ifelse(vis, 2 / (1 + cos_c), NA_real_)
    x <- k * cos(phi) * sin(lam)
    y <- k * (cos(phi0) * sin(phi) - sin(phi0) * cos(phi) * cos(lam))
  } else if (proj == "lambert") {
    # Standard parallels +/- 10 deg around lat0
    phi1 <- max(min(lat0 - 10, 80), -80) * deg2rad
    phi2 <- max(min(lat0 + 10, 85), -85) * deg2rad
    if (abs(phi1 + phi2) < 1e-4) {
      phi1 <- 20 * deg2rad
      phi2 <- 50 * deg2rad
      if (abs(phi0) < 1e-4) phi0 <- 35 * deg2rad
    }
    if (abs(phi1 - phi2) < 1e-6) {
      n_cone <- sin(phi1)
    } else {
      n_cone <- log(cos(phi1) / cos(phi2)) /
        log(tan(pi / 4 + phi2 / 2) / tan(pi / 4 + phi1 / 2))
    }
    # Clip hemisphere opposite to cone apex
    vis <- if (n_cone >= 0) lat > -75 else lat < 75
    phi_c <- ifelse(vis, phi, NA_real_)
    F_const <- (cos(phi1) * (tan(pi / 4 + phi1 / 2))^n_cone) / n_cone
    rho  <- F_const / (tan(pi / 4 + phi_c / 2))^n_cone
    rho0 <- F_const / (tan(pi / 4 + phi0 / 2))^n_cone
    theta <- n_cone * lam
    x <- rho * sin(theta)
    y <- rho0 - rho * cos(theta)
  } else {
    stop(sprintf("Unsupported map projection '%s'.", proj), call. = FALSE)
  }

  list(x = x, y = y, proj = proj, lon0 = lon0, lat0 = lat0)
}

# Break map polyline segments that jump across the antimeridian / projection seam
.project_map_lines <- function(m, proj, lon0, lat0) {
  p <- nc_project(m$x, m$y, proj = proj, lon0 = lon0, lat0 = lat0)
  px <- p$x
  py <- p$y
  n <- length(px)
  if (n >= 2L && any(!is.na(px)) && any(!is.na(py))) {
    dx <- abs(diff(px))
    dy <- abs(diff(py))
    span_x <- diff(range(px, na.rm = TRUE))
    span_y <- diff(range(py, na.rm = TRUE))
    thresh_x <- max(span_x * 0.22, 1e-6)
    thresh_y <- max(span_y * 0.22, 1e-6)
    jumps <- which((!is.na(dx) & dx > thresh_x) | (!is.na(dy) & dy > thresh_y))
    if (length(jumps) > 0L) {
      # Insert NA at segment breaks by masking the second endpoint of jumping segments
      px[jumps + 1L] <- NA_real_
      py[jumps + 1L] <- NA_real_
    }
  }
  list(x = px, y = py)
}

.format_lon_deg <- function(lon) {
  vapply(lon, function(v) {
    v_norm <- ((v + 180) %% 360) - 180
    if (abs(v_norm) < 1e-6 || abs(abs(v_norm) - 180) < 1e-6) {
      paste0(round(abs(v_norm), 1), "\u00b0")
    } else if (v_norm > 0) {
      paste0(round(v_norm, 1), "\u00b0E")
    } else {
      paste0(round(abs(v_norm), 1), "\u00b0W")
    }
  }, character(1))
}

.draw_graticule <- function(proj, lon0, lat0, lat_lim = NULL, col = "gray75", lty = 3) {
  lons <- seq(-180, 150, by = 30)
  lats <- seq(-60, 60, by = 30)
  is_polar <- (proj == "stereographic") && (abs(lat0) >= 89)

  if (is_polar) {
    lat_lo <- if (!is.null(lat_lim)) lat_lim[1L] else if (lat0 >= 89) 0 else -89.9
    lat_hi <- if (!is.null(lat_lim)) lat_lim[2L] else if (lat0 >= 89) 89.9 else 0
    lat_bound <- if (lat0 >= 89) lat_lo else lat_hi

    lat_fine <- seq(max(lat_lo, -89.5), min(lat_hi, 89.5), length.out = 60)
    for (ln in lons) {
      p <- .project_map_lines(list(x = rep(ln, length(lat_fine)), y = lat_fine),
                              proj = proj, lon0 = lon0, lat0 = lat0)
      graphics::lines(p$x, p$y, col = col, lty = lty, lwd = 0.6)
    }

    lon_fine <- seq(lon0 - 179.5, lon0 + 179.5, length.out = 180)
    lats_in <- lats[lats > lat_lo & lats < lat_hi]
    for (lt in lats_in) {
      p <- .project_map_lines(list(x = lon_fine, y = rep(lt, length(lon_fine))),
                              proj = proj, lon0 = lon0, lat0 = lat0)
      graphics::lines(p$x, p$y, col = col, lty = lty, lwd = 0.6)
    }

    # Outer bounding latitude circle and longitude labels along meridians
    phi_b <- lat_bound * pi / 180
    r_b <- 2 * cos(phi_b) / (1 + sin(abs(phi_b)))
    ang <- seq(0, 2 * pi, length.out = 180)
    graphics::lines(r_b * cos(ang), r_b * sin(ang), col = "gray40", lwd = 0.9)

    pb <- nc_project(lons, rep(lat_bound, length(lons)),
                     proj = proj, lon0 = lon0, lat0 = lat0)
    ok <- !is.na(pb$x) & !is.na(pb$y)
    if (any(ok)) {
      graphics::text(pb$x[ok] * 1.07, pb$y[ok] * 1.07,
                     labels = .format_lon_deg(lons[ok]),
                     cex = 0.72, col = "gray30", xpd = NA)
    }
    return(invisible(NULL))
  }

  lat_fine <- seq(-85, 85, length.out = 90)
  for (ln in lons) {
    p <- .project_map_lines(list(x = rep(ln, length(lat_fine)), y = lat_fine),
                            proj = proj, lon0 = lon0, lat0 = lat0)
    graphics::lines(p$x, p$y, col = col, lty = lty, lwd = 0.6)
  }

  lon_fine <- seq(lon0 - 179.5, lon0 + 179.5, length.out = 180)
  for (lt in lats) {
    p <- .project_map_lines(list(x = lon_fine, y = rep(lt, length(lon_fine))),
                            proj = proj, lon0 = lon0, lat0 = lat0)
    graphics::lines(p$x, p$y, col = col, lty = lty, lwd = 0.6)
  }

  if (proj == "orthographic") {
    ang <- seq(0, 2 * pi, length.out = 180)
    graphics::lines(cos(ang), sin(ang), col = "gray40", lwd = 1)
  }
}

# Map geographic (lon_pt, lat_pt) points to native (x_grid, y_grid) coordinates
# using vectorized bilinear interpolation + Newton-Raphson on (lon2d, lat2d).
.lonlat_to_xy_grid <- function(lon_pt, lat_pt, x_grid, y_grid, lon2d, lat2d) {
  n <- length(lon_pt)
  if (n == 0L) return(list(x = numeric(0), y = numeric(0)))

  lon_rng <- range(lon2d, na.rm = TRUE)
  lat_rng <- range(lat2d, na.rm = TRUE)
  if (lon_rng[1L] >= 0) {
    lon_pt <- ifelse(!is.na(lon_pt) & lon_pt < 0, lon_pt + 360, lon_pt)
  } else if (lon_rng[2L] <= 180) {
    lon_pt <- ifelse(!is.na(lon_pt) & lon_pt > 180, lon_pt - 360, lon_pt)
  }

  xr <- range(x_grid, na.rm = TRUE)
  yr <- range(y_grid, na.rm = TRUE)
  dx_step <- max(abs(diff(x_grid))) * 0.25
  dy_step <- max(abs(diff(y_grid))) * 0.25
  margin_deg <- 2.0

  valid <- !is.na(lon_pt) & !is.na(lat_pt) &
    lon_pt >= (lon_rng[1L] - margin_deg) & lon_pt <= (lon_rng[2L] + margin_deg) &
    lat_pt >= (lat_rng[1L] - margin_deg) & lat_pt <= (lat_rng[2L] + margin_deg)

  px <- rep(NA_real_, n)
  py <- rep(NA_real_, n)
  idx <- which(valid)
  if (length(idx) == 0L) return(list(x = px, y = py))

  lon_t <- lon_pt[idx]
  lat_t <- lat_pt[idx]
  lon_obj <- list(x = x_grid, y = y_grid, z = lon2d)
  lat_obj <- list(x = x_grid, y = y_grid, z = lat2d)

  # Initialize at domain center
  xk <- rep(mean(xr), length(idx))
  yk <- rep(mean(yr), length(idx))

  for (iter in 1:6) {
    loc <- cbind(xk, yk)
    f_lon <- fields::interp.surface(lon_obj, loc)
    f_lat <- fields::interp.surface(lat_obj, loc)

    # Finite-difference Jacobian, clamped inside grid
    xp <- pmin(xk + dx_step, xr[2L])
    xm <- pmax(xk - dx_step, xr[1L])
    yp <- pmin(yk + dy_step, yr[2L])
    ym <- pmax(yk - dy_step, yr[1L])

    dlon_dx <- (fields::interp.surface(lon_obj, cbind(xp, yk)) -
                  fields::interp.surface(lon_obj, cbind(xm, yk))) / pmax(xp - xm, 1e-12)
    dlon_dy <- (fields::interp.surface(lon_obj, cbind(xk, yp)) -
                  fields::interp.surface(lon_obj, cbind(xk, ym))) / pmax(yp - ym, 1e-12)
    dlat_dx <- (fields::interp.surface(lat_obj, cbind(xp, yk)) -
                  fields::interp.surface(lat_obj, cbind(xm, yk))) / pmax(xp - xm, 1e-12)
    dlat_dy <- (fields::interp.surface(lat_obj, cbind(xk, yp)) -
                  fields::interp.surface(lat_obj, cbind(xk, ym))) / pmax(yp - ym, 1e-12)

    det <- dlon_dx * dlat_dy - dlon_dy * dlat_dx
    ok <- !is.na(f_lon) & !is.na(f_lat) & !is.na(det) & (abs(det) > 1e-18)
    if (!any(ok)) break

    r_lon <- lon_t[ok] - f_lon[ok]
    r_lat <- lat_t[ok] - f_lat[ok]
    dx_upd <- ( dlat_dy[ok] * r_lon - dlon_dy[ok] * r_lat) / det[ok]
    dy_upd <- (-dlat_dx[ok] * r_lon + dlon_dx[ok] * r_lat) / det[ok]

    xk[ok] <- pmin(pmax(xk[ok] + dx_upd, xr[1L]), xr[2L])
    yk[ok] <- pmin(pmax(yk[ok] + dy_upd, yr[1L]), yr[2L])
  }

  # Verify convergence and discard points outside grid boundary
  f_lon <- fields::interp.surface(lon_obj, cbind(xk, yk))
  f_lat <- fields::interp.surface(lat_obj, cbind(xk, yk))
  err <- sqrt(((f_lon - lon_t) * cos(lat_t * pi / 180))^2 + (f_lat - lat_t)^2)
  tol <- max(abs(diff(lon_rng)) / nrow(lon2d), abs(diff(lat_rng)) / ncol(lat2d), 0.1) * 0.75
  keep <- !is.na(err) & (err <= tol)
  px[idx[keep]] <- xk[keep]
  py[idx[keep]] <- yk[keep]

  # Break jumps across disjoint segments
  if (n >= 2L && any(!is.na(px))) {
    dx <- abs(diff(px))
    dy <- abs(diff(py))
    thresh_x <- diff(xr) * 0.25
    thresh_y <- diff(yr) * 0.25
    jumps <- which((!is.na(dx) & dx > thresh_x) | (!is.na(dy) & dy > thresh_y))
    if (length(jumps) > 0L) {
      px[jumps + 1L] <- NA_real_
      py[jumps + 1L] <- NA_real_
    }
  }
  list(x = px, y = py)
}

# Rotate earth-relative (u = eastward, v = northward) into native (x, y) grid directions
.rotate_uv_to_grid <- function(x_grid, y_grid, lon2d, lat2d, u, v) {
  nx <- length(x_grid)
  ny <- length(y_grid)
  if (nx < 2L || ny < 2L) return(list(u = u, v = v))

  dlon_dx <- matrix(0, nx, ny)
  dlat_dx <- matrix(0, nx, ny)
  dlon_dy <- matrix(0, nx, ny)
  dlat_dy <- matrix(0, nx, ny)

  if (nx >= 3L) {
    dx_c <- x_grid[3:nx] - x_grid[1:(nx - 2L)]
    dlon_dx[2:(nx - 1L), ] <- sweep(lon2d[3:nx, , drop = FALSE] - lon2d[1:(nx - 2L), , drop = FALSE], 1L, dx_c, "/")
    dlat_dx[2:(nx - 1L), ] <- sweep(lat2d[3:nx, , drop = FALSE] - lat2d[1:(nx - 2L), , drop = FALSE], 1L, dx_c, "/")
  }
  dlon_dx[1L, ]  <- (lon2d[2L, ] - lon2d[1L, ]) / (x_grid[2L] - x_grid[1L])
  dlat_dx[1L, ]  <- (lat2d[2L, ] - lat2d[1L, ]) / (x_grid[2L] - x_grid[1L])
  dlon_dx[nx, ]  <- (lon2d[nx, ] - lon2d[nx - 1L, ]) / (x_grid[nx] - x_grid[nx - 1L])
  dlat_dx[nx, ]  <- (lat2d[nx, ] - lat2d[nx - 1L, ]) / (x_grid[nx] - x_grid[nx - 1L])

  if (ny >= 3L) {
    dy_c <- y_grid[3:ny] - y_grid[1:(ny - 2L)]
    dlon_dy[, 2:(ny - 1L)] <- sweep(lon2d[, 3:ny, drop = FALSE] - lon2d[, 1:(ny - 2L), drop = FALSE], 2L, dy_c, "/")
    dlat_dy[, 2:(ny - 1L)] <- sweep(lat2d[, 3:ny, drop = FALSE] - lat2d[, 1:(ny - 2L), drop = FALSE], 2L, dy_c, "/")
  }
  dlon_dy[, 1L]  <- (lon2d[, 2L] - lon2d[, 1L]) / (y_grid[2L] - y_grid[1L])
  dlat_dy[, 1L]  <- (lat2d[, 2L] - lat2d[, 1L]) / (y_grid[2L] - y_grid[1L])
  dlon_dy[, ny]  <- (lon2d[, ny] - lon2d[, ny - 1L]) / (y_grid[ny] - y_grid[ny - 1L])
  dlat_dy[, ny]  <- (lat2d[, ny] - lat2d[, ny - 1L]) / (y_grid[ny] - y_grid[ny - 1L])

  # Inverse of d(lon, lat)/d(x, y) gives eastward & northward tangent vectors in (x, y)
  det <- dlon_dx * dlat_dy - dlon_dy * dlat_dx
  det[abs(det) < 1e-18] <- NA_real_
  cos_lat <- pmax(cos(lat2d * pi / 180), 0.05)

  # Eastward unit tangent in (x, y): proportional to (dlat_dy, -dlat_dx) / cos_lat
  ex_x <-  dlat_dy / det / cos_lat
  ex_y <- -dlat_dx / det / cos_lat
  e_n  <- sqrt(ex_x^2 + ex_y^2)
  ex_x <- ex_x / e_n
  ex_y <- ex_y / e_n

  # Northward unit tangent in (x, y): proportional to (-dlon_dy, dlon_dx)
  ny_x <- -dlon_dy / det
  ny_y <-  dlon_dx / det
  n_n  <- sqrt(ny_x^2 + ny_y^2)
  ny_x <- ny_x / n_n
  ny_y <- ny_y / n_n

  u_rot <- u * ex_x + v * ny_x
  v_rot <- u * ex_y + v * ny_y
  bad <- is.na(u_rot) | is.na(v_rot)
  u_rot[bad] <- u[bad]
  v_rot[bad] <- v[bad]
  list(u = u_rot, v = v_rot)
}

.draw_projected_grid_graticule <- function(x_grid, y_grid, lon2d, lat2d,
                                           col = "gray65", lty = 3) {
  lon_rng <- range(lon2d, na.rm = TRUE)
  lat_rng <- range(lat2d, na.rm = TRUE)
  lon_ticks <- .pretty_deg_ticks(lon_rng, "lon", target_n = 5L)
  lat_ticks <- .pretty_deg_ticks(lat_rng, "lat", target_n = 5L)

  lat_fine <- seq(lat_rng[1L], lat_rng[2L], length.out = 80L)
  for (ln in lon_ticks) {
    p <- .lonlat_to_xy_grid(rep(ln, length(lat_fine)), lat_fine,
                            x_grid, y_grid, lon2d, lat2d)
    graphics::lines(p$x, p$y, col = col, lty = lty, lwd = 0.6)
  }

  lon_fine <- seq(lon_rng[1L], lon_rng[2L], length.out = 80L)
  for (lt in lat_ticks) {
    p <- .lonlat_to_xy_grid(lon_fine, rep(lt, length(lon_fine)),
                            x_grid, y_grid, lon2d, lat2d)
    graphics::lines(p$x, p$y, col = col, lty = lty, lwd = 0.6)
  }
}

.corners_2d <- function(mat) {
  nx <- nrow(mat)
  ny <- ncol(mat)
  out <- matrix(0, nrow = nx + 1L, ncol = ny + 1L)
  if (nx == 1L && ny == 1L) {
    out[, ] <- mat[1L, 1L]
    return(out)
  }
  # Interior corners: average of 4 surrounding cell centers
  if (nx > 1L && ny > 1L) {
    out[2:nx, 2:ny] <- 0.25 * (
      mat[1:(nx - 1L), 1:(ny - 1L)] + mat[2:nx, 1:(ny - 1L)] +
        mat[1:(nx - 1L), 2:ny] + mat[2:nx, 2:ny]
    )
    out[1L, 2:ny]     <- 0.5 * (mat[1L, 1:(ny - 1L)] + mat[1L, 2:ny]) -
      0.5 * (out[2L, 2:ny] - 0.5 * (mat[1L, 1:(ny - 1L)] + mat[1L, 2:ny]))
    out[nx + 1L, 2:ny] <- 0.5 * (mat[nx, 1:(ny - 1L)] + mat[nx, 2:ny]) +
      0.5 * (0.5 * (mat[nx, 1:(ny - 1L)] + mat[nx, 2:ny]) - out[nx, 2:ny])
    out[2:nx, 1L]     <- 0.5 * (mat[1:(nx - 1L), 1L] + mat[2:nx, 1L]) -
      0.5 * (out[2:nx, 2L] - 0.5 * (mat[1:(nx - 1L), 1L] + mat[2:nx, 1L]))
    out[2:nx, ny + 1L] <- 0.5 * (mat[1:(nx - 1L), ny] + mat[2:nx, ny]) +
      0.5 * (0.5 * (mat[1:(nx - 1L), ny] + mat[2:nx, ny]) - out[2:nx, ny])
  }
  out[1L, 1L]         <- mat[1L, 1L] - 0.5 * (mat[min(2L, nx), min(2L, ny)] - mat[1L, 1L])
  out[nx + 1L, 1L]    <- mat[nx, 1L] - 0.5 * (mat[max(1L, nx - 1L), min(2L, ny)] - mat[nx, 1L])
  out[1L, ny + 1L]    <- mat[1L, ny] - 0.5 * (mat[min(2L, nx), max(1L, ny - 1L)] - mat[1L, ny])
  out[nx + 1L, ny + 1L] <- mat[nx, ny] - 0.5 * (mat[max(1L, nx - 1L), max(1L, ny - 1L)] - mat[nx, ny])
  out
}
