# Internal GrADS binary (.ctl + data) backend for ncr

.is_grads_ctl <- function(path) {
  if (grepl("\\.ctl$", path, ignore.case = TRUE)) {
    return(TRUE)
  }
  # Sniff first bytes to reject binary files (NetCDF/HDF/etc.) quickly
  raw_head <- tryCatch(readBin(path, what = "raw", n = 64L), error = function(e) raw(0))
  if (length(raw_head) == 0L) return(FALSE)
  if (any(raw_head == as.raw(0L))) return(FALSE)
  # Check for NetCDF classic/64-bit magic "CDF"
  if (length(raw_head) >= 3L && identical(rawToChar(raw_head[1:3]), "CDF")) {
    return(FALSE)
  }
  lines <- tryCatch(readLines(path, n = 40L, warn = FALSE), error = function(e) character(0))
  lines <- trimws(lines)
  lines <- lines[nzchar(lines) & !startsWith(lines, "*") & !startsWith(lines, "@")]
  if (length(lines) == 0L) return(FALSE)
  first_tok <- toupper(sub("\\s+.*$", "", lines))
  ("DSET" %in% first_tok) && any(c("XDEF", "YDEF", "ZDEF", "TDEF", "VARS") %in% first_tok)
}

.open_grads <- function(path, write = FALSE) {
  if (isTRUE(write)) {
    stop("Opening GrADS datasets with write = TRUE is not supported.", call. = FALSE)
  }
  full_path <- normalizePath(path, mustWork = FALSE)
  parsed <- .parse_grads_ctl(full_path)

  # For non-template datasets, open binary connection eagerly to validate existence
  con <- NULL
  if (!isTRUE(parsed$options$template)) {
    if (!file.exists(parsed$dset_path)) {
      stop(sprintf("GrADS binary data file not found: '%s' (referenced by '%s').",
                   parsed$dset_path, basename(full_path)), call. = FALSE)
    }
    con <- file(parsed$dset_path, open = "rb")
  }

  handle <- list(
    ctl_path    = full_path,
    dset_raw    = parsed$dset_raw,
    dset_path   = parsed$dset_path,
    con         = con,
    con_cache   = new.env(parent = emptyenv()),
    undef       = parsed$undef,
    endian      = parsed$options$endian,
    sequential  = parsed$options$sequential,
    yrev        = parsed$options$yrev,
    zrev        = parsed$options$zrev,
    template    = parsed$options$template,
    calendar    = parsed$options$calendar,
    fileheader  = parsed$fileheader,
    xyheader    = parsed$xyheader,
    theader     = parsed$theader,
    nx          = parsed$nx,
    ny          = parsed$ny,
    nz          = parsed$nz,
    nt          = parsed$nt,
    t_posix     = parsed$t_posix,
    vars_info   = parsed$vars_info,
    slabs_per_t = parsed$slabs_per_t
  )

  env <- new.env(parent = emptyenv())
  env$backend <- "grads"
  env$handle  <- handle
  env$closed  <- FALSE
  env$path    <- full_path

  reg.finalizer(env, function(e) {
    if (!isTRUE(e$closed) && !is.null(e$handle)) {
      .close_grads_handle(e$handle)
      e$closed <- TRUE
    }
  }, onexit = TRUE)

  structure(
    list(
      env  = env,
      path = full_path,
      meta = parsed$meta
    ),
    class = "ncr"
  )
}

.close_grads_handle <- function(handle) {
  if (!is.null(handle$con)) {
    try(close(handle$con), silent = TRUE)
    handle$con <- NULL
  }
  if (is.environment(handle$con_cache)) {
    for (nm in ls(handle$con_cache, all.names = TRUE)) {
      try(close(handle$con_cache[[nm]]), silent = TRUE)
    }
    rm(list = ls(handle$con_cache, all.names = TRUE), envir = handle$con_cache)
  }
  invisible(NULL)
}

.parse_grads_time_token <- function(tok) {
  tok <- trimws(tok)
  m <- regexec(
    "^(?:([0-9]{1,2})(?::([0-9]{2}))?[Zz])?([0-9]{1,2})?([A-Za-z]{3})([0-9]{2,4})$",
    tok
  )
  parts <- regmatches(tok, m)[[1L]]
  if (length(parts) == 0L) {
    stop(sprintf("Cannot parse GrADS TDEF start time '%s'.", tok), call. = FALSE)
  }
  hh <- if (nzchar(parts[2L])) as.integer(parts[2L]) else 0L
  mm <- if (nzchar(parts[3L])) as.integer(parts[3L]) else 0L
  dd <- if (nzchar(parts[4L])) as.integer(parts[4L]) else 1L
  mon_str <- toupper(parts[5L])
  months_en <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN",
                 "JUL", "AUG", "SEP", "OCT", "NOV", "DEC")
  mo <- match(mon_str, months_en)
  if (is.na(mo)) {
    stop(sprintf("Unknown month '%s' in GrADS TDEF start time '%s'.", parts[5L], tok),
         call. = FALSE)
  }
  yr <- as.integer(parts[6L])
  if (nchar(parts[6L]) == 2L) {
    yr <- if (yr >= 50L) 1900L + yr else 2000L + yr
  }
  iso <- sprintf("%04d-%02d-%02d %02d:%02d:00", yr, mo, dd, hh, mm)
  as.POSIXct(iso, tz = "UTC")
}

.build_grads_time_axis <- function(nt, start_tok, incr_tok, calendar = "standard") {
  t0 <- .parse_grads_time_token(start_tok)
  m <- regexec("^([0-9]+)\\s*([A-Za-z]+)$", trimws(incr_tok))
  parts <- regmatches(trimws(incr_tok), m)[[1L]]
  if (length(parts) == 0L) {
    stop(sprintf("Cannot parse GrADS TDEF increment '%s'.", incr_tok), call. = FALSE)
  }
  step <- as.integer(parts[2L])
  unit <- tolower(parts[3L])

  if (nt == 1L) {
    return(list(
      time_posix = t0,
      vals       = 0,
      units      = sprintf("hours since %s", format(t0, "%Y-%m-%d %H:%M:%S"))
    ))
  }

  if (unit %in% c("mn", "min", "mins", "minute", "minutes")) {
    t_posix <- t0 + seq.int(0L, nt - 1L) * step * 60
  } else if (unit %in% c("hr", "hrs", "hour", "hours")) {
    t_posix <- t0 + seq.int(0L, nt - 1L) * step * 3600
  } else if (unit %in% c("dy", "day", "days")) {
    if (identical(calendar, "365_day")) {
      # Step days skipping Feb 29
      t_posix <- rep(t0, nt)
      cur <- t0
      for (i in 2:nt) {
        rem <- step
        while (rem > 0L) {
          cur <- cur + 86400
          if (format(cur, "%m-%d") != "02-29") rem <- rem - 1L
        }
        t_posix[i] <- cur
      }
    } else {
      t_posix <- t0 + seq.int(0L, nt - 1L) * step * 86400
    }
  } else if (unit %in% c("mo", "mon", "mons", "month", "months")) {
    lt0 <- as.POSIXlt(t0, tz = "UTC")
    y0 <- lt0$year + 1900L
    m0 <- lt0$mon  # 0..11
    tot_m <- m0 + seq.int(0L, nt - 1L) * step
    yy <- y0 + (tot_m %/% 12L)
    mm <- (tot_m %% 12L) + 1L
    iso <- sprintf("%04d-%02d-%02d %02d:%02d:%02d",
                   yy, mm, lt0$mday, lt0$hour, lt0$min, as.integer(lt0$sec))
    t_posix <- as.POSIXct(iso, tz = "UTC")
  } else if (unit %in% c("yr", "yrs", "year", "years")) {
    lt0 <- as.POSIXlt(t0, tz = "UTC")
    yy <- (lt0$year + 1900L) + seq.int(0L, nt - 1L) * step
    iso <- sprintf("%04d-%02d-%02d %02d:%02d:%02d",
                   yy, lt0$mon + 1L, lt0$mday, lt0$hour, lt0$min, as.integer(lt0$sec))
    t_posix <- as.POSIXct(iso, tz = "UTC")
  } else {
    stop(sprintf("Unsupported GrADS TDEF time unit '%s'.", incr_tok), call. = FALSE)
  }

  vals <- as.numeric(difftime(t_posix, t0, units = "hours"))
  list(
    time_posix = t_posix,
    vals       = vals,
    units      = sprintf("hours since %s", format(t0, "%Y-%m-%d %H:%M:%S"))
  )
}

.parse_grads_axis_def <- function(lines, idx, axis_name) {
  toks <- strsplit(lines[idx], "\\s+")[[1L]]
  if (length(toks) < 4L) {
    stop(sprintf("Malformed GrADS %s line: '%s'", axis_name, lines[idx]), call. = FALSE)
  }
  n <- as.integer(toks[2L])
  mode <- toupper(toks[3L])
  if (is.na(n) || n < 1L) {
    stop(sprintf("Invalid length in GrADS %s line: '%s'", axis_name, lines[idx]), call. = FALSE)
  }
  if (mode == "LINEAR") {
    if (length(toks) < 5L) {
      stop(sprintf("Malformed GrADS %s LINEAR line: '%s'", axis_name, lines[idx]), call. = FALSE)
    }
    start_val <- as.numeric(toks[4L])
    incr_val  <- as.numeric(toks[5L])
    vals <- start_val + seq.int(0L, n - 1L) * incr_val
    return(list(vals = vals, next_idx = idx + 1L))
  }
  if (mode == "LEVELS") {
    vals <- suppressWarnings(as.numeric(toks[-(1:3)]))
    vals <- vals[!is.na(vals)]
    cur <- idx + 1L
    while (length(vals) < n && cur <= length(lines)) {
      more <- suppressWarnings(as.numeric(strsplit(lines[cur], "\\s+")[[1L]]))
      if (length(more) == 0L || any(is.na(more))) break
      vals <- c(vals, more)
      cur <- cur + 1L
    }
    if (length(vals) < n) {
      stop(sprintf("GrADS %s LEVELS expected %d values, found %d.", axis_name, n, length(vals)),
           call. = FALSE)
    }
    return(list(vals = vals[seq_len(n)], next_idx = cur))
  }
  stop(sprintf("Unsupported GrADS %s mapping '%s' (supported: LINEAR, LEVELS).", axis_name, mode),
       call. = FALSE)
}

.parse_grads_var_storage <- function(units_tok) {
  # Default GrADS binary storage: 4-byte IEEE single-precision float
  out <- list(what = "numeric", size = 4L, signed = TRUE, scale = 1.0, offset = 0.0)
  if (!nzchar(units_tok) || units_tok %in% c("99", "0")) {
    return(out)
  }
  # Optional GrADS storage descriptor: e.g. -1,40,1 (uint8), -1,40,2 (uint16), -1,40,2,-1 (int16), -1,40,4 (int32)
  parts <- suppressWarnings(as.integer(strsplit(units_tok, ",")[[1L]]))
  if (length(parts) >= 3L && !any(is.na(parts[1:3])) && parts[1L] == -1L && parts[2L] == 40L) {
    nb <- parts[3L]
    if (nb %in% c(1L, 2L, 4L)) {
      is_signed <- (length(parts) >= 4L && !is.na(parts[4L]) && parts[4L] == -1L) || (nb == 4L)
      out$what   <- "integer"
      out$size   <- nb
      out$signed <- is_signed
    }
  }
  out
}

.parse_grads_ctl <- function(ctl_path) {
  raw_lines <- readLines(ctl_path, warn = FALSE)
  raw_lines <- sub("\r$", "", raw_lines)
  lines <- trimws(raw_lines)
  # Strip comments (* ...) and metadata comments (@ ...) and blank lines
  keep <- nzchar(lines) & !startsWith(lines, "*") & !startsWith(lines, "@")
  lines <- lines[keep]

  dset_raw   <- NULL
  dtype      <- NULL
  title      <- NULL
  undef      <- NA_real_
  fileheader <- 0
  xyheader   <- 0
  theader    <- 0
  opts <- list(
    endian     = .Platform$endian,
    sequential = FALSE,
    yrev       = FALSE,
    zrev       = FALSE,
    template   = FALSE,
    calendar   = "standard",
    pascals    = FALSE
  )

  xvals <- NULL
  yvals <- NULL
  zvals <- NULL
  tinfo <- NULL
  vars_raw <- list()

  i <- 1L
  nlines <- length(lines)
  while (i <= nlines) {
    line <- lines[i]
    toks <- strsplit(line, "\\s+")[[1L]]
    kw   <- toupper(toks[1L])

    if (kw == "DSET") {
      dset_raw <- trimws(sub("^[Dd][Ss][Ee][Tt]\\s+", "", line))
      i <- i + 1L
    } else if (kw == "DTYPE") {
      dtype <- tolower(toks[2L])
      i <- i + 1L
    } else if (kw == "PDEF") {
      stop("GrADS PDEF pre-projected grids are not supported. Only standard gridded binary GrADS files are supported.",
           call. = FALSE)
    } else if (kw == "EDEF") {
      stop("GrADS EDEF (ensemble dimension) is not currently supported.", call. = FALSE)
    } else if (kw == "TITLE") {
      title <- trimws(sub("^[Tt][Ii][Tt][Ll][Ee]\\s+", "", line))
      i <- i + 1L
    } else if (kw == "UNDEF") {
      undef <- suppressWarnings(as.numeric(toks[2L]))
      i <- i + 1L
    } else if (kw == "FILEHEADER") {
      fileheader <- as.numeric(toks[2L])
      i <- i + 1L
    } else if (kw == "XYHEADER") {
      xyheader <- as.numeric(toks[2L])
      i <- i + 1L
    } else if (kw == "THEADER") {
      theader <- as.numeric(toks[2L])
      i <- i + 1L
    } else if (kw == "OPTIONS") {
      opt_toks <- tolower(toks[-1L])
      for (ot in opt_toks) {
        if (ot == "little_endian") {
          opts$endian <- "little"
        } else if (ot %in% c("big_endian", "cray_32bit_ieee")) {
          opts$endian <- "big"
        } else if (ot == "byteswapped") {
          opts$endian <- if (.Platform$endian == "little") "big" else "little"
        } else if (ot == "sequential") {
          opts$sequential <- TRUE
        } else if (ot == "yrev") {
          opts$yrev <- TRUE
        } else if (ot == "zrev") {
          opts$zrev <- TRUE
        } else if (ot == "template") {
          opts$template <- TRUE
        } else if (ot == "365_day_calendar") {
          opts$calendar <- "365_day"
        } else if (ot == "360_day_calendar") {
          opts$calendar <- "360_day"
        } else if (ot == "pascals") {
          opts$pascals <- TRUE
        }
      }
      i <- i + 1L
    } else if (kw == "XDEF") {
      res <- .parse_grads_axis_def(lines, i, "XDEF")
      xvals <- res$vals
      i <- res$next_idx
    } else if (kw == "YDEF") {
      res <- .parse_grads_axis_def(lines, i, "YDEF")
      yvals <- res$vals
      i <- res$next_idx
    } else if (kw == "ZDEF") {
      res <- .parse_grads_axis_def(lines, i, "ZDEF")
      zvals <- res$vals
      i <- res$next_idx
    } else if (kw == "TDEF") {
      if (length(toks) < 5L || toupper(toks[3L]) != "LINEAR") {
        stop(sprintf("Malformed or unsupported GrADS TDEF line: '%s'", line), call. = FALSE)
      }
      tinfo <- list(nt = as.integer(toks[2L]), start = toks[4L], incr = toks[5L])
      i <- i + 1L
    } else if (kw == "VARS") {
      nvars <- as.integer(toks[2L])
      i <- i + 1L
      while (i <= nlines) {
        vline <- lines[i]
        if (toupper(strsplit(vline, "\\s+")[[1L]][1L]) == "ENDVARS") {
          i <- i + 1L
          break
        }
        vtoks <- strsplit(vline, "\\s+")[[1L]]
        if (length(vtoks) >= 3L) {
          vname_raw <- vtoks[1L]
          # Handle GrADS alias syntax "filevar=>varname"
          vname <- if (grepl("=>", vname_raw, fixed = TRUE)) {
            sub("^.*=>", "", vname_raw)
          } else {
            vname_raw
          }
          nlevs <- as.integer(vtoks[2L])
          u_tok <- vtoks[3L]
          desc  <- if (length(vtoks) >= 4L) {
            paste(vtoks[-(1:3)], collapse = " ")
          } else {
            vname
          }
          vars_raw[[length(vars_raw) + 1L]] <- list(
            name    = vname,
            nlevs   = if (is.na(nlevs)) 0L else nlevs,
            u_tok   = u_tok,
            desc    = desc,
            storage = .parse_grads_var_storage(u_tok)
          )
        }
        i <- i + 1L
      }
    } else {
      i <- i + 1L
    }
  }

  if (!is.null(dtype)) {
    extra <- if (dtype %in% c("netcdf", "nc", "sdf")) {
      " Open the NetCDF file directly with nc_open()."
    } else {
      ""
    }
    stop(sprintf(
      "Unsupported GrADS DTYPE '%s'. Only standard binary GrADS datasets are supported (non-binary DTYPEs are excluded).%s",
      dtype, extra
    ), call. = FALSE)
  }

  if (is.null(dset_raw) || !nzchar(dset_raw)) {
    stop(sprintf("Missing DSET in GrADS control file '%s'.", ctl_path), call. = FALSE)
  }
  if (is.null(xvals) || is.null(yvals) || is.null(zvals) || is.null(tinfo)) {
    stop(sprintf("GrADS control file '%s' must define XDEF, YDEF, ZDEF, and TDEF.", ctl_path),
         call. = FALSE)
  }
  if (length(vars_raw) == 0L) {
    stop(sprintf("No variables found in VARS...ENDVARS block of '%s'.", ctl_path), call. = FALSE)
  }

  ctl_dir <- dirname(ctl_path)
  dset_path <- if (startsWith(dset_raw, "^")) {
    file.path(ctl_dir, substring(dset_raw, 2L))
  } else if (file.exists(dset_raw)) {
    dset_raw
  } else {
    cand <- file.path(ctl_dir, dset_raw)
    if (file.exists(cand)) cand else dset_raw
  }

  t_axis <- .build_grads_time_axis(tinfo$nt, tinfo$start, tinfo$incr, calendar = opts$calendar)
  nx <- length(xvals)
  ny <- length(yvals)
  nz <- length(zvals)
  nt <- length(t_axis$vals)

  # Determine vertical axis metadata
  is_pres_z <- (nz > 1L && zvals[1L] > zvals[nz]) || isTRUE(opts$pascals)
  z_units <- if (isTRUE(opts$pascals)) "Pa" else if (is_pres_z) "hPa" else ""
  z_pos   <- if (is_pres_z) "down" else ""

  # Build canonical ncr_meta dims
  dims <- list(
    lon = list(
      id            = 0L,
      name          = "lon",
      length        = nx,
      unlim         = FALSE,
      vals          = xvals,
      units         = "degrees_east",
      long_name     = "Longitude",
      standard_name = "longitude",
      positive      = "",
      axis          = "lon",
      is_proj_coord = FALSE,
      time_posix    = NULL
    ),
    lat = list(
      id            = 1L,
      name          = "lat",
      length        = ny,
      unlim         = FALSE,
      vals          = yvals,
      units         = "degrees_north",
      long_name     = "Latitude",
      standard_name = "latitude",
      positive      = "",
      axis          = "lat",
      is_proj_coord = FALSE,
      time_posix    = NULL
    )
  )

  has_3d_var <- any(vapply(vars_raw, function(v) v$nlevs > 0L, logical(1)))
  next_dim_id <- 2L
  if (has_3d_var || nz > 1L) {
    dims$lev <- list(
      id            = next_dim_id,
      name          = "lev",
      length        = nz,
      unlim         = FALSE,
      vals          = zvals,
      units         = z_units,
      long_name     = if (is_pres_z) "Pressure Level" else "Level",
      standard_name = if (is_pres_z) "air_pressure" else "",
      positive      = z_pos,
      axis          = "lev",
      is_proj_coord = FALSE,
      time_posix    = NULL
    )
    next_dim_id <- next_dim_id + 1L
  }

  dims$time <- list(
    id            = next_dim_id,
    name          = "time",
    length        = nt,
    unlim         = TRUE,
    vals          = t_axis$vals,
    units         = t_axis$units,
    long_name     = "Time",
    standard_name = "time",
    positive      = "",
    axis          = "time",
    is_proj_coord = FALSE,
    time_posix    = t_axis$time_posix
  )
  next_dim_id <- next_dim_id + 1L

  # Build variable metadata & slab offsets
  vars <- list()
  vars_info <- list()
  slab_offset <- 0L
  for (vi in seq_along(vars_raw)) {
    vr <- vars_raw[[vi]]
    nslabs <- if (vr$nlevs == 0L) 1L else vr$nlevs
    if (vr$nlevs > nz) {
      stop(sprintf("GrADS variable '%s' declares %d levels but ZDEF only defines %d.",
                   vr$name, vr$nlevs, nz), call. = FALSE)
    }

    if (vr$nlevs == 0L) {
      dnames <- c("lon", "lat", "time")
      axes   <- c("lon", "lat", "time")
    } else if (vr$nlevs == nz) {
      dnames <- c("lon", "lat", "lev", "time")
      axes   <- c("lon", "lat", "lev", "time")
    } else {
      lev_sub_name <- paste0("lev_", vr$nlevs)
      if (is.null(dims[[lev_sub_name]])) {
        dims[[lev_sub_name]] <- list(
          id            = next_dim_id,
          name          = lev_sub_name,
          length        = vr$nlevs,
          unlim         = FALSE,
          vals          = zvals[seq_len(vr$nlevs)],
          units         = z_units,
          long_name     = if (is_pres_z) "Pressure Level" else "Level",
          standard_name = if (is_pres_z) "air_pressure" else "",
          positive      = z_pos,
          axis          = "lev",
          is_proj_coord = FALSE,
          time_posix    = NULL
        )
        next_dim_id <- next_dim_id + 1L
      }
      dnames <- c("lon", "lat", lev_sub_name, "time")
      axes   <- c("lon", "lat", "lev", "time")
    }

    # Extract trailing [units] from description if present (e.g. "Sea Surface Temp [degC]")
    v_units <- ""
    v_long  <- vr$desc
    m_u <- regexec("^(.*?)\\s*\\[([^]]+)\\]\\s*$", vr$desc)
    p_u <- regmatches(vr$desc, m_u)[[1L]]
    if (length(p_u) == 3L) {
      v_long  <- trimws(p_u[2L])
      v_units <- trimws(p_u[3L])
    }

    type_lbl <- if (vr$storage$what == "numeric") {
      if (vr$storage$size == 8L) "FLOAT64" else "FLOAT32"
    } else {
      sprintf("%sINT%d", if (vr$storage$signed) "" else "U", vr$storage$size * 8L)
    }

    dids <- vapply(dnames, function(dn) dims[[dn]]$id, integer(1))
    vars[[vr$name]] <- list(
      id            = vi - 1L,
      name          = vr$name,
      type          = type_lbl,
      ndims         = length(dnames),
      dimids        = unname(dids),
      dimnames      = dnames,
      axes          = axes,
      units         = v_units,
      long_name     = if (nzchar(v_long)) v_long else vr$name,
      standard_name = "",
      grid_mapping  = "",
      coordinates   = ""
    )

    vars_info[[vr$name]] <- list(
      name        = vr$name,
      nlevs       = vr$nlevs,
      nslabs      = nslabs,
      slab_offset = slab_offset,
      storage     = vr$storage
    )
    slab_offset <- slab_offset + nslabs
  }

  gatts <- list()
  if (!is.null(title) && nzchar(title)) gatts$title <- title
  gatts$format <- sprintf("GrADS binary (%s_endian%s%s%s)",
                          opts$endian,
                          if (opts$sequential) ", sequential" else "",
                          if (opts$yrev) ", yrev" else "",
                          if (opts$zrev) ", zrev" else "")
  if (!is.na(undef)) gatts$undef <- undef

  axis_map <- list()
  for (d in dims) {
    if (d$axis %in% c("lon", "lat", "lev", "time") && is.null(axis_map[[d$axis]])) {
      axis_map[[d$axis]] <- d$name
    }
  }

  meta <- structure(
    list(
      path          = ctl_path,
      backend       = "grads",
      dims          = dims,
      vars          = vars,
      gatts         = gatts,
      axis_map      = axis_map,
      grid_mappings = list(),
      aux_coords    = NULL
    ),
    class = "ncr_meta"
  )

  list(
    dset_raw    = dset_raw,
    dset_path   = dset_path,
    undef       = undef,
    options     = opts,
    fileheader  = fileheader,
    xyheader    = xyheader,
    theader     = theader,
    nx          = nx,
    ny          = ny,
    nz          = nz,
    nt          = nt,
    t_posix     = t_axis$time_posix,
    vars_info   = vars_info,
    slabs_per_t = slab_offset,
    meta        = meta
  )
}

.expand_grads_template <- function(pattern, t_posix) {
  lt <- as.POSIXlt(t_posix, tz = "UTC")
  yr4 <- sprintf("%04d", lt$year + 1900L)
  yr2 <- sprintf("%02d", (lt$year + 1900L) %% 100L)
  mo2 <- sprintf("%02d", lt$mon + 1L)
  mo1 <- sprintf("%d", lt$mon + 1L)
  months_low <- c("jan", "feb", "mar", "apr", "may", "jun",
                  "jul", "aug", "sep", "oct", "nov", "dec")
  mc  <- months_low[lt$mon + 1L]
  dy2 <- sprintf("%02d", lt$mday)
  dy1 <- sprintf("%d", lt$mday)
  hr2 <- sprintf("%02d", lt$hour)
  hr1 <- sprintf("%d", lt$hour)
  mn2 <- sprintf("%02d", lt$min)

  out <- pattern
  out <- gsub("%y4", yr4, out, fixed = TRUE)
  out <- gsub("%y2", yr2, out, fixed = TRUE)
  out <- gsub("%m2", mo2, out, fixed = TRUE)
  out <- gsub("%m1", mo1, out, fixed = TRUE)
  out <- gsub("%mc", mc,  out, fixed = TRUE)
  out <- gsub("%d2", dy2, out, fixed = TRUE)
  out <- gsub("%d1", dy1, out, fixed = TRUE)
  out <- gsub("%h2", hr2, out, fixed = TRUE)
  out <- gsub("%h1", hr1, out, fixed = TRUE)
  out <- gsub("%n2", mn2, out, fixed = TRUE)
  out
}

.get_grads_con_for_time <- function(handle, t_idx) {
  if (!isTRUE(handle$template)) {
    return(list(con = handle$con, local_t = t_idx - 1L))
  }
  fpath <- .expand_grads_template(handle$dset_path, handle$t_posix[t_idx])
  if (!file.exists(fpath)) {
    stop(sprintf("GrADS template data file not found for time step %d: '%s'.",
                 t_idx, fpath), call. = FALSE)
  }
  # Determine 0-based time index within this template file
  all_paths <- vapply(seq_len(t_idx), function(ti) {
    .expand_grads_template(handle$dset_path, handle$t_posix[ti])
  }, character(1))
  local_t <- sum(all_paths == fpath) - 1L

  if (!exists(fpath, envir = handle$con_cache, inherits = FALSE)) {
    handle$con_cache[[fpath]] <- file(fpath, open = "rb")
  }
  list(con = handle$con_cache[[fpath]], local_t = local_t)
}

.read_grads_slab <- function(x, var, start, count) {
  h <- x$env$handle
  vi <- h$vars_info[[var]]
  if (is.null(vi)) {
    stop(sprintf("GrADS variable '%s' not found.", var), call. = FALSE)
  }

  nx <- h$nx
  ny <- h$ny
  nxy <- nx * ny
  st <- vi$storage
  seq_pad <- if (isTRUE(h$sequential)) 8 else 0
  seq_pre <- if (isTRUE(h$sequential)) 4 else 0

  # Compute exact byte sizes of all slabs before this variable in one time step
  # (supports mixed element sizes if any variable uses non-float storage)
  bytes_before_var <- 0
  bytes_per_time   <- h$theader
  for (v_i in h$vars_info) {
    rec_bytes <- seq_pad + h$xyheader + as.numeric(nxy) * as.numeric(v_i$storage$size)
    v_bytes   <- as.numeric(v_i$nslabs) * rec_bytes
    if (v_i$slab_offset < vi$slab_offset) {
      bytes_before_var <- bytes_before_var + v_bytes
    }
    bytes_per_time <- bytes_per_time + v_bytes
  }
  this_rec_bytes <- seq_pad + h$xyheader + as.numeric(nxy) * as.numeric(st$size)

  has_lev <- vi$nlevs > 0L
  ix <- seq.int(start[1L], length.out = count[1L])
  iy <- seq.int(start[2L], length.out = count[2L])
  if (has_lev) {
    ik <- seq.int(start[3L], length.out = count[3L])
    it <- seq.int(start[4L], length.out = count[4L])
  } else {
    ik <- 1L
    it <- seq.int(start[3L], length.out = count[3L])
  }

  out <- array(NA_real_, dim = count)
  undef <- h$undef
  has_undef <- !is.na(undef) && is.finite(undef)
  undef_tol <- if (has_undef) max(1e-5 * abs(undef), 1e-12) else 0

  for (ti_pos in seq_along(it)) {
    t_idx <- it[ti_pos]
    tc <- .get_grads_con_for_time(h, t_idx)
    con <- tc$con
    local_t <- tc$local_t

    t_base <- h$fileheader + as.numeric(local_t) * bytes_per_time + h$theader + bytes_before_var

    for (ki_pos in seq_along(ik)) {
      k_idx <- ik[ki_pos]
      k_stored <- if (has_lev && isTRUE(h$zrev)) {
        vi$nlevs - k_idx
      } else {
        k_idx - 1L
      }
      byte_off <- t_base + as.numeric(k_stored) * this_rec_bytes + seq_pre + h$xyheader

      seek(con, where = byte_off, origin = "start")
      vals <- readBin(
        con,
        what   = st$what,
        n      = nxy,
        size   = st$size,
        signed = st$signed,
        endian = h$endian
      )
      if (length(vals) != nxy) {
        stop(sprintf(
          "Unexpected EOF reading GrADS variable '%s' (t=%d, k=%d): expected %d values, got %d.",
          var, t_idx, k_idx, nxy, length(vals)
        ), call. = FALSE)
      }
      vals <- as.numeric(vals)
      if (has_undef) {
        is_na <- !is.finite(vals) | (abs(vals - undef) <= undef_tol)
        if (any(is_na)) vals[is_na] <- NA_real_
      }
      mat <- matrix(vals, nrow = nx, ncol = ny)
      if (isTRUE(h$yrev)) {
        mat <- mat[, seq.int(ny, 1L), drop = FALSE]
      }
      sub_mat <- mat[ix, iy, drop = FALSE]
      if (has_lev) {
        out[, , ki_pos, ti_pos] <- sub_mat
      } else {
        out[, , ti_pos] <- sub_mat
      }
    }
  }

  out
}
