#' Create an Axially Magnetized Cylindrical Magnet Specification
#'
#' Constructs a list describing a cylindrical permanent magnet with magnetization
#' oriented along the \eqn{+z} axis. By default the cylinder is centered at
#' \eqn{(r = 0, z = 0)}, or it can be positioned by its top-face center
#' `z_top` (in which case `z_center = z_top - length / 2`).
#' Defaults are representative of an N52 neodymium magnet.
#'
#' @param radius Magnet radius in meters (default `0.003`, i.e. 3 mm / 6 mm OD).
#' @param length Magnet length (height) in meters (default `0.006`, i.e. 6 mm).
#' @param Br Remanent flux density in Tesla (default `1.44` T for N52; typical
#'   N52 range is 1.43--1.48 T).
#' @param z_center Axial center position in meters (default `0`). Cannot be
#'   combined with `z_top`.
#' @param z_top Optional axial position of the center of the cylinder's top face
#'   in meters. When supplied, `z_center` is set to `z_top - length / 2`.
#'
#' @return An object of class `"cylindrical_magnet"`.
#' @export
#'
#' @examples
#' mag <- magnet_n52(radius = 0.003, length = 0.006)
#' # Place top face at z = 0 in assembly coordinates:
#' mag_top0 <- magnet_n52(radius = 0.003, length = 0.006, z_top = 0)
magnet_n52 <- function(radius = 0.003, length = 0.006, Br = 1.44, z_center = 0.0, z_top = NULL) {
  if (!is.numeric(radius) || length(radius) != 1L || radius <= 0) {
    stop("`radius` must be a single positive number (in meters).")
  }
  if (!is.numeric(length) || length(length) != 1L || length <= 0) {
    stop("`length` must be a single positive number (in meters).")
  }
  if (!is.numeric(Br) || length(Br) != 1L) {
    stop("`Br` must be a single numeric value (in Tesla).")
  }
  if (!is.null(z_top)) {
    if (!missing(z_center)) {
      stop("Specify either `z_center` or `z_top`, not both.")
    }
    if (!is.numeric(z_top) || length(z_top) != 1L || !is.finite(z_top)) {
      stop("`z_top` must be a single finite numeric value (in meters).")
    }
    z_center <- as.numeric(z_top) - as.numeric(length) / 2.0
  } else {
    if (!is.numeric(z_center) || length(z_center) != 1L || !is.finite(z_center)) {
      stop("`z_center` must be a single finite numeric value (in meters).")
    }
    z_center <- as.numeric(z_center)
    z_top <- z_center + as.numeric(length) / 2.0
  }

  structure(
    list(
      radius = as.numeric(radius),
      length = as.numeric(length),
      Br = as.numeric(Br),
      z_center = z_center,
      z_top = as.numeric(z_top)
    ),
    class = "cylindrical_magnet"
  )
}

#' Analytical Magnetic Flux Density of an Axially Magnetized Cylinder
#'
#' Computes the radial (\eqn{B_r}), axial (\eqn{B_z}), and total magnitude
#' (\eqn{|\mathbf{B}|}) magnetic flux density in Tesla at cylindrical coordinates
#' `(r, z)` using the exact closed-form elliptic integral solution of Derby &
#' Olbert (2010).
#'
#' @param r Radial coordinate(s) in meters. Negative values are handled via
#'   cylindrical symmetry (\eqn{B_r(-r, z) = -B_r(r, z)}, \eqn{B_z(-r, z) = B_z(r, z)}).
#' @param z Axial coordinate(s) in meters.
#' @param magnet A `"cylindrical_magnet"` object created by [magnet_n52()].
#'
#' @return A `data.frame` with columns `r`, `z`, `Br`, `Bz`, and `Bmag` (in Tesla).
#' @export
#'
#' @examples
#' mag <- magnet_n52(radius = 0.003, length = 0.006)
#' b_field_cylinder(r = c(0, 0.002), z = c(0.005, 0.005), magnet = mag)
b_field_cylinder <- function(r, z, magnet = magnet_n52()) {
  if (!inherits(magnet, "cylindrical_magnet")) {
    stop("`magnet` must be a 'cylindrical_magnet' object.")
  }

  n <- max(length(r), length(z))
  if (n == 0L) {
    return(data.frame(
      r = numeric(0L), z = numeric(0L),
      Br = numeric(0L), Bz = numeric(0L), Bmag = numeric(0L)
    ))
  }

  r_orig <- rep_len(as.numeric(r), n)
  z_orig <- rep_len(as.numeric(z), n)

  r_abs <- abs(r_orig)
  r_sign <- ifelse(r_orig < 0, -1.0, 1.0)

  a <- magnet$radius
  b <- magnet$length / 2.0
  B_rem <- magnet$Br
  z_rel <- z_orig - magnet$z_center

  zp <- z_rel + b
  zm <- z_rel - b

  dp <- sqrt((r_abs + a)^2 + zp^2)
  dm <- sqrt((r_abs + a)^2 + zm^2)

  kcp <- sqrt((r_abs - a)^2 + zp^2) / dp
  kcm <- sqrt((r_abs - a)^2 + zm^2) / dm

  # Handle exact corner singularities (r == a and z == +/- b)
  on_corner <- (kcp == 0) | (kcm == 0)

  # Radial component Br
  cel_rp <- bulirsch_cel(kcp[!on_corner], 1.0, 1.0, -1.0)
  cel_rm <- bulirsch_cel(kcm[!on_corner], 1.0, 1.0, -1.0)

  Br_abs <- rep(NA_real_, n)
  Br_abs[!on_corner] <- (B_rem * a / pi) * (
    cel_rp / dp[!on_corner] - cel_rm / dm[!on_corner]
  )

  # Axial component Bz
  gamma <- (a - r_abs) / (a + r_abs)
  Bz <- rep(NA_real_, n)

  # Exact on-axis formula when r == 0 (avoids unnecessary cel calls)
  on_axis <- (r_abs == 0) & !on_corner
  if (any(on_axis)) {
    Bz[on_axis] <- (B_rem / 2.0) * (
      zp[on_axis] / sqrt(a^2 + zp[on_axis]^2) -
        zm[on_axis] / sqrt(a^2 + zm[on_axis]^2)
    )
    Br_abs[on_axis] <- 0.0
  }

  # Off-axis points (excluding corners)
  off_axis <- !on_axis & !on_corner
  if (any(off_axis)) {
    # Note: when r == a, gamma == 0; bulirsch_cel handles p == 0 via the neg branch
    # where g = 1, f = kc^2, p_eff = kc, c_eff = 1, s_eff = -1/kc + kc -> wait:
    # Let's avoid p == 0 in bulirsch_cel by using K(sqrt(1 - kc^2)) = cel(kc, 1, 1, 1)
    # since int cos^2 / (cos^2 sqrt(...)) = int 1 / sqrt(...) = cel(kc, 1, 1, 1)!
    at_wall <- off_axis & (r_abs == a)
    not_wall <- off_axis & (r_abs != a)

    if (any(not_wall)) {
      cel_zp <- bulirsch_cel(kcp[not_wall], gamma[not_wall]^2, 1.0, gamma[not_wall])
      cel_zm <- bulirsch_cel(kcm[not_wall], gamma[not_wall]^2, 1.0, gamma[not_wall])
      Bz[not_wall] <- (B_rem * a / (pi * (a + r_abs[not_wall]))) * (
        (zp[not_wall] / dp[not_wall]) * cel_zp -
          (zm[not_wall] / dm[not_wall]) * cel_zm
      )
    }

    if (any(at_wall)) {
      cel_zp <- bulirsch_cel(kcp[at_wall], 1.0, 1.0, 1.0)
      cel_zm <- bulirsch_cel(kcm[at_wall], 1.0, 1.0, 1.0)
      Bz[at_wall] <- (B_rem * a / (pi * (a + r_abs[at_wall]))) * (
        (zp[at_wall] / dp[at_wall]) * cel_zp -
          (zm[at_wall] / dm[at_wall]) * cel_zm
      )
    }
  }

  Br <- r_sign * Br_abs
  Bmag <- sqrt(Br^2 + Bz^2)

  data.frame(
    r = r_orig,
    z = z_orig,
    Br = Br,
    Bz = Bz,
    Bmag = Bmag
  )
}

#' Gradient of Magnetic Field Magnitude for a Cylindrical Magnet
#'
#' Computes \eqn{\nabla |\mathbf{B}| = (\partial |\mathbf{B}| / \partial r, \,
#' \partial |\mathbf{B}| / \partial z)} in T/m using 4th-order central finite
#' differences of the exact analytical [b_field_cylinder()] solution.
#'
#' @param r Radial coordinate(s) in meters.
#' @param z Axial coordinate(s) in meters.
#' @param magnet A `"cylindrical_magnet"` object created by [magnet_n52()].
#' @param step Optional finite-difference step size in meters. Defaults to
#'   `1e-5 * min(magnet$radius, magnet$length)`.
#'
#' @return A `data.frame` with columns `r`, `z`, `Br`, `Bz`, `Bmag`,
#'   `dBmag_dr`, `dBmag_dz`, and `grad_Bmag` (magnitude of \eqn{\nabla |\mathbf{B}|}
#'   in T/m).
#' @export
#'
#' @examples
#' mag <- magnet_n52(radius = 0.003, length = 0.006)
#' b_grad_cylinder(r = 0.001, z = 0.005, magnet = mag)
b_grad_cylinder <- function(r, z, magnet = magnet_n52(), step = NULL) {
  if (!inherits(magnet, "cylindrical_magnet")) {
    stop("`magnet` must be a 'cylindrical_magnet' object.")
  }

  base <- b_field_cylinder(r, z, magnet = magnet)
  n <- nrow(base)
  if (n == 0L) {
    base$dBmag_dr <- numeric(0L)
    base$dBmag_dz <- numeric(0L)
    base$grad_Bmag <- numeric(0L)
    return(base)
  }

  h <- if (is.null(step)) 1e-5 * min(magnet$radius, magnet$length) else as.numeric(step)
  r_v <- base$r
  z_v <- base$z

  # 4th-order central difference: (-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)) / (12h)
  # Because b_field_cylinder handles negative r symmetrically, Bmag(-r, z) == Bmag(r, z),
  # so dBmag_dr at r = 0 is automatically 0!
  f_rp2 <- b_field_cylinder(r_v + 2 * h, z_v, magnet = magnet)$Bmag
  f_rp1 <- b_field_cylinder(r_v + h, z_v, magnet = magnet)$Bmag
  f_rm1 <- b_field_cylinder(r_v - h, z_v, magnet = magnet)$Bmag
  f_rm2 <- b_field_cylinder(r_v - 2 * h, z_v, magnet = magnet)$Bmag
  dBmag_dr <- (-f_rp2 + 8 * f_rp1 - 8 * f_rm1 + f_rm2) / (12 * h)
  dBmag_dr[r_v == 0] <- 0.0

  f_zp2 <- b_field_cylinder(r_v, z_v + 2 * h, magnet = magnet)$Bmag
  f_zp1 <- b_field_cylinder(r_v, z_v + h, magnet = magnet)$Bmag
  f_zm1 <- b_field_cylinder(r_v, z_v - h, magnet = magnet)$Bmag
  f_zm2 <- b_field_cylinder(r_v, z_v - 2 * h, magnet = magnet)$Bmag
  dBmag_dz <- (-f_zp2 + 8 * f_zp1 - 8 * f_zm1 + f_zm2) / (12 * h)

  # Mask points inside or right on the magnet boundary where derivatives are
  # singular or non-physical for an external particle
  inside_or_boundary <- (abs(r_v) <= magnet$radius + 2.5 * h) &
    (abs(z_v - magnet$z_center) <= magnet$length / 2.0 + 2.5 * h)
  # Only mask points strictly inside or within 2.5h of the magnet surface
  # (outside points are unaffected)
  strictly_inside <- (abs(r_v) <= magnet$radius) &
    (abs(z_v - magnet$z_center) <= magnet$length / 2.0)

  dBmag_dr[strictly_inside] <- NA_real_
  dBmag_dz[strictly_inside] <- NA_real_

  # For points just outside (< 2.5h) the magnet wall, use 2nd-order one-sided or
  # smaller step if needed; for now, 2.5h is ~25 nm for a 3 mm magnet.
  grad_Bmag <- sqrt(dBmag_dr^2 + dBmag_dz^2)

  base$dBmag_dr <- dBmag_dr
  base$dBmag_dz <- dBmag_dz
  base$grad_Bmag <- grad_Bmag
  base
}

#' Parse a Length String with Optional Fractions and Units to Millimeters
#'
#' Parses numeric values, fractions (e.g., `"5/16"` or `"1 1/2"`), and common
#' metric or imperial length units into millimeters. Defaults to millimeters
#' when no unit is specified.
#'
#' @param x A character string (e.g., `"5/16 in"`, `"6"`, `"1 1/4\""`,
#'   `"0.5 cm"`) or a single numeric value (returned as-is in mm).
#'
#' @return A single numeric value in millimeters, or `NA_real_` if `x` cannot
#'   be parsed.
#' @export
#'
#' @examples
#' parse_length_mm("5/16 in")
#' parse_length_mm("1 1/2\"")
#' parse_length_mm("6")
parse_length_mm <- function(x) {
  if (is.numeric(x) && length(x) == 1L) {
    return(if (is.finite(x)) as.numeric(x) else NA_real_)
  }
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    return(NA_real_)
  }
  s <- trimws(x)
  if (!nzchar(s)) {
    return(NA_real_)
  }

  pat <- "^([+-]?)\\s*(?:(\\d+(?:\\.\\d*)?|\\.\\d+)(?:\\s*[ -]\\s*(\\d+)\\s*/\\s*(\\d+))?|(\\d+)\\s*/\\s*(\\d+))\\s*([a-zA-Z\"'\u00b5]*)$"
  m <- regexec(pat, s, perl = TRUE)
  caps <- regmatches(s, m)[[1L]]
  if (length(caps) == 0L) {
    return(NA_real_)
  }

  sign_val <- if (identical(caps[2L], "-")) -1.0 else 1.0
  val <- if (nzchar(caps[6L])) {
    num <- as.numeric(caps[6L])
    den <- as.numeric(caps[7L])
    if (den == 0) return(NA_real_)
    num / den
  } else {
    whole <- as.numeric(caps[3L])
    if (nzchar(caps[4L])) {
      num <- as.numeric(caps[4L])
      den <- as.numeric(caps[5L])
      if (den == 0) return(NA_real_)
      whole + num / den
    } else {
      whole
    }
  }

  unit_str <- tolower(trimws(caps[8L]))
  scale <- if (!nzchar(unit_str)) {
    1.0
  } else {
    switch(
      unit_str,
      mm = 1.0,
      millimeter = 1.0,
      millimeters = 1.0,
      cm = 10.0,
      centimeter = 10.0,
      centimeters = 10.0,
      m = 1000.0,
      meter = 1000.0,
      meters = 1000.0,
      um = 1e-3,
      "\u00b5m" = 1e-3,
      micron = 1e-3,
      microns = 1e-3,
      micrometer = 1e-3,
      micrometers = 1e-3,
      `in` = 25.4,
      inch = 25.4,
      inches = 25.4,
      "\"" = 25.4,
      ft = 304.8,
      foot = 304.8,
      feet = 304.8,
      "'" = 304.8,
      mil = 0.0254,
      mils = 0.0254,
      thou = 0.0254,
      NA_real_
    )
  }
  if (is.na(scale)) {
    return(NA_real_)
  }

  sign_val * val * scale
}
