#' Trace a Single Pull-Direction Streamline via RK4
#'
#' Integrates the normalized field-strength gradient
#' \eqn{\hat{\mathbf{f}}(r, z) = \nabla |\mathbf{B}| / |\nabla |\mathbf{B}||}
#' starting from `(r0, z0)` using 4th-order Runge-Kutta (RK4) until the
#' trajectory reaches the magnet surface, leaves the bounding box, or reaches
#' `max_steps`.
#'
#' @param r0 Initial radial coordinate in meters.
#' @param z0 Initial axial coordinate in meters.
#' @param magnet A `"cylindrical_magnet"` object from [magnet_n52()].
#' @param ds Arc-length step size in meters (default
#'   `0.02 * min(magnet$radius, magnet$length)`).
#' @param max_steps Maximum number of integration steps (default `500L`).
#' @param r_lim Length-2 numeric vector `(r_min, r_max)` bounding box in meters.
#' @param z_lim Length-2 numeric vector `(z_min, z_max)` bounding box in meters.
#' @param surface_tol Clearance from the magnet surface in meters at which to
#'   stop integration (default `1.5 * ds`).
#'
#' @return A `data.frame` with columns `r`, `z`, `s` (arc length in meters),
#'   and `grad_Bmag` (T/m).
#' @export
trace_pull_streamline <- function(
    r0,
    z0,
    magnet = magnet_n52(),
    ds = NULL,
    max_steps = 500L,
    r_lim = c(-4 * magnet$radius, 4 * magnet$radius),
    z_lim = c(-3 * magnet$length, 3 * magnet$length) + magnet$z_center,
    surface_tol = NULL) {
  if (!inherits(magnet, "cylindrical_magnet")) {
    stop("`magnet` must be a 'cylindrical_magnet' object.")
  }

  if (is.null(ds)) {
    ds <- 0.02 * min(magnet$radius, magnet$length)
  }
  if (is.null(surface_tol)) {
    surface_tol <- 1.0 * ds
  }

  a <- magnet$radius
  b <- magnet$length / 2.0
  zc <- magnet$z_center

  is_inside_or_near <- function(rv, zv) {
    (abs(rv) <= a + surface_tol) & (abs(zv - zc) <= b + surface_tol)
  }

  is_out_of_bounds <- function(rv, zv) {
    (rv < r_lim[1L]) || (rv > r_lim[2L]) || (zv < z_lim[1L]) || (zv > z_lim[2L])
  }

  unit_dir <- function(rv, zv) {
    g <- b_grad_cylinder(rv, zv, magnet = magnet)
    if (!is.finite(g$grad_Bmag) || g$grad_Bmag <= 0) {
      return(c(NA_real_, NA_real_, NA_real_))
    }
    c(g$dBmag_dr / g$grad_Bmag, g$dBmag_dz / g$grad_Bmag, g$grad_Bmag)
  }

  r_pts <- numeric(max_steps + 1L)
  z_pts <- numeric(max_steps + 1L)
  s_pts <- numeric(max_steps + 1L)
  g_pts <- numeric(max_steps + 1L)

  r_cur <- as.numeric(r0)
  z_cur <- as.numeric(z0)
  if (is_inside_or_near(r_cur, z_cur) || is_out_of_bounds(r_cur, z_cur)) {
    return(data.frame(r = numeric(0L), z = numeric(0L), s = numeric(0L), grad_Bmag = numeric(0L)))
  }

  r_pts[1L] <- r_cur
  z_pts[1L] <- z_cur
  s_pts[1L] <- 0.0
  k1 <- unit_dir(r_cur, z_cur)
  if (any(!is.finite(k1))) {
    return(data.frame(r = numeric(0L), z = numeric(0L), s = numeric(0L), grad_Bmag = numeric(0L)))
  }
  g_pts[1L] <- k1[3L]

  n_pts <- 1L
  for (step_idx in seq_len(max_steps)) {
    k1 <- unit_dir(r_cur, z_cur)
    if (any(!is.finite(k1))) break

    k2 <- unit_dir(r_cur + 0.5 * ds * k1[1L], z_cur + 0.5 * ds * k1[2L])
    if (any(!is.finite(k2))) break

    k3 <- unit_dir(r_cur + 0.5 * ds * k2[1L], z_cur + 0.5 * ds * k2[2L])
    if (any(!is.finite(k3))) break

    k4 <- unit_dir(r_cur + ds * k3[1L], z_cur + ds * k3[2L])
    if (any(!is.finite(k4))) break

    r_next <- r_cur + (ds / 6.0) * (k1[1L] + 2 * k2[1L] + 2 * k3[1L] + k4[1L])
    z_next <- z_cur + (ds / 6.0) * (k1[2L] + 2 * k2[2L] + 2 * k3[2L] + k4[2L])

    if (is_out_of_bounds(r_next, z_next)) break

    n_pts <- n_pts + 1L
    r_pts[n_pts] <- r_next
    z_pts[n_pts] <- z_next
    s_pts[n_pts] <- s_pts[n_pts - 1L] + ds
    g_next <- unit_dir(r_next, z_next)
    g_pts[n_pts] <- if (is.finite(g_next[3L])) g_next[3L] else g_pts[n_pts - 1L]

    r_cur <- r_next
    z_cur <- z_next

    if (is_inside_or_near(r_cur, z_cur)) break
  }

  data.frame(
    r = r_pts[seq_len(n_pts)],
    z = z_pts[seq_len(n_pts)],
    s = s_pts[seq_len(n_pts)],
    grad_Bmag = g_pts[seq_len(n_pts)]
  )
}

#' Trace Multiple Pull-Direction Streamlines
#'
#' Convenience wrapper around [trace_pull_streamline()] for a `data.frame` of
#' seed coordinates `(r, z)`.
#'
#' @param seeds A `data.frame` with columns `r` and `z` (in meters).
#' @param magnet A `"cylindrical_magnet"` object from [magnet_n52()].
#' @param ... Additional arguments passed to [trace_pull_streamline()].
#'
#' @return A `data.frame` with columns `streamline_id`, `r`, `z`, `s`, and
#'   `grad_Bmag`.
#' @export
trace_pull_streamlines <- function(
    seeds,
    magnet = magnet_n52(),
    ds = NULL,
    max_steps = 400L,
    r_lim = c(-4 * magnet$radius, 4 * magnet$radius),
    z_lim = c(-3 * magnet$length, 3 * magnet$length) + magnet$z_center,
    surface_tol = NULL) {
  if (!inherits(magnet, "cylindrical_magnet")) {
    stop("`magnet` must be a 'cylindrical_magnet' object.")
  }
  if (!is.data.frame(seeds) || !all(c("r", "z") %in% names(seeds))) {
    stop("`seeds` must be a data.frame with columns `r` and `z`.")
  }
  n_seeds <- nrow(seeds)
  if (n_seeds == 0L) {
    return(data.frame(
      streamline_id = integer(0L),
      r = numeric(0L), z = numeric(0L), s = numeric(0L), grad_Bmag = numeric(0L)
    ))
  }

  if (is.null(ds)) {
    ds <- 0.04 * min(magnet$radius, magnet$length)
  }
  if (is.null(surface_tol)) {
    surface_tol <- 1.0 * ds
  }

  a <- magnet$radius
  b <- magnet$length / 2.0
  zc <- magnet$z_center

  is_inside_or_near <- function(rv, zv) {
    (abs(rv) <= a + surface_tol) & (abs(zv - zc) <= b + surface_tol)
  }
  is_out_of_bounds <- function(rv, zv) {
    (rv < r_lim[1L]) | (rv > r_lim[2L]) | (zv < z_lim[1L]) | (zv > z_lim[2L])
  }

  unit_dir_vec <- function(rv, zv) {
    g <- b_grad_cylinder(rv, zv, magnet = magnet)
    ok <- is.finite(g$grad_Bmag) & (g$grad_Bmag > 0)
    ur <- rep(NA_real_, length(rv))
    uz <- rep(NA_real_, length(rv))
    ur[ok] <- g$dBmag_dr[ok] / g$grad_Bmag[ok]
    uz[ok] <- g$dBmag_dz[ok] / g$grad_Bmag[ok]
    list(ur = ur, uz = uz, grad_Bmag = g$grad_Bmag, ok = ok)
  }

  r_mat <- matrix(NA_real_, nrow = max_steps + 1L, ncol = n_seeds)
  z_mat <- matrix(NA_real_, nrow = max_steps + 1L, ncol = n_seeds)
  s_mat <- matrix(NA_real_, nrow = max_steps + 1L, ncol = n_seeds)
  g_mat <- matrix(NA_real_, nrow = max_steps + 1L, ncol = n_seeds)

  r_cur <- as.numeric(seeds$r)
  z_cur <- as.numeric(seeds$z)
  active <- !is_inside_or_near(r_cur, z_cur) & !is_out_of_bounds(r_cur, z_cur)

  if (any(active)) {
    k_init <- unit_dir_vec(r_cur[active], z_cur[active])
    r_mat[1L, active] <- r_cur[active]
    z_mat[1L, active] <- z_cur[active]
    s_mat[1L, active] <- 0.0
    g_mat[1L, active] <- k_init$grad_Bmag
    active[active] <- k_init$ok
  }

  for (step_idx in seq_len(max_steps)) {
    if (!any(active)) break
    idx <- which(active)
    rc <- r_cur[idx]
    zc_v <- z_cur[idx]

    k1 <- unit_dir_vec(rc, zc_v)
    k2 <- unit_dir_vec(rc + 0.5 * ds * k1$ur, zc_v + 0.5 * ds * k1$uz)
    k3 <- unit_dir_vec(rc + 0.5 * ds * k2$ur, zc_v + 0.5 * ds * k2$uz)
    k4 <- unit_dir_vec(rc + ds * k3$ur, zc_v + ds * k3$uz)

    good <- k1$ok & k2$ok & k3$ok & k4$ok
    if (!any(good)) break

    idx_g <- idx[good]
    r_next <- rc[good] + (ds / 6.0) * (k1$ur[good] + 2 * k2$ur[good] + 2 * k3$ur[good] + k4$ur[good])
    z_next <- zc_v[good] + (ds / 6.0) * (k1$uz[good] + 2 * k2$uz[good] + 2 * k3$uz[good] + k4$uz[good])

    in_bounds <- !is_out_of_bounds(r_next, z_next)
    idx_b <- idx_g[in_bounds]
    if (length(idx_b) == 0L) {
      active[idx] <- FALSE
      break
    }

    r_b <- r_next[in_bounds]
    z_b <- z_next[in_bounds]

    r_mat[step_idx + 1L, idx_b] <- r_b
    z_mat[step_idx + 1L, idx_b] <- z_b
    s_mat[step_idx + 1L, idx_b] <- step_idx * ds
    g_mat[step_idx + 1L, idx_b] <- k1$grad_Bmag[good][in_bounds]

    r_cur[idx_b] <- r_b
    z_cur[idx_b] <- z_b

    # Deactivate trajectories that failed RK4, left bounds, or hit magnet surface
    active[idx[!good]] <- FALSE
    active[idx_g[!in_bounds]] <- FALSE
    active[idx_b] <- !is_inside_or_near(r_b, z_b)
  }

  out_list <- vector("list", n_seeds)
  for (i in seq_len(n_seeds)) {
    valid_rows <- which(is.finite(r_mat[, i]) & is.finite(z_mat[, i]))
    if (length(valid_rows) > 1L) {
      out_list[[i]] <- data.frame(
        streamline_id = i,
        r = r_mat[valid_rows, i],
        z = z_mat[valid_rows, i],
        s = s_mat[valid_rows, i],
        grad_Bmag = g_mat[valid_rows, i]
      )
    }
  }
  out_list <- Filter(Negate(is.null), out_list)
  if (length(out_list) == 0L) {
    return(data.frame(
      streamline_id = integer(0L),
      r = numeric(0L), z = numeric(0L), s = numeric(0L), grad_Bmag = numeric(0L)
    ))
  }
  do.call(rbind, out_list)
}

#' Plot Pull Strength Iso-Contours and Pull Direction Streamlines with ggplot2
#'
#' Evaluates the magnetophoretic pull force on a 2D axisymmetric `(r, z)` grid,
#' traces pull-direction streamlines, and renders a `ggplot2` visualization in
#' millimeters with iso-contours of pull strength and the cylindrical magnet
#' cross-section.
#'
#' @param magnet A `"cylindrical_magnet"` object from [magnet_n52()].
#' @param particle A `"paramagnetic_particle"` object from [particle_serasil_400()].
#' @param r_lim Length-2 numeric vector `(r_min, r_max)` in meters.
#' @param z_lim Length-2 numeric vector `(z_min, z_max)` in meters.
#' @param grid_n Integer grid resolution along each axis (default `120L`).
#' @param n_contours Number of log10-spaced pull-strength iso-contours when
#'   `contour_breaks_pN` is `NULL` (default `12L`).
#' @param contour_breaks_pN Numeric vector of major pull-force contour levels in
#'   piconewtons, drawn using the colour legend scale (default
#'   `c(1e-4, 1e-3, 1e-2, 1e-1, 1)`). Set to `NULL` to auto-bin with
#'   `n_contours`.
#' @param minor_contours_pN Optional numeric vector of minor pull-force contour
#'   levels in piconewtons, drawn in grey without legend mapping (default
#'   `0.02` to `0.20` by `0.01`, excluding `0.10`). Set to `NULL` to omit.
#' @param seeds Optional `data.frame(r, z)` of streamline seed points in meters.
#'   If `NULL`, a symmetric ring of boundary seeds is generated automatically.
#' @param show_arrows Logical; if `TRUE`, adds arrowheads to streamlines.
#' @param show_crossover Logical; if `TRUE` and `particle$regime == "frohlich_kennelly"`,
#'   overlays a dashed contour at \eqn{|\mathbf{B}| = B_0 = \mu_0 M_s / \chi_0}
#'   (the 50% saturation crossover between the linear and saturated regimes).
#' @param cad_slice Optional output of [slice_stl()], a `polylines` `data.frame`
#'   in mm, or a `list` of such objects (optionally named) to overlay on the
#'   plot. All parts share the same assembly coordinate system.
#' @param cad_offset Length-2 numeric `(dr_mm, dz_mm)` shift applied to
#'   `cad_slice` in millimeters (default `c(0, 0)`).
#' @param cad_rotate90 Logical; if `TRUE`, swaps `(u, v)` to `(v, u)` so a CAD
#'   part whose symmetry axis lies along the horizontal slice axis aligns with
#'   the magnet's vertical `z` axis (default `FALSE`).
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' \dontrun{
#' mag <- magnet_n52(radius = 0.003, length = 0.006)
#' bead <- particle_serasil_400()
#' plot_pull_field(mag, bead)
#' }
plot_pull_field <- function(
    magnet = magnet_n52(),
    particle = particle_serasil_400(),
    r_lim = c(-4 * magnet$radius, 4 * magnet$radius),
    z_lim = c(-3 * magnet$length, 3 * magnet$length) + magnet$z_center,
    grid_n = 120L,
    n_contours = 12L,
    contour_breaks_pN = c(1e-4, 1e-3, 1e-2, 1e-1, 1),
    minor_contours_pN = setdiff(round(seq(0.02, 0.20, by = 0.01), 4), 0.1),
    seeds = NULL,
    show_arrows = TRUE,
    show_crossover = TRUE,
    cad_slice = NULL,
    cad_offset = c(0, 0),
    cad_rotate90 = FALSE) {
  r_seq <- seq(r_lim[1L], r_lim[2L], length.out = grid_n)
  z_seq <- seq(z_lim[1L], z_lim[2L], length.out = grid_n)
  grid_df <- expand.grid(r = r_seq, z = z_seq)

  force_df <- particle_force(grid_df$r, grid_df$z, magnet = magnet, particle = particle)
  force_df$r_mm <- force_df$r * 1e3
  force_df$z_mm <- force_df$z * 1e3
  force_df$log10_Fmag_pN <- ifelse(
    is.finite(force_df$Fmag_pN) & force_df$Fmag_pN > 0,
    log10(force_df$Fmag_pN),
    NA_real_
  )

  # Default seeds around the outer perimeter of the domain
  if (is.null(seeds)) {
    r_in <- r_lim + c(0.05, -0.05) * diff(r_lim)
    z_in <- z_lim + c(0.05, -0.05) * diff(z_lim)
    r_top <- seq(r_in[1L], r_in[2L], length.out = 9L)
    z_side <- seq(z_in[1L], z_in[2L], length.out = 9L)
    # Exclude corner duplicates on side seeds
    z_side <- z_side[-c(1L, length(z_side))]
    seeds <- rbind(
      data.frame(r = r_top, z = z_in[2L]),
      data.frame(r = r_top, z = z_in[1L]),
      data.frame(r = r_in[1L], z = z_side),
      data.frame(r = r_in[2L], z = z_side)
    )
  }

  streams <- trace_pull_streamlines(
    seeds = seeds,
    magnet = magnet,
    r_lim = r_lim,
    z_lim = z_lim
  )

  if (nrow(streams) > 0L) {
    streams$r_mm <- streams$r * 1e3
    streams$z_mm <- streams$z * 1e3
  }

  mag_rect <- data.frame(
    xmin = -magnet$radius * 1e3,
    xmax = magnet$radius * 1e3,
    ymin = (magnet$z_center - magnet$length / 2.0) * 1e3,
    ymax = (magnet$z_center + magnet$length / 2.0) * 1e3
  )

  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = mag_rect,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
      fill = "steelblue4",
      colour = "black",
      linewidth = 0.6,
      inherit.aes = FALSE
    )

  cad_plot_df <- .extract_cad_polylines(cad_slice, cad_offset, cad_rotate90)
  if (!is.null(cad_plot_df) && nrow(cad_plot_df) > 0L) {
    part_levels <- levels(cad_plot_df$part)
    multi_part <- length(part_levels) > 1L
    for (pt in part_levels) {
      part_df <- cad_plot_df[cad_plot_df$part == pt, , drop = FALSE]
      if (multi_part) {
        p <- p +
          ggplot2::geom_polygon(
            data = part_df,
            ggplot2::aes(x = .data$r_mm, y = .data$z_mm, group = .data$group_id, fill = .data$part),
            colour = "grey20",
            alpha = 0.35,
            linewidth = 0.6,
            inherit.aes = FALSE
          )
      } else {
        p <- p +
          ggplot2::geom_polygon(
            data = part_df,
            ggplot2::aes(x = .data$r_mm, y = .data$z_mm, group = .data$group_id),
            fill = "grey70",
            colour = "grey20",
            alpha = 0.35,
            linewidth = 0.6,
            inherit.aes = FALSE
          )
      }
    }
    if (multi_part) {
      p <- p + ggplot2::scale_fill_brewer(name = "CAD Part", palette = "Set2")
    }
  }

  if (!is.null(minor_contours_pN) && length(minor_contours_pN) > 0L) {
    minor_breaks <- log10(minor_contours_pN[is.finite(minor_contours_pN) & minor_contours_pN > 0])
    if (length(minor_breaks) > 0L) {
      p <- p +
        ggplot2::geom_contour(
          data = force_df,
          ggplot2::aes(x = .data$r_mm, y = .data$z_mm, z = .data$log10_Fmag_pN),
          breaks = minor_breaks,
          colour = "grey55",
          linewidth = 0.35,
          alpha = 0.75,
          na.rm = TRUE
        )
    }
  }

  if (!is.null(contour_breaks_pN) && length(contour_breaks_pN) > 0L) {
    major_breaks <- log10(contour_breaks_pN[is.finite(contour_breaks_pN) & contour_breaks_pN > 0])
    p <- p +
      ggplot2::geom_contour(
        data = force_df,
        ggplot2::aes(
          x = .data$r_mm,
          y = .data$z_mm,
          z = .data$log10_Fmag_pN,
          colour = ggplot2::after_stat(level)
        ),
        breaks = major_breaks,
        linewidth = 0.65,
        na.rm = TRUE
      ) +
      ggplot2::scale_colour_viridis_c(
        name = expression(log[10](F[pull] / pN)),
        option = "plasma",
        breaks = major_breaks,
        limits = range(major_breaks)
      )
  } else {
    p <- p +
      ggplot2::geom_contour(
        data = force_df,
        ggplot2::aes(
          x = .data$r_mm,
          y = .data$z_mm,
          z = .data$log10_Fmag_pN,
          colour = ggplot2::after_stat(level)
        ),
        bins = n_contours,
        linewidth = 0.55,
        na.rm = TRUE
      ) +
      ggplot2::scale_colour_viridis_c(
        name = expression(log[10](F[pull] / pN)),
        option = "plasma"
      )
  }

  if (isTRUE(show_crossover) && identical(particle$regime, "frohlich_kennelly")) {
    mu0 <- 4.0 * pi * 1e-7
    B0 <- mu0 * particle$Ms / particle$chi0
    p <- p +
      ggplot2::geom_contour(
        data = force_df,
        ggplot2::aes(x = .data$r_mm, y = .data$z_mm, z = .data$Bmag),
        breaks = B0,
        colour = "black",
        linetype = "dashed",
        linewidth = 0.7,
        na.rm = TRUE
      )
  }

  if (nrow(streams) > 0L) {
    arrow_spec <- if (isTRUE(show_arrows)) {
      ggplot2::arrow(length = ggplot2::unit(0.14, "cm"), type = "closed")
    } else {
      NULL
    }
    p <- p +
      ggplot2::geom_path(
        data = streams,
        ggplot2::aes(x = .data$r_mm, y = .data$z_mm, group = .data$streamline_id),
        colour = "grey20",
        linewidth = 0.45,
        alpha = 0.85,
        arrow = arrow_spec
      )
  }

  z_top_mm <- (magnet$z_center + magnet$length / 2.0) * 1e3
  p +
    ggplot2::coord_fixed(xlim = r_lim * 1e3, ylim = z_lim * 1e3, expand = FALSE) +
    ggplot2::labs(
      title = "Paramagnetic Particle Pull Field (Axisymmetric Cylindrical N52 Magnet)",
      subtitle = sprintf(
        "Particle: %g nm (%s) | Magnet: R = %g mm, L = %g mm, z_top = %g mm, Br = %.2f T",
        particle$diameter * 1e9, particle$regime,
        magnet$radius * 1e3, magnet$length * 1e3, z_top_mm, magnet$Br
      ),
      x = "Radial position r (mm)",
      y = "Axial position z (mm)"
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

# Normalize a single slice_stl() output, polylines data.frame, or list of such
# objects into one data.frame with unique group_id and part labels.
.extract_cad_polylines <- function(cad_slice, cad_offset = c(0, 0), cad_rotate90 = FALSE) {
  if (is.null(cad_slice)) {
    return(NULL)
  }

  is_single_slice_list <- is.list(cad_slice) &&
    !is.data.frame(cad_slice) &&
    ("polylines" %in% names(cad_slice)) &&
    (is.data.frame(cad_slice$polylines) || is.null(cad_slice$polylines))

  slice_list <- if (is.data.frame(cad_slice)) {
    list(CAD = cad_slice)
  } else if (is_single_slice_list) {
    list(CAD = cad_slice$polylines)
  } else if (is.list(cad_slice)) {
    lapply(cad_slice, function(item) {
      if (is.data.frame(item)) item else if (is.list(item)) item$polylines else NULL
    })
  } else {
    stop("`cad_slice` must be a slice_stl() result, a polylines data.frame, or a list of them.")
  }

  raw_names <- names(slice_list)
  part_dfs <- vector("list", length(slice_list))
  part_names <- character(length(slice_list))

  for (i in seq_along(slice_list)) {
    df <- slice_list[[i]]
    if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) next
    nm <- if (!is.null(raw_names) && nzchar(raw_names[i])) raw_names[i] else paste("Part", i)
    part_names[i] <- nm
    cad_r <- if (isTRUE(cad_rotate90)) df$v else df$u
    cad_z <- if (isTRUE(cad_rotate90)) df$u else df$v
    part_dfs[[i]] <- data.frame(
      part = nm,
      group_id = paste(i, df$loop_id, sep = "_"),
      r_mm = cad_r + cad_offset[1L],
      z_mm = cad_z + cad_offset[2L],
      stringsAsFactors = FALSE
    )
  }

  part_dfs <- Filter(Negate(is.null), part_dfs)
  if (length(part_dfs) == 0L) {
    return(NULL)
  }
  out <- do.call(rbind, part_dfs)
  unique_parts <- unique(out$part)
  out$part <- factor(out$part, levels = unique_parts)
  out
}
