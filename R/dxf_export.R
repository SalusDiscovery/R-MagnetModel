#' Export Pull-Field Contours, Streamlines, and Magnet Outline to DXF
#'
#' Writes an AutoCAD R12 (`AC1009`) ASCII `.dxf` file in millimeters containing
#' the magnet cross-section outline (`MAGNET` layer), pull-strength iso-contours
#' (`CONTOURS` layer), optional \eqn{|\mathbf{B}| = B_0} crossover contour
#' (`CROSSOVER` layer), and pull-direction streamlines (`STREAMLINES` layer,
#' without arrowheads). All entities are grouped inside a single DXF `BLOCK`
#' (`block_name`) and placed via an `INSERT` entity so CAD tools such as
#' SolidWorks 2024 can move and position the entire sketch as a single unit
#' using the magnet corners.
#'
#' @param path Output `.dxf` file path.
#' @param magnet A `"cylindrical_magnet"` object from [magnet_n52()].
#' @param particle A `"paramagnetic_particle"` object from [particle_serasil_400()].
#' @param r_lim Length-2 numeric vector `(r_min, r_max)` in meters.
#' @param z_lim Length-2 numeric vector `(z_min, z_max)` in meters.
#' @param grid_n Integer grid resolution along each axis (default `120L`).
#' @param n_contours Approximate number of log10-spaced pull-strength
#'   iso-contours when `contour_breaks_pN` is `NULL` (default `12L`).
#' @param contour_breaks_pN Numeric vector of major pull-force contour levels in
#'   piconewtons (default `c(1e-4, 1e-3, 1e-2, 1e-1, 1)`). Set to `NULL` to
#'   auto-bin with `n_contours`.
#' @param minor_contours_pN Optional numeric vector of minor pull-force contour
#'   levels in piconewtons placed on layer `CONTOURS_MINOR` (default `0.02` to
#'   `0.20` by `0.01`, excluding `0.10`). Set to `NULL` to omit.
#' @param seeds Optional `data.frame(r, z)` of streamline seed points in meters.
#'   If `NULL`, uses the same perimeter seeds as [plot_pull_field()].
#' @param show_crossover Logical; if `TRUE` and `particle$regime == "frohlich_kennelly"`,
#'   includes the \eqn{|\mathbf{B}| = B_0} crossover contour on layer `CROSSOVER`.
#' @param block_name Name of the DXF block grouping all sketch entities
#'   (default `"MAGNET_PULL_FIELD"`).
#'
#' @return Invisibly returns `path`.
#' @export
export_pull_dxf <- function(
    path,
    magnet = magnet_n52(),
    particle = particle_serasil_400(),
    r_lim = c(-4 * magnet$radius, 4 * magnet$radius),
    z_lim = c(-3 * magnet$length, 3 * magnet$length) + magnet$z_center,
    grid_n = 120L,
    n_contours = 12L,
    contour_breaks_pN = c(1e-4, 1e-3, 1e-2, 1e-1, 1),
    minor_contours_pN = setdiff(round(seq(0.02, 0.20, by = 0.01), 4), 0.1),
    seeds = NULL,
    show_crossover = TRUE,
    block_name = "MAGNET_PULL_FIELD") {
  if (!is.character(path) || length(path) != 1L || !nzchar(path)) {
    stop("`path` must be a non-empty file path.")
  }
  if (!inherits(magnet, "cylindrical_magnet")) {
    stop("`magnet` must be a 'cylindrical_magnet' object.")
  }

  r_seq <- seq(r_lim[1L], r_lim[2L], length.out = grid_n)
  z_seq <- seq(z_lim[1L], z_lim[2L], length.out = grid_n)
  grid_df <- expand.grid(r = r_seq, z = z_seq)

  force_df <- particle_force(grid_df$r, grid_df$z, magnet = magnet, particle = particle)
  log10_f <- ifelse(
    is.finite(force_df$Fmag_pN) & force_df$Fmag_pN > 0,
    log10(force_df$Fmag_pN),
    NA_real_
  )
  z_mat <- matrix(log10_f, nrow = grid_n, ncol = grid_n)

  r_mm_seq <- r_seq * 1e3
  z_mm_seq <- z_seq * 1e3

  if (is.null(seeds)) {
    r_in <- r_lim + c(0.05, -0.05) * diff(r_lim)
    z_in <- z_lim + c(0.05, -0.05) * diff(z_lim)
    r_top <- seq(r_in[1L], r_in[2L], length.out = 9L)
    z_side <- seq(z_in[1L], z_in[2L], length.out = 9L)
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

  # Collect LINE segments as a list of character vectors
  line_chunks <- list()
  add_dxf_line <- function(x1, y1, x2, y2, layer) {
    sprintf(
      "0\nLINE\n8\n%s\n10\n%.6f\n20\n%.6f\n30\n0.0\n11\n%.6f\n21\n%.6f\n31\n0.0",
      layer, x1, y1, x2, y2
    )
  }

  # 1. Magnet outline (4 exact corner-connected lines)
  rm_mm <- magnet$radius * 1e3
  z_bot_mm <- (magnet$z_center - magnet$length / 2.0) * 1e3
  z_top_mm <- (magnet$z_center + magnet$length / 2.0) * 1e3
  line_chunks[[length(line_chunks) + 1L]] <- add_dxf_line(
    c(-rm_mm, rm_mm, rm_mm, -rm_mm),
    c(z_bot_mm, z_bot_mm, z_top_mm, z_top_mm),
    c(rm_mm, rm_mm, -rm_mm, -rm_mm),
    c(z_bot_mm, z_top_mm, z_top_mm, z_bot_mm),
    "MAGNET"
  )

  # 2. Pull-strength iso-contours (major + optional minor)
  finite_vals <- z_mat[is.finite(z_mat)]
  if (length(finite_vals) > 1L && diff(range(finite_vals)) > 0) {
    breaks <- if (!is.null(contour_breaks_pN) && length(contour_breaks_pN) > 0L) {
      log10(contour_breaks_pN[is.finite(contour_breaks_pN) & contour_breaks_pN > 0])
    } else {
      pretty(range(finite_vals), n = n_contours)
    }
    clines <- grDevices::contourLines(x = r_mm_seq, y = z_mm_seq, z = z_mat, levels = breaks)
    for (cl in clines) {
      n_pt <- length(cl$x)
      if (n_pt >= 2L) {
        idx1 <- seq_len(n_pt - 1L)
        idx2 <- idx1 + 1L
        line_chunks[[length(line_chunks) + 1L]] <- add_dxf_line(
          cl$x[idx1], cl$y[idx1], cl$x[idx2], cl$y[idx2], "CONTOURS"
        )
      }
    }

    if (!is.null(minor_contours_pN) && length(minor_contours_pN) > 0L) {
      minor_breaks <- log10(minor_contours_pN[is.finite(minor_contours_pN) & minor_contours_pN > 0])
      clines_m <- grDevices::contourLines(x = r_mm_seq, y = z_mm_seq, z = z_mat, levels = minor_breaks)
      for (cl in clines_m) {
        n_pt <- length(cl$x)
        if (n_pt >= 2L) {
          idx1 <- seq_len(n_pt - 1L)
          idx2 <- idx1 + 1L
          line_chunks[[length(line_chunks) + 1L]] <- add_dxf_line(
            cl$x[idx1], cl$y[idx1], cl$x[idx2], cl$y[idx2], "CONTOURS_MINOR"
          )
        }
      }
    }
  }

  # 3. Optional B = B0 crossover contour
  if (isTRUE(show_crossover) && identical(particle$regime, "frohlich_kennelly")) {
    mu0 <- 4.0 * pi * 1e-7
    B0 <- mu0 * particle$Ms / particle$chi0
    b_mat <- matrix(force_df$Bmag, nrow = grid_n, ncol = grid_n)
    cl_b0 <- grDevices::contourLines(x = r_mm_seq, y = z_mm_seq, z = b_mat, levels = B0)
    for (cl in cl_b0) {
      n_pt <- length(cl$x)
      if (n_pt >= 2L) {
        idx1 <- seq_len(n_pt - 1L)
        idx2 <- idx1 + 1L
        line_chunks[[length(line_chunks) + 1L]] <- add_dxf_line(
          cl$x[idx1], cl$y[idx1], cl$x[idx2], cl$y[idx2], "CROSSOVER"
        )
      }
    }
  }

  # 4. Pull-direction streamlines (no arrowheads)
  if (nrow(streams) > 0L) {
    streams$r_mm <- streams$r * 1e3
    streams$z_mm <- streams$z * 1e3
    for (sid in unique(streams$streamline_id)) {
      sub <- streams[streams$streamline_id == sid, , drop = FALSE]
      n_pt <- nrow(sub)
      if (n_pt >= 2L) {
        idx1 <- seq_len(n_pt - 1L)
        idx2 <- idx1 + 1L
        line_chunks[[length(line_chunks) + 1L]] <- add_dxf_line(
          sub$r_mm[idx1], sub$z_mm[idx1], sub$r_mm[idx2], sub$z_mm[idx2], "STREAMLINES"
        )
      }
    }
  }

  r_mm_lim <- r_lim * 1e3
  z_mm_lim <- z_lim * 1e3

  header_sec <- paste(
    "0", "SECTION",
    "2", "HEADER",
    "9", "$ACADVER", "1", "AC1009",
    "9", "$INSUNITS", "70", "4",
    "9", "$MEASUREMENT", "70", "1",
    "9", "$EXTMIN", "10", sprintf("%.6f", r_mm_lim[1L]), "20", sprintf("%.6f", z_mm_lim[1L]), "30", "0.0",
    "9", "$EXTMAX", "10", sprintf("%.6f", r_mm_lim[2L]), "20", sprintf("%.6f", z_mm_lim[2L]), "30", "0.0",
    "0", "ENDSEC",
    sep = "\n"
  )

  dxf_layer <- function(name, color) {
    paste("0", "LAYER", "2", name, "70", "0", "62", as.character(color), "6", "CONTINUOUS", sep = "\n")
  }
  tables_sec <- paste(
    "0", "SECTION",
    "2", "TABLES",
    "0", "TABLE", "2", "LAYER", "70", "6",
    dxf_layer("0", 7L),
    dxf_layer("MAGNET", 5L),
    dxf_layer("CONTOURS", 1L),
    dxf_layer("CONTOURS_MINOR", 9L),
    dxf_layer("CROSSOVER", 3L),
    dxf_layer("STREAMLINES", 8L),
    "0", "ENDTAB",
    "0", "ENDSEC",
    sep = "\n"
  )

  block_header <- paste(
    "0", "SECTION",
    "2", "BLOCKS",
    "0", "BLOCK",
    "8", "0",
    "2", block_name,
    "70", "0",
    "10", "0.0", "20", "0.0", "30", "0.0",
    "3", block_name,
    "1", "",
    sep = "\n"
  )
  block_footer <- paste("0", "ENDBLK", "8", "0", "0", "ENDSEC", sep = "\n")

  entities_sec <- paste(
    "0", "SECTION",
    "2", "ENTITIES",
    "0", "INSERT",
    "8", "0",
    "2", block_name,
    "10", "0.0", "20", "0.0", "30", "0.0",
    "41", "1.0", "42", "1.0", "43", "1.0",
    "50", "0.0",
    "0", "ENDSEC",
    "0", "EOF",
    sep = "\n"
  )

  body_lines <- unlist(line_chunks, use.names = FALSE)
  all_parts <- c(header_sec, tables_sec, block_header, body_lines, block_footer, entities_sec)
  writeLines(all_parts, con = path, sep = "\n", useBytes = TRUE)
  invisible(path)
}
