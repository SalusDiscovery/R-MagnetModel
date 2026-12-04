#' Read a Binary or ASCII STL Mesh File in Pure R
#'
#' Reads a 3D triangle mesh from a binary or ASCII `.stl` file using base R
#' without external dependencies.
#'
#' @param path Path to the `.stl` file.
#'
#' @return An object of class `"stl_mesh"` with elements:
#'   - `v1`, `v2`, `v3`: `n_tri x 3` numeric matrices of triangle vertex coordinates.
#'   - `n_tri`: integer number of triangles.
#'   - `bbox`: `3 x 2` matrix with `min` and `max` bounds for `x`, `y`, `z`.
#' @export
read_stl <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop("`path` must point to an existing STL file.")
  }

  fsize <- file.info(path)$size
  if (is.na(fsize) || fsize < 84L) {
    stop("File is too small to be a valid STL file.")
  }

  # Detect binary vs ASCII: binary STL size is exactly 84 + 50 * n_tri bytes
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  readBin(con, what = "raw", n = 80L)
  n_tri <- readBin(con, what = "integer", size = 4L, n = 1L, endian = "little")

  is_binary <- (n_tri > 0L) && (as.numeric(fsize) == 84.0 + 50.0 * as.numeric(n_tri))

  if (is_binary) {
    raw_tris <- readBin(con, what = "raw", n = 50L * n_tri)
    if (length(raw_tris) != 50L * n_tri) {
      stop("Unexpected end of binary STL file.")
    }
    mat_raw <- matrix(raw_tris, nrow = 50L, ncol = n_tri)
    # Bytes 13..48 hold 9 little-endian float32 vertex coordinates per triangle
    vert_raw <- as.raw(mat_raw[13:48, , drop = FALSE])
    coords <- readBin(
      vert_raw,
      what = "numeric",
      size = 4L,
      n = 9L * n_tri,
      endian = "little"
    )
    v_mat <- matrix(coords, nrow = 9L, ncol = n_tri)
    v1 <- t(v_mat[1:3, , drop = FALSE])
    v2 <- t(v_mat[4:6, , drop = FALSE])
    v3 <- t(v_mat[7:9, , drop = FALSE])
  } else {
    close(con)
    on.exit(NULL)
    lines <- readLines(path, warn = FALSE)
    v_lines <- grep("^\\s*vertex\\s+", lines, value = TRUE)
    if (length(v_lines) == 0L || (length(v_lines) %% 3L) != 0L) {
      stop("Could not parse vertices from ASCII STL file.")
    }
    stripped <- sub("^\\s*vertex\\s+", "", v_lines)
    vals <- scan(text = stripped, what = numeric(), quiet = TRUE)
    if (length(vals) != 3L * length(v_lines)) {
      stop("Malformed vertex coordinates in ASCII STL file.")
    }
    n_tri <- length(v_lines) %/% 3L
    v_mat <- matrix(vals, nrow = 9L, ncol = n_tri)
    v1 <- t(v_mat[1:3, , drop = FALSE])
    v2 <- t(v_mat[4:6, , drop = FALSE])
    v3 <- t(v_mat[7:9, , drop = FALSE])
  }

  all_pts <- rbind(v1, v2, v3)
  bbox <- cbind(
    min = apply(all_pts, 2L, min),
    max = apply(all_pts, 2L, max)
  )
  rownames(bbox) <- c("x", "y", "z")

  structure(
    list(v1 = v1, v2 = v2, v3 = v3, n_tri = n_tri, bbox = bbox),
    class = "stl_mesh"
  )
}

#' Slice an STL Mesh with a Plane to Extract 2D Cross-Section Polylines
#'
#' Computes the intersection of a 3D triangle mesh (`"stl_mesh"`) with a plane
#' defined by `plane_normal` and `plane_origin`, projects the intersection
#' segments onto a 2D orthonormal basis `(u, v)` in the plane, and optionally
#' stitches connected segments into ordered polyline loops.
#'
#' @param stl An `"stl_mesh"` object from [read_stl()], or a file path to an
#'   `.stl` file.
#' @param plane_normal Length-3 numeric vector normal to the cutting plane
#'   (default `c(0, 1, 0)` for the front XZ plane).
#' @param plane_origin Length-3 numeric point on the cutting plane (default
#'   `c(0, 0, 0)`).
#' @param u_axis Optional length-3 numeric vector for the 2D horizontal axis in
#'   the plane. If `NULL`, chosen automatically (e.g., X for front/top planes,
#'   Y for right plane).
#' @param stitch Logical; if `TRUE` (default), stitches matching segment
#'   endpoints into ordered polylines (`loop_id`).
#' @param tol Endpoint matching tolerance in mesh units for stitching (default
#'   `1e-5`).
#'
#' @return A list with:
#'   - `segments`: `data.frame(u1, v1, u2, v2)` of raw intersection segments.
#'   - `polylines`: `data.frame(loop_id, u, v, closed)` of stitched polylines
#'     (or `NULL` if `stitch = FALSE`).
#'   - `basis`: list with `normal`, `u_axis`, `v_axis`, `origin`.
#' @export
slice_stl <- function(
    stl,
    plane_normal = c(0, 1, 0),
    plane_origin = c(0, 0, 0),
    u_axis = NULL,
    stitch = TRUE,
    tol = 1e-5) {
  if (is.character(stl) && length(stl) == 1L) {
    stl <- read_stl(stl)
  }
  if (!inherits(stl, "stl_mesh")) {
    stop("`stl` must be an 'stl_mesh' object or a path to an STL file.")
  }

  n_vec <- as.numeric(plane_normal)
  n_norm <- sqrt(sum(n_vec^2))
  if (length(n_vec) != 3L || n_norm == 0) {
    stop("`plane_normal` must be a non-zero length-3 numeric vector.")
  }
  n_hat <- n_vec / n_norm
  p0 <- as.numeric(plane_origin)
  if (length(p0) != 3L) {
    stop("`plane_origin` must be a length-3 numeric vector.")
  }

  # Build orthonormal 2D basis (u_hat, v_hat) in the plane
  if (is.null(u_axis)) {
    # Prefer X axis unless parallel to normal, else Y
    cand <- if (abs(sum(c(1, 0, 0) * n_hat)) < 0.9) c(1, 0, 0) else c(0, 1, 0)
  } else {
    cand <- as.numeric(u_axis)
  }
  u_vec <- cand - sum(cand * n_hat) * n_hat
  u_norm <- sqrt(sum(u_vec^2))
  if (u_norm == 0) {
    stop("`u_axis` cannot be parallel to `plane_normal`.")
  }
  u_hat <- u_vec / u_norm
  # Right-handed cross product: v_hat = n_hat x u_hat (so for n=(0,1,0), u=(1,0,0) -> v=(0,0,-1);
  # for standard CAD front view with X right and Z up, orient v_hat along +Z when possible)
  v_hat <- c(
    n_hat[2L] * u_hat[3L] - n_hat[3L] * u_hat[2L],
    n_hat[3L] * u_hat[1L] - n_hat[1L] * u_hat[3L],
    n_hat[1L] * u_hat[2L] - n_hat[2L] * u_hat[1L]
  )
  # Ensure +Z points upward when v_hat has a Z component
  if (v_hat[3L] < -1e-12) {
    v_hat <- -v_hat
  }

  v1 <- stl$v1
  v2 <- stl$v2
  v3 <- stl$v3

  # Signed distances to plane
  d1 <- (v1[, 1L] - p0[1L]) * n_hat[1L] + (v1[, 2L] - p0[2L]) * n_hat[2L] + (v1[, 3L] - p0[3L]) * n_hat[3L]
  d2 <- (v2[, 1L] - p0[1L]) * n_hat[1L] + (v2[, 2L] - p0[2L]) * n_hat[2L] + (v2[, 3L] - p0[3L]) * n_hat[3L]
  d3 <- (v3[, 1L] - p0[1L]) * n_hat[1L] + (v3[, 2L] - p0[2L]) * n_hat[2L] + (v3[, 3L] - p0[3L]) * n_hat[3L]

  # Nudge exact-zero vertices slightly to avoid degenerate edge cases
  eps <- 1e-12 * max(1.0, max(abs(stl$bbox)))
  d1[abs(d1) < eps] <- eps
  d2[abs(d2) < eps] <- eps
  d3[abs(d3) < eps] <- eps

  s1 <- d1 > 0
  s2 <- d2 > 0
  s3 <- d3 > 0
  straddle <- !((s1 & s2 & s3) | (!s1 & !s2 & !s3))

  if (!any(straddle)) {
    empty_seg <- data.frame(u1 = numeric(0L), v1 = numeric(0L), u2 = numeric(0L), v2 = numeric(0L))
    empty_poly <- if (stitch) {
      data.frame(loop_id = integer(0L), u = numeric(0L), v = numeric(0L), closed = logical(0L))
    } else {
      NULL
    }
    return(list(
      segments = empty_seg,
      polylines = empty_poly,
      basis = list(normal = n_hat, u_axis = u_hat, v_axis = v_hat, origin = p0)
    ))
  }

  idx <- which(straddle)
  v1s <- v1[idx, , drop = FALSE]
  v2s <- v2[idx, , drop = FALSE]
  v3s <- v3[idx, , drop = FALSE]
  d1s <- d1[idx]
  d2s <- d2[idx]
  d3s <- d3[idx]
  s1s <- s1[idx]
  s2s <- s2[idx]
  s3s <- s3[idx]

  # Identify the lone vertex (different sign from the other two) for each triangle
  lone1 <- (s1s != s2s) & (s1s != s3s)
  lone2 <- (s2s != s1s) & (s2s != s3s)
  lone3 <- !(lone1 | lone2)

  n_seg <- length(idx)
  va <- matrix(0.0, nrow = n_seg, ncol = 3L)
  vb <- matrix(0.0, nrow = n_seg, ncol = 3L)
  vc <- matrix(0.0, nrow = n_seg, ncol = 3L)
  da <- numeric(n_seg)
  db <- numeric(n_seg)
  dc <- numeric(n_seg)

  if (any(lone1)) {
    va[lone1, ] <- v1s[lone1, , drop = FALSE]; vb[lone1, ] <- v2s[lone1, , drop = FALSE]; vc[lone1, ] <- v3s[lone1, , drop = FALSE]
    da[lone1] <- d1s[lone1]; db[lone1] <- d2s[lone1]; dc[lone1] <- d3s[lone1]
  }
  if (any(lone2)) {
    va[lone2, ] <- v2s[lone2, , drop = FALSE]; vb[lone2, ] <- v1s[lone2, , drop = FALSE]; vc[lone2, ] <- v3s[lone2, , drop = FALSE]
    da[lone2] <- d2s[lone2]; db[lone2] <- d1s[lone2]; dc[lone2] <- d3s[lone2]
  }
  if (any(lone3)) {
    va[lone3, ] <- v3s[lone3, , drop = FALSE]; vb[lone3, ] <- v1s[lone3, , drop = FALSE]; vc[lone3, ] <- v2s[lone3, , drop = FALSE]
    da[lone3] <- d3s[lone3]; db[lone3] <- d1s[lone3]; dc[lone3] <- d2s[lone3]
  }

  t_ab <- da / (da - db)
  t_ac <- da / (da - dc)

  p_ab <- va + t_ab * (vb - va)
  p_ac <- va + t_ac * (vc - va)

  # Project onto (u_hat, v_hat)
  rel_ab <- sweep(p_ab, 2L, p0, "-")
  rel_ac <- sweep(p_ac, 2L, p0, "-")

  seg_df <- data.frame(
    u1 = as.numeric(rel_ab %*% u_hat),
    v1 = as.numeric(rel_ab %*% v_hat),
    u2 = as.numeric(rel_ac %*% u_hat),
    v2 = as.numeric(rel_ac %*% v_hat)
  )

  # Drop zero-length segments
  seg_len <- sqrt((seg_df$u2 - seg_df$u1)^2 + (seg_df$v2 - seg_df$v1)^2)
  seg_df <- seg_df[seg_len > tol, , drop = FALSE]

  poly_df <- if (isTRUE(stitch)) stitch_segments(seg_df, tol = tol) else NULL

  list(
    segments = seg_df,
    polylines = poly_df,
    basis = list(normal = n_hat, u_axis = u_hat, v_axis = v_hat, origin = p0)
  )
}

# Stitch unordered 2D line segments into ordered polylines / closed loops
stitch_segments <- function(seg_df, tol = 1e-5) {
  n <- nrow(seg_df)
  if (n == 0L) {
    return(data.frame(loop_id = integer(0L), u = numeric(0L), v = numeric(0L), closed = logical(0L)))
  }

  u1 <- seg_df$u1; v1 <- seg_df$v1
  u2 <- seg_df$u2; v2 <- seg_df$v2
  used <- logical(n)

  # Spatial hash key for fast endpoint lookup
  inv_tol <- 1.0 / (2.0 * tol)
  key_of <- function(u, v) paste0(round(u * inv_tol), "_", round(v * inv_tol))

  # Map vertex cell -> incident segment indices
  adj <- new.env(hash = TRUE, parent = emptyenv())
  add_adj <- function(k, idx) {
    cur <- adj[[k]]
    adj[[k]] <- c(cur, idx)
  }
  k1 <- key_of(u1, v1)
  k2 <- key_of(u2, v2)
  for (i in seq_len(n)) {
    add_adj(k1[i], i)
    add_adj(k2[i], i)
  }

  find_next <- function(cu, cv) {
    # Check exact cell and 8-connected neighbors to handle rounding boundaries
    ix <- round(cu * inv_tol)
    iy <- round(cv * inv_tol)
    best_idx <- 0L
    best_dist <- tol
    best_flip <- FALSE

    for (dx in -1:1) {
      for (dy in -1:1) {
        k <- paste0(ix + dx, "_", iy + dy)
        cands <- adj[[k]]
        if (is.null(cands)) next
        for (j in cands) {
          if (used[j]) next
          d_start <- sqrt((u1[j] - cu)^2 + (v1[j] - cv)^2)
          if (d_start <= best_dist) {
            best_dist <- d_start
            best_idx <- j
            best_flip <- FALSE
          }
          d_end <- sqrt((u2[j] - cu)^2 + (v2[j] - cv)^2)
          if (d_end <= best_dist) {
            best_dist <- d_end
            best_idx <- j
            best_flip <- TRUE
          }
        }
      }
    }
    list(idx = best_idx, flip = best_flip)
  }

  loops <- list()
  loop_id <- 0L

  for (start_i in seq_len(n)) {
    if (used[start_i]) next
    used[start_i] <- TRUE
    loop_id <- loop_id + 1L

    pts_u <- c(u1[start_i], u2[start_i])
    pts_v <- c(v1[start_i], v2[start_i])

    # Extend forward from end
    repeat {
      nxt <- find_next(pts_u[length(pts_u)], pts_v[length(pts_v)])
      if (nxt$idx == 0L) break
      used[nxt$idx] <- TRUE
      if (!nxt$flip) {
        pts_u <- c(pts_u, u2[nxt$idx])
        pts_v <- c(pts_v, v2[nxt$idx])
      } else {
        pts_u <- c(pts_u, u1[nxt$idx])
        pts_v <- c(pts_v, v1[nxt$idx])
      }
    }

    # Extend backward from start if not closed
    closed <- sqrt((pts_u[1L] - pts_u[length(pts_u)])^2 + (pts_v[1L] - pts_v[length(pts_v)])^2) <= tol
    if (!closed) {
      repeat {
        prv <- find_next(pts_u[1L], pts_v[1L])
        if (prv$idx == 0L) break
        used[prv$idx] <- TRUE
        if (!prv$flip) {
          pts_u <- c(u2[prv$idx], pts_u)
          pts_v <- c(v2[prv$idx], pts_v)
        } else {
          pts_u <- c(u1[prv$idx], pts_u)
          pts_v <- c(v1[prv$idx], pts_v)
        }
      }
      closed <- sqrt((pts_u[1L] - pts_u[length(pts_u)])^2 + (pts_v[1L] - pts_v[length(pts_v)])^2) <= tol
    }

    loops[[loop_id]] <- data.frame(
      loop_id = loop_id,
      u = pts_u,
      v = pts_v,
      closed = closed
    )
  }

  do.call(rbind, loops)
}
