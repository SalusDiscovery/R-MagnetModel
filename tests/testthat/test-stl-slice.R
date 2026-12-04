test_that("read_stl and slice_stl extract exact cross-section of a binary STL box", {
  # Build a minimal binary STL of an axis-aligned box [-2, 2] x [-3, 3] x [-4, 4]
  # 8 corners, 12 triangles
  write_box_stl <- function(path, xmin, xmax, ymin, ymax, zmin, zmax) {
    v <- list(
      c(xmin, ymin, zmin), c(xmax, ymin, zmin), c(xmax, ymax, zmin), c(xmin, ymax, zmin),
      c(xmin, ymin, zmax), c(xmax, ymin, zmax), c(xmax, ymax, zmax), c(xmin, ymax, zmax)
    )
    tris <- list(
      c(1, 3, 2), c(1, 4, 3), # zmin
      c(5, 6, 7), c(5, 7, 8), # zmax
      c(1, 2, 6), c(1, 6, 5), # ymin
      c(4, 7, 3), c(4, 8, 7), # ymax
      c(1, 5, 8), c(1, 8, 4), # xmin
      c(2, 3, 7), c(2, 7, 6)  # xmax
    )
    con <- file(path, "wb")
    on.exit(close(con), add = TRUE)
    writeBin(raw(80L), con)
    writeBin(as.integer(length(tris)), con, size = 4L, endian = "little")
    for (tr in tris) {
      writeBin(as.numeric(c(0, 0, 0)), con, size = 4L, endian = "little")
      for (vi in tr) {
        writeBin(as.numeric(v[[vi]]), con, size = 4L, endian = "little")
      }
      writeBin(raw(2L), con)
    }
  }

  stl_path <- tempfile(fileext = ".stl")
  on.exit(unlink(stl_path), add = TRUE)
  write_box_stl(stl_path, -2, 2, -3, 3, -4, 4)

  mesh <- read_stl(stl_path)
  expect_s3_class(mesh, "stl_mesh")
  expect_equal(mesh$n_tri, 12L)

  # Slice on Front plane (y = 0): should yield a single closed [-2, 2] x [-4, 4] rectangle
  sl <- slice_stl(mesh, plane_normal = c(0, 1, 0), plane_origin = c(0, 0, 0))
  expect_equal(nrow(sl$segments), 8L)
  expect_equal(length(unique(sl$polylines$loop_id)), 1L)
  expect_true(all(sl$polylines$closed))
  expect_equal(range(sl$polylines$u), c(-2, 2), tolerance = 1e-6)
  expect_equal(range(sl$polylines$v), c(-4, 4), tolerance = 1e-6)
})

test_that("multiple STLs preserve assembly origin and plot_pull_field renders list and z_top", {
  write_box_stl <- function(path, xmin, xmax, ymin, ymax, zmin, zmax) {
    v <- list(
      c(xmin, ymin, zmin), c(xmax, ymin, zmin), c(xmax, ymax, zmin), c(xmin, ymax, zmin),
      c(xmin, ymin, zmax), c(xmax, ymin, zmax), c(xmax, ymax, zmax), c(xmin, ymax, zmax)
    )
    tris <- list(
      c(1, 3, 2), c(1, 4, 3),
      c(5, 6, 7), c(5, 7, 8),
      c(1, 2, 6), c(1, 6, 5),
      c(4, 7, 3), c(4, 8, 7),
      c(1, 5, 8), c(1, 8, 4),
      c(2, 3, 7), c(2, 7, 6)
    )
    con <- file(path, "wb")
    on.exit(close(con), add = TRUE)
    writeBin(raw(80L), con)
    writeBin(as.integer(length(tris)), con, size = 4L, endian = "little")
    for (tr in tris) {
      writeBin(as.numeric(c(0, 0, 0)), con, size = 4L, endian = "little")
      for (vi in tr) {
        writeBin(as.numeric(v[[vi]]), con, size = 4L, endian = "little")
      }
      writeBin(raw(2L), con)
    }
  }

  p1 <- tempfile(fileext = ".stl")
  p2 <- tempfile(fileext = ".stl")
  on.exit(unlink(c(p1, p2)), add = TRUE)

  write_box_stl(p1, -2, 2, -3, 3, 0, 4)
  write_box_stl(p2, 5, 8, -3, 3, 2, 6)

  sl1 <- slice_stl(p1, plane_normal = c(0, 1, 0), plane_origin = c(0, 0, 0))
  sl2 <- slice_stl(p2, plane_normal = c(0, 1, 0), plane_origin = c(0, 0, 0))

  # Assembly coordinates preserved relative to (0, 0, 0)
  expect_equal(range(sl1$polylines$u), c(-2, 2), tolerance = 1e-6)
  expect_equal(range(sl1$polylines$v), c(0, 4), tolerance = 1e-6)
  expect_equal(range(sl2$polylines$u), c(5, 8), tolerance = 1e-6)
  expect_equal(range(sl2$polylines$v), c(2, 6), tolerance = 1e-6)

  mag <- magnet_n52(radius = 0.003, length = 0.006, z_top = -0.001)
  bead <- particle_serasil_400()
  p <- plot_pull_field(
    magnet = mag,
    particle = bead,
    r_lim = c(-0.012, 0.012),
    z_lim = c(-0.012, 0.012),
    grid_n = 25L,
    cad_slice = list(part_a = sl1, part_b = sl2)
  )
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  # Layer order: magnet rect (1), CAD parts in list order (2, 3), then contours & streamlines
  layer_classes <- unname(vapply(p$layers, function(l) class(l$geom)[1L], character(1L)))
  expect_equal(layer_classes[1:3], c("GeomRect", "GeomPolygon", "GeomPolygon"))
  expect_true(all(layer_classes[-(1:3)] %in% c("GeomContour", "GeomPath")))
  mag_layer <- built$data[[1L]]
  expect_equal(mag_layer$ymax, -1, tolerance = 1e-6)
  expect_equal(mag_layer$ymin, -7, tolerance = 1e-6)
})

test_that("export_pull_dxf writes a valid DXF block with magnet, contours, and streamlines", {
  dxf_path <- tempfile(fileext = ".dxf")
  on.exit(unlink(dxf_path), add = TRUE)

  mag <- magnet_n52(radius = 0.003, length = 0.006, z_top = 0)
  bead <- particle_serasil_400()
  export_pull_dxf(
    path = dxf_path,
    magnet = mag,
    particle = bead,
    r_lim = c(-0.012, 0.012),
    z_lim = c(-0.012, 0.012),
    grid_n = 30L,
    n_contours = 8L
  )

  expect_true(file.exists(dxf_path))
  txt <- paste(readLines(dxf_path), collapse = "\n")
  expect_match(txt, "AC1009")
  expect_match(txt, "BLOCK\n8\n0\n2\nMAGNET_PULL_FIELD")
  expect_match(txt, "ENDBLK")
  expect_match(txt, "INSERT\n8\n0\n2\nMAGNET_PULL_FIELD")
  expect_match(txt, "LINE\n8\nMAGNET")
  expect_match(txt, "LINE\n8\nCONTOURS")
  expect_match(txt, "LINE\n8\nSTREAMLINES")
  expect_match(txt, "EOF$")
})
