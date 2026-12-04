test_that("bulirsch_cel matches standard complete elliptic integrals K and E", {
  ks <- c(0.1, 0.5, 0.7, 0.95)
  kcs <- sqrt(1 - ks^2)

  # K(k) = cel(kc, 1, 1, 1)
  K_cel <- bulirsch_cel(kcs, 1, 1, 1)
  K_ref <- vapply(ks, function(k) {
    integrate(function(t) 1 / sqrt(1 - k^2 * sin(t)^2), 0, pi / 2, rel.tol = 1e-13)$value
  }, numeric(1))
  expect_equal(K_cel, K_ref, tolerance = 1e-12)

  # E(k) = cel(kc, 1, 1, kc^2)
  E_cel <- bulirsch_cel(kcs, 1, 1, kcs^2)
  E_ref <- vapply(ks, function(k) {
    integrate(function(t) sqrt(1 - k^2 * sin(t)^2), 0, pi / 2, rel.tol = 1e-13)$value
  }, numeric(1))
  expect_equal(E_cel, E_ref, tolerance = 1e-12)
})

test_that("b_field_cylinder matches textbook on-axis formula", {
  mag <- magnet_n52(radius = 0.003, length = 0.006, Br = 1.44, z_center = 0.001)
  z_vals <- c(-0.010, -0.004, 0.001, 0.005, 0.015)
  res <- b_field_cylinder(r = 0, z = z_vals, magnet = mag)

  a <- mag$radius
  b <- mag$length / 2
  zr <- z_vals - mag$z_center
  Bz_exact <- (mag$Br / 2) * (
    (zr + b) / sqrt(a^2 + (zr + b)^2) -
      (zr - b) / sqrt(a^2 + (zr - b)^2)
  )

  expect_equal(res$Br, rep(0, length(z_vals)), tolerance = 1e-15)
  expect_equal(res$Bz, Bz_exact, tolerance = 1e-14)
})

test_that("b_field_cylinder matches direct Biot-Savart surface-current quadrature", {
  mag <- magnet_n52(radius = 0.003, length = 0.006, Br = 1.44)
  pts <- data.frame(
    r = c(0.0015, 0.0045, 0.0030),
    z = c(0.0045, 0.0010, 0.0060)
  )
  res <- b_field_cylinder(pts$r, pts$z, magnet = mag)

  a <- mag$radius
  b <- mag$length / 2
  for (i in seq_len(nrow(pts))) {
    rv <- pts$r[i]
    zv <- pts$z[i]
    bs_Br <- integrate(function(z_p) {
      vapply(z_p, function(zp) {
        integrate(function(phi) {
          D2 <- rv^2 + a^2 - 2 * rv * a * cos(phi) + (zv - zp)^2
          (zv - zp) * cos(phi) / D2^1.5
        }, 0, 2 * pi, rel.tol = 1e-11)$value
      }, numeric(1))
    }, -b, b, rel.tol = 1e-11)$value * (mag$Br * a / (4 * pi))

    bs_Bz <- integrate(function(z_p) {
      vapply(z_p, function(zp) {
        integrate(function(phi) {
          D2 <- rv^2 + a^2 - 2 * rv * a * cos(phi) + (zv - zp)^2
          (a - rv * cos(phi)) / D2^1.5
        }, 0, 2 * pi, rel.tol = 1e-11)$value
      }, numeric(1))
    }, -b, b, rel.tol = 1e-11)$value * (mag$Br * a / (4 * pi))

    expect_equal(res$Br[i], bs_Br, tolerance = 1e-10)
    expect_equal(res$Bz[i], bs_Bz, tolerance = 1e-10)
  }
})

test_that("b_field_cylinder and b_grad_cylinder respect cylindrical symmetry", {
  mag <- magnet_n52(radius = 0.003, length = 0.006)
  pos <- b_grad_cylinder(r = 0.002, z = 0.005, magnet = mag)
  neg <- b_grad_cylinder(r = -0.002, z = 0.005, magnet = mag)

  expect_equal(neg$Br, -pos$Br, tolerance = 1e-14)
  expect_equal(neg$Bz, pos$Bz, tolerance = 1e-14)
  expect_equal(neg$dBmag_dr, -pos$dBmag_dr, tolerance = 1e-10)
  expect_equal(neg$dBmag_dz, pos$dBmag_dz, tolerance = 1e-10)

  # On-axis radial gradient is zero, and axial pull points toward magnet
  ax_above <- b_grad_cylinder(r = 0, z = 0.006, magnet = mag)
  ax_below <- b_grad_cylinder(r = 0, z = -0.006, magnet = mag)
  expect_equal(ax_above$dBmag_dr, 0, tolerance = 1e-12)
  expect_lt(ax_above$dBmag_dz, 0)
  expect_gt(ax_below$dBmag_dz, 0)
})

test_that("particle_force regimes behave consistently at low and high B", {
  mag <- magnet_n52(radius = 0.003, length = 0.006, Br = 1.44)
  p_fk <- particle_serasil_400(regime = "frohlich_kennelly")
  p_sat <- particle_serasil_400(regime = "saturated")
  p_lin <- particle_serasil_400(regime = "linear")

  # Very close to magnet pole (high B >> B0): FK approaches saturated
  f_fk_near <- particle_force(0, 0.0032, magnet = mag, particle = p_fk)
  f_sat_near <- particle_force(0, 0.0032, magnet = mag, particle = p_sat)
  expect_gt(f_fk_near$Fmag / f_sat_near$Fmag, 0.8)
  expect_lt(f_fk_near$Fmag, f_sat_near$Fmag)

  # Far from magnet (low B << B0): FK approaches linear
  f_fk_far <- particle_force(0, 0.050, magnet = mag, particle = p_fk)
  f_lin_far <- particle_force(0, 0.050, magnet = mag, particle = p_lin)
  expect_equal(f_fk_far$Fmag, f_lin_far$Fmag, tolerance = 0.02)
})

test_that("trace_pull_streamline integrates toward the magnet and stays outside", {
  mag <- magnet_n52(radius = 0.003, length = 0.006)
  st <- trace_pull_streamline(r0 = 0.004, z0 = 0.008, magnet = mag)
  expect_gt(nrow(st), 10L)
  # Distance to magnet should decrease overall
  expect_lt(sqrt(tail(st$r, 1)^2 + tail(st$z, 1)^2), sqrt(0.004^2 + 0.008^2))
  # All points must remain outside the magnet
  inside <- (abs(st$r) <= mag$radius) & (abs(st$z) <= mag$length / 2)
  expect_false(any(inside))
})

test_that("magnet_n52 positions cylinder by top-face center z_top", {
  mag <- magnet_n52(radius = 0.003, length = 0.006, z_top = 0.005)
  expect_equal(mag$z_top, 0.005)
  expect_equal(mag$z_center, 0.002)

  mag0 <- magnet_n52(radius = 0.003, length = 0.008, z_top = 0)
  expect_equal(mag0$z_top, 0)
  expect_equal(mag0$z_center, -0.004)

  expect_error(
    magnet_n52(z_center = 0, z_top = 0.003),
    "not both"
  )
})

test_that("parse_length_mm converts fractions and units to millimeters", {
  expect_equal(parse_length_mm("6"), 6)
  expect_equal(parse_length_mm("6.5 mm"), 6.5)
  expect_equal(parse_length_mm("5/16 in"), 7.9375)
  expect_equal(parse_length_mm("1 1/2 in"), 38.1)
  expect_equal(parse_length_mm("1-1/4\""), 31.75)
  expect_equal(parse_length_mm("0.5 cm"), 5)
  expect_equal(parse_length_mm("500 um"), 0.5)
  expect_true(is.na(parse_length_mm("abc")))
  expect_true(is.na(parse_length_mm("1/0 in")))
})

test_that("interfacial_tension_water_oil and estimate_breakthrough_table compute expected values", {
  expect_equal(interfacial_tension_water_oil("hexadecane_25C", "none", 0), 53.0)
  expect_equal(interfacial_tension_water_oil("paraffin_68C", "none", 0), 47.0)
  expect_equal(interfacial_tension_water_oil("hexadecane_25C", "tween20", 0.1), 12.0)
  expect_equal(interfacial_tension_water_oil("paraffin_68C", "triton_x100", 0.1), 3.7)
  expect_equal(interfacial_tension_water_oil("hexadecane_25C", "tergitol", 0.1), 4.0)
  expect_equal(interfacial_tension_water_oil("hexadecane_25C", "none", 0, bsa_pct = 0.5), 14.0)
  expect_lt(interfacial_tension_water_oil("hexadecane_25C", "none", 0, bsa_pct = 0.05), 53.0)
  # Sarkosyl + 0.5% BSA sequesters 0.25% Sarkosyl, so 0.20% Sarkosyl stays at BSA baseline (14.0)
  expect_equal(interfacial_tension_water_oil("hexadecane_25C", "sarkosyl", 0.20, bsa_pct = 0.5), 14.0)
  # Above apparent CMC (0.40 + 0.25 = 0.65%), Sarkosyl reaches 10.0 mN/m
  expect_equal(interfacial_tension_water_oil("hexadecane_25C", "sarkosyl", 0.70, bsa_pct = 0.5), 10.0)
  # Nonionic Tergitol is not sequestered by BSA
  expect_equal(interfacial_tension_water_oil("hexadecane_25C", "tergitol", 0.1, bsa_pct = 0.5), 4.0)
  # Sarkosyl at 0.1% is below its 0.40% CMC so should be between 53 and 10 mN/m
  g_sark <- interfacial_tension_water_oil("hexadecane_25C", "sarkosyl", 0.1)
  expect_gt(g_sark, 10.0)
  expect_lt(g_sark, 53.0)
  # At 5% of CMC, nonionic Tween-20 (higher k_cmc) drops a larger fraction toward gamma_cmc than ionic Sarkosyl
  frac_drop_tw <- (53.0 - interfacial_tension_water_oil("hexadecane_25C", "tween20", 0.05 * 0.008)) / (53.0 - 12.0)
  frac_drop_sk <- (53.0 - interfacial_tension_water_oil("hexadecane_25C", "sarkosyl", 0.05 * 0.40)) / (53.0 - 10.0)
  expect_gt(frac_drop_tw, frac_drop_sk)

  tbl <- estimate_breakthrough_table(
    pore_diameter_mm = 0.5,
    bead_diameter_nm = 400,
    base_force_pN = c(0.10, 0.05),
    surfactant = "tween20",
    conc_pct = 0.1
  )
  expect_equal(nrow(tbl), 8L)
  hex_pure_010 <- tbl[tbl$Oil == "Hexadecane (25 C)" & tbl$Aqueous == "Pure Water" & tbl$Base_F_pN == 0.10, ]
  expect_equal(hex_pure_010$Sphere_Multiple, 0.69, tolerance = 0.02)
  hex_pure_005 <- tbl[tbl$Oil == "Hexadecane (25 C)" & tbl$Aqueous == "Pure Water" & tbl$Base_F_pN == 0.05, ]
  expect_lt(hex_pure_005$Centroid_dz_mm, 0)
})
