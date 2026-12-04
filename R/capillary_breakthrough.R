#' Estimate Water-Oil Interfacial Tension with Surfactant
#'
#' Computes an approximate aqueous-oil interfacial tension (in mN/m) for
#' hexadecane (25 deg C) or molten paraffin wax (68 deg C) as a function of
#' surfactant type (`"none"`, `"tween20"`, `"triton_x100"`, or `"sarkosyl"`)
#' and bulk concentration in `% w/v`.
#'
#' Below the critical micelle concentration (CMC), tension follows a
#' Szyszkowski-type logarithmic adsorption curve between the surfactant-free
#' baseline \eqn{\gamma_0} and the plateau \eqn{\gamma_{\mathrm{cmc}}}; at or
#' above the CMC it plateaus at \eqn{\gamma_{\mathrm{cmc}}}.
#'
#' @param oil Oil phase: `"hexadecane_25C"` or `"paraffin_68C"`.
#' @param surfactant Surfactant: `"none"`, `"tween20"`, `"triton_x100"`,
#'   `"tergitol"`, or `"sarkosyl"`.
#' @param conc_pct Surfactant concentration in `% w/v` (default `0`).
#' @param bsa_pct Background BSA protein concentration in `% w/v` (default `0`).
#'   Lowers the aqueous baseline tension via BSA monolayer adsorption and
#'   cooperatively sequesters anionic Sarkosyl (`alpha = 0.5 g/g`).
#'
#' @return Numeric scalar interfacial tension in `mN/m`.
#' @export
interfacial_tension_water_oil <- function(
    oil = c("hexadecane_25C", "paraffin_68C"),
    surfactant = c("none", "tween20", "triton_x100", "tergitol", "sarkosyl"),
    conc_pct = 0.0,
    bsa_pct = 0.0) {
  oil <- match.arg(oil)
  surfactant <- match.arg(surfactant)
  if (!is.numeric(conc_pct) || length(conc_pct) != 1L || !is.finite(conc_pct) || conc_pct < 0) {
    stop("`conc_pct` must be a single non-negative number (% w/v).")
  }
  if (!is.numeric(bsa_pct) || length(bsa_pct) != 1L || !is.finite(bsa_pct) || bsa_pct < 0) {
    stop("`bsa_pct` must be a single non-negative number (% w/v).")
  }

  gamma0 <- if (oil == "hexadecane_25C") 53.0 else 47.0

  # Background BSA interfacial tension (monolayer saturation ~0.25% w/v)
  gamma_base <- if (bsa_pct == 0) {
    gamma0
  } else {
    bsa_sat <- 0.25
    bsa_gamma_sat <- if (oil == "hexadecane_25C") 14.0 else 12.5
    bsa_k <- 50.0
    if (bsa_pct >= bsa_sat) {
      bsa_gamma_sat
    } else {
      frac_b <- log1p((bsa_k / bsa_sat) * bsa_pct) / log1p(bsa_k)
      gamma0 - (gamma0 - bsa_gamma_sat) * frac_b
    }
  }

  if (surfactant == "none" || conc_pct == 0) {
    return(gamma_base)
  }

  # Representative literature CMC (% w/v), plateau interfacial tension (mN/m),
  # dimensionless Szyszkowski affinity k_cmc = K_ads * CMC, and BSA binding
  # capacity alpha (g surfactant / g BSA) for water / alkane interfaces
  params <- switch(
    surfactant,
    tween20 = list(
      cmc_pct = 0.008,
      gamma_cmc = if (oil == "hexadecane_25C") 12.0 else 10.5,
      k_cmc = 1000.0,
      alpha_bsa = 0.0
    ),
    triton_x100 = list(
      cmc_pct = 0.017,
      gamma_cmc = if (oil == "hexadecane_25C") 4.2 else 3.7,
      k_cmc = 650.0,
      alpha_bsa = 0.0
    ),
    tergitol = list(
      cmc_pct = 0.0056,
      gamma_cmc = if (oil == "hexadecane_25C") 4.0 else 3.5,
      k_cmc = 700.0,
      alpha_bsa = 0.0
    ),
    sarkosyl = list(
      cmc_pct = 0.40,
      gamma_cmc = if (oil == "hexadecane_25C") 10.0 else 8.8,
      k_cmc = 30.0,
      alpha_bsa = 0.5
    )
  )

  c_free <- max(0.0, conc_pct - params$alpha_bsa * bsa_pct)
  if (c_free == 0) {
    return(gamma_base)
  }
  if (c_free >= params$cmc_pct) {
    return(min(gamma_base, params$gamma_cmc))
  }

  k <- params$k_cmc / params$cmc_pct
  frac <- log1p(k * c_free) / log1p(params$k_cmc)
  gamma_surf <- gamma0 - (gamma0 - params$gamma_cmc) * frac
  min(gamma_base, gamma_surf)
}

#' Estimate Bead Packet Capillary Breakthrough Table
#'
#' Uses the Young-Laplace hemispherical breakthrough threshold
#' \eqn{F_{\mathrm{cap,max}} = \pi D_{\mathrm{pore}} \gamma} and a
#' single-iteration centroid-shift adjustment
#' \eqn{\Delta z_{\mathrm{avg}} = R_{\mathrm{pore}}(1 - r_0^{1/3})} to estimate
#' the number of paramagnetic beads, packed packet volume, and ratio to a
#' sphere of diameter \eqn{D_{\mathrm{pore}}}.
#'
#' @param pore_diameter_mm Circular pore diameter in mm (default `0.5`).
#' @param bead_diameter_nm Paramagnetic particle diameter in nm (default `400`).
#' @param base_force_pN Numeric vector of base per-bead pull forces in pN at
#'   the flat interface (default `c(0.20, 0.10, 0.05, 0.02)`).
#' @param surfactant Surfactant type to compare against the surfactant-free
#'   aqueous baseline: `"tween20"`, `"triton_x100"`, `"tergitol"`, `"sarkosyl"`,
#'   or `"none"`.
#' @param conc_pct Surfactant concentration in `% w/v` (default `0.1`).
#' @param bsa_pct Background BSA protein concentration in `% w/v` (default `0`).
#' @param packing_fraction Assumed bead packing fraction (default `0.60`).
#' @param boost_per_0_1mm Multiplicative pull-force factor per `0.1` mm advance
#'   toward the magnet (default `1.12`).
#'
#' @return A `data.frame` summarizing breakthrough estimates across oil phases,
#'   aqueous surfactant conditions, and base bead forces.
#' @export
estimate_breakthrough_table <- function(
    pore_diameter_mm = 0.5,
    bead_diameter_nm = 400,
    base_force_pN = c(0.20, 0.10, 0.05, 0.02),
    surfactant = c("tween20", "triton_x100", "tergitol", "sarkosyl", "none"),
    conc_pct = 0.1,
    bsa_pct = 0.0,
    packing_fraction = 0.60,
    boost_per_0_1mm = 1.12) {
  surfactant <- match.arg(surfactant)
  if (!is.numeric(pore_diameter_mm) || length(pore_diameter_mm) != 1L || pore_diameter_mm <= 0) {
    stop("`pore_diameter_mm` must be a single positive number.")
  }
  if (!is.numeric(bead_diameter_nm) || length(bead_diameter_nm) != 1L || bead_diameter_nm <= 0) {
    stop("`bead_diameter_nm` must be a single positive number.")
  }
  if (!is.numeric(base_force_pN) || length(base_force_pN) == 0L || any(!is.finite(base_force_pN) | base_force_pN <= 0)) {
    stop("`base_force_pN` must contain positive finite numbers.")
  }

  D_pore_m <- pore_diameter_mm * 1e-3
  R_pore_mm <- pore_diameter_mm / 2.0
  V_sphere_nL <- (1.0 / 6.0) * pi * (pore_diameter_mm^3) # 1 mm^3 == 1 uL? No: 1 mm^3 = 1e-6 L = 1e3 nL!
  # Convert mm^3 to nL: 1 mm^3 = 1e-9 m^3 = 1e-6 L = 1000 nL
  V_sphere_nL <- V_sphere_nL * 1000.0

  d_bead_mm <- bead_diameter_nm * 1e-6
  V_bead_nL <- (1.0 / 6.0) * pi * (d_bead_mm^3) * 1000.0
  V_packed_per_bead_nL <- V_bead_nL / packing_fraction

  base_label <- if (bsa_pct > 0) sprintf("Water + %g%% BSA", bsa_pct) else "Pure Water"
  surf_name <- switch(
    surfactant,
    tween20 = sprintf("%g%% Tween-20", conc_pct),
    triton_x100 = sprintf("%g%% Triton X-100", conc_pct),
    tergitol = sprintf("%g%% Tergitol (15-S-9)", conc_pct),
    sarkosyl = sprintf("%g%% Sarkosyl", conc_pct),
    none = base_label
  )
  surf_label <- if (surfactant != "none" && bsa_pct > 0) {
    sprintf("%s + %g%% BSA", surf_name, bsa_pct)
  } else {
    surf_name
  }

  oils <- c("hexadecane_25C", "paraffin_68C")
  oil_labels <- c(hexadecane_25C = "Hexadecane (25 C)", paraffin_68C = "Paraffin Wax (68 C)")

  aq_conditions <- if (surfactant == "none" || conc_pct == 0) {
    list(list(surf = "none", conc = 0, label = base_label))
  } else {
    list(
      list(surf = "none", conc = 0, label = base_label),
      list(surf = surfactant, conc = conc_pct, label = surf_label)
    )
  }

  rows <- list()
  for (oil in oils) {
    for (aq in aq_conditions) {
      gamma_mN_m <- interfacial_tension_water_oil(
        oil = oil,
        surfactant = aq$surf,
        conc_pct = aq$conc,
        bsa_pct = bsa_pct
      )
      F_cap_N <- pi * D_pore_m * (gamma_mN_m * 1e-3)
      F_cap_uN <- F_cap_N * 1e6

      for (fb_pN in base_force_pN) {
        fb_N <- fb_pN * 1e-12
        N0 <- F_cap_N / fb_N
        V0_nL <- N0 * V_packed_per_bead_nL
        r0 <- V0_nL / V_sphere_nL

        dz_mm <- R_pore_mm * (1.0 - r0^(1.0 / 3.0))
        boost <- boost_per_0_1mm^(dz_mm / 0.1)
        f_eff_pN <- fb_pN * boost

        N1 <- F_cap_N / (f_eff_pN * 1e-12)
        V1_nL <- N1 * V_packed_per_bead_nL
        r1 <- V1_nL / V_sphere_nL

        rows[[length(rows) + 1L]] <- data.frame(
          Oil = oil_labels[[oil]],
          Aqueous = aq$label,
          Gamma_mN_m = gamma_mN_m,
          F_cap_uN = F_cap_uN,
          Base_F_pN = fb_pN,
          Initial_r0 = r0,
          Centroid_dz_mm = dz_mm,
          Boost = boost,
          Eff_F_pN = f_eff_pN,
          Beads_N1 = N1,
          Volume_nL = V1_nL,
          Sphere_Multiple = r1,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  do.call(rbind, rows)
}
