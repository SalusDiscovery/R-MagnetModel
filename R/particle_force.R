#' Create a Paramagnetic Particle Specification (Cytiva SeraSil-Mag 400 nm)
#'
#' Constructs a particle specification for a spherical paramagnetic /
#' superparamagnetic bead, defaulting to parameters representative of a 400 nm
#' Cytiva SeraSil-Mag silica-coated iron-oxide bead.
#'
#' @param diameter Particle diameter in meters (default `400e-9`, i.e. 400 nm).
#' @param Ms Volumetric saturation magnetization in A/m (default `4e4` A/m,
#'   representative of ~25--30% iron-oxide silica beads with density ~1.9 g/cm^3).
#' @param chi0 Initial dimensionless SI volume magnetic susceptibility in the
#'   low-field linear regime (default `0.5`).
#' @param regime Magnetization model: `"frohlich_kennelly"` (smooth transition
#'   from linear to saturated, default), `"saturated"` (constant dipole
#'   magnitude \eqn{M_s V_p}), or `"linear"` (unsaturated \eqn{\chi_0 B / \mu_0}).
#'
#' @return An object of class `"paramagnetic_particle"`.
#' @export
#'
#' @examples
#' bead <- particle_serasil_400()
particle_serasil_400 <- function(
    diameter = 400e-9,
    Ms = 4e4,
    chi0 = 0.5,
    regime = c("frohlich_kennelly", "saturated", "linear")) {
  regime <- match.arg(regime)

  if (!is.numeric(diameter) || length(diameter) != 1L || diameter <= 0) {
    stop("`diameter` must be a single positive number (in meters).")
  }
  if (!is.numeric(Ms) || length(Ms) != 1L || Ms <= 0) {
    stop("`Ms` must be a single positive number (in A/m).")
  }
  if (!is.numeric(chi0) || length(chi0) != 1L || chi0 <= 0) {
    stop("`chi0` must be a single positive number (dimensionless SI).")
  }

  radius <- diameter / 2.0
  volume <- (4.0 / 3.0) * pi * radius^3

  structure(
    list(
      diameter = as.numeric(diameter),
      radius = radius,
      volume = volume,
      Ms = as.numeric(Ms),
      chi0 = as.numeric(chi0),
      regime = regime
    ),
    class = "paramagnetic_particle"
  )
}

#' Magnetophoretic Pull Force on a Paramagnetic Particle
#'
#' Computes the magnetophoretic force \eqn{\mathbf{F} = (F_r, F_z)} and pull
#' strength \eqn{|\mathbf{F}|} on a paramagnetic particle at cylindrical
#' coordinates `(r, z)` in the field of an axially magnetized cylinder.
#'
#' Because the induced dipole \eqn{\mathbf{m}} aligns with \eqn{\mathbf{B}} and
#' \eqn{\nabla \times \mathbf{B} = \mathbf{0}} outside the magnet,
#' \eqn{(\hat{\mathbf{b}} \cdot \nabla)\mathbf{B} = \nabla |\mathbf{B}|}, so
#' \eqn{\mathbf{F}(r, z) = m(|\mathbf{B}|) \, \nabla |\mathbf{B}|}.
#'
#' @param r Radial coordinate(s) in meters.
#' @param z Axial coordinate(s) in meters.
#' @param magnet A `"cylindrical_magnet"` object from [magnet_n52()].
#' @param particle A `"paramagnetic_particle"` object from [particle_serasil_400()].
#' @param step Optional finite-difference step passed to [b_grad_cylinder()].
#'
#' @return A `data.frame` containing the field and gradient columns from
#'   [b_grad_cylinder()] plus:
#'   - `m_dipole`: induced dipole moment magnitude (A*m^2)
#'   - `Fr`, `Fz`: radial and axial force components (N)
#'   - `Fmag`: pull force magnitude (N)
#'   - `Fmag_pN`: pull force magnitude in piconewtons (pN)
#'   - `dir_r`, `dir_z`: unit vector of pull direction
#' @export
#'
#' @examples
#' mag <- magnet_n52(radius = 0.003, length = 0.006)
#' bead <- particle_serasil_400()
#' particle_force(r = c(0, 0.002), z = c(0.005, 0.005), magnet = mag, particle = bead)
particle_force <- function(
    r,
    z,
    magnet = magnet_n52(),
    particle = particle_serasil_400(),
    step = NULL) {
  if (!inherits(particle, "paramagnetic_particle")) {
    stop("`particle` must be a 'paramagnetic_particle' object.")
  }

  grad_df <- b_grad_cylinder(r = r, z = z, magnet = magnet, step = step)
  if (nrow(grad_df) == 0L) {
    grad_df$m_dipole <- numeric(0L)
    grad_df$Fr <- numeric(0L)
    grad_df$Fz <- numeric(0L)
    grad_df$Fmag <- numeric(0L)
    grad_df$Fmag_pN <- numeric(0L)
    grad_df$dir_r <- numeric(0L)
    grad_df$dir_z <- numeric(0L)
    return(grad_df)
  }

  mu0 <- 4.0 * pi * 1e-7
  Bmag <- grad_df$Bmag
  Vp <- particle$volume

  m_dipole <- switch(
    particle$regime,
    saturated = rep(particle$Ms * Vp, length(Bmag)),
    linear = (particle$chi0 * Vp / mu0) * Bmag,
    frohlich_kennelly = {
      B0 <- mu0 * particle$Ms / particle$chi0
      (particle$Ms * Vp) * (Bmag / (Bmag + B0))
    }
  )

  Fr <- m_dipole * grad_df$dBmag_dr
  Fz <- m_dipole * grad_df$dBmag_dz
  Fmag <- sqrt(Fr^2 + Fz^2)

  # Unit pull direction vector (NA where grad_Bmag is 0 or NA)
  nonzero <- is.finite(grad_df$grad_Bmag) & (grad_df$grad_Bmag > 0)
  dir_r <- rep(NA_real_, length(Fmag))
  dir_z <- rep(NA_real_, length(Fmag))
  dir_r[nonzero] <- grad_df$dBmag_dr[nonzero] / grad_df$grad_Bmag[nonzero]
  dir_z[nonzero] <- grad_df$dBmag_dz[nonzero] / grad_df$grad_Bmag[nonzero]

  grad_df$m_dipole <- m_dipole
  grad_df$Fr <- Fr
  grad_df$Fz <- Fz
  grad_df$Fmag <- Fmag
  grad_df$Fmag_pN <- Fmag * 1e12
  grad_df$dir_r <- dir_r
  grad_df$dir_z <- dir_z

  grad_df
}
