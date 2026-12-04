#' Bulirsch's Generalized Complete Elliptic Integral
#'
#' Computes Bulirsch's generalized complete elliptic integral
#' \eqn{\mathrm{cel}(k_c, p, c, s)} using the arithmetic-geometric mean (AGM)
#' algorithm (Bulirsch, 1969; Derby & Olbert, 2010). All arguments are
#' vectorized via standard R recycling.
#'
#' @param kc Complementary modulus \eqn{k_c = \sqrt{1 - k^2}}. Must be non-zero.
#' @param p Parameter \eqn{p}.
#' @param c Numerator coefficient for \eqn{\cos^2\theta}.
#' @param s Numerator coefficient for \eqn{\sin^2\theta}.
#' @param tol Convergence tolerance (default `1e-15`).
#'
#' @return Numeric vector of integral values.
#' @export
#'
#' @examples
#' # Complete elliptic integral of the first kind K(k) = cel(sqrt(1-k^2), 1, 1, 1)
#' bulirsch_cel(sqrt(1 - 0.5^2), 1, 1, 1)
bulirsch_cel <- function(kc, p, c, s, tol = 1e-15) {
  n <- max(length(kc), length(p), length(c), length(s))
  if (n == 0L) return(numeric(0L))

  kc <- rep_len(as.numeric(kc), n)
  p <- rep_len(as.numeric(p), n)
  c <- rep_len(as.numeric(c), n)
  s <- rep_len(as.numeric(s), n)

  out <- rep(NA_real_, n)
  valid <- is.finite(kc) & is.finite(p) & is.finite(c) & is.finite(s) & (kc != 0)
  if (!any(valid)) return(out)

  kc_v <- abs(kc[valid])
  p_v <- p[valid]
  c_v <- c[valid]
  s_v <- s[valid]

  e <- kc_v
  m <- rep(1.0, length(kc_v))

  # Initialize g, f, q depending on sign of p
  pos <- p_v > 0
  p_eff <- p_v
  s_eff <- s_v
  c_eff <- c_v

  if (any(pos)) {
    sp <- sqrt(p_v[pos])
    p_eff[pos] <- sp
    s_eff[pos] <- s_v[pos] / sp
  }

  neg <- !pos
  if (any(neg)) {
    f <- kc_v[neg]^2
    q <- 1.0 - f
    g <- 1.0 - p_v[neg]
    f <- f - p_v[neg]
    q <- q * (s_v[neg] - c_v[neg] * p_v[neg])
    p_eff[neg] <- sqrt(f / g)
    c_eff[neg] <- (c_v[neg] - s_v[neg]) / g
    s_eff[neg] <- -q / (g^2 * p_eff[neg]) + c_eff[neg] * p_eff[neg]
  }

  # AGM iteration
  for (iter in seq_len(100L)) {
    f <- c_eff
    c_eff <- c_eff + s_eff / p_eff
    g <- e / p_eff
    s_eff <- 2.0 * (s_eff + f * g)
    p_eff <- g + p_eff
    g <- m
    m <- kc_v + m

    if (all(abs(g - kc_v) <= g * tol)) {
      break
    }

    kc_v <- 2.0 * sqrt(e)
    e <- kc_v * m
  }

  out[valid] <- (pi / 2.0) * (s_eff + c_eff * m) / (m * (m + p_eff))
  out
}
