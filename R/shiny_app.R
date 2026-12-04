#' Launch the Interactive Magnet Pull-Field Shiny App
#'
#' devtools::load_all()
#' run_magnet_app()
#'
#' Starts the Shiny application for interactively exploring the pull-strength
#' iso-contours and pull-direction streamlines as a function of cylindrical N52
#' magnet diameter and height.
#'
#' @param ... Additional arguments passed to [shiny::runApp()].
#'
#' @return Invisibly returns the result of [shiny::runApp()].
#' @export
run_magnet_app <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    stop("Package 'shiny' is required to run the app. Install it with install.packages('shiny').")
  }
  app_dir <- system.file("shiny", package = "magnetmodel")
  if (app_dir == "" || !dir.exists(app_dir)) {
    app_dir <- file.path("inst", "shiny")
  }
  if (!dir.exists(app_dir)) {
    stop("Could not locate the Shiny app directory.")
  }
  shiny::runApp(app_dir, ...)
}
