#' Launch the Survival Sample Size Shiny App
#'
#' @description
#' Opens an interactive Shiny application for sample size calculation
#' in clinical trials with survival endpoints, implementing lrstat
#' (Lu 2021) and powerSurvEpi (Freedman 1982).
#'
#' @return No return value. Launches the Shiny app in the browser.
#' @export
#' @examples
#' if (interactive()) {
#'   run_app()
#' }
run_app <- function() {
  pkgs <- c("bslib", "lrstat", "powerSurvEpi", "DT", "ggplot2", "plotly")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "The following packages are required but not installed: ",
      paste(missing, collapse = ", "),
      ".\nInstall them with: install.packages(c(",
      paste0('"', missing, '"', collapse = ", "), "))",
      call. = FALSE
    )
  }
  appDir <- system.file("shiny", package = "survSampleSize")
  if (appDir == "") {
    stop("Could not find shiny app directory. Try re-installing the package.",
         call. = FALSE)
  }
  shiny::runApp(appDir, display.mode = "normal")
}
