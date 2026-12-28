#' Launch CoTRA
#'
#' Starts the CoTRA Shiny application from an installed package.
#'
#' @param app_dir Optional new directory for a writable app copy. If NULL, CoTRA creates a temporary writable copy.
#' @param install_missing Logical. Install missing R package dependencies before launch.
#' @param ask Logical. Ask before installing missing packages in interactive sessions.
#' @param launch.browser Passed to shiny::runApp().
#' @export
runCoTRA <- function(app_dir = NULL,
                     install_missing = TRUE,
                     ask = interactive(),
                     launch.browser = TRUE) {
  if (install_missing) {
    tryCatch(
      install_cotra_dependencies(ask = ask),
      error = function(e) {
        stop(
          paste0(
            "CoTRA dependency setup failed before the app could start.\n\n",
            conditionMessage(e),
            "\n\nYou can retry directly with:\n",
            "  CoTRA::install_cotra_dependencies(ask = FALSE)\n\n",
            "Container installation is recommended when native system-library ",
            "compilation is not desired."
          ),
          call. = FALSE
        )
      }
    )
  } else {
    deps <- check_cotra_dependencies(quiet = TRUE)
    if (length(deps$missing) > 0L) {
      stop(
        "Missing or unloadable CoTRA dependencies: ",
        paste(deps$missing, collapse = ", "),
        "\nRun CoTRA::install_cotra_dependencies(ask = FALSE) first.",
        call. = FALSE
      )
    }
  }

  pkg_app <- system.file("app", package = "CoTRA", mustWork = TRUE)

  if (is.null(app_dir)) app_dir <- tempfile("CoTRA_app_")
  if (file.exists(app_dir) || !dir.create(app_dir, recursive = TRUE)) {
    stop("Provide a new, unused app_dir. Existing directories are preserved.")
  }
  app_dir <- normalizePath(app_dir, mustWork = TRUE)
  paths <- list.files(pkg_app, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  if (!length(paths) || !all(file.copy(paths, app_dir, recursive = TRUE))) {
    stop("Could not copy the installed application.")
  }
  shiny::runApp(app_dir, launch.browser = launch.browser)
}
