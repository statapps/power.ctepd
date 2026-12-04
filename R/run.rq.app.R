############################################################################################
# Launch the Shiny calculator for quantile regression sample size and power
# (Gong 2016, Section 3.3). The app lives in inst/shiny/rqss.
############################################################################################
run.rq.app = function(...) {
  if (!requireNamespace("shiny", quietly = TRUE))
    stop("run.rq.app needs the 'shiny' package; install it with install.packages('shiny').")
  app.dir = system.file("shiny", "rqss", package = "power.ctepd")
  if (app.dir == "")
    stop("Could not find the Shiny app; try reinstalling power.ctepd.")
  shiny::runApp(app.dir, ...)
}
