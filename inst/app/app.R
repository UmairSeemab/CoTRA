# Start from the application directory, including installed writable copies.
source("global.R", local = .GlobalEnv)
source("ui.R", local = TRUE)
source("server.R", local = TRUE)
shiny::shinyApp(ui = ui, server = server)
