# Point d'entrée de l'application SeqScope.

options(shiny.maxRequestSize = 200 * 1024^2)

# Attache Biostrings pour rendre disponibles les génériques S4 (Views, start, end, width, subseq).
suppressPackageStartupMessages(library(Biostrings))

shiny::shinyApp(ui = app_ui(), server = app_server)
