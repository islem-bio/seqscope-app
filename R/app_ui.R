#' Interface utilisateur de SeqScope (navigation, thème, barre latérale).
#'
#' @return Objet d'interface Shiny (`bslib::page_navbar`).
#' @examples
#' \dontrun{app_ui()}
app_ui <- function() {
  theme <- bslib::bs_theme(version = 5, bootswatch = "flatly")
  css <- "www/custom.css"
  if (file.exists(css)) {
    theme <- bslib::bs_add_rules(theme, paste(readLines(css, warn = FALSE), collapse = "\n"))
  }

  bslib::page_navbar(
    title = "SeqScope — Analyseur de séquences ADN",
    theme = theme,
    # Sans remplissage : les cartes gardent leur hauteur naturelle au lieu
    # d'être étirées sur toute la fenêtre (espacements homogènes).
    fillable = FALSE,
    sidebar = bslib::sidebar(
      title = "Séquence",
      mod_upload_sidebar_ui("upload"),
      width = 300
    ),
    bslib::nav_panel("Données", mod_upload_ui("upload")),
    bslib::nav_panel("Composition", mod_composition_ui("composition")),
    bslib::nav_panel("Transcription/Traduction", mod_translation_ui("translation")),
    bslib::nav_panel("ORFs", mod_orf_ui("orf")),
    bslib::nav_panel("Restriction", mod_restriction_ui("restriction")),
    bslib::nav_panel("Motifs", mod_motifs_ui("motifs")),
    bslib::nav_panel("Export", mod_export_ui("export")),
    bslib::nav_panel("À propos", mod_about_ui("about"))
  )
}
