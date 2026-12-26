#' Serveur de SeqScope : unique source de vérité `dna_r` partagée avec les modules.
#'
#' @param input,output,session Arguments standards d'un serveur Shiny.
#' @return Aucun objet retourné (effet de bord Shiny).
#' @examples
#' \dontrun{shiny::shinyApp(app_ui(), app_server)}
app_server <- function(input, output, session) {
  # État partagé pour le tableau de bord de l'onglet Données : les modules
  # publient leurs résultats sans jamais recalculer ceux des autres onglets.
  dashboard <- shiny::reactiveValues(
    composition = NULL,
    gc_plot = NULL,
    gc = NA_real_,
    n_orfs = 0L,
    n_sites = 0L
  )

  # Déclencheur d'analyses automatiques : incrémenté après chaque chargement
  # réussi (fichier, texte collé, exemple ou bouton « Démo SARS-CoV-2 »).
  # Les onglets ORFs, Restriction et Motifs lancent alors leurs calculs.
  demo_r <- shiny::reactiveVal(0L)

  upload <- mod_upload_server(
    "upload", dashboard = dashboard,
    on_demo = function() demo_r(demo_r() + 1L)
  )
  dna_r <- upload$dna
  settings_r <- upload$settings

  composition <- mod_composition_server("composition", dna_r, settings_r, dashboard = dashboard)
  translation <- mod_translation_server("translation", dna_r, settings_r)
  orf <- mod_orf_server("orf", dna_r, settings_r, dashboard = dashboard, demo_r = demo_r)
  restriction <- mod_restriction_server("restriction", dna_r, settings_r,
                                        dashboard = dashboard, demo_r = demo_r)
  motifs <- mod_motifs_server("motifs", dna_r, settings_r, demo_r = demo_r)

  mod_export_server(
    "export", dna_r, settings_r,
    results = list(
      composition = composition, translation = translation, orf = orf,
      restriction = restriction, motifs = motifs
    ),
    record_id = upload$record_id
  )
  mod_about_server("about", dna_r, settings_r)

  invisible(NULL)
}
