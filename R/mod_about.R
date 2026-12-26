#' Onglet À propos : version, méthodes, limites, références et sessionInfo().
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_about_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::card(
      bslib::card_title("SeqScope"),
      bslib::card_body(
        shiny::tags$p(
          shiny::tags$strong("SeqScope"), " ", shiny::textOutput(ns("version"), inline = TRUE),
          "— analyseur de séquences ADN (R/Shiny, Biostrings, seqinr)."
        ),
        shiny::tags$p(
          "Import FASTA, composition et GC %, transcription / traduction sur 6 cadres, ",
          "détection d'ORFs, digestion par enzymes de restriction, motifs IUPAC ou regex, ",
          "export CSV / FASTA / PNG et rapport HTML."
        )
      )
    ),
    bslib::card(
      bslib::card_title("Méthodes"),
      bslib::card_body(
        shiny::tags$ul(
          shiny::tags$li(shiny::tags$strong("ORFs : "),
                         "recherche vectorisée des codons d'initiation et de stop sur les 6 cadres ",
                         "(Views + findInterval), coordonnées 1-based sur le brin direct ; ",
                         "un ORF par codon stop sauf mode imbriqué."),
          shiny::tags$li(shiny::tags$strong("Restriction : "),
                         "correspondance des sites IUPAC (matchPattern, fixed = \"subject\") sur ",
                         "les deux brins, coupures ramenées au brin direct, fragments recalculés ",
                         "en linéaire ou circulaire."),
          shiny::tags$li(shiny::tags$strong("GC % : "),
                         "(G + C) / (A + C + G + T) × 100 ; les bases ambiguës (N, IUPAC) sont exclues."),
          shiny::tags$li(shiny::tags$strong("GC skew : "),
                         "(G − C) / (G + C) par fenêtre, cumulé le long du génome."),
          shiny::tags$li(shiny::tags$strong("Motifs : "),
                         "codes IUPAC avec mésappariements (matchPattern), expressions régulières ",
                         "avec lookahead pour les occurrences chevauchantes."),
          shiny::tags$li(shiny::tags$strong("Usage des codons : "),
                         "seqinr::uco (RSCU), seqinr::GC1/GC2/GC3, seqinr::pmw et AAstat.")
        )
      )
    ),
    bslib::card(
      bslib::card_title("Limites connues"),
      bslib::card_body(
        shiny::tags$ul(
          shiny::tags$li("Les ORFs qui franchissent l'origine d'une séquence circulaire ne sont pas détectés."),
          shiny::tags$li("La recherche d'ORFs ne modélise pas le décalage ribosomique ni l'épissage."),
          shiny::tags$li("La digestion est une approximation : aucun effet de méthylation, ",
                         "de concentration ou de température n'est pris en compte."),
          shiny::tags$li("La traduction tronque le codon incomplet final ; les codes ambigus deviennent X."),
          shiny::tags$li("Le rapport HTML nécessite Pandoc.")
        )
      )
    ),
    bslib::card(
      bslib::card_title("Références"),
      bslib::card_body(
        shiny::tags$ul(
          shiny::tags$li("NCBI GenBank / RefSeq : NC_045512.2, NC_000913.3, NC_001422.1, NC_001416.1, L09137.2."),
          shiny::tags$li("Pages, H. et al. (2014). Biostrings. R package, Bioconductor."),
          shiny::tags$li("Charif, D. & Lobry, J.R. (2007). SeqinR 1.0-2. In Structural Approaches to Sequence Evolution."),
          shiny::tags$li("Chang, W. et al. (2021). shiny. R package."),
          shiny::tags$li("Sievert, C. (2020). Interactive Web-Based Data Visualization with R, plotly, and shiny."),
          shiny::tags$li("Xie, Y. et al. (2018). DT : A Wrapper of the JavaScript Library DataTables.")
        )
      )
    ),
    bslib::card(
      bslib::card_title("Environnement (sessionInfo)"),
      bslib::card_body(shiny::verbatimTextOutput(ns("session_info")))
    )
  )
}

#' Serveur du module À propos.
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param settings_r Reactive des paramètres globaux.
#' @return Liste de reactives `table` et `plot` (toujours `NULL`).
mod_about_server <- function(id, dna_r, settings_r) {
  shiny::moduleServer(id, function(input, output, session) {
    output$version <- shiny::renderText({
      version <- tryCatch(as.character(utils::packageVersion("SeqScope")),
                          error = function(e) "1.0.0")
      paste0("version ", version)
    })
    output$session_info <- shiny::renderText({
      paste(utils::capture.output(utils::sessionInfo()), collapse = "\n")
    })
    list(table = shiny::reactive(NULL), plot = shiny::reactive(NULL))
  })
}
