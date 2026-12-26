#' Onglet Export : téléchargement des tables, séquences, images et rapport.
#'
#' Chaque bouton consomme les `list(table = reactive, plot = reactive)` déjà
#' calculés par les autres modules : rien n'est recalculé inutilement.

#' Interface de l'onglet Export.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_export_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::card(
      bslib::card_title("Options d'export"),
      bslib::card_body(
        shiny::checkboxInput(ns("excel_fr"),
                             "CSV compatible Excel français (séparateur ;)", value = FALSE),
        shiny::helpText(
          "Les fichiers portent le nom <identifiant>_<analyse>_<AAAAMMJJ>.<ext>. ",
          "Seules les analyses déjà lancées dans les autres onglets peuvent être exportées."
        )
      )
    ),
    bslib::layout_columns(
      bslib::card(
        bslib::card_title("Tables (CSV)"),
        bslib::card_body(shiny::uiOutput(ns("csv_buttons")))
      ),
      bslib::card(
        bslib::card_title("Séquences (FASTA)"),
        bslib::card_body(shiny::uiOutput(ns("fasta_buttons")))
      ),
      col_widths = c(6, 6)
    ),
    bslib::layout_columns(
      bslib::card(
        bslib::card_title("Images (PNG, 300 dpi)"),
        bslib::card_body(shiny::uiOutput(ns("png_buttons")))
      ),
      bslib::card(
        bslib::card_title("Rapport"),
        bslib::card_body(
          shiny::downloadButton(ns("report"), "Télécharger le rapport HTML", class = "btn-outline-primary"),
          shiny::helpText("Rapport HTML complet (résumé, tables et graphiques principaux).")
        )
      ),
      col_widths = c(7, 5)
    )
  )
}

# Renvoie la valeur d'une expression sans laisser remonter les erreurs
# (données absentes ou analyse non lancée).
.valeur_ou_nulle <- function(expr) {
  tryCatch(expr, error = function(e) NULL)
}

#' Serveur de l'onglet Export.
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param settings_r Reactive des paramètres globaux.
#' @param results Liste nommée des retours des modules (`composition`,
#'   `translation`, `orf`, `restriction`, `motifs`).
#' @param record_id Reactive renvoyant l'identifiant de l'enregistrement courant.
#' @return Liste de reactives `table` et `plot` (toujours `NULL`).
mod_export_server <- function(id, dna_r, settings_r, results = list(),
                              record_id = shiny::reactive("sequence")) {
  shiny::moduleServer(id, function(input, output, session) {
    id_sequence <- function() {
      .valeur_ou_nulle(record_id()) %||% "sequence"
    }
    table_de <- function(module, champ = NULL) {
      res <- results[[module]]
      if (is.null(res) || is.null(res$table)) return(NULL)
      valeur <- .valeur_ou_nulle(res$table())
      if (is.null(valeur)) return(NULL)
      if (is.null(champ)) valeur else valeur[[champ]]
    }
    plot_de <- function(module, champ = NULL) {
      res <- results[[module]]
      if (is.null(res) || is.null(res$plot)) return(NULL)
      valeur <- .valeur_ou_nulle(res$plot())
      if (is.null(valeur)) return(NULL)
      if (is.null(champ)) valeur else valeur[[champ]]
    }

    # Spécifications des exports : identifiant Shiny, libellé, groupe,
    # extension et fonction renvoyant la donnée courante.
    specs <- list(
      list(id = "csv_composition", groupe = "csv", libelle = "Composition en bases",
           analyse = "composition", ext = "csv",
           donnee = function() table_de("composition", "composition")),
      list(id = "csv_gc", groupe = "csv", libelle = "Fenêtres GC",
           analyse = "gc_windows", ext = "csv",
           donnee = function() table_de("composition", "gc")),
      list(id = "csv_skew", groupe = "csv", libelle = "GC skew",
           analyse = "gc_skew", ext = "csv",
           donnee = function() table_de("composition", "skew")),
      list(id = "csv_orf", groupe = "csv", libelle = "ORFs",
           analyse = "orfs", ext = "csv",
           donnee = function() table_de("orf")),
      list(id = "csv_usage", groupe = "csv", libelle = "Usage des codons",
           analyse = "codons", ext = "csv",
           donnee = function() {
             res <- results$orf
             if (is.null(res) || is.null(res$codons) || is.null(res$codons$table)) return(NULL)
             valeur <- .valeur_ou_nulle(res$codons$table())
             if (is.null(valeur)) NULL else valeur$usage
           }),
      list(id = "csv_sites", groupe = "csv", libelle = "Sites de restriction",
           analyse = "sites", ext = "csv",
           donnee = function() table_de("restriction", "sites")),
      list(id = "csv_fragments", groupe = "csv", libelle = "Fragments de digestion",
           analyse = "fragments", ext = "csv",
           donnee = function() table_de("restriction", "fragments")),
      list(id = "csv_enzymes", groupe = "csv", libelle = "Résumé par enzyme",
           analyse = "enzymes", ext = "csv",
           donnee = function() table_de("restriction", "summary")),
      list(id = "csv_motifs", groupe = "csv", libelle = "Motifs trouvés",
           analyse = "motifs", ext = "csv",
           donnee = function() table_de("motifs")),

      list(id = "fasta_prot", groupe = "fasta", libelle = "Protéines des ORFs",
           analyse = "orf_proteines", ext = "fasta",
           donnee = function() {
             orfs <- table_de("orf")
             if (is.null(orfs) || nrow(orfs) == 0L) NULL else orf_to_fasta(orfs, dna_r(), "protein")
           }),
      list(id = "fasta_nt", groupe = "fasta", libelle = "Nucléotides des ORFs",
           analyse = "orf_nucleotides", ext = "fasta",
           donnee = function() {
             orfs <- table_de("orf")
             if (is.null(orfs) || nrow(orfs) == 0L) NULL else orf_to_fasta(orfs, dna_r(), "nucleotide")
           }),
      list(id = "fasta_frames", groupe = "fasta", libelle = "Six cadres de lecture (région)",
           analyse = "six_cadres", ext = "fasta",
           donnee = function() table_de("translation", "frames")),
      list(id = "fasta_rna", groupe = "fasta", libelle = "ARN de la région",
           analyse = "arn", ext = "fasta",
           donnee = function() table_de("translation", "rna")),

      list(id = "png_composition", groupe = "png", libelle = "Composition en bases",
           analyse = "composition", ext = "png",
           donnee = function() plot_de("composition", "composition")),
      list(id = "png_gc", groupe = "png", libelle = "GC % en fenêtres",
           analyse = "gc", ext = "png",
           donnee = function() plot_de("composition", "gc")),
      list(id = "png_skew", groupe = "png", libelle = "GC skew",
           analyse = "skew", ext = "png",
           donnee = function() plot_de("composition", "skew")),
      list(id = "png_orf_map", groupe = "png", libelle = "Carte des ORFs",
           analyse = "carte_orfs", ext = "png",
           donnee = function() plot_de("orf", "map")),
      list(id = "png_gel", groupe = "png", libelle = "Gel virtuel",
           analyse = "gel", ext = "png",
           donnee = function() plot_de("restriction", "gel")),
      list(id = "png_sites", groupe = "png", libelle = "Carte des sites",
           analyse = "carte_sites", ext = "png",
           donnee = function() plot_de("restriction", "map")),
      list(id = "png_motifs", groupe = "png", libelle = "Positions des motifs",
           analyse = "motifs", ext = "png",
           donnee = function() plot_de("motifs", "positions"))
    )

    output$csv_buttons <- shiny::renderUI({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      specs_csv <- Filter(function(s) identical(s$groupe, "csv"), specs)
      shiny::tagList(lapply(specs_csv, function(s) {
        shiny::div(class = "mb-2",
                   shiny::downloadButton(session$ns(s$id), s$libelle,
                                         class = "btn-sm btn-outline-primary"))
      }))
    })
    output$fasta_buttons <- shiny::renderUI({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      specs_fasta <- Filter(function(s) identical(s$groupe, "fasta"), specs)
      shiny::tagList(lapply(specs_fasta, function(s) {
        shiny::div(class = "mb-2",
                   shiny::downloadButton(session$ns(s$id), s$libelle,
                                         class = "btn-sm btn-outline-primary"))
      }))
    })
    output$png_buttons <- shiny::renderUI({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      specs_png <- Filter(function(s) identical(s$groupe, "png"), specs)
      shiny::tagList(lapply(specs_png, function(s) {
        shiny::div(class = "mb-2",
                   shiny::downloadButton(session$ns(s$id), s$libelle,
                                         class = "btn-sm btn-outline-primary"))
      }))
    })

    # Un downloadHandler par export : lit la donnée au clic, jamais avant.
    for (spec in specs) {
      local({
        s <- spec
        output[[s$id]] <- shiny::downloadHandler(
          filename = function() export_filename(id_sequence(), s$analyse, s$ext),
          content = function(file) {
            donnee <- .valeur_ou_nulle(s$donnee())
            if (is.null(donnee) || (is.data.frame(donnee) && nrow(donnee) == 0L) ||
                length(donnee) == 0L) {
              shiny::showNotification(
                "Rien à exporter : lancez d'abord cette analyse dans son onglet.",
                type = "warning", duration = 6
              )
              shiny::req(FALSE)
            }
            if (identical(s$ext, "csv")) {
              write_table_csv(donnee, file, excel_fr = isTRUE(input$excel_fr))
            } else if (identical(s$ext, "fasta")) {
              write_fasta_export(donnee, file)
            } else {
              save_plot_png(donnee, file)
            }
          }
        )
      })
    }

    output$report <- shiny::downloadHandler(
      filename = function() export_filename(id_sequence(), "rapport", "html"),
      content = function(file) {
        dna <- .valeur_ou_nulle(dna_r())
        if (is.null(dna)) {
          shiny::showNotification("Chargez une séquence FASTA pour générer le rapport.",
                                  type = "warning", duration = 6)
          shiny::req(FALSE)
        }
        params <- list(
          id = id_sequence(),
          longueur = length(dna),
          gc_pct = gc_content(dna),
          tables = list(
            composition = table_de("composition", "composition"),
            orfs = table_de("orf"),
            sites = table_de("restriction", "sites"),
            motifs = table_de("motifs")
          ),
          plots = list(
            composition = plot_de("composition", "composition"),
            gc = plot_de("composition", "gc"),
            orf_map = plot_de("orf", "map")
          )
        )
        tryCatch(
          render_report(params, output_file = file),
          error = function(e) {
            shiny::showNotification(conditionMessage(e), type = "error", duration = 8)
            shiny::req(FALSE)
          }
        )
      }
    )

    list(table = shiny::reactive(NULL), plot = shiny::reactive(NULL))
  })
}
