#' Sous-onglet « Usage des codons » (bonus seqinr) intégré à l'onglet ORFs.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_codons_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::card(
      bslib::card_title("Séquences codantes analysées"),
      bslib::card_body(
        shiny::sliderInput(ns("min_aa"), "Longueur minimale des ORFs (aa)",
                           min = 0L, max = 500L, value = 100L, step = 10L),
        shiny::helpText(
          "Les statistiques (RSCU, GC1-3) portent sur tous les ORFs du tableau ORFs ",
          "dont la longueur dépasse ce seuil, dans le sens de lecture."
        )
      )
    ),
    bslib::layout_columns(
      bslib::value_box("CDS analysées", shiny::uiOutput(ns("kpi_cds")), theme = "primary"),
      bslib::value_box("Codons comptés", shiny::uiOutput(ns("kpi_codons")), theme = "success"),
      bslib::value_box("GC3 %", shiny::uiOutput(ns("kpi_gc3")), theme = "warning"),
      col_widths = c(4, 4, 4)
    ),
    bslib::layout_columns(
      bslib::card(
        bslib::card_title("Usage relatif des codons (RSCU)"),
        bslib::card_body(shinycssloaders::withSpinner(
          plotly::plotlyOutput(ns("rscu_plot"), height = "320px")
        ))
      ),
      bslib::card(
        bslib::card_title("GC par position du codon"),
        bslib::card_body(shinycssloaders::withSpinner(
          plotly::plotlyOutput(ns("gc_plot"), height = "320px")
        ))
      ),
      col_widths = c(7, 5)
    ),
    section_repliable(
      "Table de l'usage des codons",
      DT::DTOutput(ns("usage_table")),
      ouvert = TRUE
    ),
    section_repliable(
      "Propriétés de la protéine sélectionnée",
      shiny::selectInput(ns("protein"), "ORF", choices = character(0)),
      shiny::verbatimTextOutput(ns("protein_info")),
      ouvert = TRUE
    )
  )
}

#' Serveur du sous-onglet « Usage des codons ».
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param orfs_r Reactive renvoyant la table `orf_df` courante.
#' @param settings_r Reactive des paramètres globaux.
#' @return Liste de reactives `table` et `plot` destinées à l'export.
mod_codons_server <- function(id, dna_r, orfs_r, settings_r) {
  shiny::moduleServer(id, function(input, output, session) {
    cds_r <- shiny::reactive({
      dna <- dna_r()
      shiny::req(dna)
      orf_cds(orfs_r(), dna, min_aa = as.integer(input$min_aa))
    })

    usage_r <- shiny::reactive(codon_usage(cds_r()))
    gc_r <- shiny::reactive(gc_by_codon_position(cds_r()))

    shiny::observeEvent(list(orfs_r(), input$min_aa), {
      orfs <- orfs_r()
      ids <- if (is.null(orfs)) character(0) else
        orfs$orf_id[orfs$length_aa >= as.integer(input$min_aa)]
      selection <- if (length(ids) == 0L) "" else ids[1L]
      shiny::updateSelectInput(session, "protein", choices = ids, selected = selection)
    })

    protein_r <- shiny::reactive({
      orfs <- orfs_r()
      shiny::req(orfs, nrow(orfs) > 0L)
      idx <- match(input$protein, orfs$orf_id)
      if (length(idx) == 0L || is.na(idx)) idx <- 1L
      idx
    })

    proprietes_r <- shiny::reactive({
      orfs <- orfs_r()
      shiny::req(orfs, nrow(orfs) > 0L)
      protein_properties(orfs$protein[protein_r()])
    })

    plots_r <- shiny::reactive(list(
      rscu = plot_rscu(usage_r()),
      gc = plot_gc_codon(gc_r())
    ))

    valeur <- function(expr) {
      shiny::renderUI({
        shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche d'ORFs"))
        shiny::tags$span(expr())
      })
    }
    output$kpi_cds <- valeur(function() length(cds_r()))
    output$kpi_codons <- valeur(function() sum(usage_r()$eff))
    output$kpi_gc3 <- valeur(function() {
      gc <- gc_r()
      if (all(is.na(gc$gc_pct))) "—" else sprintf("%.2f %%", gc$gc_pct[gc$position == "GC3"])
    })

    output$rscu_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche d'ORFs"))
      plotly_ready(plots_r()$rscu, n_points = nrow(usage_r()))
    })
    output$gc_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche d'ORFs"))
      plotly_ready(plots_r()$gc, n_points = 3L)
    })

    output$usage_table <- DT::renderDT({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche d'ORFs"))
      DT::datatable(usage_r(), rownames = FALSE,
                    options = list(pageLength = 10, scrollX = TRUE))
    }, server = TRUE)

    output$protein_info <- shiny::renderText({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche d'ORFs"))
      orfs <- orfs_r()
      shiny::req(orfs, nrow(orfs) > 0L)
      prop <- proprietes_r()
      orf <- orfs[protein_r(), ]
      paste0(
        orf$orf_id, " | ", orf$frame_label, " | ", orf$start, "-", orf$end, " pb | ",
        orf$length_aa, " aa\n",
        "Masse moléculaire : ", if (is.na(prop$mw_da)) "—" else
          paste0(format(round(prop$mw_da, 1), big.mark = " ", decimal.mark = ","), " Da"),
        " | pI : ", if (is.na(prop$pI)) "—" else sprintf("%.2f", prop$pI), "\n",
        "Composition (aa : n) : ",
        if (nrow(prop$composition) == 0L) "—" else
          paste(paste0(prop$composition$aa, ":", prop$composition$count), collapse = "  ")
      )
    })

    list(
      table = shiny::reactive({
        if (is.null(dna_r())) NULL else list(usage = usage_r(), gc = gc_r())
      }),
      plot = shiny::reactive({ if (is.null(dna_r())) NULL else plots_r() })
    )
  })
}
