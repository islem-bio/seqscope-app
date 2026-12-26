#' Onglet Composition : contrôles et graphiques GC / skew.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_composition_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::layout_columns(
      bslib::card(
        bslib::card_header("Composition en bases"),
        bslib::card_body(
          class = "p-0",
          shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("base_plot"), height = "320px")
          )
        )
      ),
      bslib::card(
        bslib::card_header("GC % en fenêtre glissante"),
        bslib::card_body(
          class = "p-0",
          shiny::div(
            class = "px-3 pt-2 pb-0 d-flex align-items-center justify-content-between flex-wrap gap-2",
            shiny::checkboxInput(ns("show_global"),
                                 "Afficher le GC % global (ligne pointillée)",
                                 value = TRUE),
            shiny::span(class = "text-muted small",
                        shiny::textOutput(ns("fenetre_info"), inline = TRUE))
          ),
          shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("gc_plot"), height = "320px")
          )
        )
      ),
      col_widths = c(4, 8)
    ),
    bslib::card(
      bslib::card_header("GC skew"),
      bslib::card_body(
        bslib::layout_columns(
          shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("skew_plot"), height = "320px")
          ),
          shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("skew_local_plot"), height = "320px")
          ),
          col_widths = c(7, 5)
        )
      )
    )
  )
}

#' Serveur du module Composition.
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param settings_r Reactive des paramètres globaux.
#' @param dashboard ReactiveValues partagé pour le tableau de bord (optionnel).
#' @return Liste de reactives `table` et `plot` destinées à l'export.
mod_composition_server <- function(id, dna_r, settings_r, dashboard = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    # Fenêtre automatique : environ 2 % de la séquence (plus lisse et lisible
    # qu'un réglage manuel), recalculée à chaque changement de séquence.
    fenetre_r <- shiny::reactive({
      dna <- dna_r()
      shiny::req(dna)
      min(as.integer(suggest_window(length(dna))), as.integer(length(dna)))
    })

    output$fenetre_info <- shiny::renderText({
      shiny::req(dna_r())
      paste0("Fenêtre : ", format(fenetre_r(), big.mark = " "), " pb")
    })

    tables_r <- shiny::reactive({
      dna <- dna_r()
      shiny::req(dna)
      list(
        composition = base_composition(dna),
        gc = gc_windows(dna, fenetre_r()),
        skew = gc_skew(dna, fenetre_r())
      )
    })

    plots_r <- shiny::reactive({
      tables <- tables_r()
      global <- gc_content(dna_r())
      list(
        composition = plot_base_composition(tables$composition),
        gc = plot_gc_windows(tables$gc, if (isTRUE(input$show_global)) global else NULL),
        skew = plot_gc_skew(tables$skew),
        skew_local = plot_gc_skew_local(tables$skew)
      )
    })

    shiny::observe({
      if (is.null(dashboard) || is.null(dna_r())) return(invisible(NULL))
      dashboard$composition <- tables_r()$composition
      dashboard$gc_plot <- plots_r()$gc
      dashboard$gc <- gc_content(dna_r())
    })

    output$base_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      plotly_ready(plots_r()$composition, n_points = 5L)
    })
    output$gc_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      p <- plots_r()$gc
      plotly_ready(p, n_points = nrow(tables_r()$gc))
    })
    output$skew_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      plotly_ready(plots_r()$skew, n_points = nrow(tables_r()$skew))
    })
    output$skew_local_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      plotly_ready(plots_r()$skew_local, n_points = nrow(tables_r()$skew))
    })

    list(
      table = shiny::reactive({ if (is.null(dna_r())) NULL else tables_r() }),
      plot = shiny::reactive({ if (is.null(dna_r())) NULL else plots_r() })
    )
  })
}
