#' Onglet Motifs : recherche IUPAC/regex, résultats et comparaison observé/attendu.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_motifs_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::card(
      bslib::card_header("Paramètres de recherche"),
      bslib::card_body(
        bslib::layout_columns(
          shiny::selectInput(
            ns("preset"), "Préréglage", choices = c("Personnalisé" = "", PRESET_MOTIFS),
            selected = ""
          ),
          shiny::textInput(ns("motif"), "Motif(s) (séparés par des virgules, max 10)",
                           value = "GAATTC"),
          col_widths = c(4, 8)
        ),
        bslib::layout_columns(
          shiny::radioButtons(
            ns("mode"), "Mode",
            choices = c("IUPAC (codes ambigus)" = "iupac", "Expression régulière" = "regex"),
            selected = "iupac", inline = TRUE
          ),
          shiny::sliderInput(ns("mismatch"), "Mésappariements maximum",
                             min = 0L, max = 3L, value = 0L, step = 1L),
          shiny::checkboxGroupInput(
            ns("strands"), "Brins", choices = c("Brin +" = "+", "Brin -" = "-"),
            selected = c("+", "-"), inline = TRUE
          ),
          col_widths = c(5, 4, 3)
        ),
        shiny::actionButton(ns("search"), "Chercher", class = "btn-primary"),
        shiny::helpText("Le mode regex ne recherche que le brin + et est limité à 10 Mpb.")
      )
    ),
    bslib::layout_columns(
      bslib::value_box("Occurrences", shiny::uiOutput(ns("kpi_obs")), theme = "primary"),
      bslib::value_box("Attendu", shiny::uiOutput(ns("kpi_exp")), theme = "info"),
      bslib::value_box("Observé / attendu", shiny::uiOutput(ns("kpi_ratio")), theme = "warning"),
      col_widths = c(4, 4, 4)
    ),
    bslib::card(
      bslib::card_title("Positions des occurrences"),
      bslib::card_body(shinycssloaders::withSpinner(
        plotly::plotlyOutput(ns("positions"), height = "300px")
      ))
    ),
    bslib::card(
      bslib::card_title("Densité par fenêtres"),
      bslib::card_body(shinycssloaders::withSpinner(
        plotly::plotlyOutput(ns("density"), height = "280px")
      ))
    ),
    section_repliable(
      "Table des occurrences",
      DT::DTOutput(ns("table")),
      ouvert = TRUE
    )
  )
}

#' Serveur du module Motifs.
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param settings_r Reactive des paramètres globaux.
#' @param demo_r Reactive incrémentée après chaque chargement réussi (optionnel).
#' @return Liste de reactives `table` et `plot` destinées à l'export.
mod_motifs_server <- function(id, dna_r, settings_r, demo_r = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    shiny::observeEvent(input$preset, {
      if (nzchar(input$preset)) {
        shiny::updateTextInput(session, "motif", value = input$preset)
      }
    })

    resultats_val <- shiny::reactiveVal(NULL)
    resultats_pour <- shiny::reactiveVal(NULL)
    demande <- shiny::reactiveVal(0L)

    # Invalidation seulement si la séquence a réellement changé (le sélecteur
    # d'enregistrement réévalue dna_r() à l'identique). Priorité haute pour
    # passer avant les calculs du même cycle.
    shiny::observeEvent(dna_r(), {
      dna <- dna_r()
      if (!is.null(resultats_pour()) && identical(resultats_pour(), dna)) return()
      resultats_val(NULL)
      resultats_pour(NULL)
    }, ignoreNULL = FALSE, priority = 100L)

    shiny::observeEvent(input$search, {
      demande(demande() + 1L)
    }, ignoreNULL = TRUE)

    if (!is.null(demo_r)) {
      shiny::observeEvent(demo_r(), {
        if (demo_r() > 0L) demande(demande() + 1L)
      }, ignoreInit = TRUE)
    }

    vide <- function() list(df = .motif_vide(), observed = 0L, expected = NA_real_)

    shiny::observeEvent(demande(), {
      dna <- dna_r()
      shiny::req(dna)
      resultats_pour(dna)
      resultats_val(tryCatch({
        motifs <- parse_motifs(input$motif)
        if (length(motifs) == 0L) stop("Saisissez au moins un motif.", call. = FALSE)
        mode <- input$mode
        both <- mode == "iupac" && "+" %in% input$strands && "-" %in% input$strands
        only_minus <- mode == "iupac" && identical(input$strands, "-")
        if (only_minus) {
          shiny::showNotification("Recherche sur le brin - uniquement.", type = "message")
        }
        df <- find_motif(
          dna, motifs, mode = mode,
          max_mismatch = if (mode == "iupac") as.integer(input$mismatch) else 0L,
          both_strands = both || only_minus
        )
        # En mode IUPAC sur un seul brin, retirer les hits du brin non demandé.
        if (mode == "iupac" && !both && !only_minus) {
          df <- df[df$strand %in% input$strands, , drop = FALSE]
        }
        attendu <- sum(vapply(motifs, function(m) {
          expected_hits(dna, m, both_strands = both)[[1L]]
        }, numeric(1)))
        list(df = df, observed = nrow(df), expected = attendu)
      }, error = function(e) {
        shiny::showNotification(conditionMessage(e), type = "error", duration = 8)
        vide()
      }))
    }, ignoreInit = TRUE)

    resultats_r <- shiny::reactive(resultats_val() %||% vide())

    plots_r <- shiny::reactive({
      dna <- dna_r()
      if (is.null(dna)) return(NULL)
      res <- resultats_r()
      df <- decimate_for_plot(res$df, 5000L)
      list(
        positions = plot_motif_positions(df, length(dna)),
        density = plot_motif_density(res$df, length(dna))
      )
    })

    valeur <- function(expr) {
      shiny::renderUI({
        shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
        shiny::tags$span(expr())
      })
    }
    output$kpi_obs <- valeur(function() format(resultats_r()$observed, big.mark = " "))
    output$kpi_exp <- valeur(function() {
      x <- resultats_r()$expected
      if (is.na(x)) "—" else sprintf("%.1f", x)
    })
    output$kpi_ratio <- valeur(function() {
      x <- resultats_r()$expected
      if (is.na(x) || x <= 0) "—" else sprintf("%.2f", resultats_r()$observed / x)
    })

    output$positions <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      plotly_ready(plots_r()$positions, n_points = nrow(resultats_r()$df))
    })
    output$density <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      plotly_ready(plots_r()$density, n_points = 50L)
    })
    output$table <- DT::renderDT({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      DT::datatable(resultats_r()$df, rownames = FALSE,
                    options = list(pageLength = 10, scrollX = TRUE))
    }, server = TRUE)

    list(
      table = shiny::reactive({ if (is.null(dna_r())) NULL else resultats_r()$df }),
      plot = shiny::reactive({ if (is.null(dna_r())) NULL else plots_r() })
    )
  })
}
