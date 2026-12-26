#' Onglet ORFs : paramètres de recherche, KPIs, carte, tableau et protéine.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_orf_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::navset_tab(
    bslib::nav_panel(
      "ORFs",
      orf_ui_content(ns)
    ),
    bslib::nav_panel(
      "Usage des codons",
      mod_codons_ui(ns("codons"))
    )
  )
}

#' Contenu de l'onglet « ORFs » (recherche, KPIs, carte, tableau, protéine).
#'
#' @param ns Fonction de namespace du module ORFs.
#' @return Interface Shiny.
orf_ui_content <- function(ns) {
  shiny::tagList(
    bslib::card(
      bslib::card_header("Paramètres de recherche"),
      bslib::card_body(
        bslib::layout_columns(
          shiny::selectInput(
            ns("preset"), "Préréglage de longueur",
            choices = c("Bactérie (100 aa)" = "100", "Virus (75 aa)" = "75",
                        "Court (30 aa)" = "30", "Libre" = "libre"),
            selected = "100"
          ),
          shiny::sliderInput(ns("min_aa"), "Longueur minimale (aa)",
                             min = 20L, max = 500L, value = DEFAULT_MIN_ORF_AA),
          col_widths = c(5, 7)
        ),
        bslib::layout_columns(
          shiny::checkboxGroupInput(
            ns("strands"), "Brins",
            choices = c("Brin +" = "+", "Brin -" = "-"),
            selected = c("+", "-"), inline = TRUE
          ),
          shiny::radioButtons(
            ns("start_codons"), "Codons d'initiation",
            choices = c("ATG seul" = "ATG", "ATG + GTG + TTG" = "ATG,GTG,TTG"),
            selected = "ATG", inline = TRUE
          ),
          shiny::checkboxInput(ns("nested"), "Conserver les ORFs imbriqués", value = FALSE),
          shiny::checkboxInput(ns("partial"), "Inclure les ORFs partiels (sans stop)", value = FALSE),
          col_widths = c(4, 4, 2, 2)
        ),
        shiny::actionButton(ns("search"), "Rechercher les ORFs", class = "btn-primary"),
        shiny::helpText("Cliquez sur un ORF de la carte pour afficher sa protéine. Les ORFs qui franchissent l'origine d'une séquence circulaire ne sont pas détectés.")
      )
    ),
    bslib::layout_columns(
      bslib::value_box("ORFs trouvés", shiny::uiOutput(ns("kpi_n")), theme = "primary"),
      bslib::value_box("Plus long (aa)", shiny::uiOutput(ns("kpi_long")), theme = "success"),
      bslib::value_box("Médiane (aa)", shiny::uiOutput(ns("kpi_median")), theme = "info"),
      bslib::value_box("Fraction codante", shiny::uiOutput(ns("kpi_frac")), theme = "warning"),
      col_widths = c(3, 3, 3, 3)
    ),
    bslib::card(
      bslib::card_title("Carte des ORFs"),
      bslib::card_body(shinycssloaders::withSpinner(
        plotly::plotlyOutput(ns("map"), height = "350px")
      ))
    ),
    bslib::layout_columns(
      bslib::card(bslib::card_title("Longueurs"),
                  bslib::card_body(shinycssloaders::withSpinner(
                    plotly::plotlyOutput(ns("hist"), height = "280px")
                  ))),
      bslib::card(bslib::card_title("ORFs par cadre"),
                  bslib::card_body(shinycssloaders::withSpinner(
                    plotly::plotlyOutput(ns("frames"), height = "280px")
                  ))),
      col_widths = c(6, 6)
    ),
    section_repliable(
      "Table des ORFs",
      DT::DTOutput(ns("table")),
      ouvert = TRUE
    ),
    section_repliable(
      "Protéine sélectionnée",
      shiny::verbatimTextOutput(ns("protein")),
      ouvert = TRUE
    )
  )
}

#' Serveur du module ORFs.
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param settings_r Reactive des paramètres globaux.
#' @param dashboard ReactiveValues partagé pour le tableau de bord (optionnel).
#' @param demo_r Reactive incrémentée après chaque chargement réussi (optionnel).
#' @return Liste de reactives `table` et `plot` destinées à l'export.
mod_orf_server <- function(id, dna_r, settings_r, dashboard = NULL, demo_r = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    selected_orf <- shiny::reactiveVal(NULL)

    shiny::observeEvent(input$preset, {
      if (input$preset != "libre") {
        shiny::updateSliderInput(session, "min_aa", value = as.integer(input$preset))
      }
    })

    # Résultats stockés dans un reactiveVal : un changement de séquence les
    # invalide immédiatement (jamais d'affichage mélangé entre deux génomes).
    orfs_val <- shiny::reactiveVal(NULL)
    orfs_pour <- shiny::reactiveVal(NULL)
    orfs_code <- shiny::reactiveVal(NULL)
    confirme_big <- shiny::reactiveVal(FALSE)
    demande <- shiny::reactiveVal(0L)

    # Invalidation seulement si la séquence ou le code génétique a réellement
    # changé (le sélecteur d'enregistrement réévalue dna_r() à l'identique).
    # Priorité haute pour passer avant les calculs du même cycle.
    shiny::observeEvent(list(dna_r(), settings_r()$genetic_code), {
      dna <- dna_r()
      code <- settings_r()$genetic_code
      if (!is.null(orfs_pour()) && identical(orfs_pour(), dna) &&
          !is.null(orfs_code()) && identical(orfs_code(), code)) return()
      orfs_val(NULL)
      orfs_pour(NULL)
      orfs_code(NULL)
      selected_orf(NULL)
      confirme_big(FALSE)
    }, ignoreNULL = FALSE, priority = 100L)

    shiny::observeEvent(input$search, {
      dna <- dna_r()
      if (!is.null(dna) && needs_confirmation(dna) && !confirme_big()) {
        shiny::showModal(shiny::modalDialog(
          title = "Génome volumineux",
          paste0("Cette séquence dépasse ", BIG_GENOME_BP / 1e6, " Mpb : la recherche d'ORFs ",
                 "sur 6 cadres peut prendre plusieurs minutes. Continuer ?"),
          easyClose = FALSE,
          footer = shiny::tagList(
            shiny::modalButton("Annuler"),
            shiny::actionButton(session$ns("confirm_big"), "Continuer", class = "btn-primary")
          )
        ))
        return()
      }
      demande(demande() + 1L)
    }, ignoreNULL = TRUE)

    shiny::observeEvent(input$confirm_big, {
      shiny::removeModal()
      confirme_big(TRUE)
      demande(demande() + 1L)
    }, ignoreInit = TRUE)

    if (!is.null(demo_r)) {
      shiny::observeEvent(demo_r(), {
        if (demo_r() > 0L) demande(demande() + 1L)
      }, ignoreInit = TRUE)
    }

    # Un changement de code génétique recalcule automatiquement les ORFs
    # (sauf sur un génome volumineux, où l'utilisateur confirme d'abord).
    shiny::observeEvent(settings_r()$genetic_code, {
      dna <- dna_r()
      if (!is.null(dna) && !needs_confirmation(dna)) demande(demande() + 1L)
    }, ignoreInit = TRUE)

    shiny::observeEvent(demande(), {
      dna <- dna_r()
      shiny::req(dna)
      orfs_pour(dna)
      orfs_code(settings_r()$genetic_code)
      shiny::withProgress(message = "Recherche des ORFs en cours...", value = 0.5, {
        orfs_val(find_orfs(
          dna,
          min_aa = as.integer(input$min_aa),
          strands = input$strands,
          start_codons = strsplit(input$start_codons, ",", fixed = TRUE)[[1L]],
          genetic_code = settings_r()$genetic_code,
          nested = input$nested,
          include_partial = input$partial
        ))
      })
    }, ignoreInit = TRUE)

    orfs_r <- shiny::reactive(orfs_val() %||% .orf_vide())

    stats_r <- shiny::reactive({
      dna <- dna_r()
      if (is.null(dna)) NULL else orf_stats(orfs_r(), length(dna))
    })

    plots_r <- shiny::reactive({
      dna <- dna_r()
      if (is.null(dna)) return(NULL)
      orfs <- orfs_r()
      list(
        map = plot_orf_map(orfs, length(dna), selected = selected_orf()),
        hist = plot_orf_hist(orfs),
        frames = plot_orf_frames(orfs)
      )
    })

    # Clic sur la carte -> ORF sélectionné. On n'écoute qu'une fois la carte
    # rendue : avant, plotly signale que la source n'est pas enregistrée.
    map_rendered <- shiny::reactiveVal(FALSE)
    clic_r <- shiny::reactive({
      shiny::req(map_rendered())
      plotly::event_data("plotly_click", source = "orf_map")
    })
    shiny::observeEvent(clic_r(), {
      clic <- clic_r()
      if (!is.null(clic) && !is.null(clic$key)) selected_orf(as.character(clic$key[1L]))
    })

    shiny::observe({
      if (is.null(dashboard) || is.null(dna_r())) return(invisible(NULL))
      dashboard$n_orfs <- nrow(orfs_r())
    })

    valeur <- function(expr) {
      shiny::renderUI({
        shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
        shiny::tags$span(expr())
      })
    }
    output$kpi_n <- valeur(function() format(stats_r()$n, big.mark = " "))
    output$kpi_long <- valeur(function() format(stats_r()$longest, big.mark = " "))
    output$kpi_median <- valeur(function() sprintf("%.0f", stats_r()$median_aa))
    output$kpi_frac <- valeur(function() sprintf("%.2f %%", 100 * stats_r()$coding_fraction))

    output$map <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      p <- plots_r()$map
      out <- plotly_ready(p, n_points = nrow(orfs_r()), source = "orf_map")
      map_rendered(TRUE)
      out
    })
    output$hist <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      plotly_ready(plots_r()$hist, n_points = nrow(orfs_r()))
    })
    output$frames <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      plotly_ready(plots_r()$frames, n_points = 6L)
    })

    proxy_table <- DT::dataTableProxy("table")

    output$table <- DT::renderDT({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      DT::datatable(orfs_r(), rownames = FALSE, selection = "single",
                    options = list(pageLength = 10, scrollX = TRUE))
    }, server = TRUE)

    # Clic sur la carte ou sélection dans le tableau -> ligne et carte synchronisées.
    shiny::observeEvent(selected_orf(), {
      idx <- match(selected_orf(), orfs_r()$orf_id)
      if (length(idx) == 1L && !is.na(idx)) DT::selectRows(proxy_table, selected = idx)
    })

    # Sélection d'une ligne -> ORF mis en évidence sur la carte.
    shiny::observeEvent(input$table_rows_selected, {
      idx <- input$table_rows_selected
      if (!is.null(idx) && length(idx) > 0L) {
        orfs <- orfs_r()
        if (idx <= nrow(orfs)) selected_orf(orfs$orf_id[idx])
      }
    })

    output$protein <- shiny::renderText({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la recherche"))
      orfs <- orfs_r()
      if (nrow(orfs) == 0L) return("Aucun ORF trouvé.")
      id <- selected_orf()
      idx <- match(id, orfs$orf_id)
      if (length(idx) == 0L || is.na(idx)) idx <- 1L
      orf <- orfs[idx, ]
      paste0(">", orf$orf_id, " | ", orf$frame_label, " | ", orf$start, "-", orf$end,
             " pb | ", orf$length_aa, " aa\n",
             paste(format_sequence(Biostrings::AAString(orf$protein)), collapse = "\n"))
    })

    # Sous-onglet « Usage des codons » (bonus seqinr) : il partage la table
    # d'ORFs courante sans recalculer la recherche.
    sous_onglet <- mod_codons_server("codons", dna_r, orfs_r, settings_r)

    list(
      table = shiny::reactive({ if (is.null(dna_r())) NULL else orfs_r() }),
      plot = shiny::reactive({ if (is.null(dna_r())) NULL else plots_r() }),
      codons = sous_onglet
    )
  })
}
