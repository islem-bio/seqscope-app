#' Onglet Restriction : sélection d'enzymes, digestion, tables et gel virtuel.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_restriction_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::card(
      bslib::card_header("Paramètres de digestion"),
      bslib::card_body(
        bslib::layout_columns(
          shiny::selectizeInput(
            ns("enzymes"), "Enzymes", choices = character(0),
            multiple = TRUE, selected = c("EcoRI", "BamHI", "HindIII"),
            options = list(placeholder = "Choisir des enzymes")
          ),
          shiny::selectInput(
            ns("cut_filter"), "Filtrer les enzymes par nombre de sites",
            choices = c("Toutes" = "all", "0 site" = "0", "1 site" = "1",
                        "2 sites" = "2", "3 sites et plus" = "3+"),
            selected = "all"
          ),
          col_widths = c(7, 5)
        ),
        shiny::div(
          class = "d-flex gap-2 flex-wrap",
          shiny::actionButton(ns("unique_only"), "Enzymes qui coupent 1 fois",
                              class = "btn-outline-primary"),
          shiny::actionButton(ns("digest"), "Digérer", class = "btn-primary")
        )
      )
    ),
    bslib::layout_columns(
      bslib::value_box("Sites trouvés", shiny::uiOutput(ns("kpi_sites")), theme = "primary"),
      bslib::value_box("Fragments", shiny::uiOutput(ns("kpi_frag")), theme = "success"),
      bslib::value_box("Enzymes uniques", shiny::uiOutput(ns("kpi_unique")), theme = "info"),
      col_widths = c(4, 4, 4)
    ),
    bslib::layout_columns(
      bslib::card(
        bslib::card_header("Gel virtuel"),
        bslib::card_body(
          class = "p-0",
          shiny::uiOutput(ns("gel_or_hist"))
        )
      ),
      bslib::card(
        bslib::card_header("Carte des sites"),
        bslib::card_body(
          class = "p-0",
          shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("site_map"), height = "360px")
          )
        )
      ),
      col_widths = c(5, 7)
    ),
    section_repliable(
      "Résumé par enzyme",
      DT::DTOutput(ns("summary_table")),
      ouvert = TRUE
    ),
    bslib::layout_columns(
      section_repliable("Sites", DT::DTOutput(ns("sites_table")), ouvert = TRUE),
      section_repliable("Fragments", DT::DTOutput(ns("frag_table")), ouvert = TRUE),
      col_widths = c(6, 6)
    ),
    section_repliable(
      "Nombre de coupures par enzyme",
      shinycssloaders::withSpinner(
        plotly::plotlyOutput(ns("cuts_plot"), height = "280px")
      ),
      ouvert = TRUE
    ),
    section_repliable(
      "Enzymes qui ne coupent pas",
      shiny::verbatimTextOutput(ns("no_cut")),
      ouvert = FALSE
    )
  )
}

#' Serveur du module Restriction.
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param settings_r Reactive des paramètres globaux (topologie).
#' @param dashboard ReactiveValues partagé pour le tableau de bord (optionnel).
#' @param demo_r Reactive incrémentée après chaque chargement réussi (optionnel).
#' @return Liste de reactives `table` et `plot` destinées à l'export.
mod_restriction_server <- function(id, dna_r, settings_r, dashboard = NULL, demo_r = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    enzymes_r <- shiny::reactive(load_enzymes())

    shiny::observeEvent(enzymes_r(), {
      shiny::updateSelectizeInput(
        session, "enzymes", choices = enzymes_r()$enzyme,
        selected = intersect(c("EcoRI", "BamHI", "HindIII"), enzymes_r()$enzyme),
        server = TRUE
      )
    })
    shiny::observeEvent(input$unique_only, {
      shiny::updateSelectInput(session, "cut_filter", selected = "1")
    })

    # Résultats invalidés dès que la séquence (ou sa topologie) change.
    digestion_val <- shiny::reactiveVal(NULL)
    confirme_big <- shiny::reactiveVal(FALSE)
    demande <- shiny::reactiveVal(0L)
    vide <- function() {
      list(sites = .site_vide(), cuts = integer(0), fragments = .fragment_vide(),
           summary = .resume_enzyme_vide(), enzymes = enzymes_r()[0L, ])
    }

    # Invalidation seulement si la séquence ou la topologie a réellement
    # changé : le sélecteur d'enregistrement réévalue dna_r() à l'identique
    # après son aller-retour client, ce qui ne doit pas effacer les résultats.
    # Le code génétique n'influe pas sur la digestion et ne doit pas la reset.
    # Priorité haute : passer avant les calculs du même cycle.
    shiny::observeEvent(list(dna_r(), settings_r()$circular), {
      dna <- dna_r()
      circulaire <- isTRUE(settings_r()$circular)
      ancien <- digestion_val()
      if (!is.null(ancien) && identical(ancien$dna, dna) &&
          identical(ancien$reglages$circular, circulaire)) {
        return()
      }
      digestion_val(NULL)
      confirme_big(FALSE)
    }, ignoreNULL = FALSE, priority = 100L)

    shiny::observeEvent(input$digest, {
      dna <- dna_r()
      if (!is.null(dna) && needs_confirmation(dna) && !confirme_big()) {
        shiny::showModal(shiny::modalDialog(
          title = "Génome volumineux",
          paste0("Cette séquence dépasse ", BIG_GENOME_BP / 1e6, " Mpb : la digestion peut ",
                 "être longue. Continuer ?"),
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

    # Un changement de topologie recalcule automatiquement la digestion.
    shiny::observeEvent(settings_r()$circular, {
      dna <- dna_r()
      if (!is.null(dna) && !needs_confirmation(dna)) demande(demande() + 1L)
    }, ignoreInit = TRUE)

    shiny::observeEvent(demande(), {
      dna <- dna_r()
      shiny::req(dna)
      circulaire <- isTRUE(settings_r()$circular)
      choisies <- enzymes_r()[enzymes_r()$enzyme %in% input$enzymes, ]
      if (nrow(choisies) == 0L) choisies <- enzymes_r()[0L, ]
      digestion_val(shiny::withProgress(message = "Digestion en cours...", value = 0.5, {
        sites <- find_sites(dna, choisies, circular = circulaire)
        coupes <- cut_positions(sites, length(dna), circular = circulaire)
        fragments <- digest_fragments(length(dna), coupes,
                                      circular = circulaire, site_df = sites)
        resume <- enzyme_summary(sites, choisies)
        list(sites = sites, cuts = coupes, fragments = fragments,
             summary = resume, enzymes = choisies,
             dna = dna, reglages = settings_r())
      }))
    }, ignoreInit = TRUE)

    digestion_r <- shiny::reactive(digestion_val() %||% vide())

    resume_filtre_r <- shiny::reactive({
      resume <- digestion_r()$summary
      if (nrow(resume) == 0L) return(resume)
      filtre <- input$cut_filter
      if (identical(fitre <- filtre, "all")) return(resume)
      if (identical(fitre, "1")) return(resume[resume$n_sites == 1L, , drop = FALSE])
      if (identical(fitre, "0")) return(resume[resume$n_sites == 0L, , drop = FALSE])
      if (identical(fitre, "2")) return(resume[resume$n_sites == 2L, , drop = FALSE])
      resume[resume$n_sites >= 3L, , drop = FALSE]
    })

    gel_r <- shiny::reactive({
      dna <- dna_r()
      if (is.null(dna)) return(NULL)
      dig <- digestion_r()
      circulaire <- isTRUE(settings_r()$circular)
      lanes <- list("Échelle" = LADDER_1KB, "Non digéré" = length(dna))
      for (nm in dig$enzymes$enzyme) {
        sites <- dig$sites[dig$sites$enzyme == nm, , drop = FALSE]
        coupes <- cut_positions(sites, length(dna), circular = circulaire)
        frag <- digest_fragments(length(dna), coupes, circular = circulaire, site_df = sites)
        lanes[[nm]] <- frag$length_bp
      }
      if (length(dig$enzymes$enzyme) >= 2L) lanes[["Combiné"]] <- dig$fragments$length_bp
      list(lanes = lanes, plot = plot_virtual_gel(lanes))
    })

    plots_r <- shiny::reactive({
      dna <- dna_r()
      if (is.null(dna)) return(NULL)
      dig <- digestion_r()
      resume <- resume_filtre_r()
 list(
        gel = gel_r()$plot,
        map = plot_site_map(dig$sites, length(dna), settings_r()$circular),
        cuts = if (nrow(resume) == 0L) {
          ggplot2::ggplot(data.frame(n_sites = numeric()), ggplot2::aes(n_sites)) +
            ggplot2::theme_minimal()
        } else {
          ggplot2::ggplot(resume, ggplot2::aes(
            stats::reorder(enzyme, -n_sites), n_sites,
            text = paste0(enzyme, "<br>", site, "<br>", n_sites, " site(s)")
          )) +
            ggplot2::geom_col(fill = "#0072B2") +
            ggplot2::labs(x = "Enzyme", y = "Nombre de sites") +
            ggplot2::theme_minimal() +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
        }
      )
    })

    valeur <- function(expr) {
      shiny::renderUI({
        shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
        shiny::tags$span(expr())
      })
    }
    output$kpi_sites <- valeur(function() nrow(digestion_r()$sites))
    output$kpi_frag <- valeur(function() nrow(digestion_r()$fragments))
    output$kpi_unique <- valeur(function() sum(digestion_r()$summary$unique_cutter))

    shiny::observe({
      if (is.null(dashboard) || is.null(dna_r())) return(invisible(NULL))
      dashboard$n_sites <- nrow(digestion_r()$sites)
    })

    output$gel_or_hist <- shiny::renderUI({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
      fragments <- digestion_r()$fragments
      if (nrow(fragments) > 60L) {
        shiny::tagList(
          shiny::helpText("Plus de 60 fragments : histogramme des tailles à la place du gel."),
          shinycssloaders::withSpinner(
            plotly::plotlyOutput(shiny::NS(id, "hist_frag"), height = "300px")
          )
        )
      } else {
        shinycssloaders::withSpinner(
          plotly::plotlyOutput(shiny::NS(id, "gel_plot"), height = "350px")
        )
      }
    })
    output$gel_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
      plotly_ready(plots_r()$gel, n_points = 100L)
    })
    output$hist_frag <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
      fragments <- digestion_r()$fragments
      p <- ggplot2::ggplot(fragments, ggplot2::aes(
        length_bp, text = paste0("Taille : ", format(length_bp, big.mark = " "), " pb")
      )) +
        ggplot2::geom_histogram(bins = 60, fill = "#0072B2") +
        ggplot2::scale_x_log10() +
        ggplot2::labs(x = "Taille (pb, log)", y = "Nombre de fragments") +
        ggplot2::theme_minimal()
      plotly_ready(p, n_points = nrow(fragments))
    })
    output$site_map <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
      plotly_ready(plots_r()$map, n_points = nrow(digestion_r()$sites))
    })
    output$cuts_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
      plotly_ready(plots_r()$cuts, n_points = nrow(resume_filtre_r()))
    })

    table_sortie <- function(expr) {
      DT::renderDT({
        shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
        DT::datatable(expr(), rownames = FALSE,
                      options = list(pageLength = 10, scrollX = TRUE))
      }, server = TRUE)
    }
    output$summary_table <- table_sortie(function() resume_filtre_r())
    output$sites_table <- table_sortie(function() digestion_r()$sites)
    output$frag_table <- table_sortie(function() digestion_r()$fragments)

    output$no_cut <- shiny::renderText({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA puis lancez la digestion"))
      resume <- digestion_r()$summary
      if (nrow(resume) == 0L) return("Aucune enzyme sélectionnée.")
      nuls <- resume$enzyme[resume$n_sites == 0L]
      if (length(nuls) == 0L) "Aucune." else paste(nuls, collapse = ", ")
    })

    list(
      table = shiny::reactive({
        if (is.null(dna_r())) NULL else list(
          summary = digestion_r()$summary, sites = digestion_r()$sites,
          fragments = digestion_r()$fragments
        )
      }),
      plot = shiny::reactive({ if (is.null(dna_r())) NULL else plots_r() })
    )
  })
}
