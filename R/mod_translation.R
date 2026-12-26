#' Onglet Transcription / Traduction : région limitée et six cadres colorés.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_translation_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::card(
      bslib::card_header("Paramètres"),
      bslib::card_body(
        class = "py-2",
        bslib::layout_columns(
          shiny::radioButtons(
            ns("strand"), "Brin fourni",
            choices = c("Brin codant (sens)" = "coding", "Brin matrice (antisens)" = "template"),
            selected = "coding", inline = TRUE
          ),
          shiny::numericInput(ns("start"), "Début (pb)", value = 1L, min = 1L),
          shiny::numericInput(ns("end"), "Fin (pb)", value = 3000L, min = 1L),
          shiny::selectInput(
            ns("frame"), "Cadre pour la composition en acides aminés",
            choices = c("+1" = "+1", "+2" = "+2", "+3" = "+3",
                        "-1" = "-1", "-2" = "-2", "-3" = "-3"),
            selected = "+1"
          ),
          col_widths = c(4, 2, 2, 4)
        ),
        shiny::helpText(
          "La région analysée est limitée à 30 000 pb et au codon complet.",
          "Les séquences complètes s'exportent depuis l'onglet Export."
        )
      )
    ),
    bslib::layout_columns(
      section_repliable(
        "ARN messager",
        shiny::verbatimTextOutput(ns("rna_text")),
        ouvert = TRUE
      ),
      bslib::card(
        bslib::card_header("Composition en acides aminés (cadre choisi)"),
        bslib::card_body(
          class = "p-0",
          shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("aa_plot"), height = "320px")
          )
        )
      ),
      col_widths = c(6, 6)
    ),
    section_repliable(
      "Six cadres de lecture",
      shiny::div(class = "text-muted small mb-2",
                 "M = méthionine d'initiation, * = codon stop"),
      shiny::uiOutput(ns("frames")),
      ouvert = TRUE
    )
  )
}

#' Colore les acides aminés d'initiation (M) et les stops (*) en HTML.
#'
#' @param aa Chaîne de caractères (protéine).
#' @param max_aa Nombre maximum d'acides aminés affichés (troncature signalée).
#' @return Chaîne HTML.
#' @examples
#' \dontrun{.colorie_proteine("MK*")}
.colorie_proteine <- function(aa, max_aa = 3000L) {
  lettres <- strsplit(as.character(aa), "", fixed = TRUE)[[1L]]
  tronquee <- length(lettres) > max_aa
  if (tronquee) lettres <- lettres[seq_len(max_aa)]
  colorees <- vapply(lettres, function(ch) {
    if (identical(ch, "M")) {
      '<span style="color:#009E73;font-weight:bold">M</span>'
    } else if (identical(ch, "*")) {
      '<span style="color:#D55E00;font-weight:bold">*</span>'
    } else {
      ch
    }
  }, character(1))
  blocs <- split(colorees, ceiling(seq_along(colorees) / 60L))
  html <- paste(vapply(blocs, paste0, character(1), collapse = ""), collapse = "<br>")
  if (tronquee) {
    html <- paste0(html, '<br><span class="text-muted">… (',
                   format(length(lettres), big.mark = " "),
                   " aa affichés sur ", format(nchar(as.character(aa)), big.mark = " "),
                   ")</span>")
  }
  html
}

#' Serveur du module Transcription / Traduction.
#'
#' @param id Identifiant du module.
#' @param dna_r Reactive renvoyant un `Biostrings::DNAString` ou `NULL`.
#' @param settings_r Reactive des paramètres globaux.
#' @return Liste de reactives `table` et `plot` destinées à l'export.
mod_translation_server <- function(id, dna_r, settings_r) {
  shiny::moduleServer(id, function(input, output, session) {
    shiny::observeEvent(dna_r(), {
      dna <- dna_r()
      shiny::req(dna)
      shiny::updateNumericInput(session, "start", value = 1L, min = 1L,
                                max = length(dna))
      shiny::updateNumericInput(session, "end", value = min(3000L, length(dna)),
                                min = 1L, max = length(dna))
    })

    region_r <- shiny::reactive({
      dna <- dna_r()
      shiny::req(dna)
      L <- as.integer(length(dna))
      debut <- input$start
      fin <- input$end
      if (length(debut) != 1L || is.na(debut)) debut <- 1L
      if (length(fin) != 1L || is.na(fin)) fin <- L
      debut <- min(max(1L, as.integer(debut)), L)
      fin <- min(max(1L, as.integer(fin)), debut + 30000L - 1L, L)
      if (fin < debut) fin <- debut
      XVector::subseq(dna, start = debut, end = fin)
    })

    cadre_r <- shiny::reactive({
      if (length(input$frame) == 1L && input$frame %in% names(translate_six_frames(DNAString("A")))) {
        input$frame
      } else {
        "+1"
      }
    })

    resultats_r <- shiny::reactive({
      region <- region_r()
      code <- settings_r()$genetic_code
      list(
        region = region,
        rna = transcribe(region, input$strand),
        frames = translate_six_frames(region, code)
      )
    })

    tables_r <- shiny::reactive({
      res <- resultats_r()
      proteine <- res$frames[[cadre_r()]]
      list(
        rna = res$rna,
        frames = res$frames,
        proteine = proteine,
        aa = aa_composition(proteine)
      )
    })

    plots_r <- shiny::reactive({
      df <- tables_r()$aa
      if (nrow(df) == 0L) {
        return(ggplot2::ggplot(df, ggplot2::aes(x = aa, y = pct)) +
                 ggplot2::theme_minimal() +
                 ggplot2::labs(title = "Aucun acide aminé dans ce cadre"))
      }
      ggplot2::ggplot(df, ggplot2::aes(
        x = stats::reorder(aa, -count), y = pct,
        text = paste0(aa, "<br>", count, " résidu(s)<br>", round(pct, 2), " %")
      )) +
        ggplot2::geom_col(fill = "#0072B2") +
        ggplot2::labs(x = "Acide aminé", y = "Pourcentage (%)") +
        ggplot2::theme_minimal() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8))
    })

    output$rna_text <- shiny::renderText({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      paste(format_sequence(resultats_r()$rna, width = 60L, block = 10L), collapse = "\n")
    })

    output$frames <- shiny::renderUI({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      frames <- resultats_r()$frames
      shiny::div(
        class = "frames-scroll",
        lapply(names(frames), function(nm) {
          shiny::div(
            class = "frame-block",
            shiny::div(class = "frame-title", nm),
            shiny::HTML(paste0('<code class="frame-seq">',
                               .colorie_proteine(as.character(frames[[nm]])), "</code>"))
          )
        })
      )
    })

    output$aa_plot <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      plotly_ready(plots_r(), n_points = nrow(tables_r()$aa))
    })

    list(
      table = shiny::reactive({ if (is.null(dna_r())) NULL else tables_r() }),
      plot = shiny::reactive({ if (is.null(dna_r())) NULL else plots_r() })
    )
  })
}
