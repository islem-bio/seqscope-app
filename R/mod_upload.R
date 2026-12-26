#' Contrôles de chargement de la barre latérale.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_upload_sidebar_ui <- function(id) {
  ns <- shiny::NS(id)
  # Les fichiers déposés par l'utilisateur rejoignent la liste des exemples :
  # ils restent disponibles même après un redémarrage de l'application.
  exemples <- c(list_examples(), list_local_examples())

  shiny::tagList(
    shiny::fileInput(
      ns("file"), "Fichier FASTA",
      accept = c(".fa", ".fasta", ".fna", ".fas", ".txt", ".gz")
    ),
    shiny::textAreaInput(ns("text"), "Ou coller une séquence", rows = 4),
    shiny::selectInput(
      ns("example"), "Ou choisir un exemple",
      choices = c("Aucun" = "", exemples)
    ),
    shiny::helpText(
      "Les fichiers FASTA chargés sont conservés localement et ajoutés à cette liste."
    ),
    shiny::actionButton(ns("load"), "Charger", class = "btn-primary w-100"),
    shiny::actionButton(ns("demo"), "Démo SARS-CoV-2", class = "btn-outline-success w-100"),
    shiny::helpText(
      "Le bouton vert charge le génome SARS-CoV-2 et lance aussitôt les analyses (ORFs, restriction, motifs)."
    ),
    shiny::selectInput(ns("record"), "Enregistrement", choices = character(0)),
    shiny::radioButtons(
      ns("topology"),
      bslib::tooltip(
        shiny::tags$span("Topologie", shiny::icon("info-circle")),
        "Linéaire : les enzymes ne coupent pas à cheval sur les extrémités. Circulaire : les sites qui chevauchent l'origine sont aussi comptés (plasmides, chromosomes circulaires)."
      ),
      choices = c("Linéaire" = "linear", "Circulaire" = "circular"),
      selected = "linear", inline = TRUE
    ),
    shiny::selectInput(
      ns("genetic_code"),
      bslib::tooltip(
        shiny::tags$span("Code génétique", shiny::icon("info-circle")),
        "Table de traduction utilisée par l'ARN, les six cadres et la recherche d'ORFs. Choisissez « Mitochondrial » pour un génome mitochondrial, « Bactérien » pour une bactérie, etc."
      ),
      choices = GENETIC_CODES, selected = "1"
    ),
    shiny::helpText(
      "Le code standard convient à la plupart des génomes nucléaires."
    )
  )
}

#' Onglet Données : tableau de bord, résumé FASTA et aperçu.
#'
#' @param id Identifiant du module.
#' @return Interface Shiny.
mod_upload_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    bslib::layout_columns(
      bslib::value_box(
        bslib::tooltip(shiny::tags$span("Longueur", shiny::icon("info-circle")),
                       "Nombre de paires de bases de l'enregistrement sélectionné."),
        shiny::uiOutput(ns("len_box")), theme = "primary"
      ),
      bslib::value_box(
        bslib::tooltip(shiny::tags$span("GC %", shiny::icon("info-circle")),
                       "(G + C) / (A + C + G + T) × 100 ; les bases ambiguës sont exclues."),
        shiny::uiOutput(ns("gc_box")), theme = "success"
      ),
      bslib::value_box(
        bslib::tooltip(shiny::tags$span("ORFs", shiny::icon("info-circle")),
                       "Nombre de cadres de lecture ouverts trouvés à l'onglet ORFs."),
        shiny::uiOutput(ns("orf_box")), theme = "info"
      ),
      bslib::value_box(
        bslib::tooltip(shiny::tags$span("Sites de restriction", shiny::icon("info-circle")),
                       "Nombre de sites trouvés lors de la dernière digestion."),
        shiny::uiOutput(ns("site_box")), theme = "warning"
      ),
      col_widths = c(3, 3, 3, 3)
    ),
    bslib::layout_columns(
      bslib::card(
        bslib::card_title("Composition en bases (vue synthétique)"),
        bslib::card_body(shinycssloaders::withSpinner(
          plotly::plotlyOutput(ns("mini_composition"), height = "220px")
        ))
      ),
      bslib::card(
        bslib::card_title("GC % en fenêtres (vue synthétique)"),
        bslib::card_body(shinycssloaders::withSpinner(
          plotly::plotlyOutput(ns("mini_gc"), height = "220px")
        ))
      ),
      col_widths = c(5, 7)
    ),
    section_repliable(
      "Enregistrements du fichier",
      DT::DTOutput(ns("summary_table")),
      ouvert = TRUE
    ),
    section_repliable(
      "Aperçu de la séquence (300 premières bases)",
      shiny::verbatimTextOutput(ns("preview")),
      ouvert = FALSE
    )
  )
}

#' Serveur du module de chargement : unique source de vérité `dna_r`.
#'
#' Au moment du clic sur « Charger », la source est choisie par priorité
#' explicite : fichier uploadé > texte collé > exemple sélectionné. Ainsi un
#' ancien choix dans la liste ne peut pas écraser un fichier fraîchement déposé.
#'
#' @param id Identifiant du module.
#' @param dashboard ReactiveValues partagé avec les autres modules (optionnel).
#' @param on_demo Callback appelé après chaque chargement réussi, démo incluse
#'   (optionnel) : il déclenche les analyses automatiques des autres onglets.
#' @return Liste de reactives `dna_set`, `dna`, `record_id` et `settings`.
mod_upload_server <- function(id, dashboard = NULL, on_demo = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    # Dès qu'un fichier est déposé, la liste repasse sur « Aucun » : l'ancien
    # choix affiché ne doit pas laisser croire qu'il sera utilisé.
    shiny::observeEvent(input$file, {
      if (!is.null(input$file)) {
        shiny::updateSelectInput(session, "example", selected = "")
      }
    })

    # La séquence chargée est un reactiveVal : tout changement invalide
    # immédiatement les analyses des autres onglets.
    dna_set_val <- shiny::reactiveVal(NULL)

    # Dernier fichier déposé conservé localement (évite les doublons si l'on
    # clique plusieurs fois sur « Charger » sans changer de fichier).
    dernier_upload <- shiny::reactiveVal(NULL)

    # Rafraîchit la liste avec les exemples et les fichiers conservés localement.
    # `selected` est la VALEUR du choix (le chemin du fichier), pas son libellé.
    maj_choix <- function(selected = "") {
      choix <- c("Aucun" = "", list_examples(), list_local_examples())
      shiny::updateSelectInput(session, "example", choices = choix, selected = selected)
      invisible(choix)
    }

    # L'interface est construite une fois au démarrage de l'application : on
    # rafraîchit la liste à l'ouverture de chaque session pour y faire figurer
    # les fichiers déposés depuis, même sans redémarrer Shiny.
    shiny::observeEvent(TRUE, {
      maj_choix(input$example %||% "")
    }, once = TRUE)

    charger <- function(src = NULL, exemple = NULL) {
      # Priorité explicite au moment du clic, indépendamment de l'ordre dans
      # lequel l'utilisateur a touché aux contrôles.
      if (is.null(src)) {
        if (!is.null(input$file)) {
          src <- "file"
        } else if (nzchar(trimws(input$text %||% ""))) {
          src <- "text"
        } else if (nzchar(input$example %||% "")) {
          src <- "example"
        } else {
          src <- ""
        }
      }
      if (is.null(exemple)) exemple <- input$example
      set <- tryCatch({
        if (identical(src, "file")) {
          read_fasta_file(input$file$datapath)
        } else if (identical(src, "text")) {
          read_fasta_text(input$text)
        } else if (identical(src, "example")) {
          load_example(exemple)
        } else {
          NULL
        }
      }, error = function(e) {
        shiny::showNotification(conditionMessage(e), type = "error", duration = 8)
        NULL
      })

      if (!is.null(set)) {
        validation <- validate_dna(set)
        for (w in validation$warnings) {
          shiny::showNotification(w, type = "warning", duration = 8)
        }
        if (!validation$ok) {
          for (e in validation$errors) {
            shiny::showNotification(e, type = "error", duration = 8)
          }
          set <- NULL
        }
      }
      # Un fichier chargé est conservé dans data/uploads et proposé dans la
      # liste : plus besoin de le resélectionner à la main par la suite.
      if (!is.null(set) && identical(src, "file")) {
        deja <- dernier_upload()
        if (!is.null(deja) && identical(deja$datapath, input$file$datapath)) {
          # Deux clics sur « Charger » avec le même fichier ne créent qu'une
          # seule entrée dans la liste locale.
          maj_choix(deja$path)
        } else {
          local <- tryCatch(
            save_uploaded_fasta(input$file$datapath, input$file$name),
            error = function(e) {
              shiny::showNotification(
                paste("Fichier analysé, mais non conservé localement :",
                      conditionMessage(e)),
                type = "warning", duration = 8
              )
              NULL
            }
          )
          if (!is.null(local)) {
            dernier_upload(list(datapath = input$file$datapath,
                                label = local$label, path = local$path))
            maj_choix(local$path)
            shiny::showNotification(
              paste("Fichier ajouté à la liste :", local$label),
              type = "message", duration = 5
            )
          }
        }
      }
      dna_set_val(set)
      if (!is.null(set)) {
        # Analyse automatique après tout chargement réussi : les compteurs
        # ORFs / sites du tableau de bord se remplissent sans passer par la démo.
        volumineux <- any(vapply(seq_along(set), function(i) {
          needs_confirmation(set[[i]])
        }, logical(1)))
        if (!volumineux) {
          if (!is.null(on_demo)) on_demo()
        } else {
          shiny::showNotification(
            "Génome volumineux : lancez les analyses manuellement dans les onglets ORFs et Restriction.",
            type = "warning", duration = 8
          )
        }
      }
    }

    shiny::observeEvent(input$load, charger())

    # Mode démo : charge SARS-CoV-2 puis signale aux autres onglets qu'ils
    # doivent lancer leurs analyses par défaut.
    shiny::observeEvent(input$demo, {
      exemples <- list_examples()
      choix <- unname(exemples[names(exemples) == "SARS-CoV-2 (NC_045512.2)"])
      if (length(choix) == 0L || is.na(choix[1L])) choix <- unname(exemples[1L])
      if (length(choix) == 0L || is.na(choix[1L])) {
        shiny::showNotification(
          "Aucun génome d'exemple disponible : lancez data-raw/download_examples.R.",
          type = "error", duration = 8
        )
        return()
      }
      shiny::updateSelectInput(session, "example", selected = choix)
      dna_set_val(NULL)
      charger(src = "example", exemple = choix)
    }, ignoreInit = TRUE)

    dna_set_r <- shiny::reactive(dna_set_val())

    shiny::observeEvent(dna_set_r(), {
      noms <- names(dna_set_r())
      if (length(noms) > 0L) {
        shiny::updateSelectInput(session, "record", choices = noms, selected = noms[1L])
      }
    })

    dna_r <- shiny::reactive({
      set <- dna_set_r()
      shiny::req(set)
      idx <- match(input$record, names(set))
      if (length(idx) == 0L || is.na(idx)) idx <- 1L
      set[[idx]]
    })

    record_id <- shiny::reactive({
      set <- dna_set_r()
      shiny::req(set)
      rec <- input$record
      if (length(rec) == 1L && nzchar(rec)) rec else names(set)[1L]
    })

    settings <- shiny::reactive(list(
      circular = identical(input$topology, "circular"),
      # Garde-fou : valeur absente ou inconnue (session périmée) -> code standard.
      genetic_code = {
        code <- input$genetic_code
        if (length(code) != 1L || !code %in% unname(GENETIC_CODES)) code <- "1"
        code
      }
    ))

    resume_r <- shiny::reactive({
      set <- dna_set_r()
      if (is.null(set)) seq_summary(NULL) else seq_summary(set)
    })

    valeur <- function(expr) {
      shiny::renderUI({
        shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
        shiny::tags$span(expr())
      })
    }

    output$len_box <- valeur(function() {
      format(length(dna_r()), big.mark = " ", scientific = FALSE)
    })
    output$gc_box <- valeur(function() {
      sprintf("%.2f %%", resume_r()$gc_pct[1L])
    })
    output$orf_box <- valeur(function() {
      format(dashboard$n_orfs %||% 0L, big.mark = " ")
    })
    output$site_box <- valeur(function() {
      format(dashboard$n_sites %||% 0L, big.mark = " ")
    })

    output$mini_composition <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      donnees <- if (is.null(dashboard$composition)) base_composition(dna_r()) else dashboard$composition
      plotly_ready(plot_base_composition(donnees), n_points = 5L)
    })
    output$mini_gc <- plotly::renderPlotly({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      shiny::validate(shiny::need(dashboard$gc_plot, "Ouvrez l'onglet Composition pour afficher la courbe"))
      plotly_ready(dashboard$gc_plot, n_points = 5000L)
    })

    output$summary_table <- DT::renderDT({
      DT::datatable(resume_r(), rownames = FALSE,
                    options = list(pageLength = 10, scrollX = TRUE))
    }, server = TRUE)

    output$preview <- shiny::renderText({
      shiny::validate(shiny::need(dna_r(), "Chargez une séquence FASTA pour commencer"))
      seq <- dna_r()
      debut <- min(300L, as.integer(length(seq)))
      as.character(XVector::subseq(seq, 1L, debut))
    })

    list(dna_set = dna_set_r, dna = dna_r, record_id = record_id, settings = settings)
  })
}
