# Cas limites et robustesse (étape 12).

test_that("minuscules, espaces et fins de ligne Windows sont normalisés", {
  fasta_crlf <- paste0(">seq1 description\r\n", "atg ccc\r\n", "ggg ttt aaa\r\n")
  set <- read_fasta_text(fasta_crlf)
  expect_equal(as.character(set[[1L]]), "ATGCCCGGGTTTAAA")
  expect_equal(names(set), "seq1 description")

  fichier <- tempfile(fileext = ".fasta")
  writeBin(charToRaw(fasta_crlf), fichier)
  on.exit(unlink(fichier), add = TRUE)
  expect_equal(as.character(read_fasta_file(fichier)[[1L]]), "ATGCCCGGGTTTAAA")
})

test_that("les codes IUPAC sont acceptés et comptés dans « autres »", {
  set <- read_fasta_text(">s1\r\nACGTRYN\r\n")
  resume <- seq_summary(set)
  expect_equal(resume$n_A, 1L)
  expect_equal(resume$n_C, 1L)
  expect_equal(resume$n_G, 1L)
  expect_equal(resume$n_T, 1L)
  expect_equal(resume$n_other, 3L)
  expect_equal(resume$n_pct, 100 * 3 / 7)
})

test_that("une séquence de moins de 3 nt ne produit aucune protéine", {
  expect_equal(as.character(translate_frame(DNAString("AT"))), "")
  expect_equal(as.character(translate_six_frames(DNAString("A"))[[1L]]), "")
})

test_that("needs_confirmation suit le seuil de 20 Mpb", {
  dna <- DNAString(strrep("A", 100L))
  expect_false(needs_confirmation(dna, seuil = 100))
  expect_true(needs_confirmation(dna, seuil = 99))
  expect_false(needs_confirmation(NULL))
})

test_that("un changement de séquence invalide les ORFs affichés", {
  skip_if_not_installed("shiny")
  # Une enveloppe en forme de serveur permet de faire varier la séquence
  # d'entrée via un input, comme dans l'application réelle.
  shiny::testServer(function(input, output, session) {
    dna_r <- shiny::reactive({
      if (identical(input$genome, "b")) {
        DNAString("ATGCCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAA")
      } else {
        DNAString("ATGAAATAACCCGGGATGAAATAA")
      }
    })
    orf <- mod_orf_server("orf", dna_r,
                          shiny::reactive(list(circular = FALSE, genetic_code = "1")))
    orfs <- orf$table
  }, {
    # Le module est préfixé « orf- » dans cette enveloppe.
    session$setInputs(genome = "a", `orf-preset` = "100", `orf-min_aa` = 1,
                      `orf-strands` = "+", `orf-start_codons` = "ATG",
                      `orf-nested` = FALSE, `orf-partial` = FALSE)
    session$setInputs(`orf-search` = 1)
    expect_gt(nrow(orfs()), 0L)

    session$setInputs(genome = "b")
    expect_equal(nrow(orfs()), 0L)
  })
})

test_that("orf_stats gère un seul ORF et une table vide", {
  un <- find_orfs(DNAString("ATGAAATAA"), min_aa = 1L)
  stats <- orf_stats(un, 9L)
  expect_equal(stats$n, 1L)
  expect_equal(stats$longest, 2L)
  expect_equal(stats$coding_fraction, 1)

  vide <- orf_stats(find_orfs(DNAString("ATGAAATAA"), min_aa = 1000L), 9L)
  expect_equal(vide$n, 0L)
  expect_equal(vide$coding_fraction, 0)
})

test_that("les KPI et la protéine s'affichent sans sélection", {
  skip_if_not_installed("shiny")
  shiny::testServer(
    mod_orf_server,
    args = list(dna_r = shiny::reactive(DNAString("ATGAAATAA")),
                settings_r = shiny::reactive(list(circular = FALSE, genetic_code = "1"))),
    {
      session$setInputs(preset = "100", min_aa = 1, strands = "+", start_codons = "ATG",
                        nested = FALSE, partial = FALSE)
      session$setInputs(search = 1)
      expect_no_error(output$kpi_n)
      expect_no_error(output$kpi_median)
      expect_match(output$protein, "ORF0001")
    }
  )
})

test_that("les sections repliables sont des accordéons ouverts ou fermés", {
  ouvert <- as.character(section_repliable("Titre", shiny::tags$p("x"), ouvert = TRUE))
  ferme <- as.character(section_repliable("Titre", shiny::tags$p("x"), ouvert = FALSE))
  expect_match(ouvert, "accordion")
  expect_match(ouvert, "collapse show")
  expect_false(grepl("collapse show", ferme))
})

test_that("le mode démo charge SARS-CoV-2 et lance les analyses", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("withr")
  # Les modules lisent data/examples relativement à la racine de l'application.
  withr::with_dir(file.path("..", ".."), shiny::testServer(function(input, output, session) {
    demo_r <- shiny::reactiveVal(0L)
    up <- mod_upload_server("upload", on_demo = function() demo_r(demo_r() + 1L))
    orf <- mod_orf_server("orf", up$dna, up$settings, demo_r = demo_r)
    mot <- mod_motifs_server("motifs", up$dna, up$settings, demo_r = demo_r)
    d <- up$dna
    orfs <- orf$table
    mots <- mot$table
  }, {
    session$setInputs(
      `orf-preset` = "100", `orf-min_aa` = 75, `orf-strands` = c("+", "-"),
      `orf-start_codons` = "ATG", `orf-nested` = FALSE, `orf-partial` = FALSE,
      `motifs-motif` = "GAATTC", `motifs-mode` = "iupac",
      `motifs-mismatch` = 0, `motifs-strands` = c("+", "-")
    )
    session$setInputs(`upload-demo` = 1)
    expect_equal(length(d()), 29903L)
    expect_gt(nrow(orfs()), 0L)
    expect_gt(nrow(mots()), 0L)
  }))
})

test_that("un chargement classique remplit les compteurs ORFs et sites", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("withr")
  dashboard <- shiny::reactiveValues(n_orfs = 0L, n_sites = 0L)
  declencheur <- shiny::reactiveVal(0L)
  withr::with_dir(file.path("..", ".."), shiny::testServer(function(input, output, session) {
    up <- mod_upload_server("upload", dashboard = dashboard,
                            on_demo = function() declencheur(declencheur() + 1L))
    orf <- mod_orf_server("orf", up$dna, up$settings, dashboard = dashboard,
                          demo_r = declencheur)
    res <- mod_restriction_server("restriction", up$dna, up$settings,
                                  dashboard = dashboard, demo_r = declencheur)
  }, {
    session$setInputs(
      `orf-min_aa` = 75, `orf-strands` = c("+", "-"), `orf-start_codons` = "ATG",
      `orf-nested` = FALSE, `orf-partial` = FALSE,
      `restriction-enzymes` = c("EcoRI", "BamHI", "HindIII")
    )
    session$setInputs(
      `upload-example` = "data/examples/sars2.fasta",
      `upload-load` = 1
    )
    expect_equal(length(up$dna()), 29903L)
    expect_gt(dashboard$n_orfs, 0L)
    expect_gt(dashboard$n_sites, 0L)
  }))
})

test_that("un upload après la démo l'emporte sur l'ancien choix de la liste", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("withr")

  racine <- file.path("..", "..")
  on.exit(unlink(Sys.glob(file.path(racine, "data", "uploads",
                                    "test_upload_seqscope*"))), add = TRUE)

  seq <- paste0("ATG", strrep("AAA", 100L), "GAATTC", strrep("AAA", 100L), "TAA")
  chemin <- tempfile(fileext = ".fasta")
  writeLines(c(">mon_test", seq), chemin)
  on.exit(unlink(chemin), add = TRUE)

  declencheur <- shiny::reactiveVal(0L)
  dashboard <- shiny::reactiveValues(n_orfs = 0L, n_sites = 0L)
  withr::with_dir(racine, shiny::testServer(function(input, output, session) {
    up <- mod_upload_server("upload", dashboard = dashboard,
                            on_demo = function() declencheur(declencheur() + 1L))
    orf <- mod_orf_server("orf", up$dna, up$settings, dashboard = dashboard,
                          demo_r = declencheur)
    res <- mod_restriction_server("restriction", up$dna, up$settings,
                                  dashboard = dashboard, demo_r = declencheur)
    d <- up$dna
  }, {
    session$setInputs(
      `orf-min_aa` = 75, `orf-strands` = c("+", "-"),
      `orf-start_codons` = "ATG", `orf-nested` = FALSE, `orf-partial` = FALSE,
      `restriction-enzymes` = c("EcoRI", "BamHI", "HindIII")
    )
    # La démo laisse SARS-CoV-2 sélectionné dans la liste des exemples.
    session$setInputs(`upload-demo` = 1)
    expect_equal(length(d()), 29903L)

    # Le fichier déposé doit l'emporter sur cet ancien choix.
    session$setInputs(`upload-file` = data.frame(
      name = "test_upload_seqscope.fasta", datapath = chemin,
      size = file.info(chemin)$size, type = "text/plain",
      stringsAsFactors = FALSE
    ))
    session$setInputs(`upload-load` = 1)
    expect_equal(length(d()), nchar(seq))
    expect_gt(dashboard$n_orfs, 0L)
    expect_gt(dashboard$n_sites, 0L)
    expect_true(any(grepl("test_upload_seqscope", names(list_local_examples()))))
  }))
})

test_that("un génome de plus de 20 Mpb demande confirmation avant les ORFs", {
  skip_if_not_installed("shiny")
  grand <- DNAString(paste(rep("ACGT", 5.5e6), collapse = ""))  # 22 Mpb
  expect_true(needs_confirmation(grand))
  shiny::testServer(
    mod_orf_server,
    args = list(dna_r = shiny::reactive(grand),
                settings_r = shiny::reactive(list(circular = FALSE, genetic_code = "1"))),
    {
      session$setInputs(preset = "100", min_aa = 100, strands = "+", start_codons = "ATG",
                        nested = FALSE, partial = FALSE)
      session$setInputs(search = 1)
      # La modale bloque le calcul : aucun ORF tant que l'utilisateur n'a pas confirmé.
      expect_equal(nrow(orfs_r()), 0L)
      expect_equal(demande(), 0L)
    }
  )
})
