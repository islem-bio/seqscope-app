test_that("export_filename respecte la convention <id>_<analyse>_<AAAAMMJJ>.<ext>", {
  nom <- export_filename("NC_045512.2 SARS-CoV-2", "orfs", "csv", as.Date("2026-01-31"))
  expect_equal(nom, "NC_045512.2_orfs_20260131.csv")
  expect_equal(export_filename("", "gc", ".fa", as.Date("2026-01-31")),
               "sequence_gc_20260131.fa")
  expect_equal(export_filename("id avec espaces/et:slash", "a b", "png",
                               as.Date("2026-01-31")),
               "id_a_b_20260131.png")
  expect_lte(nchar(export_filename(strrep("x", 100), "a", "csv")), 40 + 1 + 1 + 1 + 8 + 1 + 3)
})

test_that("write_table_csv écrit un CSV UTF-8 relisible", {
  df <- data.frame(base = c("A", "C"), pct = c(1.5, 2.25), stringsAsFactors = FALSE)
  f <- tempfile(fileext = ".csv")
  on.exit(unlink(f), add = TRUE)
  write_table_csv(df, f)
  relu <- utils::read.csv(f, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  expect_equal(relu, df)

  f2 <- tempfile(fileext = ".csv")
  on.exit(unlink(f2), add = TRUE)
  write_table_csv(df, f2, excel_fr = TRUE)
  entete <- readLines(f2, n = 1L)
  expect_true(grepl(";", entete, fixed = TRUE))
  relu2 <- utils::read.csv2(f2, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  expect_equal(relu2, df)
  expect_error(write_table_csv(NULL, f), "Aucune table")
})

test_that("les FASTA exportés se relisent et les noms sont nettoyés", {
  f <- tempfile(fileext = ".fasta")
  on.exit(unlink(f), add = TRUE)
  prot <- AAStringSet(c("MKW", "AAA", "CCC"))
  names(prot) <- c("orf 1", "", "orf 1")
  write_fasta_export(prot, f)
  relu <- Biostrings::readAAStringSet(f)
  expect_equal(length(relu), 3L)
  expect_equal(sort(unname(as.character(relu))), sort(c("MKW", "AAA", "CCC")))
  expect_false(any(grepl(" ", names(relu), fixed = TRUE)))
  expect_equal(length(unique(names(relu))), 3L)

  f2 <- tempfile(fileext = ".fasta")
  on.exit(unlink(f2), add = TRUE)
  write_fasta_export(DNAStringSet(c(s1 = "ATGC", s2 = "GGCC")), f2)
  expect_equal(unname(as.character(Biostrings::readDNAStringSet(f2))), c("ATGC", "GGCC"))
  expect_error(write_fasta_export(DNAStringSet(), f2), "Aucune séquence")
})

test_that("save_plot_png produit un vrai PNG non vide à 300 dpi", {
  p <- ggplot2::ggplot(data.frame(x = c("A", "C"), y = c(1, 2)),
                       ggplot2::aes(x, y)) + ggplot2::geom_col()
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f), add = TRUE)
  save_plot_png(p, f)
  expect_true(file.exists(f))
  expect_gt(file.info(f)$size, 1000)
  entete <- readBin(f, "raw", n = 8L)
  expect_equal(as.integer(entete[1:4]), c(137L, 80L, 78L, 71L))
  expect_error(save_plot_png(NULL, f), "Aucun graphique")
})

test_that("le module Export câble les téléchargements (testServer)", {
  skip_if_not_installed("shiny")
  dna <- DNAString("ATGAAATAACCCGGGATGAAATAA")
  orfs <- find_orfs(dna, min_aa = 1L)
  res <- list(
    orf = list(table = shiny::reactive(orfs),
               plot = shiny::reactive(list(map = plot_orf_map(orfs, length(dna))))),
    composition = list(
      table = shiny::reactive(list(gc = data.frame(pos = 1:3, gc_pct = c(40, 42, 44)))),
      plot = shiny::reactive(NULL)
    )
  )
  shiny::testServer(
    mod_export_server,
    args = list(
      dna_r = shiny::reactive(dna),
      settings_r = shiny::reactive(list(circular = FALSE, genetic_code = "1")),
      results = res,
      record_id = shiny::reactive("sars2")
    ),
    {
      session$setInputs(excel_fr = FALSE)
      csv <- output$csv_orf
      expect_true(file.exists(csv))
      expect_match(basename(csv), "^sars2_orfs_[0-9]{8}[.]csv$")
      expect_equal(nrow(utils::read.csv(csv)), nrow(orfs))

      png <- output$png_orf_map
      expect_true(file.exists(png))
      expect_match(basename(png), "^sars2_carte_orfs_[0-9]{8}[.]png$")

      csv_fr <- output$csv_gc
      expect_true(file.exists(csv_fr))
      session$setInputs(excel_fr = TRUE)
      csv_fr2 <- output$csv_gc
      expect_true(grepl(";", readLines(csv_fr2, n = 1L), fixed = TRUE))

      # Aucune donnée de restriction : le handler ne produit pas de fichier.
      expect_error(output$csv_sites)
    }
  )
})

test_that("render_report échoue proprement sans pandoc", {
  parametres <- list(id = "test", longueur = 10L, gc_pct = 50,
                     tables = list(composition = NULL, orfs = NULL, sites = NULL, motifs = NULL),
                     plots = list(composition = NULL, gc = NULL, orf_map = NULL))
  modele <- file.path("..", "..", "report", "report.Rmd")
  expect_true(file.exists(modele))
  if (!rmarkdown::pandoc_available()) {
    expect_error(render_report(parametres, rmd = modele,
                               output_file = tempfile(fileext = ".html")),
                 "Pandoc")
  } else {
    sortie <- render_report(parametres, rmd = modele,
                            output_file = tempfile(fileext = ".html"))
    expect_true(file.exists(sortie))
    expect_gt(file.info(sortie)$size, 1000)
  }
  expect_error(render_report(parametres, rmd = "inexistant.Rmd"), "introuvable")
})
