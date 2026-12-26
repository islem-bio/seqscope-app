test_that("une séquence collée sans en-tête est acceptée et normalisée", {
  set <- read_fasta_text("atgcaatgc")
  expect_s4_class(set, "DNAStringSet")
  expect_equal(length(set), 1L)
  expect_equal(names(set), "sequence_collee")
  expect_equal(as.character(set[[1L]]), "ATGCAATGC")
})

test_that("un FASTA multi-enregistrements conserve les noms et le résumé", {
  txt <- c(">seq1 premier", "ATGAAATAA", ">seq2 second", "GGGCCCTT")
  set <- read_fasta_text(txt)
  expect_equal(length(set), 2L)
  expect_equal(names(set), c("seq1 premier", "seq2 second"))

  resume <- seq_summary(set)
  expect_named(resume, c("id", "description", "length_bp", "n_A", "n_C", "n_G",
                         "n_T", "n_other", "gc_pct", "n_pct"))
  expect_equal(resume$length_bp, c(9L, 8L))
  expect_equal(resume$gc_pct[1L], 100 * 1 / 9)
})

test_that("les entrées invalides produisent des messages clairs", {
  expect_error(read_fasta_text("   "), "vide")
  expect_error(read_fasta_text("MKWVFAV"), "protéine")

  vide <- tempfile(fileext = ".fasta")
  writeLines(character(0), vide)
  on.exit(unlink(vide), add = TRUE)
  expect_error(read_fasta_file(vide), "vide")

  non_fasta <- tempfile(fileext = ".fasta")
  writeLines("ceci n'est pas une séquence ADN", non_fasta)
  on.exit(unlink(non_fasta), add = TRUE)
  expect_error(read_fasta_file(non_fasta), "protéine")

  expect_error(read_fasta_file(tempfile(fileext = ".fasta")), "introuvable")
})

test_that("une séquence ARN est convertie en ADN et signalée", {
  set <- read_fasta_text(">arn\nAUGAAAUAG")
  expect_equal(as.character(set[[1L]]), "ATGAAATAG")
  expect_true(isTRUE(attr(set, "rna_converted")))
  expect_true(any(grepl("ARN", validate_dna(set)$warnings)))
})

test_that("les caractères d'alignement sont nettoyés et signalés", {
  set <- read_fasta_text(">aligne\nATG-AAAT--AG.3")
  expect_equal(as.character(set[[1L]]), "ATGAAATAG")
  expect_equal(attr(set, "invalid_removed"), 5L)
  validation <- validate_dna(set)
  expect_true(validation$ok)
  expect_true(any(grepl("caractère\\(s\\) non valide\\(s\\)", validation$warnings)))

  # La traduction doit rester possible après le nettoyage.
  expect_equal(as.character(translate_frame(set[[1L]])), "MK*")
})

test_that("validate_dna sépare erreurs et avertissements", {
  court <- Biostrings::DNAStringSet(c(court = "ATGC"))
  validation <- validate_dna(court)
  expect_true(validation$ok)
  expect_length(validation$errors, 0L)
  expect_true(any(grepl("courte", validation$warnings)))

  ambigu <- Biostrings::DNAStringSet(c(
    ambigu = paste0(strrep("N", 20), strrep("A", 80))
  ))
  expect_true(any(grepl("10 %", validate_dna(ambigu)$warnings)))

  expect_false(validate_dna(NULL)$ok)
})

test_that("seq_summary renvoie une table vide complète", {
  vide <- seq_summary(NULL)
  expect_equal(nrow(vide), 0L)
  expect_named(vide, c("id", "description", "length_bp", "n_A", "n_C", "n_G",
                       "n_T", "n_other", "gc_pct", "n_pct"))
  expect_type(vide$length_bp, "integer")
  expect_type(vide$gc_pct, "double")
})

test_that("les exemples sont listés et chargés", {
  exemples <- list_examples(data_path("examples"))
  expect_gt(length(exemples), 0L)
  expect_true(all(file.exists(exemples)))

  # Par libellé complet, par nom court et par chemin.
  attendu <- unname(exemples[[1L]])
  expect_equal(names(load_example(names(exemples)[1L], data_path("examples"))),
               names(load_example(attendu, data_path("examples"))))
  court <- tools::file_path_sans_ext(basename(attendu))
  expect_equal(as.character(load_example(court, data_path("examples"))),
               as.character(load_example(attendu, data_path("examples"))))
  expect_error(load_example("inexistant.fasta", data_path("examples")), "inconnu")
})

test_that("un fichier uploadé est conservé localement et retrouvé dans la liste", {
  dossier <- tempfile("uploads-")
  on.exit(unlink(dossier, recursive = TRUE), add = TRUE)
  source_fasta <- tempfile(fileext = ".fasta")
  writeLines(c(">local", "ATGAAATAA"), source_fasta)
  on.exit(unlink(source_fasta), add = TRUE)

  premier <- save_uploaded_fasta(source_fasta, "mon génome.fasta", dir = dossier)
  expect_equal(premier$label, "Local : mon_genome.fasta")
  expect_true(file.exists(premier$path))
  expect_equal(as.character(read_fasta_file(premier$path)[[1L]]), "ATGAAATAA")
  expect_true(premier$label %in% names(list_local_examples(dossier)))

  # Un second fichier du même nom ne remplace pas le premier.
  second <- save_uploaded_fasta(source_fasta, "mon genome.fasta", dir = dossier)
  expect_equal(second$label, "Local : mon_genome_1.fasta")
  expect_length(list_local_examples(dossier), 2L)

  # Le fichier local se recharge par son libellé ou par son nom court.
  expect_equal(as.character(load_example(premier$label, uploads = dossier)[[1L]]),
               "ATGAAATAA")
  expect_equal(as.character(load_example("mon_genome", uploads = dossier)[[1L]]),
               "ATGAAATAA")
})

test_that("SARS-CoV-2 : longueur, composition et GC de référence", {
  chemin <- data_path("examples", "sars2.fasta")
  skip_if_not(file.exists(chemin), "sars2.fasta absent")

  set <- read_fasta_file(chemin)
  expect_equal(as.integer(Biostrings::width(set)), 29903L)

  resume <- seq_summary(set)
  expect_equal(resume$n_A, 8954L)
  expect_equal(resume$n_C, 5492L)
  expect_equal(resume$n_G, 5863L)
  expect_equal(resume$n_T, 9594L)
  expect_equal(round(resume$gc_pct, 2), 37.97)
})
