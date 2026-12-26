test_that("la transcription respecte le brin codant ou matrice", {
  dna <- Biostrings::DNAString("ATGAAATAG")
  expect_equal(as.character(transcribe(dna, "coding")), "AUGAAAUAG")
  expect_equal(as.character(transcribe(dna, "template")), "CUAUUUCAU")
  expect_equal(as.character(revcomp(dna)), "CTATTTCAT")
})

test_that("les six cadres donnent les séquences attendues", {
  frames <- translate_six_frames(Biostrings::DNAString("ATGAAATAG"))
  expect_equal(names(frames), c("+1", "+2", "+3", "-1", "-2", "-3"))
  expect_equal(as.character(frames[["+1"]]), "MK*")
  expect_equal(as.character(frames[["+2"]]), "*N")
  expect_equal(as.character(frames[["+3"]]), "EI")
  expect_equal(as.character(frames[["-1"]]), "LFH")
  expect_equal(as.character(frames[["-2"]]), "YF")
  expect_equal(as.character(frames[["-3"]]), "IS")
})

test_that("chaque libellé du sélecteur de code génétique est un code Biostrings", {
  # Les valeurs (et non les noms) sont envoyées par le navigateur : elles
  # doivent être des identifiants numériques acceptés par getGeneticCode.
  expect_true(all(grepl("^[0-9]+$", GENETIC_CODES)))
  for (code in unname(GENETIC_CODES)) {
    table <- Biostrings::getGeneticCode(code)
    expect_type(table, "character")
    expect_length(table, 64L)
    expect_gte(sum(table == "*"), 1L)  # le nombre de stops varie selon le code
  }
  expect_true("Standard" %in% names(GENETIC_CODES))
  expect_equal(unname(GENETIC_CODES[["Standard"]]), "1")
})

test_that("les codes génétiques et les codons ambigus sont gérés", {
  dna <- Biostrings::DNAString("TGAAAA")
  expect_equal(as.character(translate_frame(dna, genetic_code = "1")), "*K")
  expect_equal(as.character(translate_frame(dna, genetic_code = "2")), "WK")
  expect_equal(as.character(translate_frame(Biostrings::DNAString("ATGNNNTAA"))), "MX*")
})

test_that("les caractères non IUPAC ne font pas échouer la traduction", {
  # Un FASTA aligné peut contenir des tirets : ils deviennent des codons flous.
  dna <- Biostrings::DNAString("ATG---TAG")
  expect_equal(as.character(translate_frame(dna)), "MX*")
  expect_equal(as.character(transcribe(dna, "coding")), "AUGNNNUAG")
  expect_equal(length(translate_six_frames(dna)), 6L)
})

test_that("une séquence trop courte renvoie une protéine vide", {
  expect_equal(as.character(translate_frame(Biostrings::DNAString("AT"))), "")
  expect_equal(as.character(translate_frame(Biostrings::DNAString("ATG"))), "M")
})

test_that("le formatage et la composition des acides aminés sont corrects", {
  lignes <- format_sequence(Biostrings::AAString("MKVFAVKVLF"), width = 6, block = 3)
  expect_length(lignes, 2L)
  expect_true(grepl("^[[:space:]]*1 MKV FAV", lignes[1L]))

  comp <- aa_composition(Biostrings::AAString("MKW*M"))
  expect_equal(comp$aa, c("K", "M", "W"))
  expect_equal(comp$count, c(1L, 2L, 1L))
  expect_equal(nrow(aa_composition(Biostrings::AAString("*"))), 0L)
})

test_that("le gène S de SARS-CoV-2 se traduit correctement", {
  chemin <- data_path("examples", "sars2.fasta")
  skip_if_not(file.exists(chemin), "sars2.fasta absent")
  dna <- read_fasta_file(chemin)[[1L]]
  segment <- XVector::subseq(dna, start = 21563L, end = 25384L)
  prot <- translate_frame(segment)
  expect_equal(length(prot) - 1L, 1273L)
  expect_true(startsWith(as.character(prot), "MFVFLVLLPL"))
  expect_true(grepl("[*]$", as.character(prot)))
})
