test_that("un ORF jouet simple est détecté avec les bonnes coordonnées", {
  orfs <- find_orfs(Biostrings::DNAString("ATGAAATAA"), min_aa = 1L, strands = "+")
  expect_equal(nrow(orfs), 1L)
  expect_named(orfs, .colonnes_orf)
  expect_equal(orfs$strand, "+")
  expect_equal(orfs$frame, 1L)
  expect_equal(orfs$frame_label, "+1")
  expect_equal(orfs$start, 1L)
  expect_equal(orfs$end, 9L)
  expect_equal(orfs$length_aa, 2L)
  expect_equal(orfs$protein, "MK")
  expect_true(orfs$complete)
})

test_that("un ORF sur le brin - est ramené sur le brin direct", {
  dna <- Biostrings::reverseComplement(Biostrings::DNAString("ATGAAATAA"))
  orfs <- find_orfs(dna, min_aa = 1L, strands = "-")
  expect_equal(nrow(orfs), 1L)
  expect_equal(orfs$strand, "-")
  expect_equal(orfs$frame_label, "-1")
  expect_equal(orfs$start, 1L)
  expect_equal(orfs$end, 9L)
  expect_equal(orfs$protein, "MK")
})

test_that("le mode imbriqué conserve plusieurs départs d'un même stop", {
  dna <- Biostrings::DNAString("ATGATGAAATAA")
  simple <- find_orfs(dna, min_aa = 1L, strands = "+")
  expect_equal(nrow(simple), 1L)
  expect_equal(simple$start, 1L)
  expect_equal(simple$length_aa, 3L)

  imbriques <- find_orfs(dna, min_aa = 1L, strands = "+", nested = TRUE)
  expect_equal(nrow(imbriques), 2L)
  expect_equal(sort(imbriques$start), c(1L, 4L))
})

test_that("les ORFs partiels sont optionnels", {
  dna <- Biostrings::DNAString("ATGAAAAAA")
  expect_equal(nrow(find_orfs(dna, min_aa = 1L, strands = "+")), 0L)
  partiel <- find_orfs(dna, min_aa = 1L, strands = "+", include_partial = TRUE)
  expect_equal(nrow(partiel), 1L)
  expect_false(partiel$complete)
  expect_equal(partiel$length_aa, 3L)
  expect_true(is.na(partiel$stop_codon))
})

test_that("aucun ORF renvoie une table vide complète", {
  orfs <- find_orfs(Biostrings::DNAString(paste(rep("ATG", 200), collapse = "")),
                    min_aa = 1000L)
  expect_equal(nrow(orfs), 0L)
  expect_named(orfs, .colonnes_orf)
})

test_that("les propriétés des ORFs sont vraies sur SARS-CoV-2", {
  chemin <- data_path("examples", "sars2.fasta")
  skip_if_not(file.exists(chemin), "sars2.fasta absent")
  dna <- read_fasta_file(chemin)[[1L]]
  orfs <- find_orfs(dna, min_aa = 50L, strands = "+")

  expect_gt(nrow(orfs), 0L)
  expect_true(all(orfs$start < orfs$end))
  expect_true(all((orfs$end - orfs$start + 1L) %% 3L == 0L))
  expect_true(all(orfs$length_nt == 3L * (orfs$length_aa + 1L)))
  expect_false(any(grepl("[*]", orfs$protein, fixed = TRUE)))
  expect_true(all(substring(orfs$protein, 1L, 1L) == "M"))
})

test_that("les ORFs structuraux de SARS-CoV-2 sont retrouvés", {
  chemin <- data_path("examples", "sars2.fasta")
  skip_if_not(file.exists(chemin), "sars2.fasta absent")
  dna <- read_fasta_file(chemin)[[1L]]
  orfs <- find_orfs(dna, min_aa = 50L, strands = "+")

  for (fin in c(25384L, 26472L, 27191L, 29533L)) {
    expect_true(any(orfs$end == fin), info = paste("ORF se terminant en", fin))
  }
  s <- orfs[which.max(orfs$end == 25384L), ]
  expect_true(grepl("MFVFLVLLPLVSSQCVNLT", s$protein, fixed = TRUE))
})

test_that("les statistiques et l'export FASTA sont cohérents", {
  dna <- Biostrings::DNAString("ATGAAATAACCCGGGATGAAATAA")
  orfs <- find_orfs(dna, min_aa = 1L)
  stats <- orf_stats(orfs, length(dna))
  expect_equal(stats$n, nrow(orfs))
  expect_lte(stats$coding_fraction, 1)

  prot <- orf_to_fasta(orfs, dna, "protein")
  expect_equal(length(prot), nrow(orfs))
  expect_equal(names(prot), orfs$orf_id)
  nuc <- orf_to_fasta(orfs, dna, "nucleotide")
  expect_equal(as.character(nuc[[1L]]), as.character(
    XVector::subseq(dna, start = orfs$start[1L], end = orfs$end[1L])
  ))
})

test_that("les graphiques ORF sont construits sans erreur", {
  dna <- Biostrings::DNAString("ATGAAATAACCCGGGATGAAATAA")
  orfs <- find_orfs(dna, min_aa = 1L)
  expect_s3_class(plot_orf_map(orfs, length(dna)), "ggplot")
  expect_s3_class(plot_orf_hist(orfs), "ggplot")
  expect_s3_class(plot_orf_frames(orfs), "ggplot")
})
