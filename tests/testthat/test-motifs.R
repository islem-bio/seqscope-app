test_that("GAATTC donne les mêmes positions que le site EcoRI", {
  dna <- DNAString("AAGAATTCAA")
  df <- find_motif(dna, "GAATTC")
  expect_named(df, .colonnes_motif)
  expect_equal(nrow(df), 1L)
  expect_equal(df$strand, "+")
  expect_equal(df$start, 3L)
  expect_equal(df$end, 8L)
  expect_equal(df$n_mismatch, 0L)
  expect_equal(df$matched_seq, "GAATTC")
})

test_that("les codes IUPAC sont reconnus sans doublon palindromique", {
  dna <- DNAString("GGTAACCGGTCACC")
  df <- find_motif(dna, "GGTNACC", both_strands = TRUE)
  expect_equal(sort(df$start), c(1L, 8L))
  expect_true(all(df$strand == "+"))

  # TATAWAW : W = A ou T.
  dna2 <- DNAString("TATAAATATATTTTATAWT")
  df2 <- find_motif(dna2, "TATAWAW")
  expect_gt(nrow(df2), 0L)
  expect_true(all(substring(df2$matched_seq, 5L, 5L) %in% c("A", "T")))
})

test_that("un mésappariement est toléré et compté", {
  dna <- DNAString("GAATTCAAAAGAATTGAAAA")
  strict <- find_motif(dna, "GAATTC", max_mismatch = 0L, both_strands = FALSE)
  expect_equal(strict$start, 1L)
  souple <- find_motif(dna, "GAATTC", max_mismatch = 1L, both_strands = FALSE)
  expect_equal(souple$start, c(1L, 11L))
  expect_equal(souple$n_mismatch, c(0L, 1L))
  expect_equal(souple$matched_seq, c("GAATTC", "GAATTG"))
})

test_that("la recherche sur le brin - ramène les coordonnées au brin direct", {
  dna <- DNAString("AAAAGATCCAAAA")
  df <- find_motif(dna, "GGATCT", both_strands = TRUE)
  expect_equal(nrow(df), 1L)
  expect_equal(df$strand, "-")
  expect_equal(df$start, 4L)
  expect_equal(df$end, 9L)
  expect_equal(df$matched_seq, "AGATCC")
})

test_that("plusieurs motifs sont acceptés et séparés dans la colonne motif", {
  dna <- DNAString("ATGGTAAATGCTAGATGA")
  df <- find_motif(dna, "ATG,TAA,TGA", both_strands = FALSE)
  expect_true(all(c("ATG", "TAA", "TGA") %in% df$motif))
  expect_equal(sort(df$start[df$motif == "ATG"]), c(1L, 8L, 15L))
  expect_error(parse_motifs(paste(rep("ATG", 11L), collapse = ",")), "10 motifs")
})

test_that("mode regex : chevauchements et expression invalide", {
  dna <- DNAString("AAAAA")
  df <- find_motif(dna, "AA", mode = "regex")
  expect_equal(df$start, 1:4)
  expect_equal(df$n_mismatch, rep(0L, 4L))
  expect_error(find_motif(dna, "(", mode = "regex"), "Expression régulière invalide")
})

test_that("entrées invalides : message clair et table vide", {
  dna <- DNAString("ATGCCC")
  expect_equal(nrow(find_motif(dna, "")), 0L)
  expect_named(find_motif(dna, ""), .colonnes_motif)
  expect_error(find_motif(dna, "ATGNNNNNNNN"), "plus long")
  expect_error(find_motif(dna, "MKWVF"), "invalide")
})

test_that("l'attendu suit la formule du modèle d'ordre 0", {
  dna <- DNAString("ATGCCC")
  # p(A)=1/6, p(T)=1/6, p(G)=1/6 ; ATG non palindromique -> x2.
  attendu <- expected_hits(dna, "ATG", both_strands = TRUE)
  expect_equal(unname(attendu), 2 * (6L - 3L + 1L) * (1/6)^3, tolerance = 1e-6)
  pal <- expected_hits(dna, "CG", both_strands = TRUE)
  expect_equal(unname(pal), (6L - 2L + 1L) * (1/6) * (3/6))
})

test_that("recherche d'un motif de 6 pb sur E. coli en moins de 5 s", {
  chemin <- data_path("examples", "ecoli.fasta")
  skip_if_not(file.exists(chemin), "ecoli.fasta absent")
  dna <- read_fasta_file(chemin)[[1L]]
  temps <- system.time(df <- find_motif(dna, "GAATTC"))[["elapsed"]]
  expect_lt(temps, 5)
  expect_gt(nrow(df), 0L)
  expect_true(all(df$start <= df$end))
})

test_that("les graphiques de motifs sont construits sans erreur", {
  dna <- DNAString("AAGAATTCAAAGAATTCGATC")
  df <- find_motif(dna, "GAATTC,GATC")
  expect_s3_class(plot_motif_positions(df, length(dna)), "ggplot")
  expect_s3_class(plot_motif_density(df, length(dna)), "ggplot")
})
