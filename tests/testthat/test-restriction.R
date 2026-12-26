test_that("le catalogue contient 40 enzymes avec des colonnes dérivées", {
  e <- load_enzymes(data_path("enzymes.csv"))
  expect_equal(nrow(e), 40L)
  expect_true(all(c("enzyme", "site", "cut_top", "cut_bottom", "site_len",
                    "overhang_nt", "overhang", "palindromic") %in% names(e)))
  ecori <- e[e$enzyme == "EcoRI", ]
  expect_equal(ecori$overhang_nt, 4L)
  expect_equal(ecori$overhang, "5' (4 nt)")
  expect_true(ecori$palindromic)
  expect_false(e[e$enzyme == "BsaI", ]$palindromic)
  expect_equal(e[e$enzyme == "SmaI", ]$overhang, "franc")
  expect_equal(e[e$enzyme == "PstI", ]$overhang, "3' (4 nt)")
})

test_that("EcoRI est trouvé avec les bonnes coordonnées et coupures", {
  e <- load_enzymes(data_path("enzymes.csv"))
  s <- find_sites(DNAString("AAGAATTCAA"), e[e$enzyme == "EcoRI", ])
  expect_named(s, .colonnes_site)
  expect_equal(nrow(s), 1L)
  expect_equal(s$strand, "+")
  expect_equal(s$start, 3L)
  expect_equal(s$end, 8L)
  expect_equal(s$cut_after, 3L)
  expect_equal(cut_positions(s, 10L), 3L)
  expect_equal(nrow(find_sites(DNAString("AAGAATTCAA"), e[e$enzyme == "BamHI", ])), 0L)
})

test_that("la digestion linéaire produit des fragments qui somment à la longueur", {
  e <- load_enzymes(data_path("enzymes.csv"))
  dna <- DNAString("AAGAATTCAAAGATCCCTTAAGCTT")
  s <- find_sites(dna, e[e$enzyme %in% c("EcoRI", "BamHI", "HindIII"), ])
  p <- cut_positions(s, length(dna))
  f <- digest_fragments(length(dna), p, site_df = s)
  expect_named(f, .colonnes_fragment)
  expect_equal(nrow(f), length(p) + 1L)
  expect_equal(sum(f$length_bp), length(dna))
  expect_equal(f$length_bp, f$end - f$start + 1L)
  expect_equal(f$left_end[1L], "début")
  expect_equal(f$right_end[nrow(f)], "fin")
})

test_that("les sites sur le brin - et les enzymes non palindromiques sont gérés", {
  e <- load_enzymes(data_path("enzymes.csv"))
  bsa <- e[e$enzyme == "BsaI", ]
  s <- find_sites(DNAString("AAAAAGGTCTCTAAAAAAAAAA"), bsa)
  expect_equal(s$strand, "+")
  expect_equal(s$start, 6L)
  s2 <- find_sites(reverseComplement(DNAString("AAAAAGGTCTCTAAAAAAAAAA")), bsa)
  expect_equal(s2$strand, "-")
  expect_equal(s2$end, 17L)
})

test_that("les codes IUPAC sont reconnus (BstEII) et HincII est palindromique", {
  e <- load_enzymes(data_path("enzymes.csv"))
  expect_equal(nrow(find_sites(DNAString("GGTAACCGGTCACC"), e[e$enzyme == "BstEII", ])), 2L)
  hinc <- e[e$enzyme == "HincII", ]
  expect_true(hinc$palindromic)
  expect_equal(nrow(find_sites(DNAString("GTCGAC"), hinc)), 1L)
  expect_equal(nrow(find_sites(DNAString("GTAAAC"), hinc)), 0L)
})

test_that("un site à cheval sur l'origine est détecté si la séquence est circulaire", {
  e <- load_enzymes(data_path("enzymes.csv"))
  dna <- DNAString(paste0("ATTC", strrep("A", 20), "GA"))
  expect_equal(nrow(find_sites(dna, e[e$enzyme == "EcoRI", ])), 0L)
  s <- find_sites(dna, e[e$enzyme == "EcoRI", ], circular = TRUE)
  expect_equal(nrow(s), 1L)
  expect_true(s$start > s$end)
  p <- cut_positions(s, length(dna), circular = TRUE)
  f <- digest_fragments(length(dna), p, circular = TRUE, site_df = s)
  expect_equal(sum(f$length_bp), length(dna))
})

test_that("les coupures en position 0 (MboI en début de séquence) sont ignorées", {
  e <- load_enzymes(data_path("enzymes.csv"))
  dna <- DNAString("GATCGATC")
  s <- find_sites(dna, e[e$enzyme == "MboI", ])
  expect_equal(nrow(s), 2L)
  expect_equal(s$cut_after, c(0L, 4L))
  expect_equal(cut_positions(s, length(dna)), 4L)
  f <- digest_fragments(length(dna), cut_positions(s, length(dna)), site_df = s)
  expect_equal(nrow(f), 2L)
  expect_equal(sum(f$length_bp), length(dna))
})

test_that("les valeurs de référence lambda et pUC19 sont retrouvées", {
  e <- load_enzymes(data_path("enzymes.csv"))
  lambda <- data_path("examples", "lambda.fasta")
  if (file.exists(lambda)) {
    dna <- read_fasta_file(lambda)[[1L]]
    s <- find_sites(dna, e[e$enzyme == "EcoRI", ])
    f <- digest_fragments(length(dna), cut_positions(s, length(dna)))
    expect_equal(sort(f$length_bp),
                 c(3530L, 4878L, 5643L, 5804L, 7421L, 21226L))

    sh <- find_sites(dna, e[e$enzyme == "HindIII", ])
    expect_equal(nrow(sh), 6L)
    sites_seq <- as.character(Biostrings::Views(dna, start = sh$start, width = 6L))
    expect_true(all(sites_seq == "AAGCTT"))
    expect_equal(sh$cut_after, sh$start)
  }

  puc <- data_path("examples", "puc19.fasta")
  if (file.exists(puc)) {
    dna <- read_fasta_file(puc)[[1L]]
    sel <- e[e$enzyme %in% c("EcoRI", "SacI", "KpnI", "SmaI", "BamHI", "XbaI",
                             "SalI", "PstI", "SphI", "HindIII"), ]
    s <- find_sites(dna, sel, circular = TRUE)
    resume <- enzyme_summary(s, sel)
    expect_equal(nrow(resume), 10L)
    expect_true(all(resume$n_sites == 1L))
    expect_true(all(resume$unique_cutter))
  }
})

test_that("les tables vides respectent le contrat", {
  expect_named(.site_vide(), .colonnes_site)
  expect_equal(nrow(.site_vide()), 0L)
  expect_named(.fragment_vide(), .colonnes_fragment)
  expect_equal(nrow(.fragment_vide()), 0L)
  expect_named(.resume_enzyme_vide(), .colonnes_resume_enzyme)
  expect_equal(nrow(.resume_enzyme_vide()), 0L)
})

test_that("les graphiques de restriction sont construits sans erreur", {
  e <- load_enzymes(data_path("enzymes.csv"))
  dna <- DNAString("AAGAATTCAAAGATCCCTTAAGCTT")
  s <- find_sites(dna, e)
  f <- digest_fragments(length(dna), cut_positions(s, length(dna)))
  expect_s3_class(plot_virtual_gel(list("EcoRI" = f$length_bp)), "ggplot")
  expect_s3_class(plot_site_map(s, length(dna)), "ggplot")
})
