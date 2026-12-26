test_that("orf_cds filtre par longueur et oriente les brins", {
  dna <- DNAString("ATGAAATAACCCGGGATGAAATAA")
  orfs <- find_orfs(dna, min_aa = 1L)
  cds <- orf_cds(orfs, dna, min_aa = 1L)
  expect_s4_class(cds, "DNAStringSet")
  expect_equal(length(cds), nrow(orfs))
  expect_equal(names(cds), orfs$orf_id)

  # Un ORF compris dans une séquence plus grande démarre par ATG.
  grand <- DNAString(paste0(strrep("C", 50), "ATGAAATAACCCGGG", strrep("C", 50)))
  orfs_grand <- find_orfs(grand, min_aa = 1L, strands = "+")
  cds_grand <- orf_cds(orfs_grand, grand, min_aa = 1L)
  expect_true(all(startsWith(as.character(cds_grand), "ATG")))

  expect_equal(length(orf_cds(orfs, dna, min_aa = 1000L)), 0L)
})

test_that("propriété RSCU : la somme par acide aminé vaut le nombre de codons synonymes", {
  chemin <- data_path("examples", "ecoli.fasta")
  skip_if_not(file.exists(chemin), "ecoli.fasta absent")
  dna <- read_fasta_file(chemin)[[1L]]
  orfs <- find_orfs(dna, min_aa = 100L)
  cds <- orf_cds(orfs, dna, min_aa = 100L)
  usage <- codon_usage(cds)

  expect_named(usage, c("AA", "codon", "eff", "freq", "RSCU"))
  expect_gt(nrow(usage), 0L)

  # seqinr nomme les acides aminés en 3 lettres (« Met ») : on les ramène à
  # une lettre pour les recouper avec la table de Biostrings.
  code <- Biostrings::GENETIC_CODE
  for (aa3 in unique(usage$AA)) {
    aa1 <- seqinr::a(aa3)
    n_synonymes <- sum(code == aa1)
    somme <- sum(usage$RSCU[usage$AA == aa3], na.rm = TRUE)
    expect_equal(somme, n_synonymes, tolerance = 1e-8, info = aa3)
  }
})

test_that("le comptage vectorisé est identique à seqinr::uco", {
  dna <- DNAString("ATGAAATTTTGGTAACCATGGCCGATTAGATGCCCGGGAAACCCTAG")
  bases <- .cds_en_bases(DNAStringSet(c(s1 = as.character(dna))))
  reference <- seqinr::uco(bases, index = "rscu", as.data.frame = TRUE)
  rapide <- .uco_vectorise(bases)
  expect_equal(rapide$AA, as.character(reference$AA))
  expect_equal(rapide$codon, as.character(reference$codon))
  expect_equal(rapide$eff, as.integer(reference$eff))
  expect_equal(rapide$freq, as.numeric(reference$freq))
  expect_equal(rapide$RSCU, as.numeric(reference$RSCU))
})

test_that("GC1, GC2 et GC3 sont cohérents avec un comptage manuel", {
  cds <- DNAStringSet(c(s1 = "ATGGCTTAA"))
  gc <- gc_by_codon_position(cds)
  expect_equal(gc$position, c("GC1", "GC2", "GC3"))
  # Codons : ATG GCT TAA -> positions 1 : A G T ; 2 : T C A ; 3 : G T A.
  expect_equal(gc$gc_pct, 100 * c(1/3, 1/3, 1/3))

  vide <- gc_by_codon_position(DNAStringSet())
  expect_equal(vide$position, c("GC1", "GC2", "GC3"))
  expect_true(all(is.na(vide$gc_pct)))
})

test_that("translate_frame et seqinr::translate sont équivalents sur 3 CDS", {
  cds <- c("ATGAAATTTTGGTAA", "ATGGCTAGCTGCGATTAA", "ATGCCCGGGAAACCCTAG")
  for (s in cds) {
    dna <- DNAString(s)
    via_biostrings <- sub("[*]$", "", as.character(translate_frame(dna)))
    via_seqinr <- paste(seqinr::translate(seqinr::s2c(s), frame = 0, sens = "F",
                                         numcode = 1), collapse = "")
    via_seqinr <- sub("[*]$", "", via_seqinr)
    expect_equal(via_biostrings, via_seqinr)
  }
})

test_that("masse moléculaire, pI et composition d'une protéine", {
  prop <- protein_properties(AAString("MKWFAV"))
  expect_named(prop, c("mw_da", "pI", "composition"))
  expect_equal(prop$mw_da, as.numeric(seqinr::pmw(seqinr::s2c("MKWFAV"))))
  expect_gt(prop$mw_da, 700)
  expect_true(prop$pI > 0 && prop$pI < 14)
  expect_equal(nrow(prop$composition), 6L)
  expect_false("*" %in% prop$composition$aa)

  # Les stops et X sont ignorés ; une protéine vide ne provoque pas d'erreur.
  expect_equal(protein_properties(AAString("MK*XW"))$composition,
               protein_properties(AAString("MKW"))$composition)
  vide <- protein_properties(AAString("*X"))
  expect_true(is.na(vide$mw_da))
  expect_true(is.na(vide$pI))
})

test_that("le pI encadre la charge nulle", {
  for (prot in c("MKWFAV", "ACDEFGHIKLMNPQRSTVWY", "RRRKKK")) {
    pi <- protein_pi(prot)
    expect_lt(abs(.charge_nette(table(strsplit(prot, "")[[1]]), pi)), 1e-4)
  }
})

test_that("les graphiques de codons sont construits sans erreur", {
  cds <- DNAStringSet(c(s1 = "ATGGCTAGCTGCGATTAA", s2 = "ATGCCCGGGAAACCCTAG"))
  expect_s3_class(plot_rscu(codon_usage(cds)), "ggplot")
  expect_s3_class(plot_gc_codon(gc_by_codon_position(cds)), "ggplot")
  expect_s3_class(plot_rscu(codon_usage(DNAStringSet())), "ggplot")
})

test_that("usage de codons sur E. coli en moins de 10 s et graphiques produits", {
  chemin <- data_path("examples", "ecoli.fasta")
  skip_if_not(file.exists(chemin), "ecoli.fasta absent")
  dna <- read_fasta_file(chemin)[[1L]]
  # La recherche d'ORFs appartient à l'onglet ORFs : on ne chronomètre que
  # les statistiques de codons et les graphiques.
  orfs <- find_orfs(dna, min_aa = 100L)
  temps <- system.time({
    cds <- orf_cds(orfs, dna, min_aa = 100L)
    usage <- codon_usage(cds)
    gc <- gc_by_codon_position(cds)
    p1 <- plot_rscu(usage)
    p2 <- plot_gc_codon(gc)
  })[["elapsed"]]
  expect_lt(temps, 10)
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
})
