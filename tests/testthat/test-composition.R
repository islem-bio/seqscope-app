test_that("le GC % suit la définition unique et ignore les ambiguïtés", {
  expect_equal(gc_content(Biostrings::DNAString("ATGC")), 50)
  expect_equal(gc_content(Biostrings::DNAString("GGGG")), 100)
  expect_equal(gc_content(Biostrings::DNAString("ATAT")), 0)
  expect_equal(gc_content(Biostrings::DNAString("ATGCNN")), 50)
  expect_equal(gc_content(Biostrings::DNAString("ATGCNN"), ignore_ambiguous = FALSE),
               100 * 2 / 6)
})

test_that("le GC % recoupe seqinr sur 10 000 pb aléatoires", {
  set.seed(1)
  dna <- Biostrings::DNAString(paste(sample(c("A", "C", "G", "T"), 10000,
                                            replace = TRUE), collapse = ""))
  reference <- 100 * seqinr::GC(seqinr::s2c(as.character(dna)))
  expect_lt(abs(gc_content(dna) - reference), 1e-6)
})

test_that("base_composition renvoie les cinq catégories", {
  comp <- base_composition(Biostrings::DNAString("AACCGGTTN"))
  expect_equal(comp$base, c("A", "C", "G", "T", "Autres"))
  expect_equal(comp$count, c(2, 2, 2, 2, 1))
  expect_equal(round(sum(comp$pct), 6), 100)
})

test_that("suggest_window borne la taille de fenêtre", {
  expect_equal(suggest_window(100), 100L)
  expect_equal(suggest_window(1000), 100L)
  expect_equal(suggest_window(1000000), 10000L)
  expect_equal(suggest_window(4000000), 10000L)
  expect_equal(suggest_window(29903), 598L)
})

test_that("gc_windows décime, trie et gère une fenêtre trop grande", {
  dna <- Biostrings::DNAString(paste(rep(c("A", "C", "G", "T"), 2000), collapse = ""))
  w <- gc_windows(dna, window = 100L, max_points = 100L)
  expect_named(w, c("pos", "gc_pct"))
  expect_lte(nrow(w), 101L)
  expect_equal(w$pos, sort(w$pos))
  expect_false(anyNA(w$gc_pct))

  expect_warning(w2 <- gc_windows(dna, window = 100000L), "réduite")
  expect_equal(nrow(w2), 1L)
  expect_equal(w2$pos, 4000L)
})

test_that("gc_skew fournit un skew cumulé sans NA", {
  dna <- Biostrings::DNAString(paste(rep(c("A", "C", "G", "T"), 500), collapse = ""))
  s <- gc_skew(dna, window = 100L)
  expect_named(s, c("pos", "skew", "cum_skew"))
  expect_equal(s$pos, sort(s$pos))
  expect_false(anyNA(s$cum_skew))
  expect_equal(nrow(s), 20L)
})

test_that("les valeurs de référence des génomes sont retrouvées", {
  sars <- data_path("examples", "sars2.fasta")
  if (file.exists(sars)) {
    dna <- read_fasta_file(sars)[[1L]]
    expect_equal(round(gc_content(dna), 2), 37.97)
  }

  ecoli <- data_path("examples", "ecoli.fasta")
  if (file.exists(ecoli)) {
    dna <- read_fasta_file(ecoli)[[1L]]
    expect_lt(abs(gc_content(dna) - 50.8), 0.1)
  }
})

test_that("les graphiques de composition sont construits sans erreur", {
  dna <- Biostrings::DNAString("ATGCAAGCTTATGCAAGCTT")
  comp <- base_composition(dna)
  w <- gc_windows(dna, window = 4L)
  s <- gc_skew(dna, window = 4L)
  expect_s3_class(plot_base_composition(comp), "ggplot")
  expect_s3_class(plot_gc_windows(w, gc_content(dna)), "ggplot")
  expect_s3_class(plot_gc_skew(s), "ggplot")
})
