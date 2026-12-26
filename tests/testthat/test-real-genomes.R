# Tests sur les génomes réels de la section 8 du plan.
# Les fichiers absents sont ignorés ; SEQSCOPE_FAST=1 ignore les tests lents.

rapide <- function() identical(Sys.getenv("SEQSCOPE_FAST"), "1")

genome_path <- function(nom) data_path("examples", nom)

charger_genome <- function(nom) {
  chemin <- genome_path(nom)
  skip_if_not(file.exists(chemin), paste(nom, "absent"))
  read_fasta_file(chemin)[[1L]]
}

test_that("les longueurs des cinq génomes d'exemple sont exactes", {
  attendus <- c(sars2.fasta = 29903L, ecoli.fasta = 4641652L, phix174.fasta = 5386L,
                lambda.fasta = 48502L, puc19.fasta = 2686L)
  for (nom in names(attendus)) {
    dna <- charger_genome(nom)
    expect_equal(length(dna), attendus[[nom]], info = nom)
  }
})

test_that("les GC % de référence sont retrouvés", {
  # pUC19 : le plan indique « ≈ 52 » mais L09137.2 donne 50,63 % (GC recoupé
  # avec seqinr) : c'est la valeur du plan qui est approximative.
  attendus <- c(sars2.fasta = 37.97, ecoli.fasta = 50.8, phix174.fasta = 45,
                lambda.fasta = 50, puc19.fasta = 50.63)
  tolerances <- c(sars2.fasta = 0.01, ecoli.fasta = 0.5, phix174.fasta = 1,
                  lambda.fasta = 1, puc19.fasta = 0.5)
  for (nom in names(attendus)) {
    if (nom == "ecoli.fasta" && rapide()) next
    dna <- charger_genome(nom)
    expect_lt(abs(gc_content(dna) - attendus[[nom]]), tolerances[[nom]])
  }
})

test_that("les CDS annotés de SARS-CoV-2 sont retrouvés", {
  dna <- charger_genome("sars2.fasta")
  orfs <- find_orfs(dna, min_aa = 50L, strands = "+")

  # Les brins + étant triés, le premier départ d'un stop est le plus long ORF.
  extents <- function(o) o[1L, c("start", "end", "length_aa")]
  orf_e <- extents(orfs[orfs$end == 26472L, ])
  expect_equal(orf_e$start, 26245L)
  expect_equal(orf_e$length_aa, 75L)

  orf_m <- extents(orfs[orfs$end == 27191L, ])
  expect_equal(orf_m$start, 26523L)
  expect_equal(orf_m$length_aa, 222L)

  orf_n <- extents(orfs[orfs$end == 29533L, ])
  expect_equal(orf_n$start, 28274L)
  expect_equal(orf_n$length_aa, 419L)

  # Pour S, un ATG amont (21536) allonge l'ORF : avec nested = TRUE, le CDS
  # annoté 21563-25384 (1 273 aa) doit exister exactement.
  imbriques <- find_orfs(dna, min_aa = 50L, strands = "+", nested = TRUE)
  s <- imbriques[imbriques$start == 21563L & imbriques$end == 25384L, ]
  expect_equal(nrow(s), 1L)
  expect_equal(s$length_aa, 1273L)
  expect_true(startsWith(s$protein, "MFVFLVLLPL"))

  orf_s_long <- extents(orfs[orfs$end == 25384L, ])
  expect_equal(orf_s_long$start, 21536L)
  expect_equal(orf_s_long$length_aa, 1282L)
})

test_that("le skew cumulé d'E. coli pointe l'origine et le terminus", {
  if (rapide()) skip("SEQSCOPE_FAST=1")
  dna <- charger_genome("ecoli.fasta")
  s <- gc_skew(dna, suggest_window(length(dna)))
  expect_lt(abs(s$pos[which.min(s$cum_skew)] - 3925000L), 250000L)
  expect_lt(abs(s$pos[which.max(s$cum_skew)] - 1545000L), 250000L)
  expect_lt(min(s$cum_skew), 0)
  expect_gt(max(s$cum_skew), 0)
})

test_that("phiX174 présente des ORFs chevauchants", {
  dna <- charger_genome("phix174.fasta")
  orfs <- find_orfs(dna, min_aa = 30L)
  expect_gt(nrow(orfs), 0L)
  # Au moins un ORF entièrement contenu dans un autre (gènes chevauchants).
  imbrique <- FALSE
  for (i in seq_len(nrow(orfs))) {
    for (j in seq_len(nrow(orfs))) {
      if (i != j && orfs$start[i] >= orfs$start[j] && orfs$end[i] <= orfs$end[j]) {
        imbrique <- TRUE
        break
      }
    }
    if (imbrique) break
  }
  expect_true(imbrique)
})

test_that("HindIII sur lambda : 6 sites dans NC_001416.1 (7 fragments)", {
  dna <- charger_genome("lambda.fasta")
  e <- load_enzymes(data_path("enzymes.csv"))
  sites <- find_sites(dna, e[e$enzyme == "HindIII", ])
  # La séquence classique de lambda donne 7 sites et 8 fragments (dont 6557 et
  # 125 pb) : NC_001416.1 ne contient que 6 occurrences de AAGCTT, les deux
  # fragments classiques fusionnent ici en 6682 pb. La somme reste 48 502 pb.
  expect_equal(nrow(sites), 6L)
  fragments <- digest_fragments(length(dna), cut_positions(sites, length(dna)))
  expect_equal(sort(fragments$length_bp),
               c(564L, 2027L, 2322L, 4361L, 6682L, 9416L, 23130L))
  expect_equal(sum(fragments$length_bp), 48502L)
})

test_that("propriétés des ORFs sur les génomes réels", {
  for (nom in c("sars2.fasta", "phix174.fasta", "lambda.fasta", "puc19.fasta")) {
    dna <- charger_genome(nom)
    orfs <- find_orfs(dna, min_aa = 30L)
    expect_true(all(orfs$start >= 1L & orfs$end <= length(dna)), info = nom)
    expect_true(all(orfs$start <= orfs$end), info = nom)
    expect_true(all(orfs$length_nt %% 3L == 0L), info = nom)
    complets <- orfs$complete
    expect_true(all(orfs$length_nt[complets] == 3L * (orfs$length_aa[complets] + 1L)),
                info = nom)
    expect_false(any(grepl("[*]", orfs$protein, fixed = TRUE)), info = nom)
    expect_true(all(substring(orfs$protein, 1L, 1L) == "M"), info = nom)
  }
  if (!rapide()) {
    dna <- charger_genome("ecoli.fasta")
    orfs <- find_orfs(dna, min_aa = 100L)
    expect_gt(nrow(orfs), 1000L)
    expect_true(all(orfs$start >= 1L & orfs$end <= length(dna)))
    expect_true(all(orfs$length_nt %% 3L == 0L))
    expect_false(any(grepl("[*]", orfs$protein, fixed = TRUE)))
  }
})

test_that("propriétés des fragments sur les génomes réels", {
  e <- load_enzymes(data_path("enzymes.csv"))
  for (nom in c("sars2.fasta", "phix174.fasta", "lambda.fasta", "puc19.fasta")) {
    dna <- charger_genome(nom)
    sites <- find_sites(dna, e)
    fragments <- digest_fragments(length(dna), cut_positions(sites, length(dna)),
                                  site_df = sites)
    expect_equal(sum(fragments$length_bp), length(dna), info = nom)
    expect_equal(fragments$length_bp, fragments$end - fragments$start + 1L, info = nom)
    circulaire <- nom == "puc19.fasta"
    frag_c <- digest_fragments(length(dna), cut_positions(sites, length(dna), circular = circulaire),
                               circular = circulaire, site_df = sites)
    expect_equal(sum(frag_c$length_bp), length(dna), info = nom)
  }
})
