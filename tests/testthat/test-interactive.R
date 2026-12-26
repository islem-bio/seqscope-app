test_that("decimate_for_plot borne le nombre de lignes à 5 000", {
  df <- data.frame(x = seq_len(20000), y = seq_len(20000))
  d <- decimate_for_plot(df, 5000L)
  expect_lte(nrow(d), 5000L)
  expect_equal(d$x[1L], 1L)
  expect_equal(d$x[nrow(d)], 20000L)
  expect_true(all(diff(d$x) > 0))
  expect_identical(decimate_for_plot(df[1:100, ], 5000L), df[1:100, ])
})

test_that("plotly_ready produit un objet plotly pour chaque graphique", {
  dna <- DNAString("ATGAAATAACCCGGGATGAAATAA")
  comp <- base_composition(dna)
  w <- gc_windows(dna, 4L)
  s <- gc_skew(dna, 4L)
  orfs <- find_orfs(dna, min_aa = 1L)
  m <- find_motif(dna, "ATG")
  e <- load_enzymes(data_path("enzymes.csv"))
  sites <- find_sites(dna, e)

  expect_s3_class(plotly_ready(plot_base_composition(comp), 5L), "plotly")
  expect_s3_class(plotly_ready(plot_gc_windows(w, 50), nrow(w)), "plotly")
  expect_s3_class(plotly_ready(plot_gc_skew(s), nrow(s)), "plotly")
  expect_s3_class(plotly_ready(plot_orf_map(orfs, length(dna), selected = orfs$orf_id[1L]),
                              nrow(orfs), source = "orf_map"), "plotly")
  expect_s3_class(plotly_ready(plot_motif_positions(m, length(dna)), nrow(m)), "plotly")
  expect_s3_class(plotly_ready(plot_site_map(sites, length(dna)), nrow(sites)), "plotly")
})

test_that("la carte des ORFs reste légère avec des milliers d'ORFs", {
  # Régression : geom_rect + infobulle créait une trace plotly par ORF,
  # ce qui bloquait l'affichage sur les grands génomes.
  n <- 6000L
  orfs <- data.frame(
    orf_id = sprintf("ORF%04d", seq_len(n)),
    start = seq_len(n) * 500L,
    end = seq_len(n) * 500L + 300L,
    length_aa = 100L,
    frame_label = rep(c("+1", "+2", "+3", "-1", "-2", "-3"), length.out = n),
    strand = rep(c("+", "-"), length.out = n),
    stringsAsFactors = FALSE
  )
  p <- plotly_ready(plot_orf_map(orfs, max(orfs$end)), source = "orf_map")
  expect_lte(length(p$x$data), 4L)
})

test_that("les courbes GC et skew forment un seul groupe (infobulles text)", {
  # Régression : un `text` mappé sans group = 1 découpe la ligne en un groupe
  # par point et la rend invisible.
  dna <- DNAString(paste(rep(c("A", "C", "G", "T"), 100), collapse = ""))
  groupes_multi_points <- function(p) {
    couches <- ggplot2::ggplot_build(p)$data
    unique(unlist(lapply(couches, function(d) {
      if (nrow(d) > 1L && "group" %in% names(d)) unique(d$group) else NULL
    })))
  }
  expect_equal(groupes_multi_points(plot_gc_windows(gc_windows(dna, 10L), 50)), 1L)
  expect_equal(groupes_multi_points(plot_gc_skew(gc_skew(dna, 10L))), 1L)
})

test_that("le gel virtuel et les cartes se construisent réellement", {
  dna <- DNAString("AAGAATTCAAAGATCCCTTAAGCTT")
  e <- load_enzymes(data_path("enzymes.csv"))
  sites <- find_sites(dna, e)
  frag <- digest_fragments(length(dna), cut_positions(sites, length(dna)), site_df = sites)
  expect_no_error(ggplot2::ggplot_build(plot_virtual_gel(list(
    "Échelle" = LADDER_1KB, "EcoRI" = frag$length_bp
  ))))
  expect_no_error(ggplot2::ggplot_build(plot_site_map(sites, length(dna))))
})
