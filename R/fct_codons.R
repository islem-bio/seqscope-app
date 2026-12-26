#' Statistiques de codons (seqinr) : RSCU, GC par position, propriétés protéiques.
#'
#' Les fonctions reçoivent des `DNAStringSet`/`AAString` Biostrings et
#' convertissent en vecteurs de caractères pour seqinr via `seqinr::s2c()`.

#' Extrait les séquences codantes des ORFs d'au moins `min_aa` acides aminés.
#'
#' Les CDS sont renvoyées dans le sens de lecture : un ORF du brin - est
#' complémenté inverse. Les noms sont les `orf_id`.
#'
#' @param orf_df Table `orf_df`.
#' @param dna `Biostrings::DNAString` d'origine.
#' @param min_aa Longueur minimale en acides aminés.
#' @return `Biostrings::DNAStringSet` (vide si aucun ORF ne passe le filtre).
#' @examples
#' \dontrun{orf_cds(find_orfs(dna), dna, min_aa = 100L)}
orf_cds <- function(orf_df, dna, min_aa = 100L) {
  if (is.null(orf_df) || nrow(orf_df) == 0L) return(Biostrings::DNAStringSet())
  garder <- orf_df[orf_df$length_aa >= min_aa, , drop = FALSE]
  if (nrow(garder) == 0L) return(Biostrings::DNAStringSet())
  orf_to_fasta(garder, dna, what = "nucleotide")
}

# Convertit un DNAStringSet en vecteur de nucléotides seqinr aligné sur les
# codons complets (les bases non ACGT sont retirées).
.cds_en_bases <- function(cds) {
  if (is.null(cds) || length(cds) == 0L) return(character(0))
  bases <- seqinr::s2c(paste(as.character(cds), collapse = ""))
  bases <- bases[bases %in% c("a", "c", "g", "t", "A", "C", "G", "T")]
  n <- length(bases) %/% 3L
  if (n < 1L) return(character(0))
  bases[seq_len(3L * n)]
}

# Au-delà de ce nombre de codons, seqinr::uco devient trop lent (sa fonction
# splitseq boucle en R sur chaque codon) : on lui préfère un comptage vectorisé
# strictement équivalent, vérifié par test-codons.R.
.seuil_uco_codons <- 200000L

# Équivalent exact de seqinr::uco(seq, index = "rscu", as.data.frame = TRUE)
# grâce à un comptage des trinucléotides alignés sur les codons en C.
.uco_vectorise <- function(bases) {
  txt <- paste(bases, collapse = "")
  complet <- length(bases) - length(bases) %% 3L
  dna <- Biostrings::DNAString(toupper(substring(txt, 1L, complet)))
  comptes <- Biostrings::oligonucleotideFrequency(dna, width = 3L, step = 3L)
  reference <- seqinr::SEQINR.UTIL$CODON.AA
  codons <- toupper(as.character(reference$CODON))
  eff <- as.integer(comptes[codons])
  total <- sum(eff)
  freq <- eff / total
  rscu <- numeric(length(eff))
  for (aa in unique(reference$AA)) {
    idx <- which(reference$AA == aa)
    rscu[idx] <- freq[idx] / ((1 / length(idx)) * sum(freq[idx]))
  }
  rscu[!is.finite(rscu)] <- NA_real_
  data.frame(
    AA = as.character(reference$AA), codon = as.character(reference$CODON),
    eff = eff, freq = freq, RSCU = rscu, stringsAsFactors = FALSE
  )
}

#' Usage des codons avec RSCU (seqinr::uco, comptage vectorisé pour les grands génomes).
#'
#' @param cds `Biostrings::DNAStringSet` de séquences codantes.
#' @return data.frame(AA, codon, eff, freq, RSCU) ; vide si aucun codon complet.
#' @examples
#' \dontrun{codon_usage(orf_cds(orfs, dna))}
codon_usage <- function(cds) {
  vide <- data.frame(
    AA = character(), codon = character(), eff = integer(),
    freq = numeric(), RSCU = numeric(), stringsAsFactors = FALSE
  )
  bases <- .cds_en_bases(cds)
  if (length(bases) == 0L) return(vide)

  u <- if (length(bases) / 3L <= .seuil_uco_codons) {
    seqinr::uco(bases, index = "rscu", as.data.frame = TRUE)
  } else {
    .uco_vectorise(bases)
  }
  u$eff <- as.integer(u$eff)
  u$freq <- as.numeric(u$freq)
  u$RSCU <- as.numeric(u$RSCU)
  row.names(u) <- NULL
  u
}

#' GC % par position dans le codon (seqinr::GC1, GC2, GC3).
#'
#' @param cds `Biostrings::DNAStringSet` de séquences codantes.
#' @return data.frame(position = c("GC1", "GC2", "GC3"), gc_pct).
#' @examples
#' \dontrun{gc_by_codon_position(orf_cds(orfs, dna))}
gc_by_codon_position <- function(cds) {
  positions <- c("GC1", "GC2", "GC3")
  bases <- .cds_en_bases(cds)
  if (length(bases) == 0L) {
    return(data.frame(position = positions, gc_pct = rep(NA_real_, 3L),
                      stringsAsFactors = FALSE))
  }
  data.frame(
    position = positions,
    gc_pct = 100 * c(seqinr::GC1(bases), seqinr::GC2(bases), seqinr::GC3(bases)),
    stringsAsFactors = FALSE
  )
}

# Constantes de pKa (valeurs EMBOSS) pour le calcul du point isoélectrique.
.pka <- c(Nterm = 8.6, Cterm = 3.6, D = 3.9, E = 4.1, H = 6.5,
          C = 8.5, Y = 10.1, K = 10.8, R = 12.5)

# Charge nette d'une composition d'acides aminés à un pH donné.
.charge_nette <- function(compo, pH) {
  n <- function(aa) {
    if (!aa %in% names(compo)) return(0)
    as.numeric(compo[[aa]])
  }
  positive <- n("K") / (1 + 10^(pH - .pka[["K"]])) +
    n("R") / (1 + 10^(pH - .pka[["R"]])) +
    n("H") / (1 + 10^(pH - .pka[["H"]])) +
    1 / (1 + 10^(pH - .pka[["Nterm"]]))
  negative <- n("D") / (1 + 10^(.pka[["D"]] - pH)) +
    n("E") / (1 + 10^(.pka[["E"]] - pH)) +
    n("C") / (1 + 10^(.pka[["C"]] - pH)) +
    n("Y") / (1 + 10^(.pka[["Y"]] - pH)) +
    1 / (1 + 10^(.pka[["Cterm"]] - pH))
  positive - negative
}

#' Point isoélectrique d'une protéine (pI), par dichotomie sur la charge.
#'
#' @param protein Chaîne d'acides aminés (sans `*` ni `X`).
#' @return Valeur numérique (pH) ou `NA` si la protéine est vide.
#' @examples
#' protein_pi("MKWFAV")
protein_pi <- function(protein) {
  txt <- gsub("[*X]", "", as.character(protein))
  if (length(txt) != 1L || is.na(txt) || !nzchar(txt)) return(NA_real_)
  compo <- table(strsplit(txt, "", fixed = TRUE)[[1L]])
  tryCatch(
    stats::uniroot(function(pH) .charge_nette(compo, pH), interval = c(0, 14))$root,
    error = function(e) NA_real_
  )
}

#' Masse moléculaire, pI et composition d'une protéine.
#'
#' `*` et `X` sont retirés avant le calcul ; la masse est renvoyée en daltons
#' (g/mol) et la composition inclut les 20 acides aminés standard.
#'
#' @param protein `Biostrings::AAString` ou chaîne de caractères.
#' @return Liste `mw_da`, `pI`, `composition` (data.frame aa, count).
#' @examples
#' protein_properties("MKWFAV")
protein_properties <- function(protein) {
  vide <- list(
    mw_da = NA_real_, pI = NA_real_,
    composition = data.frame(aa = character(), count = integer(),
                             stringsAsFactors = FALSE)
  )
  txt <- gsub("[*X]", "", as.character(protein))
  if (length(txt) != 1L || is.na(txt) || !nzchar(txt)) return(vide)
  aa <- seqinr::s2c(txt)
  compo <- seqinr::AAstat(aa, plot = FALSE)$Compo
  compo <- compo[names(compo) != "*" & compo > 0L]
  list(
    mw_da = as.numeric(seqinr::pmw(aa)),
    pI = protein_pi(txt),
    composition = data.frame(
      aa = names(compo), count = as.integer(compo), stringsAsFactors = FALSE
    )
  )
}

#' Barres des RSCU par codon, colorées par acide aminé.
#'
#' @param df data.frame issu de `codon_usage()`.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_rscu(codon_usage(cds))}
plot_rscu <- function(df) {
  if (is.null(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot(data.frame(codon = character(), RSCU = numeric()),
                           ggplot2::aes(codon, RSCU)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucun codon complet"))
  }
  df <- df[order(df$AA, -df$RSCU), , drop = FALSE]
  df$codon <- factor(df$codon, levels = df$codon)
  ggplot2::ggplot(df, ggplot2::aes(
    x = codon, y = RSCU, fill = AA,
    text = paste0(codon, " (", AA, ")<br>effectif : ", eff, "<br>RSCU : ", round(RSCU, 2))
  )) +
    ggplot2::geom_col() +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "#D55E00") +
    ggplot2::labs(x = NULL, y = "RSCU", title = "Usage relatif des codons (RSCU)") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 6, angle = 90, vjust = 0.5),
      legend.position = "none"
    )
}

#' Barres du GC % par position dans le codon.
#'
#' @param df data.frame issu de `gc_by_codon_position()`.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_gc_codon(gc_by_codon_position(cds))}
plot_gc_codon <- function(df) {
  if (is.null(df) || nrow(df) == 0L || all(is.na(df$gc_pct))) {
    return(ggplot2::ggplot(data.frame(position = character(), gc_pct = numeric()),
                           ggplot2::aes(position, gc_pct)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucune séquence codante"))
  }
  ggplot2::ggplot(df, ggplot2::aes(
    x = position, y = gc_pct, fill = position,
    text = paste0(position, " : ", round(gc_pct, 2), " %")
  )) +
    ggplot2::geom_col() +
    ggplot2::scale_fill_manual(values = c(GC1 = "#0072B2", GC2 = "#009E73", GC3 = "#E69F00"),
                               guide = "none") +
    ggplot2::labs(x = "Position dans le codon", y = "GC %", title = "GC par position du codon") +
    ggplot2::theme_minimal()
}
