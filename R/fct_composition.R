#' Calcul de la composition en bases, du GC % et du GC skew.
#'
#' Le GC % est défini une seule fois : (G + C) / (A + C + G + T) * 100.
#' Les bases ambiguës (N et autres codes IUPAC) sont exclues du dénominateur.

#' Normalise `alphabetFrequency()` en matrice à une ligne, quel que soit l'objet XString.
#'
#' @param dna Objet `DNAString` ou `DNAStringSet` d'un seul élément.
#' @return Matrice numérique à une ligne et cinq colonnes (A, C, G, T, other).
#' @examples
#' \dontrun{.freq_adn(Biostrings::DNAString("ATGC"))}
.freq_adn <- function(dna) {
  f <- Biostrings::alphabetFrequency(dna, baseOnly = TRUE)
  if (is.null(dim(f))) {
    f <- matrix(as.numeric(f), nrow = 1L, dimnames = list(NULL, names(f)))
  }
  f
}

#' Calcule le GC % d'une séquence.
#'
#' @param dna `Biostrings::DNAString` ou `DNAStringSet` d'un seul élément.
#' @param ignore_ambiguous Si `TRUE` (défaut), exclut N et codes IUPAC du dénominateur.
#' @return Valeur numérique sur l'échelle 0–100.
#' @examples
#' gc_content(Biostrings::DNAString("ATGC"))
gc_content <- function(dna, ignore_ambiguous = TRUE) {
  if (inherits(dna, "DNAStringSet") && length(dna) != 1L) {
    stop("gc_content() attend une seule séquence.", call. = FALSE)
  }
  freq <- .freq_adn(dna)
  acgt <- freq[, "A"] + freq[, "C"] + freq[, "G"] + freq[, "T"]
  denom <- if (isTRUE(ignore_ambiguous)) acgt else length(dna)
  as.numeric(100 * (freq[, "G"] + freq[, "C"]) / pmax(denom, 1))
}

#' Table de composition en bases (A, C, G, T, Autres).
#'
#' @param dna `Biostrings::DNAString`.
#' @return data.frame(base, count, pct).
#' @examples
#' base_composition(Biostrings::DNAString("ATGC"))
base_composition <- function(dna) {
  freq <- .freq_adn(dna)[1L, ]
  total <- length(dna)
  data.frame(
    base = c("A", "C", "G", "T", "Autres"),
    count = as.numeric(c(freq["A"], freq["C"], freq["G"], freq["T"], freq["other"])),
    pct = as.numeric(c(freq["A"], freq["C"], freq["G"], freq["T"], freq["other"])) /
      pmax(total, 1L) * 100,
    stringsAsFactors = FALSE
  )
}

#' Taille de fenêtre suggérée pour un génome de longueur donnée.
#'
#' Environ 2 % de la longueur (au moins 100 pb), bornée à [100, 10 000] :
#' une fenêtre trop petite rend la courbe GC illisible (trop de bruit).
#'
#' @param len Longueur de la séquence en pb.
#' @return Entier borné à [100, 10000].
#' @examples
#' suggest_window(29903)
suggest_window <- function(len) {
  as.integer(max(100L, min(10000L, round(len / 50))))
}

#' GC % en fenêtres glissantes (table `gc_windows_df`).
#'
#' @param dna `Biostrings::DNAString`.
#' @param window Largeur de fenêtre en pb.
#' @param step Pas entre deux fenêtres ; calculé automatiquement si `NULL`.
#' @param max_points Nombre maximum de points renvoyés (décimation).
#' @return data.frame(pos, gc_pct) avec `pos` croissant.
#' @examples
#' gc_windows(Biostrings::DNAString("ATGCAAGCTT"), window = 4)
gc_windows <- function(dna, window, step = NULL, max_points = 5000L) {
  len <- as.integer(length(dna))
  if (len < 1L) stop("Séquence vide : impossible de calculer le GC en fenêtres.", call. = FALSE)
  if (window > len) {
    warning("Fenêtre plus longue que la séquence : réduite à ", len, " pb.", call. = FALSE)
    window <- len
  }
  if (window < 1L || window > len) {
    stop("La taille de fenêtre doit être comprise entre 1 et la longueur de la séquence.",
         call. = FALSE)
  }
  if (is.null(step)) {
    step <- max(1L, as.integer(ceiling((len - window + 1L) / max_points)))
  }
  step <- max(1L, as.integer(step))

  starts <- seq.int(1L, len - window + 1L, by = step)
  v <- Biostrings::Views(dna, start = starts, width = window)
  f <- Biostrings::alphabetFrequency(v, baseOnly = TRUE)
  acgt <- f[, "A"] + f[, "C"] + f[, "G"] + f[, "T"]
  gc <- 100 * (f[, "G"] + f[, "C"]) / pmax(acgt, 1)
  gc[acgt == 0] <- NA_real_

  resultat <- data.frame(
    pos = as.integer(starts + (window - 1) / 2),
    gc_pct = as.numeric(gc),
    stringsAsFactors = FALSE
  )
  resultat[order(resultat$pos), , drop = FALSE]
}

#' GC skew local et cumulé sur fenêtres non chevauchantes (table `skew_df`).
#'
#' @param dna `Biostrings::DNAString`.
#' @param window Largeur des fenêtres ; réduite à la longueur si nécessaire.
#' @return data.frame(pos, skew, cum_skew) avec `pos` croissant.
#' @examples
#' gc_skew(Biostrings::DNAString("ATGCAAGCTT"), window = 3)
gc_skew <- function(dna, window = suggest_window(length(dna))) {
  len <- as.integer(length(dna))
  if (len < 1L) stop("Séquence vide : impossible de calculer le GC skew.", call. = FALSE)
  if (window > len) {
    warning("Fenêtre plus longue que la séquence : réduite à ", len, " pb.", call. = FALSE)
    window <- len
  }
  window <- max(1L, as.integer(window))

  starts <- seq.int(1L, len - window + 1L, by = window)
  v <- Biostrings::Views(dna, start = starts, width = window)
  f <- Biostrings::alphabetFrequency(v, baseOnly = TRUE)
  gc <- f[, "G"] + f[, "C"]
  skew <- (f[, "G"] - f[, "C"]) / pmax(gc, 1)
  skew[gc == 0] <- NA_real_

  data.frame(
    pos = as.integer(starts + (window - 1) / 2),
    skew = as.numeric(skew),
    cum_skew = as.numeric(cumsum(ifelse(is.na(skew), 0, skew))),
    stringsAsFactors = FALSE
  )
}

#' Rapport observé/attendu des 16 dinucléotides (bonus pédagogique).
#'
#' @param dna `Biostrings::DNAString`.
#' @return data.frame(dinucleotide, observed, expected, rho).
#' @examples
#' \dontrun{dinucleotide_rho(Biostrings::DNAString("ATGCATGC"))}
dinucleotide_rho <- function(dna) {
  bases <- c("A", "C", "G", "T")
  dinuc <- apply(expand.grid(bases, bases), 1L, paste0, collapse = "")
  obs <- Biostrings::dinucleotideFrequency(dna)[dinuc]
  freq <- .freq_adn(dna)[1L, bases] /
    pmax(length(dna), 1L)
  attendu <- outer(freq, freq)
  data.frame(
    dinucleotide = dinuc,
    observed = as.numeric(obs) / pmax(sum(obs), 1),
    expected = as.numeric(attendu),
    rho = (as.numeric(obs) / pmax(sum(obs), 1)) / pmax(as.numeric(attendu), 1e-12),
    stringsAsFactors = FALSE
  )
}
