#' Transcription ADN -> ARN et traduction protéique (Biostrings).
#'
#' Les coordonnées restent 1-based et relatives à la séquence d'entrée.
#' La traduction tronque toujours le codon incomplet final.

#' Calcule le complément inverse d'une séquence ADN.
#'
#' @param dna `Biostrings::DNAString`.
#' @return `Biostrings::DNAString`.
#' @examples
#' revcomp(Biostrings::DNAString("ATGAAATAG"))
revcomp <- function(dna) {
  Biostrings::reverseComplement(dna)
}

#' Remplace tout caractère hors alphabet IUPAC ADN par `N`.
#'
#' Garde-fou pour les séquences issues de FASTA alignés (tirets) ou de
#' sources externes : `Biostrings::translate` refuse ces caractères.
#'
#' @param dna `Biostrings::DNAString`.
#' @return `Biostrings::DNAString` nettoyée.
#' @examples
#' .nettoyer_adn(Biostrings::DNAString("ATG---TAG"))
.nettoyer_adn <- function(dna) {
  txt <- toupper(as.character(dna))
  Biostrings::DNAString(gsub("[^ACGTNRSWYKMBDHV]", "N", txt))
}

#' Transcrit une séquence ADN en ARN.
#'
#' @param dna `Biostrings::DNAString`.
#' @param strand `"coding"` (brin sens : T -> U direct) ou `"template"`
#'   (brin matrice : complément inverse puis T -> U).
#' @return `Biostrings::RNAString`.
#' @examples
#' transcribe(Biostrings::DNAString("ATGAAATAG"), "coding")
transcribe <- function(dna, strand = c("coding", "template")) {
  strand <- match.arg(strand)
  dna <- .nettoyer_adn(dna)
  if (identical(strand, "template")) {
    Biostrings::RNAString(Biostrings::reverseComplement(dna))
  } else {
    Biostrings::RNAString(dna)
  }
}

#' Traduit un cadre de lecture.
#'
#' @param dna `Biostrings::DNAString`.
#' @param frame Cadre 1, 2 ou 3.
#' @param strand Brin `"+"` ou `"-"`.
#' @param genetic_code Identifiant du code génétique Biostrings ("1", "2", "4", "11").
#' @return `Biostrings::AAString` (vide si moins de 3 nucléotides).
#' @examples
#' translate_frame(Biostrings::DNAString("ATGAAATAG"))
translate_frame <- function(dna, frame = 1L, strand = "+", genetic_code = "1") {
  if (length(dna) < 3L) {
    return(Biostrings::AAString(""))
  }
  dna <- .nettoyer_adn(dna)
  seq <- if (identical(strand, "-")) Biostrings::reverseComplement(dna) else dna
  sous <- XVector::subseq(seq, start = as.integer(frame), end = length(seq))
  n <- length(sous) %/% 3L
  if (n < 1L) {
    return(Biostrings::AAString(""))
  }
  sous <- XVector::subseq(sous, start = 1L, end = n * 3L)
  Biostrings::translate(
    sous,
    genetic.code = Biostrings::getGeneticCode(genetic_code),
    if.fuzzy.codon = "X"
  )
}

#' Traduit les six cadres de lecture d'une séquence.
#'
#' @param dna `Biostrings::DNAString`.
#' @param genetic_code Identifiant du code génétique Biostrings.
#' @return `Biostrings::AAStringSet` nommé `+1`, `+2`, `+3`, `-1`, `-2`, `-3`.
#' @examples
#' translate_six_frames(Biostrings::DNAString("ATGAAATAG"))
translate_six_frames <- function(dna, genetic_code = "1") {
  codons <- list()
  noms <- c("+1", "+2", "+3", "-1", "-2", "-3")
  for (brin in c("+", "-")) {
    for (cadre in 1:3) {
      cle <- paste0(brin, cadre)
      codons[[cle]] <- translate_frame(dna, cadre, brin, genetic_code)
    }
  }
  Biostrings::AAStringSet(codons[noms])
}

#' Formate une séquence en blocs numérotés (style GenBank).
#'
#' @param x Objet XString ou chaîne de caractères.
#' @param width Nombre de caractères par ligne.
#' @param block Taille des blocs séparés par un espace.
#' @param start Numéro de la première base / du premier acide aminé.
#' @return Vecteur de caractères : une ligne par bloc numéroté.
#' @examples
#' format_sequence(Biostrings::DNAString("ATGAAATAG"), width = 6, block = 3)
format_sequence <- function(x, width = 60L, block = 10L, start = 1L) {
  txt <- as.character(x)
  if (!nzchar(txt)) return(character(0))
  blocs <- strsplit(txt, "", fixed = TRUE)[[1L]]
  groupes <- ceiling(length(blocs) / width)
  vapply(seq_len(groupes), function(g) {
    debut <- (g - 1L) * width + 1L
    fin <- min(g * width, length(blocs))
    morceau <- blocs[debut:fin]
    parties <- split(morceau, ceiling(seq_along(morceau) / block))
    sprintf("%8d %s", start + debut - 1L, paste(vapply(parties, paste0, character(1), collapse = ""), collapse = " "))
  }, character(1))
}

#' Composition en acides aminés d'une protéine (stop exclus).
#'
#' @param aa `Biostrings::AAString` ou chaîne de caractères.
#' @return data.frame(aa, count, pct).
#' @examples
#' aa_composition(Biostrings::AAString("MKW"))
aa_composition <- function(aa) {
  lettres <- strsplit(as.character(aa), "", fixed = TRUE)[[1L]]
  lettres <- lettres[lettres != "*"]
  if (length(lettres) == 0L) {
    return(data.frame(aa = character(), count = integer(), pct = double(),
                      stringsAsFactors = FALSE))
  }
  table_aa <- table(lettres)
  data.frame(
    aa = names(table_aa),
    count = as.integer(table_aa),
    pct = as.numeric(table_aa) / length(lettres) * 100,
    stringsAsFactors = FALSE
  )
}
