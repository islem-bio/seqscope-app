#' Recherche de cadres de lecture ouverts (ORFs) sur les six cadres.
#'
#' L'algorithme est vectorisé par cadre (Views + findInterval) : aucune boucle
#' sur les codons. Les coordonnées renvoyées sont 1-based, bornes incluses,
#' et toujours exprimées sur le brin direct de la séquence d'entrée.

.colonnes_orf <- c("orf_id", "strand", "frame", "frame_label", "start", "end",
                   "length_nt", "length_aa", "start_codon", "stop_codon",
                   "complete", "protein")

.orf_vide <- function() {
  data.frame(
    orf_id = character(), strand = character(), frame = integer(),
    frame_label = character(), start = integer(), end = integer(),
    length_nt = integer(), length_aa = integer(), start_codon = character(),
    stop_codon = character(), complete = logical(), protein = character(),
    stringsAsFactors = FALSE
  )
}

#' Détecte les ORFs d'une séquence.
#'
#' @param dna `Biostrings::DNAString`.
#' @param min_aa Longueur minimale en acides aminés (stop exclu).
#' @param strands Brins à explorer (`"+"`, `"-"` ou les deux).
#' @param start_codons Codons d'initiation acceptés (ex. `"ATG"` ou c("ATG","GTG","TTG")).
#' @param genetic_code Identifiant du code génétique Biostrings.
#' @param nested Si `TRUE`, conserve tous les départs d'un même stop.
#' @param include_partial Si `TRUE`, conserve les ORFs sans stop avant la fin.
#' @return data.frame aux colonnes exactes de `orf_df`, trié par `length_aa` décroissante.
#' @examples
#' find_orfs(Biostrings::DNAString("ATGAAATAA"), min_aa = 1L)
find_orfs <- function(dna, min_aa = 100L, strands = c("+", "-"),
                      start_codons = "ATG", genetic_code = "1",
                      nested = FALSE, include_partial = FALSE) {
  L <- as.integer(length(dna))
  if (L < 3L) return(.orf_vide())
  code <- Biostrings::getGeneticCode(genetic_code)
  stops <- names(code)[code == "*"]
  start_codons <- toupper(start_codons)
  resultats <- list()
  k <- 0L

  for (brin in strands) {
    seq_brin <- if (identical(brin, "-")) Biostrings::reverseComplement(dna) else dna
    for (cadre in 1:3) {
      n <- (L - cadre + 1L) %/% 3L
      if (n < 1L) next

      positions <- cadre + 3L * (0:(n - 1L))
      codons <- as.character(Biostrings::Views(seq_brin, start = positions, width = 3L))
      i_stop <- which(codons %in% stops)
      i_start <- which(codons %in% start_codons)
      if (length(i_start) == 0L) next

      j <- i_stop[findInterval(i_start, i_stop) + 1L]
      complet <- !is.na(j)
      if (!isTRUE(include_partial)) {
        garder <- complet
        i_start <- i_start[garder]
        j <- j[garder]
        complet <- complet[garder]
        if (length(i_start) == 0L) next
      } else {
        j[!complet] <- n
      }

      if (!isTRUE(nested)) {
        garder <- !duplicated(j)
        i_start <- i_start[garder]
        j <- j[garder]
        complet <- complet[garder]
      }

      length_aa <- as.integer(ifelse(complet, j - i_start, j - i_start + 1L))
      garder <- length_aa >= min_aa
      if (!any(garder)) next
      i_start <- i_start[garder]
      j <- j[garder]
      complet <- complet[garder]
      length_aa <- length_aa[garder]

      nt_start <- as.integer(cadre + 3L * (i_start - 1L))
      nt_end <- as.integer(cadre + 3L * j - 1L)
      if (identical(brin, "+")) {
        debut <- nt_start
        fin <- nt_end
      } else {
        debut <- as.integer(L - nt_end + 1L)
        fin <- as.integer(L - nt_start + 1L)
      }

      seqs <- Biostrings::DNAStringSet(
        Biostrings::Views(dna, start = debut, width = fin - debut + 1L)
      )
      if (identical(brin, "-")) seqs <- Biostrings::reverseComplement(seqs)
      proteines <- as.character(Biostrings::translate(
        seqs, genetic.code = code, if.fuzzy.codon = "X"
      ))

      # Un codon d'initiation alternatif (GTG/TTG) se traduit en M en position 1.
      alternatif <- codons[i_start] != "ATG"
      if (any(alternatif)) {
        proteines[alternatif] <- paste0("M", substr(proteines[alternatif], 2L, nchar(proteines[alternatif])))
      }
      proteines <- sub("[*]$", "", proteines)

      k <- k + 1L
      resultats[[k]] <- data.frame(
        orf_id = "",
        strand = rep(brin, length(i_start)),
        frame = rep(as.integer(cadre), length(i_start)),
        frame_label = rep(paste0(brin, cadre), length(i_start)),
        start = as.integer(debut),
        end = as.integer(fin),
        length_nt = as.integer(fin - debut + 1L),
        length_aa = length_aa,
        start_codon = codons[i_start],
        stop_codon = ifelse(complet, codons[j], NA_character_),
        complete = complet,
        protein = proteines,
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(resultats) == 0L) return(.orf_vide())
  df <- do.call(rbind, resultats)
  df <- df[order(-df$length_aa, df$start), , drop = FALSE]
  row.names(df) <- NULL
  df$orf_id <- sprintf("ORF%04d", seq_len(nrow(df)))
  df[, .colonnes_orf, drop = FALSE]
}

#' Statistiques synthétiques sur une table d'ORFs.
#'
#' @param orf_df Table `orf_df`.
#' @param genome_length Longueur du génome en pb.
#' @return Liste `n`, `longest`, `median_aa`, `coding_fraction` (union des intervalles / longueur).
#' @examples
#' \dontrun{orf_stats(find_orfs(dna), length(dna))}
orf_stats <- function(orf_df, genome_length) {
  if (is.null(orf_df) || nrow(orf_df) == 0L) {
    return(list(n = 0L, longest = 0L, median_aa = 0, coding_fraction = 0))
  }
  o <- order(orf_df$start)
  departs <- orf_df$start[o]
  fins <- orf_df$end[o]
  union_pb <- 0
  courant_debut <- departs[1L]
  courant_fin <- fins[1L]
  if (length(departs) > 1L) {
    for (i in 2:length(departs)) {
      if (departs[i] <= courant_fin) {
        courant_fin <- max(courant_fin, fins[i])
      } else {
        union_pb <- union_pb + courant_fin - courant_debut + 1L
        courant_debut <- departs[i]
        courant_fin <- fins[i]
      }
    }
  }
  union_pb <- union_pb + courant_fin - courant_debut + 1L
  list(
    n = nrow(orf_df),
    longest = max(orf_df$length_aa),
    median_aa = stats::median(orf_df$length_aa),
    coding_fraction = union_pb / pmax(genome_length, 1)
  )
}

#' Convertit une table d'ORFs en FASTA de protéines ou de nucléotides.
#'
#' @param orf_df Table `orf_df`.
#' @param dna `Biostrings::DNAString` d'origine.
#' @param what `"protein"` ou `"nucleotide"`.
#' @return `AAStringSet` ou `DNAStringSet` nommé par `orf_id`.
#' @examples
#' \dontrun{orf_to_fasta(orfs, dna)}
orf_to_fasta <- function(orf_df, dna, what = c("protein", "nucleotide")) {
  what <- match.arg(what)
  if (is.null(orf_df) || nrow(orf_df) == 0L) {
    return(if (identical(what, "protein")) Biostrings::AAStringSet() else Biostrings::DNAStringSet())
  }
  if (identical(what, "protein")) {
    x <- Biostrings::AAStringSet(orf_df$protein)
  } else {
    seqs <- Biostrings::DNAStringSet(
      Biostrings::Views(dna, start = orf_df$start, width = orf_df$end - orf_df$start + 1L)
    )
    negatifs <- orf_df$strand == "-"
    if (any(negatifs)) seqs[negatifs] <- Biostrings::reverseComplement(seqs[negatifs])
    x <- seqs
  }
  names(x) <- orf_df$orf_id
  x
}
