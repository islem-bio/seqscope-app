#' Recherche de motifs IUPAC ou d'expressions régulières sur un ou deux brins.
#'
#' Les coordonnées renvoyées sont 1-based, bornes incluses, et toujours
#' rapportées au brin direct de la séquence d'entrée.

.colonnes_motif <- c("motif", "strand", "start", "end", "n_mismatch", "matched_seq")

.motif_vide <- function() {
  data.frame(
    motif = character(), strand = character(), start = integer(),
    end = integer(), n_mismatch = integer(), matched_seq = character(),
    stringsAsFactors = FALSE
  )
}

#' Découpe une entrée utilisateur en motifs (séparateurs : virgule ou ligne).
#'
#' @param motif Chaîne ou vecteur de motifs.
#' @return Vecteur de motifs uniques, au maximum 10.
#' @examples
#' parse_motifs("TAA,TAG\nTGA")
parse_motifs <- function(motif) {
  if (is.null(motif)) return(character(0))
  morceaux <- unlist(strsplit(as.character(motif), "[,\n\r]+"), use.names = FALSE)
  morceaux <- toupper(trimws(morceaux))
  morceaux <- morceaux[nzchar(morceaux)]
  if (length(morceaux) > 10L) {
    stop("Maximum 10 motifs simultanés. Veuillez en retirer quelques-uns.", call. = FALSE)
  }
  unique(morceaux)
}

#' Vérifie qu'un motif est une chaîne IUPAC ADN valide.
#'
#' @param motif Motif à contrôler.
#' @return `DNAString` correspondant, ou erreur en français.
#' @examples
#' .motif_adn("TATAWAW")
.motif_adn <- function(motif) {
  if (!nzchar(motif)) {
    stop("Motif vide : saisissez un motif (nucléotides ou codes IUPAC).", call. = FALSE)
  }
  autorises <- c("A", "C", "G", "T", "R", "Y", "S", "W", "K", "M",
                 "B", "D", "H", "V", "N")
  lettres <- strsplit(motif, "", fixed = TRUE)[[1L]]
  if (!all(lettres %in% autorises)) {
    stop("Motif invalide : ", motif, ". Utilisez A, C, G, T et les codes IUPAC (R, Y, S, W, K, M, B, D, H, V, N).", call. = FALSE)
  }
  tryCatch(
    Biostrings::DNAString(motif),
    error = function(e) stop("Motif invalide : ", motif, ".", call. = FALSE)
  )
}

#' Cherche un motif avec tolérance aux mésappariements.
#'
#' @param dna `Biostrings::DNAString`.
#' @param motif Motif IUPAC (une seule chaîne).
#' @param max_mismatch Nombre maximum de mésappariements (0–3).
#' @param both_strands Rechercher également le complément inverse.
#' @return data.frame aux colonnes exactes de `motif_df`.
#' @examples
#' find_motif(Biostrings::DNAString("GAATTCAAAAGAATTGAAAA"), "GAATTC", max_mismatch = 1L)
find_motif <- function(dna, motif, mode = c("iupac", "regex"),
                       max_mismatch = 0L, both_strands = TRUE) {
  mode <- match.arg(mode)
  motifs <- parse_motifs(motif)
  if (length(motifs) == 0L) return(.motif_vide())
  L <- as.integer(length(dna))
  if (L < 1L) return(.motif_vide())
  if (max_mismatch < 0L) max_mismatch <- 0L

  morceaux <- list()
  k <- 0L

  ajoute <- function(df) {
    if (is.null(df) || nrow(df) == 0L) return(invisible(NULL))
    k <<- k + 1L
    morceaux[[k]] <<- df
    invisible(NULL)
  }

  for (m in motifs) {
    if (identical(mode, "regex")) {
      if (L > 1e7) {
        stop("Mode regex limité aux séquences de moins de 10 Mpb.", call. = FALSE)
      }
      hits <- tryCatch({
        suppressWarnings(gregexpr(paste0("(?=(", m, "))"), as.character(dna), perl = TRUE)[[1L]])
      }, error = function(e) {
        stop("Expression régulière invalide ('", m, "') : ", conditionMessage(e), call. = FALSE)
      })
      if (identical(as.integer(hits[1L]), -1L)) {
        stop("Expression régulière invalide ('", m, "').", call. = FALSE)
      }
      debut <- as.integer(hits)
      largeur <- nchar(m, type = "chars")
      ajoute(data.frame(
        motif = rep(m, length(debut)), strand = rep("+", length(debut)),
        start = debut, end = debut + largeur - 1L,
        n_mismatch = rep(0L, length(debut)),
        matched_seq = substr(as.character(dna), debut, debut + largeur - 1L),
        stringsAsFactors = FALSE
      ))
      next
    }

    motif_plus <- .motif_adn(m)
    largeur <- length(motif_plus)
    if (largeur > L) {
      stop("Motif plus long que la séquence analysée (", largeur, " pb > ", L, " pb).", call. = FALSE)
    }

    # Brin direct.
    h <- Biostrings::matchPattern(motif_plus, dna,
                                  max.mismatch = as.integer(max_mismatch),
                                  fixed = "subject")
    if (length(h) > 0L) {
      ecarts <- lengths(Biostrings::mismatch(motif_plus, h))
      ajoute(data.frame(
        motif = rep(m, length(h)), strand = rep("+", length(h)),
        start = as.integer(Biostrings::start(h)),
        end = as.integer(Biostrings::end(h)),
        n_mismatch = as.integer(ecarts),
        matched_seq = as.character(h),
        stringsAsFactors = FALSE
      ))
    }

    # Brin complémentaire : on cherche le motif reversé-complémenté sur le
    # brin direct, puis on ramène les coordonnées sur ce dernier.
    motif_moins <- Biostrings::reverseComplement(motif_plus)
    palindromique <- identical(as.character(motif_plus), as.character(motif_moins))
    if (isTRUE(both_strands) && !palindromique) {
      hm <- Biostrings::matchPattern(motif_moins, dna,
                                    max.mismatch = as.integer(max_mismatch),
                                    fixed = "subject")
      if (length(hm) > 0L) {
        # Le motif reversé-complémenté est cherché sur la séquence directe :
        # les coordonnées du hit sont donc déjà celles du brin direct. La
        # séquence affichée est le fragment direct, lu en sens 5'->3' sur le
        # brin - il s'agit bien du reverse complement de ce fragment.
        st <- as.integer(Biostrings::start(hm))
        en <- as.integer(Biostrings::end(hm))
        ecarts <- lengths(Biostrings::mismatch(motif_moins, hm))
        ajoute(data.frame(
          motif = rep(m, length(hm)), strand = rep("-", length(hm)),
          start = st, end = en,
          n_mismatch = as.integer(ecarts),
          matched_seq = as.character(hm),
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  if (length(morceaux) == 0L) return(.motif_vide())
  df <- do.call(rbind, morceaux)
  df <- df[order(df$start, df$motif, df$strand), , drop = FALSE]
  row.names(df) <- NULL
  df[, .colonnes_motif, drop = FALSE]
}

#' Nombre de occurrences attendues sous un modèle aléatoire d'ordre 0.
#'
#' @param dna `Biostrings::DNAString`.
#' @param motif Motif IUPAC (un seul).
#' @param both_strands Compter le brin complémentaire (si motif non palindromique).
#' @return Valeur numérique nommée par le motif.
#' @examples
#' expected_hits(Biostrings::DNAString("ATGC"), "ATG")
expected_hits <- function(dna, motif, both_strands = TRUE) {
  motif <- parse_motifs(motif)[1L]
  if (is.na(motif)) stop("Motif vide : impossible de calculer l'attendu.", call. = FALSE)
  p <- .motif_adn(motif)
  L <- as.integer(length(dna))
  k <- length(p)
  if (L < k) return(stats::setNames(0, motif))
  f <- Biostrings::alphabetFrequency(dna, baseOnly = TRUE)
  noms_bases <- c("A", "C", "G", "T")
  freq <- as.numeric(f[noms_bases])
  freq <- freq / max(sum(freq), 1)
  lettres <- strsplit(as.character(p), "", fixed = TRUE)[[1L]]
  # Développe chaque code IUPAC en bases autorisées.
  autorisees <- list(
    A = "A", C = "C", G = "G", T = "T", R = c("A", "G"), Y = c("C", "T"),
    S = c("C", "G"), W = c("A", "T"), K = c("G", "T"), M = c("A", "C"),
    B = c("C", "G", "T"), D = c("A", "G", "T"), H = c("A", "C", "T"),
    V = c("A", "C", "G"), N = noms_bases
  )
  probabilites <- vapply(lettres, function(ch) sum(freq[noms_bases %in% autorisees[[ch]]]), numeric(1))
  attendu <- (L - k + 1L) * prod(probabilites)
  if (isTRUE(both_strands)) {
    rc <- as.character(Biostrings::reverseComplement(p))
    if (!identical(as.character(p), rc)) attendu <- 2 * attendu
  }
  stats::setNames(as.numeric(attendu), motif)
}

#' Positions des occurrences le long du génome (rug coloré par brin).
#'
#' @param df Table `motif_df`.
#' @param genome_length Longueur du génome en pb.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_motif_positions(find_motif(dna, "ATG"), length(dna))}
plot_motif_positions <- function(df, genome_length) {
  if (is.null(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot(data.frame(pos = numeric(1), y = 1),
                           ggplot2::aes(pos, y)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucune occurrence"))
  }
  # Représentation « rug » : un trait vertical par occurrence. Les occurrences
  # superposées se cumulent visuellement, sans jitter aléatoire.
  niveaux <- sort(unique(as.character(df$motif)))
  df$y <- match(as.character(df$motif), niveaux)
  pas <- if (length(niveaux) > 1L) 0.35 else 0.35
  ggplot2::ggplot(df, ggplot2::aes(
    x = (start + end) / 2, xend = (start + end) / 2,
    y = y - pas, yend = y + pas, colour = strand,
    key = paste0(motif, ":", start),
    text = paste0(motif, "<br>", start, "-", end, " pb", "<br>Brin ", strand,
                  "<br>", n_mismatch, " mésappariement(s)")
  )) +
    ggplot2::geom_segment(linewidth = 0.35, alpha = 0.55) +
    ggplot2::scale_y_continuous(breaks = seq_along(niveaux), labels = niveaux) +
    ggplot2::scale_colour_manual(values = c("+" = "#0072B2", "-" = "#D55E00")) +
    ggplot2::coord_cartesian(xlim = c(0, genome_length)) +
    ggplot2::labs(x = "Position (pb)", y = "Motif", colour = "Brin",
                  title = "Positions des occurrences") +
    ggplot2::theme_minimal()
}

#' Densité des occurrences en fenêtres non chevauchantes.
#'
#' @param df Table `motif_df`.
#' @param genome_length Longueur du génome en pb.
#' @param bins Nombre de fenêtres.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_motif_density(find_motif(dna, "ATG"), length(dna))}
plot_motif_density <- function(df, genome_length, bins = 50L) {
  bins <- max(1L, as.integer(bins))
  if (is.null(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot(data.frame(pos = numeric(1), densite = numeric(1)),
                           ggplot2::aes(pos, densite)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucune occurrence"))
  }
  centre <- (df$start + df$end) / 2
  # Adapte le nombre de fenêtres au nombre d'occurrences : avec trop peu de
  # hits, des fenêtres majoritairement vides ne montreraient rien.
  bins_eff <- max(5L, min(bins, as.integer(length(centre))))
  largeur <- max(1, ceiling(genome_length / bins_eff))
  bornes <- seq(0, genome_length, by = largeur)
  if (tail(bornes, 1L) < genome_length) bornes <- c(bornes, genome_length)
  idx <- findInterval(centre, bornes, right = FALSE, all.inside = TRUE)
  densite <- data.frame(
    start = head(bornes, -1L),
    n = as.integer(tabulate(idx, nbins = length(bornes) - 1L))
  )
  densite$centre <- densite$start + largeur / 2
  ggplot2::ggplot(densite, ggplot2::aes(
    x = centre, y = n,
    text = paste0("Fenêtre ", format(start, big.mark = " "), "-",
                  format(start + largeur, big.mark = " "), " pb<br>",
                  n, " occurrence(s)")
  )) +
    ggplot2::geom_col(fill = "#009E73", width = largeur * 0.9) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::coord_cartesian(xlim = c(0, genome_length)) +
    ggplot2::labs(x = "Position (pb)", y = "Occurrences par fenêtre",
                  title = "Densité des motifs") +
    ggplot2::theme_minimal()
}
