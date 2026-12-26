#' Digestion in silico : sites, coupures, fragments et résumé par enzyme.
#'
#' Les coordonnées sont 1-based et exprimées sur le brin direct. `cut_after = p`
#' signifie que le brin direct est coupé entre `p` et `p + 1`.

.colonnes_site <- c("enzyme", "site", "strand", "start", "end", "cut_after", "overhang")
.colonnes_fragment <- c("fragment", "start", "end", "length_bp", "left_end", "right_end")
.colonnes_resume_enzyme <- c("enzyme", "site", "n_sites", "unique_cutter", "overhang", "positions")

.site_vide <- function() {
  data.frame(enzyme = character(), site = character(), strand = character(),
             start = integer(), end = integer(), cut_after = integer(),
             overhang = character(), stringsAsFactors = FALSE)
}

.fragment_vide <- function() {
  data.frame(fragment = integer(), start = integer(), end = integer(),
             length_bp = integer(), left_end = character(), right_end = character(),
             stringsAsFactors = FALSE)
}

.resume_enzyme_vide <- function() {
  data.frame(enzyme = character(), site = character(), n_sites = integer(),
             unique_cutter = logical(), overhang = character(),
             positions = character(), stringsAsFactors = FALSE)
}

#' Charge le catalogue d'enzymes et ajoute les colonnes dérivées.
#'
#' @param path Chemin de `data/enzymes.csv`.
#' @return data.frame avec `site_len`, `overhang_nt`, `overhang`, `palindromic`.
#' @examples
#' \dontrun{enzymes <- load_enzymes()}
load_enzymes <- function(path = file.path("data", "enzymes.csv")) {
  if (!file.exists(path)) {
    stop("Catalogue d'enzymes introuvable : ", path, call. = FALSE)
  }
  enzymes <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  enzymes$site <- toupper(as.character(enzymes$site))
  enzymes$site_len <- nchar(enzymes$site, type = "chars")
  enzymes$overhang_nt <- as.integer(enzymes$cut_bottom) - as.integer(enzymes$cut_top)
  enzymes$overhang <- vapply(enzymes$overhang_nt, function(x) {
    if (x > 0L) sprintf("5' (%d nt)", x) else if (x < 0L) sprintf("3' (%d nt)", abs(x)) else "franc"
  }, character(1))
  enzymes$palindromic <- vapply(enzymes$site, function(s) {
    identical(s, as.character(Biostrings::reverseComplement(Biostrings::DNAString(s))))
  }, logical(1))
  enzymes
}

#' Trouve tous les sites de restriction d'un catalogue sur une séquence.
#'
#' @param dna `Biostrings::DNAString`.
#' @param enzymes Catalogue issu de `load_enzymes()`.
#' @param circular Séquence circulaire (recherche à cheval sur l'origine).
#' @return data.frame aux colonnes exactes de `site_df`, trié par `start`.
#' @examples
#' \dontrun{find_sites(Biostrings::DNAString("AAGAATTCAA"), load_enzymes()[1, ])}
find_sites <- function(dna, enzymes, circular = FALSE) {
  L <- as.integer(length(dna))
  if (is.null(enzymes) || nrow(enzymes) == 0L || L < 1L) return(.site_vide())

  max_site <- max(enzymes$site_len)
  subject <- if (isTRUE(circular)) {
    Biostrings::xscat(dna, XVector::subseq(dna, 1L, min(max_site - 1L, L)))
  } else {
    dna
  }

  morceaux <- list()
  k <- 0L
  wrap <- function(x) ((as.integer(x) - 1L) %% L) + 1L

  ajoute <- function(hits, brin, enzyme, site, cut_top, cut_bottom, overhang) {
    if (length(hits) == 0L) return(invisible(NULL))
    st <- as.integer(Biostrings::start(hits))
    en <- as.integer(Biostrings::end(hits))
    if (isTRUE(circular)) {
      garder <- st <= L
      st <- st[garder]
      en <- en[garder]
      if (length(st) == 0L) return(invisible(NULL))
      en <- wrap(en)
    }
    brut <- if (identical(brin, "+")) st + cut_top - 1L else en - cut_bottom
    if (isTRUE(circular)) brut <- wrap(brut)
    k <<- k + 1L
    morceaux[[k]] <<- data.frame(
      enzyme = rep(enzyme, length(st)), site = rep(site, length(st)),
      strand = rep(brin, length(st)), start = as.integer(st), end = as.integer(en),
      cut_after = as.integer(brut), overhang = rep(overhang, length(st)),
      stringsAsFactors = FALSE
    )
    invisible(NULL)
  }

  for (i in seq_len(nrow(enzymes))) {
    e <- enzymes[i, ]
    site <- as.character(e$site)
    if (e$site_len > length(subject)) next
    motif <- Biostrings::DNAString(site)
    ajoute(
      Biostrings::matchPattern(motif, subject, fixed = "subject"),
      "+", as.character(e$enzyme), site,
      as.integer(e$cut_top), as.integer(e$cut_bottom), as.character(e$overhang)
    )
    if (!isTRUE(e$palindromic)) {
      motif_rc <- Biostrings::reverseComplement(motif)
      ajoute(
        Biostrings::matchPattern(motif_rc, subject, fixed = "subject"),
        "-", as.character(e$enzyme), site,
        as.integer(e$cut_top), as.integer(e$cut_bottom), as.character(e$overhang)
      )
    }
  }

  if (length(morceaux) == 0L) return(.site_vide())
  df <- do.call(rbind, morceaux)
  df <- df[order(df$start, df$enzyme), , drop = FALSE]
  row.names(df) <- NULL
  df[, .colonnes_site, drop = FALSE]
}

#' Positions de coupure uniques et triées du brin direct.
#'
#' @param site_df Table `site_df`.
#' @param len Longueur de la séquence.
#' @param circular Séquence circulaire.
#' @return Vecteur d'entiers (positions `cut_after`).
#' @examples
#' \dontrun{cut_positions(sites, length(dna))}
cut_positions <- function(site_df, len, circular = FALSE) {
  if (is.null(site_df) || nrow(site_df) == 0L) return(integer(0))
  p <- as.integer(site_df$cut_after)
  if (isTRUE(circular)) {
    p <- ((p - 1L) %% len) + 1L
  } else {
    p <- p[p >= 1L & p <= len - 1L]
  }
  sort(unique(p))
}

# Noms des enzymes responsables de chaque coupure.
.noms_coupures <- function(site_df, len, circular = FALSE) {
  if (is.null(site_df) || nrow(site_df) == 0L) return(NULL)
  p <- as.integer(site_df$cut_after)
  if (isTRUE(circular)) {
    p <- ((p - 1L) %% len) + 1L
  } else {
    garder <- p >= 1L & p <= len - 1L
    p <- p[garder]
    site_df <- site_df[garder, , drop = FALSE]
  }
  if (length(p) == 0L) return(NULL)
  tapply(site_df$enzyme, p, function(x) paste(unique(as.character(x)), collapse = "/"))
}

#' Calcule les fragments d'une digestion simple ou multiple.
#'
#' @param len Longueur de la séquence.
#' @param cut_after Vecteur de positions de coupure (brin direct).
#' @param circular Séquence circulaire.
#' @param site_df Table `site_df` utilisée pour nommer les extrémités.
#' @return data.frame aux colonnes exactes de `fragment_df`.
#' @examples
#' \dontrun{digest_fragments(10, 3)}
digest_fragments <- function(len, cut_after, circular = FALSE, site_df = NULL) {
  len <- as.integer(len)
  if (len < 1L) return(.fragment_vide())
  noms <- .noms_coupures(site_df, len, circular)
  nom <- function(p) {
    if (is.null(noms)) return("enzyme")
    valeur <- noms[[as.character(p)]]
    if (is.null(valeur)) "enzyme" else unname(valeur)
  }

  if (isTRUE(circular)) {
    p <- sort(unique(((as.integer(cut_after) - 1L) %% len) + 1L))
    if (length(p) == 0L) {
      return(data.frame(fragment = 1L, start = 1L, end = as.integer(len),
                        length_bp = as.integer(len), left_end = "début",
                        right_end = "fin", stringsAsFactors = FALSE))
    }
    longueurs <- diff(c(p, p[1L] + len))
    starts <- ((p + 1L - 1L) %% len) + 1L
    ends <- c(p[-1L], p[1L])
    gauche <- vapply(p, nom, character(1))
    droite <- vapply(c(p[-1L], p[1L]), nom, character(1))
  } else {
    p <- sort(unique(as.integer(cut_after)))
    p <- p[p >= 1L & p <= len - 1L]
    bornes <- c(0L, p, as.integer(len))
    longueurs <- diff(bornes)
    starts <- bornes[-length(bornes)] + 1L
    ends <- bornes[-1L]
    gauche <- c("début", vapply(p, nom, character(1)))
    droite <- c(vapply(p, nom, character(1)), "fin")
  }

  data.frame(
    fragment = seq_along(longueurs),
    start = as.integer(starts), end = as.integer(ends),
    length_bp = as.integer(longueurs),
    left_end = as.character(gauche), right_end = as.character(droite),
    stringsAsFactors = FALSE
  )[, .colonnes_fragment, drop = FALSE]
}

#' Résumé par enzyme du nombre de sites et du type d'extrémité.
#'
#' @param site_df Table `site_df`.
#' @param enzymes Catalogue issu de `load_enzymes()`.
#' @return data.frame aux colonnes exactes de `enzyme_summary_df`, triée par enzyme.
#' @examples
#' \dontrun{enzyme_summary(sites, enzymes)}
enzyme_summary <- function(site_df, enzymes) {
  if (is.null(site_df) || nrow(site_df) == 0L) return(.resume_enzyme_vide())
  overhangs <- stats::setNames(enzymes$overhang, enzymes$enzyme)
  sites <- stats::setNames(enzymes$site, enzymes$enzyme)
  noms <- sort(unique(as.character(site_df$enzyme)))
  do.call(rbind, lapply(noms, function(nm) {
    positions <- sort(unique(site_df$start[site_df$enzyme == nm]))
    data.frame(
      enzyme = nm,
      site = if (nm %in% names(sites)) unname(sites[[nm]]) else unique(site_df$site[site_df$enzyme == nm])[1L],
      n_sites = length(positions),
      unique_cutter = length(positions) == 1L,
      overhang = if (nm %in% names(overhangs)) unname(overhangs[[nm]]) else "",
      positions = paste(positions, collapse = ", "),
      stringsAsFactors = FALSE
    )
  }))[, .colonnes_resume_enzyme, drop = FALSE]
}
