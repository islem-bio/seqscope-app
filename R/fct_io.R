#' Lecture, validation et résumé des séquences FASTA de SeqScope.
#'
#' Toutes les erreurs destinées à l'utilisateur final sont émises en français
#' avec `stop()` ; les avertissements non bloquants sont renvoyés par
#' `validate_dna()` sous forme de vecteur de caractères.

# Alphabet IUPAC ADN autorisé (en plus de U, converti en T à la lecture).
.alphabet_adn <- c("A", "C", "G", "T", "N", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V")

#' Prépare les lignes d'un FASTA : en-tête, U -> T, contrôle de l'alphabet.
#'
#' @param txt Caractère ou vecteur de caractères contenant le FASTA brut.
#' @return Vecteur de caractères (lignes) prêt à être écrit puis relu.
#' @examples
#' \dontrun{.prepare_fasta_text("ATGAAATAA")}
.prepare_fasta_text <- function(txt) {
  txt <- paste(txt, collapse = "\n")
  lignes <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  est_en_tete <- startsWith(trimws(lignes), ">")
  if (!any(est_en_tete)) {
    lignes <- c(">sequence_collee", lignes)
  }

  seq_lignes <- !startsWith(trimws(lignes), ">")
  # Normalise les lignes de séquence (espaces, tabulations, CRLF, minuscules)
  # avant de les réécrire : readDNAStringSet n'accepte que des lettres IUPAC.
  lignes[seq_lignes] <- toupper(gsub("[[:space:]]", "", lignes[seq_lignes]))
  seq <- paste(lignes[seq_lignes], collapse = "")
  if (!nzchar(seq)) {
    stop("Fichier FASTA vide ou aucune séquence trouvée.", call. = FALSE)
  }

  # Les FASTA alignés contiennent souvent des tirets (gaps), parfois des
  # chiffres ou des points. Laissés en place, Biostrings::translate échoue
  # avec « not a base at pos ... ». On les retire et on le signale à l'entrée.
  nb_invalides <- nchar(seq) - nchar(gsub("[^A-Z]", "", seq))
  if (nb_invalides > 0L) {
    lignes[seq_lignes] <- gsub("[^A-Z]", "", lignes[seq_lignes])
    seq <- paste(lignes[seq_lignes], collapse = "")
    if (!nzchar(seq)) {
      stop("Fichier FASTA vide ou aucune séquence trouvée.", call. = FALSE)
    }
    attr(lignes, "invalid_removed") <- nb_invalides
  }

  if (grepl("U", seq, fixed = TRUE)) {
    lignes[seq_lignes] <- gsub("U", "T", lignes[seq_lignes], fixed = TRUE)
    seq <- gsub("U", "T", seq, fixed = TRUE)
    attr(lignes, "rna_converted") <- TRUE
  }

  caracteres <- unique(strsplit(gsub("[^A-Z]", "", seq), "", fixed = TRUE)[[1]])
  invalides <- setdiff(caracteres, .alphabet_adn)
  if (length(invalides) > 0L) {
    stop(
      "Cette séquence ressemble à une protéine : les lettres ",
      paste(head(invalides, 8L), collapse = ", "),
      " ne sont pas des bases ADN (alphabet IUPAC attendu : A, C, G, T, N, R, Y, S, W, K, M, B, D, H, V).",
      call. = FALSE
    )
  }

  lignes
}

#' Convertit des lignes FASTA en `DNAStringSet` majuscule et nommé.
#'
#' @param lignes Vecteur de caractères préparé par `.prepare_fasta_text()`.
#' @return `Biostrings::DNAStringSet` nommé.
#' @examples
#' \dontrun{.lire_fasta_lignes(c(">seq1", "ATGC"))}
.lire_fasta_lignes <- function(lignes) {
  nb_invalides <- attr(lignes, "invalid_removed")
  rna_converti <- attr(lignes, "rna_converted")
  temporaire <- tempfile(fileext = ".fasta")
  writeLines(lignes, temporaire)
  on.exit(unlink(temporaire), add = TRUE)

  set <- tryCatch(
    Biostrings::readDNAStringSet(temporaire),
    error = function(e) stop("Lecture FASTA impossible : ", conditionMessage(e), call. = FALSE)
  )
  if (length(set) == 0L) {
    stop("Aucun enregistrement trouvé dans ce fichier FASTA.", call. = FALSE)
  }

  set <- Biostrings::DNAStringSet(toupper(as.character(set)))
  noms <- names(set)
  if (is.null(noms)) noms <- rep("", length(set))
  noms[!nzchar(noms)] <- paste0("sequence_", which(!nzchar(noms)))
  names(set) <- noms
  if (!is.null(nb_invalides)) attr(set, "invalid_removed") <- nb_invalides
  if (isTRUE(rna_converti)) attr(set, "rna_converted") <- TRUE
  set
}

#' Lit un fichier FASTA (compatible `.gz`) et renvoie un `DNAStringSet`.
#'
#' @param path Chemin relatif ou absolu du fichier FASTA.
#' @return `Biostrings::DNAStringSet` nommé, en majuscules.
#' @examples
#' \dontrun{read_fasta_file("data/examples/sars2.fasta")}
read_fasta_file <- function(path) {
  if (!file.exists(path)) {
    stop("Fichier introuvable : ", path, call. = FALSE)
  }
  if (file.info(path)$size == 0) {
    stop("Fichier vide : ", path, call. = FALSE)
  }

  con <- if (grepl("[.]gz$", path, ignore.case = TRUE)) {
    gzfile(path, open = "rt")
  } else {
    file(path, open = "rt")
  }
  lignes <- readLines(con, warn = FALSE)
  close(con)

  .lire_fasta_lignes(.prepare_fasta_text(lignes))
}

#' Lit une séquence collée dans un champ de texte.
#'
#' Ajoute l'en-tête `>sequence_collee` si aucun n'est présent.
#'
#' @param text Séquence ou FASTA brut saisi par l'utilisateur.
#' @return `Biostrings::DNAStringSet` nommé, en majuscules.
#' @examples
#' read_fasta_text("ATGAAATAA")
read_fasta_text <- function(text) {
  if (is.null(text) || !any(nzchar(trimws(text)))) {
    stop("Aucune séquence collée : le champ de texte est vide.", call. = FALSE)
  }
  .lire_fasta_lignes(.prepare_fasta_text(text))
}

#' Valide un `DNAStringSet` et sépare erreurs bloquantes et avertissements.
#'
#' @param dna_set Objet à valider.
#' @return Liste `list(ok = lgl, errors = chr, warnings = chr)`.
#' @examples
#' validate_dna(Biostrings::DNAStringSet(c(s1 = "ATGAAATAA")))
validate_dna <- function(dna_set) {
  errors <- character(0)
  warnings <- character(0)

  nb_invalides <- attr(dna_set, "invalid_removed")
  if (!is.null(nb_invalides) && nb_invalides > 0L) {
    warnings <- c(warnings, sprintf(
      "%d caractère(s) non valide(s) (tirets d'alignement, chiffres, points...) ont été ignorés : la séquence a été nettoyée.",
      nb_invalides
    ))
  }
  if (isTRUE(attr(dna_set, "rna_converted"))) {
    warnings <- c(warnings, "Séquence ARN détectée : les U ont été convertis en T pour l'analyse ADN.")
  }

  if (is.null(dna_set) || !inherits(dna_set, "DNAStringSet") || length(dna_set) == 0L) {
    return(list(ok = FALSE, errors = "Aucun enregistrement à analyser.", warnings = warnings))
  }

  longueurs <- as.integer(Biostrings::width(dna_set))
  if (any(longueurs == 0L)) {
    errors <- c(errors, "Un enregistrement a une longueur de 0 pb.")
  }
  if (any(longueurs < 100L)) {
    warnings <- c(warnings, "Séquence très courte (moins de 100 pb) : les résultats peuvent être peu significatifs.")
  }
  if (any(longueurs > 50e6)) {
    warnings <- c(warnings, "Séquence très grande (plus de 50 Mpb) : l'analyse peut être lente.")
  }

  freq <- Biostrings::alphabetFrequency(dna_set, baseOnly = TRUE)
  n_pct <- 100 * freq[, "other"] / pmax(longueurs, 1L)
  if (any(n_pct > 10)) {
    warnings <- c(warnings, "Plus de 10 % de bases ambiguës (N ou codes IUPAC) : elles sont exclues du GC %.")
  }
  if (length(dna_set) > 1L) {
    warnings <- c(warnings, "Le fichier contient plusieurs enregistrements.")
  }

  list(ok = length(errors) == 0L, errors = errors, warnings = warnings)
}

#' Construit la table résumé d'un FASTA (table `seq_summary_df`).
#'
#' @param dna_set `Biostrings::DNAStringSet` nommé.
#' @return data.frame aux colonnes exactes de `seq_summary_df`.
#' @examples
#' seq_summary(Biostrings::DNAStringSet(c(s1 = "ATGC")))
seq_summary <- function(dna_set) {
  colonnes <- c("id", "description", "length_bp", "n_A", "n_C", "n_G", "n_T",
                "n_other", "gc_pct", "n_pct")
  if (is.null(dna_set) || length(dna_set) == 0L) {
    return(data.frame(
      id = character(), description = character(), length_bp = integer(),
      n_A = integer(), n_C = integer(), n_G = integer(), n_T = integer(),
      n_other = integer(), gc_pct = double(), n_pct = double(),
      stringsAsFactors = FALSE
    ))
  }

  freq <- Biostrings::alphabetFrequency(dna_set, baseOnly = TRUE)
  longueurs <- as.integer(Biostrings::width(dna_set))
  noms <- names(dna_set)
  if (is.null(noms)) noms <- paste0("sequence_", seq_along(dna_set))

  data.frame(
    id = as.character(noms),
    description = as.character(noms),
    length_bp = longueurs,
    n_A = as.integer(freq[, "A"]),
    n_C = as.integer(freq[, "C"]),
    n_G = as.integer(freq[, "G"]),
    n_T = as.integer(freq[, "T"]),
    n_other = as.integer(freq[, "other"]),
    gc_pct = 100 * (freq[, "G"] + freq[, "C"]) / pmax(freq[, "A"] + freq[, "C"] + freq[, "G"] + freq[, "T"], 1),
    n_pct = 100 * freq[, "other"] / pmax(longueurs, 1L),
    stringsAsFactors = FALSE
  )[, colonnes, drop = FALSE]
}

#' Liste les génomes d'exemple disponibles dans `data/examples`.
#'
#' @param dir Dossier contenant les fichiers `.fasta`.
#' @return Vecteur nommé : libellé lisible -> chemin du fichier.
#' @examples
#' \dontrun{list_examples()}
list_examples <- function(dir = file.path("data", "examples")) {
  libelles <- c(
    sars2 = "SARS-CoV-2 (NC_045512.2)",
    ecoli = "E. coli K-12 (NC_000913.3)",
    phix174 = "phiX174 (NC_001422.1)",
    lambda = "Phage lambda (NC_001416.1)",
    puc19 = "pUC19 (L09137)"
  )
  fichiers <- list.files(dir, pattern = "[.]fasta$", full.names = TRUE)
  noms <- tools::file_path_sans_ext(basename(fichiers))
  resultat <- fichiers
  names(resultat) <- ifelse(noms %in% names(libelles), libelles[noms], noms)
  resultat
}

#' Dossier des fichiers FASTA déposés par l'utilisateur.
#'
#' @return Chemin relatif du dossier local (créé au besoin par
#'   `save_uploaded_fasta()`).
#' @examples
#' \dontrun{uploads_dir()}
uploads_dir <- function() file.path("data", "uploads")

#' Liste les fichiers FASTA conservés localement après un chargement.
#'
#' @param dir Dossier des fichiers déposés (par défaut `data/uploads`).
#' @return Vecteur nommé : libellé `Local : ...` -> chemin du fichier.
#' @examples
#' \dontrun{list_local_examples()}
list_local_examples <- function(dir = uploads_dir()) {
  fichiers <- list.files(
    dir, pattern = "[.](fasta|fa|fna|fas|txt|gz)$",
    full.names = TRUE, ignore.case = TRUE
  )
  if (length(fichiers) == 0L) return(setNames(character(0), character(0)))
  noms <- basename(fichiers)
  resultat <- fichiers[order(noms)]
  names(resultat) <- paste0("Local : ", sort(noms))
  resultat
}

#' Copie un fichier uploadé dans le dossier local et renvoie son libellé.
#'
#' Le nom d'origine est nettoyé ; en cas de collision un suffixe `_1`, `_2`,
#' ... est ajouté afin de conserver tous les fichiers chargés.
#'
#' @param datapath Chemin temporaire du fichier reçu par `shiny::fileInput()`.
#' @param name Nom d'origine du fichier.
#' @param dir Dossier de destination (par défaut `data/uploads`).
#' @return Liste `list(label = "Local : ...", path = "...")`.
#' @examples
#' \dontrun{save_uploaded_fasta(datapath, "mon_genome.fasta")}
save_uploaded_fasta <- function(datapath, name, dir = uploads_dir()) {
  if (is.null(datapath) || !file.exists(datapath)) {
    stop("Fichier uploadé introuvable : ", datapath, call. = FALSE)
  }
  nom <- basename(name %||% "")
  # Translittération avant nettoyage : sinon « é » (2 octets UTF-8) deviendrait
  # deux tirets de soulignement.
  trans <- iconv(nom, from = "", to = "ASCII//TRANSLIT", sub = "")
  if (!is.na(trans) && nzchar(trans)) nom <- trans
  nom <- gsub("['\"`^~]", "", nom)
  nom <- gsub("[^A-Za-z0-9._-]", "_", nom)
  nom <- gsub("[._-]+$", "", nom)
  if (!nzchar(nom)) nom <- "sequence.fasta"
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  base <- tools::file_path_sans_ext(nom)
  ext <- tools::file_ext(nom)
  if (!nzchar(ext)) ext <- "fasta"
  dest <- file.path(dir, paste0(base, ".", ext))
  i <- 1L
  while (file.exists(dest)) {
    dest <- file.path(dir, sprintf("%s_%d.%s", base, i, ext))
    i <- i + 1L
  }
  if (!isTRUE(file.copy(datapath, dest, overwrite = FALSE))) {
    stop("Impossible de conserver le fichier local : ", dest, call. = FALSE)
  }
  list(label = paste0("Local : ", basename(dest)), path = dest)
}

#' Charge un génome d'exemple par son libellé ou son nom de fichier.
#'
#' Les fichiers conservés dans `data/uploads` sont également accessibles.
#'
#' @param name Nom court (`"sars2"`), libellé complet (`"Local : ..."`) ou
#'   chemin du fichier.
#' @param dir Dossier contenant les fichiers `.fasta`.
#' @param uploads Dossier des fichiers déposés par l'utilisateur.
#' @return `Biostrings::DNAStringSet` nommé.
#' @examples
#' \dontrun{load_example("sars2")}
load_example <- function(name, dir = file.path("data", "examples"),
                         uploads = uploads_dir()) {
  exemples <- c(list_examples(dir), list_local_examples(uploads))
  if (length(exemples) == 0L) {
    stop("Aucun génome d'exemple disponible dans ", dir, ".", call. = FALSE)
  }
  # `name` peut être le libellé complet, le nom court ou le chemin du fichier.
  libelles <- names(exemples)
  chemins <- unname(exemples)
  sans_prefixe <- sub("^Local : ", "", libelles)
  idx <- match(name, libelles)
  if (is.na(idx)) idx <- match(name, chemins)
  if (is.na(idx)) idx <- match(sub("^Local : ", "", name), sans_prefixe)
  if (is.na(idx)) {
    court <- tools::file_path_sans_ext(
      basename(sub("^Local : ", "", name))
    )
    idx <- match(court, tools::file_path_sans_ext(basename(sans_prefixe)))
    if (is.na(idx)) {
      idx <- match(court, tools::file_path_sans_ext(basename(chemins)))
    }
  }
  if (is.na(idx)) {
    stop("Exemple inconnu : ", name, ".", call. = FALSE)
  }
  read_fasta_file(unname(exemples[idx]))
}
