#' Télécharge les cinq génomes d'exemple utilisés par SeqScope depuis NCBI.
#'
#' Le script vérifie la longueur de chaque séquence téléchargée et écrase
#' uniquement les fichiers dont le contenu est valide. À lancer une seule fois,
#' depuis la racine du dépôt, avec une connexion Internet.
#'
#' @return Invisible ; écrit `data/examples/<nom>.fasta` et affiche un résumé.
#' @examples
#' \dontrun{source("data-raw/download_examples.R")}
#'

if (!requireNamespace("rentrez", quietly = TRUE)) {
  stop("Le package 'rentrez' est nécessaire : install.packages('rentrez').", call. = FALSE)
}
if (!requireNamespace("Biostrings", quietly = TRUE)) {
  stop("Le package 'Biostrings' est nécessaire : BiocManager::install('Biostrings').", call. = FALSE)
}

accessions <- c(
  sars2   = "NC_045512.2",
  ecoli   = "NC_000913.3",
  phix174 = "NC_001422.1",
  lambda  = "NC_001416.1",
  puc19   = "L09137"
)

expected_lengths <- c(
  sars2   = 29903L,
  ecoli   = 4641652L,
  phix174 = 5386L,
  lambda  = 48502L,
  puc19   = 2686L
)

output_dir <- file.path("data", "examples")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

telecharge_un <- function(nom, accession) {
  chemin <- file.path(output_dir, paste0(nom, ".fasta"))
  fasta <- tryCatch(
    rentrez::entrez_fetch(
      db = "nuccore", id = accession, rettype = "fasta", retmode = "text"
    ),
    error = function(e) {
      warning(sprintf("%s (%s) : téléchargement impossible (%s).", nom, accession,
                      conditionMessage(e)), call. = FALSE)
      return(NULL)
    }
  )

  if (is.null(fasta) || !nzchar(trimws(fasta)) || !startsWith(trimws(fasta), ">")) {
    warning(sprintf("%s (%s) : réponse FASTA vide ou invalide ; fichier non écrit.",
                    nom, accession), call. = FALSE)
    return(invisible(FALSE))
  }

  temporaire <- tempfile(fileext = ".fasta")
  writeLines(fasta, temporaire)
  on.exit(unlink(temporaire), add = TRUE)

  set <- tryCatch(
    Biostrings::readDNAStringSet(temporaire),
    error = function(e) {
      warning(sprintf("%s (%s) : FASTA illisible (%s).", nom, accession,
                      conditionMessage(e)), call. = FALSE)
      return(NULL)
    }
  )
  if (is.null(set) || length(set) < 1L) {
    warning(sprintf("%s (%s) : aucun enregistrement trouvé.", nom, accession),
            call. = FALSE)
    return(invisible(FALSE))
  }
  if (length(set) > 1L) {
    warning(sprintf("%s (%s) : %d enregistrements reçus, seul le premier est conservé.",
                    nom, accession, length(set)), call. = FALSE)
    set <- set[1L]
  }

  obtenu <- as.integer(Biostrings::width(set))
  attendu <- expected_lengths[[nom]]
  if (!is.na(attendu) && obtenu != attendu) {
    warning(sprintf(
      "%s (%s) : longueur obtenue %d, attendue %d. Vérifier la version NCBI de l'accession.",
      nom, accession, obtenu, attendu
    ), call. = FALSE)
  }

  writeLines(fasta, chemin)
  message(sprintf("%-8s %-14s %10d pb  ->  %s", nom, accession, obtenu, chemin))
  invisible(TRUE)
}

message("Téléchargement des génomes d'exemple SeqScope depuis NCBI...")
resultats <- vapply(names(accessions), function(nm) {
  isTRUE(telecharge_un(nm, accessions[[nm]]))
}, logical(1))

message("\nRésumé : ", sum(resultats), "/", length(resultats), " fichiers téléchargés.")
if (!all(resultats)) {
  warning("Certains fichiers n'ont pas pu être téléchargés ; relancer le script ou récupérer les FASTA manuellement.",
          call. = FALSE)
}

invisible(resultats)
