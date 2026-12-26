#' Export des résultats : noms de fichiers, CSV, FASTA, PNG et rapport.
#'
#' Toutes les écritures reçoivent un chemin fourni par `downloadHandler()` :
#' rien n'est écrit ailleurs que dans `tempdir()` ou dans ce fichier.

#' Construit un nom de fichier `<id>_<analyse>_<AAAAMMJJ>.<ext>`.
#'
#' L'identifiant est réduit à son premier mot et nettoyé des caractères
#' interdits ; il est tronqué à `max_id` caractères.
#'
#' @param id Identifiant de la séquence (ex. en-tête FASTA).
#' @param analyse Nom court de l'analyse (ex. `"orfs"`).
#' @param ext Extension sans point (`"csv"`, `"fasta"`, `"png"`, `"html"`).
#' @param date Date à inscrire (par défaut le jour courant).
#' @param max_id Longueur maximale de l'identifiant conservé.
#' @return Chaîne de caractères.
#' @examples
#' export_filename("NC_045512.2 SARS-CoV-2", "orfs", "csv", as.Date("2026-01-31"))
export_filename <- function(id, analyse, ext, date = Sys.Date(), max_id = 40L) {
  id <- as.character(id)
  if (length(id) == 0L || is.na(id[1L]) || !nzchar(id[1L])) id <- "sequence" else id <- id[1L]
  id <- sub("[[:space:]].*$", "", id)
  id <- gsub("[^A-Za-z0-9._-]", "_", id)
  if (!nzchar(id)) id <- "sequence"
  analyse <- gsub("[^A-Za-z0-9._-]", "_", as.character(analyse))
  ext <- sub("^[.]", "", as.character(ext))
  paste0(substr(id, 1L, max_id), "_", analyse, "_", format(date, "%Y%m%d"), ".", ext)
}

#' Écrit une table en CSV (UTF-8) ou en CSV « Excel FR » (point-virgule).
#'
#' @param df data.frame à écrire.
#' @param file Chemin de destination.
#' @param excel_fr Si `TRUE`, utilise `write.csv2` (séparateur `;`, virgule décimale).
#' @return Chemin du fichier, invisiblement.
#' @examples
#' \dontrun{write_table_csv(mtcars, tempfile(fileext = ".csv"))}
write_table_csv <- function(df, file, excel_fr = FALSE) {
  if (is.null(df)) stop("Aucune table à exporter.", call. = FALSE)
  if (!is.data.frame(df)) df <- as.data.frame(df, stringsAsFactors = FALSE)
  if (isTRUE(excel_fr)) {
    utils::write.csv2(df, file = file, row.names = FALSE, fileEncoding = "UTF-8")
  } else {
    utils::write.csv(df, file = file, row.names = FALSE, fileEncoding = "UTF-8")
  }
  invisible(file)
}

#' Écrit un `XStringSet` en FASTA, en garantissant des noms uniques.
#'
#' Les espaces des noms sont remplacés par `_` et les noms manquants ou
#' dupliqués sont suffixés.
#'
#' @param x `Biostrings::XStringSet` (ADN, ARN ou acides aminés).
#' @param file Chemin de destination.
#' @return Chemin du fichier, invisiblement.
#' @examples
#' \dontrun{write_fasta_export(Biostrings::DNAStringSet(c(s1 = "ATGC")), tempfile())}
write_fasta_export <- function(x, file) {
  if (is.null(x) || length(x) == 0L) stop("Aucune séquence à exporter.", call. = FALSE)
  noms <- names(x)
  if (is.null(noms)) noms <- rep("", length(x))
  noms[is.na(noms)] <- ""
  noms <- gsub("[[:space:]]+", "_", trimws(noms))
  vides <- !nzchar(noms)
  noms[vides] <- paste0("sequence_", which(vides))
  noms <- make.unique(noms, sep = "_")
  names(x) <- noms
  Biostrings::writeXStringSet(x, filepath = file, format = "fasta")
  invisible(file)
}

#' Enregistre un graphique ggplot en PNG (300 dpi par défaut).
#'
#' @param p Objet ggplot.
#' @param file Chemin de destination.
#' @param width,height Dimensions en pouces.
#' @param dpi Résolution.
#' @return Chemin du fichier, invisiblement.
#' @examples
#' \dontrun{save_plot_png(p, tempfile(fileext = ".png"))}
save_plot_png <- function(p, file, width = 8, height = 5, dpi = 300) {
  if (is.null(p)) stop("Aucun graphique à exporter.", call. = FALSE)
  ggplot2::ggsave(filename = file, plot = p, width = width, height = height,
                  dpi = dpi, units = "in", bg = "white")
  invisible(file)
}

#' Rend le rapport HTML paramétré depuis un `.Rmd` copié dans `tempdir()`.
#'
#' @param params Liste de paramètres transmis au `.Rmd`.
#' @param rmd Chemin du modèle `.Rmd`.
#' @param output_file Chemin du HTML à produire.
#' @return Chemin du HTML, invisiblement.
#' @examples
#' \dontrun{render_report(list(id = "sars2"), output_file = tempfile(fileext = ".html"))}
render_report <- function(params, rmd = file.path("report", "report.Rmd"),
                          output_file = tempfile(fileext = ".html")) {
  if (!file.exists(rmd)) stop("Modèle de rapport introuvable : ", rmd, call. = FALSE)
  if (!rmarkdown::pandoc_available()) {
    stop("Pandoc est requis pour générer le rapport HTML et n'est pas installé.", call. = FALSE)
  }
  modele <- tempfile(fileext = ".Rmd")
  file.copy(rmd, modele, overwrite = TRUE)
  rmarkdown::render(
    modele, output_file = output_file, params = params, quiet = TRUE,
    envir = new.env(parent = globalenv())
  )
  invisible(output_file)
}
