# Validation des ORFs détectés contre les CDS annotés de NCBI.
#
# Usage (depuis la racine du dépôt) :
#   Rscript data-raw/validate_orfs.R data/examples/sars2.fasta data-raw/cds_sars2.fasta [min_aa]
#
# Où obtenir le FASTA de CDS :
#   rentrez::entrez_fetch(db = "nuccore", id = "NC_045512.2",
#                         rettype = "fasta_cds_na", retmode = "text")
#   (NCBI : Send to -> Coding Sequences -> FASTA Nucleotide) ; les en-têtes
#   contiennent [location=...], y compris complement(...) et join(...).
#
# Sensibilité = part des CDS annotés dont (brin, position du stop) coïncide
# avec un ORF détecté. Précision = part des ORFs détectés qui correspondent
# à un CDS annoté. Les deux sont ventilées par classe de longueur d'ORF.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage : Rscript data-raw/validate_orfs.R <genome.fasta> <cds.fasta> [min_aa]",
       call. = FALSE)
}
genome_path <- args[[1L]]
cds_path <- args[[2L]]
min_aa <- if (length(args) >= 3L) as.integer(args[[3L]]) else 50L

for (f in list.files("R", pattern = "^(fct|utils)_.*[.]R$", full.names = TRUE)) source(f)

dna <- read_fasta_file(genome_path)[[1L]]

# --- Parsing des en-têtes de CDS -------------------------------------------
entetes <- grep("^>", readLines(cds_path, warn = FALSE), value = TRUE)
locations <- regmatches(entetes, regexpr("\\[location=[^]]+\\]", entetes))
if (length(locations) != length(entetes)) {
  stop("En-têtes sans [location=...] : ce fichier n'est pas un FASTA de CDS NCBI.",
       call. = FALSE)
}
locations <- sub("^\\[location=", "", sub("\\]$", "", locations))

parse_location <- function(loc) {
  morceaux <- regmatches(loc, gregexpr("[0-9]+\\.\\.[0-9]+", loc))[[1L]]
  bornes <- do.call(rbind, strsplit(morceaux, "..", fixed = TRUE))
  data.frame(
    start = min(as.integer(bornes[, 1L])), end = max(as.integer(bornes[, 2L])),
    strand = if (grepl("complement", loc, fixed = TRUE)) "-" else "+",
    stringsAsFactors = FALSE
  )
}
cds <- do.call(rbind, lapply(locations, parse_location))
# Position du stop sur le brin direct (le CDS annoté inclut le codon stop).
cds$stop_pos <- ifelse(cds$strand == "+", cds$end, cds$start)
cds$length_aa <- (cds$end - cds$start + 1L) %/% 3L - 1L

# --- Détection des ORFs -----------------------------------------------------
orfs <- find_orfs(dna, min_aa = min_aa)
orfs$stop_pos <- ifelse(orfs$strand == "+", orfs$end, orfs$start)
orf_cle <- paste(orfs$strand, orfs$stop_pos)
cds_cle <- paste(cds$strand, cds$stop_pos)

cds$detecte <- cds_cle %in% orf_cle
orfs$annote <- orf_cle %in% cds_cle

classes <- c("50-99 aa", "100-199 aa", "200-499 aa", "500 aa et +")
classer <- function(n) cut(n, breaks = c(50, 100, 200, 500, Inf), right = FALSE,
                          labels = classes, include.lowest = TRUE)
cds$classe <- classer(pmax(cds$length_aa, 50L))
orfs$classe <- classer(pmax(orfs$length_aa, 50L))

resume <- do.call(rbind, lapply(classes, function(cl) {
  a <- cds[cds$classe == cl, , drop = FALSE]
  o <- orfs[orfs$classe == cl, , drop = FALSE]
  data.frame(
    classe = cl,
    n_cds = nrow(a),
    sensibilite = if (nrow(a) == 0L) NA_real_ else mean(a$detecte),
    n_orfs = nrow(o),
    precision = if (nrow(o) == 0L) NA_real_ else mean(o$annote)
  )
}))
resume <- rbind(resume, data.frame(
  classe = "toutes", n_cds = nrow(cds), sensibilite = mean(cds$detecte),
  n_orfs = nrow(orfs), precision = mean(orfs$annote)
))

cat("Validation des ORFs :", basename(genome_path), "vs", basename(cds_path),
    "(min_aa =", min_aa, ")\n\n")
print(resume, row.names = FALSE)
cat("\nÉcarts attendus : ORFs imbriqués ou alternatifs non conservés (nested = FALSE),\n",
    "codons d'initiation alternatifs (ATG seul ici) et ORFs courts fortuits.\n",
    sep = "")
