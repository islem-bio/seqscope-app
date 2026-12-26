#' Constantes partagées par les modules SeqScope.

# Palette Okabe-Ito : lisible par les daltoniens.
NT_COLORS <- c(A = "#009E73", C = "#0072B2", G = "#E69F00", T = "#D55E00")

# Codes génétiques disponibles dans l'interface (identifiants Biostrings).
# Convention Shiny : les noms sont les libellés affichés, les valeurs sont
# celles envoyées par le navigateur (donc les identifiants numériques).
GENETIC_CODES <- c(
  "Standard" = "1",
  "Mitochondrial (vertébrés)" = "2",
  "Mycoplasma / Spiroplasma" = "4",
  "Bactérien, archéen et plastidial" = "11"
)

# Échelle générique pour le gel virtuel (en pb).
LADDER_1KB <- c(10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500)

# Préréglages de motifs IUPAC (étape 7).
PRESET_MOTIFS <- c(
  "Boîte TATA (TATAWAW)" = "TATAWAW",
  "Boîte -10 / Pribnow (TATAAT)" = "TATAAT",
  "Boîte -35 (TTGACA)" = "TTGACA",
  "Shine-Dalgarno (AGGAGG)" = "AGGAGG",
  "Kozak (GCCRCCATGG)" = "GCCRCCATGG",
  "Polyadénylation (AATAAA)" = "AATAAA",
  "Site Chi E. coli (GCTGGTGG)" = "GCTGGTGG",
  "Dinucléotide CpG (CG)" = "CG",
  "Codon start (ATG)" = "ATG",
  "Codons stop (TAA,TAG,TGA)" = "TAA,TAG,TGA"
)

# Longueur minimale par défaut pour la recherche d'ORFs (en acides aminés).
DEFAULT_MIN_ORF_AA <- 100L

# Valeur de repli pour les compteurs du tableau de bord.
`%||%` <- function(x, y) if (is.null(x)) y else x

# Au-delà de 20 Mpb, une confirmation est demandée avant les calculs lourds
# (recherche d'ORFs sur 6 cadres, digestion par de nombreuses enzymes).
BIG_GENOME_BP <- 20e6

#' Indique si une séquence dépasse le seuil de confirmation.
#'
#' @param dna Objet XString ou NULL.
#' @param seuil Seuil en paires de bases (20 Mpb par défaut).
#' @return `TRUE` si la séquence est plus longue que le seuil.
#' @examples
#' needs_confirmation(Biostrings::DNAString("ATGC"))
needs_confirmation <- function(dna, seuil = BIG_GENOME_BP) {
  !is.null(dna) && length(dna) > seuil
}

#' Section repliable (accordéon) avec flèche d'ouverture / fermeture.
#'
#' @param titre Libellé affiché et identifiant du panneau.
#' @param ... Contenu de la section.
#' @param ouvert Si `TRUE`, la section est ouverte par défaut.
#' @return Élément HTML `bslib::accordion`.
#' @examples
#' \dontrun{section_repliable("Détails", shiny::tags$p("Contenu"))}
section_repliable <- function(titre, ..., ouvert = TRUE) {
  bslib::accordion(
    open = isTRUE(ouvert),
    bslib::accordion_panel(titre, ...)
  )
}
