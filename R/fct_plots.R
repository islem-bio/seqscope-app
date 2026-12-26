#' Fonctions de construction des graphiques ggplot2 de SeqScope.
#'
#' Chaque fonction renvoie un objet `ggplot` réutilisable pour l'affichage,
#' l'export PNG et le rapport. Aucune fonction n'appelle Shiny.

#' Graphique de composition en bases.
#'
#' @param df data.frame(base, count, pct) issu de `base_composition()`.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_base_composition(base_composition(Biostrings::DNAString("ATGC")))}
plot_base_composition <- function(df) {
  couleurs <- c(NT_COLORS, "Autres" = "#999999")
  ggplot2::ggplot(df, ggplot2::aes(x = base, y = pct, fill = base,
                                   text = paste0(base, " : ", round(pct, 2), " %"))) +
    ggplot2::geom_col() +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", pct)),
                       vjust = -0.3, size = 3.2) +
    ggplot2::scale_fill_manual(values = couleurs, guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::labs(x = NULL, y = "Pourcentage (%)", title = "Composition en bases") +
    ggplot2::theme_minimal()
}

#' Courbe du GC % en fenêtre glissante.
#'
#' @param df data.frame(pos, gc_pct) issu de `gc_windows()`.
#' @param gc_global GC % global à afficher comme ligne horizontale (optionnel).
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_gc_windows(gc_windows(Biostrings::DNAString("ATGCAAGCTT"), 4))}
plot_gc_windows <- function(df, gc_global = NULL) {
  p <- ggplot2::ggplot(df, ggplot2::aes(
    x = pos, y = gc_pct,
    text = paste0("Position : ", format(pos, big.mark = " "), " pb<br>GC : ", round(gc_pct, 2), " %")
  )) +
    # group = 1 : l'esthétique text (infobulle) découperait sinon un groupe par point.
    ggplot2::geom_area(fill = "#0072B2", alpha = 0.15, group = 1) +
    ggplot2::geom_line(colour = "#0072B2", linewidth = 0.5, group = 1) +
    ggplot2::labs(x = "Position (pb)", y = "GC %", title = "GC % en fenêtre glissante") +
    ggplot2::theme_minimal()
  if (!is.null(gc_global)) {
    p <- p + ggplot2::geom_hline(
      yintercept = gc_global, linetype = "dashed", colour = "#D55E00", linewidth = 0.6
    )
  }
  p
}

#' Skew cumulé (courbe et aire) le long du génome.
#'
#' Le skew local a une amplitude très différente : il est tracé séparément par
#' `plot_gc_skew_local()` (deux panneaux superposés seraient illisibles).
#'
#' @param df data.frame(pos, skew, cum_skew) issu de `gc_skew()`.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_gc_skew(gc_skew(Biostrings::DNAString("ATGCAAGCTT"), 3))}
plot_gc_skew <- function(df) {
  if (is.null(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot(data.frame(pos = numeric(1), cum_skew = numeric(1)),
                           ggplot2::aes(pos, cum_skew)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucune fenêtre de skew"))
  }
  ggplot2::ggplot(df, ggplot2::aes(
    x = pos, y = cum_skew,
    text = paste0("Position : ", format(pos, big.mark = " "),
                  " pb<br>Skew cumulé : ", round(cum_skew, 4))
  )) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "#6c757d") +
    # group = 1 : l'esthétique text (infobulle) découperait sinon un groupe par point.
    ggplot2::geom_area(fill = "#E69F00", alpha = 0.2, group = 1) +
    ggplot2::geom_line(colour = "#E69F00", linewidth = 0.7, group = 1) +
    ggplot2::labs(x = "Position (pb)", y = "Skew cumulé", title = "GC skew cumulé") +
    ggplot2::theme_minimal()
}

#' Skew local par fenêtre (barres).
#'
#' @param df data.frame(pos, skew, cum_skew) issu de `gc_skew()`.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_gc_skew_local(gc_skew(Biostrings::DNAString("ATGCAAGCTT"), 3))}
plot_gc_skew_local <- function(df) {
  if (is.null(df) || nrow(df) == 0L) {
    return(ggplot2::ggplot(data.frame(pos = numeric(1), skew = numeric(1)),
                           ggplot2::aes(pos, skew)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucune fenêtre de skew"))
  }
  pas <- if (nrow(df) > 1L) stats::median(diff(sort(df$pos))) else 1
  ggplot2::ggplot(df, ggplot2::aes(
    x = pos, y = skew, fill = skew > 0,
    text = paste0("Position : ", format(pos, big.mark = " "),
                  " pb<br>Skew local : ", round(skew, 4))
  )) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "#6c757d") +
    ggplot2::geom_col(width = pas * 0.8) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "#D55E00"),
                               guide = "none", na.value = "#999999") +
    ggplot2::labs(x = "Position (pb)", y = "(G − C) / (G + C)",
                  title = "GC skew local") +
    ggplot2::theme_minimal()
}

#' Carte des ORFs sur les six cadres.
#'
#' @param orf_df Table `orf_df`.
#' @param genome_length Longueur du génome en pb.
#' @param selected Identifiant d'un ORF à mettre en évidence (optionnel).
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_orf_map(find_orfs(dna), length(dna))}
plot_orf_map <- function(orf_df, genome_length, selected = NULL) {
  niveaux <- c("+1", "+2", "+3", "-1", "-2", "-3")
  if (is.null(orf_df) || nrow(orf_df) == 0L) {
    return(ggplot2::ggplot(data.frame(x = c(0, genome_length), y = c(1, 6)),
                           ggplot2::aes(x, y)) +
      ggplot2::theme_minimal() +
      ggplot2::labs(x = "Position (pb)", y = "Cadre", title = "Aucun ORF trouvé"))
  }
  df <- orf_df
  df$frame_label <- factor(df$frame_label, levels = niveaux)
  df$y <- as.integer(df$frame_label)
  # Segment épais par ORF : geom_rect + infobulle créait UNE trace plotly par
  # ORF (près de 6 000 sur E. coli) et bloquait le navigateur. geom_segment
  # ne produit que 2 traces, une par brin, avec les mêmes infobulles.
  df$couleur <- if (is.null(selected)) {
    as.character(df$strand)
  } else {
    ifelse(as.character(df$orf_id) == selected,
           paste0(as.character(df$strand), " (sélectionné)"),
           as.character(df$strand))
  }
  ggplot2::ggplot(df, ggplot2::aes(
    x = start, xend = end, y = y, yend = y,
    colour = couleur, key = orf_id,
    text = paste0(orf_id, "<br>", start, "-", end, " pb<br>",
                  length_aa, " aa<br>Cadre ", frame_label)
  )) +
    ggplot2::geom_segment(linewidth = 6, lineend = "butt") +
    ggplot2::scale_y_continuous(breaks = 1:6, labels = niveaux) +
    ggplot2::scale_colour_manual(
      values = c("+" = "#0072B2", "-" = "#D55E00",
                 "+ (sélectionné)" = "#6A3D9A", "- (sélectionné)" = "#6A3D9A"),
      name = "Brin"
    ) +
    ggplot2::coord_cartesian(xlim = c(0, genome_length)) +
    ggplot2::labs(x = "Position (pb)", y = "Cadre", title = "Carte des ORFs") +
    ggplot2::theme_minimal()
}

#' Histogramme des longueurs d'ORFs (en acides aminés).
#'
#' @param orf_df Table `orf_df`.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_orf_hist(find_orfs(dna))}
plot_orf_hist <- function(orf_df) {
  if (is.null(orf_df) || nrow(orf_df) == 0L) {
    return(ggplot2::ggplot(data.frame(length_aa = numeric()),
                           ggplot2::aes(length_aa)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucun ORF trouvé"))
  }
  ggplot2::ggplot(orf_df, ggplot2::aes(length_aa)) +
    ggplot2::geom_histogram(bins = 50, fill = "#009E73", colour = "white") +
    ggplot2::scale_x_log10() +
    ggplot2::labs(x = "Longueur (aa, échelle log)", y = "Nombre d'ORFs") +
    ggplot2::theme_minimal()
}

#' Nombre d'ORFs par cadre de lecture.
#'
#' @param orf_df Table `orf_df`.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_orf_frames(find_orfs(dna))}
plot_orf_frames <- function(orf_df) {
  niveaux <- c("+1", "+2", "+3", "-1", "-2", "-3")
  if (is.null(orf_df) || nrow(orf_df) == 0L) {
    return(ggplot2::ggplot(data.frame(frame_label = factor(levels = niveaux)),
                           ggplot2::aes(frame_label)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucun ORF trouvé"))
  }
  df <- as.data.frame(table(factor(orf_df$frame_label, levels = niveaux)))
  names(df) <- c("frame_label", "n")
  ggplot2::ggplot(df, ggplot2::aes(frame_label, n)) +
    ggplot2::geom_col(fill = "#E69F00") +
    ggplot2::labs(x = "Cadre", y = "Nombre d'ORFs") +
    ggplot2::theme_minimal()
}

#' Gel virtuel : bandes blanches sur fond noir, axe des tailles logarithmique.
#'
#' @param lanes Liste nommé de vecteurs de tailles de fragments (pb).
#' @param ladder Tailles de l'échelle (pb).
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_virtual_gel(list("EcoRI" = c(1000, 2000)))}
plot_virtual_gel <- function(lanes, ladder = LADDER_1KB) {
  tout <- unlist(lanes, use.names = FALSE)
  if (is.null(tout) || length(tout) == 0L) tout <- as.numeric(ladder)
  maxima <- max(c(as.numeric(tout), as.numeric(ladder)))
  noms <- names(lanes)
  if (is.null(noms)) noms <- paste0("Piste ", seq_along(lanes))
  df <- do.call(rbind, lapply(seq_along(lanes), function(i) {
    tailles <- as.numeric(lanes[[i]])
    data.frame(
      lane = noms[i], pos = i, size = tailles,
      intensite = pmin(1, 0.35 + 0.65 * sqrt(tailles / maxima)),
      stringsAsFactors = FALSE
    )
  }))
  df$lane <- factor(df$lane, levels = noms)
  df$infobulle <- paste0(df$lane, "<br>", format(df$size, big.mark = " "), " pb")
  ggplot2::ggplot(df, ggplot2::aes(x = pos)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = pos - 0.35, xend = pos + 0.35,
                   y = size, yend = size),
      colour = "white", linewidth = 2.5, alpha = 0.85
    ) +
    ggplot2::geom_point(
      ggplot2::aes(y = size, text = infobulle),
      colour = "white", size = 0.5, alpha = 0.01, show.legend = FALSE
    ) +
    ggplot2::scale_x_continuous(breaks = seq_along(noms), labels = noms) +
    ggplot2::scale_y_log10(
      breaks = ladder, labels = paste0(ladder, " pb"),
      # Les petits fragments (et l'échelle) restent visibles : la borne basse
      # suit la plus petite taille tracée.
      limits = c(max(10, min(c(as.numeric(tout), as.numeric(ladder))) / 2),
                 maxima * 1.4)
    ) +
    ggplot2::labs(x = NULL, y = "Taille (pb, échelle log)", title = "Gel virtuel") +
    ggplot2::theme_dark() +
    ggplot2::theme(legend.position = "none",
                   axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

#' Carte des sites de restriction le long du génome.
#'
#' @param site_df Table `site_df`.
#' @param genome_length Longueur du génome en pb.
#' @param circular Séquence circulaire.
#' @return Objet ggplot.
#' @examples
#' \dontrun{plot_site_map(sites, length(dna))}
plot_site_map <- function(site_df, genome_length, circular = FALSE) {
  if (is.null(site_df) || nrow(site_df) == 0L) {
    return(ggplot2::ggplot(data.frame(x = c(0, genome_length), y = c(0, 1)),
                           ggplot2::aes(x, y)) +
      ggplot2::theme_minimal() + ggplot2::labs(title = "Aucun site trouvé"))
  }
  # Un site de 6 pb est invisible à l'échelle d'un génome : on trace un losange
  # par site, une ligne par enzyme réellement présente.
  df <- site_df
  df$enzyme <- factor(df$enzyme, levels = rev(sort(unique(as.character(df$enzyme)))))
  df$y <- as.numeric(df$enzyme)
  ggplot2::ggplot(df, ggplot2::aes(
    x = (start + end) / 2, y = y, colour = strand, shape = strand,
    key = paste0(enzyme, ":", start),
    text = paste0(enzyme, "<br>", start, "-", end, " pb<br>Coupure apr\u00e8s ", cut_after)
  )) +
    ggplot2::geom_segment(ggplot2::aes(x = start, xend = end, y = y, yend = y),
                          colour = "#adb5bd", linewidth = 0.4) +
    ggplot2::geom_point(size = 2.2, alpha = 0.85) +
    ggplot2::scale_shape_manual(values = c("+" = 17, "-" = 25)) +
    ggplot2::scale_colour_manual(values = c("+" = "#0072B2", "-" = "#D55E00")) +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(df$enzyme)),
                                labels = levels(df$enzyme)) +
    ggplot2::coord_cartesian(xlim = c(0, genome_length)) +
    ggplot2::labs(x = "Position (pb)", y = "Enzyme", title = "Carte des sites") +
    ggplot2::theme_minimal()
}

#' Décime un data.frame avant affichage interactif (au plus 5 000 lignes).
#'
#' @param df Table à décimer.
#' @param max_points Nombre maximum de lignes conservées.
#' @return Table décimée, avec un nom de ligne stable.
#' @examples
#' nrow(decimate_for_plot(data.frame(x = 1:20000), 5000L))
decimate_for_plot <- function(df, max_points = 5000L) {
  if (is.null(df) || nrow(df) <= max_points) return(df)
  idx <- sort(unique(round(seq.int(1, nrow(df), length.out = max_points))))
  df[idx, , drop = FALSE]
}

#' Convertit un ggplot en graphique interactive plotly (barre d'outils réduite).
#'
#' @param p Objet ggplot.
#' @param n_points Nombre de points de la trace (WebGL au-delà de 50 000).
#' @param source Identifiant de source pour `plotly::event_data()` (optionnel).
#' @return Objet plotly.
#' @examples
#' \dontrun{plotly_ready(plot_base_composition(df), 5)}
plotly_ready <- function(p, n_points = NULL, source = NULL) {
  if (is.null(source)) source <- "A"
  out <- suppressWarnings(plotly::ggplotly(p, tooltip = "text", source = source))
  # Le mode WebGL reste réservé aux très grands nuages de points : sur des
  # traces de quelques milliers de points il ralentit le navigateur et peut
  # laisser le spinner de chargement actif.
  if (!is.null(n_points) && n_points > 50000L) out <- plotly::toWebGL(out)
  out <- plotly::config(
    out, displaylogo = FALSE,
    modeBarButtonsToRemove = c("sendDataToCloud", "select2d", "lasso2d",
                               "autoScale2d", "toggleSpikelines")
  )
  if (!identical(source, "A")) out <- plotly::event_register(out, "plotly_click")
  out
}
