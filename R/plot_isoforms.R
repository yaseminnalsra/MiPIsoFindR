suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(GenomicRanges)
  library(IRanges)
})

# ------------------------------------------------------------------
# Helper: Select top_n rows plus any user-requested transcript patterns
# ------------------------------------------------------------------
select_plot_isoforms <- function(ranked_df, top_n = 6L, include_ids = NULL) {
  idx <- seq_len(min(as.integer(top_n), nrow(ranked_df)))
  
  if (!is.null(include_ids) && length(include_ids) > 0L) {
    extra_idx <- unique(unlist(lapply(include_ids, function(pat) {
      grep(pat, ranked_df$transcript_id, fixed = FALSE)
    })))
    idx <- sort(unique(c(idx, extra_idx)))
  }
  
  sub_df <- ranked_df[idx, , drop = FALSE]
  sub_df$y_num <- rev(seq_len(nrow(sub_df)))
  sub_df$y_label <- paste0(
    "#", sub_df$rank, "  ", sub_df$transcript_id,
    ifelse(sub_df$is_canonical, " [Canonical]", "")
  )
  sub_df
}

# ------------------------------------------------------------------
# Panel A: Genomic FANTOM5 CAGE peaks + isoform TSS / 1st exon track
# ------------------------------------------------------------------
plot_cage_promoter_panel <- function(sub_df, tx_bundle, cage_gr, pad_min = 250L) {
  is_minus <- (tx_bundle$strand == "-")
  
  tss_min <- min(sub_df$tss, na.rm = TRUE)
  tss_max <- max(sub_df$tss, na.rm = TRUE)
  span    <- max(tss_max - tss_min, 100L)
  pad     <- max(as.integer(pad_min), as.integer(round(span * 0.18)))
  
  win_min <- tss_min - pad
  win_max <- tss_max + pad
  
  # Extract same-strand FANTOM5 CAGE peaks within the promoter window
  win_gr <- GRanges(
    seqnames = tx_bundle$chr,
    ranges   = IRanges(start = win_min, end = win_max),
    strand   = tx_bundle$strand
  )
  ov <- suppressWarnings(findOverlaps(cage_gr, win_gr, ignore.strand = FALSE))
  
  if (length(ov) > 0L) {
    pk <- cage_gr[queryHits(ov)]
    peak_df <- data.frame(
      start  = pmax(start(pk), win_min),
      end    = pmin(end(pk), win_max),
      summit = pmin(pmax(mcols(pk)$summit, win_min), win_max),
      score  = mcols(pk)$score,
      height = log10(mcols(pk)$score + 1),
      stringsAsFactors = FALSE
    )
    top_pk <- peak_df[which.max(peak_df$score), , drop = FALSE]
    guide_x <- top_pk$summit[1]
  } else {
    peak_df <- data.frame()
    top_pk  <- data.frame()
    guide_x <- NA_real_
  }
  
  # Clip transcript exons and backbones to the promoter window
  exon_rows <- list()
  line_rows <- list()
  
  for (i in seq_len(nrow(sub_df))) {
    tid   <- sub_df$transcript_id[i]
    y_val <- sub_df$y_num[i]
    tx    <- tx_bundle$transcripts[[tid]]
    
    # Transcript span inside the window (from TSS toward 3' end)
    tx_l <- max(tx$start, win_min)
    tx_r <- min(tx$end, win_max)
    if (tx_l <= tx_r) {
      line_rows[[length(line_rows) + 1L]] <- data.frame(
        x_start = tx_l, x_end = tx_r, y = y_val
      )
    }
    
    ex <- tx$exons
    keep_ex <- ex$end >= win_min & ex$start <= win_max
    if (any(keep_ex)) {
      ex_sub <- ex[keep_ex, , drop = FALSE]
      exon_rows[[length(exon_rows) + 1L]] <- data.frame(
        xmin = pmax(ex_sub$start, win_min),
        xmax = pmin(ex_sub$end, win_max),
        ymin = y_val - 0.18,
        ymax = y_val + 0.18
      )
    }
  }
  
  line_df <- if (length(line_rows) > 0L) do.call(rbind, line_rows) else data.frame()
  exon_df <- if (length(exon_rows) > 0L) do.call(rbind, exon_rows) else data.frame()
  
  # Shared genomic x-axis scale (reversed on '-' strand so 5' -> 3' reads left to right)
  x_scale_top <- if (is_minus) {
    scale_x_reverse(limits = c(win_max, win_min), expand = expansion(mult = c(0.01, 0.01)))
  } else {
    scale_x_continuous(limits = c(win_min, win_max), expand = expansion(mult = c(0.01, 0.01)))
  }
  
  x_scale_bot <- if (is_minus) {
    scale_x_reverse(
      limits = c(win_max, win_min),
      labels = label_comma(),
      expand = expansion(mult = c(0.01, 0.01))
    )
  } else {
    scale_x_continuous(
      limits = c(win_min, win_max),
      labels = label_comma(),
      expand = expansion(mult = c(0.01, 0.01))
    )
  }
  
  # --- Panel A1: FANTOM5 CAGE signal track ---
  p_cage <- ggplot()
  if (!is.na(guide_x)) {
    p_cage <- p_cage +
      geom_vline(xintercept = guide_x, linetype = "dotted", color = "#0D9488", linewidth = 0.55)
  }
  
  if (nrow(peak_df) > 0L) {
    max_h <- max(peak_df$height, na.rm = TRUE)
    p_cage <- p_cage +
      geom_rect(
        data = peak_df,
        aes(xmin = start, xmax = end, ymin = 0, ymax = height),
        fill = "#0D9488", color = "#0F766E", alpha = 0.75, linewidth = 0.25
      ) +
      geom_segment(
        data = peak_df,
        aes(x = summit, xend = summit, y = 0, yend = height),
        color = "#115E59", linewidth = 0.75
      ) +
      annotate(
        "text",
        x     = top_pk$summit[1],
        y     = top_pk$height[1] + max_h * 0.14,
        label = sprintf("Main CAGE peak (score: %s)", comma(round(top_pk$score[1]))),
        size  = 3.0, fontface = "bold", color = "#0F766E", hjust = 0.5
      ) +
      scale_y_continuous(
        limits = c(0, max_h * 1.28),
        breaks = pretty_breaks(n = 3),
        expand = expansion(mult = c(0, 0.02))
      )
  } else {
    p_cage <- p_cage +
      annotate(
        "text",
        x     = (win_min + win_max) / 2,
        y     = 0.5,
        label = "No FANTOM5 CAGE peaks detected in this promoter window",
        size  = 3.2, color = "#64748B", fontface = "italic"
      ) +
      scale_y_continuous(limits = c(0, 1), breaks = NULL)
  }
  
  p_cage <- p_cage +
    x_scale_top +
    labs(
      title = "A. Genomic Promoter & FANTOM5 CAGE TSS Signal",
      y     = "CAGE\nlog10(score+1)",
      x     = NULL
    ) +
    theme_minimal(base_size = 10.5) +
    theme(
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "#F8FAFC", color = "#E2E8F0", linewidth = 0.4),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(color = "#E2E8F0", linewidth = 0.35),
      panel.grid.major.y = element_line(color = "#E2E8F0", linewidth = 0.35),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      axis.title.y       = element_text(size = 8.5, color = "#334155"),
      plot.title         = element_text(face = "bold", size = 11, color = "#0F172A", margin = margin(b = 4)),
      plot.margin        = margin(6, 14, 2, 10)
    )
  
  # --- Panel A2: Genomic TSS & 1st Exon track (aligned directly under CAGE) ---
  sub_df$tss_match_group <- ifelse(
    sub_df$cage_status %in% c("Exact_Match", "Near"),
    "CAGE-supported TSS (<=150 bp)",
    "Outside CAGE peak (>150 bp)"
  )
  
  p_genomic <- ggplot()
  if (!is.na(guide_x)) {
    p_genomic <- p_genomic +
      geom_vline(xintercept = guide_x, linetype = "dotted", color = "#0D9488", linewidth = 0.55)
  }
  
  if (nrow(line_df) > 0L) {
    p_genomic <- p_genomic +
      geom_segment(
        data = line_df,
        aes(x = x_start, xend = x_end, y = y, yend = y),
        color = "#94A3B8", linewidth = 0.75
      )
  }
  
  if (nrow(exon_df) > 0L) {
    p_genomic <- p_genomic +
      geom_rect(
        data = exon_df,
        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        fill = "#64748B", color = "#334155", linewidth = 0.25
      )
  }
  
  tss_colors <- c(
    "CAGE-supported TSS (<=150 bp)" = "#0D9488",
    "Outside CAGE peak (>150 bp)"   = "#DC2626"
  )
  present_tss <- intersect(names(tss_colors), unique(sub_df$tss_match_group))
  
  x_axis_label <- sprintf(
    "Genomic coordinate on %s (bp, 5' -> 3' on '%s' strand%s)",
    tx_bundle$chr, tx_bundle$strand,
    if (is_minus) ", reversed axis" else ""
  )
  
  p_genomic <- p_genomic +
    geom_point(
      data = sub_df,
      aes(x = tss, y = y_num, color = tss_match_group),
      shape = 16, size = 3.0
    ) +
    scale_color_manual(
      name   = NULL,
      values = tss_colors[present_tss],
      breaks = present_tss
    ) +
    x_scale_bot +
    scale_y_continuous(
      breaks = sub_df$y_num,
      labels = sub_df$y_label,
      expand = expansion(add = c(0.45, 0.45))
    ) +
    labs(x = x_axis_label, y = NULL) +
    theme_minimal(base_size = 10.5) +
    theme(
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(color = "#E2E8F0", linewidth = 0.35),
      axis.text.y        = element_text(face = "bold", color = "#0F172A", size = 9.2),
      axis.text.x        = element_text(color = "#334155", size = 8.8),
      axis.title.x       = element_text(size = 9.2, color = "#334155", margin = margin(t = 4)),
      legend.position    = "bottom",
      legend.text        = element_text(size = 8.8, color = "#1E293B"),
      legend.margin      = margin(t = 2, b = 4),
      plot.margin        = margin(2, 14, 6, 10)
    )
  
  list(cage = p_cage, genomic = p_genomic)
}

# ------------------------------------------------------------------
# Panel B: Spliced 5' UTR & uORF translation architecture (ATG = 0)
# ------------------------------------------------------------------
plot_utr5_architecture <- function(sub_df,
                                   scan_result,
                                   tx_bundle,
                                   peptide_seq,
                                   show_strong_kozak = FALSE) {
  pep_len <- nchar(trimws(peptide_seq))
  pep_nt  <- pep_len * 3L
  n_tx    <- nrow(sub_df)
  
  has_target <- any(sub_df$gtex_target_tissue != "-")
  
  sub_df$right_label <- vapply(seq_len(n_tx), function(i) {
    r <- sub_df[i, ]
    cage_txt <- if (is.na(r$cage_dist_bp)) "NA" else paste0(r$cage_dist_bp, " bp")
    
    tpm_txt <- if (has_target) {
      t_val <- if (is.na(r$gtex_target_tpm)) "-" else sprintf("%.2f", r$gtex_target_tpm)
      m_val <- if (is.na(r$gtex_max_tpm)) "-" else sprintf("%.2f", r$gtex_max_tpm)
      sprintf("TPM: %s (max %s)", t_val, m_val)
    } else {
      m_val <- if (is.na(r$gtex_max_tpm)) "-" else sprintf("%.2f", r$gtex_max_tpm)
      sprintf("Max TPM: %s", m_val)
    }
    
    em_tag <- if (grepl("^EM_subset_risk", r$gtex_flag)) " [EM risk]" else ""
    sprintf("5' UTR: %d nt | uATG: %d | CAGE: %s | %s%s",
            r$utr5_len, r$n_uatg, cage_txt, tpm_txt, em_tag)
  }, character(1))
  
  # Human-readable labels for unified legend
  uorf_label_map <- c(
    N_extending = "N-terminal extending uORF",
    Overlapping = "Overlapping uORF",
    Long_uORF   = "Long uORF (>=30 aa)",
    Short_uORF  = "Short uORF (<30 aa)"
  )
  
  # Build well-spaced rectangular uORF bars above each isoform's 5' UTR
  uorf_rows <- list()
  for (i in seq_len(n_tx)) {
    tid   <- sub_df$transcript_id[i]
    utr5  <- sub_df$utr5_len[i]
    y_val <- sub_df$y_num[i]
    d     <- scan_result$uatg_details[[tid]]
    
    if (is.null(d) || nrow(d) == 0L) next
    
    k <- nrow(d)
    if (k == 1L) {
      y_centers <- y_val + 0.24
      half_h    <- 0.042
    } else if (k <= 3L) {
      y_centers <- y_val + seq(0.19, 0.37, length.out = k)
      half_h    <- 0.028
    } else {
      y_centers <- y_val + seq(0.18, 0.44, length.out = k)
      half_h    <- max(0.010, (0.26 / k) * 0.32)
    }
    
    u_start <- d$uatg_pos - (utr5 + 1L)
    u_end   <- ifelse(
      is.na(d$uorf_aa),
      pep_nt,
      pmin(u_start + d$uorf_aa * 3L + 2L, pep_nt)
    )
    
    uorf_rows[[length(uorf_rows) + 1L]] <- data.frame(
      xmin           = u_start,
      xmax           = u_end,
      ymin           = y_centers - half_h,
      ymax           = y_centers + half_h,
      y_mid          = y_centers,
      feature_label  = unname(uorf_label_map[d$uorf_type]),
      kozak_strength = d$kozak_strength,
      stringsAsFactors = FALSE
    )
  }
  
  uorf_df <- if (length(uorf_rows) > 0L) do.call(rbind, uorf_rows) else data.frame()
  
  # Main micropeptide ORF rectangles (sharing the exact same unified fill legend)
  main_orf_df <- data.frame(
    xmin          = 0,
    xmax          = pep_nt,
    ymin          = sub_df$y_num - 0.12,
    ymax          = sub_df$y_num + 0.12,
    feature_label = "Target micropeptide ORF",
    stringsAsFactors = FALSE
  )
  
  # Unified color palette — legend shows ONLY features actually present in this plot
  feature_palette <- c(
    "Target micropeptide ORF"   = "#1D3557",
    "N-terminal extending uORF" = "#9333EA",
    "Overlapping uORF"          = "#DC2626",
    "Long uORF (>=30 aa)"       = "#F59E0B",
    "Short uORF (<30 aa)"       = "#38BDF8"
  )
  
  present_features <- unique(c(
    "Target micropeptide ORF",
    if (nrow(uorf_df) > 0L) uorf_df$feature_label else character(0)
  ))
  present_features <- intersect(names(feature_palette), present_features)
  
  max_utr <- max(c(sub_df$utr5_len, 60), na.rm = TRUE)
  x_min   <- -max_utr * 1.08
  x_span  <- max_utr + pep_nt
  x_max   <- pep_nt + max(x_span * 0.78, 280)
  
  p <- ggplot() +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.5) +
    geom_segment(
      data = sub_df,
      aes(x = -utr5_len, xend = 0, y = y_num, yend = y_num),
      color = "#475569", linewidth = 1.05
    ) +
    geom_rect(
      data = main_orf_df,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = feature_label),
      color = "#0F172A", linewidth = 0.3
    ) +
    geom_text(
      data = sub_df,
      aes(x = pep_nt + max(x_span * 0.03, 10), y = y_num, label = right_label),
      hjust = 0, size = 2.95, color = "#1E293B"
    )
  
  if (nrow(uorf_df) > 0L) {
    p <- p +
      geom_rect(
        data = uorf_df,
        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = feature_label),
        color = NA
      )
    
    if (isTRUE(show_strong_kozak)) {
      strong_df <- uorf_df[uorf_df$kozak_strength == "Strong", , drop = FALSE]
      if (nrow(strong_df) > 0L) {
        p <- p +
          geom_point(
            data = strong_df,
            aes(x = xmin, y = y_mid),
            shape = 16, size = 1.8, color = "#0F172A"
          )
      }
    }
  }
  
  cap_txt <- if (isTRUE(show_strong_kozak)) {
    "Black dot on uORF start marks a Strong Kozak uATG (-3 A/G and +4 G)."
  } else {
    NULL
  }
  
  p +
    scale_fill_manual(
      name   = NULL,
      values = feature_palette[present_features],
      breaks = present_features
    ) +
    scale_y_continuous(
      breaks = sub_df$y_num,
      labels = sub_df$y_label,
      expand = expansion(add = c(0.42, 0.62))
    ) +
    scale_x_continuous(
      limits = c(x_min, x_max),
      breaks = pretty_breaks(n = 7)
    ) +
    labs(
      title   = "B. Spliced 5' UTR & uORF Translation Architecture (aligned at main ATG = 0)",
      x       = "Position relative to main start codon ATG (nt)",
      y       = NULL,
      caption = cap_txt
    ) +
    theme_minimal(base_size = 10.5) +
    theme(
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(color = "#E2E8F0", linewidth = 0.35),
      axis.text.y        = element_text(face = "bold", color = "#0F172A", size = 9.2),
      axis.text.x        = element_text(color = "#334155", size = 8.8),
      axis.title.x       = element_text(size = 9.2, color = "#334155", margin = margin(t = 4)),
      plot.title         = element_text(face = "bold", size = 11, color = "#0F172A", margin = margin(b = 6)),
      plot.caption       = element_text(size = 8.2, color = "#64748B", hjust = 0),
      legend.position    = "bottom",
      legend.text        = element_text(size = 9.0, color = "#1E293B"),
      legend.key.height  = unit(0.32, "cm"),
      legend.key.width   = unit(0.65, "cm"),
      plot.margin        = margin(8, 14, 8, 10)
    )
}

# ------------------------------------------------------------------
# Combined publication figure: Panel A (CAGE/TSS) + Panel B (5' UTR)
# ------------------------------------------------------------------
plot_mipisofindr <- function(ranked_df,
                             scan_result,
                             tx_bundle,
                             cage_gr,
                             peptide_seq,
                             top_n = 6L,
                             include_ids = NULL,
                             show_strong_kozak = FALSE) {
  sub_df  <- select_plot_isoforms(ranked_df, top_n = top_n, include_ids = include_ids)
  n_tx    <- nrow(sub_df)
  pep_len <- nchar(trimws(peptide_seq))
  pep_nt  <- pep_len * 3L
  
  has_target  <- any(sub_df$gtex_target_tissue != "-")
  target_name <- if (has_target) sub_df$gtex_target_tissue[1] else NULL
  
  panel_a <- plot_cage_promoter_panel(sub_df, tx_bundle, cage_gr)
  panel_b <- plot_utr5_architecture(
    sub_df            = sub_df,
    scan_result       = scan_result,
    tx_bundle         = tx_bundle,
    peptide_seq       = peptide_seq,
    show_strong_kozak = show_strong_kozak
  )
  
  subtitle_txt <- sprintf(
    "%s (%s, strand %s) | Target micropeptide: %d aa (%d nt) | Main Kozak: %s (%s)%s",
    tx_bundle$gene_symbol, tx_bundle$chr, tx_bundle$strand,
    pep_len, pep_nt,
    sub_df$main_kozak[1], sub_df$kozak_strength[1],
    if (has_target) paste0(" | GTEx tissue: ", target_name) else ""
  )
  
  combined <- (panel_a$cage / panel_a$genomic / panel_b) +
    plot_layout(heights = c(1.35, max(1.8, n_tx * 0.28), max(2.8, n_tx * 0.44))) +
    plot_annotation(
      title    = "MiPIsoFindR — Isoform TSS Validation & 5' UTR Translation Profile",
      subtitle = subtitle_txt,
      theme    = theme(
        plot.background = element_rect(fill = "white", color = NA),
        plot.title      = element_text(face = "bold", size = 13.5, color = "#0F172A", margin = margin(t = 6, l = 8)),
        plot.subtitle   = element_text(size = 9.5, color = "#475569", margin = margin(t = 2, b = 6, l = 8))
      )
    )
  
  combined
}

# ------------------------------------------------------------------
# Save combined figure with automatic height scaling
# ------------------------------------------------------------------
save_mipisofindr_plot <- function(plot_obj, file_path, n_isoforms = 6L, width = 12, dpi = 300) {
  auto_height <- max(6.8, 3.2 + n_isoforms * 0.72)
  ggsave(
    filename = file_path,
    plot     = plot_obj,
    width    = width,
    height   = auto_height,
    dpi      = dpi,
    bg       = "white"
  )
  invisible(file_path)
}