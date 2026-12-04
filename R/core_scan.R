suppressPackageStartupMessages({
  library(httr2)
  library(jsonlite)
  library(Biostrings)
})

# ------------------------------------------------------------------
# 1. Fetch all transcripts, exon coordinates, and cDNA from Ensembl
# ------------------------------------------------------------------
fetch_ensembl_transcripts <- function(gene_symbol, species = "homo_sapiens") {
  base_url <- "https://rest.ensembl.org"
  
  # Query gene metadata along with all transcripts and exons
  lookup_url <- sprintf("%s/lookup/symbol/%s/%s?expand=1", base_url, species,
                        utils::URLencode(gene_symbol, reserved = TRUE))
    gene_info <- request(lookup_url) |>
    req_headers(Accept = "application/json") |>
    req_retry(max_tries = 3) |>
    req_perform() |>
    resp_body_json(simplifyVector = FALSE)
  
  tx_list <- gene_info$Transcript
  if (length(tx_list) == 0L) {
    stop("No transcripts found for gene: ", gene_symbol)
  }
  
  tx_ids <- vapply(tx_list, function(x) x$id, character(1))
  
  # Fetch spliced cDNA sequences in batches of 50 (Ensembl POST limit)
  seqs <- list()
  chunks <- split(tx_ids, ceiling(seq_along(tx_ids) / 50))
  for (ch in chunks) {
    seq_resp <- request(paste0(base_url, "/sequence/id?type=cdna")) |>
      req_headers(
        "Content-Type" = "application/json",
        "Accept" = "application/json"
      ) |>
      req_body_json(list(ids = as.list(unname(ch)))) |>
      req_retry(max_tries = 3) |>
      req_perform() |>
      resp_body_json(simplifyVector = FALSE)
    
    for (item in seq_resp) {
      seqs[[item$id]] <- toupper(item$seq)
    }
  }
  
  # Organize transcript metadata and sequences into a clean list
  transcripts <- lapply(tx_list, function(tx) {
    strand_chr <- if (tx$strand == 1) "+" else "-"
    tss_coord  <- if (tx$strand == 1) tx$start else tx$end
    
    exons_df <- do.call(rbind, lapply(tx$Exon, function(ex) {
      data.frame(start = ex$start, end = ex$end, stringsAsFactors = FALSE)
    }))
    
    list(
      tx_id_base   = tx$id,
      tx_id        = paste0(tx$id, ".", tx$version),
      is_canonical = isTRUE(tx$is_canonical == 1),
      biotype      = tx$biotype,
      chr          = paste0("chr", gene_info$seq_region_name),
      strand       = strand_chr,
      start        = tx$start,
      end          = tx$end,
      tss          = tss_coord,
      n_exons      = nrow(exons_df),
      exons        = exons_df,
      seq          = seqs[[tx$id]]
    )
  })
  names(transcripts) <- vapply(transcripts, function(x) x$tx_id, character(1))
  
  list(
    gene_symbol = gene_info$display_name,
    gene_id     = paste0(gene_info$id, ".", gene_info$version),
    chr         = paste0("chr", gene_info$seq_region_name),
    strand      = if (gene_info$strand == 1) "+" else "-",
    transcripts = transcripts
  )
}

# ------------------------------------------------------------------
# Helper: Classify Kozak context (-3 purine [A/G] and +4 G rule)
# ------------------------------------------------------------------
classify_kozak <- function(dna_str, atg_pos) {
  seq_len <- nchar(dna_str)
  minus3  <- if (atg_pos >= 4L) substr(dna_str, atg_pos - 3L, atg_pos - 3L) else "-"
  plus4   <- if (atg_pos + 3L <= seq_len) substr(dna_str, atg_pos + 3L, atg_pos + 3L) else "-"
  window  <- substr(dna_str, max(1L, atg_pos - 6L), min(seq_len, atg_pos + 3L))
  
  has_purine <- minus3 %in% c("A", "G")
  has_g4     <- plus4 == "G"
  
  strength <- if (has_purine && has_g4) {
    "Strong"
  } else if (has_purine || has_g4) {
    "Moderate"
  } else {
    "Weak"
  }
  
  list(seq = window, minus3 = minus3, plus4 = plus4, strength = strength)
}

# ------------------------------------------------------------------
# 2. Scan isoforms for the target peptide and 5' UTR uORF barriers
# ------------------------------------------------------------------
scan_peptide_isoforms <- function(tx_bundle, peptide_seq) {
  peptide_seq <- toupper(trimws(peptide_seq))
  pep_len <- nchar(peptide_seq)
  
  summary_rows <- list()
  uatg_details <- list()
  
  for (tx in tx_bundle$transcripts) {
    dna_str <- tx$seq
    if (is.null(dna_str) || nchar(dna_str) < pep_len * 3L) next
    seq_len <- nchar(dna_str)
    
    # Search all 3 forward reading frames for an exact peptide match
    hit_atg  <- NA_integer_
    has_stop <- FALSE
    
    for (frame in 1:3) {
      n_codons <- (seq_len - frame + 1L) %/% 3L
      if (n_codons < pep_len) next
      
      sub_dna  <- DNAString(substr(dna_str, frame, frame + n_codons * 3L - 1L))
      prot_str <- as.character(translate(sub_dna, if.fuzzy.codon = "X"))
      aa_pos   <- regexpr(peptide_seq, prot_str, fixed = TRUE)[1]
      
      if (aa_pos != -1L) {
        hit_atg <- frame + (aa_pos - 1L) * 3L
        next_aa <- aa_pos + pep_len
        if (next_aa <= nchar(prot_str) && substr(prot_str, next_aa, next_aa) == "*") {
          has_stop <- TRUE
        }
        break
      }
    }
    
    if (is.na(hit_atg)) next
    
    utr5_len   <- hit_atg - 1L
    main_kozak <- classify_kozak(dna_str, hit_atg)
    
    # Locate all upstream ATGs (uATGs) before the main start codon
    all_atg <- gregexpr("ATG", dna_str, fixed = TRUE)[[1]]
    u_pos   <- if (all_atg[1] == -1L) integer(0) else all_atg[all_atg < hit_atg]
    
    n_strong_kozak <- 0L
    n_extending    <- 0L
    n_overlapping  <- 0L
    n_long_uorf    <- 0L
    n_short_uorf   <- 0L
    stop_coords    <- integer(0)
    reinit_dists   <- integer(0)
    tx_uatg_rows   <- list()
    
    for (pos in u_pos) {
      kz <- classify_kozak(dna_str, pos)
      if (kz$strength == "Strong") n_strong_kozak <- n_strong_kozak + 1L
      
      codon_starts <- seq(pos, seq_len - 2L, by = 3L)
      codons       <- substring(dna_str, codon_starts, codon_starts + 2L)
      stop_idx     <- which(codons %in% c("TAA", "TAG", "TGA"))[1]
      stop_pos     <- if (is.na(stop_idx)) NA_integer_ else codon_starts[stop_idx]
      uorf_aa      <- if (is.na(stop_pos)) NA_integer_ else as.integer((stop_pos - pos) / 3L)
      
      in_frame     <- ((hit_atg - pos) %% 3L == 0L)
      reaches_main <- is.na(stop_pos) || (stop_pos + 2L >= hit_atg)
      
      if (in_frame && reaches_main) {
        uorf_type <- "N_extending"
        n_extending <- n_extending + 1L
        gap_nt <- NA_integer_
      } else if (!in_frame && reaches_main) {
        uorf_type <- "Overlapping"
        n_overlapping <- n_overlapping + 1L
        gap_nt <- NA_integer_
      } else {
        gap_nt <- hit_atg - (stop_pos + 3L)
        reinit_dists <- c(reinit_dists, gap_nt)
        stop_coords  <- c(stop_coords, stop_pos)
        if (uorf_aa >= 30L) {
          uorf_type <- "Long_uORF"
          n_long_uorf <- n_long_uorf + 1L
        } else {
          uorf_type <- "Short_uORF"
          n_short_uorf <- n_short_uorf + 1L
        }
      }
      
      tx_uatg_rows[[length(tx_uatg_rows) + 1L]] <- data.frame(
        uatg_pos       = pos,
        kozak_seq      = kz$seq,
        pos_minus3     = kz$minus3,
        pos_plus4      = kz$plus4,
        kozak_strength = kz$strength,
        uorf_aa        = uorf_aa,
        uorf_type      = uorf_type,
        stop_to_atg_nt = gap_nt,
        stringsAsFactors = FALSE
      )
    }
    
    utr_penalty <- if (utr5_len < 15L) 2L else if (utr5_len <= 150L) 0L else 1L
    
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      transcript_id   = tx$tx_id,
      is_canonical    = tx$is_canonical,
      has_stop        = has_stop,
      n_exons         = tx$n_exons,
      tss             = tx$tss,
      utr5_len        = utr5_len,
      main_kozak      = main_kozak$seq,
      kozak_strength  = main_kozak$strength,
      n_uatg          = length(u_pos),
      n_strong_kozak  = n_strong_kozak,
      n_extending     = n_extending,
      n_overlapping   = n_overlapping,
      n_long_uorf     = n_long_uorf,
      n_short_uorf    = n_short_uorf,
      uorf_blocks     = length(unique(stop_coords)),
      min_reinit_dist = if (length(reinit_dists) > 0L) min(reinit_dists) else NA_integer_,
      utr_penalty     = utr_penalty,
      stringsAsFactors = FALSE
    )
    
    uatg_details[[tx$tx_id]] <- if (length(tx_uatg_rows) > 0L) {
      do.call(rbind, tx_uatg_rows)
    } else {
      data.frame()
    }
  }
  
  if (length(summary_rows) == 0L) {
    stop("Target peptide sequence was not found in any transcript.")
  }
  
  res_df <- do.call(rbind, summary_rows)
  
  ord <- order(
    !res_df$has_stop,
    res_df$n_extending,
    res_df$n_overlapping,
    res_df$n_long_uorf,
    res_df$n_strong_kozak,
    res_df$uorf_blocks,
    res_df$utr_penalty,
    res_df$utr5_len
  )
  res_df <- res_df[ord, setdiff(names(res_df), "utr_penalty")]
  rownames(res_df) <- NULL
  
  list(summary = res_df, uatg_details = uatg_details)
}

# ------------------------------------------------------------------
# 3. Print per-uATG details for a selected transcript
# ------------------------------------------------------------------
inspect_isoform_uatgs <- function(scan_result, tx_pattern) {
  hits <- grep(tx_pattern, names(scan_result$uatg_details), value = TRUE)
  if (length(hits) == 0L) {
    cat("\nNo matching transcript found for pattern:", tx_pattern, "\n")
    return(invisible(NULL))
  }
  
  for (h in hits) {
    cat("\n=== uATG Details:", h, "===\n")
    d <- scan_result$uatg_details[[h]]
    if (is.null(d) || nrow(d) == 0L) {
      cat("  No upstream ATGs found (clean 5' UTR).\n")
    } else {
      print(d, row.names = FALSE)
    }
  }
}