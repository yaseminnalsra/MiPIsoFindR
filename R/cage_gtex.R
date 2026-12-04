suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
  library(httr2)
  library(jsonlite)
})

# ------------------------------------------------------------------
# Fixed output schema contract (28 columns, always in the exact order)
# ------------------------------------------------------------------
MIPISOFINDR_COLUMNS <- c(
  "rank",
  "transcript_id",
  "is_canonical",
  "has_stop",
  "n_exons",
  "tss",
  "utr5_len",
  "main_kozak",
  "kozak_strength",
  "n_uatg",
  "n_strong_kozak",
  "n_extending",
  "n_overlapping",
  "n_long_uorf",
  "n_short_uorf",
  "uorf_blocks",
  "min_reinit_dist",
  "cage_dist_bp",
  "cage_summit_bp",
  "cage_score",
  "cage_status",
  "gtex_dataset",
  "gtex_listed",
  "gtex_target_tissue",
  "gtex_target_tpm",
  "gtex_max_tpm",
  "gtex_max_tissue",
  "gtex_flag"
)
MIPISOFINDR_DICT <- data.frame(
  internal = MIPISOFINDR_COLUMNS,
  Column = c(
    "Rank", "Transcript_ID", "Ensembl_Canonical", "Stop_After_Peptide", "Exon_Count",
    "TSS_Genomic_Coord", "UTR5_Length_nt", "Main_ATG_Kozak_Context", "Main_ATG_Kozak_Strength",
    "Upstream_ATG_Count", "Strong_Kozak_uATG_Count", "Nterm_Extending_uORF_Count",
    "Overlapping_uORF_Count", "Long_uORF_Count", "Short_uORF_Count", "Distinct_uORF_Stops",
    "Min_Reinitiation_Distance_nt", "CAGE_Distance_bp", "CAGE_Summit_Distance_bp",
    "CAGE_Peak_Score", "CAGE_Support", "GTEx_Dataset", "In_GTEx_Reference",
    "GTEx_Target_Tissue", "GTEx_Target_Tissue_TPM", "GTEx_Max_TPM", "GTEx_Max_TPM_Tissue",
    "EM_Risk_Flag"
  ),
  Description = c(
    "Final rank (1 = most likely to translate the peptide)",
    "Ensembl transcript ID with version",
    "Ensembl canonical transcript of the gene",
    "Peptide is directly followed by a stop codon (complete ORF)",
    "Number of exons",
    "Transcription start site (GRCh38, strand-aware)",
    "Spliced 5' UTR length before the peptide's ATG",
    "Sequence around the peptide's start codon (-6 to +4)",
    "Strong (-3 A/G and +4 G), Moderate (one of them), Weak (neither)",
    "Number of ATGs in the 5' UTR before the main start",
    "Upstream ATGs with a Strong Kozak context",
    "In-frame uATGs with no stop before the main ATG (would add N-terminal residues)",
    "Out-of-frame uATGs reading past the main ATG",
    "uORFs >=30 aa that end before the main ATG",
    "uORFs <30 aa that end before the main ATG",
    "Number of distinct stop codons ending those uORFs",
    "Smallest gap between a uORF stop and the main ATG (re-initiation window)",
    "Distance from TSS to the nearest same-strand FANTOM5 CAGE peak",
    "Distance from TSS to that peak's summit",
    "Score of that CAGE peak (0 if farther than 150 bp)",
    "Exact_Match (<=50 bp), Near (51-150), Distant (>150), No_Support",
    "GTEx release used (gtex_v11, gtex_v10 or gtex_v8)",
    "Transcript is present in the GTEx reference",
    "Tissue selected by the user",
    "Median TPM in the selected tissue",
    "Highest median TPM across all tissues",
    "Tissue with the highest median TPM",
    "Near-zero TPM but >=80% exon overlap with an expressed isoform (possible short-read assignment artifact)"
  ),
  stringsAsFactors = FALSE
)
MIPISOFINDR_LABELS <- setNames(MIPISOFINDR_DICT$Column, MIPISOFINDR_DICT$internal)
enforce_fixed_schema <- function(df) {
  defaults <- list(
    rank               = seq_len(nrow(df)),
    transcript_id      = "-",
    is_canonical       = FALSE,
    has_stop           = FALSE,
    n_exons            = NA_integer_,
    tss                = NA_integer_,
    utr5_len           = NA_integer_,
    main_kozak         = "-",
    kozak_strength     = "-",
    n_uatg             = NA_integer_,
    n_strong_kozak     = NA_integer_,
    n_extending        = NA_integer_,
    n_overlapping      = NA_integer_,
    n_long_uorf        = NA_integer_,
    n_short_uorf       = NA_integer_,
    uorf_blocks        = NA_integer_,
    min_reinit_dist    = NA_integer_,
    cage_dist_bp       = NA_integer_,
    cage_summit_bp     = NA_integer_,
    cage_score         = 0,
    cage_status        = "-",
    gtex_dataset       = "-",
    gtex_listed        = FALSE,
    gtex_target_tissue = "-",
    gtex_target_tpm    = NA_real_,
    gtex_max_tpm       = NA_real_,
    gtex_max_tissue    = "-",
    gtex_flag          = "-"
  )
  
  for (col in MIPISOFINDR_COLUMNS) {
    if (!col %in% names(df)) {
      df[[col]] <- defaults[[col]]
    }
  }
  
  df <- df[, MIPISOFINDR_COLUMNS, drop = FALSE]
  rownames(df) <- NULL
  df
}

# ------------------------------------------------------------------
# 1. Load FANTOM5 CAGE peaks and annotate strand-aware TSS support
# ------------------------------------------------------------------
load_fantom5_cage <- function(bed_gz_path) {
  if (!file.exists(bed_gz_path)) {
    stop("CAGE BED file not found: ", bed_gz_path)
  }
  
  con <- gzfile(bed_gz_path, "rt")
  on.exit(close(con))
  lines <- readLines(con)
  
  keep <- !grepl("^(track|browser|#)", lines) & nzchar(lines)
  df <- read.delim(
    text = lines[keep],
    header = FALSE,
    stringsAsFactors = FALSE,
    comment.char = ""
  )
  
  GRanges(
    seqnames = df[[1]],
    ranges   = IRanges(start = df[[2]] + 1L, end = df[[3]]),
    strand   = df[[6]],
    peak_id  = df[[4]],
    score    = as.numeric(df[[5]]),
    summit   = if (ncol(df) >= 8L) as.integer(df[[8]]) else as.integer((df[[2]] + df[[3]]) / 2)
  )
}

annotate_cage_tss <- function(summary_df, tx_bundle, cage_gr) {
  tss_gr <- GRanges(
    seqnames = tx_bundle$chr,
    ranges   = IRanges(start = summary_df$tss, end = summary_df$tss),
    strand   = tx_bundle$strand
  )
  
  hits <- suppressWarnings(
    distanceToNearest(tss_gr, cage_gr, ignore.strand = FALSE)
  )
  
  dist_vec   <- rep(NA_integer_, nrow(summary_df))
  score_vec  <- rep(0, nrow(summary_df))
  summit_vec <- rep(NA_integer_, nrow(summary_df))
  
  if (length(hits) > 0L) {
    q <- queryHits(hits)
    s <- subjectHits(hits)
    dist_vec[q]   <- mcols(hits)$distance
    score_vec[q]  <- mcols(cage_gr)$score[s]
    summit_vec[q] <- abs(summary_df$tss[q] - mcols(cage_gr)$summit[s])
  }
  
  status <- ifelse(
    is.na(dist_vec), "No_Support",
    ifelse(dist_vec <= 50L, "Exact_Match",
           ifelse(dist_vec <= 150L, "Near", "Distant"))
  )
  
  summary_df$cage_dist_bp   <- dist_vec
  summary_df$cage_summit_bp <- summit_vec
  summary_df$cage_score     <- ifelse(!is.na(dist_vec) & dist_vec <= 150L, score_vec, 0)
  summary_df$cage_status    <- status
  summary_df
}

# ------------------------------------------------------------------
# 2. Fetch median transcript expression (TPM) from GTEx Portal API v2
# ------------------------------------------------------------------
annotate_gtex_expression <- function(summary_df, gene_symbol,
                                     target_tissue = NULL,
                                     release_map = c(gtex_v11 = "v47",
                                                     gtex_v10 = "v39",
                                                     gtex_v8  = "v26")) {
  base_url <- "https://gtexportal.org/api/v2"
  tx_base  <- sub("\\..*$", "", summary_df$transcript_id)
  
  has_target <- !is.null(target_tissue) &&
    length(target_tissue) == 1L &&
    !is.na(target_tissue) &&
    nzchar(trimws(target_tissue))
  target_label <- if (has_target) trimws(target_tissue) else "-"
  
  # Always initialize all GTEx columns to keep the schema invariant
  summary_df$gtex_dataset       <- "-"
  summary_df$gtex_listed        <- FALSE
  summary_df$gtex_target_tissue <- target_label
  summary_df$gtex_target_tpm    <- NA_real_
  summary_df$gtex_max_tpm       <- NA_real_
  summary_df$gtex_max_tissue    <- "-"
  
  gtex_records <- NULL
  used_ds      <- "-"
  used_gc      <- "-"
  
  for (ds in names(release_map)) {
    gc_ver <- unname(release_map[[ds]])
    
    ref_resp <- tryCatch({
      request(paste0(base_url, "/reference/gene")) |>
        req_url_query(
          geneId         = gene_symbol,
          gencodeVersion = gc_ver,
          genomeBuild    = "GRCh38/hg38"
        ) |>
        req_timeout(20) |>
        req_retry(max_tries = 2) |>
        req_perform() |>
        resp_body_json(simplifyVector = TRUE)
    }, error = function(e) NULL)
    
    if (is.null(ref_resp) || !is.data.frame(ref_resp$data) || nrow(ref_resp$data) == 0L) next
    gencode_id <- ref_resp$data$gencodeId[1]
    
    all_pages <- list()
    page_num  <- 0L
    repeat {
      expr_resp <- tryCatch({
        request(paste0(base_url, "/expression/medianTranscriptExpression")) |>
          req_url_query(
            gencodeId    = gencode_id,
            datasetId    = ds,
            page         = page_num,
            itemsPerPage = 10000
          ) |>
          req_timeout(25) |>
          req_retry(max_tries = 2) |>
          req_perform() |>
          resp_body_json(simplifyVector = TRUE)
      }, error = function(e) NULL)
      
      if (is.null(expr_resp) || !is.data.frame(expr_resp$data) || nrow(expr_resp$data) == 0L) break
      all_pages[[length(all_pages) + 1L]] <- expr_resp$data
      
      n_pages <- expr_resp$paging_info$numberOfPages
      if (is.null(n_pages) || (page_num + 1L) >= n_pages) break
      page_num <- page_num + 1L
    }
    
    if (length(all_pages) > 0L) {
      gtex_records <- do.call(rbind, all_pages)
      used_ds <- ds
      used_gc <- gc_ver
      break
    }
  }
  
  if (is.null(gtex_records)) {
    warning("Could not retrieve GTEx expression data; GTEx columns populated with defaults.")
    return(summary_df)
  }
  
  message(sprintf(
    "GTEx data retrieved (dataset: %s | GENCODE: %s | records: %d)",
    used_ds, used_gc, nrow(gtex_records)
  ))
  
  summary_df$gtex_dataset <- used_ds
  gtex_records$tx_base    <- sub("\\..*$", "", gtex_records$transcriptId)
  
  for (i in seq_len(nrow(summary_df))) {
    sub_df <- gtex_records[gtex_records$tx_base == tx_base[i], , drop = FALSE]
    if (nrow(sub_df) == 0L) next
    
    summary_df$gtex_listed[i] <- TRUE
    max_idx <- which.max(sub_df$median)
    summary_df$gtex_max_tpm[i]    <- round(sub_df$median[max_idx], 3)
    summary_df$gtex_max_tissue[i] <- sub_df$tissueSiteDetailId[max_idx]
    
    if (has_target) {
      t_row <- sub_df[sub_df$tissueSiteDetailId == target_label, , drop = FALSE]
      if (nrow(t_row) > 0L) {
        summary_df$gtex_target_tpm[i] <- round(t_row$median[1], 3)
      }
    }
  }
  
  summary_df
}

# ------------------------------------------------------------------
# 3. Flag short-read EM subset risk (tissue-aware when target is set)
# ------------------------------------------------------------------
flag_subset_em_risk <- function(summary_df, tx_bundle,
                                overlap_cutoff = 0.80,
                                use_target_tissue = TRUE) {
  n <- nrow(summary_df)
  
  if (!"gtex_dataset" %in% names(summary_df) || all(summary_df$gtex_dataset == "-")) {
    summary_df$gtex_flag <- "-"
    return(summary_df)
  }
  
  exon_grs <- lapply(summary_df$transcript_id, function(tid) {
    ex <- tx_bundle$transcripts[[tid]]$exons
    GenomicRanges::reduce(
      GRanges(seqnames = tx_bundle$chr,
              ranges   = IRanges(start = ex$start, end = ex$end))
    )
  })
  names(exon_grs) <- summary_df$transcript_id
  
  has_target <- use_target_tissue &&
    "gtex_target_tissue" %in% names(summary_df) &&
    any(summary_df$gtex_target_tissue != "-") &&
    !all(is.na(summary_df$gtex_target_tpm))
  
  tpm_vals <- if (has_target) summary_df$gtex_target_tpm else summary_df$gtex_max_tpm
  tpm_vals <- ifelse(is.na(tpm_vals), 0, tpm_vals)
  flags    <- rep("None", n)
  
  for (i in seq_len(n)) {
    if (tpm_vals[i] >= 0.05) next
    gr_i  <- exon_grs[[i]]
    len_i <- sum(width(gr_i))
    
    overlapping_tx <- character(0)
    for (j in seq_len(n)) {
      if (i == j || tpm_vals[j] < 0.05) next
      ov_bp <- sum(width(GenomicRanges::intersect(gr_i, exon_grs[[j]])))
      if ((ov_bp / len_i) >= overlap_cutoff) {
        overlapping_tx <- c(
          overlapping_tx,
          sprintf("%s(%.0f%%)", summary_df$transcript_id[j], 100 * ov_bp / len_i)
        )
      }
    }
    
    if (!isTRUE(summary_df$gtex_listed[i])) {
      flags[i] <- if (length(overlapping_tx) > 0L) {
        paste0("Not_in_GTEx_ref (covered by ", paste(head(overlapping_tx, 2), collapse = ", "), ")")
      } else {
        "Not_in_GTEx_ref"
      }
    } else if (length(overlapping_tx) > 0L) {
      flags[i] <- paste0("EM_subset_risk: ", paste(head(overlapping_tx, 2), collapse = ", "))
    }
  }
  
  summary_df$gtex_flag <- flags
  summary_df
}

# ------------------------------------------------------------------
# 4. Final transparent ranking + strict fixed schema enforcement
# ------------------------------------------------------------------
rank_final_isoforms <- function(df) {
  df <- enforce_fixed_schema(df)
  
  cage_tier       <- match(df$cage_status, c("Exact_Match", "Near", "Distant", "No_Support", "-"))
  utr_pen         <- ifelse(df$utr5_len < 15L, 2L, ifelse(df$utr5_len <= 150L, 0L, 1L))
  target_tpm_rank <- ifelse(is.na(df$gtex_target_tpm), 0, df$gtex_target_tpm)
  max_tpm_rank    <- ifelse(is.na(df$gtex_max_tpm), 0, df$gtex_max_tpm)
  
  ord <- order(
    !df$has_stop,
    df$n_extending,
    cage_tier,
    df$n_overlapping,
    df$n_long_uorf,
    df$n_strong_kozak,
    df$uorf_blocks,
    utr_pen,
    -df$cage_score,
    -target_tpm_rank,
    -max_tpm_rank,
    df$utr5_len
  )
  
  df <- df[ord, , drop = FALSE]
  df$rank <- seq_len(nrow(df))
  enforce_fixed_schema(df)
}

# ------------------------------------------------------------------
# 5. Export fixed-schema TSV with '-' for missing values
# ------------------------------------------------------------------
write_mipisofindr_tsv <- function(df, file_path) {
  df <- enforce_fixed_schema(df)
  df <- enforce_fixed_schema(df)
  names(df) <- unname(MIPISOFINDR_LABELS[names(df)])  
  write.table(
    df,
    file = file_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "-"
  )
  invisible(file_path)
}