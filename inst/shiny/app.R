suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(DT)
})

# Resolve project root whether launched from repo root or inst/shiny
root_dir <- if (file.exists("R/core_scan.R")) "." else normalizePath("../..", mustWork = FALSE)

source(file.path(root_dir, "R/core_scan.R"))
source(file.path(root_dir, "R/cage_gtex.R"))
source(file.path(root_dir, "R/plot_isoforms.R"))

# Load FANTOM5 CAGE peaks and HGNC gene symbol index once at startup
cage_path <- file.path(root_dir, "data/fantom5_hg38_cage_peaks.bed.gz")
CAGE_HG38 <- load_fantom5_cage(cage_path)

gene_list_path <- file.path(root_dir, "data/hgnc_symbols.txt.gz")
HUMAN_GENES <- if (file.exists(gene_list_path)) {
  con <- gzfile(gene_list_path, "rt")
  genes <- readLines(con)
  close(con)
  genes
} else {
  character(0)
}

# Standard GTEx v11/v10/v8 tissue choices
GTEX_TISSUES <- c(
  "None (rank by max TPM across all tissues)" = "",
  "Adipose - Subcutaneous"                    = "Adipose_Subcutaneous",
  "Adipose - Visceral (Omentum)"              = "Adipose_Visceral_Omentum",
  "Adrenal Gland"                             = "Adrenal_Gland",
  "Artery - Aorta"                            = "Artery_Aorta",
  "Artery - Coronary"                         = "Artery_Coronary",
  "Artery - Tibial"                           = "Artery_Tibial",
  "Bladder"                                   = "Bladder",
  "Brain - Amygdala"                          = "Brain_Amygdala",
  "Brain - Anterior cingulate cortex (BA24)"  = "Brain_Anterior_cingulate_cortex_BA24",
  "Brain - Caudate (basal ganglia)"           = "Brain_Caudate_basal_ganglia",
  "Brain - Cerebellar Hemisphere"             = "Brain_Cerebellar_Hemisphere",
  "Brain - Cerebellum"                        = "Brain_Cerebellum",
  "Brain - Cortex"                            = "Brain_Cortex",
  "Brain - Frontal Cortex (BA9)"              = "Brain_Frontal_Cortex_BA9",
  "Brain - Hippocampus"                       = "Brain_Hippocampus",
  "Brain - Hypothalamus"                      = "Brain_Hypothalamus",
  "Brain - Nucleus accumbens (basal ganglia)" = "Brain_Nucleus_accumbens_basal_ganglia",
  "Brain - Putamen (basal ganglia)"           = "Brain_Putamen_basal_ganglia",
  "Brain - Spinal cord (cervical c-1)"        = "Brain_Spinal_cord_cervical_c-1",
  "Brain - Substantia nigra"                  = "Brain_Substantia_nigra",
  "Breast - Mammary Tissue"                   = "Breast_Mammary_Tissue",
  "Cells - Cultured fibroblasts"              = "Cells_Cultured_fibroblasts",
  "Cells - EBV-transformed lymphocytes"       = "Cells_EBV-transformed_lymphocytes",
  "Cervix - Ectocervix"                       = "Cervix_Ectocervix",
  "Cervix - Endocervix"                       = "Cervix_Endocervix",
  "Colon - Sigmoid"                           = "Colon_Sigmoid",
  "Colon - Transverse"                        = "Colon_Transverse",
  "Esophagus - Gastroesophageal Junction"     = "Esophagus_Gastroesophageal_Junction",
  "Esophagus - Mucosa"                        = "Esophagus_Mucosa",
  "Esophagus - Muscularis"                    = "Esophagus_Muscularis",
  "Fallopian Tube"                            = "Fallopian_Tube",
  "Heart - Atrial Appendage"                  = "Heart_Atrial_Appendage",
  "Heart - Left Ventricle"                    = "Heart_Left_Ventricle",
  "Kidney - Cortex"                           = "Kidney_Cortex",
  "Kidney - Medulla"                          = "Kidney_Medulla",
  "Liver"                                     = "Liver",
  "Lung"                                      = "Lung",
  "Minor Salivary Gland"                      = "Minor_Salivary_Gland",
  "Muscle - Skeletal"                         = "Muscle_Skeletal",
  "Nerve - Tibial"                            = "Nerve_Tibial",
  "Ovary"                                     = "Ovary",
  "Pancreas"                                  = "Pancreas",
  "Pituitary"                                 = "Pituitary",
  "Prostate"                                  = "Prostate",
  "Skin - Not Sun Exposed (Suprapubic)"       = "Skin_Not_Sun_Exposed_Suprapubic",
  "Skin - Sun Exposed (Lower leg)"            = "Skin_Sun_Exposed_Lower_leg",
  "Small Intestine - Terminal Ileum"          = "Small_Intestine_Terminal_Ileum",
  "Spleen"                                    = "Spleen",
  "Stomach"                                   = "Stomach",
  "Testis"                                    = "Testis",
  "Thyroid"                                   = "Thyroid",
  "Uterus"                                    = "Uterus",
  "Vagina"                                    = "Vagina",
  "Whole Blood"                               = "Whole_Blood"
)

# Readable column names for the per-uATG inspector table
UATG_LABELS <- c(
  uatg_pos       = "uATG_Transcript_Pos",
  kozak_seq      = "Kozak_Context",
  pos_minus3     = "Base_minus3",
  pos_plus4      = "Base_plus4",
  kozak_strength = "Kozak_Strength",
  uorf_aa        = "uORF_Length_aa",
  uorf_type      = "uORF_Type",
  stop_to_atg_nt = "Stop_to_Main_ATG_nt"
)

# Clean pasted amino acid sequence (also strips optional FASTA '>' header lines)
clean_peptide_input <- function(raw_text) {
  lines <- unlist(strsplit(raw_text, "\r?\n"))
  lines <- lines[!grepl("^\\s*>", lines)]
  gsub("[^A-Za-z]", "", toupper(paste(lines, collapse = "")))
}

# ==================================================================
# UI
# ==================================================================
ui <- page_sidebar(
  title = tags$span(
    tags$strong("MiPIsoFindR"),
    tags$small(" — Microprotein Isoform Finder", style = "color: #94A3B8; font-weight: 400;")
  ),
  theme = bs_theme(
    version    = 5,
    bootswatch = "flatly",
    primary    = "#1D3557",
    secondary  = "#0D9488",
    base_font  = font_collection(font_google("Inter"), "system-ui", "Segoe UI", "sans-serif")
  ),
  sidebar = sidebar(
    width = 340,
    selectizeInput(
      "gene_symbol",
      label    = "Gene Symbol (Human, GRCh38)",
      choices  = NULL,
      selected = NULL,
      options  = list(
        placeholder = "Type to search HGNC symbol (e.g., LINC...)",
        maxOptions  = 100,
        create      = TRUE
      )
    ),
    textAreaInput(
      "peptide_seq",
      label       = "Micropeptide Amino Acid Sequence",
      value       = "",
      rows        = 4,
      placeholder = "Paste sequence starting with M (plain or FASTA, without stop '*')"
    ),
    selectizeInput(
      "target_tissue",
      label    = "Target GTEx Tissue (optional)",
      choices  = GTEX_TISSUES,
      selected = ""
    ),
    actionButton(
      "run_btn",
      label = "Run MiPIsoFindR",
      class = "btn-primary w-100 fw-semibold mt-1"
    ),
    hr(),
    tags$small(class = "text-muted fw-semibold", "Plot Display Options (instant update)"),
    sliderInput("top_n", "Top ranked isoforms to plot", min = 3, max = 15, value = 5, step = 1),
    selectizeInput(
      "include_ids",
      label    = "Also include specific isoforms",
      choices  = NULL,
      selected = NULL,
      multiple = TRUE,
      options  = list(placeholder = "Select after running analysis")
    ),
    checkboxInput("show_kozak", "Show Strong Kozak uATG markers", value = FALSE)
  ),
  
  tags$head(tags$style(HTML(
    ".card-header { font-weight: 600; background: #F8FAFC; }
     table.dataTable { font-size: 0.85rem; }"
  ))),
  
  navset_card_tab(
    id = "main_tabs",
    
    # --- Tab 1: Overview & Figure ---
    nav_panel(
      "Overview & Plot",
      uiOutput("kpi_boxes"),
      uiOutput("top_rank_warning"),
      card(
        card_header(
          class = "d-flex justify-content-between align-items-center",
          tags$span("Promoter CAGE Support & 5' UTR Translation Architecture"),
          tags$div(
            class = "d-flex gap-2",
            downloadButton("dl_png", "Download PNG", class = "btn-outline-primary btn-sm"),
            downloadButton("dl_pdf", "Download PDF", class = "btn-outline-secondary btn-sm")
          )
        ),
        card_body(
          uiOutput("plot_container")
        )
      )
    ),
    
    # --- Tab 2: Ranked table + clickable uATG inspector ---
    nav_panel(
      "Ranked Isoforms",
      card(
        card_header(
          class = "d-flex justify-content-between align-items-center",
          tags$span("All Matching Isoforms — Click any row to inspect individual uATGs"),
          downloadButton("dl_tsv", "Download TSV", class = "btn-outline-primary btn-sm")
        ),
        card_body(
          DTOutput("ranked_table")
        )
      ),
      card(
        card_header(uiOutput("uatg_panel_title")),
        card_body(
          DTOutput("uatg_detail_table")
        )
      )
    ),
    
    # --- Tab 3: Methodology & column documentation ---
    nav_panel(
      "Method & Guide",
      card(
        card_body(
          h5("How MiPIsoFindR Ranks Candidate Isoforms"),
          p("Given a human gene symbol and a micropeptide amino acid sequence, MiPIsoFindR retrieves all transcripts, scans all three forward reading frames for exact peptide matches, and evaluates translational feasibility across three layers:"),
          tags$ol(
            tags$li(tags$strong("5' UTR & uORF Barrier Scan:"), " Identifies all upstream ATGs (uATGs) before the main start codon and classifies them into ",
                    tags$em("N-terminal extending"), " (in-frame, no intervening stop), ",
                    tags$em("Overlapping uORF"), " (out-of-frame, reads past the main ATG), ",
                    tags$em("Long uORF (>=30 aa)"), ", and ",
                    tags$em("Short uORF (<30 aa)"), " (terminates before the main ATG, allowing potential re-initiation)."),
            tags$li(tags$strong("Experimental TSS Validation (FANTOM5 CAGE):"), " Computes strand-aware genomic distance from each transcript's 5' end to the nearest FANTOM5 CAGE peak: ",
                    tags$code("Exact_Match (<=50 bp)"), ", ", tags$code("Near (51-150 bp)"), ", ", tags$code("Distant (>150 bp)"), ", or ", tags$code("No_Support"), "."),
            tags$li(tags$strong("Tissue Expression & EM Risk Flagging (GTEx v11):"), " Queries GTEx Portal API v2 (GENCODE v47) for median transcript TPM across tissues. If an isoform has near-zero TPM (<0.05) while >=80% of its exonic bases overlap an expressed isoform, MiPIsoFindR flags it as ",
                    tags$code("EM_subset_risk"), " to warn against short-read RSEM/EM assignment bias.")
          ),
          hr(),
          h5("Transparent Ranking Priority Order"),
          p("No black-box score is used. Isoforms are sorted deterministically by:"),
          tags$code("Stop_After_Peptide > fewest Nterm_Extending_uORF > CAGE_Support tier > Overlapping_uORF_Count > Long_uORF_Count > Strong_Kozak_uATG_Count > Distinct_uORF_Stops > 5' UTR >=15 nt > CAGE_Peak_Score > target tissue TPM > max GTEx TPM > shorter 5' UTR"),
          hr(),
          h5("Output Table & TSV Columns"),
          p("Columns are always in the same order. Missing values are written as ", tags$code("-"), "."),
          tableOutput("col_dict")
        )
      )
    ),
    
    footer = tags$div(
      class = "text-muted small text-center py-2",
      "MiPIsoFindR v0.1.0 | Data: Ensembl, FANTOM5 CAGE, GTEx v11, HGNC | ",
      tags$a("GitHub", href = "https://github.com/yaseminnalsra/MiPIsoFindR", target = "_blank")
    )
  )
)

# ==================================================================
# Server
# ==================================================================
server <- function(input, output, session) {
  
  # Populate server-side gene autocomplete cleanly without slowing down the browser
  updateSelectizeInput(
    session,
    "gene_symbol",
    choices  = HUMAN_GENES,
    selected = character(0),
    server   = TRUE
  )
  
  # Core pipeline execution (runs on Run button click)
  analysis_res <- eventReactive(input$run_btn, {
    gene <- trimws(if (is.null(input$gene_symbol)) "" else input$gene_symbol)
    pep  <- clean_peptide_input(if (is.null(input$peptide_seq)) "" else input$peptide_seq)
    tiss <- if (!is.null(input$target_tissue) && nzchar(input$target_tissue)) input$target_tissue else NULL
    
    # Show a notification and stop silently (the session never crashes)
    fail <- function(msg) {
      showNotification(msg, type = "error", duration = 10)
      req(FALSE)
    }
    
    if (!nzchar(gene)) fail("Please select or enter a human gene symbol.")
    if (!grepl("^[A-Za-z0-9._-]+$", gene)) fail("Invalid gene symbol: use only letters, digits, '.', '_' or '-'.")
    if (nchar(pep) < 8L) fail("Please enter an amino acid sequence of at least 8 residues.")
    if (!startsWith(pep, "M")) fail("The sequence must start with methionine (M). The analysis assumes the peptide begins at an ATG.")
    
    err <- NULL
    out <- tryCatch({
      withProgress(message = paste("Analyzing", gene), value = 0, {
        incProgress(0.25, detail = "Fetching transcripts & cDNA from Ensembl...")
        bundle <- fetch_ensembl_transcripts(gene, species = "homo_sapiens")
        
        incProgress(0.25, detail = "Scanning 3 frames & 5' UTR uORF barriers...")
        scan_res <- scan_peptide_isoforms(bundle, pep)
        
        incProgress(0.20, detail = "Matching TSS coordinates to FANTOM5 CAGE peaks...")
        df <- annotate_cage_tss(scan_res$summary, bundle, CAGE_HG38)
        
        incProgress(0.20, detail = "Querying GTEx transcript expression (v11)...")
        df <- annotate_gtex_expression(df, gene, target_tissue = tiss)
        if (all(df$gtex_dataset == "-")) {
          showNotification("GTEx expression data could not be retrieved; GTEx columns are empty.",
                           type = "warning", duration = 8)
        }
        df <- flag_subset_em_risk(df, bundle)
        ranked <- rank_final_isoforms(df)
        
        incProgress(0.10, detail = "Done.")
        list(bundle = bundle, scan = scan_res, ranked = ranked, peptide = pep)
      })
    }, error = function(e) {
      err <<- conditionMessage(e)
      NULL
    })
    
    if (is.null(out)) fail(paste0("Analysis failed for '", gene, "': ", err))
    out
  })
  
  # Populate the extra isoform selector with all matching transcripts from the current run
  observeEvent(analysis_res(), {
    res <- analysis_res()
    tx_choices <- setNames(
      res$ranked$transcript_id,
      paste0("#", res$ranked$rank, " ", res$ranked$transcript_id)
    )
    updateSelectizeInput(
      session,
      "include_ids",
      choices  = tx_choices,
      selected = character(0),
      server   = FALSE
    )
  })
  
  # Reactive plot object (updates instantly when display controls change)
  current_plot <- reactive({
    res <- analysis_res()
    req(res)
    
    inc_ids <- if (!is.null(input$include_ids) && length(input$include_ids) > 0L) {
      input$include_ids
    } else {
      NULL
    }
    
    plot_mipisofindr(
      ranked_df         = res$ranked,
      scan_result       = res$scan,
      tx_bundle         = res$bundle,
      cage_gr           = CAGE_HG38,
      peptide_seq       = res$peptide,
      top_n             = input$top_n,
      include_ids       = inc_ids,
      show_strong_kozak = input$show_kozak
    )
  })
  
  n_plotted_isoforms <- reactive({
    res <- analysis_res()
    req(res)
    inc_ids <- if (!is.null(input$include_ids) && length(input$include_ids) > 0L) {
      input$include_ids
    } else {
      NULL
    }
    nrow(select_plot_isoforms(res$ranked, top_n = input$top_n, include_ids = inc_ids))
  })
  output$top_rank_warning <- renderUI({
    res <- analysis_res()
    if (is.null(res) || nrow(res$ranked) == 0L) return(NULL)
    top <- res$ranked[1, , drop = FALSE]
    
    flags <- character(0)
    if (!isTRUE(top$has_stop)) {
      flags <- c(flags, "No stop codon follows the peptide sequence (incomplete ORF).")
    }
    if (!is.na(top$n_extending) && top$n_extending > 0L) {
      flags <- c(flags, "An in-frame upstream ATG has no intervening stop codon, which would produce a longer N-terminally extended protein.")
    }
    if (!is.na(top$n_overlapping) && top$n_overlapping > 0L) {
      flags <- c(flags, "An out-of-frame uORF overlaps the main start codon, which strongly inhibits translation.")
    }
    if (top$cage_status %in% c("Distant", "No_Support")) {
      flags <- c(flags, "No nearby FANTOM5 CAGE peak supports this TSS (the annotated 5' end may be incomplete or specific to an unsampled tissue).")
    }
    if (!is.na(top$utr5_len) && top$utr5_len < 15L) {
      flags <- c(flags, "Very short 5' UTR (<15 nt), which may cause leaky scanning past the start codon.")
    }
    
    if (length(flags) == 0L) return(NULL)
    
    div(
      style = "background-color:#FFFBEB; border-left:4px solid #D97706; padding:10px 14px; margin-bottom:12px; border-radius:4px; color:#92400E; font-size:13px;",
      tags$strong(sprintf("Caution — Top-ranked isoform (%s) has potential translation barriers:", top$transcript_id)),
      tags$ul(style = "margin:6px 0 0 18px; padding:0;", lapply(flags, tags$li))
    )
  })
  # Compact single-row summary strip
  output$kpi_boxes <- renderUI({
    res <- analysis_res()
    if (is.null(res)) return(NULL)
    top1 <- res$ranked[1, ]
    
    target_txt <- if (top1$gtex_target_tissue != "-") {
      top1$gtex_target_tissue
    } else {
      "All tissues (max TPM)"
    }
    
    kpi_item <- function(label, main_val, sub_val, highlight = FALSE) {
      bg <- if (highlight) "#1D3557" else "#F8FAFC"
      fg <- if (highlight) "#FFFFFF" else "#0F172A"
      sub_fg <- if (highlight) "#CBD5E1" else "#64748B"
      
      tags$div(
        style = sprintf(
          "flex: 1 1 200px; background: %s; color: %s; border: 1px solid #E2E8F0; border-radius: 6px; padding: 8px 12px; line-height: 1.25;",
          bg, fg
        ),
        tags$div(style = sprintf("font-size: 0.72rem; text-transform: uppercase; letter-spacing: 0.03em; color: %s;", sub_fg), label),
        tags$div(style = "font-size: 1.05rem; font-weight: 700; white-space: nowrap; margin: 2px 0;", main_val),
        tags$div(style = sprintf("font-size: 0.76rem; color: %s; white-space: nowrap; overflow: hidden; text-overflow: ellipsis;", sub_fg), sub_val)
      )
    }
    
    tags$div(
      style = "display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 10px;",
      kpi_item(
        "Top Candidate",
        top1$transcript_id,
        sprintf("5' UTR: %d nt | uATG: %d | CAGE: %s", top1$utr5_len, top1$n_uatg, top1$cage_status),
        highlight = TRUE
      ),
      kpi_item(
        "Gene & Locus",
        res$bundle$gene_symbol,
        sprintf("%s (%s) | %s", res$bundle$chr, res$bundle$strand, res$bundle$gene_id)
      ),
      kpi_item(
        "Matching Isoforms",
        sprintf("%d / %d", nrow(res$ranked), length(res$bundle$transcripts)),
        sprintf("Peptide: %d aa (%d nt)", nchar(res$peptide), nchar(res$peptide) * 3L)
      ),
      kpi_item(
        "GTEx Reference",
        top1$gtex_dataset,
        target_txt
      )
    )
  })
  
  # Dynamic plot container so plot height scales cleanly with isoform count
  output$plot_container <- renderUI({
    if (input$run_btn == 0L) {
      return(tags$div(
        class = "text-center py-5",
        tags$h5("Find which isoform can actually make your microprotein", class = "fw-semibold"),
        tags$p(class = "text-muted mb-4", "Three steps:"),
        tags$div(
          class = "d-flex justify-content-center gap-4 flex-wrap text-muted",
          tags$div(tags$strong("1."), " Enter a human gene symbol"),
          tags$div(tags$strong("2."), " Paste the peptide (starting with M)"),
          tags$div(tags$strong("3."), " Click Run MiPIsoFindR")
        )
      ))
    }
    n_iso <- n_plotted_isoforms()
    px_h  <- max(580L, as.integer(270L + n_iso * 62L))
    plotOutput("main_plot", height = paste0(px_h, "px"))
  })
  
  output$main_plot <- renderPlot({
    current_plot()
  }, res = 110)
  
  # Interactive ranked table (readable column names)
  output$ranked_table <- renderDT({
    res <- analysis_res()
    req(res)
    
    tbl <- res$ranked
    names(tbl) <- unname(MIPISOFINDR_LABELS[names(tbl)])
    
    datatable(
      tbl,
      selection  = list(mode = "single", selected = 1L),
      rownames   = FALSE,
      extensions = "FixedColumns",
      options    = list(
        scrollX      = TRUE,
        pageLength   = 15,
        dom          = "ftip",
        fixedColumns = list(leftColumns = 2)
      )
    ) |>
      formatStyle(
        "CAGE_Support",
        backgroundColor = styleEqual(
          c("Exact_Match", "Near", "Distant", "No_Support"),
          c("#CCFBF1", "#E0F2FE", "#FEF3C7", "#FEE2E2")
        ),
        fontWeight = "600"
      ) |>
      formatStyle(
        "Stop_After_Peptide",
        backgroundColor = styleEqual(c(TRUE, FALSE), c("#CCFBF1", "#F1F5F9"))
      )
  })
  
  # Column dictionary shown in the Method tab
  output$col_dict <- renderTable(
    MIPISOFINDR_DICT[, c("Column", "Description")],
    striped = TRUE, spacing = "s"
  )
  
  # Per-uATG inspector for clicked transcript row
  output$uatg_panel_title <- renderUI({
    res <- analysis_res()
    req(res)
    sel <- input$ranked_table_rows_selected
    if (length(sel) == 0L) {
      return("uATG Inspector — Click a transcript row above")
    }
    tid <- res$ranked$transcript_id[sel[1]]
    tags$span("uATG Details for ", tags$strong(tid))
  })
  
  output$uatg_detail_table <- renderDT({
    res <- analysis_res()
    req(res)
    sel <- input$ranked_table_rows_selected
    req(length(sel) > 0L)
    
    tid <- res$ranked$transcript_id[sel[1]]
    d   <- res$scan$uatg_details[[tid]]
    
    if (is.null(d) || nrow(d) == 0L) {
      d <- data.frame(
        Status = "No upstream ATGs found (clean 5' UTR).",
        stringsAsFactors = FALSE
      )
    } else {
      hit <- names(d) %in% names(UATG_LABELS)
      names(d)[hit] <- unname(UATG_LABELS[names(d)[hit]])
    }
    
    datatable(
      d,
      rownames = FALSE,
      options  = list(scrollX = TRUE, dom = "t", pageLength = 50)
    )
  })
  
  # Download handlers
  output$dl_tsv <- downloadHandler(
    filename = function() {
      res <- analysis_res()
      sprintf("MiPIsoFindR_%s_ranked.tsv", res$bundle$gene_symbol)
    },
    content = function(file) {
      write_mipisofindr_tsv(analysis_res()$ranked, file)
    }
  )
  
  output$dl_png <- downloadHandler(
    filename = function() {
      res <- analysis_res()
      sprintf("MiPIsoFindR_%s_profile.png", res$bundle$gene_symbol)
    },
    content = function(file) {
      save_mipisofindr_plot(current_plot(), file, n_isoforms = n_plotted_isoforms(), dpi = 300)
    }
  )
  
  output$dl_pdf <- downloadHandler(
    filename = function() {
      res <- analysis_res()
      sprintf("MiPIsoFindR_%s_profile.pdf", res$bundle$gene_symbol)
    },
    content = function(file) {
      save_mipisofindr_plot(current_plot(), file, n_isoforms = n_plotted_isoforms())
    }
  )
}

port <- as.integer(Sys.getenv("PORT", unset = "7860"))
if (is.na(port) || port < 1L) port <- 7860L

shinyApp(
  ui = ui,
  server = server,
  options = list(host = "0.0.0.0", port = port)
)