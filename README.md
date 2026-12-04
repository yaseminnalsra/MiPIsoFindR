# MiPIsoFindR

An R/Shiny bioinformatics tool for identifying, annotating, and ranking human (GRCh38) transcripts encoding a target microprotein sequence.

## Key Features

- **3-frame isoform scan & 5' UTR uORF profiling:** Scans Ensembl transcripts for exact amino acid matches, evaluates the Kozak context of the main start codon, and classifies upstream ATGs (uATGs) as N-terminal extending, overlapping uORF, long uORF (>=30 aa) or short uORF (<30 aa).
- **Experimental TSS validation:** Maps transcript 5' ends to strand-aware FANTOM5 CAGE peaks (Exact_Match, Near, Distant, No_Support).
- **Tissue expression & EM risk flagging:** Queries the GTEx Portal API v2 for median transcript TPM and flags near-zero TPM isoforms (<0.05) sharing >=80% exonic overlap with an expressed isoform (EM_subset_risk).
- **Standardized output table:** Every run produces the same columns in the same order with human-readable headers; missing values are written as `-`.
- **Interactive interface:** HGNC gene symbol autocomplete, two-panel CAGE promoter + 5' UTR/uORF figure (PNG/PDF export), clickable per-isoform uATG inspector, TSV download.

## Quick start (R only, no Git or Docker needed)

1. Install R from https://cran.r-project.org
2. In R, install the dependencies once:

```r
install.packages(c("BiocManager", "shiny", "bslib", "DT", "ggplot2",
                   "patchwork", "scales", "httr2", "jsonlite"))
BiocManager::install(c("Biostrings", "GenomicRanges", "IRanges"))
```

3. Run the app:

```r
shiny::runGitHub("MiPIsoFindR", "yaseminnalsra",
                 ref = "main", subdir = "inst/shiny", launch.browser = TRUE)
```

An internet connection is required (Ensembl and GTEx queries).

## Run with Docker

```bash
git clone https://github.com/yaseminnalsra/MiPIsoFindR.git
cd MiPIsoFindR
docker build -t mipisofindr .
docker run --rm -p 7860:7860 mipisofindr
```

Then open http://localhost:7860 in your browser.

## Input

- A human gene symbol (HGNC)
- The micropeptide amino acid sequence, **starting with M** (plain or FASTA, without the stop codon)
- Optionally, a target GTEx tissue

## Data sources

Ensembl (transcripts and cDNA), FANTOM5 CAGE peaks (hg38), GTEx v11 (transcript expression), HGNC (gene symbols).
