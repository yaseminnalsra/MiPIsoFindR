# MiPIsoFindR

An R/Shiny bioinformatics tool for identifying, annotating, and ranking human (`GRCh38`) transcripts encoding a target microprotein sequence.

## Key Features
- **3-Frame Isoform Scan & 5' UTR uORF Profiling:** Scans spliced Ensembl transcripts for exact amino acid matches, inspects main start codon Kozak context, and classifies upstream ATGs (`uATGs`) into *N-terminal extending*, *Overlapping uORF*, *Long uORF (>=30 aa)*, and *Short uORF (<30 aa)*.
- **Experimental TSS Validation:** Maps transcript 5' ends against strand-aware **FANTOM5 CAGE** peaks (`Exact_Match`, `Near`, `Distant`, `No_Support`).
- **Tissue Expression & EM Risk Flagging:** Queries **GTEx Portal API v2** (GENCODE v47) for median transcript TPM and flags near-zero TPM isoforms (`<0.05`) sharing `>=80%` exonic overlap with expressed isoforms (`EM_subset_risk`).
- **Fixed 28-Column Output Schema:** Exported TSV files always preserve the exact same 28 columns in identical order, using `-` where values are absent or no target tissue is selected.
- **Interactive Shiny Interface:** Includes HGNC gene symbol autocomplete, a two-panel CAGE promoter + 5' UTR/uORF plot (PNG/PDF export), a clickable per-isoform `uATG` inspector, and TSV download.

## Run with Docker (No R or GitHub Account Required)

~~~bash
git clone https://github.com/<your-username>/MiPIsoFindR.git
cd MiPIsoFindR
docker build -t mipisofindr .
docker run --rm -p 7860:7860 mipisofindr
~~~

Then open `http://localhost:7860` in your browser.

## Run Locally in R

~~~r
install.packages(c("BiocManager", "shiny", "bslib", "DT", "ggplot2", "patchwork", "scales", "httr2", "jsonlite"))
BiocManager::install(c("Biostrings", "GenomicRanges", "IRanges"))

shiny::runApp("inst/shiny", launch.browser = TRUE)
~~~
