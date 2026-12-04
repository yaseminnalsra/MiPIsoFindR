FROM rocker/r-ver:4.4.2

ENV DEBIAN_FRONTEND=noninteractive
ENV PORT=7860

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

RUN Rscript -e 'install.packages(c("remotes", "BiocManager", "shiny", "bslib", "DT", "ggplot2", "patchwork", "scales", "httr2", "jsonlite"), repos = "https://cloud.r-project.org")'
RUN Rscript -e 'BiocManager::install(c("Biostrings", "GenomicRanges", "IRanges"), ask = FALSE, update = FALSE)'

WORKDIR /app
COPY . /app

EXPOSE 7860

CMD ["Rscript", "-e", "shiny::runApp('inst/shiny', host = '0.0.0.0', port = as.integer(Sys.getenv('PORT', '7860')))"]
