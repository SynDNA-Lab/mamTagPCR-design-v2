# Reference oracle: the legacy Shiny app, run as-is, served on :3838.
#
# Build context is the legacy repo, not this directory:
#   make reference-up        (see Makefile)
#
# R and its packages come from Ubuntu's apt archive (r-base 4.3.3, r-cran-*,
# r-bioc-*) rather than CRAN/P3M/Bioconductor, because this keeps the image
# buildable on networks where only distro mirrors are reachable. The legacy app was
# deployed on R 4.4.2 / Bioconductor 3.20; the oracle runs older point releases
# (shiny 1.8, Biostrings 2.70). That is acceptable here -- the logic under test is
# string/DNA manipulation -- but it IS a deviation: if a parity failure ever looks
# like a version artefact, check it first.
#
# Only the "Sequence" input path is exercised for parity, so the human-genome "Local"
# mode stack (BSgenome.Hsapiens, AnnotationHub, ensembldb) is left out. Those three
# library() calls are stripped from a COPY of app.R inside the image; nothing in the
# legacy repo is edited and no design logic is touched.
FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

# Optional: trust a TLS-intercepting proxy CA (needed inside some sandboxes; leave
# unset on a normal network). Pass with --build-arg PROXY_CA_CERT_B64=...
ARG PROXY_CA_CERT_B64=""

RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates \
    && if [ -n "$PROXY_CA_CERT_B64" ]; then \
         echo "$PROXY_CA_CERT_B64" | base64 -d > /usr/local/share/ca-certificates/build-proxy.crt \
         && update-ca-certificates; \
       fi \
    && apt-get install -y --no-install-recommends \
         r-base-core \
         r-cran-shiny r-cran-shinyjs r-cran-bslib r-cran-writexl \
         r-cran-stringr r-cran-dplyr r-cran-tidyr r-cran-purrr r-cran-httr \
         r-bioc-biostrings r-bioc-biomart \
    && rm -rf /var/lib/apt/lists/* \
    && Rscript -e 'pk <- c("shiny","shinyjs","bslib","writexl","stringr","dplyr","tidyr","purrr","httr","Biostrings","biomaRt"); miss <- setdiff(pk, rownames(installed.packages())); if (length(miss)) stop("missing: ", paste(miss, collapse=", ")); for (p in pk) cat(p, as.character(packageVersion(p)), "\n")'

WORKDIR /app
COPY . /app

# Strip only the Local-mode packages (unused by the Sequence input path).
RUN sed -i -E '/^library\((ensembldb|AnnotationHub|BSgenome\.Hsapiens\.NCBI\.GRCh38)\)/d' app.R \
 && ! grep -E '^library\((ensembldb|AnnotationHub|BSgenome)' app.R

EXPOSE 3838
CMD ["R", "-q", "-e", "shiny::runApp('/app', host='0.0.0.0', port=3838)"]
