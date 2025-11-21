
FROM ghcr.io/bioconductor/bioconductor_docker:RELEASE_3_17-R-4.3.1

ARG GITHUB_PAT
ENV GITHUB_PAT=${GITHUB_PAT}

ENV RENV_PATHS_LIBRARY=/etc/R/renv/library

RUN R -e "remotes::install_github('rstudio/renv@v1.1.5')"
