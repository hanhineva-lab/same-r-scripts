FROM ghcr.io/bioconductor/bioconductor_docker:RELEASE_3_17-R-4.3.1

ARG GITHUB_PAT
ENV GITHUB_PAT=${GITHUB_PAT}

ENV RENV_PATHS_LIBRARY=/etc/R/renv/library

RUN R -e "remotes::install_github('rstudio/renv@v1.1.5')"
RUN apt-get update && apt-get --no-install-recommends install -y \
        pandoc

# Copy renv.lock
WORKDIR /project

# Activate renv and provision the environment
COPY renv.lock renv.lock

RUN Rscript -e "options(repos = c(CRAN = 'https://cloud.r-project.org', BiocManager::repositories(version = '3.17')))" \
            -e "renv::restore(library = Sys.getenv('RENV_PATHS_LIBRARY'));" \
			-e "renv::isolate()"
