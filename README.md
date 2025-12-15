# SAME study R scripts

This repository contains R scripts that were used in the SAME study.

# Run in Docker

The repo has an associated Docker/Podman image with all the necessary packages.

```shell
docker pull ghcr.io/hanhineva-lab/same-r-scripts:latest

# Run from the repo directory
docker run --name same-r-scripts -p 8080:8080 -e PASSWORD=1234 -v ./:/project \
  ghcr.io/hanhineva-lab/same-r-scripts:latest
```

Then go to `localhost:8080` and enter the RStudio Server with either `rstudio`
or `root` user and `1234` password.

In the R console run

```
setwd("/project")
renv::activate()
renv::restore()
```

You should now be able to run the scripts.
