#!/bin/bash
# Environment of the article, first part: R 4.3.3 of Ubuntu 24.04 with the CRAN and Bioconductor packages that Ubuntu
# provides (run as root). The packages that the analyses use directly (limma, MSstats, MSstatsTMT, MSstatsPTM, msqrob2,
# prolfqua, data.table and a few dependencies) are then built from their recorded commits by build_lib.sh, in a library
# placed first in R_LIBS, so that they take precedence over the Ubuntu packages. environment/sessionInfo.txt gives the session.
set -e
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq --no-install-recommends r-base-core r-base-dev \
  r-cran-data.table r-cran-devtools r-cran-testthat r-cran-ggplot2 r-cran-shiny r-cran-openxlsx r-cran-officer r-cran-dt r-cran-statmod \
  r-bioc-limma r-cran-lme4 r-cran-lmertest r-cran-matrix r-cran-mass r-cran-rcpp r-cran-rcpparmadillo r-cran-rcppeigen r-cran-checkmate r-cran-survival \
  r-cran-ggrepel r-cran-gplots r-cran-plotly r-cran-htmltools r-cran-dplyr r-cran-tidyr r-cran-stringr r-cran-stringi r-cran-purrr r-cran-tibble \
  r-cran-rlang r-cran-forcats r-cran-gridextra r-bioc-preprocesscore r-bioc-biostrings r-bioc-summarizedexperiment r-bioc-multiassayexperiment \
  r-bioc-biocparallel r-bioc-protgenerics r-bioc-biocgenerics r-bioc-s4vectors r-cran-codetools r-cran-irlba r-cran-r6 r-cran-yaml r-cran-conflicted \
  r-cran-ggfortify r-cran-pheatmap r-cran-pbkrtest r-cran-emmeans r-cran-multcomp r-cran-ggpubr r-cran-ggridges r-cran-matrixstats r-cran-lazyeval \
  r-cran-igraph r-bioc-sva r-cran-truncnorm r-cran-iso r-cran-fnn r-cran-plyr r-cran-patchwork r-cran-reshape2 r-cran-uuid r-cran-knitr r-cran-rmarkdown \
  r-cran-remotes r-cran-biocmanager r-cran-magrittr r-cran-scales r-cran-rcolorbrewer r-cran-progress r-cran-readr r-cran-readxl r-cran-jsonlite \
  r-cran-cli r-cran-glue r-cran-vctrs r-cran-foreach r-cran-doparallel r-cran-mgcv r-cran-nlme r-cran-lattice r-cran-digest r-cran-withr \
  r-cran-rhpcblasctl r-cran-assertthat r-cran-estimability r-cran-bh r-bioc-annotationfilter r-bioc-iranges r-bioc-biobase r-cran-clue r-cran-optparse r-cran-nloptr r-cran-minqa
R --version | head -1
