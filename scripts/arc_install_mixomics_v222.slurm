#!/bin/bash
#SBATCH --job-name=v222mix
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
# v222 analysis 5: install mixOmics into /projects/apruden_lab/sajib_mosaic/Rlib on a compute node (never on the login node). Plan kill rule: if this fails, DIABLO is dropped.
cd /projects/apruden_lab/sajib_mosaic; mkdir -p Rlib logs/v222
for m in R R/4.4.1 R/4.3.2 R/4.3.1 R/4.2.2; do module load $m 2>/dev/null && break; done
Rscript --version >> logs/v222/mixomics_install.log 2>&1
Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org"), Ncpus=8); .libPaths(c("Rlib", .libPaths())); if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", lib="Rlib"); BiocManager::install("mixOmics", lib="Rlib", ask=FALSE, update=FALSE); suppressMessages(library(mixOmics, lib.loc="Rlib")); cat("MIXOMICS_OK", as.character(packageVersion("mixOmics")), "\n")' >> logs/v222/mixomics_install.log 2>&1
grep -q MIXOMICS_OK logs/v222/mixomics_install.log && echo OK > logs/v222/mixomics_status.txt || echo FAIL > logs/v222/mixomics_status.txt
