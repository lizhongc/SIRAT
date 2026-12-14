# CRAN allows at most two threads: the OpenMP limit is set before the package (and the OpenMP
# runtime) is loaded, and simBulk()/simCells() never use more threads than the limit.
Sys.setenv(OMP_THREAD_LIMIT = "2")
library(testthat)
library(SIRAT)

test_check("SIRAT")
