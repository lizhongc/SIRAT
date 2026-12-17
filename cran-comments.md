## Submission

This is a new submission.

## Test environments

* Debian 13 (WSL2), R 4.6.1, gcc 14.2: `R CMD check --as-cran`, with the PDF manual.

## R CMD check results

0 errors | 0 warnings | 1 note

* The note on the local machine is that HTML Tidy is not installed, so the HTML manual was not validated.
* On CRAN a "New submission" note is expected.

## Notes for the reviewers

* `\dontrun{}` is used only where an example needs files that a check machine does not have.
  - `makeBaseline()` reads 'salmon' output or downloads a quantification and a GENCODE annotation, which
    are tens to hundreds of MB.
  - `backgroundSequences()` needs a genome FASTA file of about 1 GB.
  - The help pages of `makeDesign()`, `registerCase()`, `simTPM()` and `simFASTQ()` run a small toy
    example first. Only their real-data example is in `\dontrun{}`.
* Downloads happen only when the user calls `makeBaseline()` or `backgroundSequences()`. They go to
  `tools::R_user_dir("SIRAT", "cache")`. Examples and tests do not download.
* Examples use at most 2 threads. The thread-invariance tests use at most 2 threads when
  `_R_CHECK_LIMIT_CORES_` is set, as it is under `R CMD check --as-cran`.
