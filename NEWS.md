# SIRAT 0.1.0

* First version. Count simulation: `simParams()`, `simAbundance()`, `simCounts()`, `simFrac()`,
  `simPairCounts()`. Transcript-level designs: `makeBaseline()`, `makeDesign()`, `registerCase()`,
  `caseNames()`, `simTPM()`, `simFASTQ()`. Reads: `simBulk()`, `simCells()`,
  `moleculesFromCounts()`, `loadDroplets()`, `atacSampler()`, `simATAC()`, `scanFasta()`,
  `estimateQualityProfile()`, `getQualityProfile()`, `backgroundSequences()`.
* The built-in salmon quantifications of `makeBaseline()` are downloaded on first use into
  `tools::R_user_dir("SIRAT", "cache")`.
