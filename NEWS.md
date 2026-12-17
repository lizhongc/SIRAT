# SIRAT 0.1.0

* Count simulation: `simParams()`, `simAbundance()`, `simCounts()`, `simFrac()`,
  `simPairCounts()`. Transcript-level designs: `makeBaseline()`, `makeDesign()`, `registerCase()`,
  `caseNames()`, `simTPM()`, `simFASTQ()`. Reads: `simBulk()`, `simCells()`,
  `moleculesFromCounts()`, `loadDroplets()`, `atacSampler()`, `simATAC()`, `scanFasta()`,
  `estimateQualityProfile()`, `getQualityProfile()`, `backgroundSequences()`.
* The built-in salmon quantifications of `makeBaseline()` are downloaded on first use into
  `tools::R_user_dir("SIRAT", "cache")`.
* Downloads (built-in baselines, GENCODE annotations, the 45S unit of `backgroundSequences()`) are saved
  under their cache name only when complete, so a failed or interrupted download is not reused later; a
  failure stops with the URL and the reason.
* `simATAC()` works with a single region (it failed with "incorrect number of dimensions").
* A run that fails or is interrupted no longer removes the files of an earlier run: the read engines write
  `<name>.<pid>.part` files (with the process id, so a user's own `<name>.part` is left alone) and rename
  them only when every output is complete; on Windows an old file is replaced in one step, so it is never
  removed before its replacement is in place.
* `simFASTQ()` simulates on every call; it no longer returns early for a folder that holds a finished run.
  It writes the run to a staging folder in `output.dir` and moves it in when it is complete: a failed run
  leaves the folder as it was, a new run removes SIRAT's own files of the earlier run that it does not write
  (e.g. `I1` files), and `targets.tsv.gz` is moved in last, so it marks a complete run.
* `loadDroplets()` stops when `barcode.length` gives fewer distinct barcodes than droplets in use, and
  `simATAC()` stops when chrM or the background has no run of A, C, G, T long enough for the shortest
  fragment; both used to draw forever.
* Design tables: a factor `lfc` is read from its labels; `DTU` and `DTEDTU` take one isoform and `DTUswap`
  two distinct isoforms; a row that leaves its gene unchanged against the reference level (for example a
  `DTUswap` undone by the centring of expression effects) is an error.
* Factor columns of a design table (e.g. from `read.csv(stringsAsFactors = TRUE)`) are read from their labels.
* `makeDesign()` (and so `simTPM()`) gives another gene to a drawn usage-case row that the centring of
  expression effects in other levels would undo, so its random designs no longer fail the check above;
  designs without such rows are unchanged.
* An optical copy of an adapter dimer keeps the UMI of its source.
* PCR substitutions of one new copy are at distinct positions, as in the per-base model.
* Windows: the size checks of the PCR mutation tables no longer overflow where `long` has 32 bits.
* `atacSampler()` estimates the background share of insertions in windows from background fragments drawn
  with the generator's own Tn5 and GC acceptance, so `simATAC()` meets its `frip` target under sequence bias.
