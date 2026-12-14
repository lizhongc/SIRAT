# SIRAT: package-level setup. Documentation is maintained by hand in man/*.Rd (no roxygen2).

# Populate the DE case registry of makeDesign() with the built-in cases every time the
# namespace loads (see design.R).
.onLoad <- function(libname, pkgname) {
  .registerBuiltins()
}
