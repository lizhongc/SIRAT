library(SIRAT)
expectError <- function(expr, pattern) {
  msg <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(msg)) stop("expected an error matching '", pattern, "'")
  if (!grepl(pattern, msg, fixed = TRUE)) stop("error '", msg, "' does not match '", pattern, "'")
  invisible(TRUE)
}
expectWarning <- function(expr, pattern) {
  seen <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  if (!any(grepl(pattern, seen, fixed = TRUE))) stop("expected a warning matching '", pattern, "'")
  value
}
near <- function(x, y, tol) isTRUE(all.equal(x, y, tolerance = tol, check.attributes = FALSE))
