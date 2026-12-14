# Small checks shared by simBulk(), scanFasta() and the option helpers.

.checkFile <- function(x, what)
# A single existing file name, as a normalized path
{
  if(!is.character(x) || length(x) != 1L || is.na(x)) stop(what, " must be a single file name.")
  if(!file.exists(x)) stop(what, " does not exist: ", x)
  normalizePath(x)
}

.checkNumber <- function(x, what, lo, hi, integer=FALSE)
# A single finite number in [lo, hi], returned as double, or as integer when it must be whole
{
  if(!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lo || x > hi || (integer && x != round(x))) stop(what, if(integer) " must be an integer from " else " must be a single number from ", lo, " to ", hi, ".")
  if(integer) as.integer(x) else as.double(x)
}

.bucketDir <- function()
# A new directory for the temporary files of one global read order; the process ID in its name
# keeps runs in forked processes, which share tempdir(), apart
{
  d <- tempfile(paste0("siratbk", Sys.getpid(), "_"))
  if(!dir.create(d)) stop("cannot create a temporary directory in ", tempdir(), ".")
  normalizePath(d)
}

.checkFlag <- function(x, what)
# A single TRUE or FALSE
{
  if(!is.logical(x) || length(x) != 1L || is.na(x)) stop(what, " must be TRUE or FALSE.")
  x
}

.checkPrefix <- function(x)
# output.prefix: an existing directory and the start of the file names, as a normalized path
{
  if(!is.character(x) || length(x) != 1L || is.na(x)) stop("output.prefix must be a single character string.")
  if(grepl("[/\\\\]$", x)) stop("output.prefix must end with the start of the file names, not with a directory separator.")
  if(!dir.exists(dirname(x))) stop("The directory of output.prefix does not exist: ", dirname(x))
  file.path(normalizePath(dirname(x)), basename(x))
}

.pcrBeta <- function(eta, sd, what)
# Shapes c(a, b) of the Beta distribution of the PCR efficiency with mean eta and standard deviation
# sd, or c(0, 0) for a fixed efficiency (sd = 0); what names sd in the error
{
  if(sd == 0) return(c(0, 0))
  if(sd^2 >= eta * (1 - eta)) stop(what, " must be smaller than sqrt(pcr.efficiency * (1 - pcr.efficiency)) = ", signif(sqrt(eta * (1 - eta)), 3), ".")
  k <- eta * (1 - eta) / sd^2 - 1
  c(eta * k, (1 - eta) * k)
}

.nonzero <- function(x, what)
# Row and column (1-based) and value of the non-zero entries of a dense or sparse matrix, in
# column-major order; a sparse matrix of any class stays sparse. Missing values are an error.
{
  if(methods::is(x, "sparseMatrix")){
    x <- methods::as(methods::as(methods::as(x, "CsparseMatrix"), "generalMatrix"), "dMatrix")
    if(anyNA(x@x)) stop(what, " must have no missing values.")
    return(list(i=x@i + 1L, j=rep(seq_len(ncol(x)), diff(x@p)), x=x@x))
  }
  x <- as.matrix(x)
  if(anyNA(x)) stop(what, " must have no missing values.")
  k <- which(x != 0)
  list(i=(k - 1L) %% nrow(x) + 1L, j=(k - 1L) %/% nrow(x) + 1L, x=x[k])
}
