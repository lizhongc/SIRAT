# Background reads of simBulk(): intronic, intergenic and rRNA fragments drawn from a background FASTA file (built,
# for example, by backgroundSequences()). The file starts with the shares line
#   >#shares intronic=<f> intergenic=<f> rRNA=<f>
# followed by one record per sequence, named <source>.<id> (source intronic, intergenic or rRNA) and, for an intronic
# record, with the comma-separated transcripts of its gene as the last word of the header.

.readBackground <- function(background, transcript.file, expression.levels)
# The shares, and per background record its ID, source, group (1 intronic, 2 intergenic, 3 rRNA) and weight: the summed
# expression of its listed transcripts for an intronic record (matched to the first field of the FASTA names, versions
# ignored), 1 otherwise, so that reads are spread over a source in proportion to weight x length.
{
  background <- .checkFile(background, "background")
  h <- .Call(C_fastaHeaders, background)
  if(!grepl("^#shares ", h$header[1])) stop("background: the first line must be the shares line '>#shares intronic=<f> intergenic=<f> rRNA=<f>'.")
  kv <- strsplit(strsplit(sub("^#shares +", "", h$header[1]), " +")[[1]], "=", fixed=TRUE)
  sh <- suppressWarnings(as.numeric(vapply(kv, function(x) x[2], "")))
  names(sh) <- vapply(kv, function(x) x[1], "")
  src <- c("intronic", "intergenic", "rRNA")
  if(!setequal(names(sh), src) || anyNA(sh) || any(sh < 0)) stop("background: the shares line must give intronic, intergenic and rRNA, each a number >= 0.")
  sh <- sh[src]
  if(sum(sh) >= 1) stop("background: the shares must add up to less than 1.")
  k <- !grepl("^#shares ", h$header)
  hd <- h$header[k]
  if(!length(hd)) stop("background: the file has no records.")
  id <- sub("[ \t].*", "", hd)
  source <- sub("\\..*", "", id)
  if(any(!source %in% src)) stop("background: record names must start with their source, intronic, intergenic or rRNA, and a dot (first: ", id[!source %in% src][1], ").")
  group <- match(source, src)
  weight <- rep(1, length(id))
  ii <- which(group == 1L)
  if(length(ii)){
    # the transcript records as simBulk reads them (the shares line is not one), names cut as with simplify
    th <- .Call(C_fastaHeaders, transcript.file)$header
    key <- sub("\\.[0-9]+$", "", sub("[ \t|].*", "", th[!grepl("^#shares ", th)]))
    listed <- lapply(strsplit(sub(".* ", "", hd[ii]), ",", fixed=TRUE), function(x) match(sub("\\.[0-9]+$", "", x), key))
    if(sh[["intronic"]] > 0 && all(vapply(listed, function(m) all(is.na(m)), NA))) stop("background: no transcript listed in the intronic records is in transcript.file (a different annotation?).")
    weight[ii] <- vapply(listed, function(m) sum(expression.levels[m], na.rm=TRUE), 0)
  }
  list(file=background, weight=as.double(weight), group=as.integer(group), share=c(0, unname(sh)), id=id, source=source, length=h$length[k])
}
