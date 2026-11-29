args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
stopifnot(getRversion() >= "4.6", getRversion() < "4.7",
          packageVersion("GSVA") == "2.6.15")
library(GSVA)
library(BiocParallel)
input <- read.csv(args[1], row.names = 1, check.names = FALSE)
members <- read.delim(args[2], colClasses = "character")
sets <- split(members$gene_id, members$module)
param <- gsvaParam(as.matrix(input), sets, minSize = 5, maxSize = Inf,
                   kcdf = "Gaussian", tau = 1, maxDiff = TRUE,
                   absRanking = FALSE, sparse = FALSE, checkNA = "yes",
                   use = "all.obs")
result <- gsva(param, verbose = TRUE, BPPARAM = SerialParam())
stopifnot(identical(colnames(result), colnames(input)),
          setequal(rownames(result), names(sets)), all(is.finite(result)))
write.csv(t(result), args[3])
print(sessionInfo())
