required <- c("DESeq2", "BiocParallel", "SummarizedExperiment", "S4Vectors",
              "e1071", "clue", "ashr", "mashr", "jsonlite")
found <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
if (!all(found)) stop("Missing R packages: ", paste(required[!found], collapse = ", "))
cat(R.version.string, "\n")
print(vapply(required, function(p) as.character(packageVersion(p)), character(1)))

