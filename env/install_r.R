# Install dependencies into the active R library. The manuscript uses R 4.4.
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("BiocManager", "ashr", "mashr", "e1071", "clue", "jsonlite")
need <- function(packages) packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(need(cran))) install.packages(need(cran))
bio <- c("DESeq2", "BiocParallel", "SummarizedExperiment", "S4Vectors")
if (length(need(bio))) BiocManager::install(need(bio), update = FALSE, ask = FALSE)

