cat("R:", R.version.string, "\n")
for (package in c("Seurat", "SeuratObject", "Matrix", "presto", "future")) {
  available <- requireNamespace(package, quietly = TRUE)
  cat(package, "available:", available)
  if (available) cat(" version:", as.character(packageVersion(package)))
  cat("\n")
}
