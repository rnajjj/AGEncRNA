# Step 1: Read all CSV files and extract unique gene names
# Define file paths
file_paths <- c(
  "D:/xianzhu/final_results_B.csv",
  "D:/xianzhu/final_results_CD4.csv",
  "D:/xianzhu/final_results_CD8.csv",
  "D:/xianzhu/final_results_DC.csv",
  "D:/xianzhu/final_results_mono.csv",
  "D:/xianzhu/final_results_NK.csv"
)

# Read files and extract unique gene names
gene_sets <- lapply(file_paths, function(path) {
  df <- read.csv(path)
  unique(df$gene)  # assume the gene column is named 'gene'
})

# Name each gene set (short names based on file names)
names(gene_sets) <- c("B", "CD4", "CD8", "DC", "Mono", "NK")

# Step 2: Compute pairwise overlap between gene sets (Jaccard similarity coefficient)
# Generate all pairwise combinations
combinations <- combn(names(gene_sets), 2, simplify = FALSE)

# Create an empty data frame to store results
overlap_results <- data.frame(
  Set1 = character(),
  Set2 = character(),
  Overlap_Count = integer(),
  Jaccard_Index = numeric(),
  stringsAsFactors = FALSE
)

# Compute overlap metrics for each combination
for (comb in combinations) {
  set1 <- comb[1]
  set2 <- comb[2]
  genes1 <- gene_sets[[set1]]
  genes2 <- gene_sets[[set2]]
  
  # Compute intersection and union
  intersection <- intersect(genes1, genes2)
  union_set <- union(genes1, genes2)
  
  # Compute metrics
  overlap_count <- length(intersection)
  jaccard_index <- overlap_count / length(union_set)
  
  # Store results
  overlap_results <- rbind(overlap_results, 
                           data.frame(Set1 = set1,
                                      Set2 = set2,
                                      Overlap_Count = overlap_count,
                                      Jaccard_Index = jaccard_index))
}

# Step 3: Generate the overlap results in matrix form (Jaccard index)
# Create an empty matrix
n_sets <- length(gene_sets)
jaccard_matrix <- matrix(nrow = n_sets, ncol = n_sets)
rownames(jaccard_matrix) <- names(gene_sets)
colnames(jaccard_matrix) <- names(gene_sets)

# Fill the matrix
for (i in 1:n_sets) {
  for (j in 1:n_sets) {
    set_i <- gene_sets[[i]]
    set_j <- gene_sets[[j]]
    jaccard_matrix[i, j] <- length(intersect(set_i, set_j)) / length(union(set_i, set_j))
  }
}

# Print results
print("Pairwise comparison results (long format):")
print(overlap_results)

print("\nOverlap in matrix form (Jaccard index):")
print(round(jaccard_matrix, 4))