# Load necessary libraries
if (!require("pheatmap")) install.packages("pheatmap")
if (!require("minet")) BiocManager::install("minet")
library(pheatmap)
library(minet)

#PART 1: EXPLORATION AND VISUALISATION OF THE DATA

# Read data as matrix (data in excel(csv) format)
data <- as.matrix(read.csv("dataset_1.csv", row.names=1))

# Determine how many genes and conditions there are
num_genes <- nrow(data)
num_conditions <- ncol(data)
cat("Number of genes:", num_genes, "\n") #278 genes
cat("Number of conditions:", num_conditions, "\n") #47 conditions

# Checking for missing data points in the data set
missing_count <- sum(is.na(data))
cat("Total missing data points:", missing_count, "\n") #4 missing data points
if(missing_count > 0) {
  print("Missing values per condition:")
  print(colSums(is.na(data))[colSums(is.na(data)) > 0])
}

# Check data normalization visually (since data is normalized with DESeq2 we expect similar distributions across samples.)
boxplot(data, main="Sample Normalization Check", las=2, cex.axis=0.6, col="lightblue")

# Remove rows with missing values
data_clean <- na.omit(data)

# Hierarchical Clustering (Dendrogram) - NOT USED IN REPORT
# We cluster conditions (columns) to see which environments are similar
# Using (1 - correlation) as distance which is common for expression data
#same conditions clustering together as expected
dist_matrix <- as.dist(1 - cor(data_clean))
hc <- hclust(dist_matrix)
plot(hc, main="Dendrogram of Experimental Conditions", xlab="Conditions", sub="", cex=0.7)

# PCA Analysis
# Transpose the data so that conditions are rows
pca_result <- prcomp(t(data_clean), center = TRUE, scale. = TRUE)
percent_var <- pca_result$sdev^2 / sum(pca_result$sdev^2) * 100

# Extract Condition Groups
# We use regex to remove the "_number" at the end to get the group name.
conditions <- sub("_[0-9]+$", "", colnames(data_clean))
condition_factor <- as.factor(conditions)

# Colour palette for PCA
# rainbow() generates distinct colors for each condition
my_colors <- rainbow(length(levels(condition_factor)))

# Plot PC1 vs PC2
plot(pca_result$x[,1], pca_result$x[,2], 
     xlab=paste0("PC1 (", round(percent_var[1], 1), "%)"), 
     ylab=paste0("PC2 (", round(percent_var[2], 1), "%)"), 
     main="PCA of Experimental Conditions", 
     pch=19,               
     cex=1,              
     col=my_colors[condition_factor])

# Add Legend 
# Places a legend in the top-right
legend("topright", 
       legend=levels(condition_factor), 
       col=my_colors, 
       pch=19, 
       pt.cex=0.8, 
       cex=0.5,            
       title="Conditions",
       ncol=2)             # Split legend into 2 columns if it's too long

# Correlation Heatmap
cor_matrix <- cor(data_clean)
pheatmap(cor_matrix, main="Condition Correlation Matrix", display_numbers = FALSE)

# Expression Heatmap
# Visualizing the actual expression levels (without gene names)
pheatmap(data_clean, main="Gene Expression Heatmap", show_rownames=FALSE, 
         clustering_distance_cols = dist_matrix, color = colorRampPalette(c("blue", "white", "red"))(100))

#PART2: NETWORK INFERENCE

# Compute the Mutual Information (MI) Matrix
# We use 'data_clean' to avoid errors with missing values.
# The 'minet' package expects genes in columns and samples in rows, so we transpose with t().
# 'spearman' is robust for gene expression distributions with small dataset

cat("Computing Mutual Information Matrix...\n")
mim <- build.mim(t(data_clean), estimator="spearman") 

# Apply the Inference Algorithms 
# We run CLR and MRNET to compare their output properties (sparsity).

# Option A: CLR (Context Likelihood of Relatedness)
net_clr <- clr(mim)

# Option B: MRNET (Maximum Relevance Minimum Redundancy)
# Recommended based on practicals for high precision
net_mrnet <- mrnet(mim)


#VISUALISE THRESHOLDS
scores_clr <- net_clr[upper.tri(net_clr)]
scores_mrnet <- net_mrnet[upper.tri(net_mrnet)]

# Set up plotting area
par(mfrow=c(1,2)) 

# Plot CLR (scale: Z-scores, usually 0 to 10)
# We limit x-axis to the 99th percentile to cut off extreme outliers
hist(scores_clr, 
     main="CLR Score Distribution", 
     xlab="Z-Score", 
     col="lightblue", 
     breaks=100,          
     xlim=c(0, 5))         

# Plot MRNET (scale: Mutual Information, usually 0 to 1)
hist(scores_mrnet, 
     main="MRNET Score Distribution", 
     xlab="Mutual Information", 
     col="lightgreen", 
     breaks=300, 
     border="white",
     xlim=c(0, 0.2))       

# Reset layout
par(mfrow=c(1,1))


# Compare Network Properties
# Since we don't have a "Gold Standard" for this real data, we can't plot ROC curves.
# Instead, we look at how many edges each method finds at a specific threshold based on the histograms we made earlier.
# A threshold of 0.1-0.3 is usually good based on the practicals

# we tried threshold values of 2,3,4,5 for CLR
threshold_check_CLR <- 5

# we tried threshold values of 0.05,0.10,0.16,0.20 for MRNET
threshold_check_MRNET <- 0.16
edges_clr <- sum(net_clr > threshold_check_CLR) / 2 # divide by 2 for symmetric matrix
edges_mrnet <- sum(net_mrnet > threshold_check_MRNET) / 2

cat("CLR Edges:", edges_clr, "\n")
cat("MRNET Edges:", edges_mrnet, "\n")

#The best thresholds based on lots of trial and error on R and Cytoscape led to
#choosing 0.16 for MRNET and 5 for CLR

# 1. EXPORT MRNET
final_network_mrnet <- net_mrnet 
export_threshold_mrnet <- 0.16

# Extract edges above the threshold
indices_mrnet <- which(final_network_mrnet > export_threshold_mrnet, arr.ind = TRUE)

# Create a data frame for export
edge_list_mrnet <- data.frame(
  Source = rownames(final_network_mrnet)[indices_mrnet[,1]],
  Target = colnames(final_network_mrnet)[indices_mrnet[,2]],
  Weight = final_network_mrnet[indices_mrnet]
)

# Remove self-loops and duplicates
edge_list_mrnet <- edge_list_mrnet[edge_list_mrnet$Source != edge_list_mrnet$Target, ]
edge_list_mrnet <- edge_list_mrnet[!duplicated(t(apply(edge_list_mrnet[, 1:2], 1, sort))), ]

cat("MRNET EXPORT")
cat("Edges found:", nrow(edge_list_mrnet), "\n")
write.table(edge_list_mrnet, "PA14_MRNET_Network_16.txt", sep="\t", quote=FALSE, row.names=FALSE)
cat("Saved: 'PA14_MRNET_Network_16.txt'\n")


# 2. EXPORT CLR (For Comparison)

final_network_clr <- net_clr
export_threshold_clr <- 5 

# Extract edges above the threshold
indices_clr <- which(final_network_clr > export_threshold_clr, arr.ind = TRUE)

# Create a data frame for export
edge_list_clr <- data.frame(
  Source = rownames(final_network_clr)[indices_clr[,1]],
  Target = colnames(final_network_clr)[indices_clr[,2]],
  Weight = final_network_clr[indices_clr]
)

# Remove self-loops and duplicates
if(nrow(edge_list_clr) > 0) {
  edge_list_clr <- edge_list_clr[edge_list_clr$Source != edge_list_clr$Target, ]
  edge_list_clr <- edge_list_clr[!duplicated(t(apply(edge_list_clr[, 1:2], 1, sort))), ]
}

cat("CLR EXPORT")
cat("Edges found:", nrow(edge_list_clr), "\n")
write.table(edge_list_clr, "PA14_CLR_Network_5.txt", sep="\t", quote=FALSE, row.names=FALSE)
cat("Saved: 'PA14_CLR_Network_5.txt'\n")

# Previous benchmarking on synthetic datasets demonstrated that the MRNET algorithm 
# achieves a superior balance of sensitivity and specificity (ROC) compared to CLR and ARACNE 
# also based on trials errors with cytoscape, the most visually reasonably network was created with MRNET
# Therefore, we selected MRNET for the reconstruction of the gene regulatory network.

#FINAL CHOSEN NETWORK: MRNET with threshold 0.16

# PART 3: MOVING ON TO CYTOSCAPE...