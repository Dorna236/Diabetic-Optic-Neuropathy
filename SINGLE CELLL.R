###############################################
# Single-Cell Analysis of MALAT1 in Microglia
# Using Seurat
###############################################

library(Seurat)
library(Matrix)
library(ggplot2)

# Set working directory
setwd("F:\\allsearch\\Thesis.Dr\\singlecell")

# Load metadata and gene information
cell_metadata <- read.table("GSE199317_ONC-retina-MC21_cell.tsv.gz", 
                            header = TRUE, sep="\t", row.names = 1)
cell_types <- read.table("GSE199317_ONC-retina-MC21_celltype.tsv.gz", 
                         header = TRUE, sep="\t", row.names = 1)
genes <- read.table("GSE199317_ONC-retina-MC21_gene.tsv.gz", 
                    header = FALSE, sep="\t")

# Load count matrix
counts <- readMM("GSE199317_ONC-retina-MC21.mtx.gz")
counts <- counts[, 1:nrow(cell_metadata)]  # Match number of columns

# Assign row and column names
rownames(counts) <- genes$V1
colnames(counts) <- rownames(cell_metadata)

# Create Seurat object
seurat_obj <- CreateSeuratObject(counts = counts, meta.data = cell_metadata)
seurat_obj$cell_type <- cell_types$cell_type

# Subset microglia cells
microglia <- subset(seurat_obj, subset = cell_type == "Microglia")

# Normalize and process data
microglia <- NormalizeData(microglia)
microglia <- FindVariableFeatures(microglia)
microglia <- ScaleData(microglia)
microglia <- RunPCA(microglia)
microglia <- FindNeighbors(microglia, dims = 1:10)
microglia <- RunUMAP(microglia, dims = 1:10)

# Plot violin plot for MALAT1 and save
vln_plot <- VlnPlot(microglia, features = "Malat1") + ggtitle("MALAT1 Expression")
ggsave("Malat1_ViolinPlot.png", plot = vln_plot, width = 6, height = 5, dpi = 300)

# Plot feature plot for MALAT1 and save
feature_plot <- FeaturePlot(microglia, features = "Malat1") + ggtitle("MALAT1 Expression")
ggsave("Malat1_FeaturePlot.png", plot = feature_plot, width = 6, height = 5, dpi = 300)

# ----------------------------
# Extract MALAT1 expression values
malat1_values <- FetchData(microglia, vars = "Malat1")

# Show first few rows
head(malat1_values)

# Save as CSV
write.csv(malat1_values, "Malat1_expression_microglia.csv")

# Summary statistics
mean_val <- mean(malat1_values$Malat1)
median_val <- median(malat1_values$Malat1)
summary_stats <- summary(malat1_values$Malat1)

# Identify high and low expression cells
high_expr <- malat1_values$Malat1 > 6
low_expr <- malat1_values$Malat1 < 5
length(high_expr[high_expr])
length(low_expr[low_expr])

# ----------------------------
# Histogram of MALAT1 expression
hist(malat1_values$Malat1, 
     breaks = 30, 
     main = "MALAT1 Expression in Microglia", 
     xlab = "Log-normalized expression", 
     col = "lightblue", 
     border = "black")

# ----------------------------
# Boxplot of MALAT1 expression
boxplot(malat1_values$Malat1,
        main = "MALAT1 Expression in Microglia",
        ylab = "Log-normalized expression",
        col = "lightgreen",
        border = "darkgreen",
        horizontal = TRUE)

# ----------------------------
# Density plot of MALAT1 expression
plot(density(malat1_values$Malat1),
     main = "MALAT1 Expression Density in Microglia",
     xlab = "Log-normalized expression",
     ylab = "Density",
     col = "red",
     lwd = 2)
polygon(density(malat1_values$Malat1), col=rgb(1,0,0,0.3), border=NA)
