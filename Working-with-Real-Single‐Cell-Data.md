Working with Real Single-Cell Data

This page demonstrates how to work with real single-cell RNA-seq data using GEDI. We show two workflows: direct matrix analysis and Seurat interoperability.

## Table of Contents

1. [Introduction](#1-introduction)
2. [Loading the Dataset](#2-loading-the-dataset)
3. [Highly Variable Gene Selection](#3-highly-variable-gene-selection)
4. [Extracting Sample Information](#4-extracting-sample-information)
5. [Creating and Training GEDI Model](#5-creating-and-training-gedi-model)
6. [Visualizing Batch-Corrected Results](#6-visualizing-batch-corrected-results)
7. [Seurat Interoperability](#7-seurat-interoperability)
   - 7.1 [Seurat Preprocessing Without Integration](#71-seurat-preprocessing-without-integration)
   - 7.2 [Converting Seurat to GEDI](#72-converting-seurat-to-gedi)
   - 7.3 [Converting GEDI to Seurat](#73-converting-gedi-to-seurat)
   - 7.4 [Using Seurat Functions on GEDI Results](#74-using-seurat-functions-on-gedi-results)

## 1. Introduction

Single-cell RNA sequencing (scRNA-seq) technology generates large-scale datasets, typically structured as high-dimensional, sparse count matrices. In this representation, each row corresponds to a gene and each column to an individual cell. The effective analysis of these matrices presents significant statistical and computational challenges, which include:

* **High Dimensionality**: The simultaneous measurement of tens of thousands of gene features per cell.
* **Data Sparsity**: A high proportion of zero entries (often 70–90%), stemming from both technical artifacts (i.e., dropout) and true biological absence of expression.
* **Biological Heterogeneity**: The presence of complex mixtures of discrete cell types and continuous differentiation states.
* **Multi-Sample Integration**: The common requirement to integrate data from diverse experimental conditions, tissues, or individuals.
* **Batch Effects**: Pervasive technical variability between sequencing runs or samples that can confound biological signals.

The GEDI (Gene Expression Data Integration) framework is designed to address these challenges. It employs a latent variable model to learn interpretable latent factors, often referred to as "metagenes," which capture fundamental patterns of gene covariation across cells. By modeling these factors, GEDI can effectively integrate multiple samples, correct for technical batch effects, and distill the high-dimensional, sparse data into a lower-dimensional, batch-corrected embedding. This resulting latent space serves as a robust foundation for downstream analyses, including cell clustering, trajectory inference, and differential expression analysis.

This chapter will demonstrate the practical application of the GEDI methodology by analyzing a representative mouse single-cell dataset, illustrating its utility on real-world experimental data.

## 2. Loading the Dataset

The dataset is stored as an RDS file, which is R's native binary format for saving objects. RDS files are ideal for single-cell data because they preserve the exact structure of sparse matrices without conversion, making them both space-efficient and fast to load.

### Loading Required Packages


```R
suppressPackageStartupMessages({
    library(gedi)
    library(Matrix)
    library(ggplot2)
    library(data.table)
    library(SeuratData)
    library(Seurat)

})

set.seed(42)
```

### Loading the Count Matrix

We load the count matrix using `readRDS()`. The matrix is already in sparse format (dgCMatrix), which is memory-efficient for single-cell data.


```R
# Load the count matrix
pbmcsca <- LoadData("pbmcsca")

# Examine the matrix
dim(pbmcsca)
class(pbmcsca)
pbmcsca[1:3, 1:3]
```
    
    Validating object structure    
    Updating object slots
    Ensuring keys are in the proper structure
    Ensuring feature names don't have underscores or pipes
    Updating slots in RNA
    Validating object structure for Assay ‘RNA’
    Object representation is consistent with the most current Seurat version
    Seurat
       An object of class Seurat 
       3 features across 3 samples within 1 assay 
       Active assay: RNA (3 features, 0 variable features)
       2 layers present: counts, data


The matrix contains 33,694 genes (rows) and 31,021 cells (columns). Each entry represents the number of RNA molecules detected for a specific gene in a specific cell. The sparse format stores only non-zero values, dramatically reducing memory usage.

You can utilize the native GEDI function to convert the Seurat object into a GEDI-compatible format, perform the training process, and subsequently convert it back to a Seurat object, as detailed in section 3.1. However, for the purposes of this tutorial, we extract the Assay component from the Seurat object as a sparse matrix in compressed sparse column (CSC) format.


```R
M <- Seurat::GetAssayData(object = pbmcsca)
class(M); dim(M)
```
'dgCMatrix'

## 3. Highly Variable Gene Selection

### Why Feature Selection?

In single-cell transcriptomics, not all genes are equally informative. Many genes show little variation across cells, while others fluctuate primarily due to technical noise. Using all genes for analysis has several drawbacks:

1. **Computational cost**: More features mean longer training time and higher memory requirements
2. **Signal dilution**: Uninformative genes add noise that can obscure true biological signals
3. **Overfitting risk**: High-dimensional data with many irrelevant features increases the risk of learning spurious patterns

By selecting **Highly Variable Genes (HVGs)**, we focus on genes whose variance is more likely to represent meaningful biological heterogeneity rather than technical noise. This improves both computational efficiency and the quality of the learned latent space.

### Identifying Highly Variable Genes

We use the `splikit` package to identify HVGs. This package implements the variance stabilization method from Seurat, which models the mean-variance relationship and identifies genes with unexpectedly high variance.


```R
# Find highly variable genes
HVG_info <- splikit::find_variable_genes(gene_expression_matrix = M)

# Examine the results
head(HVG_info[order(-standardize_variance)], 3)
```

    The method we are using is vst (Seurat)...
    [SSVL] entering
    [SSVL] exiting



<table class="dataframe">
<caption>A data.table: 3 × 2</caption>
<thead>
	<tr><th scope=col>events</th><th scope=col>standardize_variance</th></tr>
	<tr><th scope=col>&lt;chr&gt;</th><th scope=col>&lt;dbl&gt;</th></tr>
</thead>
<tbody>
	<tr><td>IGHM </td><td>10.199570</td></tr>
	<tr><td>THBS1</td><td> 7.747482</td></tr>
	<tr><td>PPBP </td><td> 7.597852</td></tr>
</tbody>
</table>



The function returns a data table with genes ranked by their standardized variance. Genes with higher standardized variance are more likely to capture biological variation rather than technical noise. Note that if you are comfortable with using Seurat's [`findvariablefeatures`](https://satijalab.org/seurat/reference/findvariablefeatures), please make sure to take a look at Section [#7. Seurat Interoperability]

### Selecting Top Variable Genes

We select the top 2,000 most variable genes. This is a common choice that balances information content with computational efficiency. For very large datasets or complex tissues, you might increase this to 3,000-5,000 genes.


```R
# Select top 2000 highly variable genes
HVG <- HVG_info[order(-standardize_variance), events][1:2000]

# Show first few selected genes
head(HVG)
```


<style>
.list-inline {list-style: none; margin:0; padding: 0}
.list-inline>li {display: inline-block}
.list-inline>li:not(:last-child)::after {content: "\00b7"; padding: 0 .5ex}
</style>
<ol class=list-inline><li>'IGHM'</li><li>'THBS1'</li><li>'PPBP'</li><li>'TREML1'</li><li>'SPARC'</li><li>'PSAP'</li></ol>



### Subsetting the Matrix

We now subset the count matrix to include only the highly variable genes. This reduces the matrix from 5,000 genes to 2,000 genes while preserving the most informative features.


```R
# Subset to highly variable genes
M <- M[HVG, , drop = FALSE]

# Verify the new dimensions
dim(M)
```


<style>
.list-inline {list-style: none; margin:0; padding: 0}
.list-inline>li {display: inline-block}
.list-inline>li:not(:last-child)::after {content: "\00b7"; padding: 0 .5ex}
</style>
<ol class=list-inline><li>2000</li><li>31021</li></ol>



The matrix now contains 2,000 genes and 87,841 cells. The `drop = FALSE` argument ensures that the result remains a matrix even if only one gene were selected (though that is not the case here).

## 4. Extracting Sample Information

### Why GEDI Needs Sample Labels

GEDI is designed to integrate multiple samples while learning shared patterns across them. To do this, GEDI needs to know which cells belong to which sample. This allows the model to:

- Learn sample-specific offsets that account for technical batch effects
- Share information across samples to improve statistical power
- Provide batch-corrected embeddings that are comparable across samples

### Examining Cell Barcodes

In 10X Genomics data, cell barcodes typically follow the format `BARCODE-SAMPLE`, where the barcode uniquely identifies the cell and the sample suffix indicates which sample the cell came from.


```R
head(pbmcsca@meta.data, 2)
```
```
                    orig.ident nCount_RNA nFeature_RNA nGene   nUMI
 pbmc1_SM2_Cell_108      pbmc1     437125         2200  2200 437125
 pbmc1_SM2_Cell_115      pbmc1     335596         2438  2438 335596
                          percent.mito Cluster         CellType Experiment
 pbmc1_SM2_Cell_108 0.0297434465355702       0 Cytotoxic T cell      pbmc1
 pbmc1_SM2_Cell_115 0.0311521658159055       0 Cytotoxic T cell      pbmc1
                        Method
 pbmc1_SM2_Cell_108 Smart-seq2
 pbmc1_SM2_Cell_115 Smart-seq2
```



```R
# making a vector of sample_id plus the method_id
Sample_vec <- paste0(pbmcsca@meta.data[colnames(M), ]$orig.ident, 
                     "_", 
                     pbmcsca@meta.data[colnames(M), ]$Method)
```

The dataset contains 11 samples with 5,699 to 10,173 cells per sample. The variation in cell numbers across samples is typical of real experiments and does not pose a problem for GEDI.

## 5. Creating and Training GEDI Model

### Understanding the Number of Latent Factors (K)

The number of latent factors K is a critical hyperparameter in GEDI. Each latent factor (or metagene) represents a pattern of gene co-expression that varies across cells. Think of K as controlling the complexity of the learned representation:

- **Too few factors (K too small)**: The model may not capture all biological variation, leading to oversimplification. Important cell types or states may not be distinguished.

- **Too many factors (K too large)**: The model may overfit, capturing technical noise rather than biological signal. This can also increase computation time without improving results.

**Choosing K**: A good starting point is K = 10-30 for typical single-cell datasets. Larger, more complex datasets (e.g., whole tissues with many cell types) may benefit from K = 30-50. In this analysis, we use K = 10 as a reasonable choice for exploratory analysis.

### Creating the GEDI Model

We initialize the GEDI model using `CreateGEDIObject()`. This function prepares the internal C++ data structures that will perform the actual computation. The key arguments are:

- **Samples**: A character vector assigning each cell to a sample
- **M**: The count matrix (genes × cells)
- **K**: Number of latent factors to learn
- **verbose**: Controls progress messages (1 = show progress)
- **num_threads**: Number of CPU threads to use for parallel computation

> [!NOTE]
**Memory-Efficient Architecture**
The GEDI R object is designed to be extremely lightweight. To achieve this, it does not store the large, sparse count matrix (M) you provide > during initialization. Instead, the data is transferred to the C++ backend for model training.
During this setup, GEDI computes and saves a fingerprint of your M matrix. You must retain your original M matrix for downstream analyses that require raw counts (e.g., model$imputed$variance(M) or model$imputed$dispersion(M)). When you pass this matrix back to these functions, GEDI uses the fingerprint to verify it is the correct one, ensuring data integrity without sacrificing memory efficiency.


```R
# Create GEDI model
gedi_model <- CreateGEDIObject(
    Samples = Sample_vec,
    M = M,
    K = 5,
    oi_shrinkage = 0.001,
    mode = "Bsphere",
    verbose = 1,
    num_threads = 12)
```

    [GEDI] Setting up GEDI model...
    [GEDI] Initial sigma2 = 39.079201
    [GEDI] Preparing target matrices (C++ will compute Yi)...
    [GEDI] M fingerprint computed
    Computing Yi from raw data in C++...
    Yi computation complete.
    [GEDI] Setup complete.
    


The initialization process includes several steps:
1. Computing log-transformed expression (Y) from raw counts
2. Calculating initial variance estimates
3. Allocating memory for model parameters in the C++ backend

### Training the Model

Training proceeds in two phases:

1. **Initialization**: Uses randomized SVD to obtain initial estimates of the latent factors
2. **Optimization**: Iteratively refines all model parameters using block coordinate descent

The number of iterations controls how long optimization runs. For real datasets, 50-100 iterations are typically sufficient for convergence. We use 50 iterations here.


```R
# Train the GEDI model
gedi_model$train(iterations = 50)
```

    GEDI Optimization (50 iterations)
    |==================================================| 100%
    [GEDI] Training complete.
    


    


During training, GEDI displays a progress bar showing the current iteration and percentage complete. Training time depends on dataset size, number of threads, and hardware. For this dataset, training typically takes a few minutes on a modern workstation.

## 6. Visualizing Batch-Corrected Results

### GEDI's Batch Correction Through Factorization

GEDI achieves batch correction through its Z×D×B factorization:
- **Z** (genes × K): Shared metagenes learned across all samples
- **D** (K × K): Diagonal scaling matrix weighting each metagene
- **B** (K × cells): Sample-specific cell embeddings - each sample has its own B matrix

The **ZDB projection** (Z × D × B) represents batch-corrected gene expression where technical variation between samples has been removed while preserving biological variation.

### Computing UMAP from Batch-Corrected Space

GEDI computes UMAP from the integrated ZDB representation. The UMAP coordinates can be accessed via `model$embeddings$umap` or automatically computed using the `plot_embedding()` function.

**Lazy computation and caching**: GEDI only computes embeddings when first requested, then caches them for future use. This saves memory and computation time."


```R
# Compute UMAP embedding
# umap_coords <- gedi_model$embeddings$umap # not for now


# Plot UMAP colored by sample
gedi::plot_embedding(model = gedi_model, embedding = "umap", color_by = "Sample", title = "UMAP embeddings")
```
```
    [CACHED] Using cached UMAP
```

<img width="500" height="500" alt="output_27_1" src="https://github.com/user-attachments/assets/7b116881-f31c-4002-b268-653f33daba57" />

    


### Interpreting the UMAP Plot

When examining the UMAP embedding, look for:

1. **Sample mixing**: If batch correction worked well, cells from different samples should intermix based on biological similarity rather than clustering by sample. Complete separation by sample suggests incomplete batch correction.

2. **Cluster structure**: Distinct clusters may represent different cell types or cell states. The number and separation of clusters provides insight into the biological heterogeneity in the dataset.

3. **Continuous variation**: Smooth gradients or trajectories may indicate developmental processes or activation states rather than discrete cell types.

4. **Sample-specific patterns**: If certain samples show unique patterns, this may indicate biological differences (e.g., disease vs. healthy) rather than batch effects.


```R
# Plot UMAP colored by sample
options(repr.plot.width = 12, repr.plot.height = 8)
gedi::plot_features(model = gedi_model, 
                    features = rownames(M)[c(18, 23)], 
                    embedding = "umap")
```
```
    [CACHED] Using cached UMAP

```

    
<img width="500" height="500" alt="output_29_1" src="https://github.com/user-attachments/assets/12ae10a1-7b93-4d10-b0db-0a0e60315cd0" />

    


## 7. Seurat Interoperability

GEDI provides seamless integration with the [Seurat ecosystem](https://satijalab.org/seurat/) through bidirectional conversion functions. This section demonstrates:
1. Starting from a Seurat object
2. Running standard Seurat workflows to visualize batch effects
3. Converting to GEDI for integration
4. Exporting GEDI results back to Seurat for downstream analysis

This workflow allows users to leverage both frameworks' strengths within a single analysis pipeline."


```R
# Load the count matrix
pbmcsca <- LoadData("pbmcsca")

# Run standard analysis workflow
pbmcsca <- NormalizeData(pbmcsca)
pbmcsca <- FindVariableFeatures(pbmcsca)
pbmcsca <- ScaleData(pbmcsca)
pbmcsca <- RunPCA(pbmcsca)
```


    
    Validating object structure
    Updating object slots
    Ensuring keys are in the proper structure
    Ensuring keys are in the proper structure
    Ensuring feature names don't have underscores or pipes
    Updating slots in RNA
    Validating object structure for Assay ‘RNA’
    Object representation is consistent with the most current Seurat version
    Normalizing layer: counts
    Finding variable features for layer counts
    Centering and scaling data matrix
    
    PC_ 1 
    Positive:  LYZ, S100A9, FCN1, VCAN, CTSS, PSAP, CD14, SERPINA1, GRN, CD68 
    	   FOS, CSF3R, NCF2, MS4A6A, DUSP6, MNDA, MPEG1, CPVL, RGS2, TKT 
    	   HCK, SAT1, TGFBI, SLC11A1, NAMPT, DUSP1, PLAUR, CLEC12A, FTL, CD36 
    Negative:  CCL5, NKG7, RPL3, GZMH, FGFBP2, GNLY, PRF1, CD8A, CXCR4, TSC22D3 
    	   B2M, TRDC, SYTL3, GZMK, CCR7, ABLIM1, HLA-E, LEF1, PLEKHF1, RP11-291B21.2 
    	   MS4A1, PATL2, MYOM2, NUCB2, EEF1A1, IGHM, TIGIT, NMT2, TNFAIP3, BANK1 
    PC_ 2 
    Positive:  EEF1A1, RPL3, CD74, TXNIP, HLA-DRA, HLA-DRB1, DDX5, HLA-DPB1, HLA-DPA1, CXCR4 
    	   IGHM, MS4A1, DUSP1, CTSS, FOS, SELL, NFKBIA, IGKC, UBC, BANK1 
    	   ITGB2, IRF8, IGLC2, LYZ, LTA4H, ADAM28, TCL1A, TKT, CD83, PSAP 
    Negative:  PF4, PPBP, SDPR, TUBB1, GNG11, HIST1H2AC, SPARC, CLU, MAP3K7CL, ACRBP 
    	   TREML1, PGRMC1, PRKAR2B, GP9, MARCH2, ITGA2B, C6orf25, TSC22D1, CTTN, F13A1 
    	   HIST1H3H, CMTM5, NXF3, GPX1, CD9, NGFRAP1, HIST1H2BJ, NCOA4, HRAT92, PTCRA 
    PC_ 3 
    Positive:  NKG7, CCL5, GZMH, GNLY, FGFBP2, PRF1, B2M, ITGB2, CD8A, SYTL3 
    	   TNFAIP3, FCGR3A, TRDC, PLEKHF1, ITGB1, IFITM3, ACTB, MYOM2, UBC, NUCB2 
    	   GZMK, CX3CR1, RP11-291B21.2, SH2D1B, TIGIT, IL18RAP, S100A9, HLA-E, ACTG1, IFI44 
    Negative:  MS4A1, IGHM, HLA-DRA, BANK1, IGKC, CD74, HLA-DRB1, HLA-DPA1, IGLC2, TCL1A 
    	   HLA-DPB1, IGLC3, IGHG1, ADAM28, FCRL1, JCHAIN, IRF8, CD24, CD19, FCRLA 
    	   FCRL5, KIAA0125, KIAA0226L, TLR10, CDCA7L, IGHA1, IGHG3, CD72, PDLIM1, BTLA 
    PC_ 4 
    Positive:  LYZ, S100A9, VCAN, FCN1, FOS, TAOK1, G0S2, SLC8A1-AS1, THBS1, SGK1 
    	   IL1B, PF4, MTRNR2L12, CYP1B1, RGS2, CD14, PPBP, NAMPT, GNG11, MAP3K7CL 
    	   SDPR, NFKBIA, DUSP1, DUSP6, AGBL2, ID1, CSF3R, CLU, CD83, HIST1H2AC 
    Negative:  ACTG1, CH507-513H4.3, PRF1, HLA-E, UBC, DDX5, ITGB2, NKG7, FGFBP2, GZMH 
    	   RPL3, B2M, FCGR3A, GNLY, CCL5, MYOM2, CTD-2139B15.2, ACTB, CX3CR1, TXNIP 
    	   TRDC, HLA-DPA1, HLA-DPB1, ANAPC5, FGR, ITGB1, TAGLN2, SH2D1B, CD8A, SYTL3 
    PC_ 5 
    Positive:  LEF1, CCR7, SELL, LRRN3, MTRNR2L12, ABLIM1, EPHX2, TMEM204, DPP4, UBASH3A 
    	   ANK3, CH507-513H4.3, EEF1A1, ACTN1, LGALS3BP, NUCB2, HIVEP2, ICOS, CD4, TXNIP 
    	   CTD-2139B15.2, UXS1, TNFSF8, PLEKHB1, NMT2, SLC8B1, GCNT4, NGFRAP1, CD84, GZMK 
    Negative:  NKG7, FGFBP2, GZMH, GNLY, PRF1, CCL5, FCGR3A, HLA-DPB1, HLA-DRB1, HLA-DPA1 
    	   CD74, B2M, TRDC, HLA-DRA, ACTB, PLEKHF1, ITGB2, FTL, MYOM2, CX3CR1 
    	   SH2D1B, IGLC2, IGKC, IGLC3, IGHM, SYTL3, PTGDS, CD8A, MS4A1, BANK1 
    


### 7.1 Seurat Preprocessing Without Integration

Before applying GEDI integration, we first run a standard Seurat workflow **without** batch correction. This establishes a baseline showing how cells cluster when batch effects are present.

**Standard Seurat preprocessing steps:**
1. **Normalization**: Log-normalize count data
2. **Feature selection**: Identify highly variable genes
3. **Scaling**: Center and scale gene expression
4. **PCA**: Dimensionality reduction on unintegrated data
5. **Clustering**: Find clusters based on PC space
6. **UMAP**: Visualize cells in 2D

This unintegrated analysis will reveal batch-driven clustering, motivating the need for integration methods like GEDI."


```R
pbmcsca <- FindNeighbors(pbmcsca, dims = 1:30, reduction = "pca")
pbmcsca <- FindClusters(pbmcsca, resolution = 2, cluster.name = "unintegrated_clusters")
```

    Computing nearest neighbor graph
    Computing SNN
    Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
    
    Number of nodes: 31021
    Number of edges: 1137878
    
    Running Louvain algorithm...
    Maximum modularity in 10 random starts: 0.8129
    Number of communities: 37
    Elapsed time: 4 seconds

```R
pbmcsca <- RunUMAP(pbmcsca, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
```
    15:40:08 UMAP embedding parameters a = 0.9922 b = 1.112
    15:40:08 Read 31021 rows and found 30 numeric columns
    15:40:08 Using Annoy for neighbor search, n_neighbors = 30
    15:40:08 Building Annoy index with metric = cosine, n_trees = 50
    0%   10   20   30   40   50   60   70   80   90   100%
    [----|----|----|----|----|----|----|----|----|----|
    ***************************************************
    
    15:40:10 Writing NN index file to temp file /tmp/RtmpsOSnhW/file2518594daab6d1
    15:40:10 Searching Annoy index using 1 thread, search_k = 3000
    15:40:16 Annoy recall = 100%
    15:40:17 Commencing smooth kNN distance calibration using 1 thread
     with target n_neighbors = 30
    15:40:18 Initializing from normalized Laplacian + noise (using RSpectra)
    15:40:18 Commencing optimization for 200 epochs, with 1401968 positive edges
    15:40:18 Using rng type: pcg
    15:40:29 Optimization finished

```R
# visualize by batch and cell type annotation
DimPlot(pbmcsca, reduction = "umap.unintegrated", group.by = "Method")
```

<img width="500" height="500" alt="output_35_0" src="https://github.com/user-attachments/assets/ad8bdc08-07d2-4174-9de3-a4a2e6aeafd7" />


```R
DimPlot(pbmcsca, reduction = "umap.unintegrated", group.by = "orig.ident")
```

<img width="500" height="500" alt="output_35_1" src="https://github.com/user-attachments/assets/224ec8f2-d10c-468d-8c1c-af3e881ba0a5" />
    


### 7.2 Converting Seurat to GEDI

The `seurat_to_gedi()` function extracts data from a Seurat object and creates a GEDI model.

**Creating composite sample labels:**

In this dataset, we have two sources of technical variation:
- **Experimental batch**: pbmc1 vs pbmc2
- **Sequencing method**: 10x Chromium, Smart-seq2, Drop-seq, etc.

We create composite sample labels combining both factors (e.g., "pbmc1_Smart-seq2", "pbmc2_10x Chromium v2"). This allows GEDI to learn separate B matrices for each combination, correcting for both batch effects simultaneously."

**Key parameters explained:**
- **sample_column**: "Smaple_vec_for_gedi" - metadata column with composite sample labels
- **K = 5**: Number of metagenes. Lower K for demonstration; increase to 20-40 for production analysis
- **mode = "Bsphere"**: Constrains B matrices to unit sphere, stabilizing integration with many samples
- **oi_shrinkage = 0.001**: Regularization for sample-specific offsets

The function automatically:
- Extracts the count matrix
- Subsets to 2000 highly variable features
- Creates sample-specific B matrices (14 in this case)
- Preserves cell and gene names"


```R
# making a vector of sample_id plus the method_id in Seurat_object metadata
pbmcsca@meta.data$Smaple_vec_for_gedi <- paste0(pbmcsca@meta.data[colnames(M), ]$orig.ident, "_", pbmcsca@meta.data[colnames(M), ]$Method)
```

```R
# Convert Seurat object to GEDI model
gedi_model <- seurat_to_gedi(
    seurat_object = pbmcsca,
    assay = "RNA",
    slot = "counts",
    sample_column = "Smaple_vec_for_gedi",
    K = 5,
    oi_shrinkage = 0.001,
    mode = "Bsphere",
    num_threads = 12,
    verbose = 1
)

# Train GEDI model
gedi_model$train(50)
```

    Subsetting to 2000 highly variable features
    Creating GEDI object from Seurat data...
      Genes: 2000
      Cells: 31021
      Samples: 14
    [GEDI] Setting up GEDI model...
    [GEDI] Initial sigma2 = 39.104401
    [GEDI] Preparing target matrices (C++ will compute Yi)...
    [GEDI] M fingerprint computed
    Computing Yi from raw data in C++...
    Yi computation complete.
    [GEDI] Setup complete.
    GEDI object created successfully!
    
    GEDI Optimization (50 iterations)
    |==================================================| 100%
    [GEDI] Training complete.
   
### 7.3 Converting GEDI to Seurat

The `gedi_to_seurat()` function exports GEDI results into a Seurat object for downstream analysis.

**What gets created:**

1. **Multiple assays**:
   - `gedi`: Back-transformed imputed expression values
   - `imputed`: GEDI's imputed Y matrix
   - `ZDB`: Batch-corrected gene expression (Z × D × B)
   - `DB`: Cell coordinates in metagene space (K × cells)

2. **Embeddings** (if pre-computed and cached):
   - `umap`: GEDI's UMAP coordinates
   - `pca`: GEDI's PCA coordinates

3. **Metadata**: All original Seurat metadata preserved

**Important**: Embeddings are only added if they were computed before conversion (i.e., cached in the GEDI model). If not cached, we need to compute and add them manually after conversion."


```R
# Pre-compute embeddings so they get included automatically
umap_coords <- gedi_model$embeddings$umap
pca_coords <- gedi_model$embeddings$pca


# Convert GEDI model to Seurat object
# Embeddings will be automatically included since they're now cached
pbmcsca_with_gedi <- gedi::gedi_to_seurat(model = gedi_model, project = "gedi", assay = "gedi")
```

    Computing UMAP embedding...
      Input: PCA coordinates
    Computing PCA coordinates...
    Computing Factorized SVD...
    [DONE] Factorized SVD computed: 2000 genes x 31021 cells x 5 factors
    [DONE] PCA coordinates computed: 31021 cells x 5 PCs
      Parameters: n_neighbors=15, min_dist=0.10, n_components=2


    15:50:58 UMAP embedding parameters a = 1.577 b = 0.8951
    
    15:50:58 Read 31021 rows and found 5 numeric columns
    
    15:50:58 Using Annoy for neighbor search, n_neighbors = 15
    
    15:50:58 Building Annoy index with metric = euclidean, n_trees = 50
    
    0%   10   20   30   40   50   60   70   80   90   100%
    
    [----|----|----|----|----|----|----|----|----|----|
    
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    *
    |
    
    15:51:00 Writing NN index file to temp file /tmp/RtmpsOSnhW/file2518595f3fe3ed
    
    15:51:00 Searching Annoy index using 96 threads, search_k = 1500
    
    15:51:00 Annoy recall = 100%
    
    15:51:00 Commencing smooth kNN distance calibration using 96 threads
     with target n_neighbors = 15
    
    15:51:01 Initializing from normalized Laplacian + noise (using RSpectra)
    
    15:51:02 Commencing optimization for 200 epochs, with 551782 positive edges
    
    15:51:02 Using rng type: pcg
    
    15:51:09 Optimization finished
    


    [DONE] UMAP embedding computed: 31021 cells x 2 dimensions
    [CACHED] Using cached PCA


    Converting GEDI model to Seurat object...
    
      No original counts provided, using back-transformed imputed values...
    


    Computing imputed Y (14 samples)
    |                                                  | 0%|====                                              | 7%|=======                                           | 14%|===========                                       | 21%|==============                                    | 29%|==================                                | 36%|=====================                             | 43%|=========================                         | 50%|=============================                     | 57%|================================                  | 64%|====================================              | 71%|=======================================           | 79%|===========================================       | 86%|==============================================    | 93%|==================================================| 100%
    [DONE] Imputed Y computed: 2000 genes x 31021 cells
      logScale = TRUE, rowCentre = TRUE


      Creating Seurat object...
    
      Adding imputed assay...
    


    [CACHED] Using cached Imputed Y


      Adding projection assays...
    


    Computing ZDB projection...
    [DONE] ZDB projection computed: 2000 genes x 31021 cells
    Computing DB projection...
    [DONE] DB projection computed: 5 factors x 31021 cells


      Adding UMAP embedding...
    


    [CACHED] Using cached UMAP


      Adding PCA embedding...
    


    [CACHED] Using cached PCA


    Seurat object created successfully!
    
      Assays: gedi, imputed, ZDB, DB
    
      Reductions: umap, pca
    



```R
# Check what reductions were added automatically
names(pbmcsca_with_gedi@reductions)
```


<style>
.list-inline {list-style: none; margin:0; padding: 0}
.list-inline>li {display: inline-block}
.list-inline>li:not(:last-child)::after {content: "\00b7"; padding: 0 .5ex}
</style>
<ol class=list-inline><li>'umap'</li><li>'pca'</li></ol>



### 7.4 Using Seurat Functions on GEDI-Integrated Data

Now that GEDI results are in Seurat format, we can use all standard Seurat visualization and analysis functions.

**Comparing with unintegrated results:**

Recall that the unintegrated UMAP (section 7.1) showed cells clustering by technical factors (Method and orig.ident). After GEDI integration, we expect to see:
- **Reduced technical clustering**: Cells from different methods/batches should intermix
- **Biological structure preserved**: True cell type patterns should emerge

Let's visualize the GEDI-integrated data colored by the same technical factors:"


```R
# Visualize GEDI-integrated data by sequencing method
DimPlot(pbmcsca_with_gedi, reduction = "umap", group.by = "Method")

# Visualize by experimental batch
DimPlot(pbmcsca_with_gedi, reduction = "umap", group.by = "orig.ident")

# If cell type annotations are available
if ("CellType" %in% colnames(pbmcsca_with_gedi@meta.data)) {
    DimPlot(pbmcsca_with_gedi, reduction = "umap", group.by = "CellType")
}
```


    
![png](output_44_0.png)
    



    
![png](output_44_1.png)
    



    
![png](output_44_2.png)
    


**Assessing integration quality:**

Compare the GEDI-integrated UMAPs above with the unintegrated UMAPs from section 7.1:

1. **Method mixing**: Different sequencing platforms should now intermix rather than forming separate clusters
2. **Batch mixing**: pbmc1 and pbmc2 cells should be distributed based on biology, not batch identity
3. **Biological structure**: Distinct cell populations should emerge based on gene expression patterns

Good integration removes technical variation while preserving true biological differences.

---

## Summary

This notebook demonstrated GEDI's capabilities for single-cell data integration:

### Core GEDI Concepts

1. **Z×D×B Factorization**: 
   - Z (genes × K): Shared metagenes across all samples
   - D (K × K): Metagene importance weights
   - B (K × cells): Sample-specific embeddings for batch correction

2. **ZDB Projection**: Batch-corrected gene expression computed as Z × D × B

3. **Memory Efficiency**: GEDI stores only model parameters (Z, D, B), not full expression matrices

4. **Lazy Computation**: Embeddings (UMAP, PCA) and projections (ZDB, DB) computed on-demand and cached

### Two Workflows Demonstrated

**Workflow 1: Direct Matrix Analysis**
- Load sparse matrix directly
- Feature selection with splikit
- Train GEDI model
- Visualize with GEDI's built-in plotting

**Workflow 2: Seurat Interoperability**
- Start with Seurat object
- Visualize unintegrated data (batch effects present)
- Convert to GEDI via `seurat_to_gedi()`
- Train GEDI model
- Convert back to Seurat via `gedi_to_seurat()`
- Use standard Seurat functions on integrated data

### Key Advantages

- **Multi-sample integration**: Automatic batch correction across many samples/methods
- **Interpretable metagenes**: Z matrix reveals gene programs driving variation
- **Flexible integration**: Works standalone or within Seurat ecosystem
- **Scalability**: Efficient C++ backend handles large datasets


```R

```

<img width="1440" height="960" alt="output_44_0" src="https://github.com/user-attachments/assets/852e0ff1-5c05-48b2-82ed-246a4e0c17f8" />
<img width="1440" height="960" alt="output_44_1" src="https://github.com/user-attachments/assets/85deb68d-4487-403a-8ba6-37d41d75df92" />
<img width="1440" height="960" alt="output_44_2" src="https://github.com/user-attachments/assets/c235c682-42af-472a-9748-13d9450ec272" />
