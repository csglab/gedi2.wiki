
This tutorial demonstrates how to incorporate **pathway-level prior knowledge** into GEDI models using the **C matrix**. By integrating gene regulatory networks (such as transcription factor-target interactions), GEDI can:

- Learn pathway-specific activities across cells
- Improve biological interpretability of latent factors
- Enable pathway-level analysis and visualization
- Leverage existing biological knowledge to guide model learning

## What is the C Matrix?

The **C matrix** is a **genes × pathways** prior matrix that encodes which genes belong to which biological pathways or regulatory programs. For example:

- Transcription factor (TF) regulons from DoRothEA
- KEGG/Reactome pathway gene sets
- Gene Ontology (GO) term annotations
- Custom pathway definitions

When provided, GEDI learns:
- **A matrix** (pathways × latent factors): How pathways map to metagenes
- **ADB projection** (pathways × cells): Pathway activity scores for each cell

## Tutorial Contents

1. Load single-cell data and pathway priors
2. Create GEDI model with C matrix
3. Train and visualize batch-corrected results
4. Extract and analyze pathway activities (ADB projection)
5. Visualize pathway-level features on UMAP
6. Export to Seurat for downstream analysis

## 1. Setup and Load Required Libraries


```R
# loading the required libraries
suppressPackageStartupMessages({
    library(gedi)
    library(Matrix)
    library(ggplot2)
    library(data.table)
    library(SeuratData)
    library(Seurat)

})

# The Answer to the Great Question Of Life, the Universe and Everything ...
set.seed(42)
```

## 2. Load Single-Cell Data

We'll use the PBMC single-cell atlas dataset, which contains multiple samples sequenced with different technologies.


```R
# Load the PBMC single-cell atlas dataset
pbmcsca <- LoadData("pbmcsca")

# Examine the dataset dimensions
dim(pbmcsca)
class(pbmcsca)
pbmcsca[1:3, 1:3]
```
``` 
    Validating object structure
    Updating object slots
    Ensuring keys are in the proper structure
    Ensuring keys are in the proper structure
    Ensuring feature names don't have underscores or pipes
    Updating slots in RNA 
    Validating object structure for Assay ‘RNA’
    Object representation is consistent with the most current Seurat version

   'Seurat'
    An object of class Seurat 
    3 features across 3 samples within 1 assay 
    Active assay: RNA (3 features, 0 variable features)
    2 layers present: counts, data

```

### Extract Count Matrix

Extract the raw count matrix from the Seurat object:


```R
# Extract count matrix (sparse format)
M <- Seurat::GetAssayData(object = pbmcsca)
class(M)
```
```log
'dgCMatrix'
```




## 3. Load and Prepare Pathway Prior Matrix (C)

### What is DoRothEA?

[DoRothEA](https://saezlab.github.io/dorothea/) is a comprehensive resource of transcription factor (TF) regulons for human and mouse. Each regulon contains:
- A transcription factor (pathway/column)
- Its target genes (rows)
- Confidence levels based on evidence

The **C matrix** we load is a **genes × TFs** matrix where non-zero entries indicate regulatory relationships.

### Load C Matrix


```R
# Load DoRothEA TF regulons (genes × transcription factors)
C_matrix <- readRDS("~/gedi/C_dorothea_tf_human.refined.rds")

# Find common genes between the count matrix and the C matrix
common_genes <- intersect(rownames(C_matrix), rownames(M))
length(common_genes)

# Subset both matrices to common genes
C_matrix <- C_matrix[common_genes, , drop = FALSE]
M <- M[common_genes, , drop = FALSE]

dim(C_matrix)
dim(M)
```
```
1388  100
1388  31021
```


### Remove Singular Columns

**Why this step is important:**

Some pathway columns may be linearly dependent (e.g., identical or perfectly correlated). This creates numerical instability during model training. We use QR decomposition to identify and remove such columns.

**Technical details:**
- QR decomposition factorizes C^T × C
- `QR$rank` tells us how many independent columns exist
- `QR$pivot` provides the ordering from most to least important
- We keep only the independent columns


```R
# Identify and remove linearly dependent columns
QR <- qr(crossprod(C_matrix))  # QR decomposition of C^T × C
C_matrix <- C_matrix[, QR$pivot[seq_len(QR$rank)]]  # Keep only independent columns

dim(C_matrix)
```

```
1388   100
```

## 4. Prepare Sample Labels

GEDI requires sample labels to perform batch correction. We create composite labels combining:
- **Experimental batch** (pbmc1 vs pbmc2)
- **Sequencing method** (10x Chromium, Smart-seq2, etc.)

This allows GEDI to correct for both sources of technical variation.


```R
# Create composite sample labels: batch_method
Sample_vec <- paste0(
    pbmcsca@meta.data[colnames(M), ]$orig.ident,
    "_",
    pbmcsca@meta.data[colnames(M), ]$Method
)

# Check sample distribution
head(table(Sample_vec), 3)
```

```
    Sample_vec
    pbmc1_10x Chromium (v2) A pbmc1_10x Chromium (v2) B   pbmc1_10x Chromium (v3) 
                         3222                      3222                      3222 
```

## 5. Create GEDI Model with C Matrix

### Key Parameters Explained

- **`C = C_matrix`**: Pathway prior matrix (genes × pathways)
  - Enables learning of pathway-level activities
  - Results in A matrix (pathways × K) and ADB projection (pathways × cells)

### What Happens During Model Creation?

1. GEDI performs SVD on C matrix to extract pathway components
2. Initializes A matrix (pathways × K) to zeros
3. Prepares sample-specific B matrices
4. Computes initial variance estimates


```R
# Create GEDI model with pathway priors
model_with_prior <- gedi::CreateGEDIObject(
    Samples = Sample_vec,
    colData = pbmcsca@meta.data,
    M = M,
    C = C_matrix,
    K = 10,
    mode = "Bsphere",
    oi_shrinkage = 0.001,
    num_threads = 14,
    verbose = 1
)
```
```
    [GEDI] Setting up GEDI model...
    [GEDI] C matrix: 100 pathways -> 100 components
    [GEDI] Initial sigma2 = 25.603421
    [GEDI] Preparing target matrices (C++ will compute Yi)...
    [GEDI] M fingerprint computed
    Computing Yi from raw data in C++...
    Yi computation complete.
    [GEDI] Setup complete.

```

## 6. Train the Model

### Training Process

GEDI uses **block coordinate descent** to iteratively optimize:
- **Z**: Shared gene loadings (genes × K)
- **A**: Pathway-to-factor mapping (pathways × K) — *only with C matrix*
- **D**: Factor importance weights (K × K diagonal)
- **B**: Sample-specific cell embeddings (K × cells)
- **σ²**: Model variance

### How Many Iterations?

- **50-100 iterations**: Usually sufficient for small datasets
- **200-500 iterations**: Recommended for large, complex datasets
- **Monitor convergence**: Use `model$tracking` to check parameter changes

We use 300 iterations for thorough convergence.


```R
# Train the model (300 iterations for thorough convergence)
model_with_prior$train(iterations = 300)
```

```
    GEDI Optimization (300 iterations)
    |==================================================| 100%
    [GEDI] Training complete.
```  


## 7. Visualize Batch-Corrected Results

### UMAP Embeddings

GEDI automatically computes UMAP from the **batch-corrected ZDB projection**. We can color cells by:
- **Sample**: Should show good mixing if batch correction worked
- **Method**: Different sequencing technologies should intermix
- **CellType**: Biological cell types should form distinct clusters


```R
# Visualize by sample (should show good mixing)
gedi::plot_embedding(
    model = model_with_prior,
    embedding = "umap",
    color_by = "Sample"
)
```

```
    Computing UMAP embedding...
    Input: PCA coordinates
    Computing PCA coordinates...
    Computing Factorized SVD...
    [DONE] Factorized SVD computed: 1388 genes x 31021 cells x 10 factors
    [DONE] PCA coordinates computed: 31021 cells x 10 PCs
      Parameters: n_neighbors=15, min_dist=0.10, n_components=2
    16:22:35 UMAP embedding parameters a = 1.577 b = 0.8951
    16:22:35 Read 31021 rows and found 10 numeric columns
    16:22:35 Using Annoy for neighbor search, n_neighbors = 15
    16:22:35 Building Annoy index with metric = euclidean, n_trees = 50
    0%   10   20   30   40   50   60   70   80   90   100%
    [----|----|----|----|----|----|----|----|----|----|
    ***************************************************
    16:22:37 Writing NN index file to temp file /tmp/RtmpU3F3QK/fileb8b73d3426cc
    16:22:37 Searching Annoy index using 96 threads, search_k = 1500
    16:22:37 Annoy recall = 100%
    16:22:37 Commencing smooth kNN distance calibration using 96 threads
     with target n_neighbors = 15
    16:22:38 Initializing from normalized Laplacian + noise (using RSpectra)
    16:22:38 Commencing optimization for 200 epochs, with 631134 positive edges
    16:22:38 Using rng type: pcg
    16:22:46 Optimization finished
    [DONE] UMAP embedding computed: 31021 cells x 2 dimensions

```
<img width="500" height="500" alt="output_18_3" src="https://github.com/user-attachments/assets/b4dd1175-3114-4ada-94d6-417279423eaa" />

```R
# Visualize by cell type (biological signal)
gedi::plot_embedding(
    model = model_with_prior,
    embedding = "umap",
    color_by = "CellType"
)
```
```
    [CACHED] Using cached UMAP
```


<img width="500" height="500" alt="output_19_2" src="https://github.com/user-attachments/assets/1fdb6335-59fb-4fe0-a1a7-0fc254df2a11" />

    


## 8. Convert to Seurat Object

### What Gets Exported?

The `gedi_to_seurat()` function creates a Seurat object containing:

**Assays:**
- `RNA`: Back-transformed imputed expression
- `imputed`: GEDI's imputed Y matrix (log-space)
- `ZDB`: Batch-corrected gene expression (Z × D × B)
- `DB`: Cell embeddings in metagene space (K × cells)
- `ADB`: Pathway activities (pathways × cells)


**Reductions:**
- `umap`: GEDI's UMAP coordinates
- `pca`: GEDI's PCA coordinates

**Metadata:**
- All original cell metadata preserved

This allows you to use all standard Seurat functions for downstream analysis!


```R
# Convert GEDI model to Seurat object
model_with_prior_Seurat <- gedi_to_seurat(model = model_with_prior)
```

```
    Converting GEDI model to Seurat object...
      No original counts provided, using back-transformed imputed values...
    [CACHED] Using cached Imputed Y
      Creating Seurat object...
      Adding imputed assay...
    [CACHED] Using cached Imputed Y
      Adding projection assays...
    [CACHED] Using cached ZDB
    [CACHED] Using cached DB
    [CACHED] Using cached ADB
      Adding UMAP embedding...
    [CACHED] Using cached UMAP
      Adding PCA embedding...
    [CACHED] Using cached PCA
    Seurat object created successfully!
      Assays: RNA, imputed, ZDB, DB, ADB
      Reductions: umap, pca
```    



### Visualize Using Seurat Functions

Now we can use standard Seurat plotting functions:


```R
# Use Seurat's DimPlot for visualization
DimPlot(object = model_with_prior_Seurat, reduction = "umap", group.by = "Method")
DimPlot(object = model_with_prior_Seurat, reduction = "umap", group.by = "CellType")
DimPlot(object = model_with_prior_Seurat, reduction = "umap", group.by = "Experiment")
```

<img width="400" height="400" alt="output_24_0" src="https://github.com/user-attachments/assets/27a7e240-a152-4e46-b3d9-d923399c19b3" />
<img width="400" height="400" alt="output_24_1" src="https://github.com/user-attachments/assets/57859f7f-d880-4112-a51e-fd6a05ff7265" />
<img width="400" height="400" alt="output_24_2" src="https://github.com/user-attachments/assets/470cc511-adb1-4fc3-ab09-05493ee51a29" />

    


## 9. Extract Pathway Activities (ADB Projection)

### What is the ADB Projection?

When you provide a C matrix, GEDI learns the **ADB projection**:

**ADB = C.rotation × A × D × B**

Where:
- **C.rotation**: Rotated pathway prior (from SVD of C)
- **A**: Pathway-to-metagene mapping (pathways × K)
- **D**: Metagene importance weights (K × K)
- **B**: Cell embeddings (K × cells)

**Result**: A **pathways × cells** matrix representing the activity of each pathway in each cell.

### How to Interpret ADB Values?

- **Positive values**: Pathway is active/upregulated in that cell
- **Negative values**: Pathway is inactive/downregulated
- **Magnitude**: Strength of pathway activity

### Accessing the ADB Matrix


```R
# Extract pathway activity matrix (pathways × cells)
ADB_matrix <- model_with_prior$projections$ADB

# Examine dimensions
dim(ADB_matrix)

# Row names are pathway/TF names
head(rownames(ADB_matrix))

# Column names are cell IDs
head(colnames(ADB_matrix))
```

```
[CACHED] Using cached ADB
   100   31021
  'AHR' 'AR' 'ARID2' 'ARID3A' 'ARNT' 'BACH1'
  'pbmc1_SM2_Cell_108' 'pbmc1_SM2_Cell_115' 'pbmc1_SM2_Cell_133' 'pbmc1_SM2_Cell_142' 'pbmc1_SM2_Cell_143' 'pbmc1_SM2_Cell_144'
```


## 10. Visualize Pathway-Level Features

### Using `projection = "adb"`

GEDI's `plot_features()` function can now visualize pathway activities instead of gene expression!

**Key difference from gene-level visualization:**
- `projection = "zdb"`: Shows gene expression (default)
- `projection = "adb"`: Shows pathway activity (requires C matrix)

### Example: Visualizing TF Activities

Let's visualize the activity of specific transcription factors across cells:


```R
# Visualize TF activities on UMAP
gedi::plot_features(
    model = model_with_prior,
    projection = "adb",
    embedding = "umap",
    features = c("ABCA1", "ADAMTSL1", "ACTA1")
)
```
```
    [CACHED] Using cached UMAP
    [CACHED] Using cached ADB
```


    
<img width="350" height="350" alt="output_28_1" src="https://github.com/user-attachments/assets/b61dfddc-5a67-4389-8fe0-eb03bbec55b7" />
<img width="350" height="350" alt="output_28_3" src="https://github.com/user-attachments/assets/54cfe4ff-ba8a-4b4a-a127-1c0d4573fa0a" />
<img width="350" height="350" alt="output_28_4" src="https://github.com/user-attachments/assets/9206dd69-d140-4b6a-bbc5-da54283531f2" />



### Interpreting Pathway Visualizations

Each facet shows:
- **High activity (red)**: Cells where this TF's regulatory program is active
- **Low activity (blue)**: Cells where this TF's program is inactive
- **Patterns**: Cell type-specific or state-specific pathway activities

**Biological insights:**
- TF activities should correspond to known cell type markers
- Example: Lymphoid TFs active in T/B cells, myeloid TFs in monocytes
- Can identify novel regulatory programs or cell states

## Summary

### What We Learned

1. **C Matrix Integration**: How to provide pathway priors to GEDI
2. **Model Training**: Creating and training GEDI with pathway knowledge
3. **Batch Correction**: Visualizing integrated, batch-corrected results
4. **ADB Projection**: Extracting and interpreting pathway activities
5. **Pathway Visualization**: Using `projection = "adb"` for pathway-level features
6. **Seurat Export**: Converting results for downstream analysis

### Key Advantages of Using C Matrix

**Biological Interpretability**: Latent factors linked to known pathways
**Pathway-Level Analysis**: Direct interrogation of regulatory programs
**Improved Learning**: Prior knowledge guides model toward biologically meaningful patterns
**Cell Type Identification**: TF activities can reveal cell identities
**Mechanistic Insights**: Understand which pathways drive cell states

### Next Steps

- **Differential pathway analysis**: Compare pathway activities between conditions
- **Pathway enrichment**: Identify which pathways vary most across cell types
- **Custom C matrices**: Use your own pathway definitions (KEGG, GO, etc.)
- **Multi-modal integration**: Combine with H matrix for condition-specific effects


```R

```
