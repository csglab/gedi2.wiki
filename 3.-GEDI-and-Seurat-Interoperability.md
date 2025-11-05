This page demonstrates how GEDI integrates seamlessly with the Seurat ecosystem. Users can:

1. **Import Seurat objects into GEDI** for batch correction and integration
2. **Export GEDI results back to Seurat** for downstream analysis
3. **Combine both frameworks** in a single workflow

We demonstrate this using the IFNB dataset, which contains immune cells under two conditions (CTRL and STIM). The workflow shows how to move data between GEDI and Seurat while preserving metadata, embeddings, and cell annotations.

## Loading Required Libraries


```R
suppressPackageStartupMessages({

    library(Seurat)
    library(SeuratData)
    library(patchwork)
    library(gedi) 
})

set.seed(42)
```

## 1. Preparing a Seurat Object

### Loading the IFNB Dataset

The IFNB dataset contains 13,999 immune cells split into two conditions:
- **CTRL**: Control unstimulated cells
- **STIM**: Interferon-β stimulated cells

Seurat v5 stores different conditions as separate layers within an assay. This structure allows efficient handling of multi-sample datasets.


```R
# Load dataset
ifnb <- LoadData("ifnb")

# Split the RNA measurements into two layers: one for control cells, one for stimulated cells
ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$stim)
ifnb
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
    An object of class Seurat 
    14053 features across 13999 samples within 1 assay 
    Active assay: RNA (14053 features, 0 variable features)
     4 layers present: counts.CTRL, counts.STIM, data.CTRL, data.STIM

```
### Standard Seurat Preprocessing

Before converting to GEDI, we run standard Seurat preprocessing:
- **Normalization**: Log-normalize count data
- **Variable features**: Identify highly variable genes

GEDI's `seurat_to_gedi()` function will use these variable features by default.


```R
# Run standard analysis workflow
ifnb <- NormalizeData(ifnb)
ifnb <- FindVariableFeatures(ifnb)
```
```
    Normalizing layer: counts.CTRL
    Normalizing layer: counts.STIM
    Finding variable features for layer counts.CTRL
    Finding variable features for layer counts.STIM
    
```

## 2. Converting Seurat to GEDI

### The `seurat_to_gedi()` Function

This function extracts data from a Seurat object and creates a GEDI model:

**Key parameters:**
- **seurat_object**: The Seurat object to convert
- **assay**: Which assay to use (default: "RNA")
- **slot**: Which data slot to extract ("counts", "data", or "scale.data")
- **sample_column**: Metadata column defining sample identity (here: "stim")
- **K**: Number of latent factors/metagenes
- **mode**: "Bsphere" constrains B matrices to unit sphere for stable integration
- **oi_shrinkage**: Regularization for sample-specific offsets

**What gets extracted:**
- Count matrix (genes × cells)
- Sample labels from metadata
- Highly variable features (automatically subsets to 2000 genes)
- Cell and gene names preserved

**GEDI-specific integration features:**
- Each sample gets its own B matrix (here: CTRL and STIM)
- Shared Z matrix learns common gene programs across conditions
- D matrix weights each metagene's contribution


```R
# Convert Seurat object to GEDI model
gedi_model <- seurat_to_gedi(
    seurat_object = ifnb,
    assay = "RNA",
    slot = "counts",
    sample_column = "stim",
    K = 40,
    oi_shrinkage = 0.001,
    mode = "Bsphere",
    num_threads = 12,
    verbose = 1
)

# Train GEDI model
gedi_model$train(50)
```

```
    Detected 2 split layers: counts.CTRL, counts.STIM
    Joining layers with do.call(cbind)...
    Subsetting to 2000 highly variable features
    Creating GEDI object from Seurat data...
      Genes: 2000
      Cells: 13999
      Samples: 2
    [GEDI] Setting up GEDI model...
    [GEDI] Initial sigma2 = 21.533694
    [GEDI] Preparing target matrices (C++ will compute Yi)...
    [GEDI] M fingerprint computed
    Computing Yi from raw data in C++...
    Yi computation complete.
    [GEDI] Setup complete.
    GEDI object created successfully!

    GEDI Optimization (50 iterations)
    |==================================================| 100%
    [GEDI] Training complete.
    
```

### Visualizing GEDI Results

GEDI provides built-in visualization through `plot_embedding()`. The UMAP is computed from the batch-corrected ZDB projection, which combines:
- **Z**: Shared metagenes across samples
- **D**: Scaling factors
- **B**: Sample-specific cell coordinates

Coloring by sample shows whether GEDI successfully integrated the two conditions.


```R
gedi::plot_embedding(model = gedi_model, embedding = "umap", color_by = "Sample")
```

    [CACHED] Using cached UMAP

<img width="600" height="600" alt="output_10_1" src="https://github.com/user-attachments/assets/57a5a4c5-edd9-427b-8a84-cff183f7d9ca" />

    

## 3. Converting GEDI Results to Seurat
### The `gedi_to_seurat()` Function

This function exports GEDI results into a Seurat object for downstream analysis.

**What gets created:**

1. **Multiple assays**:
   - `gedi`: Original count data (or back-transformed imputed values)
   - `imputed`: GEDI's imputed expression matrix (Y)
   - `ZDB`: Batch-corrected gene expression (Z × D × B)
   - `DB`: Cell coordinates in metagene space (K × cells)

2. **Dimensionality reductions**:
   - `umap`: GEDI's UMAP embedding
   - `pca`: GEDI's PCA coordinates

3. **Metadata**:
   - Sample labels preserved
   - Original Seurat metadata retained

**Why this is useful:**
- Use Seurat's clustering functions on GEDI-integrated data
- Apply Seurat's marker detection tools
- Leverage Seurat's visualization functions (DimPlot, FeaturePlot, etc.)
- Integrate GEDI results into existing Seurat-based pipelines


```R
# Convert GEDI model to Seurat object
ifnb_gedi <- gedi::gedi_to_seurat(model = gedi_model, project = "gedi", assay = "gedi")
```

```
    Converting GEDI model to Seurat object...
    No original counts provided, using back-transformed imputed values...
    Computing imputed Y (2 samples)
    |==================================================| 100%
    [DONE] Imputed Y computed: 2000 genes x 13999 cells
      logScale = TRUE, rowCentre = TRUE
      Creating Seurat object...
      Adding imputed assay...
    [CACHED] Using cached Imputed Y
      Adding projection assays...
    Computing ZDB projection...
    [DONE] ZDB projection computed: 2000 genes x 13999 cells
    Computing DB projection...
    [DONE] DB projection computed: 40 factors x 13999 cells
      Adding UMAP embedding...
    [CACHED] Using cached UMAP
      Adding PCA embedding...
    [CACHED] Using cached PCA
    Seurat object created successfully!
      Assays: gedi, imputed, ZDB, DB
      Reductions: umap, pca
```    

### Examining the Converted Seurat Object

The resulting object is a standard Seurat object with multiple assays and reductions.


```R
# Verify it's a Seurat object
class(ifnb_gedi)

# Check available assays
names(ifnb_gedi@assays)
```

```
'Seurat'
'gedi''imputed''ZDB''DB'
```



## 4. Using Seurat Functions on GEDI-Integrated Data

### Standard Seurat Visualization

Once GEDI results are in Seurat format, you can use all standard Seurat functions. Here we use `DimPlot()` to visualize:
1. Cells colored by sample (CTRL vs STIM)
2. Cells colored by original Seurat cell type annotations

This demonstrates that GEDI integration preserves biological cell type structure while correcting batch effects.


```R
DimPlot(ifnb_gedi, reduction = "umap", group.by = "Sample")
DimPlot(ifnb_gedi, reduction = "umap", group.by = "seurat_annotations")
```


 
<img width="400" height="400" alt="output_17_0" src="https://github.com/user-attachments/assets/59e24907-04a5-4098-b699-9db70b2e57b4" />
<img width="400" height="400" alt="output_17_1" src="https://github.com/user-attachments/assets/b351d9bd-baa6-4863-a142-e06030966609" />

    


## 5. Optional: Standard Seurat Integration Workflow

### Running Seurat's Built-in Integration

For users familiar with Seurat's integration methods, this section shows a standard Seurat CCA integration workflow. This is **not a comparison**, but rather demonstrates that:

1. GEDI can fit into existing Seurat-based pipelines
2. Users can choose between GEDI integration or Seurat integration based on their needs
3. Both produce Seurat objects compatible with downstream analysis

### Standard Seurat Processing


```R
# Continue with running standard analysis workflow
ifnb <- ScaleData(ifnb)
ifnb <- RunPCA(ifnb)

# Clustering on unintegrated data
ifnb <- FindNeighbors(ifnb, dims = 1:30, reduction = "pca")
ifnb <- FindClusters(ifnb, resolution = 2, cluster.name = "unintegrated_clusters")

# UMAP on unintegrated data
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
DimPlot(ifnb, reduction = "umap.unintegrated", group.by = c("stim", "seurat_clusters"))
```

```

    Normalizing layer: counts.CTRL
    Normalizing layer: counts.STIM    
    Finding variable features for layer counts.CTRL    
    Finding variable features for layer counts.STIM   
    Centering and scaling data matrix  
    PC_ 1 
    Positive:  TYROBP, C15orf48, FCER1G, CST3, SOD2, ANXA5, FTL, TYMP, TIMP1, CD63 
    	   LGALS1, CTSB, S100A4, LGALS3, KYNU, PSAP, FCN1, NPC2, ANXA2, S100A11 
    	   IGSF6, LYZ, SPI1, APOBEC3A, CD68, CTSL, SDCBP, NINJ1, HLA-DRA, CCL2 
    Negative:  NPM1, CCR7, GIMAP7, LTB, CD7, SELL, CD2, TMSB4X, TRAT1, IL7R 
    	   IL32, RHOH, ITM2A, RGCC, LEF1, CD3G, ALOX5AP, CREM, NHP2, PASK 
    	   MYC, SNHG8, TSC22D3, GPR171, BIRC3, NOP58, RARRES3, CD27, SRM, CD8B 
    PC_ 2 
    Positive:  ISG15, ISG20, IFIT3, IFIT1, LY6E, TNFSF10, IFIT2, MX1, IFI6, RSAD2 
    	   CXCL10, OAS1, CXCL11, IFITM3, MT2A, OASL, TNFSF13B, IDO1, IL1RN, APOBEC3A 
    	   GBP1, CCL8, HERC5, FAM26F, GBP4, HES4, WARS, VAMP5, DEFB1, XAF1 
    Negative:  IL8, CLEC5A, CD14, VCAN, S100A8, IER3, MARCKSL1, IL1B, PID1, CD9 
    	   GPX1, PHLDA1, INSIG1, PLAUR, PPIF, THBS1, OSM, SLC7A11, GAPDH, CTB-61M7.2 
    	   LIMS1, S100A9, GAPT, CXCL3, ACTB, C19orf59, CEBPB, OLR1, MGST1, FTH1 
    PC_ 3 
    Positive:  HLA-DQA1, CD83, HLA-DQB1, CD74, HLA-DPA1, HLA-DRA, HLA-DRB1, HLA-DPB1, SYNGR2, IRF8 
    	   CD79A, MIR155HG, HERPUD1, REL, HLA-DMA, MS4A1, HSP90AB1, FABP5, TVP23A, ID3 
    	   CCL22, EBI3, TSPAN13, PMAIP1, TCF4, PRMT1, NME1, HSPE1, HSPD1, CD70 
    Negative:  ANXA1, GIMAP7, TMSB4X, CD7, CD2, RARRES3, MT2A, IL32, GNLY, PRF1 
    	   NKG7, CCL5, TRAT1, RGCC, S100A9, KLRD1, CCL2, GZMH, GZMA, CD3G 
    	   S100A8, CTSW, CCL7, ITM2A, HPSE, FGFBP2, CTSL, GPR171, CCL8, OASL 
    PC_ 4 
    Positive:  NKG7, GZMB, GNLY, CST7, CCL5, PRF1, CLIC3, KLRD1, GZMH, GZMA 
    	   APOBEC3G, CTSW, FGFBP2, KLRC1, FASLG, C1orf21, HOPX, CXCR3, SH2D1B, LINC00996 
    	   TNFRSF18, SPON2, RARRES3, GCHFR, SH2D2A, IGFBP7, ID2, C12orf75, XCL2, RAMP1 
    Negative:  CCR7, LTB, SELL, LEF1, IL7R, ADTRP, TRAT1, PASK, MYC, NPM1 
    	   SOCS3, TSC22D3, TSHZ2, HSP90AB1, SNHG8, GIMAP7, PIM2, HSPD1, CD3G, TXNIP 
    	   RHOH, GBP1, C12orf57, CA6, PNRC1, CMSS1, CD27, SESN3, NHP2, BIRC3 
    PC_ 5 
    Positive:  VMO1, FCGR3A, MS4A4A, CXCL16, MS4A7, PPM1N, HN1, LST1, SMPDL3A, ATP1B3 
    	   CASP5, CDKN1C, CH25H, AIF1, PLAC8, SERPINA1, LRRC25, CD86, HCAR3, GBP5 
    	   TMSB4X, RP11-290F20.3, RGS19, VNN2, ADA, LILRA5, STXBP2, C3AR1, PILRA, FCGR3B 
    Negative:  CCL2, CCL7, CCL8, PLA2G7, LMNA, S100A9, SDS, TXN, CSTB, ATP6V1F 
    	   CCR1, EMP1, CAPG, CCR5, TPM4, IDO1, MGST1, HPSE, CTSB, LILRB4 
    	   RSAD2, HSPA1A, VIM, CCNA1, CTSL, GCLM, PDE4DIP, SGTB, SLC7A11, FABP5 
    
    Computing nearest neighbor graph  
    Computing SNN
    Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck    
    Number of nodes: 13999
    Number of edges: 555146  
    Running Louvain algorithm...
    Maximum modularity in 10 random starts: 0.8153
    Number of communities: 26
    Elapsed time: 1 seconds
    08:04:43 UMAP embedding parameters a = 0.9922 b = 1.112   
    08:04:43 Read 13999 rows and found 30 numeric columns    
    08:04:43 Using Annoy for neighbor search, n_neighbors = 30 
    08:04:43 Building Annoy index with metric = cosine, n_trees = 50
    0%   10   20   30   40   50   60   70   80   90   100%
    [----|----|----|----|----|----|----|----|----|----|
    ***************************************************
    08:04:44 Writing NN index file to temp file /tmp/Rtmpa5ESRO/file3285cb7635c5ed
    08:04:44 Searching Annoy index using 1 thread, search_k = 3000    
    08:04:47 Annoy recall = 100%    
    08:04:47 Commencing smooth kNN distance calibration using 1 thread
     with target n_neighbors = 30  
    08:04:48 Initializing from normalized Laplacian + noise (using RSpectra)  
    08:04:48 Commencing optimization for 200 epochs, with 614358 positive edges    
    08:04:48 Using rng type: pcg  
    08:04:53 Optimization finished
```

    
<img width="400" height="400" alt="output_19_3" src="https://github.com/user-attachments/assets/73ecbc31-4b50-46b6-9035-5ca013ce232c" />

    


### Seurat CCA Integration

Apply Seurat's Canonical Correlation Analysis (CCA) integration method.


```R
# Integrate layers using CCA
ifnb <- IntegrateLayers(
    object = ifnb,
    method = CCAIntegration,
    orig.reduction = "pca",
    new.reduction = "integrated.cca",
    verbose = FALSE
)

# Re-join layers after integration
ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])

# Clustering on integrated data
ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:30)
ifnb <- FindClusters(ifnb, resolution = 1)
```
```

    Computing nearest neighbor graph
    Computing SNN
    Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck 
    Number of nodes: 13999
    Number of edges: 589576
    Running Louvain algorithm...
    Maximum modularity in 10 random starts: 0.8455
    Number of communities: 17
    Elapsed time: 1 seconds

```

```R
# UMAP on integrated data
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "integrated.cca")
```

```
    08:05:19 UMAP embedding parameters a = 0.9922 b = 1.112
    08:05:19 Read 13999 rows and found 30 numeric columns
    08:05:19 Using Annoy for neighbor search, n_neighbors = 30
    08:05:19 Building Annoy index with metric = cosine, n_trees = 50
    0%   10   20   30   40   50   60   70   80   90   100%
    [----|----|----|----|----|----|----|----|----|----|
    ***************************************************
    08:05:20 Writing NN index file to temp file /tmp/Rtmpa5ESRO/file3285cb3ac821a8
    08:05:20 Searching Annoy index using 1 thread, search_k = 3000
    08:05:23 Annoy recall = 100%
    08:05:23 Commencing smooth kNN distance calibration using 1 thread
     with target n_neighbors = 30
    08:05:24 Initializing from normalized Laplacian + noise (using RSpectra)
    08:05:24 Commencing optimization for 200 epochs, with 629042 positive edges 
    08:05:24 Using rng type: pcg 
    08:05:29 Optimization finished
    
```


```R
# Visualization
DimPlot(ifnb, reduction = "umap", group.by = "stim")
DimPlot(ifnb, reduction = "umap", group.by = "seurat_annotations")
```


<img width="400" height="400" alt="output_23_0" src="https://github.com/user-attachments/assets/20a56465-d5d4-41b1-a6ce-439ae92c259d" />
<img width="400" height="400" alt="output_23_1" src="https://github.com/user-attachments/assets/c5a20d81-697a-417a-8b34-12298e98da1c" />

    


## Summary

This notebook demonstrated GEDI's interoperability with the Seurat ecosystem:

### Key Conversion Functions

1. **`seurat_to_gedi()`**: Import Seurat objects into GEDI
   - Automatically extracts counts, metadata, and variable features
   - Creates sample-specific B matrices based on metadata column
   - Returns a trained GEDI model ready for analysis

2. **`gedi_to_seurat()`**: Export GEDI results to Seurat
   - Creates multiple assays (imputed, ZDB, DB)
   - Preserves GEDI embeddings (UMAP, PCA)
   - Maintains original metadata
   - Returns a standard Seurat object

### Workflow Flexibility

Users can design workflows that leverage strengths of both frameworks:
- **Seurat**: Preprocessing, QC, cell type annotation, marker detection
- **GEDI**: Multi-sample integration, batch correction, interpretable metagenes
- **Both**: Visualization, clustering, differential expression

