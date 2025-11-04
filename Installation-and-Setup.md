Here, we provide comprehensive instructions for installing GEDI (Gene Expression Decomposition and Integration) v2 and verifying that the installation is functioning correctly. GEDI is a high-performance, memory-efficient R package designed for integrating and analyzing single-cell RNA sequencing data through interpretable latent embeddings.

## Table of Contents

1. [System Requirements](#1-system-requirements)
2. [Installing GEDI](#2-installing-gedi)
3. [Installing Dependencies](#3-installing-dependencies)
4. [Verifying Installation](#4-verifying-installation)
5. [Troubleshooting Common Issues](#5-troubleshooting-common-issues)
   - [OpenMP Support on macOS](#51-openmp-support-on-macos)
   - [HDF5 Library on Linux and HPC Systems](#52-hdf5-library-on-linux-and-hpc-systems)
   - [Eigen Library Issues](#53-eigen-library-issues)
6. [Verifying Successful Installation After Troubleshooting](#6-verifying-successful-installation-after-troubleshooting)

## 1. System Requirements

Before installing GEDI, ensure that your system meets the following requirements. GEDI relies on compiled C++ code for performance-critical computations, which necessitates specific software dependencies.

### Required Software

- **R version**: 4.0.0 or higher
- **C++ compiler**: A compiler with C++14 support (e.g., GCC 5.0+, Clang 3.4+, or MSVC 2015+)
- **Eigen library**: Version 3.3.0 or higher (a C++ template library for linear algebra)

### Optional Software (Recommended)

- **OpenMP**: For parallel processing support, which significantly accelerates computations on multi-core systems
- **HDF5**: For efficient saving and loading of large GEDI model objects

### Platform Notes

GEDI has been tested on the following platforms:

- **Linux**: Ubuntu 18.04+, CentOS 7+, Debian 9+, and other modern distributions
- **macOS**: macOS 10.13 (High Sierra) and later, including Apple Silicon (M1/M2) systems
- **Windows**: Windows 10+ with Rtools installed

High-performance computing (HPC) environments such as those managed by Compute Canada, SLURM clusters, and other academic computing facilities are fully supported.

## 2. Installing GEDI

GEDI is currently distributed through GitHub. The package can be installed directly from the source repository using the `devtools` package, which handles dependency resolution and compilation automatically.

### Step 1: Install devtools

The `devtools` package provides tools for installing R packages from GitHub and other remote repositories. If you do not already have `devtools` installed, install it from CRAN:


```R
# Install devtools if not already installed
if (!requireNamespace("devtools", quietly = TRUE)) {
    install.packages("devtools")
}
```

### Step 2: Install GEDI from GitHub

Once `devtools` is installed, you can install GEDI directly from the GitHub repository. This will download the source code, compile the C++ components, and install all R dependencies automatically.


```R
# Install GEDI from GitHub
devtools::install_github("Arshammik/gedi")
```

The installation process may take several minutes, depending on your system's performance and whether dependencies need to be compiled. During installation, you will see output indicating the compilation of C++ source files. This is normal and expected.

**Note on compilation messages**: You may see compiler warnings during the build process. These are typically harmless unless the installation fails with an error. If you encounter errors, consult the troubleshooting section below.

## 3. Installing Dependencies

GEDI depends on several R packages for core functionality and optional features. The `devtools::install_github()` function will attempt to install required dependencies automatically. However, you may wish to install certain packages manually, particularly optional dependencies that enable additional functionality.

### Required R Packages

The following packages are required for GEDI to function and will be installed automatically if not already present:

- **Rcpp** (>= 1.0.0): Interface between R and C++
- **R6** (>= 2.5.0): R6 class system for object-oriented programming
- **Matrix** (>= 1.3.0): Sparse and dense matrix operations

### Optional R Packages

The following packages are recommended but not required. They enable additional features such as integration with the Seurat ecosystem, UMAP visualization, and efficient model persistence.

#### For Seurat Integration

If you work with Seurat objects, install the Seurat package to enable seamless conversion between Seurat and GEDI formats:


```R
# Install Seurat for integration with Seurat workflows
if (!requireNamespace("Seurat", quietly = TRUE)) {
    install.packages("Seurat")
}
```

#### For UMAP Visualization

UMAP (Uniform Manifold Approximation and Projection) is a popular dimensionality reduction technique for visualizing high-dimensional single-cell data. Install the `uwot` package to enable UMAP embeddings:


```R
# Install uwot for UMAP embeddings
if (!requireNamespace("uwot", quietly = TRUE)) {
    install.packages("uwot")
}
```

#### For HDF5 File Support

The `hdf5r` package enables saving and loading GEDI models to HDF5 format, which is efficient for large datasets. Install `hdf5r` if you plan to persist trained models:


```R
# Install hdf5r for HDF5 file I/O
if (!requireNamespace("hdf5r", quietly = TRUE)) {
    install.packages("hdf5r")
}
```

>[!Note]: Installation of `hdf5r` requires the HDF5 C library to be available on your system. If you encounter errors during `hdf5r` installation, see Section 5.2 for platform-specific solutions.

### System-Level Dependencies

In addition to R packages, GEDI requires certain system-level libraries. These must be installed using your operating system's package manager.

#### Eigen Library

Eigen is a C++ template library for linear algebra operations. Most systems require manual installation of Eigen development headers.

**macOS (using Homebrew):**

```bash
brew install eigen
```

**Ubuntu/Debian:**

```bash
sudo apt-get update
sudo apt-get install libeigen3-dev
```

**CentOS/RHEL/Fedora:**

```bash
sudo yum install eigen3-devel
```

**Arch Linux:**

```bash
sudo pacman -S eigen
```

#### HDF5 Library

If you installed the `hdf5r` R package above, you will need the HDF5 C library. Installation instructions are provided in Section 5.2.

## 4. Verifying Installation

After installing GEDI, it is important to verify that all components are functioning correctly. This section walks through a minimal test case that exercises the core functionality of the package.

### Step 1: Load the GEDI Package

Load GEDI into your R session. If the package loads without error, the installation was successful at a basic level.


```R
# Load GEDI package
library(gedi)
```

    
    =======================================================================================================
      Welcome to GEDI v2.2.4 - Developed by the Computational and Statistical Genomics Laboratory
      at McGill University, Montreal. Distributed under the MIT License.
      For documentation and examples, see the package vignette.
    -------------------------------------------------------------------------------------------------------
      Bienvenue dans GEDI v2.2.4 - Developpe par le Laboratoire de genomique computationnelle
      et statistique de l'Universite McGill, a Montreal. Distribue sous licence MIT.
      Pour la documentation et des exemples, consultez la vignette du package.
    =======================================================================================================
    
    


If you see any error messages at this stage, the package may not have been installed correctly. Common issues include missing system dependencies or compilation errors. Consult Section 5 for troubleshooting guidance.

### Step 2: Generate Synthetic Count Data

We begin by creating a small count matrix to serve as test input. The matrix contains 100 genes and 100 cells, with counts drawn from a [Poisson distribution](https://en.wikipedia.org/wiki/Poisson_distribution) with λ = 0.1 to simulate typical single-cell RNA-seq data sparsity patterns.

GEDI accepts count matrices in either dense or sparse format. For single-cell data, sparse matrices are strongly recommended because they use significantly less memory. Real single-cell datasets often contain 70-90% zero values, making sparse representation highly efficient. We will create a sparse matrix using the [Matrix package](https://cran.r-project.org/web/packages/Matrix/index.html), which is required by GEDI. 

In this example, we will create cell barcodes that follow the [10X Genomics format](https://www.10xgenomics.com/support/software/cell-ranger/latest/getting-started/cr-what-is-feature-bc), which is the standard format used in many single-cell RNA-seq experiments. Each barcode consists of a 16-nucleotide sequence followed by a sample identifier (e.g., A01, B01). This format is commonly seen in real datasets where multiple samples are sequenced together and then computationally demultiplexed.


```R
# Load the Matrix package for sparse matrix support
library(Matrix)

# Set random seed for reproducibility
set.seed(42)

number_of_cells <- 10000
number_of_genes <- 100
# Generate synthetic count data as a regular matrix first
test_counts_dense <- matrix(rpois(number_of_cells * number_of_genes, lambda = 0.1), 
                            nrow = number_of_genes, 
                            ncol = number_of_cells)

# Convert to sparse matrix format (dgCMatrix)
# This is the recommended format for single-cell data in GEDI
test_counts <- as(test_counts_dense, "sparseMatrix")

# Function to generate one random barcode
make_barcode <- function(n = 16) {
  paste0(sample(c("A", "T", "C", "G"), n, replace = TRUE), collapse = "")
}

# Number of barcodes you want
n_barcodes <- ncol(test_counts_dense)

# Generate sample flags (A01, B01, C01, ...)
flags <- sprintf("%s%02d", LETTERS[1:6], 1)

# Combine barcode + flag
barcodes <- paste0(sapply(1:n_barcodes, function(x) make_barcode()), "-", sample(flags, n_barcodes, replace = TRUE))
                          
# Assign gene and cell names
rownames(test_counts) <- paste0("Gene", 1:number_of_genes)
colnames(test_counts) <- barcodes

# Display matrix information
cat("Count matrix class:", class(test_counts), "\n")
cat("Count matrix dimensions (genes x cells):", dim(test_counts), "\n")
cat("Sparsity:", round(100 * (1 - nnzero(test_counts) / length(test_counts)), 1), "% zeros\n\n")

# Display a subset of the matrix
cat("First 5 genes and 5 cells:\n")
print(test_counts[1:5, 1:5])
```

    Count matrix class: dgCMatrix 
    Count matrix dimensions (genes x cells): 100 10000 
    Sparsity: 90.5 % zeros
    
    First 5 genes and 5 cells:
    5 x 5 sparse Matrix of class "dgCMatrix"
          ACCCCCATTCTCGCAC-A01 GGCTTTTCCTGTGACG-E01 AGTTGGCATGTCTTAC-F01
    Gene1                    1                    .                    .
    Gene2                    1                    .                    .
    Gene3                    .                    .                    .
    Gene4                    .                    .                    .
    Gene5                    .                    1                    .
          ATACCGCGCAGTGGAT-E01 GTCTAAGTAATCGAGC-E01
    Gene1                    .                    .
    Gene2                    .                    .
    Gene3                    .                    .
    Gene4                    .                    .
    Gene5                    .                    .


The resulting matrix has genes in rows and cells in columns, following standard single-cell data conventions. The sparse matrix format (dgCMatrix) stores only non-zero values, which dramatically reduces memory usage for large datasets.

### Step 3: Extract Sample Information from Cell Barcodes

In real single-cell experiments, cells from multiple samples are often pooled and sequenced together. Each cell barcode contains a sample identifier that indicates which sample the cell originated from. We need to extract this sample information to properly organize our data for GEDI.

The cell barcodes follow the format: `NNNNNNNNNNNNNNNN-XNN` where:
- The first 16 characters are random nucleotides (the unique cell barcode)
- After the hyphen is the sample identifier (e.g., A01, B01, C01)

We extract the sample identifiers using a regular expression that captures everything after the first 17 characters (16 nucleotides + hyphen):


```R
# Extract sample identifiers from cell barcodes
Sample_vec <- sub("^.{17}(.*$)", "\\1", colnames(test_counts))

# Display the distribution of cells across samples
cat("Distribution of cells across samples:\n")
print(table(Sample_vec))
```

    Distribution of cells across samples:
    Sample_vec
     A01  B01  C01  D01  E01  F01 
    1675 1656 1673 1677 1626 1693 


The resulting `Sample_vec` is a character vector where each element corresponds to one cell and indicates which sample that cell belongs to. The `table()` function shows that our 100 cells are distributed across 6 samples, with approximately 16-17 cells per sample. This distribution is typical of multiplexed single-cell experiments.

### Step 4: Create GEDI Model Object

We initialize a GEDI model using the `CreateGEDIObject` function. This function has flexible input options, but the essential arguments are:

- **Samples**: A character vector (like our `Sample_vec`) or a named list that assigns each cell to a sample. When using a character vector, each element indicates the sample identity for the corresponding cell. GEDI will automatically organize cells by sample.
- **M**: Either a single sparse/dense matrix for one or more samples, or a named list of matrices for multiple samples when they have different genes. Since all our cells are in one matrix with the same gene set, we pass the matrix directly.
- **K**: The number of latent factors (metagenes) to learn. This parameter controls the dimensionality of the learned embedding.

We also set `verbose = 1` to display progress information during model creation and training.

**Note on Samples parameter**: When you have cell barcodes with sample identifiers embedded (as is common with 10X Genomics data), extract the sample IDs into a vector and pass it directly to the `Samples` argument. GEDI will handle the organization automatically.


```R
# Create GEDI model with sparse matrix input and sample vector
test_model <- CreateGEDIObject(
    Samples = Sample_vec,
    M = test_counts,
    K = 5,
    verbose = 1,
    num_threads = 12)
```

    [GEDI] Setting up GEDI model...
    [GEDI] Initial sigma2 = 6.049805
    [GEDI] Preparing target matrices (C++ will compute Yi)...
    [GEDI] M fingerprint computed
    Computing Yi from raw data in C++...
    Yi computation complete.
    [GEDI] Setup complete.
    


The `CreateGEDIObject` function initializes the internal C++ state and allocates memory for model parameters. At this stage, parameters are not yet learned; the model simply prepares the data structures required for training.

### Step 5: Train the Model

The `train` method performs two operations sequentially:

1. **Initialization**: Latent variables are initialized using randomized singular value decomposition (SVD)
2. **Optimization**: Model parameters are refined through block coordinate descent

For this verification test, we run only 5 iterations to confirm basic functionality. In practice, you would typically use 50-100 iterations for real datasets.


```R
# Train the model
test_model$train(iterations = 5)

cat("\nModel training completed.\n")
```

    GEDI Optimization (5 iterations)
    |==================================================| 100%
    [GEDI] Training complete.

    Model training completed.


During training, GEDI will display progress information including the current iteration and the loss function value. The loss should generally decrease over iterations, indicating that the model is learning to represent the data.

### Step 6: Inspect Results

The primary output of a trained GEDI model is the metagene matrix **Z**, accessible via `test_model$Z`. This matrix contains the learned latent factors that capture gene-gene covariation patterns across the dataset.

The dimensions of **Z** should equal:
- **Rows**: Number of genes (100 in our test case)
- **Columns**: Number of latent factors K (3 in our test case)


```R
# Check dimensions of metagene matrix Z
cat("Dimensions of metagene matrix Z (genes x latent factors):\n")
print(dim(test_model$Z))

# Display a subset of Z
cat("\nFirst 5 genes across 3 latent factors:\n")
print(test_model$Z[1:5, ])
```

    Dimensions of metagene matrix Z (genes x latent factors):
    [1] 100   5
    
    First 5 genes across 3 latent factors:
             [,1]       [,2]      [,3]       [,4]      [,5]
    [1,] 12.51138  5.6740930 -5.578867  0.1621329 1.1382846
    [2,] 18.02435 -0.7304541 -4.221871  0.1410372 0.1525910
    [3,] 18.18854 -0.1438628 -2.395394  1.0729704 2.2009641
    [4,] 18.26848 -0.9055249 -4.010276  0.2319414 0.4663539
    [5,] 22.20468 -2.2014673 -1.533471 -4.5503333 0.9178716


**Expected output**: The dimensions should be `[1] 100   3`, confirming that GEDI has learned 3 latent factors across 100 genes.

### Step 7: Verify Additional Model Components

Beyond the metagene matrix **Z**, GEDI learns several other parameters that can be accessed through the model object:

- **B**: Cell embeddings (K × number of cells). This matrix contains the coordinates of each cell in the latent space.
- **D**: Diagonal scaling matrix (K × K). This matrix scales the importance of each latent factor.
- **o**: Global gene offsets (gene-specific intercepts).
- **oi**: Sample-specific gene offsets.

We can verify that these components have been learned correctly by checking their dimensions:


```R
# Access all model parameters
params <- test_model$params

# Display parameter dimensions
cat("Model parameter dimensions:\n")
cat("  Z (metagenes):", dim(params$Z), "\n")
cat("  B (first sample cell embeddings):", dim(params$B[[1]]), "\n")
cat("  o (global offsets):", length(params$o), "\n")
cat("  Number of samples:", length(params$B), "\n")
```

    Model parameter dimensions:
      Z (metagenes): 100 5 
      B (first sample cell embeddings): 5 1675 
      o (global offsets): 100 
      Number of samples: 6 


The gene expression overlay plots show how individual genes are expressed across the cell population in the UMAP space. The color intensity indicates the expression level, with brighter colors representing higher expression.

These visualizations help identify:
- **Spatially localized expression**: Genes that are highly expressed in specific regions of the UMAP may mark distinct cell populations
- **Gradients**: Smooth color gradients indicate genes that vary continuously across cell states
- **Marker genes**: Genes with clear on/off patterns can serve as markers for specific cell types

The `ZDB` projection used here represents the integrated, batch-corrected expression learned by GEDI. This is different from the raw counts and provides a denoised view of gene expression patterns.

### Summary of Verification Steps

A successful installation verification should produce:

1. GEDI package loads without errors
2. Test data can be created and formatted correctly with realistic cell barcodes
3. Sample identifiers are extracted from barcodes
4. GEDI model object is created successfully
5. Training completes without errors
6. Metagene matrix Z has dimensions 100 × 3
7. All model parameters are accessible and have correct dimensions

If any of these steps fail, consult the troubleshooting section below.

## 5. Troubleshooting Common Issues

This section addresses platform-specific challenges that may arise during GEDI installation. The most common issues involve missing system dependencies, compiler configuration, and library linking problems.

### 5.1 OpenMP Support on macOS

GEDI uses OpenMP for parallel processing to accelerate computations across multiple CPU cores. However, the default Apple Clang compiler on macOS does not include OpenMP support, which can lead to compilation failures or GEDI running in single-threaded mode.

#### Symptoms

During installation, you may encounter errors such as:

```
clang: error: unsupported option '-fopenmp'
```

or warnings indicating that OpenMP was not found:

```
Warning: OpenMP support not available; GEDI will run in single-threaded mode
```

#### Solution: Install LLVM with OpenMP Support

The recommended approach is to install a complete LLVM toolchain that includes OpenMP libraries using Homebrew.

**Step 1: Install Homebrew** (if not already installed)

Homebrew is a package manager for macOS. If you do not have Homebrew installed, run the following command in Terminal:

```bash
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
```

**Step 2: Install LLVM and OpenMP**

Use Homebrew to install LLVM, which includes a Clang compiler with OpenMP support:

```bash
brew install llvm libomp
```

This installation may take several minutes, as LLVM is a large package.

**Step 3: Configure R to Use LLVM**

R needs to be instructed to use the LLVM compiler instead of the default Apple Clang. This is accomplished by creating or modifying the file `~/.R/Makevars`.

First, create the `.R` directory if it does not exist:

```bash
mkdir -p ~/.R
```

Next, create or edit the file `~/.R/Makevars` using a text editor. Add the following content:

```makefile
# LLVM installation path (verify with: brew --prefix llvm)
LLVM_PATH=/opt/homebrew/opt/llvm

# C++ compiler settings
CXX11=$(LLVM_PATH)/bin/clang++
CXX14=$(LLVM_PATH)/bin/clang++
CXX17=$(LLVM_PATH)/bin/clang++

# Compiler flags
CXX11FLAGS=-O3 -Wall -fPIC
CXX14FLAGS=-O3 -Wall -fPIC
CXX17FLAGS=-O3 -Wall -fPIC

# OpenMP flags
CPPFLAGS=-Xclang -fopenmp
LDFLAGS=-L$(LLVM_PATH)/lib -L/opt/homebrew/opt/libomp/lib -lomp
CXXFLAGS=-I$(LLVM_PATH)/include -I/opt/homebrew/opt/libomp/include
```

**Important**: The paths above assume you are using an Apple Silicon Mac (M1/M2). If you are using an Intel-based Mac, replace `/opt/homebrew` with `/usr/local` throughout the file.

**Step 4: Verify LLVM Path**

Confirm that the LLVM installation path is correct by running:

```bash
brew --prefix llvm
```

Update the `LLVM_PATH` variable in `~/.R/Makevars` if the output differs from `/opt/homebrew/opt/llvm`.

**Step 5: Restart R and Reinstall GEDI**

Close any open R sessions and start a fresh session. Then reinstall GEDI:


```R
# Remove any partial installation
remove.packages("gedi")

# Reinstall from source
devtools::install_github("Arshammik/gedi")
```

During installation, look for messages indicating that OpenMP was detected. If the installation succeeds and you see OpenMP-related compiler flags in the output, GEDI will utilize parallel processing.

#### Alternative: Install Without OpenMP

If OpenMP configuration proves problematic, GEDI can be installed without parallel processing support. Performance will be reduced, but all functionality remains intact. To disable OpenMP, add the following line to `~/.R/Makevars`:

```makefile
SHLIB_OPENMP_CXXFLAGS=
```

Then reinstall GEDI. The package will compile without OpenMP and run in single-threaded mode.

### 5.2 HDF5 Library on Linux and HPC Systems

GEDI requires the HDF5 library for saving and loading model objects via the `hdf5r` R package. On high-performance computing (HPC) systems such as those managed by Compute Canada, national supercomputing centers, and university clusters, HDF5 is typically available as an environment module rather than a system-wide installation.

#### Symptoms

During installation of the `hdf5r` package, you may encounter errors such as:

```
Cannot find HDF5 library
```

or:

```
configuration failed for package 'hdf5r'
```

This occurs because the HDF5 library is not in the system's default search path.

#### Solution for HPC Systems (Compute Canada, SLURM Clusters)

HPC systems use environment modules to manage multiple versions of software. Before installing `hdf5r` or GEDI, you must load the HDF5 module to make the library available.

**Step 1: Load the HDF5 Module**

On Compute Canada and similar systems, load the HDF5 module using the `module load` command:

```bash
module load hdf5
```

The exact module name may vary depending on your system. Common variations include:

```bash
module load hdf5/1.10.6
module load hdf5/1.12.0
module load hdf5-mpi      # For MPI-enabled HDF5
```

To see available HDF5 modules on your system, run:

```bash
module avail hdf5
```

**Step 2: Verify HDF5 Environment Variables**

After loading the module, verify that HDF5 paths are correctly set:

```bash
echo $HDF5_ROOT
echo $HDF5_INCLUDE_DIR
echo $HDF5_LIB_DIR
```

If these variables are set and point to valid directories, the HDF5 module is loaded correctly. If the variables are empty, consult your cluster documentation or contact your system administrator.

**Step 3: Install hdf5r with Explicit Paths**

Launch R and install `hdf5r` with explicit configuration arguments that point to the HDF5 installation:


```R
# Set HDF5 paths from environment variables
Sys.setenv(H5_INCLUDE_DIR = Sys.getenv("HDF5_INCLUDE_DIR"))
Sys.setenv(H5_LIB_DIR = Sys.getenv("HDF5_LIB_DIR"))

# Install hdf5r with HDF5 root path
install.packages("hdf5r", configure.args = paste0("--with-hdf5=", Sys.getenv("HDF5_ROOT")))
```

If `HDF5_ROOT` is not set automatically by the module, you can find the HDF5 installation path manually:

```bash
module show hdf5
```

Look for lines in the output that specify the installation directory (often labeled `ROOTDIR`, `PREFIX`, or similar). Then use that path explicitly in R:


```R
# Install hdf5r with explicit HDF5 path
# Replace /path/to/hdf5 with the actual path from 'module show hdf5'
install.packages("hdf5r", configure.args = "--with-hdf5=/path/to/hdf5")
```

**Step 4: Make Module Loading Persistent**

To avoid manually loading the HDF5 module every time you start an R session, you have two options:

**Option A: Add to Your Shell Profile**

Add the module load command to your shell initialization file (`~/.bashrc` or `~/.bash_profile`). This ensures the module is loaded automatically whenever you log in:

```bash
echo "module load hdf5" >> ~/.bashrc
```

After editing the file, reload your shell configuration:

```bash
source ~/.bashrc
```

**Option B: Create a Project-Specific .Rprofile**

In your project directory, create or edit a file named `.Rprofile`. This file contains R code that runs automatically when R starts in that directory:

```r
# .Rprofile
.First <- function() {
  # Check if on HPC system by testing for HDF5_ROOT variable
  if (Sys.getenv("HDF5_ROOT") == "") {
    message("Loading HDF5 module...")
    system("module load hdf5", intern = FALSE, ignore.stdout = TRUE)
  }
}
```

**Important limitation**: This approach has limited effectiveness because R cannot modify the parent shell environment. The most reliable solution is Option A, which ensures the module is loaded at the shell level before R starts.

**Step 5: Install GEDI**

Once `hdf5r` is successfully installed, proceed with GEDI installation:


```R
# Install GEDI from GitHub
devtools::install_github("Arshammik/gedi")
```

#### Solution for Standard Linux Systems

On standard Linux distributions (non-HPC systems), HDF5 development libraries can be installed using the system package manager.

**Ubuntu/Debian:**

```bash
sudo apt-get update
sudo apt-get install libhdf5-dev
```

**CentOS/RHEL/Fedora:**

```bash
sudo yum install hdf5-devel
```

**Arch Linux:**

```bash
sudo pacman -S hdf5
```

After installing the system library, proceed with installing `hdf5r` and GEDI in R:


```R
# Install hdf5r (should automatically detect system HDF5)
install.packages("hdf5r")

# Install GEDI
devtools::install_github("Arshammik/gedi")
```

### 5.3 Eigen Library Issues

GEDI requires the Eigen C++ template library for linear algebra operations. Most compilation errors related to Eigen stem from the library not being found or being installed in a non-standard location.

#### Symptoms

During installation, you may see errors such as:

```
fatal error: Eigen/Dense: No such file or directory
```

or:

```
Eigen library not found
```

#### Solution: Install Eigen Development Headers

Ensure that Eigen development headers are installed on your system. Installation methods were provided in Section 3. If Eigen is installed but still not found, you may need to specify its location explicitly.

**For Linux Systems:**

If Eigen is installed in a non-standard location, you can specify the path by setting the `CPLUS_INCLUDE_PATH` environment variable before installing GEDI:

```bash
export CPLUS_INCLUDE_PATH=/path/to/eigen:$CPLUS_INCLUDE_PATH
```

Then install GEDI from within R.

**For macOS:**

If you installed Eigen via Homebrew, the headers should be in `/opt/homebrew/include` (Apple Silicon) or `/usr/local/include` (Intel). If the compiler cannot find them, add the include path to your `~/.R/Makevars` file:

```makefile
CXXFLAGS=-I/opt/homebrew/include
```

**For HPC Systems:**

Many HPC systems provide Eigen as a module. Load the module before installing GEDI:

```bash
module load eigen
```

or:

```bash
module load eigen/3.3.9
```

Check available modules with:

```bash
module avail eigen
```

## 6. Verifying Successful Installation After Troubleshooting

After resolving platform-specific issues, it is important to re-verify that GEDI is functioning correctly. Return to Section 4 and run through the complete verification procedure, including:

1. Loading the GEDI package
2. Creating synthetic count data with realistic barcodes
3. Extracting sample information
4. Creating and training a GEDI model
5. Verifying model parameters
6. Generating UMAP visualizations
7. Overlaying gene expression on UMAP

If all steps complete successfully, GEDI is correctly installed and ready for use on real single-cell datasets.

