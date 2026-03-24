# Alternative Splicing (AS) Pipeline - Fixed Version

## Overview

This is a fixed and improved version of the Alternative Splicing analysis pipeline (`AS_pipeline_cursor`). The pipeline processes VAST-TOOLS output to identify and analyze differential alternative splicing events across experimental conditions. It has been refactored to use shared utility functions from `shared/99_utils.R` for consistent plotting styles and analysis approaches, matching the design philosophy of the Differential Expression (DE) pipeline.

## Key Improvements

1. **Unified Codebase**: Uses shared utilities from `shared/99_utils.R` for consistent plotting, PCA/SVD analysis, and data manipulation
2. **Simplified Expression Filtering**: Uses DE results directly - genes present in DE results are considered reliably expressed (no need for complex count-based filtering)
3. **Bug Fixes**: Removed commented code, fixed directory creation, standardized plotting functions
4. **Better Maintainability**: Consistent code style and function usage across all pipeline steps

## Requirements

### Software Dependencies

- **R** (version 4.0 or higher)
- **R Packages** (install via `install.packages()` or Bioconductor):
  - Core: `dplyr`, `readr`, `tidyr`, `stringr`, `purrr`, `forcats`
  - Visualization: `ggplot2`, `ComplexUpset`, `ComplexHeatmap`, `circlize`
  - Functional Analysis: `clusterProfiler`, `AnnotationDbi`, `org.Hs.eg.db`, `fgsea`, `msigdbr`
  - Utilities: `yaml`, `ggrepel` (optional, for better label positioning)

### Input Data Requirements

1. **VAST-TOOLS Output Directory** (`vast_tools_dir`):
   - Must contain differential splicing tables: `diff_<CONDITION>_vs_WT.tab` files
   - Must contain inclusion table: `INCLUSION*.tab` file with PSI values per sample

2. **DE Pipeline Results** (`de_as_overlap$de_results_rds`):
   - Path to DE results RDS file (typically `DE_results_list.rds`)
   - Used for expression filtering: genes present in DE results are considered reliably expressed
   - Structure: Named list of data.frames (one per condition) with columns including gene identifiers

3. **Configuration File** (`config/config.yml`):
   - YAML format configuration file
   - See Configuration section below for details

## Installation

1. **Clone or Copy the Pipeline**:
   ```bash
   cp -r /path/to/AS_pipeline_cursor /your/desired/location
   ```

2. **Set Up Project Directory**:
   ```bash
   mkdir -p /path/to/project/{config,logs,output,cluster}
   ```

3. **Create Configuration File**:
   - Copy and modify `config/config.yml` (see Configuration section)

4. **Ensure Shared Utilities are Available**:
   - The pipeline expects `shared/99_utils.R` to be accessible relative to the pipeline root
   - Path resolution: `dirname(pipeline_root)/shared/99_utils.R`

## Configuration

The pipeline is configured via a YAML file (`config/config.yml`). Key configuration sections:

### Required Settings

```yaml
# VAST-TOOLS output directory
vast_tools_dir: "/path/to/vast_tools_results"

# Project root (where output will be written)
project_root: "/path/to/project_output"

# Pipeline root (location of AS_pipeline_cursor)
pipeline_root: "/path/to/AS_pipeline_cursor"

# Sample sets (conditions and replicates)
sets:
  EWSR1: [EWSR1KO_1, EWSR1KO_2, EWSR1KO_3]
  FUS:   [FUSKO_1,   FUSKO_2,   FUSKO_3]
  TAF:   [TAF15KO_1, TAF15KO_2, TAF15KO_3]
  WT:    [WT_1,      WT_2,      WT_3]

# DE results for expression filtering
de_as_overlap:
  enabled: true
  de_results_rds: /path/to/DE_results_list.rds
```

### Splicing Filter Settings

```yaml
splicing_filter:
  enable_mv_dpsi: true          # Enable MV/ΔPSI filtering
  mv_threshold: 0.05            # Minimum MV[dPsi] threshold
  dpsi_threshold: 0             # Minimum absolute ΔPSI
  min_valid_calls: 2            # Minimum non-NA PSI calls per event
  enable_expression_all_groups: true  # Filter by genes from DE results
```

**Note**: Expression filtering uses DE results directly. Genes present in DE results are considered reliably expressed (DE pipeline already filtered for expression). The `expression_filter` section in config is kept for backward compatibility but not used.

### PCA/SVD Settings

```yaml
pca:
  enabled: true
  n_top_var: NULL               # NULL = use all events, or integer for top N
  restrict_to_filtered_events: false  # Restrict PSI matrix to filtered events
  enable_expression_all_groups: true   # Filter PSI by genes from DE results
  
  svd:
    enabled: true
    subtract_pc1: true         # Remove first component before recomputing SVD
    max_components: 6           # Number of components to plot
    components_to_plot: null    # Specific components [1,2,3] or null for all
```

### GO Enrichment Settings

```yaml
go:
  ontology: "ALL"              # "BP", "CC", "MF", or "ALL"
  simplify_cutoff: 0.6         # Similarity cutoff for GO term simplification
  count_min: 5                 # Minimum gene count per GO term
  count_max: 500               # Maximum gene count per GO term
  top_n: 5                     # Top N terms to plot
  plot_directions: ["all"]     # Which directions to plot: ["all"], ["all","pos","neg"]
  
  event_type_colors:
    EX: "#F8766D"
    INT: "#7CAE00"
    ALTA: "#00BFC4"
    ALTD: "#C77CFF"
```

### FGSEA Settings

```yaml
fgsea:
  nperm: 10000                  # Number of permutations
  top_n: 10                     # Top N pathways to plot
  padj_max: 0.05                # Maximum adjusted p-value
  abs_nes_min: 0.0              # Minimum absolute NES
```

## Pipeline Steps

The pipeline executes numbered scripts sequentially:

### Step 01: Read and Filter Splicing Tables (`01_read_filter_splicing.R`)

**Purpose**: Load VAST-TOOLS output and apply filtering criteria.

**Inputs**:
- VAST-TOOLS diff tables (`diff_*.tab`)
- VAST-TOOLS inclusion table (`INCLUSION*.tab`)
- DE results (for expression filtering)

**Processes**:
1. Reads differential splicing tables for each condition
2. Reads global inclusion table (PSI values)
3. Extracts reliably expressed genes from DE results
4. Applies MV/ΔPSI filtering to diff tables (if enabled)
5. Applies expression filtering using DE results (if enabled)
6. Builds PSI matrix from inclusion table

**Outputs** (`output/01_filter/`):
- `{condition}_filtered_events.tsv` - Filtered events per condition
- `filtered_splicing_tables.rds` - Combined filtered tables
- `filtered_psi_matrix.rds` - PSI matrix for PCA/SVD

**Key Design**:
- MV/ΔPSI filtering applies ONLY to diff tables, never to PSI matrix
- Expression filtering uses DE results: genes in DE = reliably expressed
- PSI matrix can optionally be restricted to events that passed diff-table filtering

### Step 02: Summary Metrics (`02_summary_metrics.R`)

**Purpose**: Compute summary statistics for filtered events.

**Inputs**: Filtered splicing tables from Step 01

**Outputs** (`output/02_metrics/`):
- `summary_metrics.tsv` - Per-condition metrics (total events, positive/negative, mean MV, etc.)
- `summary_metrics.rds` - RDS version
- Distribution plots: `mv_distribution.png`, `dpsi_distribution.png`, etc.

### Step 03: Split by Event Type (`03_b_split_by_event_type.R`)

**Purpose**: Classify events by type (EX, INT, ALTA, ALTD) and direction (all/pos/neg).

**Inputs**: Filtered splicing tables

**Processes**:
1. Classifies events by VAST prefix (HsaEX, HsaINT, HsaALTA, HsaALTD)
2. Splits events by ΔPSI direction (positive, negative, all)
3. Creates nested list structure: `EVENT_SPLITS[[condition]][[event_type]][[direction]]`

**Outputs** (`output/03_event_types/`):
- `AS_event_counts_scaled_radius.png` - Pie charts of event type distribution
- `event_type_distribution.png` - Bar plots by condition and direction
- Summary tables

### Step 04: PCA/SVD QC (`04_pca_svd_qc.R`)

**Purpose**: Quality control analysis using PCA and SVD on PSI matrices.

**Inputs**: PSI matrix from Step 01

**Processes**:
1. Separates events by type (EX, INT, ALTA, ALTD)
2. For each event type:
   - Runs PCA on PSI values (no log transform)
   - Runs SVD with optional PC1 subtraction
   - Generates scree plots, PC1 vs PC2 plots, component means plots
3. Creates variance explained heatmaps

**Outputs** (`output/04_pca/`):
- `PCA_{ETYPE}_PC1_PC2.png` - PCA scatter plots
- `PCA_scree_{ETYPE}.png` - PCA scree plots
- `SVD_full_scree_{ETYPE}.png` - SVD scree (full)
- `SVD_residual_scree_{ETYPE}.png` - SVD scree (after PC1 removal)
- `SVD_full_{ETYPE}_PC1_PC2.png` - SVD scatter (full)
- `SVD_residual_{ETYPE}_PC1_PC2.png` - SVD scatter (residual)
- `SVD_full_PC{i}_means_{ETYPE}.png` - Component means (full)
- `SVD_residual_PC{i}_means_{ETYPE}.png` - Component means (residual)
- Variance explained heatmaps

**Key Features**:
- Uses shared utilities: `pca_from_counts()`, `run_svd()`, `plot_pca_scores()`, `plot_svd_scree()`, `plot_svd_component_means()`
- Consistent plotting style with DE pipeline
- PSI values used directly (no log transform)

### Step 04b: PSI-Based Analysis (`04b_psi_analysis.R`)

**Purpose**: Comprehensive analysis and visualization of PSI values and ΔPSI patterns.

**Inputs**: 
- PSI matrix from Step 01
- Filtered events from Step 01
- Event splits/membership from Step 03/06 (optional)

**Processes**:
1. **PSI Heatmaps**: Top 100 most variable events per event type, clustered by similarity
2. **Sample Correlation**: Correlation matrices between samples based on PSI values, visualized as heatmaps
3. **ΔPSI Comparison**: Scatter plots comparing ΔPSI between condition pairs to identify shared vs condition-specific changes
4. **Top Events Summary**: Tables and barplots of top 20-50 events by |ΔPSI| per condition
5. **Event-Gene Relationships**: Distribution analysis of events per gene, identifying genes with multiple alternative splicing events
6. **Condition-Specific vs Shared Events**: Quantification of unique vs shared events across conditions with summary statistics
7. **PSI Distributions**: Density and violin plots showing PSI value distributions by condition and event type

**Outputs** (`output/04b_psi_analysis/`):
- `PSI_heatmap_top100_{ETYPE}.png` - Heatmaps of top variable events
- `Sample_correlation_{ETYPE}.png` - Sample correlation heatmaps
- `dPSI_scatter_{COND1}_vs_{COND2}.png` - ΔPSI comparison scatter plots
- `top_events/top50_events_{COND}.tsv` - Top 50 events tables
- `top_events/top20_events_{COND}.png` - Top 20 events barplots
- `events_per_gene_summary.tsv` - Summary statistics
- `events_per_gene_distribution.png` - Events per gene distribution
- `top50_genes_by_event_count.tsv` - Top genes with most events
- `event_sharing_{ETYPE}_{DIR}.png` - Event sharing barplots
- `event_sharing_summary_{ETYPE}_{DIR}.tsv` - Sharing summary tables
- `PSI_distribution_density_{ETYPE}.png` - PSI density plots
- `PSI_distribution_violin_{ETYPE}.png` - PSI violin plots
- `sample_correlation_matrices.rds` - Correlation matrices (RDS)
- `event_sharing_analysis.rds` - Sharing analysis results (RDS)

**Key Features**:
- Comprehensive visualization of PSI patterns
- Identifies condition-specific vs shared splicing changes
- Highlights top events and genes with complex splicing patterns

### Step 04b: PSI-Based Analysis (`04b_psi_analysis.R`) [NEW]

**Purpose**: Comprehensive analysis and visualization of PSI values and ΔPSI patterns.

**Inputs**: 
- PSI matrix from Step 01
- Filtered events from Step 01
- Event splits/membership from Step 03/06 (optional)

**Processes**:
1. **PSI Heatmaps**: Top 100 most variable events per event type, clustered by similarity
2. **Sample Correlation**: Correlation matrices between samples based on PSI values, visualized as heatmaps
3. **ΔPSI Comparison**: Scatter plots comparing ΔPSI between condition pairs to identify shared vs condition-specific changes
4. **Top Events Summary**: Tables and barplots of top 20-50 events by |ΔPSI| per condition
5. **Event-Gene Relationships**: Distribution analysis of events per gene, identifying genes with multiple alternative splicing events
6. **Condition-Specific vs Shared Events**: Quantification of unique vs shared events across conditions with summary statistics
7. **PSI Distributions**: Density and violin plots showing PSI value distributions by condition and event type

**Outputs** (`output/04b_psi_analysis/`):
- `PSI_heatmap_top100_{ETYPE}.png` - Heatmaps of top variable events
- `Sample_correlation_{ETYPE}.png` - Sample correlation heatmaps
- `dPSI_scatter_{COND1}_vs_{COND2}.png` - ΔPSI comparison scatter plots
- `top_events/top50_events_{COND}.tsv` - Top 50 events tables
- `top_events/top20_events_{COND}.png` - Top 20 events barplots
- `events_per_gene_summary.tsv` - Summary statistics
- `events_per_gene_distribution.png` - Events per gene distribution
- `top50_genes_by_event_count.tsv` - Top genes with most events
- `event_sharing_{ETYPE}_{DIR}.png` - Event sharing barplots
- `event_sharing_summary_{ETYPE}_{DIR}.tsv` - Sharing summary tables
- `PSI_distribution_density_{ETYPE}.png` - PSI density plots
- `PSI_distribution_violin_{ETYPE}.png` - PSI violin plots
- `sample_correlation_matrices.rds` - Correlation matrices (RDS)
- `event_sharing_analysis.rds` - Sharing analysis results (RDS)

**Key Features**:
- Comprehensive visualization of PSI patterns
- Identifies condition-specific vs shared splicing changes
- Highlights top events and genes with complex splicing patterns

### Step 05: GO Enrichment and FGSEA (`05_b_go_fgsea.R`)

**Purpose**: Functional enrichment analysis for splicing events.

**Inputs**: Event splits from Step 03

**Processes**:
1. For each condition, event type, and direction:
   - Extracts unique genes
   - Runs GO over-representation analysis (clusterProfiler)
   - Runs FGSEA on ranked gene list (based on mean ΔPSI)
2. Applies GO term simplification and filtering
3. Generates barplots for top GO terms

**Outputs** (`output/05_go_fgsea/`):
- `go/GO_{condition}_{etype}_{direction}.tsv` - Filtered GO results
- `go/GO_raw_{condition}_{etype}_{direction}.tsv` - Raw GO results
- `go/plots/GO_bar_{condition}_{etype}_{direction}_{ontology}.png` - GO barplots
- `fgsea/FGSEA_{condition}_{etype}_{direction}.tsv` - Filtered FGSEA results
- `fgsea/FGSEA_raw_{condition}_{etype}_{direction}.tsv` - Raw FGSEA results
- `fgsea/FGSEA_top_{condition}_{etype}_{direction}.png` - FGSEA plots
- `go_results.rds`, `fgsea_results.rds` - Combined results

### Step 06: Event Overlap Plots (`06_event_overlap_plots.R`)

**Purpose**: Visualize overlaps of splicing events across conditions.

**Inputs**: Event splits from Step 03

**Processes**:
1. Builds binary membership matrices (events × conditions)
2. Generates UpSet plots for each event type and direction

**Outputs** (`output/06_event_overlap/`):
- `UpSet_{etype}_{direction}.png` - UpSet plots
- `event_membership_matrices.rds` - Membership matrices

**Uses**: `plot_upset_complex()` from shared utilities

### Step 07: GO Term Overlap Plots (`07_go_overlap_plots.R`)

**Purpose**: Visualize overlaps of GO terms across conditions.

**Inputs**: GO results from Step 05

**Outputs** (`output/07_go_overlap/`):
- `GO_UpSet_{etype}_{direction}.png` - UpSet plots for GO terms
- `go_term_membership_matrices.rds` - Membership matrices

### Step 08: GO Analysis of Shared Events (`08_a_go_shared_events.R`)

**Purpose**: Analyze GO enrichment for condition-specific and shared event groups.

**Inputs**: Event membership matrices from Step 06

**Processes**:
1. Identifies exact membership groups (e.g., "EWSR1&FUS", "EWSR1 only")
2. Extracts genes for each group
3. Runs GO enrichment for each group

**Outputs** (`output/08_go_shared_events/`):
- `GO_shared_{etype}_{direction}_{group}_{timestamp}.tsv` - GO results per group
- `go_shared_results.rds` - Combined results

### Step 08b: GO Shared Events Plots (`08_b_go_shared_events_plots.R`)

**Purpose**: Generate plots for shared event GO analysis.

**Inputs**: GO shared results from Step 08a

**Outputs** (`output/08_go_shared_events/plots/`):
- `go_barplots_by_group/GO_bar_{etype}_{direction}_{group}_{ontology}.png`
- `summary_barplots/Summary_n_terms_padj_{etype}_{direction}.png`
- `summary_barplots/Summary_input_genes_n_{etype}_{direction}.png`
- `tsv/GO_shared_group_summary_{etype}_{direction}.tsv`

### Step 09: DE vs AS Overlap (`03_c_de_as_overlap_plots.R`)

**Purpose**: Compare differential expression genes with alternative splicing genes.

**Inputs**: 
- Filtered events from Step 01
- DE results (from `de_as_overlap$de_results_rds`)

**Processes**:
1. Extracts genes from AS events
2. Extracts genes from DE results
3. Computes overlaps
4. Generates Venn diagrams
5. Creates summary statistics plots

**Outputs** (`output/03_c_de_as_overlap/`):
- `Venn_DE_vs_AS_{condition}.png` - Venn diagrams
- `DE_AS_overlap_stats.tsv` - Overlap statistics
- `AS_event_gene_stats.png` - Event and gene counts by type

**Uses**: `save_venn()` from shared utilities

## Usage

### Basic Usage

```bash
# Activate your R environment (e.g., conda)
conda activate bioenv

# Navigate to project directory
cd /path/to/project_output

# Run the pipeline
Rscript /path/to/AS_pipeline_cursor/scripts/AS_main.R config/config.yml
```

### Command-Line Arguments

```bash
Rscript AS_main.R [config_path]
```

- `config_path`: Path to configuration YAML file (default: `config/config.yml`)

### Output Structure

```
project_output/
├── config/
│   └── config.yml
├── logs/
│   └── AS_pipeline_R_YYYYMMDD_HHMMSS.log
└── output/
    ├── 01_filter/          # Filtered events and PSI matrix
    ├── 02_metrics/         # Summary statistics
    ├── 02_c_build_as_events_excel/  # AS events Excel (filtered + unfiltered)
    ├── 03_event_types/     # Event type classification
    ├── 04_pca/             # PCA/SVD QC plots
    ├── 04b_psi_analysis/   # PSI-based analysis and visualizations [NEW]
    ├── 05_go_fgsea/        # GO and FGSEA results
    ├── 06_event_overlap/   # Event overlap plots
    ├── 07_go_overlap/      # GO term overlap plots
    ├── 08_go_shared_events/# Shared event GO analysis
    └── 03_c_de_as_overlap/   # DE vs AS comparison
```

## Key Design Principles

### 1. Expression Filtering Strategy

**Simplified Approach**: The pipeline uses DE results directly for expression filtering. Since the DE pipeline already filters for reliably expressed genes, any gene present in DE results is considered expressed. This eliminates the need for complex count-based filtering with thresholds.

**Implementation**:
- Loads DE results from `de_as_overlap$de_results_rds`
- Extracts all unique genes from DE results
- Maps gene IDs to the format required by VAST-TOOLS tables (SYMBOL or ENSEMBL)
- Uses these genes for filtering both diff tables and PSI matrix

### 2. Shared Utilities

The pipeline extensively uses functions from `shared/99_utils.R`:

- **Directory Management**: `ensure_dir()` for consistent directory creation
- **PCA/SVD**: `pca_from_counts()`, `run_svd()`, `plot_pca_scores()`, `plot_svd_scree()`, `plot_svd_component_means()`, `plot_pca_variance_heatmap()`
- **Overlap Visualization**: `plot_upset_complex()`, `save_venn()`, `build_exact_membership_groups()`
- **Gene ID Mapping**: `guess_gene_id_type()`, `map_gene_ids_vec()`
- **Filtering**: `filter_diff_table()` (for VAST-TOOLS diff tables)

This ensures:
- Consistent plotting styles across DE and AS pipelines
- Reduced code duplication
- Easier maintenance and updates

### 3. Separation of Concerns

- **MV/ΔPSI Filtering**: Applies only to diff tables, never to PSI matrix
- **Expression Filtering**: Can be toggled independently for diff tables vs PSI matrix
- **Event Restriction**: PSI matrix can optionally be restricted to events that passed diff-table filtering

### 4. Event Type Classification

Events are classified by VAST-TOOLS prefixes:
- `HsaEX*` → EX (Exon skipping)
- `HsaINT*` → INT (Intron retention)
- `HsaALTA*` → ALTA (Alternative acceptor)
- `HsaALTD*` → ALTD (Alternative donor)
- Other → OTHER

### 5. Direction Classification

Events are split by ΔPSI sign:
- **pos**: ΔPSI > 0 (increased inclusion in KO)
- **neg**: ΔPSI < 0 (decreased inclusion in KO)
- **all**: All events regardless of direction

## Troubleshooting

### Common Issues

1. **Missing DE Results**:
   - Error: "DE results file is missing"
   - Solution: Ensure `de_as_overlap$de_results_rds` points to valid DE results file

2. **Gene ID Mismatch**:
   - Error: "No genes found after mapping"
   - Solution: Check that DE results use compatible gene ID format (SYMBOL or ENSEMBL)

3. **VAST-TOOLS File Not Found**:
   - Error: "No diff_*.tab file found for condition"
   - Solution: Verify `vast_tools_dir` path and file naming convention matches condition names

4. **Missing R Packages**:
   - Error: "there is no package called 'X'"
   - Solution: Install missing packages or activate correct conda environment

### Log Files

All pipeline output is logged to:
```
logs/AS_pipeline_R_YYYYMMDD_HHMMSS.log
```

Check this file for detailed error messages and debugging information.

## Differences from Original Pipeline

1. **Expression Filtering**: Now uses DE results directly instead of counts matrix
2. **Shared Utilities**: Extensive use of `shared/99_utils.R` functions
3. **Code Cleanup**: Removed commented code, fixed bugs, standardized directory creation
4. **Plotting Consistency**: All plots use shared plotting functions for consistent style
5. **Better Error Handling**: Improved error messages and validation

## Dependencies on Other Pipelines

- **DE Pipeline**: Provides `DE_results_list.rds` for expression filtering and overlap analysis
- **VAST-TOOLS**: Provides splicing tables and PSI values

## Version History

- **v2.0 (Current)**: Fixed version using shared utilities, simplified expression filtering
- **v1.0**: Original pipeline (AS_pipeline)

## Citation

If you use this pipeline, please cite:
- VAST-TOOLS: [citation]
- R packages used: See individual package citations

## Contact and Support

For issues or questions, please refer to the project documentation or contact the maintainer.

## License

[Specify license if applicable]


