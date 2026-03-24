## ISMARA_pipeline_cursor

This pipeline wraps the ISMARA transcription‑factor (TF) activity output
(`activity_table`, `delta_table`, `active_matrices`) from an ISMARA
`averaged_report` into a reproducible analysis similar in spirit to the
existing `DE_pipeline_cursor` and `3UTR_pipeline_cursor`.

### What it does

- **Input**: ISMARA `activity_table`, `delta_table` and `active_matrices`
  from an `averaged_report` directory (e.g.
  `/hdd/home/roman/FETseq/ISMARA/averaged_report`).
- **PCA / SVD QC** (step `02_pca_svd_qc.R`)
  - Uses the shared `RNAseq/shared/99_utils.R` helpers (`pca_from_counts`,
    `run_svd`, `plot_pca_scores`, `plot_svd_scree`,
    `plot_pca_variance_heatmap`, `plot_svd_component_means`).
  - Runs PCA on the ISMARA activity matrix and saves PC1/PC2 plots.
  - Runs SVD (with optional PC1 subtraction) and saves scree plots and
    per‑component mean±SD by condition.
- **Differential TF analysis vs WT** (step `03_diff_tfs_and_plots.R`)
  - Computes per‑TF z‑scores for each KO vs WT using the ISMARA formula  
    \( z_{m\Delta c} = \dfrac{\bar A_{mc_1} - \bar A_{mc_2}}
    {\sqrt{\delta A_{mc_1}^2 + \delta A_{mc_2}^2}} \).
  - Writes one TSV with all z‑scores and one Excel file per condition.
- **TF‑level summaries and QC**
  - Per‑condition **pie charts** of up‑ vs down‑regulated TFs (by `z_threshold`).
  - **UpSet plots** (via `plot_upset_complex` from `shared/99_utils.R`) for:
    - all |z| ≥ threshold
    - up‑regulated only
    - down‑regulated only.
- **GO barplots from ISMARA’s own GO** (step `04_ismara_go_barplots.R`)
  - Reads a parsed GO table (from ISMARA report HTML via `GO_parse/GO_parse.R`)
    given by `go.ismara_tsv` in config.
  - For each condition (up / down / all) and for shared / non‑shared TF sets:
    aggregates GO terms by sum of total log‑likelihood across motifs, then
    plots top N terms. No clusterProfiler on motif names.

All results are written under:

- `<project_root>/output/ISMARA/01_input`
- `<project_root>/output/ISMARA/02_pca_svd_qc`
- `<project_root>/output/ISMARA/03_diff_TF`

### Configuration

An example config is provided at:

- `/hdd/home/roman/FETseq/ISMARA_pipeline_cursor_output/config/config.yml`

Key fields:

- `project_root`: where pipeline output/logs/config live
- `pipeline_root`: path to this repository (`/hdd/home/roman/RNAseq/ISMARA_pipeline_cursor`)
- `ismara.activity_table`, `ismara.delta_table`, `ismara.active_matrices`:
  absolute paths to the ISMARA averaged_report tables
- `ismara.wt_condition`: row name in `activity_table` corresponding to WT
- `ismara.z_threshold`: absolute z‑score cutoff for calling TFs
- `pca` / `pca.svd`: PCA/SVD options
- `go`: GO barplot settings: `ismara_tsv` (path to `GO_ISMARA_parsed.tsv`; leave empty to skip),
  `ontology` (BP / MF / CC / ALL), `top_n` (number of terms per barplot)
- `colors`: named colours per condition (used for PCA/SVD and UpSet plots)

You can copy and edit this example for new ISMARA projects.

### Running the pipeline

1. Ensure the `bioenv` conda environment (with R and required R packages,
   including `ComplexUpset`, `clusterProfiler`, `org.Hs.eg.db`, etc.) is
   available.
2. Create a project root with the standard structure:

   - `cluster/`
   - `config/` (place your edited `config.yml` here)
   - `logs/`
   - `output/`

3. Launch the pipeline in the background via tmux:

   ```bash
   bash /hdd/home/roman/RNAseq/ISMARA_pipeline_cursor/run_ISMARA_pipeline.sh /path/to/your/config.yml
   ```

   If no argument is given, the script uses:

   - `/hdd/home/roman/FETseq/ISMARA_pipeline_cursor_output/config/config.yml`

4. Attach to the tmux session if desired:

   ```bash
   tmux attach -t ISMARA_pipeline_YYYYMMDD_HHMMSS
   ```

5. Check logs in:

   - `<project_root>/logs/ISMARA_pipeline_R_*.log`
   - `/hdd/home/roman/RNAseq/ISMARA_pipeline_cursor/logs/ISMARA_pipeline_*.log`

