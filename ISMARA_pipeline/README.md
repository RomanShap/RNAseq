ISMARA_pipeline
===============

Transcription factor (TF) activity analysis using ISMARA for the FET-seq
knockout experiment, including TF z-score statistics, overlaps, GO enrichment,
and RBP-focused summaries.

Entry point
-----------

The main driver script is:

- `scripts/ISMARA_main.R`

It expects the shared configuration file and will:

- Load `shared/config.yml` (global paths, conditions, colors, thresholds).
- Initialize the ISMARA project root (`cfg_shared$project_roots$ismara`).
- Write results under `/hdd/home/roman/FETseq/RNAseq_output/ismara_output`.

Typical usage:

```bash
cd RNAseq/ISMARA_pipeline/scripts
Rscript ISMARA_main.R ../../shared/config.yml
```

Configuration
-------------

- **Global**: `../../shared/config.yml`
  - `project_roots.ismara` – ISMARA project root with `config/`, `logs/`, `output/`.
  - `output_root` and `outputs.ismara` – new ISMARA output location.
  - `conditions` / `colors` – canonical condition names (`FUS`, `EWS`, `TAF`,
    `WT`) and color palette.
- **ISMARA-specific**: `ismara:` section in `config.yml` defines z-score
  thresholds, TF filtering options, and QC settings.

Outputs
-------

Key subdirectories under the ISMARA output folder:

- `02_pca_svd_qc/` – PCA/SVD QC plots on the TF activity matrix.
- `02_pca_svd_qc/motif_maps/fig3_core_networks/` – core motif–motif networks and shared-GO overlays (steps 12–13); **step 14** builds the draggable **`_shared_GO_terms_interactive.html`** (visNetwork).
- `03_diff_TF/` – TF differential activity tables and overlap plots.
- `03_diff_TF/GO/` – GO enrichment plots for TFs per condition.
- `03_diff_TF/rbp_tf_analysis/` – RBP-focused ISMARA summaries and plots.

These outputs are consumed by the integrated HTML report.
