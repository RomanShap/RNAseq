UTR3_pipeline
=============

3′UTR usage analysis for the FET-seq knockout experiment, quantifying proximal
vs distal 3′UTR isoform usage and summarizing shifts per gene and condition.

Entry point
-----------

The main driver script is:

- `scripts/UTR3_main.R`

It expects the shared configuration file and will:

- Load `shared/config.yml` (global paths, conditions, colors, thresholds).
- Initialize the 3′UTR project root (`cfg_shared$project_roots$utr3`).
- Write results under `/hdd/home/roman/FETseq/RNAseq_publish_output/UTR3`.

Typical usage:

```bash
cd RNAseq_publish/UTR3_pipeline/scripts
Rscript UTR3_main.R ../shared/config.yml
```

Configuration
-------------

- **Global**: `../shared/config.yml`
  - `project_roots.utr3` – 3′UTR project root with `config/`, `logs/`, `output/`.
  - `output_root` and `outputs.utr3` – new 3′UTR output location.
  - `conditions` / `colors` – canonical condition names (`FUS`, `EWS`, `TAF`,
    `WT`) and color palette.
- **3′UTR-specific**: `utr3:` section in `config.yml` holds settings for
  RUD/PUD/DUD metrics, summary statistics, GO analysis, etc.

Outputs
-------

Key subdirectories under the 3′UTR output folder (RUD, `may16` dataset):

- `03_pca_svd/RUD/may16/` – PCA/SVD QC plots.
- `04_overlap/RUD/may16/` – UpSet plots and pie charts for shift overlaps.
- `05_go/RUD/condition_sets/` – GO enrichment plots per condition/shift type.
- `06_go_overlap/RUD/may16/` – GO term UpSet plots.
- `10_rbp_3utr/` – RBP enrichment statistics and plots.
- `11_summary_statistics/RUD/` – tables summarizing 3′UTR shifts per condition.

These paths are referenced by the `AS_Results_Report.Rmd` HTML report.
