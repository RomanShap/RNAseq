DE_pipeline
===========

Differential expression (DE) analysis for the FET-seq knockout experiment,
implemented in R using DESeq2 and downstream enrichment tooling.

Entry point
-----------

The main driver script is:

- `scripts/DE_main.R`

It expects the shared configuration file and will:

- Load `shared/config.yml` (global paths, conditions, colors, thresholds).
- Initialize the DE project root (`cfg_shared$project_roots$de`).
- Write results under `/hdd/home/roman/FETseq/RNAseq_publish_output/DE`.

Typical usage:

```bash
cd RNAseq_publish/DE_pipeline/scripts
Rscript DE_main.R ../shared/config.yml
```

Configuration
-------------

- **Global**: `../shared/config.yml`
  - `project_roots.de` – DE project root with `config/`, `logs/`, `output/`.
  - `output_root` and `outputs.de` – new DE output location.
  - `conditions` / `colors` – canonical condition names (`FUS`, `EWS`, `TAF`,
    `WT`) and color palette.
- **DE-specific**: `de:` section in `config.yml` mirrors the original DE config
  (e.g. thresholds, GO/FGSEA options).

Outputs
-------

Key subdirectories under the DE output folder:

- `02_deseq/` – DESeq2 results (including `DE_results_list.rds`).
- `02.1_pca/` – PCA/SVD QC plots.
- `02.2_heatmap/` – gene-level heatmaps.
- `02.3_gene_overlap/` – UpSet plots for gene overlaps.
- `03_go_overrep/` – GO over-representation barplots.
- `03.1_go_overlap/` – GO term overlap UpSet plots.
- `04_fgsea/` – FGSEA enrichment plots.
- `05_go_shared_genes/` – GO on shared DE genes across conditions.

These paths are consumed by the AS HTML report via
`/hdd/home/roman/FETseq/RNAseq_publish_output/DE`.
