AS_pipeline
===========

Alternative splicing (AS) analysis for the FET-seq knockout experiment,
centered on VAST-TOOLS event calls and downstream statistics, overlaps, and
enrichment.

Entry point
-----------

The main driver script is:

- `scripts/AS_main.R`

It expects the shared configuration file and will:

- Load `shared/config.yml` (global paths, conditions, colors, thresholds).
- Initialize the AS project root (`cfg_shared$project_roots$as`).
- Write results under `/hdd/home/roman/FETseq/RNAseq_publish_output/AS`.

Typical usage:

```bash
cd RNAseq_publish/AS_pipeline/scripts
Rscript AS_main.R ../shared/config.yml
```

Configuration
-------------

- **Global**: `../shared/config.yml`
  - `project_roots.as` – AS project root with `config/`, `logs/`, `output/`.
  - `output_root` and `outputs.as` – new AS output location.
  - `conditions` / `colors` – canonical condition names (`FUS`, `EWS`, `TAF`,
    `WT`) and color palette; KO order is always `FUS`, `EWS`, `TAF`.
- **AS-specific**: `as:` section in `config.yml` carries event filtering
  parameters, GO/FGSEA options, etc.

Outputs
-------

Key subdirectories under the AS output folder:

- `02_metrics/` – AS summary tables and QC metrics.
- `03_event_types/` – event type distributions and donut/radius plots.
- `04_pca/` – PCA/SVD QC plots on PSI values.
- `05_go_fgsea/` – GO and FGSEA enrichment plots by condition/event type.
- `06_event_overlap/` – UpSet plots for AS event overlaps.
- `09_de_as_overlap/` – DE/AS overlap tables and Venn diagrams.
- `10_rbp_intersection/` – RBP AS/DE intersection tables and plots.

These outputs feed into the HTML report in `../reports/AS_Results_Report.Rmd`.
