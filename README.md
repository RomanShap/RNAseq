RNAseq
==============

This repository bundles four R-based RNA-seq analysis pipelines into a single,
publishable project:

- Differential expression (DE) via DESeq2
- Alternative splicing (AS) using VAST-TOOLS
- 3′UTR usage shifts (RUD/PUD/DUD metrics)
- ISMARA transcription factor (TF) activity

All pipelines share a single configuration file (`shared/config.yml`) for
conditions, sample sets, colors, and core paths, but can be run independently.

Project layout
--------------

- `DE_pipeline/` – differential expression scripts and resources
- `AS_pipeline/` – alternative splicing scripts and resources
- `UTR3_pipeline/` – 3′UTR shift scripts and resources
- `ISMARA_pipeline/` – ISMARA TF activity scripts and resources
- `shared/` – shared utilities (`99_utils.R`) and global config (`config.yml`)
- `reports/` – R Markdown report(s) and `render_all_reports.R`

Outputs
-------

All pipelines write results under a unified output root:

- `/hdd/home/roman/FETseq/RNAseq_output/<PIPELINE_OUTPUT>`

where `<PIPELINE_OUTPUT>` is one of `DE_output`, `AS_output`, `3utr_output`,
`ismara_output`. The internal folder structure (e.g. `output/02_metrics`,
`output/10_rbp_intersection`) mirrors the original project so downstream scripts
and reports continue to work.

Global configuration
--------------------

The file `shared/config.yml` controls:

- **Paths**:
  - `project_roots.*` – per-pipeline project roots (where `config/`, `logs/`,
    and `output/` live)
  - `pipeline_roots.*` – paths to the four pipeline code folders in this repo
  - `output_root` and `outputs.*` – base output directory and per-pipeline
    subfolder names
  - `rbp_file` – CSV listing RNA-binding proteins (first column = symbol)
- **Conditions**:
  - Canonical display names: `FUS`, `EWS`, `TAF`, `WT`
  - Global KO order: `FUS`, `EWS`, `TAF` (used for factors in plots/tables)
  - `conditions.mapping`: maps raw labels (e.g. `FUSKO`, `EWSR1KO`) to
    canonical names
- **Colors**:
  - A single color map for conditions, reused by all pipelines and the HTML
    report.
- **Per-pipeline settings**:
  - `de:`, `as:`, `utr3:`, `ismara:` sections containing thresholds, paths, and
    pipeline-specific options (carried over from the original configs).

Running the pipelines
---------------------

From within each pipeline directory:

- **DE**:

  ```bash
  cd RNAseq/DE_pipeline/scripts
  Rscript DE_main.R ../../shared/config.yml
  ```

- **AS**:

  ```bash
  cd RNAseq/AS_pipeline/scripts
  Rscript AS_main.R ../../shared/config.yml
  ```

- **3′UTR**:

  ```bash
  cd RNAseq/UTR3_pipeline/scripts
  Rscript UTR3_main.R ../../shared/config.yml
  ```

- **ISMARA**:

  ```bash
  cd RNAseq/ISMARA_pipeline/scripts
  Rscript ISMARA_main.R ../../shared/config.yml
  ```

HTML report
-----------

Once the DE, AS, 3′UTR, and ISMARA pipelines have been run and their outputs
are available under `/hdd/home/roman/FETseq/RNAseq_output`, you can
render the AS-focused HTML report with:

```bash
cd RNAseq/reports
Rscript render_all_reports.R ../shared/config.yml
```

This renders `AS_Results_Report.Rmd` using the new output locations and shared
configuration, and writes the HTML report into the `reports` directory.
