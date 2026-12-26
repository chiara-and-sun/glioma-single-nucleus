# Glioma single-nucleus transcriptomics

Exploratory analysis of GSE326221 samples NL01-1 and NL01-2 from one patient. The workflow retains nuclei with 1,000 < detected genes < 10,000 and mitochondrial fraction < 5%, uses 10 PCs for clustering and UMAP, resolution 0.6, and CCA integration. Azimuth human cortex labels indicate reference similarity, not confirmed malignant or normal identity. Integration may remove biological timepoint differences. Proportions are descriptive, not replicated patient-level inference.

## Setup

Use a recent R/Bioconductor environment. Run `Rscript install_packages.R` from the repository root. Download GSE326221 from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326221 and arrange the 10X files (matrix, features, barcodes) in `data/GSE326221_RAW/NL01-1/` and `data/GSE326221_RAW/NL01-2/`. Install Seurat v5 and Azimuth with the human cortex reference available (https://satijalab.github.io/azimuth/).

## Run

```sh
Rscript run_all.R
```

Outputs are written to `results/` (figures, tables and session information). Raw data and generated results are excluded from Git by default; copy selected verified figures into a tracked `figures/` folder for the portfolio.

## Attribution

Independent practice project adapted from [DIY Transcriptomics](https://diytranscriptomics.com/) course workflows, applied to public glioma datasets. Cite the original dataset and software in any formal report.

## Validation status

Refactored from existing analysis scripts; execution of this refactored version has not yet been verified. Package and reference versions can affect results.
