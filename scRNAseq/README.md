# Single-cell RNA-seq analysis

Analysis code for the scRNA-seq data in Fig. 4J–O and fig. S6 of:

Shaikh NM, Thulabandu V, *et al.* **Active repression of muscle fate preserves neural lineage identity during cerebellum development.** bioRxiv (2026). doi: [10.64898/2026.05.13.725001](https://doi.org/10.64898/2026.05.13.725001)

## Experiment
- **Tissue:** P7 mouse cerebellum
- **Genotypes:** Tead1;2F/F (n = 2), Tead1;2cKO (n = 3), Insm1F/F (n = 2), Insm1cKO (n = 3)
- **Platform:** Parse Biosciences Evercode WT v3; sequenced on Illumina NovaSeq X Plus
- **Pre-processing:** alignment to mm10 (GRCm38) and QC in Parse Trailmaker (≥800 UMIs, <5% mitochondrial reads, doublet removal), yielding 73,789 cells
- **Raw data:** GEO [GSE330837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330837)

## Files
| File | Description |
|---|---|
| `singlecell_RNASeq_analysis.Rmd` | Full analysis, from the Parse-exported Seurat object to the published figures |

## Required inputs
Place these in the parent directory of `results_path` (set in the setup chunk):
```
<project_dir>/
├── Cerebellum_full_seurat.rds              # Parse Trailmaker export
├── Marker_genes_for_scoring/
│   ├── GCP.csv                             # Progenitor signature (table S2)
│   ├── GC_diff_combined.csv                # Differentiation signature (table S2)
│   └── Muscle_genes_for_scoring.csv        # Muscle signature, 227 genes (table S2)
└── Results/                                # results_path; outputs are written here
```
Each gene-list CSV has one gene symbol per row and no header.

## Software
- R with Seurat 4.4.0
- R packages: future, reticulate, ggplot2, dplyr, stringr, RColorBrewer, speckle, dittoSeq, clustree
- Python 3.9 with `leidenalg` (used by Leiden clustering, `FindClusters(algorithm = 4)`)

The full package versions are printed by `sessionInfo()` at the end of the script.

## How to run
1. Set `results_path` in the setup chunk to your `Results/` folder.
2. Point `reticulate::use_virtualenv()` to a Python environment with `leidenalg` installed.
3. Knit the Rmd, or run the chunks in order.
4. Optional: set `run_optional <- FALSE` to skip the exploratory chunks (resolution sweeps, diagnostic marker plots). They don't affect the published results.

## Analysis overview
1. Convert Ensembl IDs to gene symbols.
2. Find 2,000 variable genes (vst), run PCA, and compute UMAP and Leiden clusters on PCs 1–20 (resolution 0.1). No batch integration.
3. Annotate cell types from marker genes.
4. Score cell-cycle phase (`CellCycleScoring`, cc.genes.updated.2019).
5. Test cell-type proportions with propeller. Each mutant line is compared against control animals from both lines pooled.
6. Subset GC1, GC2 and MLC, remove cells with ≤750 detected features, and re-embed (3,000 variable genes, PCs 1–50).
7. Score the Progenitor, Differentiation and Muscle signatures (`AddModuleScore`).

## Outputs and figures
| Output | Figure |
|---|---|
| `Cell_type_dimplot.pdf` | Fig. 4J |
| `granulecell_featureplots.pdf` (page 1) | Fig. 4K |
| `Split_dimplot_by_granulecell_condition.pdf` | Fig. 4L |
| `Progenitor_scoring_new.pdf` | Fig. 4M |
| `granulecell_clusters_cell_cycle_phases.pdf` | Fig. 4N |
| `granulecell_featureplots.pdf` (Myod1, Myog, Myh3, Tnnc2) | Fig. 4O |
| `Split_dimplot_by_condition.pdf` | fig. S6A |
| `Celltypes_by_samples.csv`, `diff_abundance_stat_tead.csv`, `diff_abundance_stat_insm1.csv` | fig. S6B and C (data and FDR values) |

## Contact
Venkata Thulabandu, Xinwei Cao lab, St. Jude Children's Research Hospital
