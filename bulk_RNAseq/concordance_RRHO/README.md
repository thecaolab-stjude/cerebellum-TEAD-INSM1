# Cross-knockout concordance of gene expression (RRHO)

Tests whether loss of INSM1 and loss of TEAD1/2 produce similar genome-wide gene expression
changes in the cerebellum (bulk RNA-seq).

## Method
1. Differential expression tables for Insm1cKO vs control and Tead1;2cKO vs control are
   matched by gene ID. Ensembl version suffixes are removed, and for duplicate IDs the
   entry with the smallest P value is kept.
2. Genes are ranked by signed −log10(P) (sign of log2FC) in each comparison.
3. Rank-Rank Hypergeometric Overlap (RRHO; Plaisier et al., *Nucleic Acids Res* 2010) is
   computed on a grid of rank thresholds (step = 50 genes) to give a genome-wide overlap map.
4. Exact hypergeometric tests are computed for the up/up, down/down, up/down and down/up
   quadrants at the top/bottom 50, 100, 500 and 1,000 genes of each list.
5. Directional overlap of differentially expressed genes (FDR < 0.05) is summarized, with
   Fisher's exact tests for overlap and direction agreement.
6. Empirical null: mutant/control labels are permuted within each dataset (200 permutations,
   seed = 42). Per-gene t-tests on per-sample log2CPM values are used to re-rank genes, and
   all statistics are recomputed to give empirical p-values and z-scores.

## Inputs
| Argument | Description |
|---|---|
| `--de1`, `--de2` | DE tables (xlsx/csv/tsv) for the two comparisons (table S1) |
| Required columns | `geneID`, `log2FC`, `P.Value`, `FDR` (rename with `--gene-col`, `--lfc-col`, `--p-col`, `--fdr-col`) |
| Optional columns | Per-sample log2CPM, with names ending in `_KO` or `_control` (needed for the permutation null; change the suffixes with `--ko-suffix`, `--control-suffix`) |

## Requirements
Python 3 with numpy, pandas, scipy, openpyxl, matplotlib (versions: TBD)

## Usage
```bash
python rna_rrho_concordance_analysis.py \
  --de1 Insm1cKO_vs_control.xlsx \
  --de2 Tead12cKO_vs_control.xlsx \
  --label1 Insm1cKO --label2 Tead12cKO \
  --outdir rrho_results --nperm 200 --seed 42
```

## Outputs
| File | Description |
|---|---|
| `rrho_heatmap.png` / `.svg` | RRHO heatmap with annotated quadrants |
| `rrho_quadrant_pvalues.csv` | Quadrant overlaps, expected counts, fold enrichment, hypergeometric P |
| `directional_overlap_counts.csv` | Numbers of up/down DE genes and their overlaps |
| `directional_overlap_FDR05.csv` | Shared DE genes with statistics from both comparisons |
| `rrho_permutation_null.csv` | Observed statistics vs the permutation null (empirical P, z-score) |
| `rrho_permutation_null_raw.csv` | Statistics from every permutation |

## Notes
- The genome-wide maximum RRHO statistic (`max_neglog10p`) has a heavy-tailed null. Use the
  quadrant overlap statistics for inference.
- With small numbers of replicates, the number of distinct label permutations is limited;
  empirical P values cannot fall below 1 / (number of distinct permutations + 1).

## Related
- `../differential_expression/`: generation of the input DE tables
- `../../ATACseq/concordance_RRHO/`: the matching concordance analysis for ATAC-seq
