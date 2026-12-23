# Cross-knockout concordance of chromatin accessibility (RRHO)

Tests whether loss of INSM1 and loss of TEAD1/2 change chromatin accessibility at the
same regions in the same direction (P2 cerebellum ATAC-seq).

## Method
1. Differential accessibility tables for Insm1cKO vs control and Tead1;2cKO vs control
   are merged into union regions (overlap ≥ 1 bp); the most significant peak per region
   is kept for each knockout.
2. Regions are ranked by log2FC in each knockout, and the overlap of top-ranked regions
   is tested with a hypergeometric test (Rank-Rank Hypergeometric Overlap) on a 200 × 200
   grid of rank thresholds, for gained-gained (up/up) and lost-lost (down/down) regions.
3. Significance is estimated by permuting the ranks of one knockout 1,000 times
   (seed = 42) and recomputing the maximum statistic (empirical p-value). Spearman
   correlation of log2FC is also reported.
4. The same analysis is repeated at the gene level (most significant peak per closest gene).
5. Regions with q < 0.05 in both knockouts are classified as up_up, down_down, or
   anti-concordant.
6. Optional: gene-level accessibility changes are compared with bulk RNA-seq changes.

## Inputs
| Argument | File | Required columns |
|---|---|---|
| `--insm1` | Insm1cKO vs control differential peaks | Region, log2FC, q.value, chr, start, end, Closest_Gene, FeatureAssignment |
| `--tead` | Tead1;2cKO vs control differential peaks | same as above |
| `--rna-insm1`, `--rna-tead` | Bulk RNA-seq DE tables (optional; table S1) | geneSymbol, log2FC, FDR |

## Requirements
Python 3 with pandas, numpy, scipy, openpyxl, matplotlib (versions: TBD)

## Usage
```bash
python atac_rrho2_concordance.py \
  --insm1 Insm1_ATAC_diff.xlsx \
  --tead  TEAD_ATAC_diff.xlsx \
  --rna-insm1 Insm1_RNA_DE.xlsx \
  --rna-tead  TEAD_RNA_DE.xlsx \
  --out atac_concordance_output
```
Use `--smoke` for a quick test run (50 permutations).

## Outputs
- `tables/rrho2_summary.tsv`: RRHO statistics, empirical p-values, Spearman ρ
- `tables/shared_union_regions.tsv.gz`: all regions measured in both knockouts
- `tables/differential_peaks_concordant_q005.tsv.gz`: regions with q < 0.05 in both knockouts
- `tables/gene_level_accessibility_log2FC.tsv.gz`: gene-level accessibility changes
- `tables/atac_vs_rna_gene_level.tsv`: ATAC vs RNA comparison (if RNA tables given)
- `figures/`: fold-enrichment heatmaps, permutation null, log2FC scatter, feature-class counts
