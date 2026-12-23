#!/usr/bin/env python3
"""
RRHO concordance analysis between two bulk RNA-seq differential expression results.

Compares two KO-vs-WT (or any two contrast) DE tables for genome-wide signature
concordance using rank-rank hypergeometric overlap (RRHO; Plaisier et al., Nucleic
Acids Res 2010, doi:10.1093/nar/gkq636), and calibrates the observed concordance
against an empirical null in which mutant/control sample labels are permuted within
each dataset (preserving all tissue/platform/pipeline structure while removing the
mutant effects).

Inputs: two DE result tables (xlsx, csv, or tsv) with per-gene columns:
    gene ID, log2 fold change, p-value, FDR (column names configurable),
    and optionally per-sample log2CPM columns for the permutation null
    (identified by the suffixes '_KO' and '_control' in the column names).

Outputs (written to --outdir):
    rrho_heatmap.png / .svg        RRHO heatmap, quadrants annotated
    rrho_quadrant_pvalues.csv      exact corner enrichment statistics (top/bottom t)
    directional_overlap_FDR05.csv  per-gene table of shared DE genes (FDR < --fdr)
    directional_overlap_counts.csv category counts for the directional overlap
    rrho_permutation_null.csv      observed vs permutation-null summary (main results)
    rrho_permutation_null_raw.csv  raw statistic values for every permutation

Usage:
    python rrho_concordance_analysis.py \
        --de1 Insm1_KO_vs_WT.xlsx --de2 Tead_KO_vs_WT.xlsx \
        --label1 Insm1_KO --label2 Tead_KO \
        --outdir rrho_results --nperm 200 --seed 42

Requires: numpy, pandas, scipy, openpyxl, matplotlib.
"""

import argparse
import os

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom, ttest_ind

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm


# --------------------------------------------------------------------------- I/O

def load_table(path):
    """Load a DE table from .xlsx, .csv or .tsv."""
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    sep = "\t" if ext in (".tsv", ".txt") else ","
    return pd.read_csv(path, sep=sep)


def prepare_table(df, args, label):
    """Standardize column names and strip Ensembl version suffixes."""
    need = [args.gene_col, args.lfc_col, args.p_col, args.fdr_col]
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise SystemExit(f"{label}: missing columns {missing}; "
                         f"available: {list(df.columns)[:10]} ...")
    out = pd.DataFrame({
        "gene": df[args.gene_col].astype(str).str.split(".").str[0],
        "log2FC": df[args.lfc_col].astype(float),
        "P": df[args.p_col].astype(float),
        "FDR": df[args.fdr_col].astype(float),
    })
    # resolve duplicate gene IDs by keeping the row with the smallest P
    out = out.sort_values("P").drop_duplicates("gene", keep="first")
    return out.reset_index(drop=True)


def sample_columns(df, suffix):
    """Per-sample log2CPM columns whose names end in the given suffix."""
    return [c for c in df.columns if c.endswith(suffix)]


# ------------------------------------------------------------------- RRHO core

def signed_stat(log2fc, pval):
    """Ranking statistic: signed -log10(p), most up-regulated gene first."""
    return -np.log10(np.clip(pval, 1e-300, None)) * np.sign(log2fc)


def rank_orders(stat1, stat2, n):
    """Genes ordered by list-1 rank, plus their rank in list 2."""
    o1 = np.argsort(-stat1, kind="stable")
    o2 = np.argsort(-stat2, kind="stable")
    pos2 = np.empty(n, dtype=np.int64)
    pos2[o2] = np.arange(1, n + 1)
    return o1, o2, pos2[o1]  # o1, o2, r2-in-o1-order


def overlap_grid(r2_in_o1, n, step):
    """Overlap counts at every pairwise threshold pair on a grid of size `step`.

    cnt[i, j] = |top grid[i] of list1  INTERSECT  top grid[j] of list2|
    """
    grid = np.arange(step, n + 1, step)
    gi = grid - 1
    gridset = set(grid.tolist())
    ng = len(grid)
    cnt = np.empty((ng, ng), dtype=np.int64)
    running = np.zeros(ng, dtype=np.int64)
    row_out = 0
    chunk = 2000
    for s in range(0, n, chunk):
        e = min(s + chunk, n)
        ind = (r2_in_o1[s:e, None] <= gi[None, :]).astype(np.int64)
        c = ind.cumsum(axis=0)
        c += running[None, :]
        running = c[-1]
        for k in range(e - s):  # row k covers the top (s+k+1) genes of list 1
            if (s + k + 1) in gridset:
                cnt[row_out] = c[k]
                row_out += 1
    assert row_out == ng
    return grid, cnt


def rrho_neglog10p(grid, cnt, n):
    """-log10 hypergeometric enrichment p for every grid tile.

    scipy's hypergeom.sf(k) is P(X > k); enrichment P(X >= overlap) uses cnt-1.
    """
    ng = len(grid)
    logp = np.empty((ng, ng))
    for i in range(ng):
        logp[i, :] = hypergeom.logsf(np.maximum(cnt[i, :] - 1, 0), n, grid[i], grid)
    return -logp / np.log(10)


def corner_overlaps(o1, o2, n, thresholds):
    """Exact same/opposite-direction overlaps at top-t / bottom-t of each list."""
    rows = []
    for t in thresholds:
        top1, bot1 = set(o1[:t].tolist()), set(o1[n - t:].tolist())
        top2, bot2 = set(o2[:t].tolist()), set(o2[n - t:].tolist())
        for name, ov, k, j in (
            ("up-up",   len(top1 & top2), t,     t),
            ("up-down", len(top1 & bot2), t,     n - t),
            ("down-up", len(bot1 & top2), n - t, t),
            ("down-down", len(bot1 & bot2), n - t, n - t),
        ):
            exp = k * j / n
            p = hypergeom.sf(ov - 1, n, k, j)
            rows.append({"threshold_per_list": t, "quadrant": name, "overlap": ov,
                         "expected": round(exp, 1),
                         "fold_enrichment": round(ov / exp, 2),
                         "p_hypergeom": max(p, 1e-320)})
    return pd.DataFrame(rows)


def rrho_summary(stat1, stat2, n, step, thresholds):
    """All RRHO summary statistics for one pair of ranked lists."""
    o1, o2, r2o = rank_orders(stat1, stat2, n)
    grid, cnt = overlap_grid(r2o, n, step)
    rr = rrho_neglog10p(grid, cnt, n)
    mi, mj = np.unravel_index(rr.argmax(), rr.shape)
    corners = corner_overlaps(o1, o2, n, thresholds)
    out = {"max_neglog10p": rr.max(),
           "max_tile_1": int(grid[mi]), "max_tile_2": int(grid[mj])}
    for t in thresholds:
        c = corners[corners.threshold_per_list == t]
        out[f"upup_top{t}"] = int(c[c.quadrant == "up-up"].overlap.iloc[0])
        out[f"opposite_top{t}"] = int(c[c.quadrant.isin(["up-down", "down-up"])].overlap.sum())
    return out, grid, cnt, rr, corners


def plot_heatmap(rr, grid, n, label1, label2, outdir):
    fig, ax = plt.subplots(figsize=(8.5, 7))
    im = ax.imshow(rr, origin="upper", aspect="auto", cmap="YlGnBu",
                   norm=PowerNorm(gamma=0.35), extent=[0, n, 0, n],
                   interpolation="nearest")
    ax.plot([0, n], [0, n], color="0.35", lw=0.8, ls="--")
    ax.axhline(n / 2, color="white", lw=0.8)
    ax.axvline(n / 2, color="white", lw=0.8)
    ax.text(n * 0.03, n * 0.97, "both UP", color="white",
            fontsize=11, fontweight="bold")
    ax.text(n * 0.55, n * 0.97, f"{label1} up / {label2} down",
            color="black", fontsize=10)
    ax.text(n * 0.03, n * 0.05, f"{label1} down / {label2} up",
            color="black", fontsize=10)
    ax.text(n * 0.55, n * 0.05, "both DOWN", color="black",
            fontsize=11, fontweight="bold")
    mi, mj = np.unravel_index(rr.argmax(), rr.shape)
    ax.plot(grid[mj], grid[mi], marker="o", ms=7, mfc="none", mec="red", mew=1.5)
    ax.set_xlabel(f"{label2} vs control: genes ranked up \u2192 down")
    ax.set_ylabel(f"{label1} vs control: genes ranked up \u2192 down")
    ax.set_title(f"RRHO: {label1} vs {label2} ({n:,} shared genes)")
    ticks = np.arange(0, n + 1, 4000)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    cb = fig.colorbar(im, ax=ax, shrink=0.85)
    cb.set_label(r"$-\log_{10}$(hypergeometric $p$)")
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(outdir, f"rrho_heatmap.{ext}"), dpi=200)
    plt.close(fig)


# --------------------------------------------------------- directional overlap

def directional_overlap(t1, t2, n, fdr, label1, label2, outdir):
    """Overlap of DE genes (FDR < fdr) split by direction, with Fisher tests."""
    d1u = set(t1.loc[(t1.FDR < fdr) & (t1.log2FC > 0), "gene"])
    d1d = set(t1.loc[(t1.FDR < fdr) & (t1.log2FC < 0), "gene"])
    d2u = set(t2.loc[(t2.FDR < fdr) & (t2.log2FC > 0), "gene"])
    d2d = set(t2.loc[(t2.FDR < fdr) & (t2.log2FC < 0), "gene"])
    uu, dd = len(d1u & d2u), len(d1d & d2d)
    ud, du = len(d1u & d2d), len(d1d & d2u)
    de1, de2 = d1u | d1d, d2u | d2d
    shared = de1 & de2
    agree, disagree = uu + dd, ud + du
    p_agree = fisher_exact([[agree, len(de1) - agree],
                            [disagree, len(de1) - disagree]], alternative="greater").pvalue
    p_overlap = fisher_exact([[len(shared), len(de1) - len(shared)],
                              [len(de2) - len(shared), n - len(de1 | de2)]],
                             alternative="greater").pvalue

    counts = pd.DataFrame({
        "category": [f"DE {label1} (up)", f"DE {label1} (down)",
                     f"DE {label2} (up)", f"DE {label2} (down)",
                     "overlap up-up", "overlap down-down",
                     "overlap opposite (up-down)", "overlap opposite (down-up)"],
        "count": [len(d1u), len(d1d), len(d2u), len(d2d), uu, dd, ud, du]})
    counts.to_csv(os.path.join(outdir, "directional_overlap_counts.csv"), index=False)

    # per-gene table of shared DE genes with both lines' statistics
    stat = t1.merge(t2, on="gene", suffixes=(f"_{label1}", f"_{label2}"))
    stat = stat[stat.gene.isin(shared)].copy()
    stat["direction"] = np.where(
        (stat[f"log2FC_{label1}"] > 0) == (stat[f"log2FC_{label2}"] > 0),
        "concordant", "discordant")
    stat.to_csv(os.path.join(outdir, "directional_overlap_FDR05.csv"), index=False)

    print(f"Shared DE genes (FDR < {fdr}): {len(shared)} "
          f"({label1}: {len(de1)}, {label2}: {len(de2)}); "
          f"overlap Fisher p = {p_overlap:.3e}")
    print(f"Direction agreement: {agree} concordant vs {disagree} discordant; "
          f"Fisher p = {p_agree:.3e}")
    return stat


# ------------------------------------------------------------ permutation null

def permutation_null(X1, g1, X2, g2, n, step, thresholds, nperm, seed):
    """Empirical null: shuffle KO/control labels within each dataset."""
    rng = np.random.default_rng(seed)
    keys = (["max_neglog10p"] +
            [f"upup_top{t}" for t in thresholds] +
            [f"opposite_top{t}" for t in thresholds])
    recs = []
    for b in range(nperm):
        p1, p2 = rng.permutation(g1), rng.permutation(g2)
        s1 = signed_stat(*ttest_stats(X1, p1))
        s2 = signed_stat(*ttest_stats(X2, p2))
        summ, _, _, _, _ = rrho_summary(s1, s2, n, step, thresholds)
        recs.append(summ)
        if (b + 1) % 25 == 0 or b + 1 == nperm:
            print(f"  permutation {b + 1}/{nperm}")
    null = pd.DataFrame(recs)
    return null, keys


def ttest_stats(X, g):
    """Two-sample t-test per gene: returns (log2FC, p)."""
    t, p = ttest_ind(X[:, g == 1], X[:, g == 0], axis=1)
    lfc = X[:, g == 1].mean(1) - X[:, g == 0].mean(1)
    return lfc, p


def empirical_tests(real, null, keys, nperm):
    rows = []
    for key in keys:
        nv = null[key].values
        emp_p = (1 + (nv >= real[key]).sum()) / (nperm + 1)
        z = (real[key] - nv.mean()) / (nv.std() + 1e-12)
        rows.append({"statistic": key, "observed": real[key],
                     "null_mean": round(nv.mean(), 2),
                     "null_sd": round(nv.std(), 2),
                     "null_max": nv.max(),
                     "empirical_z": round(z, 2),
                     "empirical_p": emp_p})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--de1", required=True, help="DE table 1 (xlsx/csv/tsv)")
    ap.add_argument("--de2", required=True, help="DE table 2 (xlsx/csv/tsv)")
    ap.add_argument("--label1", default="Mutant1")
    ap.add_argument("--label2", default="Mutant2")
    ap.add_argument("--gene-col", default="geneID")
    ap.add_argument("--lfc-col", default="log2FC")
    ap.add_argument("--p-col", default="P.Value")
    ap.add_argument("--fdr-col", default="FDR")
    ap.add_argument("--ko-suffix", default="_KO",
                    help="suffix identifying per-sample KO log2CPM columns")
    ap.add_argument("--control-suffix", default="_control",
                    help="suffix identifying per-sample control log2CPM columns")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--step", type=int, default=50, help="RRHO grid step (genes)")
    ap.add_argument("--corner-thresholds", type=int, nargs="+",
                    default=[50, 100, 500, 1000])
    ap.add_argument("--nperm", type=int, default=200)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--outdir", default="rrho_results")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    t1_full = load_table(args.de1)
    t2_full = load_table(args.de2)
    t1 = prepare_table(t1_full, args, args.label1)
    t2 = prepare_table(t2_full, args, args.label2)

    merged = t1.merge(t2, on="gene", suffixes=(f"_{args.label1}", f"_{args.label2}"))
    n = len(merged)
    print(f"{args.label1}: {len(t1)} genes | {args.label2}: {len(t2)} genes | "
          f"shared universe: {n} genes")
    if n == 0:
        raise SystemExit("No shared genes between the two tables -- check gene ID formats.")

    # ---- observed RRHO (ranks from the supplied DE statistics)
    s1 = signed_stat(merged[f"log2FC_{args.label1}"], merged[f"P_{args.label1}"])
    s2 = signed_stat(merged[f"log2FC_{args.label2}"], merged[f"P_{args.label2}"])
    real, grid, cnt, rr, corners = rrho_summary(s1, s2, n, args.step,
                                                args.corner_thresholds)
    corners.to_csv(os.path.join(args.outdir, "rrho_quadrant_pvalues.csv"), index=False)
    plot_heatmap(rr, grid, n, args.label1, args.label2, args.outdir)
    print("RRHO heatmap and quadrant statistics written.")

    directional_overlap(t1, t2, n, args.fdr, args.label1, args.label2, args.outdir)

    # ---- permutation null (recomputed from per-sample log2CPM)
    # rebuild per-sample matrices aligned to the merged gene universe
    def sample_matrix(full, label):
        full = full.copy()
        full["_gene"] = full[args.gene_col].astype(str).str.split(".").str[0]
        full = (full.sort_values(args.p_col)
                    .drop_duplicates("_gene").set_index("_gene"))
        ko = sample_columns(full, args.ko_suffix)
        ct = sample_columns(full, args.control_suffix)
        if not ko or not ct:
            return None, None
        X = full.loc[merged["gene"], ko + ct].values.astype(float)
        g = np.array([1] * len(ko) + [0] * len(ct))
        return X, g

    X1, g1 = sample_matrix(t1_full, args.label1)
    X2, g2 = sample_matrix(t2_full, args.label2)
    if X1 is None or X2 is None:
        print("Per-sample log2CPM columns not found -- skipping permutation null.")
        return

    print(f"Running permutation null ({args.nperm} permutations)...")
    null, keys = permutation_null(X1, g1, X2, g2, n, args.step,
                                  args.corner_thresholds, args.nperm, args.seed)
    null.to_csv(os.path.join(args.outdir, "rrho_permutation_null_raw.csv"), index=False)
    tests = empirical_tests(real, null, keys, args.nperm)
    tests.to_csv(os.path.join(args.outdir, "rrho_permutation_null.csv"), index=False)

    print("\nPermutation test (observed vs label-permuted null):")
    print(tests.to_string(index=False))
    print("\nNOTE: genome-wide max-tile statistics (max_neglog10p) have a "
          "heavy-tailed null and are not recommended for inference; use the "
          "corner overlap statistics.")
    print(f"\nDone. All outputs in: {args.outdir}")


if __name__ == "__main__":
    main()
