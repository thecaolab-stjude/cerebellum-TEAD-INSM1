#!/usr/bin/env python3
"""
ATAC-seq concordance analysis between two KO experiments (RRHO2 with rank-permutation null).

Reproduces: cross-KO concordance of differential chromatin accessibility
(Insm1 KO vs Ctrl and TEAD KO vs Ctrl), at (1) merged union-peak region level and
(2) gene level (most significant peak per closest gene), using Rank-Rank Hypergeometric
Overlap (RRHO/RRHO2) statistics. Because per-sample signals are unavailable, significance
is calibrated with a rank-permutation null: the log2FC ranks of one dataset are permuted
1,000 times and the maximum RRHO statistic recomputed, giving an empirical p-value.
Also produces a concordant-element callset (q < 0.05 in both KOs, by direction) and an
ATAC-vs-RNA-seq gene-level overlay if RNA tables are provided.

Inputs
  --insm1   ATAC differential peaks table (xlsx/tsv) with columns:
            Region, log2FC, q.value, chr, start, end, Closest_Gene, FeatureAssignment
  --tead    second ATAC differential peaks table, same columns
  --rna-insm1, --rna-tead  (optional) RNA-seq DE tables with columns geneSymbol, log2FC, FDR
  --out     output directory (default: ./atac_concordance_output)
  --n-perms number of rank permutations (default 1000)
  --seed    RNG seed (default 42)
  --grid    number of rank thresholds per axis in the RRHO grid (default 200)
  --qthresh FDR threshold for the concordant callset (default 0.05)
  --smoke   reduced permutation count for a fast self-test (ignored if --n-perms given)

Outputs (under --out)
  tables/  rrho2_summary.tsv
           shared_union_regions.tsv.gz
           differential_peaks_concordant_q<q>.tsv.gz
           gene_level_accessibility_log2FC.tsv.gz
           atac_vs_rna_gene_level.tsv        (if RNA tables given)
  figures/ rrho2_fold_enrichment.png/.svg, permutation_null.png/.svg,
           log2fc_scatter.png/.svg, feature_class_counts.png/.svg,
           rrho2_region_heatmap.png/.svg, rrho2_gene_heatmap.png/.svg

Requires: pandas, numpy, scipy, openpyxl, matplotlib
"""

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, norm

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = ["Liberation Sans", "Arimo", "DejaVu Sans"]
plt.rcParams["svg.fonttype"] = "none"


# --------------------------------------------------------------------------- #
# Input handling
# --------------------------------------------------------------------------- #
def load_table(path):
    """Load a differential peaks table (xlsx single sheet or text-delimited)."""
    if path.lower().endswith((".xlsx", ".xlsm")):
        df = pd.read_excel(path, sheet_name=0)
    else:
        sep = "\t" if path.lower().endswith((".tsv", ".txt")) else ","
        df = pd.read_csv(path, sep=sep)
    df.columns = [c.strip() for c in df.columns]
    df["chr"] = df["chr"].astype(str)
    df["start"] = df["start"].astype(np.int64)
    df["end"] = df["end"].astype(np.int64)
    need = {"log2FC", "q.value", "chr", "start", "end"}
    missing = need - set(df.columns)
    if missing:
        sys.exit(f"ERROR: {path} is missing required columns: {sorted(missing)}")
    df = df.drop_duplicates(subset=["chr", "start", "end"])
    if (df["end"] <= df["start"]).any():
        sys.exit("ERROR: intervals with end <= start found")
    return df


def load_rna(path):
    if path.lower().endswith((".xlsx", ".xlsm")):
        df = pd.read_excel(path, sheet_name=0)
    else:
        sep = "\t" if path.lower().endswith((".tsv", ".txt")) else ","
        df = pd.read_csv(path, sep=sep)
    df.columns = [c.strip() for c in df.columns]
    return df[["geneSymbol", "log2FC", "FDR"]].rename(
        columns={"log2FC": "rna_fc", "FDR": "rna_q"}).dropna()


# --------------------------------------------------------------------------- #
# Union-region construction (merges the two peak sets; 1 bp overlap rule)
# --------------------------------------------------------------------------- #
def sweep_groups(allp):
    """Group peaks per chromosome into merged union regions.

    Returns (group-id series aligned to allp, region table chr/start/end/ugrp).
    Every input interval falls entirely within exactly one union region.
    """
    gids, regs = [], []
    for c, g in allp.groupby("chr", sort=True):
        g = g.sort_values(["start", "end"])
        s = g["start"].to_numpy()
        e = g["end"].to_numpy()
        gid = np.zeros(len(g), dtype=np.int64)
        starts, ends = [s[0]], [e[0]]
        cur_end, k = e[0], 0
        for i in range(1, len(g)):
            if s[i] > cur_end:
                k += 1
                starts.append(s[i])
                ends.append(e[i])
            else:
                ends[-1] = max(ends[-1], e[i])
            cur_end = max(cur_end, e[i])
            gid[i] = k
        gids.append(pd.Series(gid, index=g.index, name="ugrp"))
        regs.append(pd.DataFrame({"chr": c, "start": starts, "end": ends,
                                  "ugrp": np.arange(len(starts))}))
    return pd.concat(gids).sort_index(), pd.concat(regs, ignore_index=True)


def build_shared_regions(ins, tea):
    """Union regions with per-dataset log2FC/q.value (most significant peak per region)."""
    allp = pd.concat([ins[["chr", "start", "end", "log2FC", "q.value"]].assign(src="ins"),
                      tea[["chr", "start", "end", "log2FC", "q.value"]].assign(src="tea")],
                     ignore_index=True)
    gids, ureg = sweep_groups(allp)
    allp["ugrp"] = gids
    allp["uid"] = allp["chr"].astype(str) + "|" + allp["ugrp"].astype(str)
    ureg["uid"] = ureg["chr"].astype(str) + "|" + ureg["ugrp"].astype(str)

    allp["absfc"] = allp["log2FC"].abs()
    allp = allp.sort_values(["q.value", "absfc"], ascending=[True, False])
    piv = allp.pivot_table(index="uid", columns="src", values="log2FC", aggfunc="first")
    qpiv = allp.pivot_table(index="uid", columns="src", values="q.value", aggfunc="first")
    reg = ureg.set_index("uid").join(piv[["ins", "tea"]]).join(qpiv.add_prefix("q_"))
    shared = reg.dropna(subset=["ins", "tea"])

    # annotations (closest gene / feature class), preferring the Insm1 call
    ann_all = pd.concat([ins[["chr", "start", "end", "log2FC", "q.value",
                              "Closest_Gene", "FeatureAssignment"]].assign(src="ins"),
                         tea[["chr", "start", "end", "log2FC", "q.value",
                              "Closest_Gene", "FeatureAssignment"]].assign(src="tea")],
                        ignore_index=True)
    ann_all["absfc"] = ann_all["log2FC"].abs()
    gids2, _ = sweep_groups(ann_all)
    ann_all["uid"] = ann_all["chr"].astype(str) + "|" + gids2.astype(str)
    anns = {}
    for src, suffix in [("ins", "_ins"), ("tea", "_tea")]:
        a = (ann_all[ann_all.src == src]
             .sort_values(["q.value", "absfc"], ascending=[True, False])
             .drop_duplicates("uid")
             .set_index("uid")[["Closest_Gene", "FeatureAssignment"]]
             .rename(columns={"Closest_Gene": f"gene{suffix}",
                              "FeatureAssignment": f"feat{suffix}"}))
        anns[src] = a
    shared = shared.join(anns["ins"]).join(anns["tea"])
    shared["Closest_Gene"] = shared["gene_ins"].fillna(shared["gene_tea"])
    shared["FeatureAssignment"] = shared["feat_ins"].fillna(shared["feat_tea"])
    return shared.reset_index(), allp


# --------------------------------------------------------------------------- #
# RRHO2 core
# --------------------------------------------------------------------------- #
def rank_desc(x):
    n = len(x)
    r = np.empty(n)
    r[np.argsort(-x, kind="stable")] = np.arange(n)
    return r


def overlap_matrix(rA, rB, grid):
    """K[i,j] = number of items ranked in the top grid[i] of A and top grid[j] of B."""
    G = len(grid)
    dA = np.digitize(rA, grid)
    dB = np.digitize(rB, grid)
    H = np.bincount(dA * G + dB, minlength=G * G).reshape(G, G)
    return H.cumsum(0).cumsum(1)


def rrho_quadrants(fcA, fcB, grid):
    """Exact hypergeometric -log10(p) matrices for the two concordant quadrants."""
    n = len(fcA)
    Ig = np.repeat(grid[None, :], len(grid), 0)
    Jg = np.repeat(grid[:, None], len(grid), 1)
    out = {}
    for quad, (sa, sb) in {"up_up": (1, 1), "down_down": (-1, -1)}.items():
        rA = rank_desc(sa * fcA)
        rB = rank_desc(sb * fcB)
        K = overlap_matrix(rA, rB, grid)
        M = -hypergeom.logsf(np.maximum(K - 1, 0), n, Ig, Jg) / np.log(10)
        M = np.where(np.isfinite(M), M, 1e6)  # cap underflowing tails
        out[quad] = {"M": M, "K": K, "max": float(M.max()), "rA": rA, "rB": rB}
    return out


def quadrant_max_exact(fcB_vals, rA, grid, n):
    """Fast permutation statistic: normal approximation locates the peak cell,
    exact hypergeometric tail evaluated at that cell."""
    rB = rank_desc(fcB_vals)
    K = overlap_matrix(rA, rB, grid)
    Ig = np.repeat(grid[None, :], len(grid), 0)
    Jg = np.repeat(grid[:, None], len(grid), 1)
    mu = Ig * Jg / n
    var = Ig * (Jg / n) * (1 - Jg / n) * (n - Ig) / (n - 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (K - 0.5 - mu) / np.sqrt(var)
        M = -norm.logsf(z) / np.log(10)
    a = np.unravel_index(np.nanargmax(M), M.shape)
    k = int(K[a])
    if k <= mu[a]:
        return 0.0
    e = -hypergeom.logsf(k - 1, n, grid[a[0]], grid[a[1]]) / np.log(10)
    return float(e) if np.isfinite(e) else 1e6


def permutation_null(fcA, fcB, grid, n_perms, seed):
    """Rank-permutation null for the max RRHO statistic over concordant quadrants."""
    rng = np.random.default_rng(seed)
    n = len(fcA)
    rA_up = rank_desc(fcA)
    rA_dn = rank_desc(-fcA)
    stats = np.empty(n_perms)
    t0 = time.time()
    for p in range(n_perms):
        fp = rng.permutation(fcB)
        stats[p] = max(quadrant_max_exact(fp, rA_up, grid, n),
                       quadrant_max_exact(-fp, rA_dn, grid, n))
        if (p + 1) % 100 == 0:
            print(f"  permutation {p + 1}/{n_perms} ({time.time() - t0:.0f}s)", flush=True)
    return stats


# --------------------------------------------------------------------------- #
# Main analysis
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--insm1", required=True, help="Insm1 KO ATAC differential peaks table")
    ap.add_argument("--tead", required=True, help="TEAD KO ATAC differential peaks table")
    ap.add_argument("--rna-insm1", default=None, help="optional RNA-seq table for Insm1 KO")
    ap.add_argument("--rna-tead", default=None, help="optional RNA-seq table for TEAD KO")
    ap.add_argument("--out", default="./atac_concordance_output")
    ap.add_argument("--n-perms", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--grid", type=int, default=200)
    ap.add_argument("--qthresh", type=float, default=0.05)
    ap.add_argument("--smoke", action="store_true", help="fast self-test (50 permutations)")
    args = ap.parse_args()
    n_perms = 50 if args.smoke else args.n_perms

    tdir = os.path.join(args.out, "tables")
    fdir = os.path.join(args.out, "figures")
    os.makedirs(tdir, exist_ok=True)
    os.makedirs(fdir, exist_ok=True)

    print("Loading ATAC tables ...", flush=True)
    ins = load_table(args.insm1)
    tea = load_table(args.tead)
    print(f"  Insm1 peaks: {len(ins):,} | TEAD peaks: {len(tea):,}")

    print("Building merged union regions ...", flush=True)
    shared, _ = build_shared_regions(ins, tea)
    n = len(shared)
    print(f"  union regions measured in both: {n:,}")

    fcA = shared["ins"].to_numpy()
    fcB = shared["tea"].to_numpy()
    grid = np.unique(np.linspace(100, n, args.grid).astype(int))

    print("Region-level RRHO2 ...", flush=True)
    res = rrho_quadrants(fcA, fcB, grid)
    for q in ("up_up", "down_down"):
        print(f"  {q}: max -log10(p) = {res[q]['max']:.1f}")
    print("Rank-permutation null (regions) ...", flush=True)
    perm_stats = permutation_null(fcA, fcB, grid, n_perms, args.seed)
    obs_r = max(res["up_up"]["max"], res["down_down"]["max"])
    emp_r = (1 + (perm_stats >= obs_r).sum()) / (n_perms + 1)
    rho_r = pd.Series(fcA).corr(pd.Series(fcB), method="spearman")
    print(f"  null max = {perm_stats.max():.2f} | empirical p = {emp_r:.4g} | Spearman rho = {rho_r:.3f}")

    print("Gene-anchored RRHO2 ...", flush=True)
    ins_g = (ins.assign(absfc=ins["log2FC"].abs())
             .sort_values(["q.value", "absfc"], ascending=[True, False])
             .drop_duplicates("Closest_Gene").set_index("Closest_Gene")[["log2FC", "q.value"]])
    tea_g = (tea.assign(absfc=tea["log2FC"].abs())
             .sort_values(["q.value", "absfc"], ascending=[True, False])
             .drop_duplicates("Closest_Gene").set_index("Closest_Gene")[["log2FC", "q.value"]])
    genes = ins_g.join(tea_g, lsuffix="_ins", rsuffix="_tea", how="inner").dropna()
    ng = len(genes)
    fcAg = genes["log2FC_ins"].to_numpy()
    fcBg = genes["log2FC_tea"].to_numpy()
    gridg = np.unique(np.linspace(10, ng, min(args.grid, 150)).astype(int))
    gres = rrho_quadrants(fcAg, fcBg, gridg)
    perm_g = permutation_null(fcAg, fcBg, gridg, n_perms, args.seed + 1)
    obs_g = max(gres["up_up"]["max"], gres["down_down"]["max"])
    emp_g = (1 + (perm_g >= obs_g).sum()) / (n_perms + 1)
    rho_g = pd.Series(fcAg).corr(pd.Series(fcBg), method="spearman")
    for q in ("up_up", "down_down"):
        print(f"  gene {q}: max -log10(p) = {gres[q]['max']:.1f}")
    print(f"  null max = {perm_g.max():.2f} | empirical p = {emp_g:.4g} | Spearman rho = {rho_g:.3f}")

    print("Concordant callset ...", flush=True)
    qi = shared["q_ins"] < args.qthresh
    qt = shared["q_tea"] < args.qthresh
    sig = qi & qt
    same = np.sign(shared["ins"]) == np.sign(shared["tea"])
    direction = np.where(~sig, "not_sig",
                         np.where(same & (shared["ins"] > 0), "up_up",
                                  np.where(same & (shared["ins"] < 0), "down_down", "anti")))
    shared["direction"] = direction
    counts = shared.loc[sig, "direction"].value_counts().to_dict()
    print(f"  q < {args.qthresh} in both: {sig.sum():,} | up_up {counts.get('up_up', 0):,} | "
          f"down_down {counts.get('down_down', 0):,} | anti {counts.get('anti', 0):,}")

    # ---------------- ATAC vs RNA overlay (optional) ----------------
    if args.rna_insm1 or args.rna_tead:
        rows = []
        for fac, rna_path, acol, qcol in [
                ("Insm1", args.rna_insm1, "log2FC_ins", "q.value_ins"),
                ("TEAD", args.rna_tead, "log2FC_tea", "q.value_tea")]:
            if not rna_path:
                continue
            rna = load_rna(rna_path)
            m = genes.join(rna.set_index("geneSymbol"), how="inner").dropna()
            rho = m[[acol, "rna_fc"]].corr(method="spearman").iloc[0, 1]
            sigb = (m[qcol] < args.qthresh) & (m["rna_q"] < args.qthresh)
            same = np.sign(m[acol]) == np.sign(m["rna_fc"])
            print(f"  ATAC vs RNA {fac}: {len(m):,} genes | Spearman = {rho:.3f} | "
                  f"sig both {sigb.sum():,} (same dir {(sigb & same).sum():,}, "
                  f"opposite {(sigb & ~same).sum():,})")
            mm = m.reset_index().rename(columns={"Closest_Gene": "gene", acol: "atac_log2FC",
                                                 qcol: "atac_q"})
            mm["factor"] = fac
            rows.append(mm[["factor", "gene", "atac_log2FC", "atac_q", "rna_fc", "rna_q"]])
        if rows:
            pd.concat(rows, ignore_index=True).to_csv(
                os.path.join(tdir, "atac_vs_rna_gene_level.tsv"), sep="\t", index=False)

    # ---------------- tables ----------------
    ren = {"ins": "log2FC_Insm1KO", "tea": "log2FC_TEADKO",
           "q_ins": "q_Insm1KO", "q_tea": "q_TEADKO"}
    shared[["chr", "start", "end", "ins", "tea", "q_ins", "q_tea", "direction",
            "Closest_Gene", "FeatureAssignment"]].rename(columns=ren).to_csv(
        os.path.join(tdir, "shared_union_regions.tsv.gz"), sep="\t", index=False)
    qtag = str(args.qthresh).replace(".", "")
    shared[shared.direction != "not_sig"].rename(columns=ren).to_csv(
        os.path.join(tdir, f"differential_peaks_concordant_q{qtag}.tsv.gz"),
        sep="\t", index=False)
    genes.rename(columns={"log2FC_ins": "log2FC_Insm1KO", "log2FC_tea": "log2FC_TEADKO",
                          "q.value_ins": "q_Insm1KO", "q.value_tea": "q_TEADKO"}).to_csv(
        os.path.join(tdir, "gene_level_accessibility_log2FC.tsv.gz"), sep="\t")
    summary = pd.DataFrame([
        {"level": "region", "n_tested": n, "spearman": round(rho_r, 3),
         "max_log10p_upup": res["up_up"]["max"], "max_log10p_downdown": res["down_down"]["max"],
         "permutation_null_max": perm_stats.max(), "empirical_p": emp_r,
         "n_permutations": n_perms, "callset_up_up": counts.get("up_up", 0),
         "callset_down_down": counts.get("down_down", 0), "callset_anti": counts.get("anti", 0)},
        {"level": "gene", "n_tested": ng, "spearman": round(rho_g, 3),
         "max_log10p_upup": gres["up_up"]["max"], "max_log10p_downdown": gres["down_down"]["max"],
         "permutation_null_max": perm_g.max(), "empirical_p": emp_g,
         "n_permutations": n_perms, "callset_up_up": "", "callset_down_down": "",
         "callset_anti": ""},
    ])
    summary.to_csv(os.path.join(tdir, "rrho2_summary.tsv"), sep="\t", index=False)

    # ---------------- figures ----------------
    def fold(fm_quad, n_items):
        Ig = np.repeat(grid_x[None, :], len(grid_x), 0)
        Jg = np.repeat(grid_x[:, None], len(grid_x), 1)
        return fm_quad / (Ig * Jg / n_items)

    # region-level fold enrichment
    grid_x = grid
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), constrained_layout=True)
    for ax, quad, title in [(axes[0], "up_up", "Open-up (up/up)"),
                            (axes[1], "down_down", "Closed-down (down/down)")]:
        F = np.clip(fold(res[quad]["K"], n), 1, 20)
        g = grid / 1000
        im = ax.imshow(F.T, origin="lower", aspect="auto", cmap="Reds",
                       extent=[g[0], g[-1], g[0], g[-1]], vmin=1, vmax=20)
        ax.set_xlabel("Top-k regions, Insm1 KO (thousands)")
        ax.set_ylabel("Top-k regions, TEAD KO (thousands)")
        ax.set_title(f"{title}: max -log10 p = {res[quad]['max']:.0f}")
    fig.colorbar(im, ax=axes, label="Overlap fold enrichment over chance (capped at 20x)", shrink=0.8)
    fig.savefig(os.path.join(fdir, "rrho2_fold_enrichment.png"), dpi=300)
    fig.savefig(os.path.join(fdir, "rrho2_fold_enrichment.svg"))
    plt.close(fig)

    # permutation null
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), constrained_layout=True)
    for ax, null, obs, ttl in [(axes[0], perm_stats, obs_r, f"Region level ({n:,} regions)"),
                               (axes[1], perm_g, obs_g, f"Gene level ({ng:,} genes)")]:
        ax.hist(np.clip(null, 0, 10), bins=40, color="#75A025", edgecolor="white")
        ax.axvline(min(obs, 12), color="#FF9400", lw=2)
        ax.set_xlabel("Max RRHO -log10(p), concordant quadrants")
        ax.set_ylabel("Permutations")
        ax.set_title(f"{ttl}\nobserved = {obs:.0f}; null max = {null.max():.1f}")
    fig.savefig(os.path.join(fdir, "permutation_null.png"), dpi=300)
    fig.savefig(os.path.join(fdir, "permutation_null.svg"))
    plt.close(fig)

    # scatter
    fig, ax = plt.subplots(figsize=(4.5, 4.2), constrained_layout=True)
    ax.hexbin(fcA, fcB, gridsize=80, cmap="viridis", bins="log", mincnt=1)
    lim = [min(fcA.min(), fcB.min()), max(fcA.max(), fcB.max())]
    ax.plot(lim, lim, color="#FF9400", lw=1, ls="--")
    ax.set_xlabel("Insm1 KO log2FC accessibility")
    ax.set_ylabel("TEAD KO log2FC accessibility")
    ax.set_title(f"Shared regions (Spearman rho = {rho_r:.2f})")
    fig.colorbar(ax.collections[0], ax=ax, label="Regions (log10 count)", shrink=0.85)
    fig.savefig(os.path.join(fdir, "log2fc_scatter.png"), dpi=300)
    fig.savefig(os.path.join(fdir, "log2fc_scatter.svg"))
    plt.close(fig)

    # feature class counts
    ct = pd.crosstab(shared.loc[sig, "FeatureAssignment"], shared.loc[sig, "direction"])
    ct = ct[[c for c in ["up_up", "down_down", "anti"] if c in ct.columns]]
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    ct.plot(kind="bar", ax=ax, color=["#0279EE", "#FD9BED", "#E9ED4C"][: len(ct.columns)])
    ax.set_ylabel(f"Regions (q < {args.qthresh} in both KOs)")
    ax.set_xlabel("")
    ax.set_title("Concordant vs anti-concordant differential peaks")
    ax.tick_params(axis="x", rotation=30)
    for lab in ax.get_xticklabels():
        lab.set_ha("right")
    ax.legend(title="")
    fig.savefig(os.path.join(fdir, "feature_class_counts.png"), dpi=300)
    fig.savefig(os.path.join(fdir, "feature_class_counts.svg"))
    plt.close(fig)

    print("Done. Outputs in", args.out)


if __name__ == "__main__":
    main()
