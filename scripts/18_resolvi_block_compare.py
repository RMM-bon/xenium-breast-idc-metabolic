"""18_resolvi_block_compare.py -- block-level core-vs-interface comparison on observed and resolVI-corrected counts (Supplementary Table S6).

Takes the per-cell file written by 15_resolvi_corrected_counts.py and repeats the block-level paired test of 04_block_stats.R
on (i) the observed counts and (ii) the count-preserving resolVI-corrected counts:
  * epithelial cells in the epithelial core or interface niche only;
  * log-normalised expression = log1p(count / raw_total * 1e4), with raw_total = observed counts per cell over the whole panel
    (the same size factor for observed and corrected counts, as in Seurat NormalizeData);
  * 500-um blocks, >= 10 cells per class in a block, paired blocks only;
  * block-median difference of the block means (interface minus core), paired Wilcoxon signed-rank test (normal approximation),
    Benjamini-Hochberg q across all testable state-gene comparisons (same convention as 04_block_stats.R).
Run from the repository root:
  python scripts/18_resolvi_block_compare.py idc_130 [tag, default resolvi_full]
Input : out/<dataset>/<tag>/resolvi_counts_out.csv.gz
Output: out/<dataset>/<tag>/resolvi_nonimputing_vs_raw_blocks.csv
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ds = sys.argv[1] if len(sys.argv) > 1 else "idc_130"
tag = sys.argv[2] if len(sys.argv) > 2 else "resolvi_full"
rd = os.path.join("out", ds, tag)
BLOCK_UM, MIN_CELLS = 500, 10
GENES11 = ["LDHA", "LDHB", "FASN", "SCD", "CD36", "SQLE", "LPL", "PLIN1", "PPARG", "ALDH1A3", "CAV1"]


def bh(p):
    """Benjamini-Hochberg adjustment of the non-missing p values (missing stay missing)."""
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    order = np.argsort(pv)
    adj = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(len(pv))
    out[order] = np.minimum(adj, 1.0)
    q[ok] = out
    return q


def block_test(d, col):
    """d: cells of one state with columns block, cls, <col>. Returns (n paired blocks, median difference, p)."""
    g = d.groupby(["block", "cls"])[col].agg(["sum", "size"]).unstack("cls")
    ok = (g[("size", "core")].fillna(0) >= MIN_CELLS) & (g[("size", "interface")].fillna(0) >= MIN_CELLS)
    g = g[ok]
    n = len(g)
    if n == 0:
        return 0, np.nan, np.nan
    mc = g[("sum", "core")] / g[("size", "core")]
    mi = g[("sum", "interface")] / g[("size", "interface")]
    diff = (mi - mc).to_numpy()
    med = float(np.median(diff))
    p = np.nan
    if n >= 5 and np.any(diff != 0):                      # R: wilcox.test(paired, exact = FALSE) drops zero differences
        p = float(wilcoxon(diff, zero_method="wilcox", correction=True, method="approx").pvalue)
    return n, med, p


cells = pd.read_csv(os.path.join(rd, "resolvi_counts_out.csv.gz"))
epi = cells[(cells["compartment"] == "epithelial") & cells["niche_class"].isin(["core", "interface"])].copy()
epi["cls"] = epi["niche_class"]
epi["block"] = (np.floor(epi["x"] / BLOCK_UM).astype(int).astype(str) + " " +
                np.floor(epi["y"] / BLOCK_UM).astype(int).astype(str))
genes = [g for g in GENES11 if "raw_" + g in epi.columns]
size = epi["raw_total"].to_numpy()
for g in genes:
    epi["lo_" + g] = np.log1p(epi["raw_" + g].to_numpy() / size * 1e4)       # observed
    epi["lc_" + g] = np.log1p(epi["cc_" + g].to_numpy() / size * 1e4)        # corrected

rows = []
for state in sorted(epi["cell_type"].unique()):
    d = epi[epi["cell_type"] == state]
    for g in genes:
        n, m_raw, p_raw = block_test(d, "lo_" + g)
        n2, m_cc, p_cc = block_test(d, "lc_" + g)
        rows.append(dict(state=state, gene=g, n_blocks_paired=n, med_raw=m_raw, p_raw=p_raw,
                         med_corrected=m_cc, p_corrected=p_cc))
res = pd.DataFrame(rows)
res["q_raw"] = bh(res["p_raw"])
res["q_corrected"] = bh(res["p_corrected"])
out = os.path.join(rd, "resolvi_nonimputing_vs_raw_blocks.csv")
res.to_csv(out, index=False)
print("testable comparisons:", int(res["p_raw"].notna().sum()), "of", len(res))
print("saved", out)
