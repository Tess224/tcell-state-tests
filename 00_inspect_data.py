#!/usr/bin/env python3
"""Step 0: inspect the Cytoimmgen .h5ad files before any analysis.

Usage:
    python 00_inspect_data.py /path/to/folder_with_h5ad_files

Read-only: it never modifies the data. Saves inspect_report.txt.
Requires: pip install anndata numpy pandas scipy
"""
import glob
import io
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

CHECK_GENES = {
    "identity/activation markers": [
        "CD4", "CCR7", "SELL", "PTPRC", "IL2RA", "CD69", "MKI67", "MYC", "IL2", "IFNG", "FOXP3",
    ],
    "mitochondria / OXPHOS": [
        "ATP5F1A", "ATP5F1B", "NDUFA4", "COX6A1", "COX7C", "UQCRB", "SDHB", "CYCS",
    ],
    "ER stress / protein folding": [
        "HSPA5", "XBP1", "DDIT3", "ATF4", "ATF6", "HSP90B1", "PDIA3", "CALR",
    ],
    "translation / ribosome": ["RPL3", "RPL13", "RPS6", "RPS18", "EEF1A1", "EIF4A1"],
    "lysosome / proteasome": ["LAMP1", "CTSD", "PSMA1", "PSMB5", "PSMD1"],
}

KEYWORDS = {
    "donor": ["donor", "individual", "sample", "subject"],
    "cell type": ["cell_type", "celltype", "naive", "memory", "type", "subset"],
    "time": ["time", "stim", "activ", "hour"],
}

buf = io.StringIO()


def p(*args):
    text = " ".join(str(a) for a in args)
    print(text)
    buf.write(text + "\n")


def guess_columns(obs):
    guesses = {}
    for label, words in KEYWORDS.items():
        guesses[label] = [c for c in obs.columns if any(w in c.lower() for w in words)]
    return guesses


def inspect_x(adata, n_rows=500):
    n = min(n_rows, adata.n_obs)
    sample = adata.X[:n]
    if sp.issparse(sample):
        vals = sample.data
        dense = sample.toarray()
    else:
        dense = np.asarray(sample)
        vals = dense.ravel()
    p("  X storage:", "sparse" if sp.issparse(sample) else "dense", "| dtype:", dense.dtype)
    if vals.size == 0:
        p("  X sample is empty")
        return
    p("  X sample min/max:", float(vals.min()), "/", float(vals.max()))
    is_int = bool(np.allclose(vals, np.round(vals)))
    p("  looks like raw integer counts:", is_int)
    if vals.min() < 0:
        p("  NOTE: negative values -> data looks scaled / z-scored")
    elif not is_int:
        sums = np.expm1(dense).sum(axis=1)
        p("  mean row-sum after expm1 (log-normalized ~ target size, e.g. 10000):",
          round(float(sums.mean()), 1))


def inspect_obs(obs):
    p("  obs columns:", list(obs.columns))
    for col in obs.columns:
        series = obs[col]
        n_unique = series.nunique(dropna=True)
        if n_unique <= 30:
            counts = series.value_counts(dropna=False).head(15)
            p(f"   - {col} ({series.dtype}, {n_unique} unique): " + "; ".join(f"{k}={v}" for k, v in counts.items()))
        elif pd.api.types.is_numeric_dtype(series):
            p(f"   - {col} (numeric): min={series.min():.4g} max={series.max():.4g} mean={series.mean():.4g}")
        else:
            p(f"   - {col} ({series.dtype}, {n_unique} unique values)")


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    folder = sys.argv[1]
    files = sorted(glob.glob(os.path.join(folder, "*.h5ad")))
    if not files:
        print(f"No .h5ad files found in {folder}")
        sys.exit(1)

    gene_sets = {}
    obs_cols = {}
    for path in files:
        name = os.path.basename(path)
        p("=" * 70)
        p("FILE:", name, f"({os.path.getsize(path) / 1e6:.1f} MB)")
        try:
            adata = ad.read_h5ad(path, backed="r")
        except Exception as err:
            p("  could not open:", repr(err))
            continue
        p("  shape (cells x genes):", adata.n_obs, "x", adata.n_vars)
        p("  first genes:", list(adata.var_names[:5]))
        layer_names = [k for k in adata.layers.keys() if k]
        p("  layers:", layer_names or "none", "| raw present:", adata.raw is not None)
        p("  obsm keys:", list(adata.obsm.keys()), "| uns keys:", list(adata.uns.keys())[:10])
        inspect_x(adata)
        inspect_obs(adata.obs)
        p("  guessed columns -> ", guess_columns(adata.obs))
        gene_sets[name] = set(adata.var_names)
        obs_cols[name] = set(adata.obs.columns)
        adata.file.close()

    if len(gene_sets) > 1:
        p("=" * 70)
        p("CROSS-FILE CHECKS")
        shared = set.intersection(*gene_sets.values())
        union = set.union(*gene_sets.values())
        p("  genes shared by ALL files:", len(shared), "| genes in any file:", len(union))
        p("  obs columns shared by all files:", sorted(set.intersection(*obs_cols.values())))

    p("=" * 70)
    p("GENE COVERAGE FOR LATER ANALYSES (present in how many files)")
    for label, genes in CHECK_GENES.items():
        row = [f"{g}:{sum(g in gs for gs in gene_sets.values())}/{len(gene_sets)}" for g in genes]
        p(f"  {label}: " + " ".join(row))

    with open("inspect_report.txt", "w") as fh:
        fh.write(buf.getvalue())
    p("\nSaved inspect_report.txt - paste it back to Claude.")


if __name__ == "__main__":
    main()
