"""15_resolvi_corrected_counts.py -- "non-imputing" resolVI-corrected counts for the panel genes, from an ALREADY TRAINED model (no retraining).
Method (Ergen & Yosef, Nat Methods 2026, Methods "Implementation"): corrected_count = observed_count * G / (G + R),
  G = rate of model_corrected (true expression only), R = rate of model_residuals (diffusion + background).
Unlike the continuous rates saved by 12_resolvi_run.py, a cell with an observed count of 0 stays 0.
Run in the Anaconda Prompt (env 'resolvi'):
  cd <repo root>      (outputs are read/written under out/<dataset>/<tag>/ relative to this folder)
  python scripts/15_resolvi_corrected_counts.py idc_130 resolvi_full
Output: out/<dataset>/<tag>/resolvi_counts_out.csv.gz  (raw_<gene>, cc_<gene>, plus cell metadata and raw_total)
"""
import sys, os, time
import numpy as np, pandas as pd, scipy.io, anndata as ad, torch, scvi

ds = sys.argv[1]; tag = sys.argv[2] if len(sys.argv) > 2 else "resolvi_full"
rd = os.path.join("out", ds, tag)
GENES11 = ["LDHA","LDHB","FASN","SCD","CD36","SQLE","LPL","PLIN1","PPARG","ALDH1A3","CAV1"]
print("torch", torch.__version__, "| cuda", torch.cuda.is_available(), "| scvi-tools", scvi.__version__)
scvi.settings.seed = 0

X = scipy.io.mmread(os.path.join(rd, "counts.mtx")).T.tocsr().astype(np.float32)   # cells x genes, raw counts
genes = [g.strip() for g in open(os.path.join(rd, "genes.txt"))]
cells = pd.read_csv(os.path.join(rd, "cells.csv"), dtype={"cell": str})
adata = ad.AnnData(X=X.copy(), obs=cells.set_index("cell"), var=pd.DataFrame(index=genes))
adata.layers["counts"] = X
adata.obsm["X_spatial"] = cells[["x", "y"]].to_numpy()

scvi.external.RESOLVI.setup_anndata(adata, labels_key="cell_type", layer="counts")
model = scvi.external.RESOLVI.load(os.path.join(rd, "model"), adata=adata)
print("model loaded:", model.is_trained)

def rate(site_model):
    s = model.sample_posterior(model=site_model, return_sites=["px_rate"],
                               summary_fun={"post_sample_q50": np.median}, num_samples=3, summary_frequency=30)
    return np.asarray(pd.DataFrame(s).T.loc["post_sample_q50", "px_rate"])

t0 = time.time()
G = rate(model.module.model_corrected); print("G", G.shape, "min", float(G.min()), "| minutes", round((time.time() - t0) / 60, 1))
R = rate(model.module.model_residuals);  print("R", R.shape, "min", float(R.min()), "| minutes", round((time.time() - t0) / 60, 1))

gi = [genes.index(g) for g in GENES11 if g in genes]
names = [g for g in GENES11 if g in genes]
out = cells[["cell", "cell_type", "compartment", "niche_class", "x", "y"]].copy()
out["raw_total"] = np.asarray(X.sum(1)).ravel()
for j, g in zip(gi, names):
    obs = np.asarray(X[:, j].todense()).ravel()
    frac = G[:, j] / (G[:, j] + R[:, j] + 1e-12)          # share of the expected count that is true expression
    out["raw_" + g] = obs
    out["cc_" + g] = obs * frac
    out["frac_" + g] = frac
    print(f"{g}: raw mean {obs.mean():.4f} | corrected mean {out['cc_'+g].mean():.4f} | zero-raw cells with corrected>0: {int(((obs==0)&(out['cc_'+g]>0)).sum())}")
out.to_csv(os.path.join(rd, "resolvi_counts_out.csv.gz"), index=False)
print("saved", os.path.join(rd, "resolvi_counts_out.csv.gz"))
