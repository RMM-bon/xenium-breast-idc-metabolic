"""12_resolvi_run.py -- train resolVI on the exported window and save corrected expression of the panel genes.
Run in the Anaconda Prompt (env 'resolvi'):
  cd <repo root>      (outputs are read/written under out/<dataset>/<tag>/ relative to this folder)
  python scripts/12_resolvi_run.py idc_130 [max_epochs] [subfolder, default resolvi]
Output: out/<dataset>/resolvi/resolvi_out.csv.gz (+ model folder).
"""
import sys, os, time
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, anndata as ad, torch, scvi

ds = sys.argv[1]; epochs = int(sys.argv[2]) if len(sys.argv) > 2 else 100
tag = sys.argv[3] if len(sys.argv) > 3 else "resolvi"
rd = os.path.join("out", ds, tag)
GENES11 = ["LDHA","LDHB","FASN","SCD","CD36","SQLE","LPL","PLIN1","PPARG","ALDH1A3","CAV1"]
print("torch", torch.__version__, "| cuda", torch.cuda.is_available(), "| scvi-tools", scvi.__version__)
scvi.settings.seed = 0

X = scipy.io.mmread(os.path.join(rd, "counts.mtx")).T.tocsr().astype(np.float32)   # cells x genes
genes = [g.strip() for g in open(os.path.join(rd, "genes.txt"))]
cells = pd.read_csv(os.path.join(rd, "cells.csv"), dtype={"cell": str})
adata = ad.AnnData(X=X.copy(), obs=cells.set_index("cell"), var=pd.DataFrame(index=genes))
adata.layers["counts"] = X
adata.obsm["X_spatial"] = cells[["x", "y"]].to_numpy()
print(adata)

scvi.external.RESOLVI.setup_anndata(adata, labels_key="cell_type", layer="counts")
model = scvi.external.RESOLVI(adata, semisupervised=True)
t0 = time.time(); model.train(max_epochs=epochs); print("training minutes:", round((time.time() - t0) / 60, 1))
model.save(os.path.join(rd, "model"), overwrite=True, save_anndata=False)

# corrected expression (median of posterior samples of px_rate), as in the scvi-tools resolVI tutorial
s = model.sample_posterior(model=model.module.model_corrected, return_sites=["px_rate"],
                           summary_fun={"post_sample_q50": np.median}, num_samples=3, summary_frequency=30)
corr = pd.DataFrame(s).T.loc["post_sample_q50", "px_rate"]
corr = np.asarray(corr)
print("corrected matrix", corr.shape)
# per-cell mixture proportions (true / diffusion / background)
m = model.sample_posterior(model=model.module.model_residuals, return_sites=["mixture_proportions"],
                           summary_fun={"post_sample_means": np.mean}, num_samples=3, summary_frequency=100)
mix = np.asarray(pd.DataFrame(m).T.loc["post_sample_means", "mixture_proportions"])
print("mixture", mix.shape)

gi = [genes.index(g) for g in GENES11 if g in genes]
out = cells[["cell", "cell_type", "compartment", "niche_class", "x", "y"]].copy()
out["raw_total"] = np.asarray(X.sum(1)).ravel(); out["corr_total"] = corr.sum(1)
for j, g in zip(gi, [GENES11[i] for i, g in enumerate(GENES11) if g in genes]):
    out["raw_" + g] = np.asarray(X[:, j].todense()).ravel(); out["corr_" + g] = corr[:, j]
for k, nme in enumerate(["mix_true", "mix_diffusion", "mix_background"][:mix.shape[1]]):
    out[nme] = mix[:, k]
out.to_csv(os.path.join(rd, "resolvi_out.csv.gz"), index=False)
print("saved", os.path.join(rd, "resolvi_out.csv.gz"))
