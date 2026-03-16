import os, sys, glob
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

PROCESSED_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "processed")
RAW_H5_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "raw", "GSE138669")
os.makedirs(PROCESSED_DIR, exist_ok=True)

QC_MIN_GENES = 200
QC_MIN_CELLS = 3
QC_MAX_MITO_PCT = 20.0
N_HVG = 4000
N_DEV_SAMPLES = None  # None = all 22; set to 2 for dev run

# Smooth muscle cell, myofibroblast, and enteric glia markers
SMC_MARKERS = ["ACTA2", "MYH11", "CNN1", "TAGLN", "MYLK", "SMTN", "DES"]
MYO_MARKERS = ["ACTA2", "TAGLN", "CNN1", "POSTN", "FAP", "THY1"]
ENS_MARKERS = ["S100B", "PLP1", "SOX10", "GFAP", "NCAM1"]
ALL_SMOOTH_MARKERS = list(dict.fromkeys(SMC_MARKERS + MYO_MARKERS + ENS_MARKERS))
SMOOTH_EXPR_THRESHOLD = 0.5
SMOOTH_MIN_MARKERS = 1

def find_h5_samples(h5_dir, n_samples=None):
    h5_files = sorted(glob.glob(os.path.join(h5_dir, "*_feature_bc_matrix.h5")))
    if not h5_files:
        print("ERROR: No .h5 files found in", h5_dir)
        sys.exit(1)
    samples = [(os.path.basename(f).replace("raw_feature_bc_matrix.h5", "").rstrip("_"), f)
               for f in h5_files]
    if n_samples:
        samples = samples[:n_samples]
    print("  Found", len(samples), ".h5 files")
    return samples

def load_10x_h5(h5_path, sample_id):
    adata = sc.read_10x_h5(h5_path)
    adata.var_names_make_unique()
    sc.pp.filter_cells(adata, min_counts=1)
    adata.obs["sample"] = sample_id
    adata.obs_names = [sample_id + "_" + bc for bc in adata.obs_names]
    return adata

def apply_qc(adata):
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    n_before = adata.n_obs
    sc.pp.filter_cells(adata, min_genes=QC_MIN_GENES)
    sc.pp.filter_genes(adata, min_cells=QC_MIN_CELLS)
    adata = adata[adata.obs["pct_counts_mt"] < QC_MAX_MITO_PCT].copy()
    print("  QC:", n_before, "->", adata.n_obs, "cells")
    return adata

def isolate_smooth_muscle_cells(adata):
    adata_norm = adata.copy()
    sc.pp.normalize_total(adata_norm, target_sum=1e4)
    sc.pp.log1p(adata_norm)
    present = [m for m in ALL_SMOOTH_MARKERS if m in adata_norm.var_names]
    missing = [m for m in ALL_SMOOTH_MARKERS if m not in adata_norm.var_names]
    if missing:
        print("  Missing markers:", missing)
    print("  Using", len(present), "markers:", present)
    expr = adata_norm[:, present].X
    if hasattr(expr, "toarray"):
        expr = expr.toarray()
    n_expressed = (expr > SMOOTH_EXPR_THRESHOLD).sum(axis=1)
    mask = n_expressed >= SMOOTH_MIN_MARKERS

    def mean_score(markers):
        m2 = [m for m in markers if m in adata_norm.var_names]
        if not m2:
            return np.zeros(adata.n_obs)
        e = adata_norm[:, m2].X
        if hasattr(e, "toarray"):
            e = e.toarray()
        return np.array(e.mean(axis=1)).flatten()

    smc_score = mean_score(SMC_MARKERS)
    myo_score = mean_score(MYO_MARKERS)
    ens_score = mean_score(ENS_MARKERS)

    adata.obs["smc_score"] = smc_score
    adata.obs["myofibroblast_score"] = myo_score
    adata.obs["ens_score"] = ens_score
    adata.obs["n_smooth_markers"] = n_expressed
    adata.obs["putative_smooth"] = mask

    scores = np.stack([smc_score, myo_score, ens_score], axis=1)
    labels = np.array(["smc", "myofibroblast", "enteric_glia"])
    prelim = np.where(~np.array(mask), "non-smooth", labels[scores.argmax(axis=1)])
    adata.obs["smooth_subtype_prelim"] = prelim

    adata_smooth = adata[mask].copy()
    n_smc = (adata_smooth.obs["smooth_subtype_prelim"] == "smc").sum()
    n_myo = (adata_smooth.obs["smooth_subtype_prelim"] == "myofibroblast").sum()
    n_ens = (adata_smooth.obs["smooth_subtype_prelim"] == "enteric_glia").sum()
    print("  Smooth muscle subset:", adata_smooth.n_obs,
          "(", n_smc, "SMC,", n_myo, "myofibroblast,", n_ens, "enteric glia)")
    print("  Excluded:", adata.n_obs - adata_smooth.n_obs)
    return adata_smooth

def select_hvg(adata):
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["norm_log"] = adata.X.copy()
    sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat_v3",
                                 layer="counts", batch_key="sample", subset=False)
    print("  Selected", adata.var["highly_variable"].sum(), "HVGs")
    return adata

def main():
    print("=" * 60)
    print("ESOPHAGEAL DYSMOTILITY CREST PIPELINE")
    print("Script 01: Load, QC, Smooth Muscle Isolation")
    print("=" * 60)
    print("\n[1/5] Finding .h5 files...")
    samples = find_h5_samples(RAW_H5_DIR, n_samples=N_DEV_SAMPLES)
    print("\n[2/5] Loading .h5 files...")
    adatas = {}
    for sid, h5_path in samples:
        print("  Loading", sid, "...", end=" ", flush=True)
        try:
            a = load_10x_h5(h5_path, sid)
            adatas[sid] = a
            print(a.n_obs, "cells x", a.n_vars, "genes")
        except Exception as e:
            print("ERROR:", e)
    if not adatas:
        print("ERROR: No samples loaded.")
        sys.exit(1)
    print("\n  Concatenating", len(adatas), "samples...")
    adata = sc.concat(list(adatas.values()), join="outer", fill_value=0)
    adata.layers["counts"] = (sp.csr_matrix(adata.X)
                               if not sp.issparse(adata.X) else adata.X.copy())
    print("  Combined:", adata.n_obs, "cells x", adata.n_vars, "genes")
    print("\n[3/5] QC filtering...")
    adata_qc = apply_qc(adata)
    adata_qc.write_h5ad(os.path.join(PROCESSED_DIR, "esophageal_qc.h5ad"))
    pd.DataFrame([{"sample": s, "n_cells": a.n_obs} for s, a in adatas.items()]).to_csv(
        os.path.join(PROCESSED_DIR, "qc_summary.csv"), index=False)
    print("\n[4/5] Isolating smooth muscle / myofibroblast cells...")
    adata_smooth = isolate_smooth_muscle_cells(adata_qc)
    if adata_smooth.n_obs < 50:
        print("WARNING: Very few smooth muscle cells. Lowering SMOOTH_EXPR_THRESHOLD may help.")
    print("\n[5/5] Selecting HVGs...")
    adata_smooth = select_hvg(adata_smooth)
    out_path = os.path.join(PROCESSED_DIR, "adata_smooth.h5ad")
    adata_smooth.write_h5ad(out_path)
    print("\n" + "=" * 60)
    print("Script 01 complete.")
    print("  QC:", adata_qc.n_obs, "cells")
    print("  Smooth muscle subset:", adata_smooth.n_obs, "cells ->", out_path)
    print("=" * 60)

if __name__ == "__main__":
    main()
