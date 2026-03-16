import os, sys
import numpy as np
import pandas as pd
import scanpy as sc

PROCESSED_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "processed")
os.makedirs(PROCESSED_DIR, exist_ok=True)

# Five esophageal dysmotility-relevant signatures
ESOPHAGEAL_SIGNATURES = {
    "smooth_muscle_atrophy": [
        "MYH11", "SMTN", "MYLK", "CNN1", "DES", "ACTG2", "LMOD1",
        "SORBS1", "PDLIM3", "CFL2", "TPM2", "MYL9"
    ],
    "fibrosis": [
        "COL1A1", "COL1A2", "COL3A1", "FN1", "TGFB1", "TGFB2",
        "ACTA2", "POSTN", "COMP", "THBS1", "CCN2", "SERPINE1"
    ],
    "enteric_nervous_dysfunction": [
        "S100B", "PLP1", "SOX10", "GFAP", "NCAM1", "ELAVL4",
        "NRXN1", "NRXN3", "GDNF", "GFRA1", "RET", "NOS1"
    ],
    "vasculopathy_ischemia": [
        "HIF1A", "VEGFA", "EGLN1", "LDHA", "SLC2A1", "BNIP3",
        "HMOX1", "NOS3", "THBD", "VWF", "PECAM1", "EDN1"
    ],
    "inflammation_immune": [
        "IL6", "IL1B", "TNF", "CXCL8", "CCL2", "STAT3",
        "NFKB1", "ICAM1", "VCAM1", "CD68", "PTPRC", "IFNG"
    ],
}

def score_signatures(adata, signatures, cluster_key="leiden"):
    clusters = sorted(adata.obs[cluster_key].unique(), key=lambda x: int(x))
    cluster_scores = {sig: [] for sig in signatures}
    for sig_name, genes in signatures.items():
        present = [g for g in genes if g in adata.var_names]
        missing = [g for g in genes if g not in adata.var_names]
        if missing:
            print("  " + sig_name + ": " + str(len(present)) + "/" + str(len(genes)) + " genes found")
        else:
            print("  " + sig_name + ": all " + str(len(genes)) + " genes found")
        if not present:
            adata.obs["score_" + sig_name] = 0.0
            for _ in clusters:
                cluster_scores[sig_name].append(0.0)
            continue
        e = adata[:, present].X
        if hasattr(e, "toarray"):
            e = e.toarray()
        cell_scores = np.array(e.mean(axis=1)).flatten()
        adata.obs["score_" + sig_name] = cell_scores
        for cl in clusters:
            mask = adata.obs[cluster_key] == cl
            cluster_scores[sig_name].append(float(cell_scores[mask].mean()))
    df = pd.DataFrame(cluster_scores, index=clusters)
    df.index.name = "cluster"
    return adata, df

def score_by_cell_type(adata, signatures, cell_type_key="cell_type"):
    rows = []
    for ct in adata.obs[cell_type_key].unique():
        mask = adata.obs[cell_type_key] == ct
        row = {"cell_type": ct, "n_cells": int(mask.sum())}
        for sig in signatures:
            col = "score_" + sig
            row[sig] = round(float(adata.obs.loc[mask, col].mean()), 4) \
                       if col in adata.obs.columns else 0.0
        rows.append(row)
    return pd.DataFrame(rows).sort_values("n_cells", ascending=False)

def main():
    print("=" * 60)
    print("ESOPHAGEAL DYSMOTILITY CREST PIPELINE")
    print("Script 04: Signature Scoring")
    print("=" * 60)
    in_path = os.path.join(PROCESSED_DIR, "adata_annotated.h5ad")
    if not os.path.exists(in_path):
        print("ERROR:", in_path, "not found. Run 03_annotate_clusters.py first.")
        sys.exit(1)
    print("\n[1/4] Loading annotated object...")
    adata = sc.read_h5ad(in_path)
    print("  Loaded:", adata.n_obs, "cells x", adata.n_vars, "genes")
    if "norm_log" in adata.layers:
        adata.X = adata.layers["norm_log"]
    else:
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
    print("\n[2/4] Scoring esophageal dysmotility signatures...")
    adata, score_df = score_signatures(adata, ESOPHAGEAL_SIGNATURES)
    # Primary score = smooth muscle atrophy + fibrosis (core dysmotility mechanisms)
    score_df["esophageal_primary_score"] = (
        score_df.get("smooth_muscle_atrophy", 0) + score_df.get("fibrosis", 0))
    score_df["esophageal_composite_score"] = score_df[
        [c for c in ESOPHAGEAL_SIGNATURES if c in score_df.columns]].sum(axis=1)
    top_clusters = score_df.nlargest(3, "esophageal_primary_score")
    print("\n  Top 3 pro-dysmotility clusters:")
    for cl, row in top_clusters.iterrows():
        ct = adata.obs.loc[adata.obs["leiden"] == str(cl), "cell_type"].values[0] \
             if "cell_type" in adata.obs.columns else "unknown"
        print("    Cluster", cl, "(" + ct + "): SMA=" +
              str(round(row.get("smooth_muscle_atrophy", 0), 4)) +
              ", fibrosis=" + str(round(row.get("fibrosis", 0), 4)))
    print("\n[3/4] Scores by cell type...")
    if "cell_type" in adata.obs.columns:
        subtype_scores = score_by_cell_type(adata, ESOPHAGEAL_SIGNATURES)
        print(subtype_scores.round(4).to_string(index=False))
    else:
        subtype_scores = pd.DataFrame()
    print("\n[4/4] Saving...")
    adata.uns["pro_esophageal_clusters"] = top_clusters.index.tolist()
    out_path = os.path.join(PROCESSED_DIR, "adata_scored.h5ad")
    adata.write_h5ad(out_path)
    score_df.to_csv(os.path.join(PROCESSED_DIR, "signature_scores.csv"))
    if not subtype_scores.empty:
        subtype_scores.to_csv(os.path.join(PROCESSED_DIR, "signature_scores_bytype.csv"), index=False)
    print("\n" + "=" * 60)
    print("Script 04 complete. ->", out_path)
    print("=" * 60)

if __name__ == "__main__":
    main()
