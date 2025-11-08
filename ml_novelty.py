#!/usr/bin/env python3
import argparse, json
from pathlib import Path
from Bio import SeqIO
import numpy as np
import pandas as pd
import umap
import hdbscan

def fcgr_vector(seq, k=6):
    # Map nucleotides to corners of unit square for FCGR
    corners = {'A': np.array([0.0,0.0]),
               'C': np.array([0.0,1.0]),
               'G': np.array([1.0,1.0]),
               'T': np.array([1.0,0.0])}
    # Initialize point and grid
    p = np.array([0.5,0.5])
    size = 2**k
    grid = np.zeros((size, size), dtype=np.float32)
    for ch in str(seq).upper():
        if ch not in corners: 
            continue
        p = (p + corners[ch]) / 2.0
        ix = min(int(p[0] * (size - 1)), size-1)
        iy = min(int(p[1] * (size - 1)), size-1)
        grid[iy, ix] += 1.0
    vec = grid.ravel()
    s = vec.sum()
    if s > 0: vec /= s
    return vec

def load_centroids_fasta(fasta_path, k=6, max_n=None):
    ids, X = [], []
    for i, rec in enumerate(SeqIO.parse(fasta_path, "fasta")):
        if max_n is not None and i >= max_n: break
        ids.append(rec.id.split()[0])
        X.append(fcgr_vector(rec.seq, k=k))
    X = np.vstack(X) if X else np.zeros((0, 4**k), dtype=np.float32)
    return ids, X

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run_dir", required=True)
    ap.add_argument("--centroids_fasta", required=True, help="Centroids FASTA used for labels")
    ap.add_argument("--labels_csv", required=True)
    ap.add_argument("--kmer", type=int, default=6)
    ap.add_argument("--min_cluster_size", type=int, default=10)
    ap.add_argument("--min_samples", type=int, default=None)
    ap.add_argument("--umap_n_neighbors", type=int, default=15)
    ap.add_argument("--umap_min_dist", type=float, default=0.1)
    args = ap.parse_args()

    run_dir = Path(args.run_dir); run_dir.mkdir(parents=True, exist_ok=True)

    ids, X = load_centroids_fasta(args.centroids_fasta, k=args.kmer)
    if X.shape[0] == 0:
        raise SystemExit("No sequences loaded for embeddings.")

    # UMAP for visualization
    reducer = umap.UMAP(n_neighbors=args.umap_n_neighbors, min_dist=args.umap_min_dist, metric="euclidean", random_state=42)
    Z2 = reducer.fit_transform(X)

    # HDBSCAN clustering + outlier scores
    clusterer = hdbscan.HDBSCAN(min_cluster_size=args.min_cluster_size,
                                min_samples=args.min_samples,
                                metric="euclidean",
                                cluster_selection_method="eom",
                                prediction_data=True)
    cluster_labels = clusterer.fit_predict(X)
    outlier_scores = clusterer.outlier_scores_


    emb = pd.DataFrame({
        "centroid_id": ids,
        "umap_x": Z2[:,0],
        "umap_y": Z2[:,1],
        "cluster": cluster_labels,
        "outlier_score": outlier_scores
    })

    lab = pd.read_csv(args.labels_csv)
    # Weak BLAST flag: low identity or coverage
    lab["weak_blast"] = (lab["pct_identity"] < 90) | (lab["qcovs_pct"] < 70)
    merged = lab.merge(emb, on="centroid_id", how="left")

    # Novelty candidates: high outlier or no cluster (-1) or weak BLAST
    nov = merged[(merged["cluster"] == -1) | (merged["outlier_score"] > 0.9) | (merged["weak_blast"])]
    nov = nov.sort_values(["outlier_score","pct_identity"], ascending=[False, True])

    # Save artifacts
    emb_path = run_dir / "embeddings_umap_hdbscan.csv"
    nov_path = run_dir / "novelty_candidates.csv"
    merged.to_csv(emb_path, index=False)
    nov.to_csv(nov_path, index=False)

    # Small report
    report = {
        "n_embedded": int(len(emb)),
        "n_clusters": int(len(set([c for c in cluster_labels if c!=-1]))),
        "n_noise": int((cluster_labels == -1).sum()),
        "novelty_candidates": int(len(nov)),
        "params": {
            "kmer": args.kmer,
            "umap": {"n_neighbors": args.umap_n_neighbors, "min_dist": args.umap_min_dist},
            "hdbscan": {"min_cluster_size": args.min_cluster_size, "min_samples": args.min_samples}
        }
    }
    (run_dir / "ml_report.json").write_text(json.dumps(report, indent=2))
    print(f"Wrote {emb_path} and {nov_path}. Report: {report}")

if __name__ == "__main__":
    main()

