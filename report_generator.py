#!/usr/bin/env python3
import argparse, json, yaml
from pathlib import Path
import pandas as pd

def safe_load(path, loader):
    if not path.exists(): return None
    try:
        return loader(path.read_text())
    except Exception:
        return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run_dir", required=True)
    args = ap.parse_args()
    run = Path(args.run_dir)

    meta = safe_load(run / "metadata.json", lambda s: json.loads(s)) or {}
    reg  = safe_load(run / "db_registry_snapshot.yaml", lambda s: yaml.safe_load(s)) or {}
    labels = pd.read_csv(run / "centroid_labels.csv") if (run / "centroid_labels.csv").exists() else pd.DataFrame()
    abund  = pd.read_csv(run / "clusters_with_labels_abundance.csv") if (run / "clusters_with_labels_abundance.csv").exists() else pd.DataFrame()
    top25  = pd.read_csv(run / "top25_marine_clusters.csv") if (run / "top25_marine_clusters.csv").exists() else pd.DataFrame()
    mlrep  = safe_load(run / "ml_report.json", lambda s: json.loads(s)) or {}
    emb    = pd.read_csv(run / "embeddings_umap_hdbscan.csv") if (run / "embeddings_umap_hdbscan.csv").exists() else pd.DataFrame()
    nov    = pd.read_csv(run / "novelty_candidates.csv") if (run / "novelty_candidates.csv").exists() else pd.DataFrame()
    abmet  = safe_load(run / "abundance_metrics.json", lambda s: json.loads(s)) or {}

    # Quick stats
    stats = {
        "run_id": meta.get("run_id"),
        "station": meta.get("station"),
        "depth": meta.get("depth"),
        "marker": meta.get("marker"),
        "n_labels": int(len(labels)) if not labels.empty else 0,
        "n_with_reads": int((abund["abundance"] > 0).sum()) if not abund.empty else 0,
        "total_reads": int(abmet.get("total_reads", 0)),
        "n_clusters": int(mlrep.get("n_clusters", 0)),
        "n_noise": int(mlrep.get("n_noise", 0)),
        "novelty_candidates": int(mlrep.get("novelty_candidates", 0)),
        "registry_version": reg.get("version"),
    }

    # Save stats CSV
    pd.DataFrame([stats]).to_csv(run / "summary_stats.csv", index=False)

    # A minimal top taxa summary
    taxa_cols = ["sci_name","taxid","abundance","pct_identity","qcovs_pct","source"]
    taxa_tbl = abund[taxa_cols].sort_values("abundance", ascending=False).head(25) if not abund.empty else pd.DataFrame(columns=taxa_cols)
    taxa_tbl.to_csv(run / "summary_top25.csv", index=False)

    # Render report.md
    lines = []
    lines.append(f"# eDNA Run Report")
    lines.append("")
    lines.append(f"- Run ID: {stats['run_id']}")
    lines.append(f"- Station: {stats['station']} | Depth: {stats['depth']} | Marker: {stats['marker']}")
    lines.append(f"- Registry version: {stats['registry_version']}")
    lines.append("")
    lines.append("## Counts and labels")
    lines.append(f"- Total reads: {stats['total_reads']}")
    lines.append(f"- Labeled centroids: {stats['n_labels']}")
    lines.append(f"- Centroids with reads: {stats['n_with_reads']}")
    lines.append("")
    lines.append("## Clustering and novelty")
    lines.append(f"- HDBSCAN clusters: {stats['n_clusters']}")
    lines.append(f"- Noise (outliers): {stats['n_noise']}")
    lines.append(f"- Novelty candidates: {stats['novelty_candidates']}")
    lines.append("")
    if not taxa_tbl.empty:
        lines.append("## Top 25 by abundance")
        lines.append("")
        lines.append(taxa_tbl.to_markdown(index=False))
        lines.append("")
    if not nov.empty:
        lines.append("## Novelty candidates (first 25)")
        lines.append("")
        lines.append(nov.head(25)[["centroid_id","sci_name","pct_identity","qcovs_pct","outlier_score","cluster","source"]].to_markdown(index=False))
        lines.append("")
    (run / "report.md").write_text("\n".join(lines))
    print(f"Wrote {run/'report.md'}, {run/'summary_stats.csv'}, and {run/'summary_top25.csv'}")

if __name__ == "__main__":
    main()

