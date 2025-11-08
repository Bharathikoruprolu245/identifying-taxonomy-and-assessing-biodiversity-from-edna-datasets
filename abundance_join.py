#!/usr/bin/env python3
import re, argparse, json
from pathlib import Path
import pandas as pd

SIZE_RE = re.compile(r";size=(\d+)")

def parse_sizes_fasta(fasta_path: Path):
    sizes = {}
    with fasta_path.open() as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line.strip()[1:]
            centroid_id = header.split()[0]
            m = SIZE_RE.search(header)
            size = int(m.group(1)) if m else 1
            sizes[centroid_id] = sizes.get(centroid_id, 0) + size
    return sizes

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run_dir", required=True)
    ap.add_argument("--labels_csv", required=True)
    ap.add_argument("--fasta_counts", required=True, help="Derep or centroid FASTA with ;size=")
    ap.add_argument("--library_size", type=int, default=None)
    args = ap.parse_args()

    run_dir = Path(args.run_dir)
    sizes = parse_sizes_fasta(Path(args.fasta_counts))
    lab = pd.read_csv(args.labels_csv)

    lab["abundance"] = lab["centroid_id"].map(sizes).fillna(0).astype(int)

    total = sum(sizes.values())
    if args.library_size:
        denom = args.library_size
    else:
        denom = total if total > 0 else 1
    lab["rel_abundance"] = lab["abundance"] / denom

    out_full = run_dir / "clusters_with_labels_abundance.csv"
    lab.to_csv(out_full, index=False)

    top25 = lab.sort_values("abundance", ascending=False).head(25)
    out_top = run_dir / "top25_marine_clusters.csv"
    top25.to_csv(out_top, index=False)

    metrics = {
        "total_reads": int(total),
        "n_labeled": int(len(lab)),
        "n_with_reads": int((lab["abundance"] > 0).sum()),
        "richness_labeled": int(lab["taxid"].notna().sum())
    }
    (run_dir / "abundance_metrics.json").write_text(json.dumps(metrics, indent=2))
    print(f"Wrote {out_full} and {out_top}. Metrics: {metrics}")

if __name__ == "__main__":
    main()

