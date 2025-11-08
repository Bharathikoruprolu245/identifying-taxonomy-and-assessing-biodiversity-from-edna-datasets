#!/usr/bin/env python3
import pandas as pd
import argparse
from pathlib import Path
import yaml, json

COLS = ["qseqid","sacc","staxids","sscinames","pident","length","evalue","bitscore","qcovs"]

def load_registry(registry_path: Path):
    if registry_path.exists():
        return yaml.safe_load(registry_path.read_text())
    return {"version": None, "databases": {}, "meta": {}}

def read_blast(path: Path, source: str):
    df = pd.read_csv(path, sep="\t", header=None, names=COLS, dtype=str, low_memory=False)
    for c in ["pident","length","evalue","bitscore","qcovs"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["source"] = source
    return df

def apply_filters(df, min_pident, min_qcovs, max_evalue):
    m = (df["pident"] >= min_pident) & (df["qcovs"] >= min_qcovs) & (df["evalue"] <= max_evalue)
    return df[m].copy()

def pick_best(cat, priority):
    rank = {s:i for i,s in enumerate(priority)}
    cat["src_rank"] = cat["source"].map(rank).fillna(9999).astype(int)
    cat["cw_ident"] = (cat["pident"] * cat["qcovs"]) / 100.0
    cat = cat.sort_values(["qseqid","src_rank","cw_ident","bitscore","evalue"],
                          ascending=[True, True, False, False, True])
    best = cat.drop_duplicates(subset=["qseqid"], keep="first")
    return best

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run_dir", required=True)
    ap.add_argument("--registry", default="registry/db_registry.yaml")
    ap.add_argument("--m18S", required=True)
    ap.add_argument("--m28S", required=True)
    ap.add_argument("--r18S", required=True)
    ap.add_argument("--r28S", required=True)
    ap.add_argument("--min_pident", type=float, default=90.0)
    ap.add_argument("--min_qcovs", type=float, default=70.0)
    ap.add_argument("--max_evalue", type=float, default=1e-20)
    ap.add_argument("--priority", nargs="+", default=["marine_18S","marine_28S","fungal_18S","fungal_28S","SSU","LSU","ITS"])
    args = ap.parse_args()

    run_dir = Path(args.run_dir); run_dir.mkdir(parents=True, exist_ok=True)
    registry = load_registry(Path(args.registry))

    dfs = [
        read_blast(Path(args.m18S), "marine_18S"),
        read_blast(Path(args.m28S), "marine_28S"),
        read_blast(Path(args.r18S), "fungal_18S"),
        read_blast(Path(args.r28S), "fungal_28S"),
    ]
    cat = pd.concat(dfs, ignore_index=True)
    filt = apply_filters(cat, args.min_pident, args.min_qcovs, args.max_evalue)
    best = pick_best(filt, args.priority)

    out = best[["qseqid","sscinames","staxids","pident","qcovs","bitscore","evalue","source"]].copy()
    out = out.rename(columns={
        "qseqid": "centroid_id",
        "sscinames": "sci_name",
        "staxids": "taxid",
        "pident": "pct_identity",
        "qcovs": "qcovs_pct"
    })

    out_path = run_dir / "centroid_labels.csv"
    out.to_csv(out_path, index=False)

    report = {
        "n_input_rows": int(len(cat)),
        "n_passing": int(len(filt)),
        "n_labeled": int(len(out)),
        "thresholds": {"min_pident": args.min_pident, "min_qcovs": args.min_qcovs, "max_evalue": args.max_evalue},
        "priority": args.priority,
        "sources": {
            "marine_18S": str(Path(args.m18S)),
            "marine_28S": str(Path(args.m28S)),
            "fungal_18S": str(Path(args.r18S)),
            "fungal_28S": str(Path(args.r28S))
        },
        "registry_version": registry.get("version"),
    }
    (run_dir / "merge_report.json").write_text(json.dumps(report, indent=2))
    print(f"Wrote {out_path} with {len(out)} labels.")

if __name__ == "__main__":
    main()

