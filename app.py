from fastapi import FastAPI, UploadFile, File, Form, HTTPException
from fastapi.responses import JSONResponse, FileResponse
from uuid import uuid4
from pathlib import Path
import shutil
import json
import yaml
import subprocess
import sys

app = FastAPI(title="eDNA API", version="0.1.0")

BASE = Path(__file__).resolve().parent
RUNS_DIR = BASE / "runs"
RUNS_DIR.mkdir(parents=True, exist_ok=True)

# Load registry (if present)
REGISTRY_PATH = BASE / "registry" / "db_registry.yaml"
if REGISTRY_PATH.exists():
    REGISTRY = yaml.safe_load(REGISTRY_PATH.read_text())
else:
    REGISTRY = {"version": None, "databases": {}, "meta": {}}

# In-memory status; for prod use DB/Redis
RUNS = {}

@app.get("/registry")
def get_registry():
    return REGISTRY

@app.get("/")
def root():
    return {"service": "eDNA API", "version": "0.1.0"}

@app.get("/download/{run_id}/{filename}")
def download(run_id: str, filename: str):
    path = RUNS_DIR / run_id / filename
    if not path.exists():
        raise HTTPException(status_code=404, detail="File not found")
    return FileResponse(path)

def run_cmd(args):
    try:
        subprocess.check_call(args)
    except subprocess.CalledProcessError as e:
        raise HTTPException(status_code=500, detail=f"Pipeline step failed: {e}")

def run_pipeline(run_dir: Path, registry_path: Path, marker: str):
    """
    Prototype pipeline:
      - Step 4: merge_labels.py (uses precomputed BLAST outputs mounted under /dbs/blastn_outputs)
      - Step 5: abundance_join.py (uses centroids FASTA under /dbs/centroids)
      - Step 6: ml_novelty.py
      - Step 7: report_generator.py
    For demo, we assume m18S panel inputs exist; extend mapping by marker as needed.
    """
    # Map required files (adjust/extend by marker if desired)
    panel_files = {
        "m18S": Path("/dbs/blastn_outputs/centroids_m18S_vs_m18Sdb.txt"),
        "m28S": Path("/dbs/blastn_outputs/centroids_m28S_vs_m28Sdb.txt"),
        "r18S": Path("/dbs/blastn_outputs/centroids_18Sref_vs_18Sdb.txt"),
        "r28S": Path("/dbs/blastn_outputs/centroids_28Sref_vs_28Sdb.txt"),
    }
    centroids_fasta = Path("/dbs/centroids/all_centroids.fasta")


    # Validate presence of inputs
    missing = [p for p in list(panel_files.values()) + [centroids_fasta] if not p.exists()]
    if missing:
        msg = "Missing required inputs: " + ", ".join(str(p) for p in missing)
        raise HTTPException(status_code=500, detail=msg)

    # Step 4
    run_cmd([
        sys.executable, "merge_labels.py",
        "--run_dir", str(run_dir),
        "--registry", str(registry_path),
        "--m18S", str(panel_files["m18S"]),
        "--m28S", str(panel_files["m28S"]),
        "--r18S", str(panel_files["r18S"]),
        "--r28S", str(panel_files["r28S"]),
    ])

    # Step 5
    run_cmd([
        sys.executable, "abundance_join.py",
        "--run_dir", str(run_dir),
        "--labels_csv", str(run_dir / "centroid_labels.csv"),
        "--fasta_counts", str(centroids_fasta),
    ])

    # Step 6
    run_cmd([
        sys.executable, "ml_novelty.py",
        "--run_dir", str(run_dir),
        "--centroids_fasta", str(centroids_fasta),
        "--labels_csv", str(run_dir / "centroid_labels.csv"),
        "--kmer", "6", "--min_cluster_size", "10", "--umap_n_neighbors", "15", "--umap_min_dist", "0.1",
    ])

    # Step 7
    run_cmd([
        sys.executable, "report_generator.py",
        "--run_dir", str(run_dir),
    ])

@app.post("/runs")
async def create_run(
    file: UploadFile = File(...),
    station: str = Form(default=""),
    depth: str = Form(default=""),
    marker: str = Form(default="18S")
):
    # Basic validation
    if not file.filename.lower().endswith((".fa", ".fna", ".fasta")):
        raise HTTPException(status_code=400, detail="Upload a FASTA (.fa/.fna/.fasta)")

    # Prepare run dir
    run_id = str(uuid4())
    run_dir = RUNS_DIR / run_id
    run_dir.mkdir(parents=True, exist_ok=True)

    # Save input
    fasta_path = run_dir / "input.fasta"
    with fasta_path.open("wb") as out:
        shutil.copyfileobj(file.file, out)

    # Save metadata
    meta = {"run_id": run_id, "station": station, "depth": depth, "marker": marker}
    (run_dir / "metadata.json").write_text(json.dumps(meta, indent=2))

    # Snapshot registry
    (run_dir / "db_registry_snapshot.yaml").write_text(yaml.safe_dump(REGISTRY, sort_keys=False))

    # Track status
    RUNS[run_id] = {"status": "running", "artifacts": {}, "meta": meta}

    # Run pipeline inline for prototype
    try:
        run_pipeline(run_dir, REGISTRY_PATH, marker)
        RUNS[run_id]["status"] = "completed"
        RUNS[run_id]["artifacts"] = {
            "report": "report.md",
            "summary_stats": "summary_stats.csv",
            "summary_top25": "summary_top25.csv",
            "labels": "centroid_labels.csv",
            "abundance": "clusters_with_labels_abundance.csv",
            "embeddings": "embeddings_umap_hdbscan.csv",
            "novelty": "novelty_candidates.csv"
        }
    except HTTPException as e:
        RUNS[run_id]["status"] = "failed"
        RUNS[run_id]["error"] = e.detail
        raise
    except Exception as e:
        RUNS[run_id]["status"] = "failed"
        RUNS[run_id]["error"] = str(e)
        raise HTTPException(status_code=500, detail=f"Pipeline error: {e}")

    return {"run_id": run_id}

@app.get("/runs/{run_id}/status")
def status(run_id: str):
    data = RUNS.get(run_id)
    if not data:
        raise HTTPException(status_code=404, detail="run_id not found")
    return JSONResponse(data)

@app.get("/runs/{run_id}/results")
def results(run_id: str):
    run_dir = RUNS_DIR / run_id
    if not run_dir.exists():
        raise HTTPException(status_code=404, detail="run_id not found")
    artifacts = {
        "report": str(run_dir / "report.md"),
        "summary_stats": str(run_dir / "summary_stats.csv"),
        "summary_top25": str(run_dir / "summary_top25.csv"),
        "labels": str(run_dir / "centroid_labels.csv"),
        "abundance": str(run_dir / "clusters_with_labels_abundance.csv"),
        "embeddings": str(run_dir / "embeddings_umap_hdbscan.csv"),
        "novelty": str(run_dir / "novelty_candidates.csv"),
    }
    return {"run_id": run_id, "artifacts": artifacts}

