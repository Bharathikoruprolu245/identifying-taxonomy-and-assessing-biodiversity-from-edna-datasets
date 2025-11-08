import os
import io
import requests
import pandas as pd
import streamlit as st

# Configuration (environment variables expected from Docker Compose)
API = os.environ.get("API", "http://api:8000")
RUNSDIR = os.environ.get("RUNSDIR", "/app/runs")

# Add this:
DOWNLOAD_HOST = "http://localhost:8000"

# Helpers
def list_completed_runs(root: str, limit: int = 50):
    items = []
    try:
        for name in os.listdir(root):
            rid = name.strip()
            p = os.path.join(root, rid)
            if not os.path.isdir(p):
                continue
            have = {
                "report": os.path.exists(os.path.join(p, "report.md")),
                "stats": os.path.exists(os.path.join(p, "summary_stats.csv")),
                "top25": os.path.exists(os.path.join(p, "summary_top25.csv")),
            }
            if all(have.values()):
                try:
                    mtime = max(
                        os.path.getmtime(os.path.join(p, f))
                        for f in ["report.md", "summary_stats.csv", "summary_top25.csv"]
                    )
                except Exception:
                    mtime = 0
                items.append({"run_id": rid, "mtime": mtime})
    except Exception:
        pass
    items.sort(key=lambda x: x["mtime"], reverse=True)
    return items[:limit]

# UI config
st.set_page_config(page_title="eDNA Analysis", layout="wide")
st.title("eDNA Analysis")

# State
if "run_id" not in st.session_state:
    st.session_state["run_id"] = None
if "last_status" not in st.session_state:
    st.session_state["last_status"] = None
if "submission_state" not in st.session_state:
    st.session_state["submission_state"] = "idle"  # can be idle, processing, done, error

# Submission form
with st.form("upload"):
    f = st.file_uploader("Upload FASTA", type=["fa", "fna", "fasta"])
    c1, c2, c3 = st.columns(3)
    with c1:
        station = st.text_input("Station", "S1")
    with c2:
        depth = st.text_input("Depth", "2000m")
    with c3:
        marker = st.selectbox("Marker", ["18S", "28S", "mixed"], index=2)

    # Disable submit button when processing
    submitted = st.form_submit_button("Run analysis", disabled=(st.session_state.get("submission_state") == "processing"))

if submitted:
    if not f:
        st.error("Please choose a FASTA file")
    else:
        try:
            st.session_state["submission_state"] = "processing"
            with st.spinner("Submitting and processing… This can take a few minutes. Please wait."):
                files = {"file": (f.name, f.getvalue())}
                data = {"station": station, "depth": depth, "marker": marker}
                r = requests.post(f"{API}/runs", files=files, data=data, timeout=1800)
            if r.ok:
                rid = r.json().get("run_id")
                if not rid:
                    st.session_state["submission_state"] = "error"
                    st.error(f"API response missing run_id: {r.text}")
                else:
                    st.session_state["run_id"] = rid
                    st.session_state["last_status"] = None
                    st.session_state["submission_state"] = "done"
                    st.success(f"Run started: {rid}")
            else:
                st.session_state["submission_state"] = "error"
                st.error(f"Submission failed: {r.status_code} {r.text}")
        except Exception as e:
            st.session_state["submission_state"] = "error"
            st.error(f"Submission error: {e}")
else:
    if st.session_state.get("submission_state") == "processing":
        st.info("File submission received and processing. Please wait until the current analysis finishes.")

st.divider()
st.subheader("Run status and results")

# Recent runs panel (filesystem)
st.caption("Recent runs")
recent = list_completed_runs(RUNSDIR)
if recent:
    opts = [r["run_id"] for r in recent]
    q = st.text_input("Search run_id", "", key="rid_search").strip()
    filtered = [o for o in opts if q.lower() in o.lower()] if q else opts
    pick = st.selectbox("Completed run_ids", filtered, index=0 if filtered else None, key="rid_pick")
    cols = st.columns(2)
    with cols[0]:
        if st.button("Load selected run"):
            st.session_state["run_id"] = pick
            st.session_state["last_status"] = {"status": "completed"}
            st.success(f"Loaded run: {pick}")
    with cols[1]:
        if st.button("Refresh list"):
            st.experimental_rerun()
else:
    st.info("No completed runs found in the mounted runs directory.")

# Manual run_id override
rid_override = st.text_input(
    "Use existing run_id",
    st.session_state.get("run_id") or "",
    key="rid_override",
).strip()
rid = rid_override or st.session_state.get("run_id")

colA, colB = st.columns([1, 1])

# Status/controls
with colA:
    if rid:
        st.caption(f"Current run_id: {rid}")

        need_auto = (
            (not st.session_state.get("last_status")) or
            (st.session_state.get("run_id") != rid)
        )
        if need_auto:
            try:
                sr = requests.get(f"{API}/runs/{rid}/status", timeout=120)
                if sr.ok:
                    st.session_state["last_status"] = sr.json()
                    st.session_state["run_id"] = rid
            except Exception:
                pass

        if st.button("Check status"):
            try:
                sr = requests.get(f"{API}/runs/{rid}/status", timeout=120)
                if sr.ok:
                    st.session_state["last_status"] = sr.json()
                else:
                    st.session_state["last_status"] = {"status": "unknown", "http": sr.status_code}
            except Exception as e:
                st.session_state["last_status"] = {"status": "error", "detail": str(e)}

        st.write(st.session_state.get("last_status") or {"status": "no status yet"})
    else:
        st.info("Submit a FASTA, pick a recent run, or paste a run_id to view results.")

# Downloads and preview
with colB:
    if rid:
        ls = st.session_state.get("last_status") or {}
        status_val = ls.get("status")

        if status_val == "completed":
            st.success("Analysis complete. Downloads below.")
            c1, c2, c3 = st.columns(3)
            with c1:
                st.link_button("report.md", f"{DOWNLOAD_HOST}/download/{rid}/report.md")
            with c2:
                st.link_button("summary_stats.csv", f"{DOWNLOAD_HOST}/download/{rid}/summary_stats.csv")
            with c3:
                st.link_button("summary_top25.csv", f"{DOWNLOAD_HOST}/download/{rid}/summary_top25.csv")

            # Preview top 25
            try:
                resp = requests.get(f"{API}/download/{rid}/summary_top25.csv", timeout=60)
                if resp.ok and resp.content:
                    df = pd.read_csv(io.BytesIO(resp.content))
                    st.caption("Preview: top 25")
                    st.dataframe(df.head(25))
                else:
                    st.info("Summary not available yet.")
            except Exception as e:
                st.warning(f"Preview error: {e}")

        elif status_val == "failed":
            st.error(f"Run failed: {ls.get('error')}")
        elif status_val:
            st.info("Processing… press 'Check status' to refresh.")
        else:
            st.info("No status yet. Press 'Check status'.")

# Sidebar
with st.sidebar:
    st.caption("Settings")
    st.text_input("API base", API, key="api_display", disabled=True)
    st.text_input("Runs directory", RUNSDIR, key="runs_dir_display", disabled=True)
