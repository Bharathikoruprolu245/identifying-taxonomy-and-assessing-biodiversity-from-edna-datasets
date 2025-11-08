FROM python:3.11-slim

RUN apt-get update && apt-get install -y --no-install-recommends build-essential && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY app.py merge_labels.py abundance_join.py ml_novelty.py report_generator.py /app/
COPY registry /app/registry

RUN pip install --no-cache-dir fastapi uvicorn[standard] pandas numpy biopython umap-learn hdbscan pyyaml tabulate
RUN pip install --no-cache-dir fastapi uvicorn[standard] pandas numpy biopython umap-learn hdbscan pyyaml tabulate python-multipart

RUN mkdir -p /app/runs
EXPOSE 8000
CMD ["uvicorn", "app:app", "--host", "0.0.0.0", "--port", "8000"]


