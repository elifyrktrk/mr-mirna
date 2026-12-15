"""Download and assemble miRNA-seq expression from the NCI Genomic Data Commons (GDC)."""
import io
import os

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

GDC = "https://api.gdc.cancer.gov"

_session = requests.Session()
_session.mount("https://", HTTPAdapter(max_retries=Retry(total=6, backoff_factor=2, allowed_methods=None,
                                                          status_forcelist=[429, 500, 502, 503, 504])))


def list_mirna_files(project: str) -> pd.DataFrame:
    """One row per miRNA Expression Quantification file in a TCGA project."""
    filters = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": project}},
        {"op": "=", "content": {"field": "data_type", "value": "miRNA Expression Quantification"}},
    ]}
    r = _session.post(f"{GDC}/files", json={
        "filters": filters, "size": 5000, "format": "JSON",
        "fields": "file_id,file_name,cases.submitter_id,cases.samples.sample_type"}, timeout=120)
    r.raise_for_status()
    rows = []
    for h in r.json()["data"]["hits"]:
        c = h["cases"][0]
        rows.append({"case": c["submitter_id"], "file_id": h["file_id"],
                     "sample_type": ";".join(s["sample_type"] for s in c.get("samples", []))})
    return pd.DataFrame(rows)


def download_rpm(files: pd.DataFrame, cache_dir: str) -> pd.DataFrame:
    """Return a cases x miRNA matrix of reads-per-million (RPM). Primary tumour samples only."""
    os.makedirs(cache_dir, exist_ok=True)
    files = files[files["sample_type"].str.contains("Primary Tumor")].drop_duplicates("case")
    cols = {}
    for _, f in files.iterrows():
        path = os.path.join(cache_dir, f"{f['file_id']}.txt")
        if not os.path.exists(path):
            r = _session.get(f"{GDC}/data/{f['file_id']}", timeout=120)
            r.raise_for_status()
            open(path, "wb").write(r.content)
        q = pd.read_csv(path, sep="\t")
        cols[f["case"]] = q.set_index("miRNA_ID")["reads_per_million_miRNA_mapped"]
    return pd.DataFrame(cols).T
