"""Prepare public inputs for the frozen DrugCell vs D211 comparison. Run in a study work directory."""
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time
from urllib.parse import urlencode
from urllib.request import urlopen

import pandas as pd

BASE = "ab1219b1a507c84afae4d0b2fddbdd545b065bd9"
MODEL_CODE = "c507e1d821fac0201e42f831a1d772e7ef42b00e"
IN = Path("inputs")
IN.mkdir(exist_ok=True)


def checksum(path, algo="sha256"):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algo).hexdigest()


def download(url, path, digest=None, algo="sha256"):
    if path.exists() and (digest is None or checksum(path, algo) == digest):
        return
    tmp = path.with_suffix(path.suffix + ".part")
    for attempt in range(3):
        try:
            with urlopen(url, timeout=150) as source, tmp.open("wb") as target:
                shutil.copyfileobj(source, target, length=1024 * 1024)
            if digest and checksum(tmp, algo) != digest:
                raise ValueError(f"Checksum mismatch: {path}")
            tmp.replace(path)
            return
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def prepare_neuroblastoma():
    filters = {"op": "and", "content": [{"op": "in", "content": {"field": field, "value": [value]}}
              for field, value in [("cases.project.project_id", "TARGET-NBL"), ("files.data_type", "Masked Somatic Mutation"), ("files.access", "open")]]}
    fields = "file_id,file_name,file_size,md5sum,analysis.workflow_type,cases.submitter_id,associated_entities.entity_submitter_id,experimental_strategy"
    entry = IN / "nbl_gdc.json"
    if not entry.exists():
        query = urlencode({"filters": json.dumps(filters), "fields": fields, "size": 2000})
        with urlopen("https://api.gdc.cancer.gov/files?" + query) as source:
            entry.write_text(json.dumps(json.load(source)["data"]))
    inventory = json.loads(entry.read_text())
    assert len(inventory["hits"]) == inventory["pagination"]["total"]
    membership = pd.read_csv(IN / "sample_groups_toil.tsv", sep="\t")
    samples = set(membership.loc[membership.group_id.eq("TARGET-NBL") & membership.role.eq("tumor"), "sample"])
    jobs = []
    for row in inventory["hits"]:
        if row["experimental_strategy"] != "WXS":
            continue
        for entity in row["associated_entities"]:
            sample = "-".join(entity["entity_submitter_id"].split("-")[:4])[:19]
            if sample in samples:
                jobs.append((sample, row["file_id"], row["md5sum"]))
    jobs = sorted(set(jobs))
    snapshot = Path(__file__).resolve().with_name("nbl_sources.tsv")
    if snapshot.exists():
        pinned = pd.read_csv(snapshot, sep="\t").set_index("file_id").md5.to_dict()
        jobs = [job for job in jobs if job[1] in pinned]
        if {file_id: md5 for _, file_id, md5 in jobs} != pinned:
            raise ValueError("GDC snapshot differs from the pinned TARGET-NBL files")
    (IN / "nbl").mkdir(exist_ok=True)
    def fetch(job):
        sample, file_id, md5 = job
        download("https://api.gdc.cancer.gov/data/" + file_id, IN / "nbl" / (file_id + ".maf.gz"), md5, "md5")
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as executor:
        list(executor.map(fetch, jobs))
    pd.DataFrame(jobs, columns=["sample", "file_id", "md5"]).to_csv(IN / "nbl_manifest.tsv", sep="\t", index=False)
    print("TARGET-NBL matched WXS files", len(jobs), flush=True)


def main():
    for path in ["results/step1/sample_groups_toil.tsv", "results/step10_v2/stratum_patients.tsv",
                 "validation_run/outputs/ranked_rows_with_admet.tsv", "validation_run/outputs/chemical_identity.tsv"]:
        download(f"https://raw.githubusercontent.com/kirtihargunani-cmu/repurposing/{BASE}/{path}", IN / Path(path).name)
    download("https://api.gdc.cancer.gov/data/1c8cfe5f-e52d-41ba-94da-f15ea1337efc", IN / "mc3.maf.gz",
             "cb0caa0e3a80a24cc4ccaaacc95c690a4032cc87c8ac78519a5b33f3aa3f6b81")
    download("https://drugcell.ucsd.edu/downloads/drugcell_v1.pt", IN / "drugcell_v1.pt",
             "ac1e3835b5f75d078460ce8e5ce539d41388d4aa4b1d6cf0b14de241208a381c")
    if not Path("upstream").exists():
        subprocess.run(["git", "clone", "https://github.com/idekerlab/DrugCell.git", "upstream"], check=True)
        subprocess.run(["git", "-C", "upstream", "checkout", "--detach", MODEL_CODE], check=True)
    assert subprocess.check_output(["git", "-C", "upstream", "rev-parse", "HEAD"], text=True).strip() == MODEL_CODE
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as executor:
        nbl = executor.submit(prepare_neuroblastoma)
        cols = ["Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "FILTER"]
        with gzip.open(IN / "mc3.maf.gz", "rt") as handle:
            header = handle.readline().rstrip().split("\t")
        positions = [header.index(c) + 1 for c in cols]
        assert positions == sorted(positions)
        tmp = IN / "mc3_compact.tmp"
        with tmp.open("wb") as output, subprocess.Popen(["gzip", "-dc", str(IN / "mc3.maf.gz")], stdout=subprocess.PIPE) as unzip:
            subprocess.run(["cut", "-f" + ",".join(map(str, positions))], stdin=unzip.stdout, stdout=output, check=True)
            assert unzip.wait() == 0
        tmp.replace(IN / "mc3_compact.tsv")
        nbl.result()


if __name__ == "__main__":
    main()
