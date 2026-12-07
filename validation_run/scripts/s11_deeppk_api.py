#!/usr/bin/env python
"""SPEC step 3.2: Deep-PK REST adapter with job-ID persistence, caching and resume.

The direct API is used rather than AgentD's `get_admet_predictions` wrapper. Both call the same
hosted predictor, but the wrapper returns only a CSV path and discards the job ID and the raw
response, which an auditable or interruptible batch needs. One route is used throughout so a
structure is never submitted twice under two identities.

Only molecular structures are submitted. No contact address is sent: the `email` field the
service offers is optional and is deliberately left unset.

KNOWN SERVICE DEFECT, handled at submission. Deep-PK fails an entire batch if ANY SMILES in it
contains a disconnected fragment - a salt, hydrate or co-crystal, i.e. anything with a `.`. It
answers {"status": "ERROR while running!"} and returns nothing at all, so one such molecule costs
every other molecule in the submission. Confirmed by controlled test (see submit()), and it is not
a size effect: a 4-molecule batch reproduces it. Batches are therefore screened before submission.

Protocol (per the provider's api_docs):
  POST  /deeppk/api/predict   multipart: smiles_file=@<csv>, pred_type=admet   -> {"job_id": ...}
  GET   /deeppk/api/predict   multipart: job_id=<id>   -> {"status":"running"} | {<idx>: {...}}

The job ID is written to the cache BEFORE the first poll, so an interrupted run resumes the same
job instead of resubmitting. A submission whose acknowledgement cannot be parsed is recorded as
`ambiguous` and is never auto-resubmitted: that needs a human decision, because the job may in
fact be queued.

Usage:
  python s11_deeppk_api.py --smiles-tsv <tsv with id,smiles> --batch-name smoke --poll
  python s11_deeppk_api.py --batch-name smoke --poll          # resume an existing batch
"""
import argparse
import csv
import hashlib
import json
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
CACHE = RUN / "outputs" / "deeppk"
URL = "https://biosig.lab.uq.edu.au/deeppk/api/predict"
UA = "repurposing-validation/1.0 (academic research; batch ADMET prediction)"


def now():
    return datetime.now(timezone.utc).isoformat()


def curl(args, timeout=180):
    """Return (ok, stdout, stderr). curl is used so multipart matches the provider's examples."""
    p = subprocess.run(["curl", "-sS", "--max-time", str(timeout), "-A", UA] + args,
                       capture_output=True, text=True)
    return p.returncode == 0, p.stdout, p.stderr


def batch_dir(name):
    d = CACHE / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def state_path(name):
    return batch_dir(name) / "state.json"


def load_state(name):
    p = state_path(name)
    return json.loads(p.read_text()) if p.exists() else {}


def save_state(name, st):
    state_path(name).write_text(json.dumps(st, indent=2) + "\n")


def submit(name, smiles_tsv):
    """Submit once. The job ID is persisted before anything else happens."""
    st = load_state(name)
    if st.get("job_id"):
        print(f"[{name}] already submitted: {st['job_id']} (not resubmitting)")
        return st
    if st.get("status") == "ambiguous":
        raise SystemExit(f"[{name}] previous submission was ambiguous; resolve by hand. "
                         f"See {state_path(name)}")

    rows = [r for r in csv.DictReader(smiles_tsv.open(), delimiter="\t")]

    # A single multi-fragment SMILES poisons the WHOLE batch: the service answers
    # {"status": "ERROR while running!"} and returns nothing for any molecule in it.
    # Established by controlled test, not inferred: a 4-molecule batch whose only
    # multi-fragment member was `...C2.[Br-]` failed, and the identical batch with that
    # counterion stripped returned all 4 predictions. Batch size is irrelevant.
    #
    # This is refused at submission rather than silently desalted. Stripping a counterion
    # changes the chemical entity, and identity reconciliation downstream requires an exact
    # InChIKey match against the source record. The caller decides what to do.
    multi = [r for r in rows if "." in r["smiles"]]
    if multi:
        raise SystemExit(
            f"[{name}] refusing to submit: {len(multi)} of {len(rows)} SMILES contain a "
            f"disconnected fragment (salt/hydrate/co-crystal), which makes Deep-PK reject the "
            f"entire batch and return nothing for the other {len(rows) - len(multi)} molecules.\n"
            f"  first offender: {multi[0]['id']}  {multi[0]['smiles']}\n"
            f"Resubmit without these rows, and record them as unscored.")

    d = batch_dir(name)
    # The service expects a CSV of SMILES. Submitted order is kept so responses, which come
    # back keyed by positional index, can be reconciled.
    csv_in = d / "input.csv"
    with csv_in.open("w") as f:
        f.write("SMILES\n")
        for r in rows:
            f.write(r["smiles"] + "\n")
    inp_hash = hashlib.sha256(csv_in.read_bytes()).hexdigest()
    (d / "input_order.tsv").write_text(
        "idx\tid\tsmiles\n" + "".join(f"{i}\t{r['id']}\t{r['smiles']}\n" for i, r in enumerate(rows)))

    st = {"batch": name, "submitted_at": now(), "n_molecules": len(rows),
          "input_sha256": inp_hash, "url": URL, "pred_type": "admet",
          "status": "submitting"}
    save_state(name, st)

    ok, out, err = curl(["-X", "POST", URL, "-F", f"smiles_file=@{csv_in}",
                         "-F", "pred_type=admet"])
    (d / "submit_response.raw").write_text(out or "")
    if not ok:
        st.update(status="submit_failed", error=err.strip()[:2000], checked_at=now())
        save_state(name, st)
        raise SystemExit(f"[{name}] submission transport failed: {err.strip()[:300]}")
    try:
        jid = json.loads(out)["job_id"]
    except Exception:
        # Do NOT resubmit: the job may be queued despite an unparsable acknowledgement.
        st.update(status="ambiguous", raw_ack=(out or "")[:2000], checked_at=now())
        save_state(name, st)
        raise SystemExit(f"[{name}] submission acknowledgement not parseable; recorded as "
                         f"ambiguous. Inspect {d/'submit_response.raw'} before resubmitting.")
    st.update(job_id=jid, status="submitted", checked_at=now())
    save_state(name, st)
    print(f"[{name}] submitted, job_id={jid} ({len(rows)} molecules)")
    return st


def poll(name, max_wait=5400):
    st = load_state(name)
    jid = st.get("job_id")
    if not jid:
        raise SystemExit(f"[{name}] no job_id in state; submit first")
    d = batch_dir(name)
    raw_path = d / "result.raw.json"
    if raw_path.exists() and st.get("status") == "complete":
        print(f"[{name}] already complete, cached at {raw_path}")
        return json.loads(raw_path.read_text())

    delay, waited = 20, 0
    while waited < max_wait:
        ok, out, err = curl(["-X", "GET", URL, "-F", f"job_id={jid}"])
        if not ok:
            print(f"[{name}] transport error, backing off: {err.strip()[:120]}")
        else:
            txt = (out or "").strip()
            try:
                js = json.loads(txt)
            except Exception:
                js = None
            if isinstance(js, dict) and set(js) == {"status"}:
                st_val = str(js["status"])
                if st_val.lower() == "running":
                    print(f"[{name}] running... ({waited}s)")
                else:
                    # A bare {"status": ...} that is not "running" is a SERVICE ERROR, not a
                    # result. Recording it as complete would cache an empty payload and make the
                    # batch silently disappear from every downstream table.
                    raw_path.write_text(json.dumps(js, indent=1))
                    st.update(status="service_error", service_status=st_val,
                              checked_at=now())
                    save_state(name, st)
                    raise SystemExit(f"[{name}] service returned status {st_val!r} for job "
                                     f"{jid}; not cached as a result. Resubmit under a new batch "
                                     f"name after checking batch size and concurrency.")
            elif js is not None:
                # Some deployments return the payload as a JSON-encoded string.
                if isinstance(js, str):
                    try:
                        js = json.loads(js)
                    except Exception:
                        pass
                raw_path.write_text(json.dumps(js, indent=1))
                st.update(status="complete", completed_at=now(),
                          result_sha256=hashlib.sha256(raw_path.read_bytes()).hexdigest())
                save_state(name, st)
                print(f"[{name}] complete -> {raw_path}")
                return js
            else:
                print(f"[{name}] unparsable poll response, backing off")
        time.sleep(delay)
        waited += delay
        delay = min(int(delay * 1.5), 120)
    st.update(status="timeout", checked_at=now())
    save_state(name, st)
    raise SystemExit(f"[{name}] timed out after {waited}s; job_id {jid} preserved, rerun to resume")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smiles-tsv", type=Path)
    ap.add_argument("--batch-name", required=True)
    ap.add_argument("--poll", action="store_true")
    ap.add_argument("--max-wait", type=int, default=5400)
    a = ap.parse_args()
    if a.smiles_tsv:
        submit(a.batch_name, a.smiles_tsv)
    if a.poll:
        poll(a.batch_name, a.max_wait)


if __name__ == "__main__":
    main()
