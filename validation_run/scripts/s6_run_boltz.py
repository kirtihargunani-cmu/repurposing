#!/usr/bin/env python
"""SPEC step 4b: run Boltz-2 job by job, recording runtime, peak VRAM, settings and failures.

One job per invocation so runtime and memory are attributable, as the spec's pilot requires.
Quality settings are fixed at the spec's values and are NOT reduced on failure: an out-of-memory
job is recorded as blocked with its measurements, so the limit is visible rather than hidden
behind a quietly cheaper run.

Usage:
  python s6_run_boltz.py --set pilot
  python s6_run_boltz.py --set all --skip-done
"""
import argparse
import json
import os
import subprocess
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
BOLTZ = "/home/kirti/miniforge3/envs/boltz2/bin/boltz"
CACHE = Path(os.environ.get("BOLTZ_CACHE", "/home/kirti/.boltz"))

SETTINGS = dict(model="boltz2", recycling_steps=3, sampling_steps=200, diffusion_samples=3,
                max_parallel_samples=1, sampling_steps_affinity=200, diffusion_samples_affinity=5,
                use_msa_server=True, use_potentials=True)


def peak_vram(stop, out, dev=0):
    peak = 0
    while not stop.is_set():
        try:
            r = subprocess.run(["nvidia-smi", f"--id={dev}", "--query-gpu=memory.used",
                                "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=10)
            peak = max(peak, int(r.stdout.strip().split("\n")[0]))
        except Exception:
            pass
        time.sleep(2)
    out["peak_vram_mib"] = peak


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="pilot")
    ap.add_argument("--device", default="0")
    ap.add_argument("--skip-done", action="store_true")
    a = ap.parse_args()

    src = RUN / f"inputs/boltz/{a.set}"
    dst = RUN / f"outputs/boltz/{a.set}"
    dst.mkdir(parents=True, exist_ok=True)
    log = OUT / f"boltz_runs_{a.set}.jsonl"
    done = set()
    if a.skip_done and log.exists():
        done = {json.loads(l)["job_id"] for l in log.read_text().splitlines()
                if l.strip() and json.loads(l).get("status") == "ok"}

    # Smallest job first: a cheap job that fails tells you the setup is wrong in minutes
    # instead of after the largest system has occupied the GPU for an hour.
    sizes = {}
    meta = OUT / f"s5_inputs_{a.set}.json"
    if meta.exists():
        sizes = {j["job_id"]: j["total_residues"] for j in json.loads(meta.read_text())["jobs"]}
    yamls = sorted(src.glob("*.yaml"), key=lambda y: (sizes.get(y.stem, 10**6), y.stem))
    print(f"{len(yamls)} jobs in {src} ({len(done)} already done)")
    for y in yamls:
        jid = y.stem
        if jid in done:
            continue
        jd = dst / jid
        jd.mkdir(parents=True, exist_ok=True)
        cmd = [BOLTZ, "predict", str(y), "--out_dir", str(jd), "--cache", str(CACHE),
               "--accelerator", "gpu", "--devices", "1",
               "--model", SETTINGS["model"],
               "--recycling_steps", str(SETTINGS["recycling_steps"]),
               "--sampling_steps", str(SETTINGS["sampling_steps"]),
               "--diffusion_samples", str(SETTINGS["diffusion_samples"]),
               "--max_parallel_samples", str(SETTINGS["max_parallel_samples"]),
               "--sampling_steps_affinity", str(SETTINGS["sampling_steps_affinity"]),
               "--diffusion_samples_affinity", str(SETTINGS["diffusion_samples_affinity"]),
               "--use_msa_server", "--use_potentials", "--override"]
        env = {**os.environ, "CUDA_VISIBLE_DEVICES": a.device}
        mem, stop = {}, threading.Event()
        t = threading.Thread(target=peak_vram, args=(stop, mem, int(a.device)), daemon=True)
        t.start()
        t0 = time.time()
        # env MUST be passed: without it the child inherits the parent environment, ignores the
        # chosen --device, and Lightning takes GPU 0 - which on this shared machine is another
        # tenant's, so every job dies with an out-of-memory that looks like a Boltz problem.
        p = subprocess.run(cmd, capture_output=True, text=True, env=env)
        dt = time.time() - t0
        stop.set(); t.join(timeout=5)

        rec = {"job_id": jid, "set": a.set, "yaml": str(y.relative_to(RUN)),
               "started_at": datetime.fromtimestamp(t0, timezone.utc).isoformat(),
               "seconds": round(dt, 1), "returncode": p.returncode,
               "peak_vram_mib": mem.get("peak_vram_mib"),
               "status": "ok" if p.returncode == 0 else "failed",
               "settings": SETTINGS, "out_dir": str(jd.relative_to(RUN))}
        if p.returncode != 0:
            tail = (p.stderr or p.stdout or "").strip().splitlines()[-25:]
            rec["error_tail"] = "\n".join(tail)
            explicit = any("out of memory" in l.lower() or "OutOfMemoryError" in l for l in tail)
            # A memory failure often surfaces downstream: the structure stage dies and the
            # affinity stage then reports a missing pre_affinity .npz. Peak VRAM within 1.5 GB
            # of the card is the real tell, so record it rather than trusting the last line.
            cap = mem.get("peak_vram_mib") or 0
            near_cap = cap >= 47500
            rec["oom"] = bool(explicit or near_cap)
            rec["oom_evidence"] = ("explicit" if explicit else
                                   ("peak_vram_near_capacity" if near_cap else "none"))
        with open(log, "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(f"{jid} {rec['status']} {rec['seconds']}s vram={rec['peak_vram_mib']}MiB")
        if p.returncode != 0:
            print("   ", (rec.get("error_tail") or "")[-400:])


if __name__ == "__main__":
    main()
