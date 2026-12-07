#!/usr/bin/env python
"""SPEC step 4.3: BAPULM against measured binding, with within-target control ligands.

Five pairs cannot support an aggregate accuracy metric. What five pairs CAN support is a
within-target ranking test: for one target, does BAPULM order ligands of known, differently
strong binding correctly? That question is answerable, and it is the one this script asks.

Control ligands are only comparable when they come from the SAME assay as the pilot drug, so the
ranking is not an artefact of mixing Kd, Ki and IC50 from different laboratories. The script
therefore groups by (target, stratum) and refuses to rank across strata.

Censored values ('>' 30 uM) are kept: they are real measurements of weak binding and they carry
rank information in one direction. They are excluded from error statistics but included in rank
statistics, with the censoring recorded.

Predictions reuse the deterministic BAPULM path established in s14 (see that script for the two
defects in the shipped tool - non-determinism and SMILES-form sensitivity). The protein sequence
for each target comes from the verified target_mapping.tsv, not from the curation.

Run with the agentd env:
  CUDA_VISIBLE_DEVICES=1 ~/miniforge3/envs/agentd/bin/python s22_bapulm_controls.py
"""
import argparse
import csv
import glob
import json
import math
import re
import statistics
import sys
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
AGENTD = Path("/home/kirti/projects/agentd-pinned")
AFF = Path("/tmp/claude-1014/s/097404743524/scratchpad/aff")
CONSOLIDATED = Path("/tmp/claude-1014/s/097404743524/scratchpad/affinity_reference.json")
PROT_REV = "94a6abc029ae13029317b140b7424e012bf8dfbf"
MOL_REV = "7b12d946c181a37f6012b9dc3b002275de070314"
MEAN, SCALE = 6.51286529169358, 1.5614094578916633

# pair_id -> (gene for the sequence, coverage label)
TARGET_OF_PAIR = {
    "acyclovir_PNP": ("PNP", "complete"),
    "dabrafenib_BRAF": ("BRAF", "complete"),
    "palbociclib_CDK4": ("CDK4", "subunit_only"),
    "palbociclib_CDK4_CCND1": ("CDK4", "subunit_only"),
    "digoxin_ATP1A1": ("ATP1A1", "subunit_only"),
    "digoxin_ATP1A1_ATP1B1": ("ATP1A1", "subunit_only"),
    "nicardipine_CACNA1C": ("CACNA1C", "complete"),
}


def load_curation():
    """Read every curated JSON in the scratch area; return normalised measurement dicts."""
    seen, rows = set(), []
    # The consolidated reference is authoritative when present. The earlier per-pair partials are
    # deliberately NOT read alongside it: the consolidation deduplicates, marks `duplicate_of`,
    # and quarantines records the partials still contain, so reading both would reintroduce
    # exactly the values the consolidation removed.
    if CONSOLIDATED.exists():
        files = [CONSOLIDATED]
    else:
        files = [Path(p) for p in sorted(glob.glob(str(AFF / "*.json")))
                 if Path(p).name.startswith(("part_", "tmp_"))]

    for f in files:
        try:
            d = json.load(open(f))
        except Exception:
            continue
        if isinstance(d, dict):
            # main-drug measurements and control ligands live in separate lists
            ms = list(d.get("measurements") or []) + list(d.get("controls") or [])
        else:
            ms = d
        if not isinstance(ms, list):
            continue
        for m in ms:
            if not isinstance(m, dict):
                continue
            # Records the curation quarantined (e.g. a ChEMBL Ki that is ~1000x off because the
            # source assay measured the drug's diphosphate) carry a null p_value precisely so a
            # scorer cannot consume them. Never back-derive a p for those from value_nM.
            if str(m.get("stratum", "")).startswith("REJECTED"):
                continue
            smi = m.get("canonical_smiles")
            p = m.get("p_value")
            if p in (None, ""):
                # Only derive where the curation simply did not precompute it AND did not
                # deliberately null it: a quarantined or non-affinity record is skipped above.
                try:
                    v_nm = float(m.get("value_nM"))
                    p = 9.0 - math.log10(v_nm) if v_nm > 0 else None
                except (TypeError, ValueError):
                    p = None
            if not smi or p in (None, ""):
                continue
            pid = m.get("pair_id")
            key = (pid, m.get("inchikey") or smi, m.get("assay_chembl_id"),
                   m.get("endpoint_type"), str(m.get("value")))
            if key in seen:
                continue
            seen.add(key)
            rows.append(dict(
                pair_id=pid, role=m.get("role", "?"), stratum=m.get("stratum", "?"),
                compound=m.get("compound_name", "?"), smiles=smi,
                inchikey=m.get("inchikey", ""),
                endpoint_type=m.get("endpoint_type", "?"),
                relation=m.get("relation", "="), value=m.get("value"),
                units=m.get("units", ""), p_value=float(p),
                p_relation=m.get("p_relation", m.get("relation", "=")),
                species=m.get("species", "?"), construct=str(m.get("construct", ""))[:200],
                subunit_vs_complex=str(m.get("subunit_vs_complex", ""))[:200],
                mutation_status=m.get("mutation_status", ""),
                assay_chembl_id=m.get("assay_chembl_id") or "",
                citation=str(m.get("citation", ""))[:300],
                pubmed_id=str(m.get("pubmed_id") or ""),
                mismatch_flags="; ".join(m.get("mismatch_flags") or []),
                source_file=f.name))
    return rows


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    n = len(xs)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den if den else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=OUT / "bapulm_affinity_comparison.tsv")
    a = ap.parse_args()

    cur = load_curation()
    if not cur:
        raise SystemExit(f"no curated measurements with SMILES+p_value found under {AFF}")

    seqs = json.loads(Path("/tmp/claude-1014/s/097404743524/scratchpad/seqs.json").read_text())

    import torch
    from transformers import AutoModel, AutoTokenizer, T5EncoderModel, T5Tokenizer
    sys.path.insert(0, str(AGENTD))
    from agentD.tools.BAPULM import BAPULM

    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    prot_tok = T5Tokenizer.from_pretrained("Rostlab/prot_t5_xl_half_uniref50-enc",
                                           do_lower_case=False, revision=PROT_REV)
    prot_model = T5EncoderModel.from_pretrained("Rostlab/prot_t5_xl_half_uniref50-enc",
                                                revision=PROT_REV).to(dev).eval()
    mol_tok = AutoTokenizer.from_pretrained("ibm/MoLFormer-XL-both-10pct", revision=MOL_REV,
                                            trust_remote_code=True)
    # deterministic_eval=True on the MODEL is required; see s14 for why the shipped path is not.
    mol_model = AutoModel.from_pretrained("ibm/MoLFormer-XL-both-10pct", revision=MOL_REV,
                                          deterministic_eval=True,
                                          trust_remote_code=True).to(dev).eval()
    net = BAPULM().to(dev)
    net.load_state_dict(torch.load(
        AGENTD / "agentD/tools/BAPULM_results_molformer_reproduce_json.pth", map_location=dev))
    net.eval()

    prot_cache = {}

    def embed_prot(gene):
        if gene not in prot_cache:
            s = " ".join(re.sub(r"[UZOB]", "X", seqs[gene]["seq"]))
            t = prot_tok(s, return_tensors="pt", padding=True, truncation=True, max_length=3200)
            with torch.no_grad():
                prot_cache[gene] = prot_model(
                    **{k: v.to(dev) for k, v in t.items()}).last_hidden_state.mean(1)
        return prot_cache[gene]

    def predict(gene, smi):
        t = mol_tok(smi, return_tensors="pt", padding=True, truncation=True, max_length=278)
        with torch.no_grad():
            me = mol_model(**{k: v.to(dev) for k, v in t.items()}).last_hidden_state.mean(dim=1)
            v = net(embed_prot(gene), me)
        return float((v * SCALE + MEAN).item())

    rows = []
    for m in cur:
        tgt = TARGET_OF_PAIR.get(m["pair_id"])
        if not tgt:
            continue
        gene, coverage = tgt
        if gene not in seqs:
            continue
        pred = predict(gene, m["smiles"])
        censored = str(m["p_relation"]).strip() not in ("=", "", None)
        rows.append(dict(
            **{k: m[k] for k in ("pair_id", "role", "stratum", "compound", "inchikey",
                                 "endpoint_type", "relation", "value", "units", "species",
                                 "construct", "subunit_vs_complex", "mutation_status",
                                 "assay_chembl_id", "citation", "pubmed_id", "mismatch_flags",
                                 "source_file")},
            protein_gene=gene, target_coverage=coverage,
            measured_p=f"{m['p_value']:.3f}", measured_p_relation=m["p_relation"],
            censored="yes" if censored else "no",
            bapulm_pred_pKd=f"{pred:.3f}",
            abs_log_error="NA" if censored else f"{abs(pred - m['p_value']):.3f}",
            signed_log_error="NA" if censored else f"{pred - m['p_value']:+.3f}",
            smiles=m["smiles"]))

    cols = list(rows[0])
    with a.out.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {a.out} ({len(rows)} measurement rows)")

    # within-target ranking, per (pair, stratum) so assays are never mixed
    groups = {}
    for r in rows:
        groups.setdefault((r["pair_id"], r["stratum"]), []).append(r)
    summ = []
    for (pid, stratum), g in sorted(groups.items()):
        if len(g) < 3:
            continue
        meas = [float(r["measured_p"]) for r in g]
        pred = [float(r["bapulm_pred_pKd"]) for r in g]
        # BAPULM is a function of (sequence, SMILES) only, so repeated measurements of the SAME
        # ligand all receive one prediction. A group with one distinct ligand has zero predictor
        # variance and no ranking question to answer; say so instead of emitting nan.
        n_distinct = len({r["inchikey"] or r["smiles"] for r in g})
        if n_distinct < 3:
            rho_s = f"not_computed_only_{n_distinct}_distinct_ligands"
        else:
            rho_s = f"{spearman(meas, pred):+.3f}"
        uncens = [r for r in g if r["censored"] == "no"]
        errs = [abs(float(r["bapulm_pred_pKd"]) - float(r["measured_p"])) for r in uncens]
        summ.append(dict(pair_id=pid, stratum=stratum, n_measurements=len(g),
                         n_distinct_ligands=n_distinct,
                         n_censored=sum(1 for r in g if r["censored"] == "yes"),
                         measured_p_range=f"{min(meas):.2f}-{max(meas):.2f}",
                         pred_p_range=f"{min(pred):.2f}-{max(pred):.2f}",
                         spearman_within_target=rho_s,
                         median_abs_log_error=f"{statistics.median(errs):.3f}" if errs else "NA",
                         n_for_error=len(errs)))
    sp = OUT / "bapulm_within_target_ranking.tsv"
    if summ:
        c2 = list(summ[0])
        with sp.open("w") as f:
            f.write("\t".join(c2) + "\n")
            for r in summ:
                f.write("\t".join(str(r[c]) for c in c2) + "\n")
        print(f"wrote {sp} ({len(summ)} target/stratum groups)")
        for r in summ:
            print(f"  {r['pair_id']:28s} {r['stratum'][:22]:22s} n={r['n_measurements']:2d}/{r['n_distinct_ligands']}L "
                  f"rho={r['spearman_within_target']} medAE={r['median_abs_log_error']}")
    else:
        print("no (target, stratum) group had >=3 ligands; within-target ranking not computed")


if __name__ == "__main__":
    main()
