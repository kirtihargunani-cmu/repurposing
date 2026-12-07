#!/usr/bin/env python
"""SPEC step 4: BAPULM predicted pKd for the five pilot drug-target pairs.

Uses AgentD pinned at 2ecae868ba26d0ed9ffda51ecf719e5aa7d7d31b. Two deviations from calling the
shipped tool directly, both deliberate and both recorded in the output:

1. DETERMINISM. agentD/tools/BAPULM.py:102-103 passes `deterministic_eval=True` to the MoLFormer
   *tokenizer*, where it is an ignored kwarg, and passes nothing to the *model*, which therefore
   keeps config.json's "deterministic_eval": false. MoLFormer's linear attention then redraws its
   random Fourier features on every forward pass (modeling_molformer.py: `if not self.deterministic
   or self.training: self.orthogonal_random_weights(...)`). `model.eval()` does not suppress this,
   because the guard does not test training mode. The checkpoint's own feature-map weights are
   present and are simply overwritten. Result: the shipped tool returns a different pKd on every
   call. This script reports BOTH the deterministic value (the checkpoint's intended answer) and
   the shipped stochastic distribution over N repeats, so the defect is visible rather than hidden.

2. REVISION PINNING. BAPULM.py calls from_pretrained with no `revision=`, so both encoders resolve
   HEAD of `main`. MoLFormer's main has since moved to a commit that requires a newer transformers
   than AgentD pins (ModuleNotFoundError: transformers.masking_utils). The revisions below are
   pinned explicitly so the run is reproducible.

BAPULM accepts ONE protein sequence. For the two multi-protein complexes this script predicts
against a single named subunit and labels the row `subunit_only`; the complex remains its own
unaddressed test unit. Chains are never concatenated.

Run with the `agentd` env:
  CUDA_VISIBLE_DEVICES=1 python s14_bapulm_pairs.py --repeats 20
"""
import argparse
import csv
import json
import re
import statistics
import sys
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
AGENTD = Path("/home/kirti/projects/agentd-pinned")
PROT_REV = "94a6abc029ae13029317b140b7424e012bf8dfbf"
MOL_REV = "7b12d946c181a37f6012b9dc3b002275de070314"
# De-standardisation constants copied from agentD/tools/prediction.py:95-98 (BAPULM training-set
# mean/sd of neg_log10_affinity_M). Output is pKd = -log10(Kd in M).
MEAN, SCALE = 6.51286529169358, 1.5614094578916633

# test_unit, drug, protein_gene, uniprot, coverage
PAIRS = [
    ("acyclovir-PNP", "acyclovir", "PNP", "P00491", "complete"),
    ("dabrafenib-BRAF", "dabrafenib", "BRAF", "P15056", "complete"),
    ("palbociclib-CDK4/CCND1", "palbociclib", "CDK4", "P11802", "subunit_only"),
    ("digoxin-ATP1A1/ATP1B1", "digoxin", "ATP1A1", "P05023", "subunit_only"),
    ("nicardipine-CACNA1C", "nicardipine", "CACNA1C", "Q13936", "complete"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=20)
    ap.add_argument("--out", type=Path, default=RUN / "outputs" / "bapulm_pilot_affinity.tsv")
    a = ap.parse_args()

    import torch
    from transformers import AutoModel, AutoTokenizer, T5EncoderModel, T5Tokenizer
    sys.path.insert(0, str(AGENTD))
    from agentD.tools.BAPULM import BAPULM

    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    seqs = json.loads(Path("/tmp/claude-1014/s/097404743524/scratchpad/seqs.json").read_text())
    drugs = json.loads(Path("/tmp/claude-1014/s/097404743524/scratchpad/drugs.json").read_text())

    prot_tok = T5Tokenizer.from_pretrained("Rostlab/prot_t5_xl_half_uniref50-enc",
                                           do_lower_case=False, revision=PROT_REV)
    prot_model = T5EncoderModel.from_pretrained("Rostlab/prot_t5_xl_half_uniref50-enc",
                                                revision=PROT_REV).to(dev).eval()
    mol_tok = AutoTokenizer.from_pretrained("ibm/MoLFormer-XL-both-10pct", revision=MOL_REV,
                                            trust_remote_code=True)

    def mol_model(deterministic):
        m = AutoModel.from_pretrained("ibm/MoLFormer-XL-both-10pct", revision=MOL_REV,
                                      deterministic_eval=deterministic, trust_remote_code=True)
        return m.to(dev).eval()

    ckpt = AGENTD / "agentD/tools/BAPULM_results_molformer_reproduce_json.pth"
    net = BAPULM().to(dev)
    net.load_state_dict(torch.load(ckpt, map_location=dev))
    net.eval()

    def embed_prot(seq):
        s = " ".join(re.sub(r"[UZOB]", "X", seq))           # prediction.py:77
        t = prot_tok(s, return_tensors="pt", padding=True, truncation=True, max_length=3200)
        with torch.no_grad():
            return prot_model(**{k: v.to(dev) for k, v in t.items()}).last_hidden_state.mean(1)

    def embed_mol(smi, mm):
        t = mol_tok(smi, return_tensors="pt", padding=True, truncation=True, max_length=278)
        with torch.no_grad():
            # BAPULM.py:128 uses last_hidden_state.mean(dim=1), NOT pooler_output.
            return mm(**{k: v.to(dev) for k, v in t.items()}).last_hidden_state.mean(dim=1)

    rows = []
    for unit, drug, gene, acc, coverage in PAIRS:
        seq = seqs[gene]["seq"]
        smi = drugs[drug]["smiles"]
        n_mol_tok = len(mol_tok(smi)["input_ids"])
        pe = embed_prot(seq)
        vals = {}
        for mode, det, n in (("deterministic", True, 1), ("as_shipped", False, a.repeats)):
            mm = mol_model(det)
            out = []
            for _ in range(n):
                with torch.no_grad():
                    v = net(pe, embed_mol(smi, mm))
                out.append((v * SCALE + MEAN).item())
            vals[mode] = out
            del mm
            torch.cuda.empty_cache()
        d, s = vals["deterministic"][0], vals["as_shipped"]
        rows.append(dict(
            test_unit=unit, drug=drug, drug_inchikey=drugs[drug]["inchikey"],
            protein_gene=gene, uniprot=acc, sequence_length=seqs[gene]["length"],
            sequence_sha256=seqs[gene]["sha256"], target_coverage=coverage,
            protein_truncated="yes" if seqs[gene]["length"] > 3199 else "no",
            mol_tokens=n_mol_tok, mol_truncated="yes" if n_mol_tok >= 278 else "no",
            pred_pKd_deterministic=f"{d:.4f}",
            pred_pKd_as_shipped_mean=f"{statistics.mean(s):.4f}",
            pred_pKd_as_shipped_sd=f"{statistics.stdev(s):.4f}" if len(s) > 1 else "NA",
            pred_pKd_as_shipped_min=f"{min(s):.4f}", pred_pKd_as_shipped_max=f"{max(s):.4f}",
            as_shipped_repeats=len(s), model="BAPULM (AgentD 2ecae86)",
            molformer_revision=MOL_REV, prot_t5_revision=PROT_REV))
        print(f"{unit:26s} det={d:7.3f}  shipped={statistics.mean(s):7.3f} "
              f"+-{statistics.stdev(s):.3f} [{min(s):.2f},{max(s):.2f}]  {coverage}")

    cols = list(rows[0])
    with a.out.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
