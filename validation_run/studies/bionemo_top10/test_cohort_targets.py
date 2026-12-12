"""Offline regression tests for the locked 3f8d2a9 study and its corrected mapping."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

import cohort_targets as ct
import reconcile_targets as rt


class CohortTargets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s, cls.audit, cls.work, cls.lookup, cls.seqs = rt.audit()
        cls.cand, cls.jobs = ct.current_inputs(rt.PILOT)
        cls.original = ct.read(rt.PILOT / "candidate_table.tsv")

    def test_reconstruct_both_arms_independently(self):
        for arm, count, missing in [("fixed", 411, 43), ("adaptive", 548, 151)]:
            pred = ct.read(rt.PILOT / f"predictions_{arm}.tsv")
            data = self.audit.merge(pred, on=ct.KEY, validate="one_to_one")
            scored = data.structure_status.str.startswith(("cached", "acquired_"))
            self.assertEqual(len(data), 1497)
            self.assertEqual(scored.sum(), count)
            self.assertTrue(scored.equals(data["old_" + arm]))
            self.assertEqual((scored & data.scope.eq("original")).sum(), missing)
        self.assertEqual(self.s["scored_rows"], 602)
        self.assertEqual(self.s["unique_completed_jobs"], 82)

    def test_every_row_and_input_identity(self):
        self.assertEqual(len(self.cand), 1497)
        self.assertFalse(self.cand.duplicated(ct.KEY).any())
        for r in self.cand.dropna(subset=["lead_job_id"]).itertuples():
            self.assertTrue(set(r.lead_chains.split("+")) <= set(r.layered_genes.split("|")))
            for jid in r.matched_job_ids.split("|"):
                job = self.lookup[jid]
                self.assertEqual(job.chemical_entity_id, r.chemical_entity_id)
                self.assertTrue(set(job.chains.split("+")) <= set(r.layered_genes.split("|")))
        self.assertEqual(self.cand.lead_job_id.notna().sum(), 690)
        self.assertTrue(self.cand.loc[self.cand.cmap_name == "etoposide", "lead_job_id"].isna().all())
        unchanged = self.audit.scope.eq("unchanged")
        self.assertTrue(self.audit[unchanged].lead_job_id.equals(self.original[unchanged].lead_job_id))

    def test_repair_and_partial_overlap(self):
        original = self.audit[self.audit.scope.eq("original")]
        self.assertEqual((len(original), original.chemical_entity_id.nunique()), (152, 16))
        self.assertEqual(len(original.drop_duplicates(["unit", "chemical_entity_id"])), 92)
        self.assertEqual(original.lead_job_id.nunique(), 35)
        complex_rows = self.audit[self.audit.scope.eq("complex")]
        self.assertEqual(len(complex_rows), 4)
        self.assertEqual(set(complex_rows.old_chains), {"CDK4+CCND1"})
        self.assertEqual(set(complex_rows.lead_chains), {"CDK6+CCND1"})
        self.assertEqual(complex_rows.lead_job_id.nunique(), 1)
        self.assertEqual(set(complex_rows.unit), {"TCGA-LUSC", "TCGA-PAAD"})
        self.assertEqual(len(self.audit[self.audit.scope.eq("unscored")]), 29)
        for gene in ("ABL1", "EPHA2", "PDGFRB", "KIT"):
            group = original[(original.cmap_name == "dasatinib") & (original.layered_genes == gene)]
            self.assertEqual(set(group.lead_chains), {gene})

    def test_independent_expansion_and_deduplication(self):
        old = self.audit[self.audit.scope == "original"]
        pairs = {(r.chemical_entity_id, g) for r in old.itertuples()
                 for g in r.layered_genes.split("|")}
        full = self.work[self.work.tier != "complex"]
        self.assertEqual(pairs, set(zip(full.chemical_entity_id, full.chains)))
        self.assertEqual(len(pairs), 40)
        self.assertEqual(full.input_sha256.nunique(), 40)
        self.assertEqual(full.rows_linked.sum(), 181)
        self.assertEqual(full.primary_rows.sum(), 152)
        self.assertEqual((full.source == "registered").sum(), 12)
        self.assertEqual(set(full.status), {"pending"})
        flt = full[(full.chains == "FLT1") & (full.cmap_name == "sunitinib")]
        self.assertEqual(flt.rows_linked.tolist(), [13])
        self.assertEqual(self.s["additional_runs"],
                         {"minimum": 35, "full": 40, "complex": 1, "all": 41})

    def test_cache_mismatch_fails_closed_and_order_does_not_matter(self):
        cache = ct.read(rt.PILOT / "shared_cache.tsv")
        rules = ct.reviewed_units(ct.read(ct.VOUT / "binding_jobs.tsv"))
        rebuilt = ct.assign(self.original, self.jobs.iloc[::-1], rules, cache.iloc[::-1])
        self.assertTrue(rebuilt.lead_job_id.equals(self.cand.lead_job_id))
        cache.loc[0, "sequence_sha256"] = "stale"
        with self.assertRaisesRegex(ValueError, "Cached input mismatch"):
            ct.assign(self.original, self.jobs, rules, cache)
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            ct.assign(pd.concat([self.original, self.original]), self.jobs, rules, cache)

    def test_scores_do_not_transfer_across_targets_or_arms(self):
        import evaluate
        changed = self.audit.scope.isin(["complex", "original"])
        cols = ["boltz_" + c for c in ct.SCORES]
        self.assertTrue(self.cand.loc[changed, cols].isna().all().all())
        with patch.object(evaluate, "OUT", rt.PILOT):
            for arm in ("fixed", "adaptive"):
                table = evaluate.arm_table(self.cand, arm)
                self.assertTrue(table.loc[changed, cols].isna().all().all())
                self.assertTrue(table.boltz_affinity_pred_value.notna().equals(
                    self.audit["matched_" + arm]))
        # A hypothetical result may propagate across cohorts only for its own input.
        jid = self.audit.query("cmap_name == 'dasatinib' and layered_genes == 'EPHA2'").iloc[0].lead_job_id
        with tempfile.TemporaryDirectory() as tmp, patch.object(evaluate, "OUT", Path(tmp)):
            dst = Path(tmp) / "arm_fixed"
            dst.mkdir()
            pd.DataFrame([dict(job_id=jid, status="ok", affinity_pred_value=-1.0)]).to_csv(
                dst / "acquired_evidence.tsv", sep="\t", index=False)
            got = evaluate.arm_table(self.cand, "fixed")
            hit = got.boltz_affinity_pred_value.notna() & self.cand.boltz_affinity_pred_value.isna()
            self.assertEqual(hit.sum(), 10)
            self.assertTrue(hit.equals(self.cand.lead_job_id.eq(jid)))

    def test_staging_and_frozen_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dest = root / "rebuilt"
            ct.materialize(rt.PILOT, dest)
            rows, _ = ct.current_inputs(dest)
            self.assertTrue(rows.lead_job_id.equals(self.cand.lead_job_id))
            with self.assertRaises(ValueError):
                ct.materialize(rt.PILOT, rt.PILOT)
            for mode, n in self.s["additional_runs"].items():
                self.assertEqual(rt.stage(self.work, self.lookup, self.seqs, mode, root), n)
                files = list((root / "inputs" / "boltz" / ("cohort_repair_" + mode)).glob("*.yaml"))
                self.assertEqual(len(files), n)
                for y in files:
                    j = self.lookup[y.stem]
                    self.assertEqual(y.read_text().count("  - protein:"), len(j.chains.split("+")))
                    self.assertIn(j.ligand_smiles, y.read_text())
                    self.assertEqual(y.read_text().count("  - ligand:"), 1)
            files[0].write_text("different input")
            with self.assertRaisesRegex(ValueError, "overwrite"):
                rt.stage(self.work, self.lookup, self.seqs, "all", root)


if __name__ == "__main__":
    unittest.main()
