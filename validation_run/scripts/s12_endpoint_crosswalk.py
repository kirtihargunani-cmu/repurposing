#!/usr/bin/env python
"""SPEC step 3: freeze the endpoint crosswalk across MiniMol, ADMET-AI and Deep-PK.

Emits validation_run/outputs/endpoint_crosswalk.tsv. This is a CURATION artifact: the mapping
below is a hand-checked literal, written down BEFORE any model was scored on the shared test
labels, so that a field cannot be swapped later to favour a result.

Deep-PK field names come from the LIVE response schema observed in the smoke batch, not from the
provider's documentation. The documented example uses `Predictions_<category>_<model>` keys; the
service actually returns `[Category/Endpoint Name] Predictions|Probability|Interpretation`. The
documented form is not accepted as evidence here.

Polarity rule, verified empirically against the live responses (see s13 `--check-polarity`):
Deep-PK's `Probability` is P(named positive class), NOT P(predicted class). Every observed label
flips exactly at 0.5 (e.g. "Safe" p=0.001, "Toxic" p=0.975). The crosswalk records which class
that probability refers to for every classification row.

status values:
  comparable    - same quantity, same scale/polarity; direct three-way comparison allowed
  convertible   - same underlying quantity but needs a stated transformation or task change
  separate_task - the provider models a DIFFERENT quantity; must not be pooled with this endpoint
  unavailable   - the provider has no corresponding output
"""
import csv
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"

# tdc_endpoint, task, tdc_unit, positive_class, admet_ai_field, deeppk_field,
# deeppk_positive_class, deeppk_status, note
ROWS = [
    ("ames", "classification", "-", "1 = mutagenic (Ames positive)",
     "ames", "[Toxicity/AMES Mutagenesis]", "Toxic (= mutagenic)", "comparable",
     "Deep-PK label pair Safe/Toxic; Probability is P(Toxic), aligned with TDC y=1."),

    ("bbb_martins", "classification", "-", "1 = BBB penetrant",
     "bbb_martins", "[Distribution/Blood-Brain Barrier]", "Penetrable", "comparable",
     "Binary BBB penetration. Deep-PK also returns a continuous logBB field "
     "([Distribution/Blood-Brain Barrier (Central Nervous System)]) which is a DIFFERENT quantity "
     "and is not used here."),

    ("bioavailability_ma", "classification", "-", "1 = oral bioavailability > 20%",
     "bioavailability_ma", "[Absorption/Human Oral Bioavailability 20%]", "Bioavailable",
     "comparable",
     "Deep-PK exposes both a 20% and a 50% cutoff. The 20% field is selected because TDC "
     "Bioavailability_Ma uses the 20% threshold. The 50% field is a different task and is "
     "deliberately not substituted."),

    ("caco2_wang", "regression", "log10 cm/s", "-",
     "caco2_wang", "[Absorption/Caco-2 (logPaap)]", "-", "convertible",
     "Both report log10 apparent permeability. TDC test values span -7.76..-3.51 (median -5.13); "
     "Deep-PK returned -4.92 for aspirin, i.e. the same decade. ADMET-AI labels its unit "
     "'log(10^-6 cm/s)' while its targets are on the TDC log10(cm/s) scale - a label/scale "
     "mismatch that must be checked for a constant offset before pooling."),

    ("clearance_hepatocyte_az", "regression", "uL/min/10^6 cells", "-",
     "clearance_hepatocyte_az", "[Excretion/Clearance]", "-", "separate_task",
     "Deep-PK models TOTAL SYSTEMIC clearance in mL/min/kg. That is a different quantity, matrix "
     "and unit from in-vitro hepatocyte intrinsic clearance. Not pooled; benchmarked separately "
     "against measured total clearance only."),

    ("clearance_microsome_az", "regression", "uL/min/mg", "-",
     "clearance_microsome_az", "[Excretion/Clearance]", "-", "separate_task",
     "As above: in-vitro microsomal intrinsic clearance is not total systemic clearance."),

    ("cyp2c9_substrate_carbonmangels", "classification", "-", "1 = CYP2C9 substrate",
     "cyp2c9_substrate_carbonmangels", "[Metabolism/CYP 2C9 Substrate]", "Substrate", "comparable",
     "Substrate status, distinct from inhibition."),
    ("cyp2d6_substrate_carbonmangels", "classification", "-", "1 = CYP2D6 substrate",
     "cyp2d6_substrate_carbonmangels", "[Metabolism/CYP 2D6 Substrate]", "Substrate", "comparable", ""),
    ("cyp3a4_substrate_carbonmangels", "classification", "-", "1 = CYP3A4 substrate",
     "cyp3a4_substrate_carbonmangels", "[Metabolism/CYP 3A4 Substrate]", "Substrate", "comparable", ""),

    ("cyp2c9_veith", "classification", "-", "1 = CYP2C9 inhibitor",
     "cyp2c9_veith", "[Metabolism/CYP 2C9 Inhibitor]", "Inhibitor", "comparable",
     "Inhibition, distinct from substrate status."),
    ("cyp2d6_veith", "classification", "-", "1 = CYP2D6 inhibitor",
     "cyp2d6_veith", "[Metabolism/CYP 2D6 Inhibitor]", "Inhibitor", "comparable", ""),
    ("cyp3a4_veith", "classification", "-", "1 = CYP3A4 inhibitor",
     "cyp3a4_veith", "[Metabolism/CYP 3A4 Inhibitor]", "Inhibitor", "comparable", ""),

    ("dili", "classification", "-", "1 = drug-induced liver injury positive",
     "dili", "[Toxicity/Liver Injury I (DILI)]", "Toxic", "comparable",
     "Deep-PK exposes TWO liver fields: 'Liver Injury I (DILI)' and 'Liver Injury II'. "
     "'Liver Injury I (DILI)' is LOCKED here as the DILI counterpart because it carries the DILI "
     "name; the choice is fixed before scoring so the better-performing field cannot be chosen "
     "after the fact. 'Liver Injury II' is reported only as a secondary descriptive field."),

    ("half_life_obach", "regression", "hours", "-",
     "half_life_obach", "[Excretion/Half-Life of Drug]", "Half-Life >= 3h", "convertible",
     "Deep-PK returns ONLY a binary terminal-half-life class (>=3h), not hours. Hour-scale MAE is "
     "therefore computed for ADMET-AI and MiniMol only. For the three-way test the measured hours "
     "are thresholded at 3h and the two continuous models' hour predictions are used as ranking "
     "scores against Deep-PK's P(>=3h). Deep-PK's Probability is P(>=3h): the observed label "
     "'Half-Life < 3hs' carried p=0.361."),

    ("herg", "classification", "-", "1 = hERG blocker",
     "herg", "[Toxicity/hERG Blockers]", "Toxic (= blocker)", "comparable", ""),

    ("hia_hou", "classification", "-", "1 = human intestinal absorption positive",
     "hia_hou", "[Absorption/Human Intestinal Absorption]", "Absorbed", "comparable", ""),

    ("ld50_zhu", "regression", "log(1/(mol/kg))", "-",
     "ld50_zhu", "[Toxicity/Rat (Acute)]", "-", "convertible",
     "Species (rat) and acute route must match. Scale/unit of the Deep-PK field must be confirmed "
     "against the TDC log(1/(mol/kg)) convention before any error is computed; flagged convertible "
     "rather than comparable until that check passes."),

    ("lipophilicity_astrazeneca", "regression", "logD at pH 7.4", "-",
     "lipophilicity_astrazeneca", "[General Properties/Log(D) at pH=7.4]", "-", "comparable",
     "Both are logD7.4. Deep-PK's separate Log(P) field is a DIFFERENT quantity and is not used."),

    ("pgp_broccatelli", "classification", "-", "1 = P-gp inhibitor",
     "pgp_broccatelli", "[Absorption/P-Glycoprotein Inhibitor]", "Inhibitor", "comparable",
     "Broccatelli models INHIBITION. Deep-PK's P-Glycoprotein Substrate field is a different "
     "transporter action and is not substituted."),

    ("ppbr_az", "regression", "percent bound", "-",
     "ppbr_az", "[Distribution/Plasma Protein Binding]", "-", "comparable",
     "Both percent bound in human plasma. Deep-PK also returns Fraction Unbound (Human); the "
     "direct percent-bound field is preferred so no fu->%bound conversion is introduced."),

    ("solubility_aqsoldb", "regression", "log10 mol/L", "-",
     "solubility_aqsoldb", "[General Properties/Log S]", "-", "comparable",
     "Aqueous logS in log10 mol/L."),

    ("vdss_lombardo", "regression", "L/kg", "-",
     "vdss_lombardo", "[Distribution/Steady State Volume of Distribution]", "-", "comparable",
     "Steady-state volume in L/kg (not log). Deep-PK returned 0.22 for aspirin, consistent with "
     "the L/kg scale."),
]

COLS = ["tdc_endpoint", "task", "tdc_unit", "tdc_positive_class", "minimol_head", "admet_ai_field",
        "deeppk_field", "deeppk_positive_class", "deeppk_status", "note"]


def main():
    out = OUT / "endpoint_crosswalk.tsv"
    with out.open("w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in ROWS:
            ep, task, unit, pos, admet, dpk, dpos, status, note = r
            f.write("\t".join([ep, task, unit, pos, ep, admet, dpk, dpos, status,
                               note.replace("\t", " ")]) + "\n")
    n = {}
    for r in ROWS:
        n[r[7]] = n.get(r[7], 0) + 1
    print(f"wrote {out.name}: {len(ROWS)} endpoints")
    print("deeppk_status:", n)


if __name__ == "__main__":
    main()
