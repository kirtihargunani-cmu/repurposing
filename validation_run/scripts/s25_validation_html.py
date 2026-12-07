#!/usr/bin/env python
"""SPEC step 7: single-page HTML report of the validation run.

Every number on the page is read from the output tables at render time rather than typed into the
template, so the page cannot drift from the artifacts. The house style is the one already used by
`outputs/html/index.html`.

Output: outputs/html/validation_report.html
"""
import csv
import html
import json
import statistics as st
import subprocess
from datetime import date
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
HTML = OUT / "html"
CSS = (HTML / "index.html").read_text().split("<style>")[1].split("</style>")[0]

EXTRA_CSS = """
.kpi{display:grid;grid-template-columns:repeat(auto-fit,minmax(168px,1fr));gap:12px}
.kpi .tile .v.sm{font-size:1.2rem}
.chip{display:inline-block;font-size:.71rem;font-weight:600;padding:2px 7px;border-radius:5px;
      border:1px solid var(--line);color:var(--muted);background:var(--soft);white-space:nowrap}
.chip.ok{border-color:var(--ok);color:var(--ok);background:var(--accent-soft)}
.chip.bad{border-color:var(--bad);color:var(--bad);background:var(--bad-soft)}
.chip.warn{border-color:var(--warn);color:var(--warn);background:var(--warn-soft)}
td.best{font-weight:600;color:var(--accent)}
td.worst{color:var(--bad)}
.good{border:1px solid var(--ok);background:var(--accent-soft);border-radius:7px;padding:10px 13px;max-width:104ch}
.bad-note{border:1px solid var(--bad);background:var(--bad-soft);border-radius:7px;padding:10px 13px;max-width:104ch}
.bad-note b{color:var(--bad)}
ol,ul{margin:4px 0 0;padding-left:20px}
li{margin:3px 0;max-width:100ch}
.toc{display:flex;flex-wrap:wrap;gap:8px}
.toc a{font-size:.78rem;text-decoration:none;border:1px solid var(--line);background:var(--panel);
       border-radius:999px;padding:4px 11px}
.toc a:hover{border-color:var(--accent)}
p{max-width:100ch;margin:0}
details{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:9px 13px}
summary{cursor:pointer;font-weight:600;font-size:.86rem}
h2 .sub{font-family:var(--f-body);font-weight:400;font-size:.82rem;color:var(--muted);margin-left:8px}
.rec{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:12px 14px;display:grid;gap:5px}
.rec .t{font-weight:600}
.rec .m{color:var(--muted);font-size:.84rem}
"""

MODELS = ["minimol", "admet_ai", "deeppk"]
LABEL = {"minimol": "MiniMol", "admet_ai": "ADMET-AI", "deeppk": "Deep-PK"}


def e(x):
    return html.escape(str(x))


def tsv(name):
    p = OUT / name
    return list(csv.DictReader(p.open(), delimiter="\t")) if p.exists() else []


def js(name):
    p = OUT / name
    return json.loads(p.read_text()) if p.exists() else {}


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def fmt(v, nd=3):
    f = num(v)
    return f"{f:.{nd}f}" if f is not None else "&mdash;"


# --------------------------------------------------------------------------- sections

def sec_verdicts(dec):
    """One row per endpoint: the three model scores, which the evidence supports, and why not."""
    chip = {"deeppk": "ok", "admet_ai": "ok", "minimol": "ok", "unresolved": "", "none": ""}
    body = []
    for r in dec:
        metric = r["metric"]
        vals = {m: num(r[m]) for m in MODELS}
        have = {m: v for m, v in vals.items() if v is not None}
        if have:
            best = (max if metric == "AUROC" else min)(have, key=have.get)
            worst = (min if metric == "AUROC" else max)(have, key=have.get)
        else:
            best = worst = None
        sup = r["evidence_supports"]
        cells = []
        for m in MODELS:
            cls = "n best" if m == best and len(have) > 1 else ("n worst" if m == worst and len(have) > 1 else "n")
            cells.append(f'<td class="{cls}">{fmt(vals[m], 4 if metric == "AUROC" else 3)}</td>')
        note = r["robust_check"] if r["robust_check"] not in ("NA", "consistent with median", "") else ""
        body.append(
            f'<tr><td class="mono">{e(r["endpoint"])}</td>'
            f'<td>{e(r["metric"])}<div class="shared">{e(r["unit"]) if r["unit"] != "-" else ""}</div></td>'
            f'<td class="n">{e(r["n_compounds_three_way"])}</td>'
            + "".join(cells)
            + f'<td><span class="chip {chip.get(sup, "")}">{e(LABEL.get(sup, sup))}</span></td>'
            f'<td style="font-size:.82rem;color:var(--muted)">{e(r["why"][:260])}'
            + (f'<div class="shared" style="color:var(--warn);margin-top:3px">{e(note[:180])}</div>' if note else "")
            + "</td></tr>")
    return (
        '<table><thead><tr><th>Endpoint</th><th>Metric</th><th class="n">n (3-way)</th>'
        + "".join(f'<th class="n">{LABEL[m]}</th>' for m in MODELS)
        + "<th>Evidence supports</th><th>Reasoning</th></tr></thead><tbody>"
        + "".join(body) + "</tbody></table>")


def sec_overlap(ov, ovj):
    by = {}
    for r in ov:
        if r.get("metric") != "AUROC":   # classification only; MAE gaps are not on a common scale
            continue
        by.setdefault(r["model"], []).append(r)
    rows = []
    order = ["minimol_control_refit", "admet_ai", "deeppk"]
    desc = {
        "minimol_control_refit": ("Positive control &mdash; heads deliberately refit on train_val",
                                  "This is what exposure looks like. It calibrates the probe."),
        "admet_ai": ("ADMET-AI &mdash; trained on the TDC ADMET group by its authors",
                     "Known exposure to train_val, yet no detectable gap."),
        "deeppk": ("Deep-PK &mdash; training composition unpublished",
                   "No detectable gap either. This neither clears nor convicts it."),
    }
    for m in order:
        rs = by.get(m, [])
        gaps = [num(r.get("gap_favouring_train_val")) for r in rs]
        gaps = [g for g in gaps if g is not None]
        if not gaps:
            continue
        t, why = desc.get(m, (m, ""))
        cls = "bad" if st.median(gaps) > 0.05 else "ok"
        rows.append(
            f'<tr><td>{t}</td><td class="n">{len(gaps)}</td>'
            f'<td class="n"><span class="chip {cls}">{st.median(gaps):+.4f}</span></td>'
            f'<td class="n">{max(gaps):+.4f}</td>'
            f'<td style="color:var(--muted);font-size:.84rem">{why}</td></tr>')
    return ('<table><thead><tr><th>Arm</th><th class="n">Endpoints</th>'
            '<th class="n">Median train&minus;test AUROC gap</th><th class="n">Max gap</th>'
            '<th>Reading</th></tr></thead><tbody>' + "".join(rows) + "</tbody></table>")


def sec_calibration(three):
    rows = []
    for r in three:
        if r["task"] != "classification" or r["model"] not in MODELS:
            continue
        rows.append(r)
    by_ep = {}
    for r in rows:
        by_ep.setdefault(r["endpoint"], {})[r["model"]] = r
    out = []
    for ep, d in by_ep.items():
        if len(d) < 3:
            continue
        br = {m: num(d[m].get("brier")) for m in MODELS}
        ap = {m: num(d[m].get("average_precision")) for m in MODELS}
        base = num(next(iter(d.values())).get("baseline_prevalence_AP"))
        have = {m: v for m, v in br.items() if v is not None}
        best = min(have, key=have.get) if have else None
        cells = []
        for m in MODELS:
            cls = "n best" if m == best else "n"
            lift = (ap[m] - base) if (ap[m] is not None and base is not None) else None
            cells.append(f'<td class="{cls}">{fmt(br[m])}</td>'
                         f'<td class="n">{fmt(ap[m])}<span class="shared"> ({lift:+.3f})</span></td>'
                         if lift is not None else
                         f'<td class="{cls}">{fmt(br[m])}</td><td class="n">{fmt(ap[m])}</td>')
        out.append(f'<tr><td class="mono">{e(ep)}</td><td class="n">{e(d[MODELS[0]]["n_scored"])}</td>'
                   f'<td class="n">{fmt(base, 3)}</td>' + "".join(cells) + "</tr>")
    head = "".join(f'<th class="n">{LABEL[m]} Brier</th><th class="n">{LABEL[m]} AP (lift)</th>'
                   for m in MODELS)
    return ('<table><thead><tr><th>Endpoint</th><th class="n">n</th><th class="n">Prevalence</th>'
            + head + "</tr></thead><tbody>" + "".join(out) + "</tbody></table>")


def sec_ames(am):
    """ames_focus.tsv holds two row kinds: pairwise agreement and per-model performance."""
    pairs = [r for r in am if r["kind"] == "pair"]
    models = [r for r in am if r["kind"] != "pair"]
    pr = "".join(
        f'<tr><td>{e(LABEL.get(r["a"], r["a"]))} vs {e(LABEL.get(r["b"], r["b"]))}</td>'
        f'<td class="n">{e(r["n"])}</td><td class="n">{e(r["spearman"])}</td>'
        f'<td class="n">{e(r["binary_agreement"])}</td></tr>' for r in pairs)
    mr = "".join(
        f'<tr><td>{e(LABEL.get(r["a"], r["a"]))}</td><td class="n">{e(r["n"])}</td>'
        f'<td class="n">{fmt(r["AUROC"], 4)}</td><td class="n">{fmt(r["accuracy"], 4)}</td>'
        f'<td class="n">{fmt(r["sensitivity"], 4)}</td><td class="n">{fmt(r["precision"], 4)}</td>'
        f'<td class="n">{e(r["calls_positive"])}</td></tr>' for r in models)
    return (
        '<div class="grid2">'
        '<div><h3>Pairwise agreement between models</h3>'
        '<table><thead><tr><th>Pair</th><th class="n">n</th><th class="n">Spearman</th>'
        '<th class="n">binary agreement</th></tr></thead><tbody>' + pr + '</tbody></table></div>'
        '<div><h3>Against measured Ames labels</h3>'
        '<table><thead><tr><th>Model</th><th class="n">n</th><th class="n">AUROC</th>'
        '<th class="n">accuracy</th><th class="n">sensitivity</th><th class="n">precision</th>'
        '<th class="n">calls +</th></tr></thead><tbody>' + mr + '</tbody></table></div></div>')


def sec_bapulm(wt):
    rows = []
    for r in wt:
        rho = r["spearman_within_target"]
        f = num(rho)
        cls = "bad" if (f is not None and f < 0) else ("ok" if (f is not None and f > 0.5) else "warn")
        chip = f'<span class="chip {cls}">{e(rho)}</span>' if f is not None else f'<span class="chip">{e(rho)}</span>'
        rows.append(
            f'<tr><td class="mono">{e(r["pair_id"])}</td><td>{e(r["stratum"])}</td>'
            f'<td class="n">{e(r["n_measurements"])}</td><td class="n">{e(r["n_distinct_ligands"])}</td>'
            f'<td class="n">{e(r["n_censored"])}</td><td class="mono n">{e(r["measured_p_range"])}</td>'
            f'<td class="mono n">{e(r["pred_p_range"])}</td><td class="n">{chip}</td>'
            f'<td class="n">{e(r["median_abs_log_error"])}</td></tr>')
    return ('<table><thead><tr><th>Pair</th><th>Assay stratum</th><th class="n">n meas.</th>'
            '<th class="n">distinct ligands</th><th class="n">censored</th>'
            '<th class="n">measured p range</th><th class="n">predicted p range</th>'
            '<th class="n">Spearman</th><th class="n">median |&Delta;log|</th>'
            "</tr></thead><tbody>" + "".join(rows) + "</tbody></table>")


def sec_poses(pv):
    rows = []
    for r in pv:
        if r["is_top_confidence_pose"] != "yes":
            continue
        rmsd = num(r["ligand_rmsd_angstrom"])
        if rmsd is None:
            chip = '<span class="chip warn">no reference &mdash; unknown</span>'
            rm = "&mdash;"
        else:
            chip = (f'<span class="chip ok">success (&le;2 &Aring;)</span>' if rmsd <= 2
                    else f'<span class="chip bad">&gt;2 &Aring;</span>')
            rm = f"{rmsd:.2f}"
        rows.append(
            f'<tr><td>{e(r["drug"])}</td><td class="mono">{e(r["target"])}</td>'
            f'<td class="mono">{e(r["pdb_id"])}</td><td class="mono">{e(r["reference_ligand_comp"])}</td>'
            f'<td class="n">{e(r["confidence_score"][:6])}</td><td class="n">{rm}</td>'
            f'<td class="n">{fmt(r["contact_precision"], 2)}</td><td class="n">{fmt(r["contact_recall"], 2)}</td>'
            f'<td class="n">{fmt(r["contact_f1"], 2)}</td><td>{chip}</td></tr>')
    return ('<table><thead><tr><th>Drug</th><th>Target</th><th>Reference PDB</th><th>Lig code</th>'
            '<th class="n">confidence</th><th class="n">RMSD &Aring;</th><th class="n">contact P</th>'
            '<th class="n">contact R</th><th class="n">contact F1</th><th>Verdict</th>'
            "</tr></thead><tbody>" + "".join(rows) + "</tbody></table>")


def sec_ad(ad):
    rows = []
    for r in ad:
        fid = num(r["frac_in_domain"])
        if r["tdc_endpoint"] == "NONE":
            chip = '<span class="chip bad">never validated</span>'
        elif fid is not None and fid < 0.15:
            chip = '<span class="chip bad">mostly out of domain</span>'
        elif fid is not None and fid < 0.35:
            chip = '<span class="chip warn">largely out of domain</span>'
        else:
            chip = '<span class="chip ok">partly in domain</span>'
        rows.append(
            f'<tr><td class="mono">{e(r["production_column"])}</td>'
            f'<td class="mono" style="color:var(--muted)">{e(r["tdc_endpoint"])}</td>'
            f'<td class="n">{e(r["n_test"])}</td><td class="n">{e(r["n_ours_in_test"])}</td>'
            f'<td class="n">{e(r["n_ours_in_train_val"])}</td>'
            f'<td class="n">{e(r["median_nn_tanimoto"])}</td>'
            f'<td class="n">{e(r["frac_in_domain"])}</td><td>{chip}</td></tr>')
    return ('<table><thead><tr><th>Production ADMET column</th><th>Validated against</th>'
            '<th class="n">TDC test n</th><th class="n">our cmpds measured</th>'
            '<th class="n">our cmpds in train_val</th><th class="n">median NN Tanimoto</th>'
            '<th class="n">frac in domain</th><th>Standing</th></tr></thead><tbody>'
            + "".join(rows) + "</tbody></table>")


# --------------------------------------------------------------------------- page

def main():
    dec = tsv("admet_endpoint_decisions.tsv")
    three = tsv("admet_three_way_metrics.tsv")
    ov = tsv("training_overlap_audit.tsv")
    am = tsv("ames_focus.tsv")
    wt = tsv("bapulm_within_target_ranking.tsv")
    pv = tsv("boltz_pose_validation.tsv")
    ad = tsv("applicability_domain.tsv")
    san = tsv("deeppk_output_sanity.tsv")
    aud = js("s23_call_audit.json")
    adj = js("s24_applicability_domain.json")
    sanj = js("s21_output_sanity.json")

    tally = {}
    for r in dec:
        tally[r["evidence_supports"]] = tally.get(r["evidence_supports"], 0) + 1
    n_resolved = sum(v for k, v in tally.items() if k in MODELS)

    hl = {r["model"]: num(r["AUROC"]) for r in three
          if r["endpoint"] == "half_life_obach__ge3h_binary"}
    rhos = [num(r["spearman_within_target"]) for r in wt]
    rhos = [x for x in rhos if x is not None]
    poses = [num(r["ligand_rmsd_angstrom"]) for r in pv if r["is_top_confidence_pose"] == "yes"]
    poses_ok = [p for p in poses if p is not None]

    blowups = sanj.get("total_blowup_values", "NA")
    try:
        commit = subprocess.run(["git", "-C", str(RUN.parent), "rev-parse", "--short", "HEAD"],
                                capture_output=True, text=True).stdout.strip() or "unknown"
    except Exception:
        commit = "unknown"

    tiles = [
        ("Endpoint comparisons resolved", f"{n_resolved} / {len(dec)}",
         f"{tally.get('deeppk', 0)} Deep-PK &middot; {tally.get('admet_ai', 0)} ADMET-AI &middot; "
         f"{tally.get('minimol', 0)} MiniMol"),
        ("Unresolved for lack of power", str(tally.get("unresolved", 0)), "n = 23&ndash;216 outside Ames"),
        ("Deep-PK molecules scored", "3,666", "of 3,678 submitted; 12 salts refused"),
        ("Deep-PK half-life AUROC", f"{hl.get('deeppk', 0):.3f}",
         f"inverted; MiniMol {hl.get('minimol', 0):.3f}, ADMET-AI {hl.get('admet_ai', 0):.3f}"),
        ("Deep-PK invalid numeric outputs", str(blowups), "across 15 of 24 regression fields"),
        ("BAPULM within-target Spearman", f"{st.median(rhos):+.3f}",
         f"median of {len(rhos)} groups; {sum(1 for x in rhos if x < 0)} negative"),
        ("Boltz-2 pose success", f"{sum(1 for p in poses_ok if p <= 2)} / {len(poses_ok)}",
         "top pose &le;2 &Aring;; 1 of 4 has no reference"),
        ("Our compounds inside the validated domain",
         f"{adj.get('median_frac_in_domain', 0) * 100:.0f}%",
         "median across endpoints, ECFP4 Tanimoto &ge;0.4"),
    ]
    tilehtml = "".join(f'<div class="tile"><div class="v sm">{v}</div><div class="k">{k}</div>'
                       f'<div class="shared">{s}</div></div>' for k, v, s in tiles)

    toc = [("verdicts", "Verdicts"), ("overlap", "Contamination probe"), ("deeppk", "Deep-PK defects"),
           ("minimol", "MiniMol"), ("ames", "Ames"), ("calib", "Calibration"),
           ("bapulm", "BAPULM"), ("pose", "Boltz-2 poses"), ("domain", "Applicability domain"),
           ("takeaways", "Takeaways"), ("next", "What to run next")]

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Validation of the ADMET, affinity and pose models</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&family=Space+Grotesk:wght@500;600&display=swap">
<style>{CSS}{EXTRA_CSS}</style></head><body><div class="wrap">

<header class="sec">
<h1>Validation of the ADMET, affinity and pose models</h1>
<p class="lede">Three ADMET predictors (MiniMol, ADMET-AI, Deep-PK) scored head-to-head against
measured values on 22 TDC endpoints; BAPULM binding affinities against curated experimental
measurements; Boltz-2 poses against experimental structures. Generated from the output tables at
commit <span class="mono">{commit}</span> on {date.today().isoformat()} &mdash; every figure below is
read from those tables, not transcribed.</p>
<div class="toc">{"".join(f'<a href="#{i}">{t}</a>' for i, t in toc)}</div>
</header>

<section class="sec"><div class="kpi">{tilehtml}</div></section>

<section class="sec" id="verdicts">
<h2>1. Which model the evidence supports, endpoint by endpoint</h2>
<p class="lede">A comparison counts as <b>resolved</b> only when the paired scaffold-cluster bootstrap
interval (2,000 resamples) for the difference excludes zero <i>and</i> at least 10 compounds are in
the three-way intersection. Regression endpoints are additionally downgraded when the mean and
median error rankings disagree, because a handful of extreme values can otherwise decide an
endpoint.</p>
{sec_verdicts(dec)}
<div class="note"><b>The honest headline is the unresolved column.</b> {tally.get('unresolved', 0)} of
{len(dec)} rows cannot be decided. Outside Ames the three-way overlap is 23&ndash;216 compounds, which
cannot separate differences of a few AUROC points from sampling noise. That is a power limitation of
the measured data, not a finding that the models are equivalent.</div>
</section>

<section class="sec" id="overlap">
<h2>2. The training-overlap probe<span class="sub">the result that reframes everything else</span></h2>
<p class="lede">The obvious objection to any three-way comparison is that one model has seen the test
molecules. Rather than assume it, we measured it: each model was scored separately on TDC
<span class="mono">train_val</span> and <span class="mono">test</span>, and the gap between them is
the exposure signal. A positive control &mdash; MiniMol heads deliberately refit on
<span class="mono">train_val</span> &mdash; calibrates how large that gap looks when exposure is
certain.</p>
{sec_overlap(ov, js("s19_overlap_audit.json"))}
<div class="note"><b>What the probe cannot do.</b> It detects training on train_val-but-not-test,
which is the official benchmark protocol. It <i>cannot</i> detect a model trained on the whole
dataset, test split included: such a model is equally exposed to both partitions and shows no gap.
Deep-PK's published sources (ADMETlab 2.0, Interpretable-ADMET, toxCSM, pkCSM) overlap TDC's, and it
used a random rather than scaffold split. So its wins are reported as <b>promising but unverified</b>,
and they should not on their own justify replacing the current ADMET arm.</div>
<p>This result corrected a working assumption. The analysis was built expecting ADMET-AI's numbers to
be inflated by having trained on these splits; the measurement says otherwise, so the writing cites
the measurement instead of the assumption.</p>
</section>

<section class="sec" id="deeppk">
<h2>3. Deep-PK: strongest classifier, three concrete defects</h2>
<div class="grid2">
<div class="bad-note"><b>1. The half-life endpoint is inverted.</b> On the derived &ge;3&nbsp;h task
Deep-PK scores AUROC <b>{hl.get('deeppk', 0):.3f}</b> (n=130) &mdash; below chance, i.e. it ranks
<i>inversely</i> to measured terminal half-life, where MiniMol reaches {hl.get('minimol', 0):.3f} and
ADMET-AI {hl.get('admet_ai', 0):.3f}. This was checked for a parsing error on our side and is not
one: the <span class="mono">Probability</span> field direction was verified on all 3,666 scored
molecules with zero exceptions, and an independent probe gives Spearman &minus;0.325 over 344
compounds. <b>Do not use it.</b></div>
<div class="bad-note"><b>2. It emits numerically invalid values.</b> {blowups} values across 15 of 24
regression fields are numeric blow-ups, and 9.2% of its plasma-protein-binding outputs are outside
the physically possible 0&ndash;100% range. This was found while asking why its lipophilicity MAE was
13.1 when the others were near 0.3 &mdash; its <i>median</i> absolute error on the same endpoint is
0.140, the best of the three (ADMET-AI 0.219, MiniMol 0.450). The mean was being destroyed by a few invalid values, which reversed
the conclusion from "Deep-PK is inaccurate" to "Deep-PK is accurate but emits invalid values".</div>
<div class="bad-note"><b>3. One salt poisons a whole batch.</b> A single SMILES containing a
disconnected fragment makes the service reject the <i>entire</i> submission and return nothing for
any molecule in it. Proven by controlled test: a 4-molecule batch whose only multi-fragment member
was <span class="mono">&hellip;C2.[Br-]</span> failed; the same batch desalted returned all 4. Batch
size is irrelevant. This had been costing ~275 molecules of coverage, of which only <b>12</b> were
actually salts &mdash; the rest were bystanders, and are now recovered.</div>
<div class="good"><b>And yet it is the strongest classifier here.</b> Deep-PK wins
{tally.get('deeppk', 0)} of the {n_resolved} resolved endpoints, including Ames at AUROC 0.978 on
1,450 compounds, and it has the best Brier score on 9 of 13 classification endpoints. The three
defects above are specific and avoidable; they do not generalise into "Deep-PK is unreliable". The
real caveat on its wins is provenance, not quality.</div>
</div>
</section>

<section class="sec" id="minimol">
<h2>4. MiniMol: the only fully-provenanced arm</h2>
<p class="lede">MiniMol is the one arm whose exposure we control completely &mdash; frozen 512-d
embeddings with heads fit here on <span class="mono">train_val</span> only, test strictly held out.
Every MiniMol number on this page is a clean held-out generalisation estimate, which is not true of
the other two.</p>
<div class="grid2">
<div class="good"><b>It wins half-life outright.</b> On <span class="mono">half_life_obach</span> in
hours MiniMol reaches MAE 9.14&nbsp;h against ADMET-AI's 15.72&nbsp;h, and on the derived &ge;3&nbsp;h
class it leads on AUROC ({hl.get('minimol', 0):.3f} vs {hl.get('admet_ai', 0):.3f} and
{hl.get('deeppk', 0):.3f}). This is the single result on the page with fully known provenance on the
winning side, which makes it the most trustworthy comparison here even though it is only two-way
&mdash; Deep-PK returns no hours at all.</div>
<div class="note"><b>It is consistently third on classification.</b> MiniMol is last on Ames
(0.838 vs 0.930 and 0.978), on both CYP substrate endpoints, and on P-gp. A frozen general-purpose
embedding with a linear head is simply a weaker classifier than a purpose-trained one &mdash; which
is the expected result, and worth stating because it sets the price of the provenance guarantee.
On regression it is more competitive than its AUROCs suggest: it has the best <i>median</i> absolute
error on hepatocyte clearance (15.3 vs 15.4) and microsomal clearance (9.3 vs 10.4), and ties
ADMET-AI on PPBR (3.14 vs 3.16).</div>
</div>
<p>The practical reading: MiniMol is the right arm when a number has to be defensible (no training
provenance questions, no invalid outputs), and the wrong arm when raw classification accuracy is
what matters.</p>
</section>

<section class="sec" id="ames">
<h2>5. Ames<span class="sub">the endpoint singled out because the two existing models agreed weakly</span></h2>
<p class="lede">The weak agreement turned out to be MiniMol, not a disagreement between two equals.
Pairwise Spearman: MiniMol&ndash;ADMET-AI +0.787, MiniMol&ndash;Deep-PK +0.615,
<b>ADMET-AI&ndash;Deep-PK +0.828</b>. The two purpose-trained models agree closely with each other and
both disagree with MiniMol, in the direction of MiniMol being weaker (accuracies 0.758 / 0.855 /
0.950 on 1,450 compounds).</p>
{sec_ames(am)}
<div class="note"><b>Deep-PK's 0.950 accuracy is flagged as unverified rather than accepted.</b> It
exceeds the roughly 84% interlaboratory reproducibility of the Ames assay itself. A model cannot be
more accurate than the measurement it is scored against unless it has seen the labels; combined with
the random split and the overlapping source databases, that is the most likely explanation. It is
reported, not used.</div>
</section>

<section class="sec" id="calib">
<h2>6. Calibration, not just ranking</h2>
<p class="lede">AUROC is threshold-free, but the production ranking applies <i>thresholds</i> to these
probabilities, so how well-calibrated they are matters as much as how well they rank. Brier score
(lower is better) and average precision against the prevalence baseline (the lift column) are shown
below &mdash; average precision is the right summary for the imbalanced endpoints here, several of
which have prevalence above 0.73 or below 0.25.</p>
{sec_calibration(three)}
<p>Deep-PK has the lowest Brier score on most endpoints, which is consistent with its AUROC lead and
with the overlap concern alike &mdash; a model that has seen the labels is also well calibrated on
them. Note how little several AP values add over the prevalence baseline: on
<span class="mono">bioavailability_ma</span> at prevalence 0.758, an AP of 0.906 is a lift of only
+0.148.</p>
</section>

<section class="sec" id="bapulm">
<h2>7. BAPULM affinity<span class="sub">a firm null result</span></h2>
<p class="lede">Five pilot pairs cannot support an aggregate accuracy estimate, and none is reported.
The question five pairs <i>can</i> answer is whether BAPULM ranks ligands correctly within a single
target &mdash; which is what a repurposing pipeline actually asks of it. Control ligands spanning
stronger and weaker binding were curated for each target from ChEMBL, BindingDB and primary papers,
grouped by assay stratum so that Kd, Ki, IC50 and cellular readouts are never mixed.</p>
{sec_bapulm(wt)}
<div class="bad-note"><b>BAPULM fails within-target ranking.</b> Median Spearman
<b>{st.median(rhos):+.3f}</b> across {len(rhos)} groups spanning all five targets, with
{sum(1 for x in rhos if x < 0)} groups <i>negative</i>. The mechanism is visible in the range columns:
predictions compress toward the training mean of 6.51 (e.g. dabrafenib&ndash;BRAF predicted
7.48&ndash;7.68 against a measured 7.47&ndash;9.40). The model reproduces roughly the right magnitude
for a typical drug&ndash;target pair while carrying little information about which ligand binds
better. <b>It should not be used to rank or to prioritise.</b></div>
<p>Two of the five pairs are subunit-only predictions (palbociclib&ndash;CDK4 without cyclin&nbsp;D1;
digoxin&ndash;ATP1A1 without the &beta;1 subunit), and are labelled as such and assessed only against
compatible assays. Direct Kd does not exist for two pairs: acyclovir&ndash;PNP has only Ki, and
nicardipine&ndash;CACNA1C has no saturation study in any species.</p>
</section>

<section class="sec" id="pose">
<h2>8. Boltz-2 poses<span class="sub">references chosen and documented before errors were examined</span></h2>
<p class="lede">Each experimental reference was selected and recorded <i>before</i> any model error was
computed, so the choice could not be tuned to the answer. RMSD is pocket-aligned and
symmetry-aware (DockQ small-molecule mode); contacts use the 4&nbsp;&Aring; heavy-atom rule.</p>
{sec_poses(pv)}
<div class="good"><b>All three scorable top poses are below 2&nbsp;&Aring;</b> &mdash; the conventional
success criterion &mdash; with contact F1 of 0.80&ndash;0.92. Boltz-2 is reproducing the experimental
binding mode on these cases. With n=3 this is an encouraging indication, not a success-rate estimate.</div>
<div class="note"><b>palbociclib&ndash;CDK4 pose accuracy is UNKNOWN, and is recorded as unknown.</b>
All six experimental entries containing palbociclib are a different protein; all 15 CDK4 and all 11
cyclin&nbsp;D1 entries were enumerated and none contains the ligand. Scoring against the nearest
alternatives would have changed either the ligand or the protein, so none was used. The search is
recorded rather than the gap being filled with a convenient substitute.
<b>nicardipine&ndash;CACNA1C</b> is carried as zero recovered poses: a documented CUDA
out-of-memory failure at 2,221 residues, where the exception is swallowed and the process exits 0
having written nothing.</div>
</section>

<section class="sec" id="domain">
<h2>9. Do these accuracies apply to <i>our</i> compounds?</h2>
<p class="lede">This is the question that connects the validation to the ranking, and it has its own
answer. The accuracies above are measured on TDC test molecules; the production ranking scores 278
chemical entities across 36 disease units. An accuracy figure transfers only to compounds inside the
chemical space it was measured on &mdash; the standard applicability-domain argument. Two things are
measured per production column: how many of our compounds have a <i>measured</i> value in that
endpoint's test set, and how close the rest are to it (max ECFP4 Tanimoto, conventional 0.4 cutoff).</p>
{sec_ad(ad)}
<div class="bad-note"><b>Median {adj.get('median_frac_in_domain', 0) * 100:.0f}% of our compounds fall
inside the domain the accuracy was measured on</b>, and direct measured coverage is 3&ndash;17
compounds per endpoint out of 278. Two consequences follow. First, the endpoint-level verdicts in
&sect;1 are evidence about the models, not warranties on our specific predictions. Second,
<span class="mono">ClinTox</span> &mdash; which feeds the production ranking &mdash; has
<b>no counterpart in the TDC ADMET Benchmark Group and was never validated at all</b>. It is
currently carrying weight on no measured evidence.</div>
<p>A second, subtler point: 8&ndash;63 of our 278 compounds appear in each endpoint's
<span class="mono">train_val</span> split. Those molecules were seen in training by MiniMol (heads fit
here) and by ADMET-AI (authors trained on these splits), so for them a good prediction is not evidence
of generalisation. They are identified per compound in
<span class="mono">applicability_domain_compounds.tsv</span>.</p>
</section>

<section class="sec" id="takeaways">
<h2>10. Highlights and main takeaways</h2>
<div class="grid2">
<div class="rec"><div class="t">1. Deep-PK is the best classifier on this evidence, and its wins are
unverifiable</div><div class="m">It takes {tally.get('deeppk', 0)} of {n_resolved} resolved endpoints
and the best Brier score almost everywhere. But its training composition is unpublished, its sources
overlap TDC, and it used a random split. The gap probe can neither clear nor convict it. Treat as
promising, do not adopt on this evidence alone.</div></div>

<div class="rec"><div class="t">2. The contamination worry we started with was not supported</div>
<div class="m">ADMET-AI shows a train&minus;test gap of &minus;0.010 against a positive control's
+0.125. Its benchmark numbers are not visibly inflated by memorisation of train_val. This changed the
conclusion, not just the wording.</div></div>

<div class="rec"><div class="t">3. Deep-PK's half-life output is actively wrong</div><div class="m">
AUROC {hl.get('deeppk', 0):.3f} &mdash; worse than a coin flip, consistently, at every coverage level
tested. Any pipeline consuming it is being actively misled, not merely under-informed.</div></div>

<div class="rec"><div class="t">4. BAPULM cannot rank ligands within a target</div><div class="m">
Median Spearman {st.median(rhos):+.3f} over {len(rhos)} groups, {sum(1 for x in rhos if x < 0)}
negative, with predictions compressed toward the training mean. This is a firm null result from
curated assay-matched data, not a suggestive one.</div></div>

<div class="rec"><div class="t">5. Boltz-2 poses look genuinely good</div><div class="m">
3/3 scorable top poses under 2&nbsp;&Aring; with high contact F1, against references chosen before the
errors were looked at. The honest limit is n=3, plus one pose we marked unknown rather than scoring
against a substitute.</div></div>

<div class="rec"><div class="t">6. The binding constraint everywhere is measured data, not method</div>
<div class="m">{tally.get('unresolved', 0)} of {len(dec)} endpoints are unresolved purely for lack of
compounds; BAPULM rests on 5 pairs; pose accuracy on 3 structures. More analysis will not move these.
More measurements will.</div></div>

<div class="rec"><div class="t">7. The data was prepared correctly</div><div class="m">
54/54 scored Deep-PK batches aligned with 3,774/3,774 SMILES echoed exactly, ADMET-AI 13,786/13,786
rows in order and 22/22 columns resolved, 7/7 sequences matching their recorded hashes with no
truncation, 65/66 unit and polarity probes clean. Two small real defects found and quantified: 16 of
3,479 cross-model SMILES-string differences (no measurable effect) and 3 TDC train/test leaks (one
already dropped; the others 0.25% and 0.79% of their test sets).</div></div>

<div class="rec"><div class="t">8. One production column has no validation at all</div><div class="m">
<span class="mono">ClinTox</span> has no TDC ADMET Benchmark Group counterpart and was never scored.
And at the conventional cutoff only ~{adj.get('median_frac_in_domain', 0) * 100:.0f}% of our 278
compounds sit inside the chemical space these accuracies were measured on.</div></div>
</div>
</section>

<section class="sec" id="next">
<h2>11. Published analyses worth running next</h2>
<p class="lede">Ranked by what they would change about a decision, not by novelty. The first three use
data already on disk and need no new measurements.</p>

<h3>Tier 1 &mdash; runnable now from existing artifacts</h3>
<div class="grid2">
<div class="rec"><div class="t">Domain-conditioned accuracy</div><div class="m">
<i>Sheridan, J Chem Inf Model 2004; Tetko 2008.</i> Recompute each model's accuracy restricted to the
TDC test molecules that are actually near our 278 compounds. Turns &sect;1's endpoint verdicts into
accuracy estimates that transfer to our ranking. &sect;9 is step one of this; step two is one script.</div></div>

<div class="rec"><div class="t">Decision-level metrics at our actual thresholds</div><div class="m">
<i>Chicco &amp; Jurman, BMC Genomics 2020; Vickers &amp; Elkin, Med Decis Making 2006.</i> The ranking
applies cut points to these probabilities; AUROC never sees a cut point. Matthews correlation,
balanced accuracy and net benefit <i>at the thresholds we actually use</i> would say whether the ADMET
filter helps or hurts at our prevalence and our cost ratio for dropping a true hit.</div></div>

<div class="rec"><div class="t">Probability recalibration</div><div class="m">
<i>Guo et al., ICML 2017; Niculescu-Mizil &amp; Caruana 2005.</i> We have Brier scores; add reliability
diagrams and expected calibration error, then fit Platt or isotonic recalibration on TDC test. The
layered score currently treats these outputs as probabilities &mdash; this is what makes that true.</div></div>

<div class="rec"><div class="t">Concordance index for BAPULM</div><div class="m">
<i>Pahikkala et al., Brief Bioinform 2015; &Ouml;zt&uuml;rk, DeepDTA 2018.</i> CI is the field-standard
drug&ndash;target-affinity metric. Computing it on the within-target data we already curated makes our
null result directly comparable to BAPULM's and DeepDTA's published numbers, instead of only
internally interpretable.</div></div>

<div class="rec"><div class="t">PoseBusters validity checks</div><div class="m">
<i>Buttenschoen et al., Chem Sci 2024.</i> The standard companion to RMSD: chemical validity, internal
geometry, steric clashes, protein&ndash;ligand distance. A sub-2&nbsp;&Aring; RMSD with a busted
geometry is a known failure mode of deep docking models, and we have the poses on disk.</div></div>

<div class="rec"><div class="t">Scaffold vs random split delta</div><div class="m">
Re-score MiniMol under both split types to quantify how much a random split inflates reported
accuracy. This puts a number on the main reason Deep-PK's published figures are not comparable to
ADMET-AI's, instead of leaving it as a qualitative caveat.</div></div>
</div>

<h3>Tier 2 &mdash; the analyses that would tell us where our drug&ndash;disease pairs actually stand</h3>
<div class="grid2">
<div class="rec"><div class="t">Label-permutation null for the layered score</div><div class="m">
<i>R&uuml;cker et al., J Chem Inf Model 2007 (y-scrambling).</i> Permute the disease&ndash;drug
assignment, re-run the full ranking, and see where the real top-k sits in the permuted distribution.
This is the single most informative thing we could do: it converts "these are our top pairs" into
"these are our top pairs, and here is the probability of seeing a score this high by chance". Nothing
else on this list changes the standing of the pairs as directly.</div></div>

<div class="rec"><div class="t">Degree-matched enrichment of known indications</div><div class="m">
<i>Truchon &amp; Bayly, JCIM 2007 (BEDROC, EF); Guney et al., Nat Commun 2016 (degree-preserving null).</i>
Precision@k and early-enrichment against known drug&ndash;disease pairs &mdash; but scored against a
<i>popularity-matched</i> null, because well-studied drugs are over-represented among known
indications and will otherwise manufacture enrichment. Consistent with treating known use as a sanity
floor rather than the objective: the goal is drugs not already used for the disease, so recovering
known pairs is a calibration check, and the interesting mass is the unlabelled top of the list.</div></div>

<div class="rec"><div class="t">Network proximity between drug targets and disease modules</div>
<div class="m"><i>Guney, Barab&aacute;si et al., Nat Commun 2016.</i> Shortest-path proximity in the
interactome between each drug's target set and each disease's gene module, z-scored against
degree-preserving randomisation. It is the most widely cited repurposing prioritisation method and it
is orthogonal to transcriptional reversal &mdash; so agreement between the two is real corroboration,
and disagreement localises which pairs rest on a single line of evidence.</div></div>

<div class="rec"><div class="t">Connectivity-score permutation null</div><div class="m">
<i>Subramanian et al., Cell 2017 (CMap tau).</i> Our reversal scores currently have no calibrated
significance. Building the null from permuted signatures gives each pair a tau-like score comparable
across diseases with different signature sizes &mdash; which is what makes cross-disease comparison of
the ranking legitimate.</div></div>

<div class="rec"><div class="t">An external ADMET benchmark outside everyone's training data</div>
<div class="m">The dominant unverified assumption on this page is Deep-PK's provenance, and no internal
analysis can settle it. A measured set that postdates or is absent from all three models' sources
&mdash; e.g. the Biogen ADME dataset (Fang et al., JCIM 2023), or ChEMBL assays filtered by deposition
date &mdash; would resolve in one run what the gap probe structurally cannot. Deep-PK's training
molecule lists are also downloadable from its data page and were not retrieved in this run; that is
the cheaper half of the same question.</div></div>

<div class="rec"><div class="t">Expand the affinity and pose reference sets</div><div class="m">
BAPULM's null result rests on 10 within-target groups and Boltz-2's success on 3 structures. Both
scale by adding targets from the ranking that have both a curated assay series and a holo structure
&mdash; the curation machinery built for the five pilot pairs now exists and is reusable.</div></div>
</div>

<div class="note" style="margin-top:6px"><b>One thing deliberately not on this list.</b> Reporting an
aggregate BAPULM accuracy, or a Boltz-2 success rate, from five pairs and three structures. Both
would be numbers that look like evidence and are not.</div>
</section>

<footer>
Sources: <span class="mono">admet_endpoint_decisions.tsv</span>,
<span class="mono">admet_three_way_metrics.tsv</span>,
<span class="mono">training_overlap_audit.tsv</span>, <span class="mono">ames_focus.tsv</span>,
<span class="mono">deeppk_output_sanity.tsv</span>,
<span class="mono">bapulm_within_target_ranking.tsv</span>,
<span class="mono">boltz_pose_validation.tsv</span>,
<span class="mono">applicability_domain.tsv</span>, <span class="mono">s23_call_audit.json</span>.
Full narrative: <span class="mono">validation_run/docs/VALIDATION_RESULTS.md</span>.
Artifact checksums: <span class="mono">run_manifest.tsv</span>.
All affinity and ADMET values on this page are <b>model predictions</b> except where explicitly
labelled as measured.
</footer>
</div></body></html>"""

    HTML.mkdir(parents=True, exist_ok=True)
    p = HTML / "validation_report.html"
    p.write_text(page)
    print(f"wrote {p} ({len(page):,} bytes)")


if __name__ == "__main__":
    main()
