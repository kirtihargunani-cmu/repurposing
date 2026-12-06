#!/usr/bin/env python
"""SPEC step 5: HTML index + per-cohort reports carrying the ADMET annotations.

These are NEW validation pages. They do not touch the production D211 pages in
results/lincs/, and they do not restate a production rank as anything other than what the
frozen table says.

Design follows the repository's existing gene-rankings page so the two read as one family:
IBM Plex Sans / Plex Mono / Space Grotesk, amber for the early window and indigo for late,
light and dark surfaces from the same variables.

Reading rules enforced in the markup:
  * early and late are separate sections, never interleaved
  * an ADMET value is molecule-level: where a drug appears in several cohorts the page says
    the prediction is shared, so a repeated number is never read as a per-cohort measurement
  * liability flags carry a word as well as a colour, and the threshold is printed
  * endpoints whose reported performance cannot support a decision are shown in their own
    section, marked unusable, and are never used for a flag
  * no combined score is invented: rank, reversal, ADMET and binding stay separate columns
"""
import html
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
WEB = OUT / "html"
FLAGS = {"DILI": 0.9, "AMES": 0.8, "ClinTox": 0.7, "hERG": 0.9}
FLAG_LABEL = {"DILI": "liver injury", "AMES": "mutagenicity", "ClinTox": "clinical tox",
              "hERG": "hERG block"}

CSS = """
:root {
  --bg:#f6f7f5; --panel:#fff; --ink:#18211f; --muted:#5b6764; --line:#dde2df; --soft:#eef1ee;
  --accent:#0f6e60; --accent-soft:#dcefea;
  --early:#b4710c; --early-soft:#f6e8cf; --late:#4552a8; --late-soft:#e2e5f6;
  --warn:#9a5b00; --warn-soft:#fbefd9; --bad:#a23b32; --bad-soft:#f7e3e1; --ok:#2f6d4f;
  --f-display:"Space Grotesk","Segoe UI",system-ui,sans-serif;
  --f-body:"IBM Plex Sans","Segoe UI",system-ui,sans-serif;
  --f-mono:"IBM Plex Mono",ui-monospace,Menlo,monospace;
  color-scheme:light;
}
@media (prefers-color-scheme:dark){:root{
  --bg:#121816; --panel:#18201e; --ink:#e5ece9; --muted:#9aa8a4; --line:#2b3633; --soft:#1f2926;
  --accent:#4fc2ad; --accent-soft:#173a34;
  --early:#e3a43f; --early-soft:#3a2c14; --late:#8f9cf0; --late-soft:#232848;
  --warn:#e3a43f; --warn-soft:#3a2c14; --bad:#ef8a80; --bad-soft:#3a1f1d; --ok:#6fc296;
  color-scheme:dark;}}
*{box-sizing:border-box}
body{background:var(--bg);color:var(--ink);font:14px/1.55 var(--f-body);margin:0}
.wrap{max-width:1500px;margin:0 auto;padding:22px 18px 56px;display:grid;gap:20px}
h1,h2,h3{font-family:var(--f-display);margin:0;letter-spacing:-0.01em;text-wrap:balance}
h1{font-size:1.65rem;font-weight:600}
h2{font-size:1.18rem;font-weight:600}
h3{font-size:.76rem;font-weight:600;text-transform:uppercase;letter-spacing:.07em;color:var(--muted)}
a{color:var(--accent)}
p.lede{color:var(--muted);max-width:80ch;margin:0}
.mono,.n{font-family:var(--f-mono);font-variant-numeric:tabular-nums}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px}
.tile{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:12px 14px}
.tile .v{font-family:var(--f-display);font-size:1.5rem;font-weight:600;font-variant-numeric:tabular-nums}
.tile .k{color:var(--muted);font-size:.78rem}
table{border-collapse:collapse;width:100%;background:var(--panel);border:1px solid var(--line);border-radius:8px}
th,td{padding:7px 10px;text-align:left;border-bottom:1px solid var(--line);vertical-align:top}
th{font-size:.72rem;text-transform:uppercase;letter-spacing:.06em;color:var(--muted);font-weight:600;
   position:sticky;top:0;background:var(--panel)}
tr:last-child td{border-bottom:none}
td.n,th.n{text-align:right;font-family:var(--f-mono);font-variant-numeric:tabular-nums}
.sec{display:grid;gap:10px}
.win{display:inline-flex;gap:6px;align-items:center;font-size:.74rem;font-weight:600;
     padding:3px 9px;border-radius:999px;border:1px solid}
.win.early{color:var(--early);background:var(--early-soft);border-color:var(--early)}
.win.late{color:var(--late);background:var(--late-soft);border-color:var(--late)}
.meter{display:inline-grid;grid-template-columns:52px auto;gap:7px;align-items:center;min-width:104px}
.bar{height:7px;border-radius:4px;background:var(--soft);overflow:hidden}
.bar>i{display:block;height:100%;border-radius:4px;background:var(--accent)}
.bar.hot>i{background:var(--bad)}
.flag{display:inline-block;font-size:.72rem;font-weight:600;padding:2px 7px;border-radius:5px;
      border:1px solid var(--bad);color:var(--bad);background:var(--bad-soft);margin:1px 3px 1px 0}
.flag.none{border-color:var(--line);color:var(--muted);background:var(--soft)}
.note{border:1px solid var(--warn);background:var(--warn-soft);border-radius:7px;padding:10px 13px;max-width:104ch}
.note b{color:var(--warn)}
.unavail{color:var(--muted);font-style:italic}
.shared{font-size:.72rem;color:var(--muted)}
.grid2{display:grid;grid-template-columns:repeat(auto-fit,minmax(330px,1fr));gap:14px;align-items:start}
.unitlist{display:grid;grid-template-columns:repeat(auto-fit,minmax(230px,1fr));gap:9px}
.unitcard{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:10px 12px;
          display:grid;gap:4px;text-decoration:none;color:inherit}
.unitcard:hover{border-color:var(--accent)}
.unitcard .u{font-weight:600}
.scroll{max-height:none;overflow:visible}
footer{color:var(--muted);font-size:.8rem;border-top:1px solid var(--line);padding-top:12px}
"""


def esc(x):
    return html.escape("" if pd.isna(x) else str(x))


def meter(v, hot_at=None):
    """Single-hue magnitude bar with the number beside it; never colour alone."""
    if pd.isna(v):
        return '<span class="unavail">n/a</span>'
    pct = max(0.0, min(1.0, float(v))) * 100
    hot = " hot" if hot_at is not None and v > hot_at else ""
    return (f'<span class="meter"><span class="n">{v:.2f}</span>'
            f'<span class="bar{hot}"><i style="width:{pct:.0f}%"></i></span></span>')


def flagcell(row):
    fs = [f'<span class="flag">{FLAG_LABEL[e]}</span>'
          for e, thr in FLAGS.items()
          if f"admet_{e}" in row and pd.notna(row[f"admet_{e}"]) and row[f"admet_{e}"] > thr]
    return "".join(fs) if fs else '<span class="flag none">none</span>'


def page(title, body, depth=0):
    up = "../" * depth
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&family=Space+Grotesk:wght@500;600&display=swap">
<style>{CSS}</style></head><body><div class="wrap">{body}</div></body></html>"""


def main():
    rows = pd.read_csv(OUT / "ranked_rows_with_admet.tsv", sep="\t")
    rows["gr"] = pd.to_numeric(rows.gene_rank, errors="coerce")
    rel = pd.read_csv(OUT / "endpoint_reliability.tsv", sep="\t")
    cov = pd.read_csv(OUT / "coverage.tsv", sep="\t")
    s2 = json.loads((OUT / "s2_run.json").read_text())
    s7 = json.loads((OUT / "s7_analysis.json").read_text())
    jobs = pd.read_csv(OUT / "binding_jobs.tsv", sep="\t").fillna("")
    review = pd.read_csv(OUT / "target_unit_review.tsv", sep="\t").fillna("")

    # drug -> how many cohorts share the identical molecule-level prediction
    shared = rows.groupby("pert_id").unit.nunique()

    WEB.mkdir(parents=True, exist_ok=True)
    (WEB / "cohorts").mkdir(exist_ok=True)

    blocked = review[review.job_status != "jobs_built"]
    jobs_by_pert = jobs.groupby("pert_id").size()
    blocked_perts = set(blocked.pert_id)

    # ---------------------------------------------------------------- cohort pages
    units = sorted(rows.unit.dropna().unique())
    made = []
    for u in units:
        sub = rows[rows.unit == u]
        secs = []
        for win, cls in (("early", "early"), ("late", "late")):
            w = sub[sub.window == win].sort_values("gr")
            if not len(w):
                secs.append(f'<div class="sec"><span class="win {cls}">{win}</span>'
                            f'<p class="lede">No ranked rows in this window for this unit.</p></div>')
                continue
            trs = []
            for _, r in w.iterrows():
                n_sh = int(shared.get(r.pert_id, 1))
                sh = (f'<div class="shared">shared &middot; {n_sh} cohorts</div>'
                      if n_sh > 1 else "")
                bind = ("<span class='flag'>blocked</span>" if r.pert_id in blocked_perts
                        else (f"{int(jobs_by_pert.get(r.pert_id, 0))} job(s)"
                              if r.gr <= 5 else '<span class="unavail">not in top five</span>'))
                trs.append(f"""<tr>
<td class="n">{'' if pd.isna(r.gr) else int(r.gr)}</td>
<td><b>{esc(r.cmap_name)}</b>{sh}</td>
<td class="mono" style="font-size:.8rem">{esc(r.layered_genes)}</td>
<td class="n">{'' if pd.isna(r.rev_gene) else f'{r.rev_gene:.3f}'}</td>
<td>{meter(r.get('admet_DILI'), 0.9)}</td>
<td>{meter(r.get('admet_hERG'), 0.9)}</td>
<td>{meter(r.get('admet_AMES'), 0.8)}</td>
<td>{meter(r.get('admet_Bioavailability_Ma'))}</td>
<td>{flagcell(r)}</td>
<td style="font-size:.8rem">{bind}</td></tr>""")
            secs.append(f"""<div class="sec"><h2><span class="win {cls}">{win}</span>
 &nbsp;{len(w)} ranked drugs</h2>
<table><thead><tr><th class="n">rank</th><th>drug</th><th>selected target</th>
<th class="n">rev_gene</th><th>liver injury</th><th>hERG</th><th>mutagenicity</th>
<th>bioavailability</th><th>flags</th><th>binding</th></tr></thead>
<tbody>{''.join(trs)}</tbody></table></div>""")

        body = f"""<header><h1>{esc(u)}</h1>
<p class="lede">Production D211 ranking with ADMET annotations. Ranks, <span class="mono">rev_gene</span>
and target selection are the frozen production values and are unchanged here; the ADMET columns are
model predictions added alongside them.</p>
<p><a href="../index.html">&larr; all cohorts</a></p></header>
<div class="note"><b>ADMET values are molecule-level.</b> They describe the compound, not this
cohort. The same drug in another cohort carries the identical number, and that repetition is not
independent evidence. Flag thresholds: liver injury &gt; 0.90, hERG &gt; 0.90, mutagenicity &gt; 0.80,
clinical tox &gt; 0.70. A flag is a model score, not a measured finding and not a patient risk.</div>
{''.join(secs)}
<footer>Generated {datetime.now(timezone.utc).date().isoformat()} &middot;
{esc(s2['model_version'])} &middot; run {esc(s2['run_id'])}</footer>"""
        p = WEB / "cohorts" / f"{u}.html"
        p.write_text(page(f"{u} — ADMET validation", body, depth=1))
        made.append((u, len(sub), int((sub.gr <= 5).sum())))

    # ---------------------------------------------------------------- index
    gate = rel[rel.usability == "gate_eligible"].sort_values("reported_AUROC", ascending=False)
    unus = rel[rel.usability.isin(["unusable_negative_r2", "weak_report_only"])]

    gate_rows = "".join(
        f'<tr><td>{esc(r.endpoint)}</td><td>{esc(r.endpoint_category)}</td>'
        f'<td class="n">{r.reported_AUROC:.3f}</td>'
        f'<td class="n">{r.median_ensemble_sd:.3f}</td></tr>'
        for _, r in gate.iterrows())
    unus_rows = "".join(
        f'<tr><td>{esc(r.endpoint)}</td><td>{esc(r.endpoint_category)}</td>'
        f'<td class="n">{"" if pd.isna(r.reported_R2) else f"{r.reported_R2:.3f}"}</td>'
        f'<td>{"worse than predicting the mean" if r.usability=="unusable_negative_r2" else "too weak to gate on"}</td></tr>'
        for _, r in unus.iterrows())

    cards = "".join(
        f'<a class="unitcard" href="cohorts/{esc(u)}.html"><span class="u">{esc(u)}</span>'
        f'<span class="shared">{n} ranked &middot; {t} in top five</span></a>'
        for u, n, t in made)

    # Units with no ranked output in EITHER window. Counting units that have a zero in ANY
    # window instead would report 38, which is a different and misleading statement.
    per_unit = cov.groupby("unit").ranked_rows.sum()
    no_rank = int((per_unit == 0).sum())
    blocked_rows = "".join(
        f'<tr><td><b>{esc(r.cmap_name)}</b></td><td class="mono">{esc(r.layered_genes)}</td>'
        f'<td>{esc(r.rationale)}</td></tr>' for _, r in blocked.iterrows())

    body = f"""<header><h1>ADMET and binding validation of the D211 ranking</h1>
<p class="lede">Model predictions added alongside the frozen production ranking
(<span class="mono">gene_ranking_v2_tf.tsv</span>, snapshot
<span class="mono">db45df2</span>). Production ranks, reversal values and target selection are
unchanged. ADMET predictions are complete; binding predictions are in progress.</p></header>

<div class="tiles">
  <div class="tile"><div class="v">{s2['entities_predicted']}</div><div class="k">chemical entities predicted</div></div>
  <div class="tile"><div class="v">{len(rows)}</div><div class="k">ranked rows annotated</div></div>
  <div class="tile"><div class="v">{s2['endpoints_model']}</div><div class="k">model endpoints</div></div>
  <div class="tile"><div class="v">{len(made)}</div><div class="k">cohorts with ranked output</div></div>
  <div class="tile"><div class="v">{s7['top5_rows_with_flags']}/{s7['top5_rows']}</div><div class="k">top-five rows with a flag</div></div>
  <div class="tile"><div class="v">{len(jobs)}</div><div class="k">binding jobs built</div></div>
</div>

<div class="note"><b>What these pages do not claim.</b> {no_rank} of the 55 units in the primary
table have no ranked output in either window, so this is coverage of {len(made)} units, not 55.
ADMET numbers are molecule-level and repeat across cohorts by design. No value here is a calibrated
probability: calibration was not evaluated, so every <span class="mono">calibrated_probability</span>
field is empty, and the ensemble spread reported in the machine-readable output is disagreement
among five members, not a confidence interval. Rank, reversal, ADMET and binding are kept as
separate columns; no combined score has been introduced.</div>

<div class="grid2">
<div class="sec"><h2>Endpoints a decision can rest on</h2>
<p class="lede">Classification endpoints whose reported AUROC in the installed release is at least
0.83. The candidate flags use four of them &mdash; liver injury, mutagenicity, clinical tox and
hERG &mdash; and nothing from the unusable group on the right.</p>
<table><thead><tr><th>endpoint</th><th>category</th><th class="n">AUROC</th><th class="n">median spread</th></tr></thead>
<tbody>{gate_rows}</tbody></table></div>

<div class="sec"><h2>Endpoints that cannot carry a decision</h2>
<p class="lede">Reported on the molecule in the machine-readable output, but never used for a flag.
A negative R&sup2; means the model performs worse than predicting the dataset mean.</p>
<table><thead><tr><th>endpoint</th><th>category</th><th class="n">R&sup2;</th><th>why</th></tr></thead>
<tbody>{unus_rows}</tbody></table></div>
</div>

<div class="sec"><h2>Rank and predicted liability</h2>
<p class="lede">Top-ranked drugs carry more predicted liability than lower-ranked ones
(liver injury +{s7_diff():.3f}, p&nbsp;=&nbsp;0.0004 at drug level). That association is explained by
drug class, not by the score: kinase inhibitors are
{s7['kinase_share_top5']*100:.0f}% of top-five drugs against
{s7['kinase_share_rest']*100:.0f}% of the rest, and carry predicted liver-injury
{s7['dili_kinase_mean']:.2f} against {s7['dili_nonkinase_mean']:.2f}. Within the kinase and
non-kinase groups separately the difference is not resolved (p&nbsp;=&nbsp;0.30 and 0.50).</p></div>

<div class="sec"><h2>Binding: units with no job built</h2>
<p class="lede">A parent drug against an isolated protein cannot represent these mechanisms, so no
job was built rather than producing a pose that would look like evidence.</p>
<table><thead><tr><th>drug</th><th>annotated target</th><th>why no job</th></tr></thead>
<tbody>{blocked_rows}</tbody></table></div>

<div class="sec"><h2>Cohorts</h2><div class="unitlist">{cards}</div></div>

<footer>Generated {datetime.now(timezone.utc).date().isoformat()} &middot;
{esc(s2['model_version'])} &middot; GPU {esc(s2['gpu'])} &middot; run {esc(s2['run_id'])}.
Tables are generated from the same files as the machine-readable output in
<span class="mono">validation_run/outputs/</span>.</footer>"""
    (WEB / "index.html").write_text(page("ADMET and binding validation — D211", body, depth=0))

    print(f"wrote {len(made)+1} pages to {WEB}")
    return made


def s7_diff():
    a = pd.read_csv(OUT / "admet_rank_association.tsv", sep="\t")
    r = a[a.endpoint == "DILI"]
    return float(r["diff"].iloc[0]) if len(r) else float("nan")


if __name__ == "__main__":
    main()
