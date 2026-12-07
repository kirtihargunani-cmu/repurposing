#!/usr/bin/env python
"""TIER 2 (c): network proximity between drug targets and the disease module.

Guney, Menche, Vidal & Barabasi, Nat Commun 2016. For a drug with target set T and a disease with
module S in a protein interaction network,

    d_c(S, T) = (1 / |T|) * sum_{t in T} min_{s in S} d(s, t)        the "closest" measure

and the figure that is interpretable is not d_c itself but its z-score against random target and
module sets of the SAME SIZE AND THE SAME DEGREE PROFILE. Degree matching is not optional: hub
proteins are close to everything, and well-studied drugs target hubs, so an unmatched null turns
"this drug targets famous proteins" into "this drug is proximal to the disease".

WHY THIS IS WORTH RUNNING HERE. It is orthogonal to everything else in the pipeline. The ranking is
built from transcriptional reversal; proximity uses only the interactome topology and the drug's
annotated targets, and never looks at an expression value. Where the two agree, the pair has two
independent lines of evidence. Where they disagree, that localises which pairs rest on one.

CHOICES, each of which bounds the result.

  INTERACTOME: OmniPath (`data/raw/omnipath/omnipath_raw.tsv.gz`), undirected, largest connected
  component. This is the network already in the project, so no new dependency is introduced, but it
  is a signalling-curated network and is smaller and more literature-biased than the interactome
  Guney et al. used. Proximity is a property of the network as much as of the biology; a sparser
  network inflates distances and compresses differences between drugs.

  DISEASE MODULE: the regulators with |NES| >= 2 for that unit, from the pipeline's own
  `fdr10_nes_matrix.tsv`. These are transcription factors inferred as dysregulated in the unit, not
  a literature disease-gene list. So the question asked is specifically "are this drug's targets
  close to the transcription factors this disease dysregulates?", which is the question the pipeline
  is already implicitly making a claim about.

  DRUG TARGETS: `hub_target` where present, else `lincs_target`. Drugs with no annotated target in
  the network are reported as unscorable, never dropped silently.

Outputs: network_proximity.tsv, network_proximity_by_unit.tsv, s34_network_proximity.json
"""
import csv
import gzip
import json
import os
import statistics as st
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, shortest_path

RUN = Path(__file__).resolve().parents[1]
OUT = RUN / "outputs"
PROD = Path(os.environ.get("PROD_ROOT", "/home/kirti/projects/repurposing"))
SFX = os.environ.get("SFX", "_v2_tf")
NET = PROD / "data" / "raw" / "omnipath" / "omnipath_raw.tsv.gz"
NES = PROD / "results" / "step6" / f"aracne_project{SFX}" / "fdr10_nes_matrix.tsv"
ANNOT = PROD / "results" / "lincs" / "drug_annotations.tsv"
RANK = PROD / "results" / "lincs" / f"gene_ranking{SFX}.tsv"

NES_CUT = 2.0
N_RAND = 1000
SEED = 20261207
MIN_MODULE, MIN_TARGETS = 10, 1
Z_SIG = -1.645          # Guney's one-sided 0.05 criterion for "proximal"


def load_graph():
    src, dst = [], []
    with gzip.open(NET, "rt") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            a, b = r["source_genesymbol"], r["target_genesymbol"]
            if a and b and a != b:
                src.append(a)
                dst.append(b)
    nodes = sorted(set(src) | set(dst))
    idx = {g: i for i, g in enumerate(nodes)}
    i = np.array([idx[a] for a in src])
    j = np.array([idx[b] for b in dst])
    n = len(nodes)
    A = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)).tocsr()
    A = ((A + A.T) > 0).astype(np.int8)          # undirected, unweighted, de-duplicated
    ncc, lab = connected_components(A, directed=False)
    big = np.bincount(lab).argmax()
    keep = np.where(lab == big)[0]
    A = A[keep][:, keep]
    nodes = [nodes[k] for k in keep]
    print(f"interactome: {len(nodes)} nodes in the largest component of {ncc}, "
          f"{int(A.nnz / 2)} undirected edges")
    return A.tocsr(), {g: i for i, g in enumerate(nodes)}, nodes


def degree_bins(deg, min_per_bin=100):
    """Guney's degree binning: walk nodes in ascending degree, close a bin once it holds at least
    min_per_bin nodes AND the next node has a different degree, so equal-degree nodes never split."""
    order = np.argsort(deg, kind="stable")
    bins, cur = [], []
    for pos, k in enumerate(order):
        cur.append(k)
        last = pos == len(order) - 1
        if len(cur) >= min_per_bin and (last or deg[order[pos + 1]] != deg[k]):
            bins.append(np.array(cur))
            cur = []
    if cur:
        if bins:
            bins[-1] = np.concatenate([bins[-1], np.array(cur)])
        else:
            bins.append(np.array(cur))
    bin_of = np.empty(len(deg), int)
    for bi, b in enumerate(bins):
        bin_of[b] = bi
    return bins, bin_of


def sample_matched(node_idx, bins, bin_of, n_draw, rng):
    """(n_draw, len(node_idx)) degree-matched replacements, vectorised over bins."""
    b = bin_of[node_idx]
    out = np.empty((n_draw, len(node_idx)), int)
    for bi in np.unique(b):
        cols = np.where(b == bi)[0]
        members = bins[bi]
        pick = rng.integers(len(members), size=(n_draw, len(cols)))
        out[:, cols] = members[pick]
    return out


def closest(D, S, T):
    """d_c(S,T) = mean over targets of the minimum distance to any module gene."""
    sub = D[np.ix_(T, S)]
    m = sub.min(axis=1).astype(float)
    m[m > 250] = np.nan                     # unreachable
    return float(np.nanmean(m)) if not np.all(np.isnan(m)) else None


def main():
    rng = np.random.default_rng(SEED)
    A, idx, nodes = load_graph()
    n = len(nodes)
    deg = np.asarray(A.sum(axis=1)).ravel()

    print("computing all-pairs shortest paths ...")
    D = np.full((n, n), 255, np.uint8)
    for lo in range(0, n, 512):
        hi = min(n, lo + 512)
        d = shortest_path(A, method="D", unweighted=True, directed=False,
                          indices=np.arange(lo, hi))
        d[~np.isfinite(d)] = 255
        D[lo:hi] = np.minimum(d, 255).astype(np.uint8)
    print("done")

    bins, bin_of = degree_bins(deg)
    print(f"{len(bins)} degree bins")

    # ---- disease modules ----
    with NES.open() as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        nes_rows = list(rd)
    units = hdr[1:]
    modules = {}
    for ci, u in enumerate(units, start=1):
        g = []
        for r in nes_rows:
            v = r[ci]
            if v in ("", "NA", "NaN", "nan"):
                continue
            if abs(float(v)) >= NES_CUT and r[0] in idx:
                g.append(idx[r[0]])
        if len(g) >= MIN_MODULE:
            modules[u] = np.array(sorted(set(g)))
    print(f"disease modules built for {len(modules)} units "
          f"(median size {int(st.median(len(v) for v in modules.values()))})")

    # ---- drug targets ----
    targets, no_target = {}, set()
    for r in csv.DictReader(ANNOT.open(), delimiter="\t"):
        raw = r["hub_target"] or r["lincs_target"] or ""
        g = sorted({idx[s] for s in raw.split("|") if s in idx})
        if len(g) >= MIN_TARGETS:
            targets[r["pert_id"]] = np.array(g)
        else:
            no_target.add(r["pert_id"])

    # ---- the ranked pairs ----
    rank = [r for r in csv.DictReader(RANK.open(), delimiter="\t")
            if r["window"] in ("early", "late") and r["eligible"] == "True"
            and r["rev_gene"] not in ("", "NA")]
    print(f"eligible ranked rows: {len(rank)}")

    # cache of random draws per (module, n_targets) is impractical; cache per unit instead
    rand_modules = {}

    def module_draws(u):
        if u not in rand_modules:
            rand_modules[u] = sample_matched(modules[u], bins, bin_of, N_RAND, rng)
        return rand_modules[u]

    rows, zs_by_unit = [], defaultdict(list)
    for r in rank:
        u, pid = r["unit"], r["pert_id"]
        if u not in modules or pid not in targets:
            rows.append(dict(unit=u, window=r["window"], pert_id=pid, cmap_name=r["cmap_name"],
                             gene_rank=r["gene_rank"], rev_gene=r["rev_gene"],
                             n_module_genes=len(modules.get(u, [])),
                             n_targets_in_network=len(targets.get(pid, [])),
                             d_closest="NA", z_proximity="NA", p_one_sided="NA",
                             verdict=("no disease module" if u not in modules
                                      else "no annotated target in the interactome")))
            continue
        S, T = modules[u], targets[pid]
        obs = closest(D, S, T)
        if obs is None:
            rows.append(dict(unit=u, window=r["window"], pert_id=pid, cmap_name=r["cmap_name"],
                             gene_rank=r["gene_rank"], rev_gene=r["rev_gene"],
                             n_module_genes=len(S), n_targets_in_network=len(T),
                             d_closest="NA", z_proximity="NA", p_one_sided="NA",
                             verdict="targets unreachable from the module"))
            continue
        Sd = module_draws(u)
        Td = sample_matched(T, bins, bin_of, N_RAND, rng)
        # one fancy-index instead of N_RAND of them: (N_RAND, |T|, |S|)
        sub = D[Td[:, :, None], Sd[:, None, :]].astype(np.float32)
        sub[sub > 250] = np.nan
        with np.errstate(invalid="ignore"):
            null = np.nanmean(np.nanmin(sub, axis=2), axis=1)
        mu, sd = np.nanmean(null), np.nanstd(null)
        z = (obs - mu) / sd if sd else float("nan")
        p = float((np.nansum(null <= obs) + 1) / (np.sum(~np.isnan(null)) + 1))
        rows.append(dict(unit=u, window=r["window"], pert_id=pid, cmap_name=r["cmap_name"],
                         gene_rank=r["gene_rank"], rev_gene=r["rev_gene"],
                         n_module_genes=len(S), n_targets_in_network=len(T),
                         d_closest=f"{obs:.3f}", z_proximity=f"{z:+.3f}",
                         p_one_sided=f"{p:.4f}",
                         verdict=("PROXIMAL (z < -1.645)" if z < Z_SIG else
                                  "not proximal" if z < 0 else "further than chance")))
        zs_by_unit[(u, r["window"])].append((int(r["gene_rank"]) if r["gene_rank"] else 10**6, z))

    # ---- does proximity agree with the transcriptional ranking? ----
    per_unit = []
    for (u, w), vals in sorted(zs_by_unit.items()):
        if len(vals) < 10:
            per_unit.append(dict(unit=u, window=w, n_scored=len(vals), mean_z_top5="NA",
                                 mean_z_rest="NA", difference="NA", spearman_rank_vs_z="NA",
                                 verdict="underpowered"))
            continue
        vals.sort()
        top = [z for rk, z in vals if rk <= 5]
        rest = [z for rk, z in vals if rk > 5]
        rk = np.array([v[0] for v in vals], float)
        zz = np.array([v[1] for v in vals], float)
        ok = np.isfinite(zz)
        rho = (float(np.corrcoef(np.argsort(np.argsort(rk[ok])),
                                 np.argsort(np.argsort(zz[ok])))[0, 1])
               if ok.sum() > 3 else float("nan"))
        per_unit.append(dict(
            unit=u, window=w, n_scored=len(vals),
            mean_z_top5=f"{np.mean(top):+.3f}" if top else "NA",
            mean_z_rest=f"{np.mean(rest):+.3f}" if rest else "NA",
            difference=f"{np.mean(top) - np.mean(rest):+.3f}" if top and rest else "NA",
            spearman_rank_vs_z=f"{rho:+.3f}" if np.isfinite(rho) else "NA",
            verdict=("top-5 is more proximal than the rest" if top and rest
                     and np.mean(top) < np.mean(rest) else "no proximity advantage for the top-5")))

    def write(path, data, cols):
        with path.open("w") as f:
            f.write("\t".join(cols) + "\n")
            for r in data:
                f.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"wrote {path} ({len(data)} rows)")

    write(OUT / "network_proximity.tsv", rows,
          ["unit", "window", "pert_id", "cmap_name", "gene_rank", "rev_gene", "n_module_genes",
           "n_targets_in_network", "d_closest", "z_proximity", "p_one_sided", "verdict"])
    write(OUT / "network_proximity_by_unit.tsv", per_unit,
          ["unit", "window", "n_scored", "mean_z_top5", "mean_z_rest", "difference",
           "spearman_rank_vs_z", "verdict"])

    sc = [r for r in rows if r["z_proximity"] != "NA"]
    zvals = [float(r["z_proximity"]) for r in sc]
    pw = [r for r in per_unit if r["difference"] != "NA"]
    summary = dict(
        interactome=str(NET), n_nodes=n, nes_cutoff=NES_CUT, n_random=N_RAND, seed=SEED,
        n_ranked_rows=len(rank), n_scored=len(sc),
        n_unscored_no_target=sum(1 for r in rows
                                 if r["verdict"] == "no annotated target in the interactome"),
        n_unscored_no_module=sum(1 for r in rows if r["verdict"] == "no disease module"),
        median_z=round(st.median(zvals), 3) if zvals else None,
        n_proximal=sum(1 for z in zvals if z < Z_SIG),
        pct_proximal=round(100 * sum(1 for z in zvals if z < Z_SIG) / len(zvals), 1) if zvals else None,
        n_units_top5_more_proximal=sum(1 for r in pw if float(r["difference"]) < 0),
        n_units_compared=len(pw),
        median_top5_minus_rest_z=(round(st.median(float(r["difference"]) for r in pw), 3)
                                  if pw else None),
        median_spearman_rank_vs_z=(round(st.median(float(r["spearman_rank_vs_z"]) for r in pw
                                                   if r["spearman_rank_vs_z"] != "NA"), 3)
                                   if pw else None),
        reading=("z < -1.645 is Guney's criterion for a proximal drug-disease pair. A negative "
                 "difference in the per-unit table means the transcriptionally top-ranked drugs "
                 "are ALSO closer in the network - independent corroboration. A value near zero "
                 "means the two lines of evidence are unrelated, which is informative either way: "
                 "it says the ranking is not merely recovering network topology."),
        limitation=("OmniPath is signalling-curated and smaller than the interactome Guney et al. "
                    "used; distances are correspondingly inflated and differences compressed. The "
                    "disease module is the pipeline's own dysregulated-TF set, not a literature "
                    "disease-gene list, so this tests proximity to that definition of the disease."),
    )
    (OUT / "s34_network_proximity.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
