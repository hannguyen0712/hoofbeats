import _paths  # noqa: F401  (repository root on sys.path)
import json, math, random, time
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

import eval_ranker as er
import hoofbeats.__main__ as hb
from hoofbeats import oncology as on
from hoofbeats.evaluate import ci, hit, pct, rr, table, using
from hoofbeats.similar import CombinedRanker as C

OUT = Path("results/oncology")
CAP = 10
CLINIC = math.log(27)
CONTROLS = 500


def pool(r):
    sample, side = er.sample_split(r)
    dside = {}
    for c in sample:
        dside.setdefault(c.truth[0], side[c.case_id])
    cps, groups = on.predisposition_diseases(r), defaultdict(list)
    for c in er.usable(r):
        d, tum = c.truth[0], bool(on.tumour_findings(r, c))
        if d in cps or tum:
            kind = ("cps" if d in cps else "other") + (" + tumour" if tum else "")
            groups[("dev" if dside.get(d) == "dev" else "held", d, kind)].append(c)
    out = []
    for key in sorted(groups):
        cs = sorted(groups[key], key=lambda c: c.case_id)
        random.Random(f"oncology:{key}").shuffle(cs)
        out += [(key[0], key[2], c) for c in cs[:CAP]]
    return out


def controls(r, n=CONTROLS) -> list:
    # published patients with a rare disease that is not a CPS and no tumour: how often the oncology layer refers them
    cps = on.predisposition_diseases(r)
    cs = sorted((c for c in er.usable(r) if c.truth[0] not in cps and not on.tumour_findings(r, c)), key=lambda c: c.case_id)
    random.Random("oncology:controls").shuffle(cs)
    return cs[:n]


def gold_rank(s, g):
    return int((s[~g] >= s[g].max()).sum()) + 1


def score_pool():
    r0, rc = er.kb("2,0.5"), er.kb(C.SERIES)
    cases = pool(r0)
    allc = er.usable(r0)
    lib, prof = er.es.CaseLibrary(rc, allc), er.es.ProfileMatcher(rc)
    cps = np.array([d in on.predisposition_diseases(rc) for d in rc.diseases])
    rows = []
    with using(rc, **C.RANKER):
        for split, kind, c in cases:
            ex, g = hb.leak(c), np.array([d in c.truth for d in rc.diseases])
            gene = np.array([bool(set(c.genes) & rc.db.disease_genes.get(d, set())) for d in rc.diseases])
            base = rc.score(c, ex).log_scores + C.BETA * prof.scores(c, ex) + C.LAMBDA * lib.disease_scores(c)[0]
            p0 = r0.score(c, ex)
            with using(r0, use_genes=True):
                p0g = r0.score(c, ex)
            R = {"ranker": p0.rank_of(c.truth), "ranker + gene": p0g.rank_of(c.truth),
                 "combined": gold_rank(base, g), "combined + gene": gold_rank(base + math.log(C.GENE_LR) * gene, g),
                 "combined, cancer-clinic prior": gold_rank(base + CLINIC * cps, g)}
            order = on.order_ids(rc, base)
            ref = on.check(r0, replace(c, genes=[]), order, ex, 10)["referral"]
            rows.append({"split": split, "group": kind, "case": c.case_id, "truth": c.truth[0],
                         "combined first": order[0], "findings": "|".join(sorted(c.present)),
                         "tier": ref["tier"], "refer": ref["refer"], "ref_share": ref["share"],
                         "evaluable": hb.evaluable(r0, c), "has_gene": bool(gene.any()),
                         "cps_share": on.cps_share(r0, p0.probs), **R,
                         "panel_size": len(on.panel(rc, order)), "panel_hit": bool(set(on.panel(rc, order)) & set(c.genes))})
        for c in controls(r0):
            ex = hb.leak(c)
            base = rc.score(c, ex).log_scores + C.BETA * prof.scores(c, ex) + C.LAMBDA * lib.disease_scores(c)[0]
            ref = on.check(r0, replace(c, genes=[]), on.order_ids(rc, base), ex, 10)["referral"]
            rows.append({"split": "control", "group": "other, no tumour", "case": c.case_id, "truth": c.truth[0],
                         "tier": ref["tier"], "refer": ref["refer"], "ref_share": ref["share"]})
    return pd.DataFrame(rows)


def by_disease(x, names, cps) -> tuple[list[list], dict]:
    # where the ranker and the combined ranking disagree at Top-1, one row per disease, and the group's Top-1 with each
    # disease counted once and without its largest disease
    top1 = lambda v: float(np.mean([1.0 if r == r and r is not None and r <= 1 else 0.0 for r in v]))
    rows = []
    for d, g in x.groupby("truth"):
        r, c = top1(g.ranker), top1(g.combined)
        if r != c:
            first = g["combined first"].mode().iloc[0]
            rows.append([names.get(d, d), len(g), g.findings.nunique(), f"{100 * r:.0f}", f"{100 * c:.0f}",
                         names.get(first, first) + (" (CPS)" if first in cps else " (not a CPS)")])
    big = x.truth.value_counts().index[0]
    rest, per = x[x.truth != big], x.groupby("truth")
    summary = {"each disease once": [100 * per.ranker.apply(top1).mean(), 100 * per.combined.apply(top1).mean()],
               f"without {names.get(big, big)} ({(x.truth == big).sum()} patients)": [100 * top1(rest.ranker),
                                                                                  100 * top1(rest.combined)]}
    return sorted(rows, key=lambda r: -r[1]), summary


def flag_threshold(dev):
    pos = np.sort(dev[dev.group.str.startswith("cps")].cps_share.values)
    return float(pos[int(math.floor(0.1 * len(pos)))])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df = score_pool()
    df.to_csv(OUT / "cases.csv", index=False)
    r0 = er.kb("2,0.5")
    methods = ["ranker", "combined", "combined, cancer-clinic prior", "ranker + gene", "combined + gene"]
    t = flag_threshold(df[df.split == "dev"])
    parts, js = [f"# Oncology: cancer predisposition syndromes ({time.strftime('%Y-%m-%d')})",
                 f"{len(on.predisposition_diseases(r0))} syndromes (a neoplasm annotation and a gene from "
                 f"the CPS list or a cancer word in the name, plus every Fanconi anemia group). Up to {CAP} patients per disease and group; dev = "
                 "diseases on the dev side, held = the rest. Annotations supported only by the patient's own paper are "
                 f"removed. Referral: tier 1, a published criterion (tumour testing guideline, tumour result, whole-patient); "
                 f"tier 2, none, but 85% or more of the probability on syndromes. These patients come with findings only, "
                 f"so family history and note-based criteria cannot fire. The earlier share flag (threshold for 90% dev "
                 f"sensitivity: {t:.3f}) is kept for comparison."], {"flag": t}
    for split in ("dev", "held"):
        s = df[df.split == split]
        s = s.assign(refer=s.refer.astype(bool))
        for grp in sorted(s.group.unique()):
            x = s[s.group == grp]
            g = list(x.truth)
            res = {m: {k: ci(hit(x[m], n), g) for k, n in (("top1", 1), ("top10", 10))} | {"mrr": ci(rr(x[m]), g)}
                   for m in methods}
            js[f"{split} {grp}"] = res
            parts.append(f"## {split}, {grp} ({len(x)} patients, {x.truth.nunique()} diseases)\n\n" + table(
                ["method", "Top-1", "Top-10", "MRR"], [[m, *(pct(res[m][k]) for k in ("top1", "top10", "mrr"))] for m in methods]))
            if grp.startswith("cps"):
                diff, summary = by_disease(x, r0.db.names, on.predisposition_diseases(r0))
                js[f"{split} {grp} by disease"] = {"diseases": diff, "summary": summary}
                parts.append("Ranker against combined at Top-1, diseases where they differ:\n\n"
                             + table(["disease", "patients", "distinct finding sets", "ranker Top-1 %", "combined Top-1 %",
                                      "combined ranks first (most often)"], diff) + "\n\n"
                             + table(["Top-1 %", "ranker", "combined"], [[k, f"{a:.1f}", f"{b:.1f}"] for k, (a, b) in summary.items()]))
        cp, ot = s[s.group.str.startswith("cps")], s[s.group == "other + tumour"]
        sens, spec = ci(cp.cps_share >= t, cp.truth), ci(ot.cps_share < t, ot.truth)
        auc = float(((cp.cps_share.values[:, None] > ot.cps_share.values[None]).mean()
                     + 0.5 * (cp.cps_share.values[:, None] == ot.cps_share.values[None]).mean()))
        cov = ci(cp.panel_hit, cp.truth)
        js[f"{split} flag"] = {"sensitivity": sens, "specificity": spec, "auc": auc, "panel_hit": cov,
                               "panel_median": float(cp.panel_size.median())}
        tiers = {}
        for name, m in (("tier 1", lambda x: x.tier == "criteria"), ("tiers 1 and 2", lambda x: x.refer.astype(bool))):
            tiers[name] = {"sensitivity": ci(m(cp), cp.truth), "specificity": ci(~m(ot), ot.truth)}
        js[f"{split} referral"] = tiers
        parts.append(f"## {split}: referral and gene panel\n\n" + table(
            ["measure", "value"], [[f"referral, {k}: {w}", pct(v[q])] for k, v in tiers.items()
                                   for q, w in (("sensitivity", "sensitivity, CPS patients"),
                                                ("specificity", "specificity, other tumour patients"))]
            + [["earlier share flag: sensitivity, CPS patients", pct(sens)],
               ["earlier share flag: specificity, other tumour patients", pct(spec)], ["earlier share flag: AUC", f"{auc:.2f}"],
               ["causal gene in panel (CPS of combined top 10)", pct(cov)],
               ["median panel size", f"{cp.panel_size.median():.0f} genes"]]))
    c = df[df.split == "control"]
    if len(c):
        js["control"] = {"patients": len(c), "diseases": int(c.truth.nunique()), "referred": int(c.refer.astype(bool).sum()),
                         "tier 1": int((c.tier == "criteria").sum())}
        parts.append(f"## Control: published patients without cancer ({len(c)} patients, {c.truth.nunique()} diseases)\n\n"
                     "A seeded sample of patients whose disease is not a CPS and who have no tumour; the share referred is "
                     "the false referral rate outside oncology. They have no notes or relatives, so the family and "
                     "note-based rules cannot fire.\n\n" + table(["measure", "referred"], [
                         ["tier 1", pct(ci(c.tier == "criteria", c.truth))], ["tiers 1 and 2", pct(ci(c.refer.astype(bool), c.truth))]]))
    (OUT / "results.md").write_text("\n\n".join(parts) + "\n")
    (OUT / "results.json").write_text(json.dumps(js, indent=1))
    print("\n\n".join(parts))


if __name__ == "__main__":
    main()
