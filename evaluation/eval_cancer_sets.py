import _paths  # noqa: F401  (repository root on sys.path)
import argparse
import json
import math
import time
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

import eval_ranker as er
import hoofbeats.__main__ as hb
from hoofbeats import cancer_sets as cs
from hoofbeats import oncology as on
from hoofbeats.data import Extractor
from hoofbeats.evaluate import ci, hit, pct, rr, table, using
from hoofbeats.similar import CombinedRanker as C

OUT = Path("results/cancer_sets")
DATA = Path("data/cancer_sets")


class Engine:
    def __init__(self):
        self.r, rc = er.kb("2,0.5"), er.kb(C.SERIES)
        for k, v in on.REFERRAL_RANKER.items():          # the settings the saved results and the referral model used
            setattr(self.r, k, v)
        self.library = er.usable(self.r)
        self.cr = C(rc, self.library)
        self.cps = on.predisposition_diseases(self.r)

    def score(self, c, ex):
        bare = replace(c, genes=[])
        p = self.r.score(bare, ex)
        with using(self.r, use_genes=True):
            pg = self.r.score(c, ex)
        with using(self.cr.r, **C.RANKER):
            order = [self.cr.r.diseases[i] for i in self.cr.order(bare, ex)]
            order_g = [self.cr.r.diseases[i] for i in self.cr.order(c, ex)] if c.genes else order
        pos = lambda o: next((i for i, d in enumerate(o, 1) if d in c.truth), math.nan) if c.truth else math.nan
        only = [d for d in order if d in self.cps]
        share = on.cps_share(self.r, p.probs)
        panel = on.panel(self.r, order)
        tum = set(on.tumour_findings(self.r, c))
        rest = replace(bare, findings=[f for f in bare.findings if self.r.ont.resolve(f.hpo_id) not in tum])
        share_rest = on.cps_share(self.r, self.r.score(rest, ex).probs) if rest.present else 0.0
        mask = np.array([d in self.cps for d in self.r.diseases])
        first_cps = next((i for i, d in enumerate(order, 1) if d in self.cps), len(order))
        truth_genes = set().union(*(on.genes(self.r, d) for d in c.truth)) if c.truth else set()
        fr = lambda o, keep=None: on.family_rank(self.r, o, c.truth, keep) if c.truth else math.nan
        return {"ranker": p.rank_of(c.truth) if c.truth else math.nan,
                "ranker, by family": fr([self.r.diseases[i] for i in p.order]), "combined, by family": fr(order),
                "among syndromes, by family": fr(order, self.cps),
                "ranker + gene": pg.rank_of(c.truth) if c.truth else math.nan,
                "combined": pos(order), "combined + gene": pos(order_g), "among syndromes": pos(only),
                "cps_share": share, "flag": share >= on.FLAG, "panel_size": len(panel),
                "panel_hit": bool(set(panel) & truth_genes) if truth_genes else math.nan,
                "evaluable": any(self.r.db.annotations(t, ex) for t in c.truth if t in self.r.db.names) if c.truth else math.nan,
                "n_present": len(c.present), "genes": ";".join(c.genes), "share_nontumour": share_rest,
                "n_tumour": len(tum), "top_cps_prob": float(p.probs[mask].max()), "first_cps_rank": first_cps,
                "age": c.meta.get("age") if isinstance(c.meta.get("age"), (int, float)) else math.nan}


BY_FAMILY = ("ranker, by family", "combined, by family", "among syndromes, by family")
MARKER_METHODS = ("combined", "combined + markers", "among syndromes", "among syndromes + markers", "combined, by family",
                  "combined + markers, by family", "among syndromes, by family", "among syndromes + markers, by family")


def rank_rows(df, groups, methods=("ranker", "combined", "among syndromes", "ranker + gene", "combined + gene")):
    rows = []
    for m in methods:
        rows.append([m, pct(ci(hit(df[m], 1), groups)), pct(ci(hit(df[m], 10), groups)), pct(ci(rr(df[m]), groups))])
    return table(["method", "Top-1", "Top-10", "MRR"], rows)


def cmd_tp53(a):
    e = Engine()
    people = cs.load_tp53(a.csv)
    tp53 = sorted(d for d, g in e.r.db.disease_genes.items() if "TP53" in g)
    rows = []
    for i, x in enumerate(people):
        c = x["case"]
        wide = e.score(replace(c, truth=tp53), hb.leak(c))
        rows.append({"case": c.case_id, "family": x["family"], "proband": x["proband"], "class": x["class"],
                     "n_tumours": len(x["tumours"]), "first_age": c.meta.get("age"),
                     "tumours": "; ".join(f"{t['type'] or t['site']} ({t['age']})" for t in x["tumours"]),
                     "chompret": x["chompret"], "relatives_with_tumour": x["relatives_with_tumour"],
                     **e.score(c, hb.leak(c)), **{f"{m}, any TP53 disease": wide[m] for m in ("ranker", "combined", "combined + gene")}})
        if i % 200 == 0:
            print(f"[tp53] {i}/{len(people)}", flush=True)
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "tp53_cases.csv", index=False)
    parts = [f"# TP53 database: germline carriers with a tumour ({time.strftime('%Y-%m-%d')})",
             f"{len(df)} carriers in {df.family.nunique()} families (confirmed or obligatory carriers with at least one "
             "tumour). Findings: their tumours only, mapped to HPO. Truth: Li-Fraumeni syndrome (OMIM:151623). The "
             "families' papers are removed from the knowledge base. Intervals: bootstrap over families. 'Any TP53 "
             f"disease' counts a hit on any of the {len(tp53)} OMIM diseases linked to TP53, several of which are LFS "
             "tumours listed separately (pediatric adrenocortical carcinoma, choroid plexus papilloma, glioma "
             "susceptibility 1), but also multi-gene cancer entries such as breast cancer, so it overstates hits. 'By "
             "family' groups catalogue entries into syndrome families, with only Li-Fraumeni syndrome and those three "
             "entries as Li-Fraumeni. Every carrier here has only tumour findings, so the referral flag is shown for "
             "completeness; its specificity has to come from tumour patients without a predisposition syndrome."]
    subsets = [("all carriers", df), ("probands", df[df.proband]), ("one tumour", df[df.n_tumours == 1]),
               ("two or more tumours", df[df.n_tumours >= 2]), ("first tumour before 18", df[df.first_age < 18])]
    for name, s in subsets:
        if len(s):
            g = list(s.family)
            parts.append(f"## {name} ({len(s)} carriers, {s.family.nunique()} families)\n\n" + rank_rows(s, g) + "\n\n"
                         + rank_rows(s, g, tuple(f"{m}, any TP53 disease" for m in ("ranker", "combined", "combined + gene")))
                         + "\n\n" + rank_rows(s, g, BY_FAMILY)
                         + "\n\n" + table(
                ["referral", "share flagged"],
                [["phenotype flag (CPS share ≥ %.1f%%)" % (100 * on.FLAG), pct(ci(s.flag.astype(float), g))],
                 ["Chompret criteria (tumours, ages, relatives)", pct(ci(s.chompret.astype(float), g))],
                 ["either", pct(ci((s.flag | s.chompret).astype(float), g))],
                 ["TP53 among suggested genes", pct(ci(s.panel_hit.astype(float), g))]]))
    (OUT / "tp53.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


def cmd_filter(a):
    e_r = er.kb("2,0.5")
    DATA.mkdir(parents=True, exist_ok=True)
    recs = cs.pmc_patients(a.path) if a.source == "pmc" else cs.multicare(a.path)
    store = {p for c in er.usable(e_r) for p in c.source_pmids} if a.source == "pmc" else set()
    pairs = []

    def tee(it):
        for rec in it:
            if rec.get("pmid") and f"PMID:{rec['pmid']}" in store:
                pairs.append(rec)
            yield rec
    out = DATA / f"{a.source}_{a.tag if a.fresh else 'selected'}.jsonl"
    if a.fresh and out.exists():
        raise SystemExit(f"{out} exists and may have been run; a new test set needs a new --tag (e.g. fresh2)")
    if a.fresh:
        used = {x.get("paper") or x["id"] for pat in ("*_selected.jsonl", "*_fresh*.jsonl") for f in DATA.glob(pat)
                for x in read_jsonl([f])}
        recs = (x for x in recs if (x.get("pmid") or x.get("pmcid") or x["id"]) not in used)
    kept = cs.select(tee(recs), e_r, a.per_label, a.negatives, seed=a.seed, min_words=a.min_words)
    out.write_text("".join(json.dumps(x) + "\n" for x in kept))
    print(f"[filter] {sum(bool(x['label']) for x in kept)} syndrome notes, {sum(not x['label'] for x in kept)} other tumour notes -> {out}")
    if pairs and not a.fresh:
        (DATA / "pmc_phenopacket_pairs.jsonl").write_text("".join(json.dumps(x) + "\n" for x in pairs))
        print(f"[filter] {len(pairs)} notes from Phenopacket Store papers -> {DATA / 'pmc_phenopacket_pairs.jsonl'}")


def read_jsonl(paths):
    for p in paths:
        for line in Path(p).read_text().splitlines():
            if line.strip():
                yield json.loads(line)


def cmd_notes(a):
    e = Engine()
    ext, rows = Extractor(e.r.ont), []
    papers = {}
    recs, truth, relabelled = [], cs.alias_truth(e.r), 0
    for x in read_jsonl(a.files):
        k = x.get("paper") or x["id"]
        if k in papers and papers[k] != x["source"]:
            continue
        if x["label"] and x.get("title") and cs.label(x, truth) != x["label"]:
            relabelled += 1                     # the current title rule no longer gives this label: left out
            continue
        papers[k] = x["source"]
        recs.append(x)
    tag, lock_note = "", ""
    if a.half != "all":
        recs = [x for x in recs if _half(x.get("paper") or x["id"]) == ("tune" if a.half == "dev" else "test")]
        tag = f"_{a.half}"
        if a.half == "test":
            lock_note = notes_test_lock()
    for i, x in enumerate(recs):
        c = cs.note_case(x, e.r.ont, ext, e.r.db.names)
        mk = family_ranks(e, c, hb.leak(c), {"use_markers": True}) if c.truth and c.meta.get("markers") else {}
        rows.append({"id": x["id"], "source": x["source"], "paper": x.get("paper"), "label": x["label"] or "",
                     "group": "syndrome" if x["label"] else "other tumour", **e.score(c, hb.leak(c)),
                     "markers": "; ".join(m["marker"] for m in c.meta.get("markers", [])),
                     "marker_context": "; ".join(f"{m['context']} ({m['p']:g})" for m in c.meta.get("markers", [])),
                     "marker_evidence": " | ".join(m["evidence"] for m in c.meta.get("markers", [])),
                     **{f"{k.split(',')[0]} + markers{k[len(k.split(',')[0]):]}": v for k, v in mk.items() if k != "ranker"}})
        if i % 100 == 0:
            print(f"[notes] {i}/{len(recs)}", flush=True)
    df = pd.DataFrame(rows)
    df["markers"] = df["markers"].fillna("")
    for m in MARKER_METHODS:
        if m.replace(" + markers", "") != m:
            df[m] = df[m].where(df[m].notna(), df[m.replace(" + markers", "")]) if m in df else df[m.replace(" + markers", "")]
    df["flag or marker"] = df.flag | (df.markers != "")
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"notes{tag}_cases.csv", index=False)
    pos, neg = df[df.group == "syndrome"], df[df.group == "other tumour"]
    parts = [f"# Case-report notes: cancer predisposition syndromes{' (' + a.half + ' half)' if tag else ''} "
             f"({time.strftime('%Y-%m-%d')})" + (f"\n\n{lock_note}" if lock_note else ""),
             f"Sources: {', '.join(sorted(df.source.unique()))}. {len(pos)} notes whose title names one syndrome "
             f"({pos.label.nunique()} syndromes), {len(neg)} tumour notes that name no syndrome or predisposition gene. "
             "Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into "
             "findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named "
             "syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. 'By family' ranks syndrome "
             "families (cancer_sets.ALIASES, plus pediatric adrenocortical carcinoma, choroid plexus papilloma and glioma "
             "susceptibility 1 as Li-Fraumeni) by their best entry. "
             "'+ markers' adds tumour results read from the unmasked text outside germline sentences (mismatch repair "
             "deficiency, SDHB, SMARCB1/INI1 or SMARCA4 loss, DICER1 hotspot), each weighted by the germline fraction "
             "for that tumour type in hoofbeats/tumour_markers.tsv (cited; not tuned here), and ignored for tumour types "
             "without a row. Other tumour notes were selected for naming no predisposition gene, "
             "so notes reporting e.g. 'loss of MLH1' are under-represented and marker specificity is optimistic. "
             "Intervals: bootstrap over syndromes for syndrome notes."
             + (f" {relabelled} syndrome notes whose title no longer names the syndrome under cancer_sets.title_label "
                "are left out." if relabelled else "")]
    for src in ["all", *sorted(df.source.unique())]:
        s = pos if src == "all" else pos[pos.source == src]
        n = neg if src == "all" else neg[neg.source == src]
        if not len(s):
            continue
        g = list(s.label)
        parts.append(f"## {src}: {len(s)} syndrome notes, {len(n)} other tumour notes\n\n" + rank_rows(s, g) + "\n\n"
                     + rank_rows(s, g, MARKER_METHODS) + "\n\n" + table(
            ["measure", "value"],
            [["flag sensitivity (syndrome notes)", pct(ci(s.flag.astype(float), g))],
             ["flag specificity (other tumour notes)", pct(ci((~n.flag).astype(float), list(n.id))) if len(n) else "–"],
             ["flag or tumour marker, sensitivity", pct(ci(s["flag or marker"].astype(float), g))],
             ["flag or tumour marker, specificity", pct(ci((~n["flag or marker"]).astype(float), list(n.id))) if len(n) else "–"],
             ["syndrome notes with a tumour marker read", f"{(s.markers != '').sum()}"],
             ["other tumour notes with a tumour marker read", f"{(n.markers != '').sum()}"],
             ["causal gene family among suggested genes", pct(ci(s.panel_hit.astype(float), g))],
             ["median findings read per note", f"{s.n_present.median():.0f}"]]))
    t10 = lambda v: np.mean(v <= 10)
    by = pos.groupby("label").agg(n=("id", "size"), top10=("combined", t10), among=("among syndromes", t10),
                                  fam=("among syndromes, by family", t10), mk=("among syndromes + markers, by family", t10),
                                  with_mk=("markers", lambda v: int((v != "").sum())), flag=("flag", "mean"),
                                  flag_mk=("flag or marker", "mean")).reset_index()
    parts.append("## By syndrome (Top-10)\n\n" + table(
        ["syndrome", "notes", "combined", "among syndromes", "among syndromes, by family", "+ tumour markers, by family",
         "notes with a marker", "flagged", "flagged or marker"],
        [[r.label, r.n, f"{100 * r.top10:.0f}", f"{100 * r.among:.0f}", f"{100 * r.fam:.0f}", f"{100 * r.mk:.0f}",
          r.with_mk, f"{100 * r.flag:.0f}", f"{100 * r.flag_mk:.0f}"] for r in by.itertuples()]))
    (OUT / f"notes{tag}.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


def cmd_pairs(a):
    e = Engine()
    ext, ont = Extractor(e.r.ont, rewrites=not a.no_rewrites), e.r.ont
    by_paper = defaultdict(list)
    for c in e.library:
        for p in c.source_pmids:
            by_paper[p].append(c)
    notes = defaultdict(list)
    for x in read_jsonl([a.file]):
        notes[f"PMID:{x['pmid']}"].append(x)
    rows = []
    for paper, xs in sorted(notes.items()):
        if len(xs) != 1 or len(by_paper.get(paper, [])) != 1:
            continue
        gold = by_paper[paper][0]
        x = {**xs[0], "truth": gold.truth}
        c = cs.note_case(x, ont, ext, e.r.db.names)
        got, want = set(c.present), set(gold.present)
        up = lambda t: ont.ancestors(t)
        related_p = sum(any(t in up(g) or g in up(t) for g in want) for t in got)
        related_r = sum(any(t in up(g) or g in up(t) for t in got) for g in want)
        ex = hb.leak(gold)
        rows.append({"paper": paper, "disease": gold.truth[0], "gold_terms": len(want), "read_terms": len(got),
                     "exact_p": len(got & want) / len(got) if got else math.nan, "exact_r": len(got & want) / len(want),
                     "related_p": related_p / len(got) if got else math.nan, "related_r": related_r / len(want),
                     "rank_gold": e.r.score(replace(gold, genes=[]), ex).rank_of(gold.truth),
                     "rank_text": e.r.score(replace(c, genes=[]), ex).rank_of(gold.truth)})
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "_no_rewrites" if a.no_rewrites else ""
    df.to_csv(OUT / f"pairs{tag}_cases.csv", index=False)
    g = list(df.disease)
    parts = [f"# Text reading vs curated phenopackets ({time.strftime('%Y-%m-%d')})",
             f"{len(df)} PMC-Patients notes from papers with exactly one note and one Phenopacket Store patient "
             f"({df.disease.nunique()} diseases). Gold: the phenopacket's present terms. Rules reader, no LLM"
             f"{', rewording rules off' if a.no_rewrites else ''}. 'Related' "
             "counts an ancestor or descendant of a gold term. Diagnosis names in the note are masked only for "
             "cancer predisposition syndromes, so read the ranks as an upper bound for other diseases.",
             table(["measure", "value"], [
                 ["terms per note: gold / read", f"{df.gold_terms.median():.0f} / {df.read_terms.median():.0f}"],
                 ["precision, exact / related", f"{pct(ci(df.exact_p.fillna(0), g))} / {pct(ci(df.related_p.fillna(0), g))}"],
                 ["recall, exact / related", f"{pct(ci(df.exact_r, g))} / {pct(ci(df.related_r, g))}"],
                 ["ranker Top-10 from gold terms", pct(ci(hit(df.rank_gold, 10), g))],
                 ["ranker Top-10 from the note", pct(ci(hit(df.rank_text, 10), g))],
                 ["ranker MRR from gold terms / from the note", f"{pct(ci(rr(df.rank_gold), g))} / {pct(ci(rr(df.rank_text), g))}"]])]
    (OUT / f"pairs{tag}.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


FAMILY_GRID = [{"family_weight": w, "family_late": l} for w in (0.25, 0.5, 1.0, 2.0, 4.0, 8.0) for l in (0.5, 1.0)]

def family_ranks(e, c, ex, settings) -> dict:
    bare = replace(c, genes=[])
    with using(e.r, **settings), using(e.cr.r, **C.RANKER, **settings):
        p = e.r.score(bare, ex)
        order = [e.cr.r.diseases[i] for i in e.cr.order(bare, ex)]
    pos = lambda o: next((i for i, d in enumerate(o, 1) if d in c.truth), math.nan)
    fr = lambda o, keep=None: on.family_rank(e.r, o, c.truth, keep)
    return {"ranker": p.rank_of(c.truth), "combined": pos(order), "among syndromes": pos([d for d in order if d in e.cps]),
            "combined, by family": fr(order), "among syndromes, by family": fr(order, e.cps)}


def _top10(df, m):
    return float(hit(df[m], 10).mean()), float(rr(df[m]).mean())


def cmd_family(a):
    e = Engine()
    people = cs.load_tp53(a.csv)
    for x in people:
        x["half"] = _half(x["family"])
    model_path, guard = OUT / "family_model.json", OUT / "family_test_started.json"
    off = {"use_family": False}
    if a.step == "tune":
        if guard.exists():
            raise SystemExit("the test families have been used; the family settings are frozen")
        tune = [x for x in people if x["half"] == "tune"]
        res = {}
        for k, st in enumerate([off] + [dict(g, use_family=True) for g in FAMILY_GRID]):
            df = pd.DataFrame([family_ranks(e, x["case"], hb.leak(x["case"]), st) for x in tune])
            res[k] = (st, _top10(df, "combined"), _top10(df, "ranker"))
            print(f"[family] {st}: combined Top-10 {res[k][1][0]:.1%}, MRR {res[k][1][1]:.3f}; "
                  f"ranker Top-10 {res[k][2][0]:.1%}", flush=True)
        best = max((v for k, v in res.items() if k > 0), key=lambda v: v[1])
        if best[0]["family_weight"] in (FAMILY_GRID[0]["family_weight"], FAMILY_GRID[-1]["family_weight"]):
            print("[family] note: the chosen weight is at the edge of the grid")
        out = {"time": time.strftime("%Y-%m-%d %H:%M"), "settings": best[0], "tune_families": len({x["family"] for x in tune}),
               "tune_carriers": len(tune), "tune_combined_top10": best[1][0], "tune_combined_top10_without": res[0][1][0],
               "grid": [{"settings": v[0], "combined_top10": v[1][0], "combined_mrr": v[1][1], "ranker_top10": v[2][0]}
                        for v in res.values()],
               "rule": "family_weight and family_late chosen on the tune families (md5 parity of the family id) by "
                       "combined Top-10, then MRR; run once on the test families"}
        model_path.write_text(json.dumps(out, indent=1))
        print(json.dumps({k: v for k, v in out.items() if k != "grid"}, indent=1))
        return
    mdl = json.loads(model_path.read_text())
    if not guard.exists():
        guard.write_text(json.dumps({"time": time.strftime("%Y-%m-%d %H:%M"), "model": mdl}, indent=1))
    test = [x for x in people if x["half"] == "test"]
    rows = []
    for i, x in enumerate(test):
        c, ex = x["case"], hb.leak(x["case"])
        base, fam = family_ranks(e, c, ex, off), family_ranks(e, c, ex, mdl["settings"])
        bare = replace(c, genes=[])
        with using(e.cr.r, **C.RANKER):
            order = [e.cr.r.diseases[i] for i in e.cr.order(bare, ex)]
        ref = on.referral(e.r, bare, order, ex)
        rules = on.family_rules(e.r, bare, x["relatives"], tumours=x["tumours"])
        names = {y["rule"] for y in rules}
        rows.append({"case": c.case_id, "family": x["family"], "proband": x["proband"],
                     "relatives_with_tumour": x["relatives_with_tumour"],
                     "relatives_known_degree": sum(r["degree"] is not None for r in x["relatives"]),
                     **{m: base[m] for m in base}, **{f"{m} + family": fam[m] for m in fam},
                     "level": ref["level"], "refer": ref["refer"], "chompret": "Chompret (Li-Fraumeni)" in names,
                     "rules": "; ".join(sorted(names)), "any_rule": bool(rules)})
        if i % 200 == 0:
            print(f"[family] {i}/{len(test)}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "family_cases.csv", index=False)
    methods = ("ranker", "ranker + family", "combined", "combined + family", "among syndromes", "among syndromes + family")
    parts = [f"# Family history on the TP53 database ({time.strftime('%Y-%m-%d')})",
             f"Settings {mdl['settings']} were chosen on {mdl['tune_carriers']} carriers in {mdl['tune_families']} tune "
             f"families and run once on the {len(df)} carriers in {df.family.nunique()} test families (split by md5 "
             "parity of the family id). Findings: the carrier's tumours; with family, also each relative's tumours, "
             "weighted by degree of relationship (degrees are to the proband, so a non-proband's relatives other than "
             "the proband count as unknown degree). Truth: Li-Fraumeni syndrome (OMIM:151623); the families' papers "
             "are removed from the knowledge base. Intervals: bootstrap over families. Referral rules are "
             "approximations without pedigree structure (no generations, no sides, no male breast cancer). All "
             "carriers have Li-Fraumeni, so only sensitivity is measured here."]
    for name, sub in (("all test carriers", df), ("probands", df[df.proband]),
                      ("with a relative with a tumour", df[df.relatives_with_tumour > 0])):
        if not len(sub):
            continue
        g = list(sub.family)
        diff = lambda m: pct(ci(hit(sub[f"{m} + family"], 10) - hit(sub[m], 10), g), True)
        parts.append(f"## {name} ({len(sub)} carriers, {sub.family.nunique()} families)\n\n" + rank_rows(sub, g, methods)
                     + "\n\n" + table(["Top-10 change with family", "difference"],
                                       [[m, diff(m)] for m in ("ranker", "combined", "among syndromes")])
                     + "\n\n" + table(["referral", "sensitivity"], [
                         ["referral model alone (germline review suggested or higher)", pct(ci(sub.refer.astype(float), g))],
                         ["Chompret criteria", pct(ci(sub.chompret.astype(float), g))],
                         ["any family rule (Chompret, Amsterdam II-style, NCCN-style)", pct(ci(sub.any_rule.astype(float), g))],
                         ["referral model or any family rule (the site's level)", pct(ci((sub.refer | sub.any_rule).astype(float), g))]]))
    (OUT / "family.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


def _reader_hash() -> str:
    import hashlib
    from hoofbeats import markers
    files = [Path(markers.__file__), markers.TABLE]
    return hashlib.sha256(b"".join(f.read_bytes() for f in files)).hexdigest()[:12]


def notes_test_lock() -> str:
    lock = OUT / "notes_test_started.json"
    OUT.mkdir(parents=True, exist_ok=True)
    now, h = time.strftime("%Y-%m-%d %H:%M"), _reader_hash()
    if not lock.exists():
        lock.write_text(json.dumps({"first_run": now, "reader": h, "reruns": []}, indent=1))
        return f"First run on the test half (reader and table version {h})."
    x = json.loads(lock.read_text())
    x["reruns"].append({"time": now, "reader": h})
    lock.write_text(json.dumps(x, indent=1))
    if h == x["reader"]:
        return f"Re-run on the test half with the same reader and table as the first run ({x['first_run']}, version {h})."
    print("[notes] warning: the reader or the tumour-marker table changed since the first test run", flush=True)
    return (f"**Re-test:** the reader or tumour-marker table changed since the first test-half run ({x['first_run']}, "
            f"version {x['reader']}; now {h}). Report this as a re-test, not a held-out result.")


def _half(paper) -> str:
    import hashlib
    return "tune" if int(hashlib.md5(str(paper).encode()).hexdigest(), 16) % 2 == 0 else "test"


FEATURES = ["share", "share_nontumour", "top_cps_prob", "first_cps_rank", "n_tumour", "n_present", "child", "age_known"]


def flag_features(df) -> np.ndarray:
    lg = lambda v: np.log(np.clip(v, 1e-6, 1 - 1e-6) / (1 - np.clip(v, 1e-6, 1 - 1e-6)))
    age = pd.to_numeric(df.get("age"), errors="coerce")
    return np.column_stack([lg(df.cps_share), lg(df.share_nontumour), lg(df.top_cps_prob), np.log1p(df.first_cps_rank),
                            df.n_tumour, np.log1p(df.n_present), (age < 18).astype(float), age.notna().astype(float)])


def _rates(y, flag):
    y, flag = np.asarray(y, bool), np.asarray(flag, bool)
    return float(flag[y].mean()), float((~flag[~y]).mean())


def _boot_papers(papers, f, n=2000, seed=0):
    papers = np.asarray(papers).astype(str)
    uniq, inv = np.unique(papers, return_inverse=True)
    rows = [np.flatnonzero(inv == i) for i in range(len(uniq))]
    rng, vals = np.random.default_rng(seed), []
    for _ in range(n):
        idx = np.concatenate([rows[i] for i in rng.integers(0, len(uniq), len(uniq))])
        vals.append(f(idx))
    return float(f(np.arange(len(papers)))), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def cmd_flag(a):
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import GroupKFold
    df = pd.read_csv(OUT / "notes_cases.csv")
    df["half"] = [_half(p) for p in df.paper]
    model_path, guard = OUT / "flag_model.json", OUT / "flag_test_started.json"
    y_all = (df.group == "syndrome").values
    if a.step == "tune":
        if guard.exists():
            raise SystemExit("the test half has been used; the flag model is frozen")
        t = df[df.half == "tune"].reset_index(drop=True)
        X, y, g = flag_features(t), (t.group == "syndrome").values, t.paper.astype(str).values
        mu, sd = X.mean(0), X.std(0) + 1e-9
        cv = np.zeros(len(t))
        for tr, te in GroupKFold(5).split(X, y, g):
            m = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000).fit((X[tr] - mu) / sd, y[tr])
            cv[te] = m.predict_proba((X[te] - mu) / sd)[:, 1]
        grid = np.unique(cv)
        cut = float(max(grid, key=lambda c: sum(_rates(y, cv >= c))))
        pos, neg = np.sort(cv[y]), np.sort(cv[~y])
        low, high = float(pos[int(math.floor(0.1 * len(pos)))]), float(neg[int(math.ceil(0.9 * len(neg))) - 1]) + 1e-12
        m = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000).fit((X - mu) / sd, y)
        auc = lambda s: float(((s[y][:, None] > s[~y][None]).mean() + 0.5 * (s[y][:, None] == s[~y][None]).mean()))
        out = {"time": time.strftime("%Y-%m-%d %H:%M"), "features": FEATURES, "mean": mu.tolist(), "sd": sd.tolist(),
               "coef": m.coef_[0].tolist(), "intercept": float(m.intercept_[0]), "flag": cut, "low": low, "high": high,
               "tune_cv_auc": auc(cv), "tune_share_auc": auc(t.cps_share.values),
               "rule": "logistic model on the features, fitted on the tune half; flag at the best sensitivity + "
                       "specificity of its 5-fold cross-validated scores (grouped by paper); bands at 90% sensitivity "
                       "and 90% specificity. Adopt if the flag's balanced accuracy on test beats the current "
                       f"{on.FLAG} share threshold with a paper-bootstrap interval above 0."}
        model_path.write_text(json.dumps(out, indent=1))
        print(json.dumps({k: v for k, v in out.items() if k not in ("mean", "sd")}, indent=1))
        for name, s_, c_ in (("current 1.4% share", t.cps_share.values, on.FLAG), ("model flag (cv)", cv, cut),
                             ("model possible (cv)", cv, low), ("model likely (cv)", cv, high)):
            se, sp = _rates(y, s_ >= c_)
            print(f"  tune {name:22s}: sensitivity {se:.1%}, specificity {sp:.1%}")
        return
    mdl = json.loads(model_path.read_text())
    if not guard.exists():
        guard.write_text(json.dumps({"time": time.strftime("%Y-%m-%d %H:%M"), "model": mdl}, indent=1))
    t = df[df.half == "test"].reset_index(drop=True)
    y = (t.group == "syndrome").values
    z = ((flag_features(t) - np.array(mdl["mean"])) / np.array(mdl["sd"])) @ np.array(mdl["coef"]) + mdl["intercept"]
    score = 1 / (1 + np.exp(-z))
    cur = t.cps_share.values >= on.FLAG
    rows, js = [], {}
    for name, flag in (("current flag (share ≥ 1.4%)", cur), ("model: possible (low band)", score >= mdl["low"]),
                       ("model: flag", score >= mdl["flag"]), ("model: likely (high band)", score >= mdl["high"])):
        se = _boot_papers(t.paper, lambda i: _rates(y[i], flag[i])[0])
        sp = _boot_papers(t.paper, lambda i: _rates(y[i], flag[i])[1])
        js[name] = {"sensitivity": se, "specificity": sp}
        rows.append([name, pct(se), pct(sp)])
    new = score >= mdl["flag"]
    gain = _boot_papers(t.paper, lambda i: (sum(_rates(y[i], new[i])) - sum(_rates(y[i], cur[i]))) / 2)
    auc = lambda s: float(((s[y][:, None] > s[~y][None]).mean() + 0.5 * (s[y][:, None] == s[~y][None]).mean()))
    adopt = gain[1] > 0
    js.update(balanced_accuracy_gain=gain, auc_model=auc(score), auc_share=auc(t.cps_share.values), adopted=adopt)
    parts = [f"# Referral flag for notes ({time.strftime('%Y-%m-%d')})",
             f"Notes from `notes_cases.csv`, split by paper (md5 parity). The model and its thresholds were fixed on the "
             f"tune half ({int((df.half == 'tune').sum())} notes) and run once on the test half ({len(t)} notes: "
             f"{int(y.sum())} syndrome, {int((~y).sum())} other tumour). Features: {', '.join(FEATURES)}. Rule: "
             f"{mdl['rule']} Intervals: bootstrap over papers.",
             table(["referral rule", "sensitivity", "specificity"], rows),
             f"AUC on test: model {auc(score):.2f}, syndrome share alone {auc(t.cps_share.values):.2f}. Balanced "
             f"accuracy, model flag − current flag: {pct(gain, True)}. **{'Adopted' if adopt else 'Not adopted'}.**"]
    (OUT / "flag.md").write_text("\n\n".join(parts) + "\n")
    (OUT / "flag.json").write_text(json.dumps(js, indent=1))
    print("\n\n".join(parts))


def titles(pmids, path=OUT / "titles.csv") -> dict[str, str]:
    # PubMed titles of the notes' papers, cached in results/cancer_sets/titles.csv (public metadata)
    import urllib.request
    have = dict(pd.read_csv(path, dtype=str).fillna("").values) if path.exists() else {}
    want = {str(p) for p in pmids}
    need = sorted(want - set(have))
    for _ in range(5):                                   # a batch can come back short; ask again for the rest
        for i in range(0, len(need), 100):
            url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="
                   + ",".join(need[i:i + 100]))
            res = json.load(urllib.request.urlopen(url, timeout=60)).get("result", {})
            have.update({k: v["title"] for k, v in res.items() if k != "uids" and v.get("title")})
            time.sleep(0.4)
        need = sorted(want - set(have))
        if not need:
            break
    pd.DataFrame(sorted(have.items()), columns=["pmid", "title"]).to_csv(path, index=False)
    if need:
        raise SystemExit(f"no PubMed title for {len(need)} papers, e.g. {need[:5]}; run again")
    return have


def cmd_relabel(a):
    # the saved note results under cancer_sets.title_label: notes whose title no longer names a syndrome are left out.
    # Nothing is ranked again; masking and reading are unchanged (they need the note text).
    r = er.kb("2,0.5")
    truth = cs.alias_truth(r)
    parts = [f"# Case-report notes relabelled from their titles ({time.strftime('%Y-%m-%d')})",
             "A gene name in a tumour paper's title usually describes the tumour, so syndrome labels that rest on a gene "
             "name alone (DICER1, BAP1, SMARCB1/SMARCA4, fumarate hydratase, SDHx, CDKN2A) now also need the title to say "
             "the change is inherited (germline, syndrome, hereditary, familial, predisposition, family, carrier ...), and "
             "a title that calls the change somatic, wild-type, sporadic or negative names no syndrome. Rule: "
             "`hoofbeats/cancer_sets.py`, `title_label`. Titles from PubMed (`titles.csv`). The ranks are the saved ones; "
             "notes the rule no longer labels are left out. Top-10 is the share of notes with the named syndrome in the "
             "top ten (combined ranking; 'among syndromes, by family' as in notes.md)."]
    for half in ("dev", "test"):
        df = pd.read_csv(OUT / f"notes_{half}_cases.csv")
        t = titles(df.paper.astype(int))
        df["new"] = [cs.title_label(t.get(str(int(p)), ""), truth) if g == "syndrome" else None
                     for p, g in zip(df.paper, df.group)]
        syn = df[df.group == "syndrome"]
        kept, moved = syn[syn.new == syn.label], syn[syn.new.notna() & (syn.new != syn.label)]
        rows = []
        for lab, s in syn.groupby("label"):
            k = s[s.new == lab]
            top = lambda x, col: f"{100 * (x[col] <= 10).mean():.0f}" if len(x) else "–"
            rows.append([lab, len(s), len(k), top(s, "combined"), top(k, "combined"),
                         top(s, "among syndromes, by family"), top(k, "among syndromes, by family")])
        rows.sort(key=lambda x: x[1] - x[2], reverse=True)
        g_all, g_k = list(syn.label), list(kept.label)
        parts.append(f"## {half}: {len(syn)} syndrome notes, {len(kept)} keep their label, "
                     f"{len(syn) - len(kept) - len(moved)} name no syndrome, {len(moved)} name another\n\n"
                     + table(["notes", "combined Top-10", "among syndromes by family Top-10", "flagged"],
                             [["as saved", pct(ci(hit(syn.combined, 10), g_all)),
                               pct(ci(hit(syn["among syndromes, by family"], 10), g_all)), pct(ci(syn.flag.astype(float), g_all))],
                              ["relabelled", pct(ci(hit(kept.combined, 10), g_k)),
                               pct(ci(hit(kept["among syndromes, by family"], 10), g_k)), pct(ci(kept.flag.astype(float), g_k))]])
                     + "\n\n" + table(["syndrome", "notes", "kept", "combined Top-10", "kept: combined Top-10",
                                        "among, by family", "kept: among, by family"], rows))
        dropped = syn[syn.new != syn.label][["label", "paper"]].assign(title=lambda x: [t.get(str(int(p)), "") for p in x.paper])
        dropped.assign(half=half).to_csv(OUT / f"relabel_{half}_dropped.csv", index=False)
    (OUT / "relabel.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


def main():
    p = argparse.ArgumentParser(description="TP53 database, PMC-Patients and MultiCaRe evaluations")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("tp53")
    s.add_argument("csv")
    s = sub.add_parser("filter")
    s.add_argument("source", choices=["pmc", "multicare"])
    s.add_argument("path")
    s.add_argument("--per-label", type=int, default=60)
    s.add_argument("--negatives", type=int, default=600)
    s.add_argument("--min-words", type=int, default=60)
    s.add_argument("--fresh", action="store_true",
                   help="leave out every paper in data/cancer_sets/*_selected.jsonl and *_fresh*.jsonl and write "
                        "<source>_<tag>.jsonl (a new test set)")
    s.add_argument("--seed", type=int, default=7)
    s.add_argument("--tag", default="fresh",
                   help="with --fresh: write <source>_<tag>.jsonl, leaving out the papers of every earlier fresh set too")
    s = sub.add_parser("notes")
    s.add_argument("files", nargs="+")
    s.add_argument("--half", choices=["all", "dev", "test"], default="all",
                   help="dev: papers in the tuning half, for changing the reader or the table; test: the other half")
    s = sub.add_parser("pairs")
    s.add_argument("file", nargs="?", default=str(DATA / "pmc_phenopacket_pairs.jsonl"))
    s.add_argument("--no-rewrites", action="store_true", help="turn off the reader's rewording rules")
    s = sub.add_parser("flag")
    s.add_argument("step", choices=["tune", "test"])
    s = sub.add_parser("family")
    s.add_argument("step", choices=["tune", "test"])
    s.add_argument("csv")
    sub.add_parser("relabel")
    a = p.parse_args()
    {"tp53": cmd_tp53, "filter": cmd_filter, "notes": cmd_notes, "pairs": cmd_pairs, "flag": cmd_flag, "family": cmd_family,
     "relabel": cmd_relabel}[a.cmd](a)


if __name__ == "__main__":
    main()
