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
        truth_genes = set().union(*(on.genes(self.r, d) for d in c.truth)) if c.truth else set()
        return {"ranker": p.rank_of(c.truth) if c.truth else math.nan,
                "ranker + gene": pg.rank_of(c.truth) if c.truth else math.nan,
                "combined": pos(order), "combined + gene": pos(order_g), "among syndromes": pos(only),
                "cps_share": share, "flag": share >= on.FLAG, "panel_size": len(panel),
                "panel_hit": bool(set(panel) & truth_genes) if truth_genes else math.nan,
                "evaluable": any(self.r.db.annotations(t, ex) for t in c.truth if t in self.r.db.names) if c.truth else math.nan,
                "n_present": len(c.present), "genes": ";".join(c.genes)}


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
             "susceptibility 1). Every carrier here has only tumour findings, so the referral flag is shown for "
             "completeness; its specificity has to come from tumour patients without a predisposition syndrome."]
    subsets = [("all carriers", df), ("probands", df[df.proband]), ("one tumour", df[df.n_tumours == 1]),
               ("two or more tumours", df[df.n_tumours >= 2]), ("first tumour before 18", df[df.first_age < 18])]
    for name, s in subsets:
        if len(s):
            g = list(s.family)
            parts.append(f"## {name} ({len(s)} carriers, {s.family.nunique()} families)\n\n" + rank_rows(s, g) + "\n\n"
                         + rank_rows(s, g, tuple(f"{m}, any TP53 disease" for m in ("ranker", "combined", "combined + gene")))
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
    kept = cs.select(tee(recs), e_r, a.per_label, a.negatives, min_words=a.min_words)
    out = DATA / f"{a.source}_selected.jsonl"
    out.write_text("".join(json.dumps(x) + "\n" for x in kept))
    print(f"[filter] {sum(bool(x['label']) for x in kept)} syndrome notes, {sum(not x['label'] for x in kept)} other tumour notes -> {out}")
    if pairs:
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
    recs = []
    for x in read_jsonl(a.files):
        k = x.get("paper") or x["id"]
        if k in papers and papers[k] != x["source"]:
            continue
        papers[k] = x["source"]
        recs.append(x)
    for i, x in enumerate(recs):
        c = cs.note_case(x, e.r.ont, ext, e.r.db.names)
        rows.append({"id": x["id"], "source": x["source"], "paper": x.get("paper"), "label": x["label"] or "",
                     "group": "syndrome" if x["label"] else "other tumour", **e.score(c, hb.leak(c))})
        if i % 100 == 0:
            print(f"[notes] {i}/{len(recs)}", flush=True)
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "notes_cases.csv", index=False)
    pos, neg = df[df.group == "syndrome"], df[df.group == "other tumour"]
    parts = [f"# Case-report notes: cancer predisposition syndromes ({time.strftime('%Y-%m-%d')})",
             f"Sources: {', '.join(sorted(df.source.unique()))}. {len(pos)} notes whose title names one syndrome "
             f"({pos.label.nunique()} syndromes), {len(neg)} tumour notes that name no syndrome or predisposition gene. "
             "Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into "
             "findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named "
             "syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. Intervals: bootstrap "
             "over syndromes for syndrome notes."]
    for src in ["all", *sorted(df.source.unique())]:
        s = pos if src == "all" else pos[pos.source == src]
        n = neg if src == "all" else neg[neg.source == src]
        if not len(s):
            continue
        g = list(s.label)
        parts.append(f"## {src}: {len(s)} syndrome notes, {len(n)} other tumour notes\n\n" + rank_rows(s, g) + "\n\n" + table(
            ["measure", "value"],
            [["flag sensitivity (syndrome notes)", pct(ci(s.flag.astype(float), g))],
             ["flag specificity (other tumour notes)", pct(ci((~n.flag).astype(float), list(n.id))) if len(n) else "–"],
             ["causal gene family among suggested genes", pct(ci(s.panel_hit.astype(float), g))],
             ["median findings read per note", f"{s.n_present.median():.0f}"]]))
    by = pos.groupby("label").agg(n=("id", "size"), top10=("combined", lambda v: np.mean(v <= 10)),
                                  among=("among syndromes", lambda v: np.mean(v <= 10)), flag=("flag", "mean")).reset_index()
    parts.append("## By syndrome (combined Top-10, Top-10 among syndromes, flag)\n\n" + table(
        ["syndrome", "notes", "Top-10", "Top-10 among syndromes", "flagged"],
        [[r.label, r.n, f"{100 * r.top10:.0f}", f"{100 * r.among:.0f}", f"{100 * r.flag:.0f}"] for r in by.itertuples()]))
    (OUT / "notes.md").write_text("\n\n".join(parts) + "\n")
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
    s = sub.add_parser("notes")
    s.add_argument("files", nargs="+")
    s = sub.add_parser("pairs")
    s.add_argument("file", nargs="?", default=str(DATA / "pmc_phenopacket_pairs.jsonl"))
    s.add_argument("--no-rewrites", action="store_true", help="turn off the reader's rewording rules")
    a = p.parse_args()
    {"tp53": cmd_tp53, "filter": cmd_filter, "notes": cmd_notes, "pairs": cmd_pairs}[a.cmd](a)


if __name__ == "__main__":
    main()
