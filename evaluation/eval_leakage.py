"""Stricter leakage check: the ranker and the combined ranking when the case's own patients are also taken out of the
frequencies that other papers share (PART5.md, "Stricter leakage check").

    python evaluation/eval_leakage.py dev      # results/leakage/dev.md, dev.csv
    python evaluation/eval_leakage.py test     # results/leakage/test.md, test.csv

Rule      The leakage rule (hoofbeats.__main__.leak) drops an annotation only when the case's own paper is its only
          source. An annotation that another paper also supports is kept, and its n/m frequency may still count the
          case's patients. Here, for every disease the case's paper supports, that paper's Phenopacket Store patients
          are subtracted from each shared n/m frequency before scoring: n minus those with the finding, m minus those
          with it recorded present or absent.
            recounted    the plain n/m that is left
            with prior   each knowledge base's series prior applied to it, (n + a x mu) / (m + a)
          Rows the paper alone supports are dropped, as under the current rule. A shared row whose frequency is not
          n/m is dropped, and so is one where no other patient has the finding. A shared row for which the paper has
          no patient with the finding recorded is kept as it is.
Methods   paper ranker      the ranker as in the paper's tables (relevance 1, every present term)
          paper combined    the paper ranker + 64 x profile + 48 x patient (evaluation/eval_similar.py's final settings)
          control           the paper ranker + 6 if the disease has a library patient + 32 x profile (strongest control)
          website ranker    the ranker with load_kb's settings
          website combined  CombinedRanker (similar.py), as on the website
          Similar patients come from data/kb/patient_library.json.gz; the case's own paper is never used. Genes are not
          used.
Cases     The frozen split of `hoofbeats evaluate`, all cases. Nothing is chosen here, so both splits can be rerun.
          Intervals are 95% bootstrap intervals that resample diseases; differences are paired per case.
"""
import _paths  # noqa: F401  (repository root on sys.path)
import csv
import re
import sys
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import hoofbeats.__main__ as hb
from hoofbeats import model as _model
from hoofbeats.data import load_phenopackets
from hoofbeats.evaluate import ci, frozen_split, hit, pct, using
from hoofbeats.model import Status

KB, PP, SPLIT, OUT = Path("data/kb"), Path("data/phenopacket-store"), Path("configs/eval_split_v1.json"), Path("results/leakage")
RULES = {"current": "current rule", "recounted": "recounted", "prior": "with prior"}
METHODS = ("paper ranker", "paper combined", "control", "website ranker", "website combined")
PAPER_RANKER = {"relevance": 1.0, "most_specific": False}
PAPER_WEIGHTS, CONTROL = (64.0, 48.0), (6.0, 32.0)       # (beta, lambda) and (library bonus, beta)


def recount(annos, nm, mine, exclude, prior=None) -> list:
    # a disease's annotations with the excluded papers' patients taken out of shared n/m frequencies.
    # nm: each annotation's (n, m), or None if its frequency is not n/m; mine: (present, absent) term sets of the
    # excluded papers' patients with this disease; prior: (a, mu), or None for the plain n/m
    out = []
    for an, counts in zip(annos, nm):
        if not an.refs & exclude:
            out.append(an)
            continue
        if an.refs <= exclude or counts is None:
            continue
        has = sum(an.hpo_id in p for p, _ in mine)
        seen = has + sum(an.hpo_id in q and an.hpo_id not in p for p, q in mine)
        n, m = counts[0] - has, counts[1] - seen
        if seen == 0:
            out.append(an)
        elif n >= 1 and m >= n:
            out.append(replace(an, freq=n / m if prior is None else (n + prior[0] * prior[1]) / (m + prior[0])))
    return out


def nm_counts(r) -> dict:
    # each disease's (n, m) per annotation, in the order of r.db.annos (same row filter as AnnotationDB)
    rows = [x for x in (KB / "phenotype.hpoa").read_text(encoding="utf-8").splitlines(True) if x[0] != "#"]
    out = defaultdict(list)
    for x in csv.DictReader(rows, delimiter="\t"):
        t = r.ont.resolve(x["hpo_id"])
        if x["database_id"].startswith("OMIM:") and x["aspect"] == "P" and t:
            m = re.fullmatch(r"(\d+)/(\d+)", x["frequency"].strip())
            out[x["database_id"]].append((t, tuple(map(int, m.groups())) if m else None))
    for d, v in r.db.annos.items():
        if [a.hpo_id for a in v] != [t for t, _ in out[d]]:
            raise SystemExit(f"phenotype.hpoa rows and the knowledge base disagree for {d}")
    return {d: [c for _, c in v] for d, v in out.items()}


@contextmanager
def annotations(db, kept: dict):
    # the recounted annotations for these diseases, the usual rule for every other one
    orig = db.annotations
    db.annotations = lambda d, exclude=frozenset(): kept[d] if d in kept else orig(d, exclude)
    try:
        yield
    finally:
        del db.annotations


def rank(s, gold) -> int:
    return int((s[~gold] >= s[gold].max()).sum()) + 1          # ties count against the true disease


def run(split: str) -> pd.DataFrame:
    from hoofbeats.similar import CombinedRanker as C, load_library
    args = dict(kb=str(KB), common="none", prior_weight=1.0, absent_weight=0.5, absent_min_freq=0.8,
                use_onset=False, use_sex=False)
    r = hb.load_kb(SimpleNamespace(**args))
    rc = hb.load_kb(SimpleNamespace(**args, series_prior=C.SERIES))
    _model.SERIES_PRIOR = (2.0, 0.5)
    cr = C(rc, load_library(KB / "patient_library.json.gz"))
    priors = {id(r.db): (2.0, 0.5), id(rc.db): tuple(float(x) for x in C.SERIES.split(","))}
    nm = nm_counts(r)
    patients = defaultdict(list)                   # disease -> (papers, present, absent) of each published patient
    for c in load_phenopackets(str(PP)):
        for d in c.truth:
            patients[d].append((frozenset(c.source_pmids), set(r._terms(c, Status.PRESENT)), set(r._terms(c, Status.ABSENT))))
    everything = hb.pick_cases(r, str(PP), 0, seed=13)
    side = frozen_split(SPLIT, everything, 0.3, False)
    cases = [replace(c, genes=[]) for c in everything if side[c.case_id] == split]
    print(f"[leakage] {split}: {len(cases)} cases", flush=True)
    rows = []
    for k, c in enumerate(cases):
        ex, gold = hb.leak(c), np.array([d in c.truth for d in r.diseases])
        hit_diseases = {d for p in ex for d in r.db.ref_index.get(p, ())}
        mine = {d: [(p, a) for refs, p, a in patients[d] if refs & ex] for d in hit_diseases}
        patient, member = cr.library.disease_scores(c)
        row = {"case": c.case_id, "truth": c.truth[0], "evaluable": hb.evaluable(r, c)}
        for rule in RULES:
            def ctx(db):
                if rule == "current":
                    return using(db)
                prior = priors[id(db)] if rule == "prior" else None
                return annotations(db, {d: recount(db.annos.get(d, []), nm.get(d, []), mine[d], ex, prior)
                                        for d in hit_diseases})
            with ctx(r.db):
                with using(r, **PAPER_RANKER):
                    paper = r.score(c, ex).log_scores
                site = r.score(c, ex).log_scores
            with ctx(rc.db):
                base, profile = cr.base(c, ex), cr.profiles.scores(c, ex)
            row |= {f"{rule}|paper ranker": rank(paper, gold),
                    f"{rule}|paper combined": rank(paper + PAPER_WEIGHTS[0] * profile + PAPER_WEIGHTS[1] * patient, gold),
                    f"{rule}|control": rank(paper + CONTROL[0] * member + CONTROL[1] * profile, gold),
                    f"{rule}|website ranker": rank(site, gold),
                    f"{rule}|website combined": rank(base + C.BETA * profile + C.LAMBDA * patient, gold)}
        rows.append(row)
        if k % 250 == 0:
            print(f"[leakage] {k} / {len(cases)}", flush=True)
    return pd.DataFrame(rows)


def report(split: str, df: pd.DataFrame) -> str:
    G = df.truth
    col = lambda rule, m: df[f"{rule}|{m}"].tolist()
    lines = [f"# Stricter leakage check ({split} split, {len(df)} cases)", "", "Rules and methods: top of `evaluation/eval_leakage.py`.",
             "", "| Top-1, % | " + " | ".join(RULES.values()) + " |", "|---|" + "---|" * len(RULES)]
    for m in METHODS:
        lines.append(f"| {m} | " + " | ".join(pct(ci(hit(col(rule, m), 1), G)) for rule in RULES) + " |")
    lines += ["", "| Top-10, % / MRR | " + " | ".join(RULES.values()) + " |", "|---|" + "---|" * len(RULES)]
    for m in METHODS:
        lines.append(f"| {m} | " + " | ".join(f"{hit(col(rule, m), 10).mean() * 100:.1f} / "
                                              f"{np.mean([1 / x for x in col(rule, m)]) * 100:.1f}" for rule in RULES) + " |")
    lines += ["", "Differences in Top-1, points:", "", "| | " + " | ".join(RULES.values()) + " |", "|---|" + "---|" * len(RULES)]
    for a, b in (("paper combined", "paper ranker"), ("paper combined", "control"), ("website combined", "website ranker")):
        lines.append(f"| {a} − {b} | " + " | ".join(pct(ci(hit(col(rule, a), 1) - hit(col(rule, b), 1), G), True)
                                                     for rule in RULES) + " |")
    lines += ["", "Change from the current rule, Top-1 points:", "", "| | recounted | with prior |", "|---|---|---|"]
    for m in METHODS:
        lines.append(f"| {m} | " + " | ".join(pct(ci(hit(col(rule, m), 1) - hit(col("current", m), 1), G), True)
                                              for rule in ("recounted", "prior")) + " |")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("dev", "test"):
        raise SystemExit("usage: python evaluation/eval_leakage.py dev|test")
    split = sys.argv[1]
    df = run(split)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"{split}.csv", index=False)
    (OUT / f"{split}.md").write_text(report(split, df), encoding="utf-8")
    print(report(split, df))
