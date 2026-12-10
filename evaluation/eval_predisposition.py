# hoofbeats/predisposition.py on the case-report notes and the NCI TP53 database
#   python evaluation/eval_predisposition.py notes                  dev half of data/cancer_sets -> results/oncology/predisposition_dev.md
#   python evaluation/eval_predisposition.py notes --half fresh     the *_fresh.jsonl papers, once (a rerun needs --again)
#   python evaluation/eval_predisposition.py tp53 <csv>             test families -> results/oncology/predisposition_tp53_test.md
#   python evaluation/eval_predisposition.py cues <half>            adds the cue column to a run made before cues were recorded
import _paths  # noqa: F401  (repository root on sys.path)
import argparse
import json
import math
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

import hoofbeats.__main__ as hb
from eval_cancer_sets import Engine, _half, read_jsonl
from hoofbeats import cancer_sets as cs
from hoofbeats import oncology as on
from hoofbeats import predisposition as pr
from hoofbeats.data import Extractor
from hoofbeats.evaluate import table, using
from hoofbeats.similar import CombinedRanker as C

OUT, DATA = Path("results/oncology"), Path("data/cancer_sets")
FILES = {"dev": ("pmc_selected.jsonl", "multicare_selected.jsonl")}
FRESH = ("fresh", "fresh2", "fresh3")


def files(half):
    return FILES.get(half) or (f"pmc_{half}.jsonl", f"multicare_{half}.jsonl")
FOCUS = ("Li-Fraumeni", "Lynch", "HBOC")
LYNCH_LABELS = ("Lynch", "Muir-Torre", "CMMRD")
SETTINGS = (("without the evidence", {"tumour_age": 0.0, "pedigree": 0.0}), ("tumour and age only", {"pedigree": 0.0}),
            ("pedigree only", {"tumour_age": 0.0}), ("both (current weights)", {}))


def records(half):
    # dev: the tuning half of the selected notes (the test half was read once in eval_cancer_sets); fresh: every note
    seen = {}
    for f in files(half):
        if not (DATA / f).exists():
            continue
        for x in read_jsonl([DATA / f]):
            k = x.get("paper") or x["id"]
            if seen.setdefault(k, x["source"]) == x["source"] and (half in FRESH or _half(k) == "tune"):
                yield x


def ranked(e, c, ex, rel, weights=None):
    bare, keep = replace(c, genes=[]), dict(pr.WEIGHTS)
    pr.WEIGHTS.update(weights or {})
    try:
        with using(e.cr.r, **C.RANKER):
            return pr.ranked(e.cr, bare, ex, rel)
    finally:
        pr.WEIGHTS.clear()
        pr.WEIGHTS.update(keep)


def assess(e, c, ex, rel) -> dict:
    fr = lambda o: on.family_rank(e.r, o, c.truth, e.cps) if c.truth else math.nan
    base, ev = ranked(e, c, ex, rel, SETTINGS[0][1]), ranked(e, c, ex, rel)
    ref = on.check(e.r, replace(c, genes=[]), ev, ex, 10, rel or None, c.meta.get("markers") or [])["referral"]
    pm, y = ref.get("premm5"), ref.get("expected_yield")
    return {"family_rank": fr(base), "family_rank_evidence": fr(ev), "share": ref["share"],
            "share_flag": ref["share"] >= on.FLAG, "model": ref["in_scope"] and ref["score"] >= on.REFERRAL["suggested"],
            "family_rules": bool(ref["family_rules"]), "markers": bool(ref["markers"]), "tumour_rules": bool(ref["tumour_rules"]),
            "patient_rules": bool(ref["patient_rules"]),
            "criteria": bool(ref["family_rules"] or ref["markers"] or ref["tumour_rules"] or ref["patient_rules"]),
            "refer": ref["refer"], "tier": ref["tier"], "level": ref["level"], "yield": y["yield"] if y else math.nan,
            "premm5": pm["probability"] if pm and pm["lynch_cancer"] else math.nan,
            "rules": "; ".join(w["rule"] for w in ref["patient_rules"])}


def auc(pos, neg) -> float:
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if not len(pos) or not len(neg):
        return math.nan
    return float((pos[:, None] > neg[None]).mean() + 0.5 * (pos[:, None] == neg[None]).mean())


def lock(half, again):
    guard = OUT / f"predisposition_{half}_started.json"
    if guard.exists() and not again:
        raise SystemExit(f"the {half} set was already run ({guard}); it is a one-time test. --again reruns it and records the rerun")
    runs = json.loads(guard.read_text())["runs"] if guard.exists() else []
    guard.write_text(json.dumps({"runs": runs + [{"time": time.strftime("%Y-%m-%d %H:%M"), "weights": dict(pr.WEIGHTS)}]}, indent=1))
    return len(runs)


def notes(a):
    OUT.mkdir(parents=True, exist_ok=True)
    if a.half in FRESH:
        if not any((DATA / f).exists() for f in files(a.half)):
            raise SystemExit(f"no *_{a.half}.jsonl in data/cancer_sets: run evaluation/eval_cancer_sets.py filter <source> <path> "
                             f"--fresh --tag {a.half}")
        reruns = lock(a.half, a.again)
    e = Engine()
    ext, truth, rows = Extractor(e.r.ont), cs.alias_truth(e.r), []
    for i, x in enumerate(records(a.half)):
        if a.limit and i >= a.limit:
            break
        if x["label"] and cs.label(x, truth) != x["label"]:
            continue
        c = cs.note_case(x, e.r.ont, ext, e.r.db.names)
        rows.append({"id": x["id"], "paper": x.get("paper") or x["id"], "label": x["label"] or "",
                     "group": "syndrome" if x["label"] else "other tumour",
                     **assess(e, c, hb.leak(c), pr.relatives(c)), "cues": "; ".join(c.meta.get("cues", []))})
        if i % 100 == 0:
            print(f"[predisposition] {i}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / f"predisposition_{a.half}_cases.csv", index=False)
    report(df, a.half, reruns if a.half in FRESH else 0, len(on.grouped(e.r, sorted(e.cps), e.cps)))


DIAGNOSTIC_RULES = ("NF1:", "Tuberous sclerosis:", "NF2-related", "Birt-Hogg-Dube:", "HLRCC:", "Gorlin:", "Carney complex:",
                    "Ataxia-telangiectasia:", "Dyskeratosis congenita:", "Hereditary diffuse gastric cancer:", "Juvenile polyposis:")


def boot(values, groups, n=2000, seed=0):
    # 95% interval of a mean, resampling whole groups (syndromes or papers)
    g = pd.Series(np.asarray(values, float)).groupby(np.asarray(groups))
    sums, counts = g.sum().values, g.count().values
    idx = np.random.default_rng(seed).integers(0, len(sums), (n, len(sums)))
    return np.percentile(sums[idx].sum(1) / counts[idx].sum(1), [2.5, 97.5])


def ablation(df) -> list[list[str]]:
    # referral signals added one at a time: published tumour and family rules first, then the whole-patient criteria,
    # then tier 2 (the referral model)
    tf = lambda col: df[col].astype(str).str.lower().eq("true")
    d = df.assign(paper=df.get("paper", df.id), **{c: tf(c) for c in ("tumour_rules", "markers", "family_rules", "patient_rules",
                                                                     "refer", "share_flag")})
    names = d.rules.fillna("").astype(str)
    has = lambda pick: names.map(lambda v: any(pick(x) for x in v.split("; ") if x))
    premm5, diag = has(lambda x: x.startswith("PREMM5")), has(lambda x: x.startswith(DIAGNOSTIC_RULES))
    other = d.patient_rules & ~names.map(lambda v: all(x.startswith(("PREMM5",) + DIAGNOSTIC_RULES) for x in v.split("; ") if x))
    steps, m = [], d.tumour_rules
    steps.append(("tumour testing guidelines (tumour type and age alone; Revised Bethesda)", m.copy()))
    m = m | d.markers
    steps.append(("+ tumour results (MMR deficiency, SDHB, SMARCB1/SMARCA4 loss, DICER1)", m.copy()))
    m = m | d.family_rules
    steps.append(("+ family history criteria = published guideline rules", m.copy()))
    m = m | other
    steps.append(("+ several primaries, tumour pairs, polyp counts, childhood checklist", m.copy()))
    m = m | diag
    steps.append(("+ syndrome diagnostic criteria", m.copy()))
    m = m | premm5
    steps.append(("+ PREMM5 = tier 1", m.copy()))
    steps.append(("+ tier 2: 85% or more of the probability on syndromes", d.refer))
    steps.append(("reference: probability share on syndromes >= 1.4%", d.share_flag))
    syn, oth = d.group == "syndrome", d.group != "syndrome"
    rows = []
    for name, m in steps:
        s, o = d[syn].assign(m=m[syn]), d[oth].assign(m=m[oth])
        a, b = boot(s.m, s.label), boot(~o.m, o.paper)
        rows.append([name, f"{100 * s.m.mean():.1f} ({100 * a[0]:.1f} to {100 * a[1]:.1f})",
                     f"{100 * s.groupby('label').m.mean().mean():.1f}",
                     f"{100 * (1 - o.m.mean()):.1f} ({100 * b[0]:.1f} to {100 * b[1]:.1f})"])
    return rows


def ablation_section(df) -> list[str]:
    return ["## Referral, one signal at a time",
            "Cumulative. Sensitivity on syndrome notes (95% bootstrap over syndromes), its mean over syndromes (each "
            "syndrome counted once), and specificity on other tumour notes (95% bootstrap over papers).",
            table(["signals", "sensitivity % (95% CI)", "mean over syndromes %", "specificity % (95% CI)"], ablation(df))]


def cue_section(pos, neg) -> list[str]:
    # syndrome notes that say no more than the masked note shows: no leftover abbreviation, inheritance wording or test result
    if "cues" not in pos:
        return []
    has = lambda d: d.cues.fillna("").astype(str).str.len() > 0
    pct = lambda v: f"{100 * np.mean(v):.1f}" if len(v) else "-"
    rows = [[name, len(d), pct(d.criteria.astype(bool)), pct(d.refer.astype(bool)), pct(d.family_rank_evidence <= 1),
             pct(d.family_rank_evidence <= 3)]
            for name, d in (("no cue (closest to an undiagnosed patient)", pos[~has(pos)]), ("a cue", pos[has(pos)]), ("all", pos))]
    return ["## Syndrome notes that already reveal the diagnosis",
            f"A cue is a syndrome abbreviation or eponym, inheritance wording or a genetic test result in the note "
            f"(hoofbeats/cancer_sets.cues). {pct(has(pos))}% of syndrome notes and {pct(has(neg))}% of other tumour notes "
            "have one. The reader takes no findings from these words, but notes with a cue describe a known diagnosis, "
            "usually more fully, so the no-cue row is the better estimate for an undiagnosed patient.",
            table(["syndrome notes", "notes", "any criterion %", "referred %", "family Top-1 %", "family Top-3 %"], rows)]


def report(df, half, reruns=0, families=None):
    pos, neg = df[df.group == "syndrome"], df[df.group == "other tumour"]
    a = argparse.Namespace(half=half)
    pct = lambda v: f"{100 * np.mean(v):.1f}" if len(v) else "-"
    hit = lambda s, col, k: pct(s[col] <= k)
    sens_spec = lambda col: [pct(pos[col]), pct(~neg[col].astype(bool))]
    focus = pos[pos.label.isin(FOCUS)]
    parts = [f"# Cancer predisposition module on case-report notes ({a.half}, {time.strftime('%Y-%m-%d')})",
             (f"Fresh set, run {'once' if not reruns else f'again ({reruns} earlier run(s)): report it as a re-test'}. "
              if a.half in FRESH else "")
             + f"{len(pos)} syndrome notes, {len(neg)} other tumour notes; names masked, rules reader, each note's paper "
               "removed from the knowledge base. Ranks are syndrome families among the 304 syndromes (combined ranking)"
             + (f", which form {families} families, not all 8,465 diseases: a random order would put the right family in "
                f"the top 10 for {100 * 10 / families:.1f}% of notes." if families else "."),
             table(["", "family Top-1 / Top-3 / Top-10 %"], [
                 ["without the tumour-age and pedigree evidence", " / ".join(hit(pos, "family_rank", k) for k in (1, 3, 10))],
                 ["with the evidence", " / ".join(hit(pos, "family_rank_evidence", k) for k in (1, 3, 10))],
                 [f"{', '.join(FOCUS)} notes ({len(focus)}): without", " / ".join(hit(focus, "family_rank", k) for k in (1, 3, 10))],
                 [f"{', '.join(FOCUS)} notes: with", " / ".join(hit(focus, "family_rank_evidence", k) for k in (1, 3, 10))]]),
             "## Referral: syndrome notes referred (sensitivity) and other tumour notes not referred (specificity)",
             table(["signal", "sensitivity %", "specificity %"], [
                 ["probability share on syndromes >= 1.4%", *sens_spec("share_flag")],
                 ["referral model (germline review suggested or higher)", *sens_spec("model")],
                 ["family history criteria (from the note)", *sens_spec("family_rules")],
                 ["tumour result", *sens_spec("markers")],
                 ["tumour testing guidelines", *sens_spec("tumour_rules")],
                 ["whole-patient criteria (incl. PREMM5)", *sens_spec("patient_rules")],
                 ["tier 1: any criterion (refer)", *sens_spec("criteria")],
                 ["tiers 1 and 2: a criterion, or 85% or more of the probability on syndromes", *sens_spec("refer")],
                 ["expected yield >= 20%", pct(pos["yield"] >= 0.2), pct(~(neg["yield"] >= 0.2))]]),
             "Other tumour notes name no syndrome or predisposition gene, but some of those patients may carry one, so "
             "specificity is a lower bound.",
             table(["score", "AUC"], [
                 ["probability share on syndromes", f"{auc(pos.share, neg.share):.2f}"],
                 ["expected testing yield", f"{auc(pos['yield'].fillna(0), neg['yield'].fillna(0)):.2f}"],
                 [f"PREMM5 ({', '.join(LYNCH_LABELS)} notes against other tumour notes)",
                  f"{auc(pos[pos.label.isin(LYNCH_LABELS)].premm5.fillna(0), neg.premm5.fillna(0)):.2f}"]]),
             *ablation_section(df), *cue_section(pos, neg)]
    by = pos.groupby("label").agg(n=("id", "size"), top3=("family_rank", lambda v: np.mean(v <= 3)),
                                  top3_ev=("family_rank_evidence", lambda v: np.mean(v <= 3)),
                                  whole=("patient_rules", "mean"), refer=("refer", "mean")).reset_index().sort_values("n", ascending=False)
    parts.append("## By syndrome\n\n" + table(
        ["syndrome", "notes", "family Top-3 %, without", "with evidence", "whole-patient criteria %", "referred %"],
        [[x.label, x.n, f"{100 * x.top3:.0f}", f"{100 * x.top3_ev:.0f}", f"{100 * x.whole:.0f}", f"{100 * x.refer:.0f}"]
         for x in by.itertuples()]))
    (OUT / f"predisposition_{a.half}.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


def tp53(a):
    OUT.mkdir(parents=True, exist_ok=True)
    e, rows = Engine(), []
    people = [x for x in cs.load_tp53(a.csv) if _half(x["family"]) == ("tune" if a.half == "dev" else "test")]
    for i, x in enumerate(people):
        c = x["case"]
        ex, rel = hb.leak(c), pr.with_side(x["relatives"])
        ranks = {name: on.family_rank(e.r, ranked(e, c, ex, rel, w), c.truth, e.cps) for name, w in SETTINGS}
        ref = on.check(e.r, replace(c, genes=[]), ranked(e, c, ex, rel), ex, 10, rel or None)["referral"]
        y = ref.get("expected_yield")
        rows.append({"case": c.case_id, "family": x["family"], "proband": x["proband"], "n_tumours": len(x["tumours"]),
                     "first_age": c.meta.get("age"), "relatives_with_tumour": x["relatives_with_tumour"], **ranks,
                     "chompret": x["chompret"], "patient_rules": bool(ref["patient_rules"]), "refer": ref["refer"],
                     "yield": y["yield"] if y else math.nan})
        if i % 200 == 0:
            print(f"[tp53] {i}/{len(people)}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / f"predisposition_tp53_{a.half}_cases.csv", index=False)
    hit = lambda s, col: " / ".join(f"{100 * np.mean(s[col] <= k):.1f}" for k in (1, 3, 10))
    subsets = [("all carriers", df), ("probands", df[df.proband]), ("one tumour", df[df.n_tumours == 1]),
               ("two or more tumours", df[df.n_tumours >= 2]), ("first tumour before 18", df[df.first_age < 18]),
               ("with relatives' cancers", df[df.relatives_with_tumour > 0])]
    parts = [f"# NCI TP53 database carriers, {a.half} families ({time.strftime('%Y-%m-%d')})",
             "Every carrier with a tumour, from their tumours, ages and relatives' cancers. Li-Fraumeni counts as found when "
             "its syndrome family is ranked first / in the top 3 / top 10 among the 304 syndromes (combined ranking). The "
             "tumour-age and pedigree weights were tuned on case-report notes, not on this database.",
             table(["carriers", "n"] + [f"{name}: Top-1 / 3 / 10 %" for name, _ in SETTINGS],
                   [[name, len(s)] + [hit(s, k) for k, _ in SETTINGS] for name, s in subsets if len(s)]),
             "## Referral\n\n" + table(
                 ["carriers", "n", "Chompret met %", "whole-patient criteria %", "referred %", "median expected yield %",
                  "yield >= 20% %"],
                 [[name, len(s), f"{100 * s.chompret.mean():.1f}", f"{100 * s.patient_rules.mean():.1f}",
                   f"{100 * s.refer.mean():.1f}", f"{100 * s['yield'].median():.0f}", f"{100 * (s['yield'] >= 0.2).mean():.1f}"]
                  for name, s in subsets if len(s)])]
    (OUT / f"predisposition_tp53_{a.half}.md").write_text("\n\n".join(parts) + "\n")
    print("\n\n".join(parts))


def add_cues(a):
    # an earlier run's csv gets the cue column from the unmasked notes; nothing is scored again
    path = OUT / f"predisposition_{a.half}_cases.csv"
    df = pd.read_csv(path)
    text = {x["id"]: x["text"] for x in records(a.half)}
    df["cues"] = ["; ".join(cs.cues(text[i])) if i in text else "" for i in df.id]
    df.to_csv(path, index=False)
    report(df, a.half)


def main():
    p = argparse.ArgumentParser(description="the cancer predisposition module on notes and TP53 carriers")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("notes")
    s.add_argument("--half", choices=["dev", *FRESH], default="dev")
    s.add_argument("--again", action="store_true", help="rerun the fresh set (recorded in the lock file)")
    s.add_argument("--limit", type=int)
    s = sub.add_parser("tp53")
    s.add_argument("csv")
    s.add_argument("--half", choices=["dev", "test"], default="test")
    s = sub.add_parser("cues")
    s.add_argument("half", choices=["dev", *FRESH])
    a = p.parse_args()
    {"notes": notes, "tp53": tp53, "cues": add_cues}[a.cmd](a)


if __name__ == "__main__":
    main()
