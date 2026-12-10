# Every quoted number of the cancer predisposition results, read from the saved results; nothing is scored again.
#   python evaluation/eval_numbers.py [--readme README.md]
# -> results/oncology/numbers.md (each number with its file), numbers.json, numbers.tex (LaTeX macros \hb<Key>),
#    and with --readme the <!-- numbers:NAME --> ... <!-- /numbers --> tables of that file
import _paths  # noqa: F401  (repository root on sys.path)
import argparse
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

from eval_predisposition import FRESH, auc, boot
from hoofbeats.evaluate import table

RES = Path("results/oncology")
HALVES = ("dev", *FRESH)
DIGITS = ["Zero", "One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine"]
TARGETS = ("Li-Fraumeni", "Lynch", "HBOC")


def cap(half: str) -> str:
    # "fresh2" -> "FreshTwo": keys are also LaTeX macro names, so letters only
    h = re.sub(r"\d", lambda m: DIGITS[int(m.group())], half)
    return h[0].upper() + h[1:]


def _f(v, d=1):
    return "–" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:.{d}f}"


def _bool(s):
    return s.astype(str).str.lower().eq("true")


class Numbers:
    def __init__(self):
        self.rows: dict[str, dict] = {}

    def add(self, key, value, what, source):
        self.rows[key] = {"value": value, "what": what, "source": str(source)}

    def __getitem__(self, key):
        return self.rows[key]["value"]

    def get(self, key, default="–"):
        return self.rows[key]["value"] if key in self.rows else default


def ci(values, groups):
    v = np.asarray(values, float)
    if not len(v):
        return "–", "–"
    lo, hi = boot(v, np.asarray(groups))
    return _f(100 * v.mean()), f"{100 * lo:.1f} to {100 * hi:.1f}"


def phenopacket(N: Numbers):
    src = RES / "results.json"
    if not src.exists():
        return
    js = json.loads(src.read_text())
    for split in ("dev", "held"):
        S = split.capitalize()
        for tier, k in (("tier 1", "TierOne"), ("tiers 1 and 2", "TierBoth")):
            x = js.get(f"{split} referral", {}).get(tier)
            for m, short in (("sensitivity", "Sens"), ("specificity", "Spec")) if x else ():
                v = x[m]
                N.add(f"pp{S}{k}{short}", _f(100 * v[0]), f"Phenopacket Store {split}: {tier} {m} %", src)
                N.add(f"pp{S}{k}{short}CI", f"{100 * v[1]:.1f} to {100 * v[2]:.1f}", "95% interval of the above", src)
        for grp, g in (("cps", "Cps"), ("cps + tumour", "CpsTumour"), ("other + tumour", "Other")):
            for meth, m in (("ranker", "Ranker"), ("combined", "Combined")):
                x = js.get(f"{split} {grp}", {}).get(meth)
                if x:
                    N.add(f"pp{S}{g}{m}TopOne", _f(100 * x["top1"][0]), f"Phenopacket Store {split}, {grp}: {meth} Top-1 %", src)
                    N.add(f"pp{S}{g}{m}TopTen", _f(100 * x["top10"][0]), f"Phenopacket Store {split}, {grp}: {meth} Top-10 %", src)
        b = js.get(f"{split} cps + tumour by disease")
        if b:
            (once_r, once_c), (wo_r, wo_c) = list(b["summary"].values())
            N.add(f"pp{S}CpsTumourOnceRanker", _f(once_r), f"Phenopacket {split}, CPS + tumour: ranker Top-1 %, each disease once", src)
            N.add(f"pp{S}CpsTumourOnceCombined", _f(once_c), "the same, combined", src)
            N.add(f"pp{S}CpsTumourLargestName", list(b["summary"])[1], f"Phenopacket {split}, CPS + tumour: largest disease", src)
            N.add(f"pp{S}CpsTumourWithoutLargestRanker", _f(wo_r), "ranker Top-1 % without the largest disease", src)
            N.add(f"pp{S}CpsTumourWithoutLargestCombined", _f(wo_c), "combined Top-1 % without the largest disease", src)
    c = js.get("control")
    if c:
        N.add("ppControlN", str(c["patients"]), "published patients without cancer (control)", src)
        N.add("ppControlReferred", str(c["referred"]), "of those, referred (tiers 1 and 2)", src)
        N.add("ppControlPct", _f(100 * c["referred"] / c["patients"]), "control referred %", src)


def notes(N: Numbers, half: str):
    src = RES / f"predisposition_{half}_cases.csv"
    if not src.exists():
        return
    d = pd.read_csv(src)
    for col in ("refer", "share_flag", "family_rules", "markers", "tumour_rules", "patient_rules", "criteria"):
        d[col] = _bool(d[col])
    d["paper"] = d.get("paper", d.id)
    syn, oth = d[d.group == "syndrome"], d[d.group != "syndrome"]
    H, what = cap(half), (lambda x: f"case-report notes, {half}: {x}")
    N.add(f"notes{H}Syndrome", str(len(syn)), what("syndrome notes"), src)
    N.add(f"notes{H}Other", str(len(oth)), what("other tumour notes"), src)
    for name, m in (("TierOne", d.criteria), ("TierBoth", d.refer), ("ShareFlag", d.share_flag)):
        v, c = ci(m[syn.index], syn.label)
        N.add(f"notes{H}{name}Sens", v, what(f"{name} sensitivity %"), src)
        N.add(f"notes{H}{name}SensCI", c, what(f"{name} sensitivity, 95% interval over syndromes"), src)
        v, c = ci(~m[oth.index], oth.paper)
        N.add(f"notes{H}{name}Spec", v, what(f"{name} specificity %"), src)
        N.add(f"notes{H}{name}SpecCI", c, what(f"{name} specificity, 95% interval over papers"), src)
    for name, col in (("FamilyRules", "family_rules"), ("Markers", "markers"), ("TumourRules", "tumour_rules"),
                      ("PatientRules", "patient_rules")):
        N.add(f"notes{H}{name}Sens", _f(100 * d.loc[syn.index, col].mean()), what(f"{col} alone: sensitivity %"), src)
        N.add(f"notes{H}{name}Spec", _f(100 * (~d.loc[oth.index, col]).mean()), what(f"{col} alone: specificity %"), src)
    pub = d.tumour_rules | d.markers | d.family_rules
    N.add(f"notes{H}PublishedSens", _f(100 * pub[syn.index].mean()), what("published guideline rules alone: sensitivity %"), src)
    N.add(f"notes{H}PublishedSpec", _f(100 * (~pub[oth.index]).mean()), what("published guideline rules alone: specificity %"), src)
    N.add(f"notes{H}AucShare", _f(auc(syn.share, oth.share), 2), what("AUC, probability share on syndromes"), src)
    N.add(f"notes{H}AucYield", _f(auc(syn["yield"].fillna(0), oth["yield"].fillna(0)), 2), what("AUC, expected yield"), src)
    lyn = syn[syn.label.isin(["Lynch", "Muir-Torre", "CMMRD"])]
    N.add(f"notes{H}AucPremm", _f(auc(lyn.premm5.fillna(0), oth.premm5.fillna(0)), 2), what("AUC, PREMM5 (Lynch-family notes)"), src)
    for k, col in (("Without", "family_rank"), ("With", "family_rank_evidence")):
        for t, tn in ((1, "One"), (3, "Three"), (10, "Ten")):
            N.add(f"notes{H}Fam{k}Top{tn}", _f(100 * (syn[col] <= t).mean()),
                  what(f"family Top-{t} %, {k.lower()} the tumour-age and pedigree evidence"), src)
        tgt = syn[syn.label.isin(TARGETS)]
        N.add(f"notes{H}Target{k}TopOne", _f(100 * (tgt[col] <= 1).mean()),
              what(f"Li-Fraumeni, Lynch and HBOC notes: family Top-1 %, {k.lower()} the evidence"), src)
    N.add(f"notes{H}TargetN", str(int(syn.label.isin(TARGETS).sum())), what("Li-Fraumeni, Lynch and HBOC notes"), src)
    if "cues" in d:
        cue = d.cues.fillna("").astype(str).str.len() > 0
        N.add(f"notes{H}CuePct", _f(100 * cue[syn.index].mean()), what("syndrome notes with a cue %"), src)
        for k, m in (("NoCue", ~cue), ("Cue", cue)):
            s = syn[m[syn.index]]
            N.add(f"notes{H}{k}N", str(len(s)), what(f"syndrome notes, {k}"), src)
            N.add(f"notes{H}{k}TierOneSens", ci(s.criteria, s.label)[0] if len(s) else "–", what(f"tier 1 sensitivity %, {k}"), src)
            N.add(f"notes{H}{k}TierBothSens", ci(s.refer, s.label)[0] if len(s) else "–", what(f"tiers 1 and 2 sensitivity %, {k}"), src)


def tp53(N: Numbers):
    src = RES / "predisposition_tp53_test_cases.csv"
    if not src.exists():
        return
    d = pd.read_csv(src)
    d["refer"], d["chompret"] = _bool(d.refer), _bool(d.chompret)
    N.add("tpN", str(len(d)), "TP53 test carriers", src)
    for col, w in (("without the evidence", "Without"), ("both (current weights)", "With")):
        for t, tn in ((1, "One"), (3, "Three"), (10, "Ten")):
            N.add(f"tp{w}Top{tn}", _f(100 * (d[col] <= t).mean()), f"TP53: Li-Fraumeni family Top-{t} %, {w.lower()} the evidence", src)
    N.add("tpReferred", _f(100 * d.refer.mean()), "TP53: referred %", src)
    N.add("tpChompret", _f(100 * d.chompret.mean()), "TP53: Chompret met %", src)


def llm(N: Numbers):
    for f in sorted((RES / "llm_referral").glob("notes_*_*.csv")):
        half = f.stem.split("_")[1]
        d = pd.read_csv(f)
        d = d[_bool(d.parsed)]
        sysf = RES / f"predisposition_{half}_cases.csv"
        if sysf.exists():
            d = d.merge(pd.read_csv(sysf)[["id"]].rename(columns={"id": "case"}), on="case")
        d["llm"], H = _bool(d.llm_refer), cap(half)
        for k, s in (("", d), ("NoCue", d[(d.group != "syndrome") | ~_bool(d.cue)])):
            syn, oth = s[s.group == "syndrome"], s[s.group != "syndrome"]
            N.add(f"llm{H}{k}Sens", ci(syn.llm, syn.label)[0], f"language model alone, {half} notes{' without a cue' if k else ''}: sensitivity %", f)
            N.add(f"llm{H}{k}Spec", ci(~oth.llm, oth.paper)[0], f"language model alone, {half} notes: specificity %", f)
        syn, oth = d[d.group == "syndrome"], d[d.group != "syndrome"]
        N.add(f"llm{H}Auc", _f(auc(syn.llm_probability.dropna(), oth.llm_probability.dropna()), 2), f"language model, {half}: AUC", f)


def yields(N: Numbers):
    src = RES / "yield_calibration.json"
    if not src.exists():
        return
    js = json.loads(src.read_text())
    sm = js["summary"]
    N.add("yieldGroups", str(sm["groups"]), "published cancer-type groups the expected yield is checked against", src)
    N.add("yieldSpearman", _f(sm["spearman_relative"], 2), "Spearman correlation, model against published relative yield", src)
    N.add("yieldFoldError", _f(sm["median_fold_error"], 2), "median fold error of the relative yield", src)


def collect() -> Numbers:
    N = Numbers()
    phenopacket(N)
    for h in HALVES:
        notes(N, h)
    tp53(N)
    llm(N)
    yields(N)
    return N


def tables(N: Numbers) -> dict[str, str]:
    g, H = N.get, cap
    halves = [h for h in HALVES if f"notes{H(h)}Syndrome" in N.rows]
    pair = lambda a, b: f"{a} / {b}"
    rows = [
        ["syndrome / other tumour notes"] + [pair(g(f"notes{H(h)}Syndrome"), g(f"notes{H(h)}Other")) for h in halves],
        ["tier 1 (refer): sensitivity / specificity %"] + [pair(g(f"notes{H(h)}TierOneSens"), g(f"notes{H(h)}TierOneSpec")) for h in halves],
        ["tiers 1 and 2: sensitivity / specificity %"] + [pair(g(f"notes{H(h)}TierBothSens"), g(f"notes{H(h)}TierBothSpec")) for h in halves],
        ["tier 1 sensitivity, notes without / with a cue %"] + [pair(g(f"notes{H(h)}NoCueTierOneSens"), g(f"notes{H(h)}CueTierOneSens")) for h in halves],
        ["published guideline rules alone: sensitivity / specificity %"] + [pair(g(f"notes{H(h)}PublishedSens"), g(f"notes{H(h)}PublishedSpec")) for h in halves],
        ["share >= 1.4% (earlier flag): sensitivity / specificity %"] + [pair(g(f"notes{H(h)}ShareFlagSens"), g(f"notes{H(h)}ShareFlagSpec")) for h in halves],
        ["AUC: share / expected yield / PREMM5"] + [" / ".join(g(f"notes{H(h)}Auc{k}") for k in ("Share", "Yield", "Premm")) for h in halves],
        ["family Top-1 / Top-3 %, without → with the evidence"] + [
            f"{g(f'notes{H(h)}FamWithoutTopOne')} → {g(f'notes{H(h)}FamWithTopOne')} / "
            f"{g(f'notes{H(h)}FamWithoutTopThree')} → {g(f'notes{H(h)}FamWithTopThree')}" for h in halves]]
    if any(f"llm{H(h)}Sens" in N.rows for h in halves):
        rows.append(["language model alone: sensitivity / specificity %"] + [pair(g(f"llm{H(h)}Sens"), g(f"llm{H(h)}Spec")) for h in halves])
    out = {"predisposition-notes": table([""] + halves, rows)}
    ci_ = lambda k: f"{g(k)}% ({g(k + 'CI')})"
    out["predisposition-heldout"] = table(["held-out Phenopacket Store patients", "value"], [
        ["tier 1: sensitivity, CPS patients", ci_("ppHeldTierOneSens")],
        ["tier 1: specificity, other tumour patients", ci_("ppHeldTierOneSpec")],
        ["tiers 1 and 2: sensitivity, CPS patients", ci_("ppHeldTierBothSens")],
        ["tiers 1 and 2: specificity, other tumour patients", ci_("ppHeldTierBothSpec")],
        ["published patients without cancer referred (control)", f"{g('ppControlPct')}% ({g('ppControlReferred')} of {g('ppControlN')})"]])
    return out


REGION = re.compile(r"(<!-- numbers:([\w-]+) -->\n)(?:(?:(?!<!-- numbers:).)*?\n)?(<!-- /numbers -->)", re.S)


def fill(path, T: dict[str, str]) -> int:
    # replace each <!-- numbers:NAME --> ... <!-- /numbers --> region with the generated table NAME
    p = Path(path)
    text = p.read_text()
    p.write_text(REGION.sub(lambda m: m.group(1) + T[m.group(2)] + "\n" + m.group(3) if m.group(2) in T else m.group(0), text))
    return sum(m.group(2) in T for m in REGION.finditer(text))


def write(readme=None) -> Numbers:
    N, T = collect(), None
    T = tables(N)
    RES.mkdir(parents=True, exist_ok=True)
    md = ["# Numbers", "Every quoted number of the cancer predisposition results, with the file it comes from "
          "(`python evaluation/eval_numbers.py`). Nothing is scored again.",
          table(["key", "value", "what", "source"], [[k, v["value"], v["what"], v["source"]] for k, v in N.rows.items()])]
    md += [f"## {k}\n\n{v}" for k, v in T.items()]
    (RES / "numbers.md").write_text("\n\n".join(md) + "\n")
    (RES / "numbers.json").write_text(json.dumps(N.rows, indent=1))
    tex = lambda v: str(v).replace("%", r"\%").replace("–", "--")
    (RES / "numbers.tex").write_text("% generated by python evaluation/eval_numbers.py from the results files; do not edit\n" + "".join(
        f"\\newcommand{{\\hb{k[0].upper() + k[1:]}}}{{{tex(v['value'])}}}\n" for k, v in N.rows.items()))
    if readme:
        print(f"filled {fill(readme, T)} regions in {readme}")
    print(f"{len(N.rows)} numbers -> {RES / 'numbers.md'}, numbers.json, numbers.tex")
    return N


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="every quoted number of the cancer predisposition results")
    ap.add_argument("--readme", help="also fill the <!-- numbers:NAME --> tables of this file")
    write(ap.parse_args().readme)
