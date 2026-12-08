"""Baseline scorecard for three parts of Hoofbeats: image context, next tests and follow-ups.

Run from the repository root (read-only; writes only to --out):

    python results/baseline_2026-12-07/baseline_parts.py --out results/baseline_<date>

Inputs
- next tests: a workup-eval output folder (default results/baseline_2026-12-07/workup_eval, made by
  `python -m hoofbeats --common none workup-eval --sample 300 --out <folder>`), and the test catalog in data/kb
- images: the saved per-case MedPix files in results/ (no vision model is run)
- follow-ups: a fixed set of written test results (followup_probes.json next to this script)

Re-run the same command after a change and compare the two scorecard.json files with --compare.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ONCOLOGY_TITLE = re.compile(r"oma\b|carcin|tumou?r|cancer|neoplas|metasta|leuk|lymphom|sarcom|blastom|malig|myeloma",
                            re.I)

# tests a cancer-predisposition work-up needs (name patterns matched against the catalog, case-insensitive)
ONCOLOGY_TESTS = {
    "mismatch repair IHC (MLH1/MSH2/MSH6/PMS2)": r"mismatch repair|MLH1|MSH2|MSH6|PMS2",
    "microsatellite instability (MSI)": r"microsatellite",
    "MLH1 promoter methylation / BRAF V600E (tumour)": r"promoter methylation|BRAF",
    "SDHB immunohistochemistry": r"SDHB",
    "INI1 (SMARCB1) / BRG1 (SMARCA4) immunohistochemistry": r"INI1|SMARCB1|BRG1|SMARCA4",
    "serum calcitonin": r"(?<!pro)calcitonin|calcium-phosphate regulating hormone",
    "plasma or urine metanephrines": r"metanephrine",
    "chromogranin A": r"chromogranin",
    "parathyroid hormone": r"parathyroid hormone|\bPTH\b|parathyroid physiology",
    "prolactin / IGF-1 (pituitary)": r"prolactin|IGF-1|insulin-like growth factor",
    "alpha-fetoprotein": r"alpha-fetoprotein",
    "beta-hCG": r"chorionic gonadotropin|hCG",
    "colonoscopy": r"colonoscopy",
    "upper GI endoscopy": r"upper gastrointestinal endoscopy|esophagogastroduodenoscopy|gastroscopy",
    "capsule endoscopy / small-bowel imaging": r"capsule|small bowel|enterography",
    "mammography": r"mammograph",
    "breast MRI": r"breast.*MRI|MRI.*breast",
    "whole-body MRI": r"whole[- ]body",
    "brain MRI": r"MRI of the (head|brain)",
    "abdominal / renal ultrasound": r"abdominal ultraso|renal ultraso",
    "thyroid ultrasound": r"thyroid ultraso",
    "full skin examination (dermatology)": r"skin exam|dermatolog",
    "dilated eye / retinal examination": r"retina|fundus|ophthalmolog",
    "germline multi-gene cancer panel": r"panel",
    "genetic counselling / genetics referral": r"genetic counsel|genetics",
}


def ranks(s):
    return pd.to_numeric(s, errors="coerce")


def topk(r, k):
    r = ranks(r)
    return float(np.mean((r <= k) & r.notna()))


def mrr(r):
    r = ranks(r)
    return float(np.mean(np.where(r.notna(), 1.0 / r, 0.0)))


def summary(r):
    r = ranks(r)
    return {"n": int(len(r)), "top1": topk(r, 1), "top3": topk(r, 3), "top10": topk(r, 10), "mrr": mrr(r),
            "median_rank": float(np.nanmedian(r.fillna(1e9)))}


# ---------------------------------------------------------------- images
def images(results: Path, out: Path) -> dict:
    res = {}
    runs = {"default scoring (a_none)": "ranking_fixes/qwen35_a_none",
            "all three scoring fixes (e_all)": "ranking_fixes/qwen35_e_all"}
    for label, folder in runs.items():
        f = next((results / folder).glob("medpix_context_*.csv"))
        d = pd.read_csv(f)
        w = d.pivot_table(index=["case", "title", "truth"], columns="condition", values="rank", aggfunc="first").reset_index()
        w["oncology_title"] = w.title.str.contains(ONCOLOGY_TITLE)
        ctx = d[d.condition == "context"].set_index("case")
        w["context_precision"] = w.case.map(ctx.context_precision)
        w["context_recall"] = w.case.map(ctx.context_recall)
        w.to_csv(out / f"images_medpix99_{folder.split('/')[-1]}_cases.csv", index=False)
        part = {}
        for name, sub in (("all 99", w), ("oncology-titled", w[w.oncology_title]), ("other", w[~w.oncology_title])):
            part[name] = {c: summary(sub[c]) for c in ("text", "context", "reference") if c in sub}
            part[name]["context_vs_text_up"] = int((ranks(sub.context) < ranks(sub.text)).sum())
            part[name]["context_vs_text_down"] = int((ranks(sub.context) > ranks(sub.text)).sum())
            part[name]["context_precision_mean"] = float(sub.context_precision.mean())
            part[name]["context_recall_mean"] = float(sub.context_recall.mean())
        res[label] = part
    d = pd.read_csv(results / "compare" / "medpix_context_ctx-qwen3.5-9b.csv")
    w = d.pivot_table(index=["case", "title"], columns="condition", values="rank", aggfunc="first").reset_index()
    w.to_csv(out / "images_medpix40_cases.csv", index=False)
    res["MedPix 40 shared cases"] = {c: summary(w[c]) for c in w.columns if c not in ("case", "title")}
    calib = set(pd.read_csv(results / "calib" / "medpix_qwen3.5-9b.csv").case)
    res["note"] = (f"calibration run results/calib ({len(calib)} cases) shares "
                   f"{len(calib & set(w.case))} cases with the 40-case set and "
                   f"{len(calib & set(pd.read_csv(next((results / 'ranking_fixes/qwen35_e_all').glob('medpix_context_*.csv'))).case))}"
                   " with the 99-case set")
    return res


# ---------------------------------------------------------------- next tests
def next_tests(workup_dir: Path, out: Path) -> dict:
    res = {}
    df = pd.read_csv(workup_dir / "workup_eval.csv")
    df.to_csv(out / "next_tests_workup_eval_cases.csv", index=False)
    rows = []
    for (pol, step), g in df.groupby(["policy", "step"]):
        rk = g["rank"] if "rank" in g else g.filter(like="rank").iloc[:, 0]
        row = {"policy": pol, "tests_done": int(step), "n": int(len(g)), "top1": topk(rk, 1), "top3": topk(rk, 3),
               "top10": topk(rk, 10), "mrr": mrr(rk)}
        if "p_truth" in g:
            row["mean_p_truth"] = float(g.p_truth.mean())
        if "burden" in g:
            row["mean_burden"] = float(g.burden.mean())
        prev = df[(df.policy == pol) & (df.step == step - 1)]
        if "revealed" in df and step > 0 and len(prev):     # row k-1 holds the k-th test and what it revealed
            row["test_showed_hidden_finding"] = float((prev.revealed.fillna(0) > 0).mean())
        rows.append(row)
    res["policies"] = rows
    gy = workup_dir / "workup_gene_yield.csv"
    if gy.exists():
        res["gene_yield"] = pd.read_csv(gy).to_dict("records")
    try:
        sys.path.insert(0, str(Path.cwd()))
        from hoofbeats.data import Ontology
        from hoofbeats.workup import TestCatalog
        cat = TestCatalog(Ontology(Path("data/kb/hp.obo")), Path("data/kb"))
        names = [t.name for t in cat.tests.values()]
        kinds = pd.Series([t.kind for t in cat.tests.values()]).value_counts().to_dict()
        cov = []
        for test, pat in ONCOLOGY_TESTS.items():
            hits = [n for n in names if re.search(pat, n, re.I)]
            cov.append({"oncology_test": test, "in_catalog": bool(hits), "matches": "; ".join(hits[:5])})
        pd.DataFrame(cov).to_csv(out / "next_tests_oncology_coverage.csv", index=False)
        res["catalog"] = {"tests": len(names), "by_kind": {k: int(v) for k, v in kinds.items()},
                          "oncology_tests_covered": sum(c["in_catalog"] for c in cov),
                          "oncology_tests_listed": len(cov),
                          "note": "name matching; check matches by hand (e.g. 'panel' or 'genetics' can match unrelated tests)"}
    except Exception as e:      # catalog needs data/kb
        res["catalog"] = {"error": str(e)}
    return res


# ---------------------------------------------------------------- follow-ups
def followups(out: Path) -> dict:
    sys.path.insert(0, str(Path.cwd()))
    from hoofbeats.followup import classification, interpret, result_kind
    probes = json.loads((HERE / "followup_probes.json").read_text())
    rows = []
    for p in probes["gene_results"]:
        t = {"test": p["gene"] + " gene testing", "result": p["result"], "genes": [p["gene"]], **p.get("extra", {})}
        _, genes, negative, rr = interpret(None, {}, None, None, [t])
        got = "add_causal" if genes else "negative" if negative else "no_effect"
        rows.append({"set": "gene", "result": p["result"], "extra": json.dumps(p.get("extra", {})),
                     "kind": result_kind(p["result"]), "classification": classification(t) or "",
                     "got": got, "expected": p["expected"], "correct": got == p["expected"],
                     "warning": rr[0]["warning"]})
    for p in probes["result_kind"]:
        got = result_kind(p["result"])
        rows.append({"set": "result_kind", "result": p["result"], "extra": "", "kind": got, "classification": "",
                     "got": got, "expected": p["expected"], "correct": got == p["expected"], "warning": ""})
    df = pd.DataFrame(rows)
    df.to_csv(out / "followup_probes_results.csv", index=False)
    res = {}
    for s, g in df.groupby("set"):
        res[s] = {"n": int(len(g)), "correct": int(g.correct.sum()), "accuracy": float(g.correct.mean()),
                  "wrong": g.loc[~g.correct, ["result", "got", "expected"]].to_dict("records")}
    res["note"] = probes["note"]
    return res


def compare(a: dict, b: dict, path="") -> list[str]:
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in a:
            if k in b:
                out += compare(a[k], b[k], f"{path}/{k}")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and a != b:
        out.append(f"{path}: {a:.4g} -> {b:.4g} ({b - a:+.4g})")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--results", default="results")
    ap.add_argument("--workup", default=str(HERE / "workup_eval"))
    ap.add_argument("--compare", help="an earlier scorecard.json to compare with")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    card = {"images": images(Path(a.results), out), "next_tests": next_tests(Path(a.workup), out),
            "followups": followups(out)}
    (out / "scorecard.json").write_text(json.dumps(card, indent=1))
    if a.compare:
        diff = compare(json.loads(Path(a.compare).read_text()), card)
        (out / "changes.txt").write_text("\n".join(diff) + "\n")
        print("\n".join(diff) or "no numeric changes")
    print(f"wrote {out / 'scorecard.json'}")


if __name__ == "__main__":
    main()
