"""Follow-up round trip on simulated patients: are written test results read back as they were meant?

For each evaluable Phenopacket Store case (the workup-eval split: the 300 after the 400 calibration cases):
1. half of the observed findings are known, the rest and all excluded findings hidden (workup.hide)
2. the workup's top 3 tests for the top disease are "done": a test that shows a hidden present finding comes back
   positive with those findings named in details; one that shows only hidden excluded findings comes back negative
   with them named; a test the record says nothing about is not reported
3. the results go through the follow-up as `followup` reads them: interpret() and merge(), then Stage 1 reads the
   merged case (rules + numbers, plus the LLM reader when --llm-endpoint is given)
4. compared with adding the same findings directly: findings read with the right status, read as the opposite, and
   the true disease's rank

--wording old writes a negative result the way followup.py did before 2026-12-08 ("Slit lamp: negative (ectopia
lentis)."); new is the current result_line ("Slit lamp: negative; no ectopia lentis.").

    python scripts/followup_roundtrip.py --out results/followup_roundtrip -- --common none
    python scripts/followup_roundtrip.py --out ... -- --common none --llm-endpoint http://127.0.0.1:8000/v1/chat/completions
Options after -- go to hoofbeats (knowledge base, Stage 1 reader).
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd

import hoofbeats.__main__ as hb
import hoofbeats.followup as F
from hoofbeats.data import Case, Extractor, Status
from hoofbeats.intake import parse_case
from hoofbeats.workup import hide, load_workupper, ranker_probs, reveal, workup_json


def old_result_line(t: dict) -> str:
    # followup.result_line before 2026-12-08: details in brackets whatever the result
    genes = ", ".join(t.get("genes") or [])
    extra = "; ".join(str(x) for x in (t.get("classification") and f"{t['classification']} variant"
                                        + (f" in {genes}" if genes else ""), t.get("details")) if x)
    return f"{t.get('test') or t.get('id') or 'Test'}: {t.get('result', '')}" + (f" ({extra})" if extra else "") + "."


def hb_args(argv):
    real, got = argparse.ArgumentParser.parse_args, {}

    def grab(self, args=None, ns=None):
        got["a"] = real(self, args, ns)
        raise SystemExit(0)
    argparse.ArgumentParser.parse_args = grab
    try:
        hb.main([*argv, "workup-eval"])
    except SystemExit:
        pass
    finally:
        argparse.ArgumentParser.parse_args = real
    return got["a"]


def simulate(r, wk, c, ex, calib, seed):
    cur, hidden = hide(c, seed)
    rk0 = r.score(cur, ex)
    w = wk.build(cur, rk0, ex, 5, 3, calib, phenotype_only=True)
    wj = workup_json(w)
    wj["diseases"] = {x.pop("id"): x for x in wj["diseases"]}        # as diagnose saves it (by disease id)
    before = {"top": [{"id": d, "name": r.db.names[d]} for d, *_ in rk0.top(10)], "tests": wj}
    dws = list(wj["diseases"].values())
    if not dws or not dws[0]["tests"]:
        return None
    results, direct = [], []
    for x in dws[0]["tests"][:3]:
        found, _ = reveal(wk, x["id"], hidden, [])
        for status, word in ((Status.PRESENT, "positive"), (Status.ABSENT, "negative")):
            fs = [f for f in found if f.status == status]
            if fs:
                results.append({"test": x["test"], "result": word, "details": ", ".join(r.ont.name(f.hpo_id) for f in fs)})
                direct += fs
                break
    return (cur, rk0, before, results, direct) if results else None


def main():
    argv = sys.argv[1:]
    own, rest = (argv[:argv.index("--")], argv[argv.index("--") + 1:]) if "--" in argv else (argv, [])
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", required=True)
    p.add_argument("--wording", default="both", choices=("old", "new", "both"))
    p.add_argument("--sample", type=int, default=300)
    p.add_argument("--calibration-cases", type=int, default=400)
    o = p.parse_args(own)
    a = hb_args(rest)
    r = hb.load_kb(a)
    reader, _ = hb.stage1_reader(a, r.ont)
    wk = load_workupper(r, a.kb, True)
    ext = Extractor(r.ont)
    every = [c for c in hb.pick_cases(r, a.phenopackets, None, seed=a.seed) if hb.evaluable(r, c)]
    from hoofbeats.workup import calibrate
    calib = calibrate(r, every[:o.calibration_cases], hb.leak)
    cases = every[o.calibration_cases:o.calibration_cases + o.sample]
    out = Path(o.out)
    out.mkdir(parents=True, exist_ok=True)
    wordings = ("old", "new") if o.wording == "both" else (o.wording,)
    sims = []
    for c in cases:
        ex = hb.leak(c)
        s = simulate(r, wk, c, ex, calib, a.seed)
        if s:
            sims.append((c, ex, *s))
    print(f"[roundtrip] {len(sims)} of {len(cases)} cases have a reported result; Stage 1: "
          + ("rules + numbers + LLM reader" if reader else "rules + numbers"))
    new_line, rows = F.result_line, []
    for wording in wordings:
        F.result_line = old_result_line if wording == "old" else new_line
        try:
            for i, (c, ex, cur, rk0, before, results, direct) in enumerate(sims, 1):
                terms, _, _, _ = F.interpret(wk, before, cur, ex, results)
                obj = {"case_id": c.case_id, "note_text": "",
                       "hpo_terms": [{"id": f.hpo_id, "status": f.status.value} for f in cur.findings] + terms}
                merged = F.merge(obj, {"test_results": results}, Path("."), Path("."))
                fu = parse_case(merged, r.ont, ext, disease_names=r.db.names, llm_reader=reader)
                want = {(r.ont.resolve(f.hpo_id), f.status.value) for f in direct}
                have = {(r.ont.resolve(f.hpo_id), f.status.value) for f in fu.findings}
                flip = {(u, "absent" if s == "present" else "present") for u, s in want}
                rows.append({"wording": wording, "case": c.case_id, "results": len(results),
                             "negative_results": sum(x["result"] == "negative" for x in results),
                             "findings": len(want), "right": len(want & have), "opposite": len(flip & have),
                             "rank_before": rk0.rank_of(c.truth), "rank_followup": r.score(fu, ex).rank_of(c.truth),
                             "rank_direct": r.score(Case(c.case_id, cur.findings + direct, c.truth, [], meta={}),
                                                    ex).rank_of(c.truth),
                             "text": merged.get("followup_text", "")})
                if i % 25 == 0 or i == len(sims):
                    print(f"[roundtrip] {wording}: {i}/{len(sims)}", flush=True)
        finally:
            F.result_line = new_line
    df = pd.DataFrame(rows)
    df.to_csv(out / "roundtrip_cases.csv", index=False)
    n = len(r.diseases)
    lg = lambda s: np.log(np.array([x if x == x and x else n for x in s], float))
    lines = [f"Stage 1: {'rules + numbers + LLM reader' if reader else 'rules + numbers'}; {len(sims)} cases with a "
             f"reported result ({int(df[df.wording == wordings[0]].results.sum())} results, "
             f"{int(df[df.wording == wordings[0]].negative_results.sum())} negative)", "",
             "| wording | findings read right | read as the opposite (cases) | Top-1 after | mean log rank: before / "
             "follow-up / findings added directly |", "|---|---|---|---|---|"]
    for wording, g in df.groupby("wording", sort=False):
        lines.append(f"| {wording} | {g.right.sum()} / {g.findings.sum()} ({g.right.sum() / max(g.findings.sum(), 1):.1%}) "
                     f"| {g.opposite.sum()} ({int((g.opposite > 0).sum())}) | "
                     f"{np.mean(lg(g.rank_followup) == 0):.3f} | {lg(g.rank_before).mean():.3f} / "
                     f"{lg(g.rank_followup).mean():.3f} / {lg(g.rank_direct).mean():.3f} |")
    if len(wordings) == 2:
        a_, b_ = (df[df.wording == w].set_index("case") for w in wordings)
        d = lg(a_.rank_followup) - lg(b_.rank_followup.reindex(a_.index))
        rng = np.random.default_rng(13)
        boot = [rng.choice(d, len(d)).mean() for _ in range(2000)]
        lines += ["", f"Mean log rank after the follow-up, old minus new: {d.mean():+.3f} "
                      f"[{np.percentile(boot, 2.5):+.3f}, {np.percentile(boot, 97.5):+.3f}] (95% bootstrap over cases; "
                      f"positive: the new wording ranks the truth better); new better in {int((d > 0).sum())} cases, "
                      f"worse in {int((d < 0).sum())}"]
    (out / "roundtrip.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"[roundtrip] wrote {out / 'roundtrip.md'} and {out / 'roundtrip_cases.csv'}")


if __name__ == "__main__":
    main()
