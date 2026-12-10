"""Part 4 checks on common-disease explanations: the planted-error test of evaluation/eval_part4.py, run on the top common
diseases of each case instead of the top rare one.

    COMMON_HPO=data/kb/common-diseases python evaluation/eval_common_part4.py 100
    python evaluation/eval_common_part4.py 100 --profiles data/kb/common_profiles.json      lab profiles (MIMIC-IV demo)

For each case, the top 3 common diseases (as on the review screen) get the same evidence pack, template explanation
and checks as a rare disease; then each kept sentence is broken in the same five ways as in eval_part4.py.
Results are split by where the disease's numbers come from: lab profile, symptom profile with a frequency, or
symptom profile without one (text-mined; the pack states no frequency).
"""
import _paths  # noqa: F401  (repository root on sys.path)
import os, random, sys, time
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from hoofbeats.__main__ import load_kb
from hoofbeats.common_hpo import is_estimated, is_symptom_profile
from hoofbeats.data import load_phenopackets
from hoofbeats.model import Ranking, explain
import grounding as g

N = next((int(x) for x in sys.argv[1:] if x.isdigit()), 100)
K = 3
PROFILES = sys.argv[sys.argv.index("--profiles") + 1] if "--profiles" in sys.argv else "none"
random.seed(0)
files = random.sample(sorted(Path("data/phenopacket-store/0.1.27").glob("*/*.json")), N)
r = load_kb(SimpleNamespace(kb="data/kb", common=PROFILES, common_hpo=os.environ.get("COMMON_HPO"), prior_weight=1.0,
                            absent_weight=0.5, absent_min_freq=0.8, use_onset=False, use_sex=False))
if not r.db.prior:
    raise SystemExit("no common diseases loaded: set COMMON_HPO and/or --profiles")


def name_of(it):
    return r.ont.name(r.ont.resolve(it.hpo_id)) if it.hpo_id else None


def perturb(s, pack, rng):
    """Planted errors: (kind, broken sentence) for one correct sentence."""
    out = []
    ids = g.cites(s)
    body = g.strip_cites(s).rstrip()
    cite = s[len(body):]
    out.append(("no citation", body))
    out.append(("unknown ID", f"{body} [K99]"))
    nums = g.NUMBER.findall(body)
    if nums:
        n = rng.choice(nums)
        out.append(("wrong number", body.replace(n, str(int(float(n)) + 13), 1) + cite))
    others = [i for i in pack.values() if i.kind == "knowledge" and i.id not in ids and i.hpo_id
              and name_of(i) and name_of(i).lower() not in body.lower()]
    if others and any(pack[i].hpo_id for i in ids):
        out.append(("wrong citation", s.replace(ids[-1], rng.choice(others).id)))
    for i in ids:
        it = pack[i]
        if it.kind == "patient" and it.status == "present" and name_of(it):
            out.append(("negated present finding", f"The patient does not have {name_of(it)} {cite.strip()}"))
            break
    return out


def kind_of(d):
    if not is_symptom_profile(r.db, d):
        return "lab profile"
    return "symptom profile, no frequency" if is_estimated(r.db, d) else "symptom profile, with frequency"


rng = random.Random(0)
stats = defaultdict(Counter)
caught, planted, missed, removed_examples = Counter(), Counter(), [], []
t0 = time.time()
for f in files:
    case = load_phenopackets(f)[0]
    if not case.findings:
        continue
    ex = frozenset(case.source_pmids)
    ranking = r.score(case, ex)
    order = [ranking.diseases[i] for i in ranking.order]
    common = [d for d in order[:400] if d in r.db.prior][:K]
    stats["all"]["cases"] += 1
    stats["all"]["cases with a common disease"] += bool(common)
    for d in common:
        kind = kind_of(d)
        runner = order[order.index(d) + 1]
        p = float(ranking.probs[r.d_index[d]])
        only = Ranking(ranking.diseases, ranking.log_scores, ranking.probs, np.array([r.d_index[d]]))
        claims = explain(r, case, only, 1, ex, max_claims=8)[0][2]
        pack = g.build_pack(r, case, d, p, ex, runner, claims)
        names = [r.db.names[d], r.db.names[runner]]
        kept, removed = g.check_trace(g.template_trace(pack), pack, r, case, names)
        s = stats[kind]
        s["diseases"] += 1
        s["kept"] += sum(len(v) for v in kept.values())
        s["removed"] += len(removed)
        for x in removed:
            if len(removed_examples) < 8:
                removed_examples.append((r.db.names[d], x["text"], x["reason"]))
        for sec, v in kept.items():
            for x in v:
                for pk, bad in perturb(x["text"], pack, rng):
                    planted[pk] += 1
                    planted[kind] += 1
                    res = g.check_sentence(bad, pack, r, case, names, section=sec, strict=True)
                    if not res["ok"]:
                        caught[pk] += 1
                        caught[kind] += 1
                    elif len(missed) < 5:
                        missed.append((pk, bad))

a = stats["all"]
print(f"\n{a['cases']} cases in {time.time() - t0:.0f}s; {a['cases with a common disease']} had a common disease "
      f"in the top 400 (top {K} common per case, as on the review screen)")
print("\n| source of the numbers | diseases | correct sentences kept | planted errors caught |")
print("|---|---|---|---|")
tk = tr = tc = tp = 0
for kind in ("lab profile", "symptom profile, with frequency", "symptom profile, no frequency"):
    s = stats[kind]
    if not s["diseases"]:
        continue
    t = s["kept"] + s["removed"]
    tk, tr, tc, tp = tk + s["kept"], tr + s["removed"], tc + caught[kind], tp + planted[kind]
    print(f"| {kind} | {s['diseases']} | {s['kept']}/{t} ({s['kept'] / max(t, 1):.1%}) | "
          f"{caught[kind]}/{planted[kind]} ({caught[kind] / max(planted[kind], 1):.1%}) |")
print(f"| **all common** | {sum(stats[k]['diseases'] for k in stats if k != 'all')} | {tk}/{tk + tr} "
      f"({tk / max(tk + tr, 1):.1%}) | {tc}/{tp} ({tc / max(tp, 1):.1%}) |")
print("\nplanted errors caught, by kind:")
for k in ("no citation", "unknown ID", "wrong number", "wrong citation", "negated present finding"):
    if planted[k]:
        print(f"  {k:<25} {caught[k]}/{planted[k]}  ({caught[k] / planted[k]:.1%})")
if removed_examples:
    print("\ncorrect template sentences removed (examples):")
    for x in removed_examples:
        print("  ", x)
if missed:
    print("\nplanted errors not caught (examples):")
    for m in missed:
        print("  ", m)
