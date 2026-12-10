import _paths  # noqa: F401  (repository root on sys.path)
import itertools, json, random, sys, time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

import eval_similar as es
import hoofbeats.__main__ as hb
from hoofbeats.data import load_phenopackets
from hoofbeats.evaluate import ci, frozen_split, hit, pct, resnik, rr, table
from hoofbeats.model import Case, Finding, Status
from hoofbeats.similar import CombinedRanker, information_content

HELD = {"test2": Path("configs/eval_test2_v1.json"), "test3": Path("configs/eval_test3_v1.json")}
OUT = {"ranker": Path("results/ranker"), "alt": Path("results/alt")}
GRID = [(p, f, h, s) for s in ("2,0.5", "8,0.2") for p in (1.0, 0.5, 0.25) for f in (0.05, 0.1, 0.2) for h in (0.0, 0.25)]
SHIPPED, SHIPPED_W = (1.0, 0.05, 0.0, "2,0.5"), (64.0, 48.0)
SIGNALS, K_COMB, K_EACH, RRF_K = ("lr", "profile", "patient", "resnik"), 100, 20, 60


def kb(series):
    return hb.load_kb(es.SimpleNamespace(kb=str(es.KB), common="none", prior_weight=1.0, absent_weight=0.5,
                                         absent_min_freq=0.8, use_onset=False, use_sex=False, series_prior=series))


def usable(r):
    return [c for c in load_phenopackets(str(es.PP)) if c.present and any(t in r.db.names for t in c.truth)]


def sample_split(r):
    sample = hb.pick_cases(r, str(es.PP), 0, seed=13)
    return sample, frozen_split(es.SPLIT, sample, 0.3, False)


def freeze(name):
    if HELD[name].exists():
        raise SystemExit(f"{HELD[name]} is frozen")
    r = kb("2,0.5")
    sample, side = sample_split(r)
    used = {c.case_id for c in sample}.union(*(json.loads(p.read_text())["cases"] for p in HELD.values() if p.exists()))
    dev = {x for c in sample if side[c.case_id] == "dev" for x in (*c.truth, *c.source_pmids)}
    test_d = {c.truth[0] for c in sample if side[c.case_id] == "test"}
    rest = sorted((c for c in usable(r) if c.case_id not in used and c.truth[0] in test_d
                   and not {*c.truth, *c.source_pmids} & dev), key=lambda c: c.case_id)
    random.Random(f"{name}:13").shuffle(rest)
    n, ids = defaultdict(int), []
    for c in rest:
        n[c.truth[0]] += 1
        if n[c.truth[0]] <= 5:
            ids.append(c.case_id)
    HELD[name].write_text(json.dumps({"frozen": time.strftime("%Y-%m-%d %H:%M"), "fingerprint": es.fingerprint(),
                                      "cases": sorted(ids)}, indent=1))
    print(f"[ranker] {name} frozen: {len(ids)} cases -> {HELD[name]}")


def cases_of(split, r):
    if split in HELD:
        ids = set(json.loads(HELD[split].read_text())["cases"])
        return [c for c in load_phenopackets(str(es.PP)) if c.case_id in ids]
    sample, side = sample_split(r)
    return [c for c in sample if side[c.case_id] == split]


def rank(s, g):
    return int((s[~g] >= s[g].max()).sum()) + 1


def passed(d):
    return bool(d["mrr"][1] > 0 and d["top1"][0] >= 0)


def report(study, split, R, info, head, pairs):
    G, parts, js = info["truth"], [f"# {study} ({split})", head], {}
    for title, m in (("All cases", np.ones(len(G), bool)), ("Evaluable cases", np.array(info["evaluable"])),
                     ("True disease has an allowed library patient", np.array(info["in_library"])),
                     ("True disease has no allowed library patient", ~np.array(info["in_library"]))):
        g = [x for x, k in zip(G, m) if k]
        res = {n: {**{f"top{k}": ci(hit(v[m], k), g) for k in (1, 5, 10, 50)}, "mrr": ci(rr(v[m]), g)}
               for n, v in R.items()}
        dif = {f"{a} − {b}": {"top1": ci(hit(R[a][m], 1) - hit(R[b][m], 1), g),
                              "top10": ci(hit(R[a][m], 10) - hit(R[b][m], 10), g), "mrr": ci(rr(R[a][m]) - rr(R[b][m]), g)}
               for a, b in pairs}
        js[title] = {"methods": res, "differences": dif}
        parts.append(f"## {title} ({int(m.sum())})\n\n"
                     + table(["method", "Top-1", "Top-5", "Top-10", "Top-50", "MRR"],
                             [[n, *(pct(res[n][k]) for k in ("top1", "top5", "top10", "top50", "mrr"))] for n in R])
                     + "\n\n" + table(["difference, points", "Top-1", "Top-10", "MRR"],
                                      [[n, *(pct(d[k], True) for k in ("top1", "top10", "mrr"))] for n, d in dif.items()]))
    d = js["All cases"]["differences"][f"{pairs[0][0]} − {pairs[0][1]}"]
    ok = passed(d)
    parts.insert(2, f"## Decision\n\n{pairs[0][0]} against {pairs[0][1]}: MRR {pct(d['mrr'], True)} (interval must be "
                    f"above 0), Top-1 {pct(d['top1'], True)} (must not be lower). **{'Passed' if ok else 'Not passed'}** "
                    f"on {split}.")
    out = OUT[study.split()[0]]
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{split}.md").write_text("\n\n".join(parts) + "\n")
    (out / f"{split}.json").write_text(json.dumps({"time": time.strftime("%Y-%m-%d %H:%M"), "passed": ok, "results": js},
                                                  indent=1, default=str))
    pd.DataFrame({**info, **R}).to_csv(out / f"{split}_cases.csv", index=False)
    print("\n\n".join(parts))
    return ok


def signals(split, series="2,0.5"):
    r = kb(series)
    cases, lib, prof = cases_of(split, r), es.CaseLibrary(r, usable(r)), es.ProfileMatcher(r)
    gold = [np.array([d in c.truth for d in r.diseases]) for c in cases]
    member = [lib.disease_scores(c)[1] for c in cases]
    info = {"case": [c.case_id for c in cases], "truth": [c.truth[0] for c in cases],
            "evaluable": [hb.evaluable(r, c) for c in cases],
            "in_library": [bool((g & m).any()) for g, m in zip(gold, member)]}
    return r, cases, lib, prof, gold, info


def ranker_ranks(split, keys):
    r0, cases, lib, prof, gold, info = signals(split)
    mine = {c.case_id for c in cases}
    pool = [t for c, ts in zip(lib.cases, lib.terms) if c.case_id not in mine for t in sorted(ts)]
    P, PAT = [prof.scores(c, hb.leak(c)) for c in cases], [lib.disease_scores(c)[0] for c in cases]
    n = [len(set(r0._terms(c, Status.PRESENT))) for c in cases]
    by, ranks = defaultdict(list), {}
    for k in keys:
        by[k[3]].append(k)
    for series, ks in by.items():
        r, mu = (r0 if series == "2,0.5" else kb(series)), None
        if any(k[2] for k in ks):
            pick = np.random.default_rng(0).choice(len(pool), 3000, replace=False)
            mu = sum(r.score(Case("null", [Finding(pool[i], Status.PRESENT, "null")], []), frozenset()).log_scores
                     for i in pick) / 3000
        for (p, f), group in itertools.groupby(ks, key=lambda k: (k[0], k[1])):
            r.partial_weight, r.lr_floor = p, f
            base = [r.score(c, hb.leak(c)).log_scores for c in cases]
            for k in group:
                S = [b - k[2] * m * mu for b, m in zip(base, n)] if k[2] else base
                ranks[k] = np.array([rank(s if k[4] is None else s + k[4] * x + k[5] * y, g)
                                     for s, x, y, g in zip(S, P, PAT, gold)])
            print(f"[ranker] series {series} partial {p} floor {f} done", flush=True)
        r.partial_weight, r.lr_floor = 1.0, 0.05
    return ranks, info, cases


def best(keys, ranks, rows):
    return max(keys, key=lambda k: rr(ranks[k][rows]).mean())


def name(k):
    return (f"partial {k[0]}, floor {k[1]}, hub {k[2]}, series {k[3]}"
            + ("" if k[4] is None else f", beta {k[4]:g}, lambda {k[5]:g}"))


PAIRS = [("new combined", "current combined"), ("new ranker", "current ranker"),
         ("current combined", "current ranker"), ("new combined", "current ranker")]


def ranker_dev():
    if (OUT["ranker"] / "test2_started.json").exists():
        raise SystemExit("the test2 run has been started; dev is frozen")
    keys = [g + w for g in GRID for w in [(None, None), *itertools.product(es.BETA, es.LAMBDA)]]
    ranks, info, cases = ranker_ranks("dev", keys)
    meth = {"current ranker": [SHIPPED + (None, None)], "current combined": [SHIPPED + SHIPPED_W],
            "new ranker": [k for k in keys if k[4] is None], "new combined": [k for k in keys if k[4] is not None]}
    folds = es.folds(cases)
    pick = {f: {m: best(ks, ranks, folds != f) for m, ks in meth.items()} for f in sorted(set(folds))}
    final = {m: best(ks, ranks, np.ones(len(cases), bool)) for m, ks in meth.items()}
    R = {m: np.array([ranks[pick[f][m]][i] for i, f in enumerate(folds)]) for m in meth}
    head = ("Each dev case is scored with settings chosen on the other folds. "
            + " ".join(f"Fold {f}: new ranker ({name(v['new ranker'])}); new combined ({name(v['new combined'])})."
                       for f, v in pick.items())
            + f"\n\nChosen on all of dev, for test2: new ranker ({name(final['new ranker'])}); new combined "
              f"({name(final['new combined'])}).")
    ok = report("ranker settings", "dev", R, info, head, PAIRS)
    (OUT["ranker"] / "dev_choice.json").write_text(json.dumps({"chosen": final, "passed_dev": ok}))


def ranker_test2():
    ch = json.loads((OUT["ranker"] / "dev_choice.json").read_text())
    if not ch["passed_dev"]:
        raise SystemExit("dev did not pass; test2 is not run")
    es.start_once(OUT["ranker"] / "test2_started.json", {"time": time.strftime("%Y-%m-%d %H:%M"),
                                                         "chosen": ch["chosen"], "fingerprint": es.fingerprint()})
    use = {"current ranker": SHIPPED + (None, None), "current combined": SHIPPED + SHIPPED_W,
           **{m: tuple(k) for m, k in ch["chosen"].items() if m.startswith("new")}}
    ranks, info, _ = ranker_ranks("test2", sorted(set(use.values()), key=lambda k: (GRID.index(k[:4]), k[4] or 0)))
    report("ranker settings", "test2", {m: ranks[k] for m, k in use.items()}, info,
           f"Settings chosen on all of dev: new ranker ({name(use['new ranker'])}); new combined "
           f"({name(use['new combined'])}).", PAIRS)


def log_rank(s):
    rk = np.empty(len(s))
    rk[np.argsort(-s, kind="stable")] = np.arange(len(s))
    return np.log1p(rk)


def alt_rows(split):
    r, cases, lib, prof, gold, info = signals(split, CombinedRanker.SERIES)
    for k, v in CombinedRanker.RANKER.items():
        setattr(r, k, v)
    ic, rows = information_content(r), []
    for c, g in zip(cases, gold):
        ex = hb.leak(c)
        sig = {"lr": r.score(c, ex).log_scores, "profile": prof.scores(c, ex), "patient": lib.disease_scores(c)[0],
               "resnik": resnik(r, c, ex, ic)}
        lrk = {k: log_rank(v) for k, v in sig.items()}
        comb = sig["lr"] + CombinedRanker.BETA * sig["profile"] + CombinedRanker.LAMBDA * sig["patient"]
        tb = 1e-6 * (sig["lr"] - sig["lr"].min()) / max(np.ptp(sig["lr"]), 1e-12)
        fixed = {"current combined": rank(comb, g), "LR alone": rank(sig["lr"], g), "Resnik alone": rank(sig["resnik"], g),
                 "profile alone": rank(sig["profile"] + tb, g), "patient alone": rank(sig["patient"] + tb, g),
                 "rank fusion": rank(sum(1 / (RRF_K + np.expm1(lrk[k])) for k in SIGNALS), g)}
        cand = set(np.argsort(-comb, kind="stable")[:K_COMB])
        for k in SIGNALS:
            cand |= set(np.argsort(-sig[k], kind="stable")[:K_EACH])
        cand = np.array(sorted(cand))
        X = np.column_stack([col for k in SIGNALS for col in (sig[k][cand], sig[k][cand] - sig[k].max(), lrk[k][cand])]
                            + [np.full(len(cand), np.log1p(len(set(r._terms(c, Status.PRESENT)))))])
        y = g[cand].astype(int)
        above = comb > comb[g].max()
        above[cand] = False
        rows.append({"X": X, "y": y, "after": len(cand) + int(above.sum()) + 1, "fixed": fixed})
    return rows, info, cases


def model_rank(row, score):
    y = row["y"]
    return int((score[y == 0] >= score[y == 1].max()).sum()) + 1 if y.any() else row["after"]


def fit_linear(rows):
    X = [r["X"] for r in rows if r["y"].any()]
    mu, sd = np.concatenate(X).mean(axis=0), np.concatenate(X).std(axis=0) + 1e-9
    Xs, gi = [(x - mu) / sd for x in X], [int(np.argmax(r["y"])) for r in rows if r["y"].any()]

    def loss(w):
        tot, grad = 0.0, np.zeros_like(w)
        for x, j in zip(Xs, gi):
            z = x @ w
            p = np.exp(z - z.max())
            tot += z.max() + np.log(p.sum()) - z[j]
            grad += x.T @ (p / p.sum()) - x[j]
        return tot / len(Xs) + 0.01 * w @ w, grad / len(Xs) + 0.02 * w
    w = minimize(loss, np.zeros(Xs[0].shape[1]), jac=True, method="L-BFGS-B").x
    return lambda X: ((X - mu) / sd) @ w


def fit_trees(rows):
    from sklearn.ensemble import HistGradientBoostingClassifier
    X, y = np.concatenate([r["X"] for r in rows]), np.concatenate([r["y"] for r in rows])
    m = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=40,
                                       l2_regularization=1.0, random_state=0)
    m.fit(X, y, sample_weight=np.where(y == 1, 50.0, 1.0))
    return lambda X: m.predict_proba(X)[:, 1]


FIT = {"linear listwise": fit_linear, "boosted trees": fit_trees}


def alt_dev():
    if (OUT["alt"] / "test3_started.json").exists():
        raise SystemExit("the test3 run has been started; dev is frozen")
    rows, info, cases = alt_rows("dev")
    R = {m: np.array([r["fixed"][m] for r in rows]) for m in rows[0]["fixed"]}
    folds = es.folds(cases)
    for m, fit in FIT.items():
        R[m] = np.zeros(len(rows), int)
        for f in sorted(set(folds)):
            model = fit([r for r, q in zip(rows, folds) if q != f])
            for i in np.flatnonzero(folds == f):
                R[m][i] = model_rank(rows[i], model(rows[i]["X"]))
    win = max((m for m in R if m != "current combined"), key=lambda m: rr(R[m]).mean())
    R = {win: R.pop(win), **R}
    ok = report("alt ranking systems", "dev", R, info, "Fitted methods: each dev case is scored by a model fitted on "
                "the other 4 folds. The method with the best MRR (first row) runs once on test3 only if it passes.",
                [(win, "current combined")] + [(m, "current combined") for m in R if m not in (win, "current combined")])
    (OUT["alt"] / "dev_choice.json").write_text(json.dumps({"best": win, "passed_dev": ok}))


def alt_test3():
    ch = json.loads((OUT["alt"] / "dev_choice.json").read_text())
    if not ch["passed_dev"]:
        raise SystemExit(f"{ch['best']} did not beat the current combined on dev; test3 is not run")
    es.start_once(OUT["alt"] / "test3_started.json", {"time": time.strftime("%Y-%m-%d %H:%M"), "method": ch["best"],
                                                      "fingerprint": es.fingerprint()})
    rows, info, _ = alt_rows("test3")
    m = ch["best"]
    model = FIT[m](alt_rows("dev")[0]) if m in FIT else None
    R = {m: np.array([model_rank(r, model(r["X"])) if model else r["fixed"][m] for r in rows]),
         "current combined": np.array([r["fixed"]["current combined"] for r in rows])}
    report("alt ranking systems", "test3", R, info, f"{m}, fitted on all of dev.", [(m, "current combined")])


COMMANDS = {"freeze-test2": lambda: freeze("test2"), "dev": ranker_dev, "test2": ranker_test2,
            "freeze-test3": lambda: freeze("test3"), "alt-dev": alt_dev, "alt-test3": alt_test3}

if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in COMMANDS:
        raise SystemExit(f"python evaluation/eval_ranker.py {{{'|'.join(COMMANDS)}}}")
    COMMANDS[sys.argv[1]]()
