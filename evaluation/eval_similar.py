"""Does adding similar patients and disease profiles improve the ranking? (hoofbeats/similar.py)

    python evaluation/eval_similar.py dev      # choose settings by cross-validation on dev and apply the rule below
    python evaluation/eval_similar.py test     # once, with the dev settings, and only if dev passed

History   A first version (ranker + similar patients) was tried on dev. It beat the ranker, but not a control that uses
          disease profiles and only checks which diseases the library covers. Adding profiles to it was then explored on
          dev, with and without a second profile score that added little. This method, its grids and the rule below were
          fixed after that and before any test case was ranked with it.
Cases     The frozen dev/test split of `hoofbeats evaluate` (no disease or paper is in both); all cases count. Rare
          diseases only (common="none"), with the shipped ranker settings and leakage rule. Ties count against the true
          disease.
Library   Every usable Phenopacket Store patient. For each case, patients from its own paper(s), the case itself and
          patients with exactly the same present findings are left out. The library also holds patients from the other
          split, as patients to compare with; on dev, no test case is ranked or used to choose a setting.
Methods   ranker                the shipped ranker
          + patients            ranker + lambda x similarity of the disease's most similar patient
          + profiles            ranker + beta x similarity of the disease's profile
          combined              ranker + beta x profile + lambda x patient
          in library            control: ranker + mu if the disease has an allowed library patient
          in library + profiles control: the same + beta x profile. The library covers 778 of 8,465 diseases and all
                                benchmark cases come from those, so favouring them can raise scores without using any
                                patient's findings. Controls are never added to the system
Settings  Chosen by MRR. On dev: 5-fold cross-validation, with cases that share a disease or a paper in the same fold, so
          each dev case is scored with settings chosen without it. For test: chosen on all of dev.
Decision  The combined method is added only if it beats the ranker and both controls on MRR, with each 95% interval
          above 0, and its Top-1 is not below any of theirs. Dev must pass first; test must confirm it.

Results are also split by whether the true disease has an allowed library patient, and given for evaluable cases.
Intervals are 95% bootstrap intervals that resample diseases. Differences are paired per case. They do not include the
uncertainty from choosing settings.
"""
import _paths  # noqa: F401  (repository root on sys.path)
import argparse, hashlib, json, time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import hoofbeats.__main__ as hb
from hoofbeats.data import load_phenopackets
from hoofbeats.evaluate import ci, frozen_split, hit, pct, rr, table
from hoofbeats.similar import CaseLibrary, ProfileMatcher, combined_scores
from hoofbeats.train import _groups

OUT, KB, PP, SPLIT = Path("results/similar"), Path("data/kb"), Path("data/phenopacket-store"), Path("configs/eval_split_v1.json")
MU = (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0)
BETA = (0.0, 4.0, 8.0, 16.0, 24.0, 32.0, 48.0, 64.0, 96.0)
LAMBDA = (0.0, 4.0, 8.0, 12.0, 16.0, 24.0, 32.0, 48.0, 64.0)
# settings are (mu, beta, lambda)
GRID = {"ranker": [(0.0, 0.0, 0.0)],
        "+ patients": [(0.0, 0.0, l) for l in LAMBDA],
        "+ profiles": [(0.0, b, 0.0) for b in BETA],
        "in library": [(m, 0.0, 0.0) for m in MU],
        "in library + profiles": [(m, b, 0.0) for m in MU for b in BETA],
        "combined": [(0.0, b, l) for b in BETA for l in LAMBDA]}
METHODS = tuple(GRID)
MUST_BEAT = ("ranker", "in library", "in library + profiles")
COMPARE = ("ranker", "+ patients", "+ profiles", "in library", "in library + profiles")


def rank(s: np.ndarray, gold: np.ndarray, among: np.ndarray | None = None) -> int:
    # rank of the best true disease (ties count against it), optionally only among some diseases
    other = ~gold if among is None else ~gold & among
    mine = gold if among is None else gold & among
    return int((s[other] >= s[mine].max()).sum()) + 1


def best_setting(method: str, ranks: dict, rows) -> tuple:
    # highest MRR on these rows; the first (smallest) setting wins a tie
    return max(GRID[method], key=lambda g: rr(ranks[g][rows]).mean())


def folds(cases, k=5) -> np.ndarray:
    # cases that share a disease or a paper get the same fold (a hash of the group's smallest case id)
    g, first = _groups(cases), {}
    for c, i in zip(cases, g):
        first[i] = min(first.get(i, c.case_id), c.case_id)
    return np.array([int(hashlib.md5(f"similar:{first[i]}".encode()).hexdigest(), 16) % k for i in g])


def fingerprint() -> dict:
    # everything the result depends on: code, knowledge base, patients and split
    def sha(paths):
        h = hashlib.sha1()
        for p in sorted(paths):
            h.update(str(p).encode() + b"\0" + p.read_bytes())
        return h.hexdigest()
    return {"code": sha([Path("evaluation/eval_similar.py"), *Path("hoofbeats").glob("*.py")]),
            "knowledge_base": sha(KB / f for f in ("hp.obo", "phenotype.hpoa", "genes_to_disease.txt")),
            "patients": sha(PP.rglob("*.json")), "split": sha([SPLIT])}


def start_once(path: Path, info: dict):
    # created before any test case is ranked and never removed by the code, so a failed run cannot be repeated unnoticed
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        with open(path, "x") as f:
            json.dump(info, f, indent=1)
    except FileExistsError:
        raise SystemExit(f"the test run was already started: {path}")


def load(split: str):
    if not SPLIT.exists():
        raise SystemExit(f"{SPLIT} is missing; the frozen split is needed")
    r = hb.load_kb(SimpleNamespace(kb=str(KB), common="none", prior_weight=1.0, absent_weight=0.5, absent_min_freq=0.8,
                                   use_onset=False, use_sex=False))
    everything = hb.pick_cases(r, str(PP), 0, seed=13)
    side = frozen_split(SPLIT, everything, 0.3, False)
    cases = [c for c in everything if side[c.case_id] == split]
    usable = [c for c in load_phenopackets(str(PP)) if c.present and any(t in r.db.names for t in c.truth)]
    lib = CaseLibrary(r, usable)
    print(f"[similar] {split}: {len(cases)} cases; library of {len(usable):,} patients with "
          f"{len(set(lib.pair_disease))} of {len(r.diseases):,} diseases", flush=True)
    return r, cases, lib, ProfileMatcher(r)


def all_ranks(r, cases, lib, prof, grid=None) -> tuple[dict, pd.DataFrame]:
    # every setting on every case
    settings = sorted({g for gs in (grid or GRID).values() for g in gs})
    ranks, info = {g: np.zeros(len(cases), int) for g in settings}, []
    for i, c in enumerate(cases):
        ex = hb.leak(c)
        base, profile, (patient, member) = r.score(c, ex).log_scores, prof.scores(c, ex), lib.disease_scores(c)
        gold = np.array([d in c.truth for d in r.diseases])
        for mu, beta, lam in settings:
            ranks[mu, beta, lam][i] = rank(combined_scores(base, profile, patient, beta, lam) + mu * member, gold)
        info.append({"case": c.case_id, "truth": c.truth[0], "evaluable": hb.evaluable(r, c),
                     "in_library": bool((gold & member).any())})
    return ranks, pd.DataFrame(info)


def summarize(df: pd.DataFrame) -> tuple[str, dict]:
    G, R = df.truth, {m: df[m].tolist() for m in METHODS}
    js, rows = {}, []
    for m in METHODS:
        js[m] = {**{f"top{k}": ci(hit(R[m], k), G) for k in (1, 3, 5, 10)}, "mrr": ci(rr(R[m]), G)}
        rows.append([m, *(pct(js[m][k]) for k in ("top1", "top3", "top5", "top10", "mrr"))])
    for b in COMPARE:
        js[f"combined - {b}"] = {**{f"top{k}": ci(hit(R["combined"], k) - hit(R[b], k), G) for k in (1, 5, 10)},
                                 "mrr": ci(rr(R["combined"]) - rr(R[b]), G)}
    diff = [[f"combined − {b}", *(pct(js[f"combined - {b}"][k], True) for k in ("top1", "top5", "top10", "mrr"))]
            for b in COMPARE]
    return (table(["method", "Top-1", "Top-3", "Top-5", "Top-10", "MRR"], rows) + "\n\n"
            + table(["difference, points", "Top-1", "Top-5", "Top-10", "MRR"], diff)), js


def decide(js: dict) -> dict:
    # the rule in the docstring
    out = {}
    for b in MUST_BEAT:
        d = js[f"combined - {b}"]
        out[f"MRR above '{b}' (interval above 0)"] = bool(d["mrr"][1] > 0)
        out[f"Top-1 not below '{b}'"] = bool(d["top1"][0] >= 0)
    return {"checks": out, "passed": all(out.values())}


def write(split: str, df: pd.DataFrame, final: dict, prints: dict, note: str):
    main, js = summarize(df)
    verdict, js = decide(js), {"all": js}
    parts = [f"# Similar patients and disease profiles ({split} split)", note, f"## All {len(df)} cases\n\n{main}",
             "## Decision\n\n" + "\n".join(f"- {'yes' if v else 'NO'}: {k}" for k, v in verdict["checks"].items())
             + f"\n\n**{'Passed' if verdict['passed'] else 'Not passed'}** on {split}."]
    for name, d in (("evaluable cases", df[df.evaluable]),
                    ("true disease has an allowed library patient", df[df.in_library]),
                    ("true disease has no allowed library patient", df[~df.in_library])):
        t, js[name] = summarize(d)
        parts.append(f"## {name.capitalize()} ({len(d)})\n\n{t}")
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"{split}_cases.csv", index=False)
    (OUT / f"{split}.md").write_text("\n\n".join(parts) + "\n")
    (OUT / f"{split}.json").write_text(json.dumps(
        {"split": split, "time": time.strftime("%Y-%m-%d %H:%M"), "final_settings": final, "fingerprint": prints,
         **verdict, "results": js}, indent=1))
    print("\n\n".join(parts))


show = lambda s: ", ".join(f"{m} {tuple(g)}" for m, g in s.items() if m != "ranker")


def cmd_dev():
    if (OUT / "test_started.json").exists():
        raise SystemExit("the test run has been started; dev is frozen")
    prints = fingerprint()
    r, cases, lib, prof = load("dev")
    ranks, df = all_ranks(r, cases, lib, prof)
    f = folds(cases)
    per_fold = {k: {m: best_setting(m, ranks, f != k) for m in METHODS} for k in sorted(set(f))}
    final = {m: best_setting(m, ranks, np.ones(len(cases), bool)) for m in METHODS}
    for m in METHODS:
        df[m] = [ranks[per_fold[k][m]][i] for i, k in enumerate(f)]
    df["fold"] = f
    write("dev", df, final, prints,
          "Each case is scored with settings (mu, beta, lambda) chosen on the other folds. "
          + " ".join(f"Fold {k}: {show(v)}." for k, v in per_fold.items())
          + f" Chosen on all of dev, for test: {show(final)}.")


def cmd_test():
    dev = json.loads((OUT / "dev.json").read_text()) if (OUT / "dev.json").exists() else {}
    if not dev.get("passed"):
        raise SystemExit("test is run only after dev has passed")
    prints = fingerprint()
    changed = [k for k, v in prints.items() if dev["fingerprint"].get(k) != v]
    if changed:
        raise SystemExit(f"changed since the dev run: {', '.join(changed)}; run dev again first")
    final = {m: tuple(g) for m, g in dev["final_settings"].items()}
    start_once(OUT / "test_started.json", {"time": time.strftime("%Y-%m-%d %H:%M"), "final_settings": final,
                                           "fingerprint": prints})
    r, cases, lib, prof = load("test")
    ranks, df = all_ranks(r, cases, lib, prof, {m: [g] for m, g in final.items()})    # only the dev settings
    for m in METHODS:
        df[m] = ranks[final[m]]
    write("test", df, final, prints, f"Settings (mu, beta, lambda) chosen on dev: {show(final)}.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["dev", "test"])
    {"dev": cmd_dev, "test": cmd_test}[ap.parse_args().what]()
