import _paths  # noqa: F401  (repository root on sys.path)
import csv, json, math, os, subprocess, sys, tempfile, time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import eval_ranker as er
import hoofbeats.__main__ as hb
from hoofbeats.evaluate import ci, hit, pct, rr, table

LIRICAL = Path(os.environ.get("LIRICAL", "lirical-cli-2.0.3"))
OUT = Path("results/external")


def filtered_data(src: Path, exclude: frozenset, dst: Path):
    dst.mkdir(parents=True, exist_ok=True)
    for f in src.iterdir():
        if f.name != "phenotype.hpoa" and not (dst / f.name).exists():
            (dst / f.name).symlink_to(f.resolve())
    with open(src / "phenotype.hpoa") as fi, open(dst / "phenotype.hpoa", "w") as fo:
        for line in fi:
            cols = line.split("\t")
            if line.startswith("#") or len(cols) < 5 or not set(cols[4].split(";")) <= exclude:
                fo.write(line)


def lirical_rank(data: Path, case, ont, out: Path):
    obs = sorted({t for t in map(ont.resolve, case.present) if t})
    neg = sorted({t for t in map(ont.resolve, case.absent) if t} - set(obs))
    cmd = ["java", "-jar", str(LIRICAL / "lirical-cli-2.0.3.jar"), "prioritize", "-d", str(data), "-o", str(out),
           "-x", case.case_id, "-f", "tsv", "-p", ",".join(obs)] + (["-n", ",".join(neg)] if neg else [])
    subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    path = out / f"{case.case_id}.tsv"
    if not path.exists():
        return None
    lr = {}
    for row in csv.reader((l for l in path.read_text().splitlines() if not l.startswith("!")), delimiter="\t"):
        if row[0] == "rank":
            continue
        v = row[5].replace("∞", "inf").replace(",", "")
        lr[row[2]] = float(v) if v not in ("", "NaN") else -math.inf
    path.unlink()
    mine = [lr[d] for d in case.truth if d in lr]
    if not mine:
        return None
    best = max(mine)
    return sum(1 for d, v in lr.items() if d not in case.truth and v >= best) + 1


def run(split: str, control: bool, n_cases: int = 300):
    import random
    r = er.kb("2,0.5")
    cases = er.cases_of(split, r)
    cases = sorted(random.Random(f"lirical:{split}").sample(cases, min(n_cases, len(cases))), key=lambda c: c.case_id)
    groups = defaultdict(list)
    for c in cases:
        groups[hb.leak(c) if control else frozenset()].append(c)
    OUT.mkdir(parents=True, exist_ok=True)
    out_csv = OUT / f"lirical_{split}_{'control' if control else 'nocontrol'}.csv"
    done = set(pd.read_csv(out_csv).case) if out_csv.exists() else set()
    tmp = Path(tempfile.mkdtemp(prefix="lirical_"))
    t0, n = time.time(), 0
    with open(out_csv, "a", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if not done:
            w.writerow(["case", "truth", "rank"])
        for i, (ex, cs) in enumerate(groups.items()):
            cs = [c for c in cs if c.case_id not in done]
            if not cs:
                continue
            data = tmp / f"g{i}"
            filtered_data(LIRICAL / "data", ex, data)
            with ThreadPoolExecutor(2) as pool:
                ranks = list(pool.map(lambda c: lirical_rank(data, c, r.ont, tmp / "out"), cs))
            for c, k in zip(cs, ranks):
                w.writerow([c.case_id, c.truth[0], k])
            fh.flush()
            subprocess.run(["rm", "-rf", str(data)])
            n += len(cs)
            print(f"[lirical] {split} {'control' if control else 'no control'}: {n + len(done)}/{len(cases)} "
                  f"({(time.time() - t0) / max(n, 1):.1f} s/case)", flush=True)


def ours_nocontrol(split: str):
    r = er.kb("2,0.5")
    return {c.case_id: r.score(c, frozenset()).rank_of(c.truth) for c in er.cases_of(split, r)}


def report(split: str):
    mine = pd.read_csv(f"results/ranker/{split}_cases.csv")
    lc = pd.read_csv(OUT / f"lirical_{split}_control.csv").rename(columns={"rank": "LIRICAL 2.0.3"})
    df = mine.merge(lc[["case", "LIRICAL 2.0.3"]], on="case")
    parts = [f"# External comparison: LIRICAL ({split})",
             f"{len(df)} of {len(mine)} {split} cases. LIRICAL 2.0.3, phenotype-only, the same HPO release "
             "(2026-09-01). Leakage control for LIRICAL: annotation rows whose references are all the case's own "
             "papers are removed from its phenotype.hpoa. Ties count against the true disease; a disease LIRICAL "
             "does not list counts as a miss."]
    cols = ["LIRICAL 2.0.3", "current ranker", "new ranker", "current combined", "new combined"]
    nc = OUT / f"lirical_{split}_nocontrol.csv"
    if nc.exists() and nc.stat().st_size and len(pd.read_csv(nc)) == len(lc):
        x = pd.read_csv(nc).rename(columns={"rank": "LIRICAL, no leakage control"})
        df = df.merge(x[["case", "LIRICAL, no leakage control"]], on="case", how="left")
        oursn = ours_nocontrol(split)
        df["current ranker, no leakage control"] = df.case.map(oursn)
        cols += ["LIRICAL, no leakage control", "current ranker, no leakage control"]
    js = {}
    for title, m in (("All cases", np.ones(len(df), bool)), ("Evaluable cases", df.evaluable.values.astype(bool))):
        sub = df[m]
        g = list(sub.truth)
        R = {k: [None if pd.isna(v) else int(v) for v in sub[k]] for k in cols}
        res = {k: {**{f"top{n}": ci(hit(v, n), g) for n in (1, 10, 50)}, "mrr": ci(rr(v), g)} for k, v in R.items()}
        dif = {f"{a} − LIRICAL 2.0.3": {"top1": ci(hit(R[a], 1) - hit(R["LIRICAL 2.0.3"], 1), g),
                                         "mrr": ci(rr(R[a]) - rr(R["LIRICAL 2.0.3"]), g)}
               for a in R if a != "LIRICAL 2.0.3" and "no leakage" not in a}
        if "LIRICAL, no leakage control" in R and "current ranker, no leakage control" in R:
            a, b = "current ranker, no leakage control", "LIRICAL, no leakage control"
            dif[f"{a} − {b}"] = {"top1": ci(hit(R[a], 1) - hit(R[b], 1), g), "mrr": ci(rr(R[a]) - rr(R[b]), g)}
        js[title] = {"methods": res, "differences": dif}
        parts.append(f"## {title} ({int(m.sum())})\n\n"
                     + table(["method", "Top-1", "Top-10", "Top-50", "MRR"],
                             [[k, *(pct(v[x]) for x in ("top1", "top10", "top50", "mrr"))] for k, v in res.items()])
                     + "\n\n" + table(["difference, points", "Top-1", "MRR"],
                                      [[k, pct(v["top1"], True), pct(v["mrr"], True)] for k, v in dif.items()]))
    (OUT / f"{split}.md").write_text("\n\n".join(parts) + "\n")
    (OUT / f"{split}.json").write_text(json.dumps(js, indent=1, default=str))
    df.to_csv(OUT / f"{split}_cases.csv", index=False)
    print("\n\n".join(parts))


def genes(split: str):
    import random
    from dataclasses import replace
    from hoofbeats.evaluate import using
    from hoofbeats.similar import CombinedRanker as C
    r0, cases, lib, prof, gold, info = er.signals(split)
    rc = er.kb(C.SERIES)
    pool = sorted(set().union(*r0.db.disease_genes.values()))
    P, PAT = [prof.scores(c, hb.leak(c)) for c in cases], [lib.disease_scores(c)[0] for c in cases]
    has = [bool(c.genes) for c in cases]

    def panel(c, k):
        rng = random.Random(f"genes:{k}:{c.case_id}")
        extra = [g for g in rng.sample(pool, k + len(c.genes)) if g not in c.genes][: k - len(c.genes)]
        return replace(c, genes=list(c.genes) + extra)
    conds = {"no gene": (lambda c: replace(c, genes=[]), 100.0), "causal gene": (lambda c: c, 100.0),
             "causal gene among 5 candidates": (lambda c: panel(c, 5), 100.0),
             "causal gene among 20 candidates": (lambda c: panel(c, 20), 100.0),
             "causal gene, weak evidence (LR 10)": (lambda c: c, 10.0)}
    R = {}
    for name, (prep, glr) in conds.items():
        with using(r0, use_genes=True, gene_lr=glr), using(rc, use_genes=True, gene_lr=glr, **C.RANKER):
            cs = [prep(c) for c in cases]
            R[f"ranker | {name}"] = np.array([r0.score(c, hb.leak(c)).rank_of(c.truth) for c in cs])
            R[f"combined | {name}"] = np.array([er.rank(rc.score(c, hb.leak(c)).log_scores + C.BETA * p + C.LAMBDA * q, g)
                                                for c, p, q, g in zip(cs, P, PAT, gold)])
        print(f"[genes] {name} done", flush=True)
    keep = np.array(has)
    info = {k: list(np.array(v)[keep]) for k, v in info.items()}
    R = {k: v[keep] for k, v in R.items()}
    pairs = [(f"combined | {n}", "combined | no gene") for n in list(conds)[1:]] + \
            [("ranker | causal gene", "ranker | no gene"), ("combined | no gene", "ranker | no gene")]
    er.OUT["genes"] = OUT
    er.report("genes", f"genes_{split}", R, info, f"{keep.sum()} of {len(cases)} {split} cases report a causal gene. A listed "
              "gene multiplies its diseases' likelihood by 100 (10 for weak evidence); extra candidate genes are drawn "
              "at random from genes with a disease, seeded per case. Nothing is fitted.", pairs)


GENE_GRID = (1e2, 1e3, 1e4, 1e6, 1e10)


def gene_ranks(split: str):
    from hoofbeats.evaluate import using
    from hoofbeats.similar import CombinedRanker as C
    r0, cases, lib, prof, gold, info = er.signals(split)
    rc = er.kb(C.SERIES)
    keep = [i for i, c in enumerate(cases) if c.genes]
    cases, gold = [cases[i] for i in keep], [gold[i] for i in keep]
    info = {k: [v[i] for i in keep] for k, v in info.items()}
    R = defaultdict(list)
    with using(r0, use_genes=True), using(rc, **C.RANKER):
        for c, g in zip(cases, gold):
            ex = hb.leak(c)
            R["ranker + gene"].append(r0.score(c, ex).rank_of(c.truth))
            gene = np.zeros(len(rc.diseases))
            for d, gs in rc.db.disease_genes.items():
                if d in rc.d_index and set(c.genes) & gs:
                    gene[rc.d_index[d]] = 1.0
            base = rc.score(c, ex).log_scores + C.BETA * prof.scores(c, ex) + C.LAMBDA * lib.disease_scores(c)[0]
            R["combined, no gene"].append(er.rank(base, g))
            for lr in GENE_GRID:
                R[f"combined + gene LR {lr:g}"].append(er.rank(base + math.log(lr) * gene, g))
    return {k: np.array(v) for k, v in R.items()}, info, cases


def gene_weight(split: str):
    guard = OUT / "test3_started.json"
    if split == "dev" and guard.exists():
        raise SystemExit("the test3 run has been started; dev is frozen")
    if split == "test3":
        ch = json.loads((OUT / "gene_dev_choice.json").read_text())
        if not ch["passed_dev"]:
            raise SystemExit("the gene weight did not pass on dev; test3 is not run")
        er.es.start_once(guard, {"time": time.strftime("%Y-%m-%d %H:%M"), "change": f"combined + gene LR {ch['lr']:g}",
                                 "fingerprint": er.es.fingerprint()})
    R, info, cases = gene_ranks(split)
    if split == "dev":
        folds = er.es.folds(cases)
        keys = [f"combined + gene LR {lr:g}" for lr in GENE_GRID]
        pick = {f: max(keys, key=lambda k: rr(R[k][folds != f]).mean()) for f in sorted(set(folds))}
        R["combined + gene, LR chosen by CV"] = np.array([R[pick[f]][i] for i, f in enumerate(folds)])
        lr = float(max(keys, key=lambda k: rr(R[k]).mean()).split()[-1])
        head = (f"Fold choices: {', '.join(pick.values())}. Chosen on all of dev, for test3: LR {lr:g}.")
        first = "combined + gene, LR chosen by CV"
    else:
        lr = json.loads((OUT / "gene_dev_choice.json").read_text())["lr"]
        first = f"combined + gene LR {lr:g}"
        head = f"Gene LR {lr:g}, chosen on dev."
    R = {first: R.pop(first), **R}
    er.OUT["genes"] = OUT
    ok = er.report("genes", f"gene_weight_{split}", R, info, "Cases that report a causal gene. The combined ranking "
                   "adds log(gene LR) to every disease of the reported gene. " + head,
                   [(first, "ranker + gene"), (first, "combined, no gene")])
    if split == "dev":
        (OUT / "gene_dev_choice.json").write_text(json.dumps({"lr": lr, "passed_dev": ok}))


def build_orpha_kb(mondo_obo: str, kb=Path("data/kb"), dst=Path("data/kb_orpha")):
    import re
    pairs, cur = [], {"OMIM": set(), "Orphanet": set()}
    for line in list(open(mondo_obo)) + ["[Term]"]:
        if line.startswith("[Term]"):
            if len(cur["OMIM"]) == 1 and len(cur["Orphanet"]) == 1:
                pairs.append((f"OMIM:{min(cur['OMIM'])}", f"ORPHA:{min(cur['Orphanet'])}"))
            cur = {"OMIM": set(), "Orphanet": set()}
        m = re.match(r'xref: (OMIM|Orphanet):(\d+) \{source="MONDO:equivalentTo"', line)
        if m:
            cur[m.group(1)].add(m.group(2))
    n_o, n_r = defaultdict(int), defaultdict(int)
    for o, r in pairs:
        n_o[o] += 1
        n_r[r] += 1
    r2o = {r: o for o, r in pairs if n_o[o] == 1 and n_r[r] == 1}
    lines = open(kb / "phenotype.hpoa").read().splitlines(True)
    omim = {l.split("\t")[0] for l in lines if l.startswith("OMIM:")}
    extra = [r2o[c[0]] + l[len(c[0]):] for l in lines if (c := l.split("\t"))[0] in r2o and r2o[c[0]] in omim]
    dst.mkdir(parents=True, exist_ok=True)
    for f in kb.iterdir():
        if f.name != "phenotype.hpoa" and not (dst / f.name).exists():
            (dst / f.name).symlink_to(f.resolve())
    (dst / "phenotype.hpoa").write_text("".join(lines + extra))
    print(f"[coverage] {len({e.split(chr(9))[0] for e in extra})} OMIM diseases, {len(extra)} Orphanet rows -> {dst}")


def coverage_ranks(split: str, kb_dir: str):
    from hoofbeats.evaluate import using
    from hoofbeats.similar import CaseLibrary, CombinedRanker as C, ProfileMatcher
    es = er.es
    a = es.SimpleNamespace(kb=kb_dir, common="none", prior_weight=1.0, absent_weight=0.5, absent_min_freq=0.8,
                           use_onset=False, use_sex=False, series_prior=C.SERIES)
    r = hb.load_kb(a)
    cases = er.cases_of(split, r)
    lib, prof = CaseLibrary(r, er.usable(r)), ProfileMatcher(r)
    out = {"ranker": [], "combined": []}
    with using(r, **C.RANKER):
        for c in cases:
            g, ex = np.array([d in c.truth for d in r.diseases]), hb.leak(c)
            s = r.score(c, ex).log_scores
            out["ranker"].append(er.rank(s, g))
            out["combined"].append(er.rank(s + C.BETA * prof.scores(c, ex) + C.LAMBDA * lib.disease_scores(c)[0], g))
    info = {"case": [c.case_id for c in cases], "truth": [c.truth[0] for c in cases],
            "evaluable": [hb.evaluable(r, c) for c in cases],
            "in_library": [bool((np.array([d in c.truth for d in r.diseases]) & lib.disease_scores(c)[1]).any())
                           for c in cases]}
    return {k: np.array(v) for k, v in out.items()}, info


def coverage(split: str):
    guard = OUT / "test3_started.json"
    if split == "dev" and guard.exists():
        raise SystemExit("the test3 run has been started; dev is frozen")
    if split == "test3":
        ch = json.loads((OUT / "coverage_dev_choice.json").read_text())
        if not ch["passed_dev"]:
            raise SystemExit("adding Orphanet annotations did not pass on dev; test3 is not run")
        er.es.start_once(guard, {"time": time.strftime("%Y-%m-%d %H:%M"), "change": "Orphanet annotations",
                                 "fingerprint": er.es.fingerprint()})
    base, info = coverage_ranks(split, str(er.es.KB))
    more, info2 = coverage_ranks(split, str(Path(er.es.KB).parent / "kb_orpha"))
    info["evaluable"] = [a or b for a, b in zip(info["evaluable"], info2["evaluable"])]
    R = {"combined + Orphanet annotations": more["combined"], "combined": base["combined"],
         "ranker + Orphanet annotations": more["ranker"], "ranker": base["ranker"]}
    er.OUT["coverage"] = OUT
    ok = er.report("coverage", f"coverage_{split}", R, info,
                   "Orphanet's HPO annotations are added to each OMIM disease that MONDO calls exactly equivalent to "
                   "one Orphanet disease (339 diseases, 9,458 annotation rows; data/kb_orpha). Ranker and combined "
                   "use the combined ranking's settings. Nothing is fitted. Orphanet rows cite Orphanet, not papers, "
                   "so leakage control cannot remove them.",
                   [("combined + Orphanet annotations", "combined"), ("ranker + Orphanet annotations", "ranker")])
    if split == "dev":
        (OUT / "coverage_dev_choice.json").write_text(json.dumps({"passed_dev": ok}))


if __name__ == "__main__":
    cmd, split = sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "test2"
    {"lirical": lambda: run(split, True), "lirical-nocontrol": lambda: run(split, False),
     "report": lambda: report(split), "genes": lambda: genes(split),
     "coverage": lambda: coverage(split), "gene-weight": lambda: gene_weight(split),
     "build-orpha-kb": lambda: build_orpha_kb(split)}[cmd]()
