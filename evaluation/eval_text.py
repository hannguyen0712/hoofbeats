"""From patient text to diagnosis: how much accuracy does reading the text cost? (PMC case reports, Part 1's set)

    python evaluation/eval_text.py fetch --split dev      # download only this split's open-access papers (NCBI BioC, cached)
    python evaluation/eval_text.py run --split dev        # results/text/dev.md, dev.json, dev_cases.csv
    python evaluation/eval_text.py run --split test --allow-test      # once, with the code and data of the dev run

Rules, set before any result was seen:

Cases     The frozen PMC manifest (pmc_eval/manifest_v1.json), which this script only reads. Each text must match its
          frozen hash. Case reports only: the paragraphs the manifest located for this patient. The test split needs
          --allow-test. It runs only once, with the same code and data as the saved dev run, and only if every text
          is there. A marker saved before any test case is ranked blocks a second run.
Reading   Stage 1 without the language model: rules + numbers. Disease names in the text never become findings. The
          rules were tuned on PMC dev, so dev reading quality is optimistic.
Inputs    curated         the patient's Phenopacket findings (present and absent): what perfect reading would give
          found only      curated findings the reader also found (shows the cost of missed findings)
          curated + extra curated findings plus everything else the reader found (the cost of extra findings)
          text            what the reader found: the real result
          A finding counts as found if the reader gives the same HPO term and status. Other differences, such as a
          broader term, count as one missed and one extra finding. An extra finding is not always wrong: curated
          lists are incomplete. If the reader gives the other status for a curated term, "curated + extra" keeps the
          curated one. Everything else about the case (true disease, papers) is the same for every input.
Rankers   The shipped ranker and the combined ranking (hoofbeats/similar.py) with its fixed weights, rare diseases only.
          Both leave out the case's own paper. Nothing is tuned here. Ties count against the true disease.
Main test Fixed after dev and before the test split was run: MRR, combined minus ranker, on text, all cases. It counts as
          a gain if its 95% interval is above 0. Every other number is secondary and is reported whatever it shows. The
          reader is the one the website uses: no language model, because its replies from Part 1's run are not available.
Reported  All cases and evaluable cases (the true disease keeps annotations after leakage control); Top-1/5/10 and MRR.
          The combined weights were chosen on the Phenopacket dev split, so cases with one of its diseases are counted.
          Intervals are 95% bootstrap intervals that resample diseases. Differences are paired per case.
"""
import _paths  # noqa: F401  (repository root on sys.path)
import argparse, hashlib, json, time
from collections import Counter
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import hoofbeats.__main__ as hb
from eval_similar import start_once
from hoofbeats.data import Extractor, load_phenopackets
from hoofbeats.evaluate import ci, frozen_split, hit, pct, rr, table
from hoofbeats.intake import parse_case
from hoofbeats.model import Case, Finding, Status
from hoofbeats.pmc import bioc_document, load_case_text
from hoofbeats.similar import CombinedRanker, combined_scores

OUT, KB, PP = Path("results/text"), Path("data/kb"), Path("data/phenopacket-store")
MANIFEST, SPLIT = Path("pmc_eval/manifest_v1.json"), Path("configs/eval_split_v1.json")
INPUTS = ("curated", "found only", "curated + extra", "text")
RANKERS = ("ranker", "combined")


def findings(ont, case: Case) -> dict[str, Status]:
    # resolved term -> status, present and absent only; present wins if a term has both
    out = {}
    for f in case.findings:
        t = ont.resolve(f.hpo_id)
        if t and f.status in (Status.PRESENT, Status.ABSENT) and out.get(t) != Status.PRESENT:
            out[t] = f.status
    return out


def inputs(ont, gold: Case, read: Case) -> dict[str, Case]:
    # the four versions of one case; they differ only in their findings
    g, x = findings(ont, gold), findings(ont, read)
    sets = {"curated": g, "found only": {t: s for t, s in g.items() if x.get(t) == s}, "curated + extra": {**x, **g},
            "text": x}
    return {k: replace(gold, findings=[Finding(t, s, "eval") for t, s in v.items()]) for k, v in sets.items()}


def rank_of(s: np.ndarray, gold: np.ndarray) -> int:
    return int((s[~gold] >= s[gold].max()).sum()) + 1


def fingerprint() -> dict:
    # everything the result depends on; each case text is checked against its hash in the manifest
    def sha(paths):
        h = hashlib.sha1()
        for p in sorted(paths):
            h.update(str(p).encode() + b"\0" + p.read_bytes())
        return h.hexdigest()
    return {"code": sha([Path("evaluation/eval_text.py"), Path("evaluation/eval_similar.py"), *Path("hoofbeats").glob("*.py")]),
            "resources": sha(p for p in Path("hoofbeats/resources").rglob("*") if p.is_file() and p.suffix != ".pyc"),
            "knowledge_base": sha(KB / f for f in ("hp.obo", "phenotype.hpoa", "genes_to_disease.txt")),
            "patients": sha(PP.rglob("*.json")), "split_and_manifest": sha([SPLIT, MANIFEST])}


def check_test_run(cases: list[dict], prints: dict):
    # before any test case is ranked: same code and data as dev, every text present and unchanged, not started before
    dev = json.loads((OUT / "dev.json").read_text()) if (OUT / "dev.json").exists() else {}
    changed = [k for k, v in prints.items() if dev.get("fingerprint", {}).get(k) != v]
    if changed:
        raise SystemExit(f"not the same as the saved dev run: {', '.join(changed)}; run dev first")
    for m in cases:
        load_case_text(m)           # stops here if a text is missing or changed
    start_once(OUT / "test_started.json", {"time": time.strftime("%Y-%m-%d %H:%M"), "cases": len(cases),
                                           "reader": "rules + numbers", "fingerprint": prints})


def manifest(a) -> list[dict]:
    if a.split == "test" and not a.allow_test:
        raise SystemExit("the PMC test split is meant to be read once; add --allow-test when the team has agreed")
    return [c for c in json.loads(MANIFEST.read_text())["cases"] if c["split"] == a.split]


def cmd_fetch(a):
    cases = manifest(a)
    papers = sorted({c["pmcid"] for c in cases})
    got = sum(bioc_document(p, fetch=True) is not None for p in papers)
    ok, bad = 0, []
    for c in cases:
        try:
            load_case_text(c)
            ok += 1
        except SystemExit as e:
            bad.append(str(e))
    print(f"[text] {got} of {len(papers)} papers; {ok} of {len(cases)} case texts match the frozen manifest")
    print("\n".join(bad))


def cmd_run(a):
    cases, prints = manifest(a), fingerprint()
    if a.split == "test":
        check_test_run(cases, prints)
    elif (OUT / "test_started.json").exists():
        raise SystemExit("the test run has been started; dev is frozen")
    r = hb.load_kb(SimpleNamespace(kb=str(KB), common="none", prior_weight=1.0, absent_weight=0.5, absent_min_freq=0.8,
                                   use_onset=False, use_sex=False))
    everything = hb.pick_cases(r, str(PP), 0, seed=13)
    side = frozen_split(SPLIT, everything, 0.3, False)
    tuned = {d for c in everything if side[c.case_id] == "dev" for d in c.truth}
    comb, ext, rows, skipped = CombinedRanker(r, load_phenopackets(str(PP))), Extractor(r.ont), [], Counter()
    for m in cases:
        try:
            text = load_case_text(m)
        except SystemExit as e:
            skipped["text missing or changed"] += 1
            print(f"[text] skipped: {e}")
            continue
        gold = (load_phenopackets(PP / m["phenopacket_file"]) or [None])[0]
        if gold is None or not any(t in r.db.names for t in gold.truth):
            skipped["true disease not in the knowledge base"] += 1
            continue
        read = parse_case({"case_id": m["case_id"], "note_text": text}, r.ont, ext, disease_names=r.db.names)
        ex, is_gold = hb.leak(gold), np.array([d in gold.truth for d in r.diseases])
        g, x = findings(r.ont, gold), findings(r.ont, read)
        row = {"case": m["case_id"], "truth": gold.truth[0], "paper_kind": m["paper_kind"],
               "evaluable": hb.evaluable(r, gold), "tuned_disease": bool(set(gold.truth) & tuned)}
        for s in (Status.PRESENT, Status.ABSENT):
            a_, b_ = {t for t, v in g.items() if v == s}, {t for t, v in x.items() if v == s}
            row |= {f"curated_{s.value}": len(a_), f"read_{s.value}": len(b_), f"both_{s.value}": len(a_ & b_)}
        for name, c in inputs(r.ont, gold, read).items():
            base = r.score(c, ex).log_scores
            row[f"ranker | {name}"] = rank_of(base, is_gold)
            patient, _ = comb.library.disease_scores(c)
            row[f"combined | {name}"] = rank_of(combined_scores(base, comb.profiles.scores(c, ex), patient,
                                                                64.0, 48.0), is_gold)
        rows.append(row)
    write(a.split, pd.DataFrame(rows), dict(skipped), prints)


def section(df: pd.DataFrame) -> tuple[str, dict]:
    G, js, rows = df.truth, {}, []
    R = {(k, n): df[f"{k} | {n}"].tolist() for k in RANKERS for n in INPUTS}
    for (k, n), x in R.items():
        m = js[f"{k} | {n}"] = {**{f"top{i}": ci(hit(x, i), G) for i in (1, 5, 10)}, "mrr": ci(rr(x), G)}
        rows.append([k, n, *(pct(m[q]) for q in ("top1", "top5", "top10", "mrr"))])
    diffs = []
    pairs = [((k, "text"), (k, "curated")) for k in RANKERS] + [((k, "found only"), (k, "curated")) for k in RANKERS] \
        + [((k, "curated + extra"), (k, "curated")) for k in RANKERS] \
        + [(("combined", n), ("ranker", n)) for n in ("text", "curated")]
    for x, y in pairs:
        name = f"{x[0]} on {x[1]} − {y[0]} on {y[1]}"
        d = js[name] = {**{f"top{i}": ci(hit(R[x], i) - hit(R[y], i), G) for i in (1, 5, 10)}, "mrr": ci(rr(R[x]) - rr(R[y]), G)}
        diffs.append([name, *(pct(d[q], True) for q in ("top1", "top5", "top10", "mrr"))])
    return (table(["ranking", "input", "Top-1", "Top-5", "Top-10", "MRR"], rows) + "\n\n"
            + table(["difference, points", "Top-1", "Top-5", "Top-10", "MRR"], diffs)), js


def write(split: str, df: pd.DataFrame, skipped: dict, prints: dict):
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"{split}_cases.csv", index=False)
    js = {"split": split, "reader": "rules + numbers", "fingerprint": prints, "cases": len(df), "diseases": int(df.truth.nunique()), "skipped": skipped,
          "evaluable": int(df.evaluable.sum()), "disease_used_to_choose_combined_weights": int(df.tuned_disease.sum()),
          "no_present_finding_read": int((df.read_present == 0).sum())}
    read = []
    for s in ("present", "absent"):
        both, cur, got = (int(df[f"{k}_{s}"].sum()) for k in ("both", "curated", "read"))
        js[f"reading_{s}"] = {"curated": cur, "read": got, "both": both}
        read.append([s, cur, got, both, f"{100 * both / max(cur, 1):.1f}%"])
    parts = [f"# Patient text to diagnosis (PMC {split} split)",
             f"{len(df)} case reports, {js['diseases']} diseases, {js['evaluable']} evaluable"
             + (f"; skipped: {skipped}" if skipped else "") + ". Reading: Stage 1 with rules + numbers (no language model). "
             f"{js['disease_used_to_choose_combined_weights']} cases have a disease from the Phenopacket dev split, which "
             f"was used to choose the combined weights. In {js['no_present_finding_read']} cases no present finding was read.",
             "## Reading\n\nSame HPO term and status. Curated lists also hold findings that are not in the located text, "
             "so recall here is not the reader's recall on stated findings.\n\n"
             + table(["status", "curated", "read from text", "in both", "share of curated found"], read)]
    for name, d in (("all cases", df), ("evaluable cases", df[df.evaluable])):
        t, js[name] = section(d)
        parts.append(f"## {name.capitalize()} ({len(d)})\n\n{t}")
    (OUT / f"{split}.md").write_text("\n\n".join(parts) + "\n")
    (OUT / f"{split}.json").write_text(json.dumps(js, indent=1))
    print("\n\n".join(parts))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["fetch", "run"])
    ap.add_argument("--split", choices=["dev", "test"], default="dev")
    ap.add_argument("--allow-test", action="store_true")
    a = ap.parse_args()
    {"fetch": cmd_fetch, "run": cmd_run}[a.what](a)
