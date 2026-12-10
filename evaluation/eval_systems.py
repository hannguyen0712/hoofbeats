"""Accuracy by organ system: the ranker and the combined ranking on the held-out test cases.

    python evaluation/eval_systems.py          # results/systems/systems.md, systems.json, cases.csv and the chart

Rules, set before these test results were split by system. An earlier dev-only trial (ranker only) used the same grouping.

Ranks     The saved ranks of the single test run (results/similar/test_cases.csv); nothing is ranked again. All cases
          count. Evaluable cases (the true disease keeps annotations after leakage control) are also shown.
Systems   The 23 direct children of HPO's "Phenotypic abnormality". A case belongs to the system that covers most of its
          present findings. A finding can belong to several systems, and ties count in each tied system, so the groups
          overlap. This groups patients by their findings, not by their disease.
Shown     Every system with 30 or more cases, whatever its result. Main measure: Top-1. Top-5 and Top-10 are also given.
          Intervals are 95% bootstrap intervals that resample diseases; differences are paired per case. They are not
          corrected for looking at many systems, so a single system's result only describes these cases.
"""
import _paths  # noqa: F401  (repository root on sys.path)
import json
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import hoofbeats.__main__ as hb
from hoofbeats.evaluate import ci, frozen_split, hit, pct, table
from hoofbeats.model import ROOT, Case, Status

RANKS, OUT, MIN_CASES = Path("results/similar/test_cases.csv"), Path("results/systems"), 30
METHODS, TOPS = ("ranker", "combined"), (1, 5, 10)


def load_test():
    r = hb.load_kb(SimpleNamespace(kb="data/kb", common="none", prior_weight=1.0, absent_weight=0.5, absent_min_freq=0.8,
                                   use_onset=False, use_sex=False))
    everything = hb.pick_cases(r, "data/phenopacket-store", 0, seed=13)
    side = frozen_split(Path("configs/eval_split_v1.json"), everything, 0.3, False)
    return r, [c for c in everything if side[c.case_id] == "test"]


def main_systems(r, case: Case) -> list[str]:
    # the organ system(s) that cover most of the case's present findings
    tops = r.ont.children[ROOT]
    n = Counter(s for t in r._terms(case, Status.PRESENT) for s in r.ont.ancestors(t) & set(tops))
    return sorted(s for s in n if n[s] == max(n.values()))


def short(name: str) -> str:
    for start in ("Abnormality of the ", "Abnormality of "):
        if name.startswith(start):
            name = name[len(start):]
            break
    return name[0].upper() + name[1:]


def by_system(df: pd.DataFrame) -> dict:
    out = {}
    for name, g in df.groupby("system"):
        if len(g) < MIN_CASES:
            continue
        R = {m: g[m].tolist() for m in METHODS}
        out[name] = {"cases": len(g), "diseases": int(g.truth.nunique()), "with_library_patient": float(g.in_library.mean()),
                     **{m: {f"top{k}": ci(hit(R[m], k), g.truth) for k in TOPS} for m in METHODS},
                     "difference": {f"top{k}": ci(hit(R["combined"], k) - hit(R["ranker"], k), g.truth) for k in TOPS}}
    return dict(sorted(out.items(), key=lambda kv: -kv[1]["combined"]["top1"][0]))


def count(js: dict) -> dict:
    # per measure: the systems where the combined ranking is higher, the same or lower, and where the interval agrees
    out, eps = {}, 1e-12
    for k in (f"top{t}" for t in TOPS):
        d = {n: v["difference"][k] for n, v in js.items()}
        out[k] = {"higher": [n for n, x in d.items() if x[0] > eps], "same": [n for n, x in d.items() if abs(x[0]) <= eps],
                  "lower": [n for n, x in d.items() if x[0] < -eps], "higher_clear": [n for n, x in d.items() if x[1] > eps],
                  "lower_clear": [n for n, x in d.items() if x[2] < -eps]}
    return out


def section(js: dict) -> str:
    rows = [[k, v["cases"], v["diseases"], f"{100 * v['with_library_patient']:.0f}%",
             *(pct(v[m]["top1"]) for m in METHODS), pct(v["difference"]["top1"], True),
             *(" → ".join(f"{100 * v[m][f'top{t}'][0]:.1f}" for m in METHODS) for t in (5, 10))] for k, v in js.items()]
    return table(["organ system", "cases", "diseases", "have a library patient", "Top-1, ranker", "Top-1, combined",
                  "Top-1 difference, points", "Top-5, ranker → combined", "Top-10, ranker → combined"], rows)


def figure(js: dict, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
    ink, y = "#191919", np.arange(len(js))
    fig, axes = plt.subplots(1, len(TOPS), figsize=(9.6, 0.36 * len(js) + 1.2), sharey=True, sharex=True)
    for ax, k in zip(axes, TOPS):
        for m, label, color, shift in (("ranker", "Ranker", "#257de0", -0.17), ("combined", "Combined", "#f47230", 0.17)):
            v, lo, hi = (100 * np.array([s[m][f"top{k}"][i] for s in js.values()]) for i in range(3))
            ax.hlines(y + shift, lo, hi, color=color, lw=2, zorder=2)
            ax.plot(v, y + shift, "o", ms=5, color=color, mec="white", mew=0.6, label=label, zorder=3)
        ax.set_title(f"Top-{k}", color=ink, fontsize=10)
        ax.grid(axis="x", color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, labelcolor=ink)
        for side in ax.spines.values():
            side.set_visible(False)
    axes[0].set_yticks(y, [f"{k} ({v['cases']})" for k, v in js.items()], color=ink)
    axes[0].set_xlim(0, 90)
    axes[0].set_xticks(range(0, 81, 20))
    axes[0].set_ylim(len(js) - 0.4, -0.6)
    fig.supxlabel("Correct disease found, % (95% interval); cases in brackets", color="#666666", fontsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper center", bbox_to_anchor=(0.6, 1.0),
               ncol=2, labelcolor=ink)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    for ext in ("png", "pdf"):
        fig.savefig(path.with_suffix(f".{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    saved = pd.read_csv(RANKS)
    r, cases = load_test()
    if [c.case_id for c in cases] != saved.case.tolist() or [c.truth[0] for c in cases] != saved.truth.tolist():
        raise SystemExit(f"{RANKS} does not hold the same test cases")
    groups = pd.DataFrame([{"case": c.case_id, "system": short(r.ont.name(s))} for c in cases for s in main_systems(r, c)])
    df = groups.merge(saved[["case", "truth", "evaluable", "in_library", *METHODS]], on="case", validate="many_to_one")
    per_case, js = df.groupby("case").size(), {"all": by_system(df), "evaluable": by_system(df[df.evaluable])}
    few = {k: int(n) for k, n in df.groupby("system").size().items() if n < MIN_CASES}
    counts = {g: count(js[g]) for g in js}
    js |= {"cases": len(saved), "grouped_cases": int(df.case.nunique()), "tied_cases": int((per_case > 1).sum()),
           "systems_below_minimum": few, "counts": counts}
    summary = lambda g: "Systems where the combined ranking is:\n\n" + table(
        ["measure", "higher", "the same", "lower", "higher, interval above 0", "lower, interval below 0"],
        [[f"Top-{k}" + (" (main)" if k == 1 else ""), len(c["higher"]), *(f"{len(c[x])}" + (f" ({', '.join(c[x])})" if c[x] else "")
          for x in ("same", "lower")), len(c["higher_clear"]), len(c["lower_clear"])]
         for k in TOPS for c in [counts[g][f"top{k}"]]])
    md = [f"# Accuracy by organ system (test split, {len(saved)} cases)",
          f"{js['grouped_cases']} cases have a system; {js['tied_cases']} of them are tied and count in more than one. Systems "
          f"with fewer than {MIN_CASES} cases, not shown: " + (", ".join(f"{k} ({n})" for k, n in few.items()) or "none")
          + ". Intervals are not corrected for the number of systems. The rules are at the top of `evaluation/eval_systems.py`.",
          f"## All cases\n\n{summary('all')}\n\n{section(js['all'])}",
          f"## Evaluable cases\n\n{summary('evaluable')}\n\n{section(js['evaluable'])}"]
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "cases.csv", index=False)
    (OUT / "systems.md").write_text("\n\n".join(md) + "\n")
    (OUT / "systems.json").write_text(json.dumps(js, indent=1))
    figure(js["all"], OUT / "systems")
    print("\n\n".join(md))


if __name__ == "__main__":
    main()
