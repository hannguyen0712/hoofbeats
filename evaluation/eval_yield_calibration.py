# Expected yield for one-tumour patients without family history, against published yields by cancer type.
# The overall rates are model inputs, so each type is compared relative to its cohort's overall rate.
#   python evaluation/eval_yield_calibration.py      -> results/oncology/yield_calibration.md and .json
import _paths  # noqa: F401  (repository root on sys.path)
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from hoofbeats.evaluate import table
from hoofbeats.model import Ontology
from hoofbeats import predisposition as pr

# cohort: (source, overall rate %, ages, age weights)
_adult = np.arange(20, 91, 1.0)
COHORTS = {
    "INTERCEPT": ("Samadder et al., JAMA Oncol 2021: 397 of 2,984 adults", 13.3, _adult,
                  np.exp(-0.5 * ((_adult - 61.4) / 12.2) ** 2)),
    "Tempus": ("Yap et al., JAMA Netw Open 2022: 2,534 of 34,642 patients", 100 * 2534 / 34642, _adult,
               np.exp(-0.5 * ((_adult - 61.4) / 12.2) ** 2)),
    "Zhang": ("Zhang et al., N Engl J Med 2015: 95 of 1,120 children", 8.5, np.arange(1, 20, 1.0), np.ones(19)),
}
# (cancer type, cohort, HPO terms averaged equally, sex or "" for both, published %)
GROUPS = [
    ("ovarian", "INTERCEPT", ["HP:0025318"], "female", 20.6),
    ("pancreatic", "INTERCEPT", ["HP:0006725"], "", 15.9),
    ("colorectal", "INTERCEPT", ["HP:0003003"], "", 15.3),
    ("lung", "INTERCEPT", ["HP:0030078"], "", 14.7),
    ("cholangiocarcinoma", "INTERCEPT", ["HP:0030153"], "", 14.5),
    ("bladder", "INTERCEPT", ["HP:0002862"], "", 14.2),
    ("prostate", "INTERCEPT", ["HP:0012125"], "male", 13.7),
    ("endometrial", "INTERCEPT", ["HP:0012114"], "female", 13.3),
    ("melanoma", "INTERCEPT", ["HP:0002861"], "", 7.3),
    ("ovarian", "Tempus", ["HP:0025318"], "female", 100 * 380 / 2756),
    ("breast", "Tempus", ["HP:0003002"], "female", 100 * 494 / 4581),
    ("bladder", "Tempus", ["HP:0002862"], "", 100 * 79 / 1188),
    ("lung", "Tempus", ["HP:0030078"], "", 100 * 448 / 7668),
    ("solid tumours outside the CNS", "Zhang", ["HP:0002669", "HP:0003006", "HP:0002859", "HP:0002667", "HP:0009919"], "", 16.7),
    ("CNS tumours", "Zhang", ["HP:0002885", "HP:0009733", "HP:0002888"], "", 8.6),
    ("leukaemia", "Zhang", ["HP:0006721", "HP:0004808"], "", 4.4),
]
CARRIER_TABLES = {"ovarian", "colorectal", "endometrial", "breast", "lung", "prostate", "solid tumours outside the CNS",
                  "CNS tumours", "leukaemia"}


def model(ont, terms, sex, ages, w):
    # the model's yield and its starting rate, averaged over the cohort's ages, the terms and (if "") both sexes
    w = w / w.sum()
    ys, ps = [], []
    for t in terms:
        for s in ([sex] if sex else ["female", "male"]):
            out = [pr.expected_yield(ont, [t], a, s, []) for a in ages]
            ys.append(np.dot(w, [o["yield"] for o in out]))
            ps.append(np.dot(w, [o["prior"] for o in out]))
    return 100 * float(np.mean(ys)), 100 * float(np.mean(ps))


def run(kb="data/kb", out="results/oncology"):
    ont = Ontology(Path(kb, "hp.obo"))
    rows, res = [], []
    for name, cohort, terms, sex, pub in GROUPS:
        src, overall, ages, w = COHORTS[cohort]
        y, prior = model(ont, terms, sex, ages, w)
        r_pub, r_mod = pub / overall, y / prior
        res.append({"type": name, "cohort": cohort, "published": pub, "published_relative": r_pub, "model": y,
                    "model_relative": r_mod, "tables": name in CARRIER_TABLES})
        rows.append([name, cohort, f"{pub:.1f}", f"{r_pub:.2f}", f"{y:.1f}", f"{r_mod:.2f}", f"{r_mod / r_pub:.2f}"])
    # rounded so that equal yields tie on every machine; ties share their average rank
    pr_ = np.round([x["published_relative"] for x in res], 3)
    mr = np.round([x["model_relative"] for x in res], 3)
    rho = float(spearmanr(pr_, mr).statistic)
    err = np.abs(np.log(mr / pr_))
    tab = np.array([x["tables"] for x in res])
    summary = {"groups": len(res), "spearman_relative": rho,
               "median_fold_error": float(np.exp(np.median(err))),
               "median_fold_error_with_tables": float(np.exp(np.median(err[tab]))),
               "median_fold_error_without_tables": float(np.exp(np.median(err[~tab]))),
               "max_over": max(res, key=lambda x: x["model_relative"] / x["published_relative"]),
               "max_under": min(res, key=lambda x: x["model_relative"] / x["published_relative"])}
    fold = lambda x: x["model_relative"] / x["published_relative"]
    say = lambda xs: ", ".join(f"{x['type']} ({x['cohort']}, x{fold(x):.2f})" for x in xs) or "none"
    summary["text"] = (f"Overstated by 1.3 times or more: {say([x for x in res if fold(x) >= 1.3])}. Understated by "
                       f"0.8 times or less: {say([x for x in res if fold(x) <= 0.8])}.")
    md = "\n\n".join([
        "# Expected yield against published yields by cancer type",
        "Each group is a patient with one tumour of that type and no family history, averaged over the cohort's ages "
        "(adults: normal, mean 61.4, SD 12.2, as in INTERCEPT; children: 1 to 19), over both sexes where the cancer is "
        "not sex-specific, and over the listed tumour types for children. The model starts from 13.3% for adults "
        "(INTERCEPT, odds x1.38 below 50) and 8.5% for children (Zhang), so absolute agreement with those two is partly "
        "built in; the test is the relative yield: a type's rate divided by its cohort's overall rate (INTERCEPT "
        "13.3%, Tempus 7.3%, Zhang 8.5%), against the model's yield divided by its starting rate. "
        + "; ".join(f"{k}: {v[0]}" for k, v in COHORTS.items()) + ".",
        table(["cancer type", "cohort", "published %", "published relative", "model %", "model relative",
               "model / published"], rows),
        f"Spearman correlation of the relative yields {rho:.2f} over {len(res)} groups. Median fold error "
        f"{summary['median_fold_error']:.2f}: {summary['median_fold_error_with_tables']:.2f} for cancer types with "
        f"carrier risk tables (BRCA1/2, Lynch, TP53), {summary['median_fold_error_without_tables']:.2f} for those "
        "without, which stay at the starting rate. " + summary["text"] + " Read the yield as a relative score: how much "
        "more likely a variant is than in unselected patients with cancer."])
    Path(out).mkdir(parents=True, exist_ok=True)
    Path(out, "yield_calibration.md").write_text(md + "\n")
    Path(out, "yield_calibration.json").write_text(json.dumps({"groups": res, "summary": summary}, indent=1))
    print(md)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--kb", default="data/kb")
    ap.add_argument("--out", default="results/oncology")
    a = ap.parse_args()
    run(a.kb, a.out)
