"""How often the 'this tumour warrants testing' rules fire (oncology.tumour_rules: germline_tumours.tsv and the
patient-only Revised Bethesda criteria).

    python evaluation/eval_tumour_rules.py                    # oncology pool of evaluation/eval_oncology.py (Phenopacket Store)
    python evaluation/eval_tumour_rules.py notes --half dev   # case-report notes (data/cancer_sets), masked as in eval_cancer_sets

Pool: cancer predisposition syndromes with and without tumours, and other diseases with tumours. Phenopackets give the
age at the last encounter, which is at or after the age at diagnosis, so age-limited rules fire less often there.
Notes: syndrome notes (labelled from the title with cancer_sets.title_label) and tumour notes that name no syndrome;
the text is masked, so the rules see the tumours, ages and sex the reader finds. Writes results/oncology/tumour_rules*.
"""
import _paths  # noqa: F401  (repository root on sys.path)
import argparse
from pathlib import Path

import pandas as pd

import eval_oncology as eo
import eval_ranker as er
from eval_cancer_sets import _half, read_jsonl
from hoofbeats import cancer_sets as cs
from hoofbeats import oncology as on
from hoofbeats.data import Extractor
from hoofbeats.evaluate import table

OUT = Path("results/oncology")
DATA = Path("data/cancer_sets")
md_table = lambda d: table(list(map(str, d.columns)), d.values.tolist())


def summary(s, title, intro):
    t = (s.groupby("group").agg(cases=("case", "size"), fires=("fires", "sum"), gene_in_rules=("gene_in_rules", "sum"))
         .reset_index())
    t["fire rate"] = (100 * t.fires / t.cases).round(1)
    top = s[s.fires].groupby(["group", "rules"]).size().sort_values(ascending=False).head(25)
    return [f"# {title}", "", intro,
            "`gene_in_rules`: a gene of the true syndrome is among the genes the fired rules name.", "",
            md_table(t), "", "## Most frequent rules", "", md_table(top.rename("cases").reset_index())]


def pool():
    r = er.kb("2,0.5")
    rows = []
    for split, kind, c in eo.pool(r):
        rules = on.tumour_rules(r, c)
        genes = {g for x in rules for g in x["genes"]}
        rows.append({"split": split, "group": kind, "case": c.case_id, "truth": c.truth[0],
                     "name": r.db.names.get(c.truth[0], ""), "gene": ";".join(c.genes), "fires": bool(rules),
                     "rules": "; ".join(x["rule"] for x in rules), "gene_in_rules": bool(set(c.genes) & genes)})
    s = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    s.to_csv(OUT / "tumour_rules_cases.csv", index=False)
    md = summary(s, "Tumour testing rules on the oncology pool",
                 "Rules: hoofbeats/resources/germline_tumours.tsv and oncology.bethesda. Pool: eval_oncology.pool "
                 "(up to 10 cases per disease).")
    other = s[(s.group == "other + tumour") & s.fires]
    if len(other):
        md += ["", "## Fires outside the predisposition syndromes", "", md_table(other[["case", "name", "gene", "rules"]])]
    (OUT / "tumour_rules.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


def notes(half):
    r = er.kb("2,0.5")
    ext, truth = Extractor(r.ont), cs.alias_truth(r)
    want = "tune" if half == "dev" else "test"
    rows, seen = [], {}
    for f in ("pmc_selected.jsonl", "multicare_selected.jsonl"):
        for x in read_jsonl([DATA / f]):
            k = x.get("paper") or x["id"]
            if seen.setdefault(k, x["source"]) != x["source"] or _half(k) != want:
                continue
            if x["label"] and cs.label(x, truth) != x["label"]:
                continue                                   # the title rule no longer gives this label
            c = cs.note_case(x, r.ont, ext, r.db.names)
            rules = on.tumour_rules(r, c)
            genes = {g for y in rules for g in y["genes"]}
            want_genes = set().union(*(r.db.disease_genes.get(d, set()) for d in c.truth)) if c.truth else set()
            rows.append({"group": "syndrome" if x["label"] else "other tumour", "label": x["label"] or "", "case": x["id"],
                         "age": c.meta.get("age"), "sex": c.meta.get("sex"), "fires": bool(rules),
                         "rules": "; ".join(y["rule"] for y in rules), "gene_in_rules": bool(want_genes & genes)})
    s = pd.DataFrame(rows)
    s.to_csv(OUT / f"tumour_rules_notes_{half}_cases.csv", index=False)
    by = (s[s.group == "syndrome"].groupby("label").agg(notes=("case", "size"), fires=("fires", "sum"),
                                                         gene_in_rules=("gene_in_rules", "sum"))
          .sort_values("notes", ascending=False).reset_index())
    md = summary(s, f"Tumour testing rules on case-report notes ({half} half)",
                 "Notes from data/cancer_sets (PMC-Patients, MultiCaRe), syndrome names and gene symbols masked; the "
                 "rules see what the reader finds. Other tumour notes name no syndrome or predisposition gene, but some "
                 "of those patients may still carry one.")
    md += ["", "## By syndrome", "", md_table(by)]
    (OUT / f"tumour_rules_notes_{half}.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("what", nargs="?", choices=["pool", "notes"], default="pool")
    p.add_argument("--half", choices=["dev", "test"], default="dev")
    a = p.parse_args()
    pool() if a.what == "pool" else notes(a.half)


if __name__ == "__main__":
    main()
