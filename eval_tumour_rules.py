"""How often the 'this tumour alone warrants germline testing' rules fire (oncology.tumour_rules), on the oncology
pool of eval_oncology.py (Phenopacket Store: cancer predisposition syndromes with and without tumours, and other
diseases with tumours). A few seconds after the knowledge base loads.

    python eval_tumour_rules.py

Writes results/oncology/tumour_rules.md and tumour_rules_cases.csv. Phenopackets give the age at the last encounter,
which is at or after the age at diagnosis, so age-limited rules fire less often here than on clinic notes.
"""
from pathlib import Path

import pandas as pd

import eval_oncology as eo
import eval_ranker as er
from hoofbeats import oncology as on
from hoofbeats.evaluate import table

md_table = lambda d: table(list(map(str, d.columns)), d.values.tolist())
OUT = Path("results/oncology")


def main():
    r = er.kb("2,0.5")
    rows = []
    for split, kind, c in eo.pool(r):
        rules = on.tumour_rules(r, c)
        genes = sorted({g for x in rules for g in x["genes"]})
        rows.append({"split": split, "group": kind, "case": c.case_id, "truth": c.truth[0],
                     "name": r.db.names.get(c.truth[0], ""), "gene": ";".join(c.genes), "fires": bool(rules),
                     "rules": "; ".join(x["rule"] for x in rules),
                     "gene_in_rules": bool(rules) and bool(set(c.genes) & set(genes))})
    s = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    s.to_csv(OUT / "tumour_rules_cases.csv", index=False)
    t = (s.groupby("group").agg(cases=("case", "size"), fires=("fires", "sum"), gene_in_rules=("gene_in_rules", "sum"))
         .reset_index())
    t["fire rate"] = (100 * t.fires / t.cases).round(1)
    top = s[s.fires].groupby(["group", "rules"]).size().sort_values(ascending=False).head(20)
    md = ["# Tumour-alone germline rules on the oncology pool", "",
          "Rules: hoofbeats/resources/germline_tumours.tsv. Pool: eval_oncology.pool (up to 10 cases per disease).",
          "`gene_in_rules`: the patient's reported gene is among the genes the fired rules name.", "",
          md_table(t), "", "## Most frequent rules", "", md_table(top.rename("cases").reset_index())]
    other = s[(s.group == "other + tumour") & s.fires]
    if len(other):
        md += ["", "## Fires outside the predisposition syndromes", "",
               md_table(other[["case", "name", "gene", "rules"]])]
    (OUT / "tumour_rules.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:8]))


if __name__ == "__main__":
    main()
