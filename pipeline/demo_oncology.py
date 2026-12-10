import _paths  # noqa: F401  (repository root on sys.path)
import json, math, sys
from dataclasses import replace

import numpy as np

import eval_ranker as er
import hoofbeats.__main__ as hb
from hoofbeats import oncology as on
from hoofbeats.evaluate import using
from hoofbeats.similar import CombinedRanker as C

CASES = ["PMID_15200509_Case_report", "PMID_24331334_DM_patient", "PMID_30891318_case", "PMID_22701786_proband",
         "PMID_29196670_Patient_7", "PMID_15031030_Family_230_individual_II_2"]


def main(ids=CASES, out="results/oncology/demo.json"):
    r = er.kb("2,0.5")
    cr = C(er.kb(C.SERIES), er.usable(r))
    byid = {c.case_id: c for c in er.usable(r)}
    rows = []
    with using(cr.r, **C.RANKER):
        for cid in ids:
            c = byid[cid]
            ex, bare = hb.leak(c), replace(c, genes=[])
            ranking = r.score(bare, ex)
            before = [cr.r.diseases[i] for i in cr.order(bare, ex)]
            after = [cr.r.diseases[i] for i in cr.order(c, ex)]
            pos = lambda order: next((i for i, d in enumerate(order, 1) if d in c.truth), None)
            top = cr.top(bare, ex, 5)
            rows.append({
                "case": cid, "paper": c.source_pmids, "truth": {"id": c.truth[0], "name": r.db.names[c.truth[0]]},
                "genes": c.genes, "evaluable": hb.evaluable(r, c),
                "present": [{"id": t, "term": r.ont.name(t)} for t in c.present],
                "absent": [{"id": t, "term": r.ont.name(t)} for t in c.absent],
                "ranker": [{"id": d, "name": r.db.names[d], "posterior": float(p), "evidence": [cl.text for cl in cl_][:4]}
                           for d, p, cl_ in hb.explain(r, bare, ranking, 5, ex)],
                "combined": [{"id": x["id"], "name": x["name"], "cps": x["id"] in on.predisposition_diseases(r),
                              "similar": x["similar_patient"] and {k: x["similar_patient"][k] for k in ("case_id", "papers", "similarity")}
                              | {"shared": [r.ont.name(t) for t in x["similar_patient"]["shared"]]}} for x in top],
                "oncology": on.check(r, bare, before, ex, 10),
                "next_checks": [{"term": r.ont.name(t), "bits": float(b)} for t, b, _ in hb.suggest_tests(r, ranking, bare, ex)[:4]],
                "after_gene": [{"id": d, "name": r.db.names[d]} for d in after[:3]],
                "rank": {"ranker": ranking.rank_of(c.truth), "combined": pos(before), "combined + gene": pos(after)}})
            print(cid, rows[-1]["rank"], flush=True)
    json.dump({"flag": on.FLAG, "cases": rows}, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:2] and [sys.argv[1].split(",")])
