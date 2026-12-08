"""Frozen cancer case lists for the cancer baseline (scripts/sol_cancer_baseline.sbatch). CPU only, a few minutes.

    python scripts/cancer_baseline_sets.py --medpix data/medpix-src/MedPix-2-0 --labels overnight/medpix_rare_labels.csv

Writes data/cancer_baseline/:
- medpix_oncology.csv: MedPix cases with images whose diagnosis is in the knowledge base and is a tumour (title or
  diagnosis name), with their group: in the 99 hand-checked cases, in the 80-case calibration run, or neither.
  Neither = fresh, split into tune / test halves by a hash of the case id. Tune on 'tune' only.
- phenopackets/: copies of the Phenopacket Store cases whose diagnosis is a cancer predisposition syndrome
  (oncology.predisposition_diseases), for workup-eval and ranking.
- sets.json: counts and the settings used.
The lists are made once. If a file exists, it is kept, so later runs use the same cases (--force to remake).
"""
import argparse
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pandas as pd

import hoofbeats.__main__ as hb
from hoofbeats import oncology as on
from hoofbeats.data import DiseaseMatcher, Extractor, load_medpix, load_phenopackets, orphadata_icd10

TUMOUR = re.compile(r"oma\b|omas\b|carcin|tumou?r|cancer|neoplas|metasta|leuk|lymphom|sarcom|blastom|malig|myeloma", re.I)
OUT = Path("data/cancer_baseline")


def kb_args():
    # the default options of hoofbeats --common none (so the knowledge base loads exactly as in the runs)
    import argparse as ap
    real, got = ap.ArgumentParser.parse_args, {}

    def grab(self, argv=None, ns=None):
        got["a"] = real(self, argv, ns)
        raise SystemExit(0)
    ap.ArgumentParser.parse_args = grab
    try:
        hb.main(["--common", "none", "medpix-context"])
    except SystemExit:
        pass
    finally:
        ap.ArgumentParser.parse_args = real
    return got["a"]


def half(case_id: str) -> str:
    return "tune" if int(hashlib.sha1(case_id.encode()).hexdigest(), 16) % 2 == 0 else "test"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--medpix", default="data/medpix-src/MedPix-2-0")
    p.add_argument("--labels", default="overnight/medpix_rare_labels.csv", help="hand-checked diagnoses of the 99 cases")
    p.add_argument("--calib", default="results/calib/medpix_qwen3.5-9b.csv", help="the image-calibration run's cases")
    p.add_argument("--phenopackets", default="data/phenopacket-store")
    p.add_argument("--force", action="store_true")
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    ka = kb_args()
    info = {}

    f = OUT / "medpix_oncology.csv"
    if f.exists() and not a.force:
        print(f"[sets] kept {f}")
    else:
        r = hb.load_kb(ka, ("OMIM", "ORPHA"))
        syn = orphadata_icd10("data/kb/ORPHA_ICD10_mapping_en.xml")[1] if Path("data/kb/ORPHA_ICD10_mapping_en.xml").exists() else {}
        labels = a.labels if Path(a.labels).exists() else None
        labelled = set(pd.read_csv(labels).U_id) if labels else set()
        for run in Path("results/ranking_fixes/qwen35_e_all").glob("medpix_context_*.csv"):   # the 99 as run
            labelled |= set(pd.read_csv(run).case)
        calib = set(pd.read_csv(a.calib).case) if Path(a.calib).exists() else set()
        cps = on.predisposition_diseases(r)
        rows = []
        for c in load_medpix(a.medpix, DiseaseMatcher(r.db.names, syn), Extractor(r.ont), "all", labels):
            imgs = [i for i in c.meta["images"] if Path(i["path"]).exists()]
            names = " ".join(r.db.names.get(t, "") for t in c.truth)
            title = c.meta.get("title", "")
            if not (c.truth and imgs and (TUMOUR.search(title) or TUMOUR.search(names))):
                continue
            group = "hand-checked 99" if c.case_id in labelled else "calibration 80" if c.case_id in calib else "fresh"
            rows.append({"case": c.case_id, "title": title, "truth": ";".join(c.truth),
                         "truth_name": "; ".join(r.db.names.get(t, t) for t in c.truth),
                         "predisposition": any(t in cps for t in c.truth), "images": len(imgs), "group": group,
                         "half": half(c.case_id) if group == "fresh" else ""})
        df = pd.DataFrame(rows).sort_values("case")
        df.to_csv(f, index=False)
        counts = (df.group + df.half.map(lambda h: f" {h}" if h else "")).value_counts().sort_index()
        info["medpix"] = {"labels": labels, "calib": a.calib, **{k: int(v) for k, v in counts.items()}}
        print(f"[sets] {len(df)} MedPix tumour cases -> {f}: {info['medpix']}")

    d = OUT / "phenopackets"
    if d.exists() and any(d.iterdir()) and not a.force:
        print(f"[sets] kept {d}")
    else:
        r = hb.load_kb(ka)
        cps = on.predisposition_diseases(r)
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True)
        n, dis = 0, set()
        for c in load_phenopackets(a.phenopackets):
            if any(t in cps for t in c.truth):
                src = Path(c.meta["path"])
                shutil.copy(src, d / f"{n:04d}_{src.name}")
                n, dis = n + 1, dis | {c.truth[0]}
        info["phenopackets"] = {"cases": n, "diseases": len(dis), "source": a.phenopackets}
        print(f"[sets] {n} predisposition-syndrome phenopackets ({len(dis)} diseases) -> {d}")
    if info:
        old = json.loads((OUT / "sets.json").read_text()) if (OUT / "sets.json").exists() else {}
        (OUT / "sets.json").write_text(json.dumps({**old, **info}, indent=1))


if __name__ == "__main__":
    main()
