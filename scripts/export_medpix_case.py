"""Export one MedPix case for testing the review app by hand: the history the pipeline reads (disease names masked,
as in the image evaluation), the images it describes (the first two, as in the evaluation) and an answer file.

    python scripts/export_medpix_case.py MPX2554 [--medpix data/medpix-src/MedPix-2-0] [--labels overnight/medpix_rare_labels.csv]

Writes medpix_case_<id>/: history.txt (paste as the note), age_sex.txt, the images, answer.txt (do not paste).
MedPix is a public teaching collection, so the case may go to any image model.
"""
import argparse, shutil, sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hoofbeats.__main__ import load_kb  # noqa: E402
from hoofbeats.data import DiseaseMatcher, Extractor, load_medpix  # noqa: E402
from hoofbeats.llm import details_of  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("--medpix", default="data/medpix-src/MedPix-2-0")
ap.add_argument("--labels", default="overnight/medpix_rare_labels.csv")
ap.add_argument("--max-images", type=int, default=2)
a = ap.parse_args()

r = load_kb(SimpleNamespace(kb="data/kb", common="none", common_hpo=None, prior_weight=1.0, absent_weight=0.5,
                            absent_min_freq=0.8, use_onset=False, use_sex=False), ("OMIM", "ORPHA"))
ext = Extractor(r.ont)
c = next((x for x in load_medpix(a.medpix, DiseaseMatcher(r.db.names, {}), ext, "all", a.labels)
          if x.case_id == a.case), None)
if c is None:
    raise SystemExit(f"{a.case} is not in {a.medpix}")
out = Path(f"medpix_case_{a.case}")
out.mkdir(exist_ok=True)
(out / "history.txt").write_text(c.meta["history"].strip() + "\n", encoding="utf-8")
det = details_of(c)
(out / "age_sex.txt").write_text(f"age: {det.get('age', '')}\nsex: {det.get('sex', '')}\n", encoding="utf-8")
for i, im in enumerate(c.meta["images"][:a.max_images], 1):
    src = Path(im["path"])
    shutil.copy(src, out / f"{i}_{im['modality'].replace('/', '-').replace(' ', '_') or 'image'}_{src.name}")
(out / "answer.txt").write_text(
    f"title: {c.meta['title']}\ntruth: {'; '.join(c.truth)} "
    f"({'; '.join(r.db.names.get(t, t) for t in c.truth)})\n\nradiologist's findings (upper bound, do not paste):\n"
    f"{c.meta['reference_text'].strip()}\n", encoding="utf-8")
print(f"wrote {out}/: " + ", ".join(sorted(p.name for p in out.iterdir())))
