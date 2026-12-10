import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
os.chdir(ROOT)
sys.path.insert(0, str(ROOT))

from hoofbeats import pmc
from hoofbeats.cancer_sets import mask
from hoofbeats.similar import load_library

ap = argparse.ArgumentParser()
ap.add_argument("examples", nargs="*", default=sorted(str(p) for p in Path("examples/published").glob("*.json")))
ap.add_argument("--write", action="store_true", help="write note_text into the example files")
ap.add_argument("--keep-terms", action="store_true", help="keep the curated HPO terms beside the note")
ap.add_argument("--no-mask", action="store_true", help="keep syndrome names and gene symbols in the text")
ap.add_argument("--check", action="store_true", help="run pipeline/demo_part4.py on each example and print the rank")
ap.add_argument("--paragraphs", action="append", default=[], metavar="FILE=I,J",
                help="choose paragraphs by number from the review file, e.g. men2a.json=4,5")
a = ap.parse_args()

chosen = {k: [int(x) for x in v.split(",")] for k, v in (s.split("=", 1) for s in a.paragraphs)}
by_paper = {}
for c in load_library("data/kb/patient_library.json.gz"):
    for p in c.source_pmids:
        by_paper.setdefault(p, []).append(c.case_id)

review = ["# Case notes from PubMed Central open access", ""]
for path in map(Path, a.examples):
    case = json.loads(path.read_text())
    src = case.get("source") or {}
    pmid, pid = src.get("pmid"), src.get("phenopacket") or case["case_id"]
    if not pmid:
        print(f"{path}: no source PMID, skipped")
        continue
    if pmc.get(pmc.IDCONV + pmid, pmc.CACHE / "idconv" / f"{hashlib.md5(pmid.encode()).hexdigest()[:12]}.json") is None:
        print(f"{path.name}: PMID {pmid}: could not reach NCBI; check the connection and run again")
        continue
    info = pmc.fetch([pmid]).get(pmid, {})
    lic, pmcid = info.get("license"), info.get("pmcid")
    why = ("not in PubMed Central" if not pmcid else "no open-access full text" if not info.get("has_text") else
           f"licence {lic} does not allow reuse with changes" if not pmc.adaptable(lic) else None)
    if why:
        print(f"{path.name}: PMID {pmid}: {why}; keeping the curated findings")
        review += [f"## {path.name} (PMID {pmid})", "", f"Skipped: {why}.", ""]
        continue
    doc = pmc.bioc_document(pmcid)
    if doc is None:
        print(f"{path.name}: PMID {pmid}: could not download the article; run again")
        continue
    idx, rule = pmc.example_paragraphs(doc, pid, by_paper.get(f"PMID:{pmid}", []))
    if path.name in chosen:
        idx, rule = chosen[path.name], "paragraphs chosen by hand"
    if not idx:
        print(f"{path.name}: PMID {pmid}: no paragraph found ({rule}); keeping the curated findings")
        review += [f"## {path.name} (PMID {pmid}, {pmcid}, {lic})", "", f"No paragraph found: {rule}. "
                   f"Case-report paragraphs, by number (choose with --paragraphs {path.name}=N,M):", ""]
        review += [f"{p['index']}. [{p['section_type']}{' / ' + ' / '.join(p['headings']) if p['headings'] else ''}] "
                   f"{p['text']}" for p in pmc.passages(doc) if pmc._usable(p)] + [""]
        continue
    raw = pmc.case_text(doc, idx)
    text = raw if a.no_mask else mask(raw)
    print(f"{path.name}: PMID {pmid} ({pmcid}, {lic}): {len(idx)} paragraph(s), {len(text.split())} words ({rule})")
    review += [f"## {path.name} (PMID {pmid}, {pmcid}, {lic})", "", f"{len(idx)} paragraph(s), {rule}.", "", text, ""]
    if a.write:
        if not a.keep_terms:
            case.pop("hpo_terms", None)
        case["note_text"] = text
        case["source"] = {**src, "pmcid": pmcid, "licence": lic, "paragraphs": idx,
                          "text_sha1": hashlib.sha1(raw.encode()).hexdigest(), "masked": not a.no_mask,
                          "note": "De-identified published patient. Case text from the PubMed Central open-access "
                                  "article, unchanged except that syndrome names and gene symbols are masked."
                                  if not a.no_mask else
                                  "De-identified published patient. Case text from the PubMed Central open-access "
                                  "article, unchanged."}
        path.write_text(json.dumps(case, indent=1) + "\n")

Path("results").mkdir(exist_ok=True)
Path("results/case_notes_review.md").write_text("\n".join(review) + "\n")
print("review the text in results/case_notes_review.md" + ("" if a.write else "; add --write to save it"))

if a.check:
    for path in map(Path, a.examples):
        out = Path("results") / f"_check_{path.stem}.json"
        r = subprocess.run([sys.executable, "pipeline/demo_part4.py", str(path), "--out", str(out)], capture_output=True, text=True,
                           env={**os.environ, "LLM_OFFLINE": "1"})
        if r.returncode:
            print(f"{path.name}: pipeline failed\n{r.stderr[-1500:]}")
            continue
        d = json.loads(out.read_text())
        truth = json.loads(path.read_text()).get("truth", [])
        onc = d.get("oncology") or {}
        syn = next((s["rank"] for s in onc.get("syndromes_only", []) if s["id"] in truth), None)
        print(f"{path.name}: {len(d['findings'])} findings read; true syndrome "
              + (f"#{syn} in the full list" if syn else "not among the top 10 syndromes")
              + f"; card level {onc.get('level')}")
        out.unlink()
