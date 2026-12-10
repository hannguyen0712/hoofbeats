from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hoofbeats import figures as fg  # noqa: E402
from hoofbeats.pmc import load_case_text  # noqa: E402

INDEX = fg.FIGS / "index.json"
MANIFEST = Path("pmc_eval/manifest_v1.json")
CANCER_SETS = Path("data/cancer_sets")


def case_files(paths):
    # case files (examples, intake format): id, PMCID or PMID, note text, and where to write the images
    for p in paths:
        c = json.loads(Path(p).read_text())
        src = c.get("source") or {}
        pmids = [x.split(":")[-1] for x in c.get("source_pmids", [])] + ([src["pmid"]] if src.get("pmid") else [])
        yield {"id": c.get("case_id") or Path(p).stem, "pmcid": src.get("pmcid") or "", "pmid": (pmids or [""])[0],
               "text": c.get("note_text") or "", "file": Path(p)}


def manifest_cases(path):
    for c in json.loads(Path(path).read_text())["cases"]:
        try:
            text = load_case_text(c)
        except SystemExit as e:
            print(f"[figures] {e}; run python evaluation/eval_text.py fetch first", file=sys.stderr)
            continue
        yield {"id": c["case_id"], "pmcid": c["pmcid"], "pmid": c.get("pmid", ""), "text": text}


def jsonl_cases(path):
    for line in Path(path).read_text().splitlines():
        if line.strip():
            x = json.loads(line)
            yield {"id": x["id"], "pmcid": x.get("pmcid") or "", "pmid": str(x.get("pmid") or ""),
                   "text": x.get("text") or x.get("note_text") or ""}


def main(argv=None):
    p = argparse.ArgumentParser(description="Download the figures that PMC case texts cite (PMC Cloud Service) and "
                                            "attach them as images.")
    p.add_argument("files", nargs="*", type=Path,
                   help="case files (.json: images are copied next to them and added to the file) or record files "
                        "(.jsonl with id, pmid or pmcid, and text: images are listed in the index)")
    p.add_argument("--manifest", nargs="?", const=MANIFEST, type=Path, help=f"the frozen PMC text set ({MANIFEST})")
    p.add_argument("--all", action="store_true", help="the published examples, the PMC text set and every "
                                                      f"{CANCER_SETS}/*_selected.jsonl")
    p.add_argument("--version", help="article version for a single article, e.g. PMC11266075.1")
    p.add_argument("--dry-run", action="store_true", help="list the cited figures; download nothing")
    a = p.parse_args(argv)

    files = list(a.files) or ([] if a.manifest and not a.all else sorted(Path("examples/published").glob("*.json")))
    if a.all:
        files += sorted(Path("examples/published").glob("*.json")) + sorted(CANCER_SETS.glob("*_selected.jsonl"))
        a.manifest = a.manifest or MANIFEST
    cases = []
    for f in dict.fromkeys(files):
        cases += list(case_files([f]) if f.suffix == ".json" else jsonl_cases(f))
    if a.manifest:
        cases += list(manifest_cases(a.manifest))

    for c in cases:
        c["cited"] = fg.cited(c["text"])
    cases = [c for c in cases if c["cited"]]
    need = sorted({c["pmid"] for c in cases if not c["pmcid"] and c["pmid"]})
    ids = fg.pmcids(need) if need and not a.dry_run else {}
    for c in cases:
        c["pmcid"] = c["pmcid"] or ids.get(c["pmid"], "")
    print(f"[figures] {len(cases)} case(s) cite figures in {len({c['pmcid'] or c['pmid'] for c in cases})} paper(s)")
    if a.dry_run:
        for c in cases:
            print(f"  {c['id']}: {c['pmcid'] or 'PMID ' + c['pmid']}: figure(s) {', '.join(map(str, c['cited']))}")
        return

    index = json.loads(INDEX.read_text()) if INDEX.exists() else {}
    got = skipped = 0
    for c in cases:
        if not c["pmcid"]:
            skipped += 1
            continue
        try:
            res = fg.figures(c["pmcid"], c["cited"], a.version)
        except Exception as e:
            print(f"[figures] {c['id']}: {c['pmcid']}: {e}", file=sys.stderr)
            skipped += 1
            continue
        if res.get("skipped") or not res["images"]:
            print(f"[figures] {c['id']}: {c['pmcid']}: {res.get('skipped') or 'no cited figure found'}")
            skipped += 1
            continue
        got += 1
        entry = {k: res[k] for k in ("pmcid", "version", "licence", "images", "missing")}
        index[c["id"]] = entry
        if c.get("file"):
            case = json.loads(c["file"].read_text())
            case["images"] = fg.copy_to(res["images"], c["file"].parent / "figures" / c["file"].stem, c["file"].parent)
            case["source"] = {**(case.get("source") or {}), "figures": {
                "version": res["version"], "licence": res["licence"], "cited_in_note": c["cited"],
                "from": f"{fg.BUCKET}/{res['version']}/"}}
            c["file"].write_text(json.dumps(case, indent=1, ensure_ascii=False) + "\n")
        print(f"[figures] {c['id']}: {c['pmcid']}: " + ", ".join(f"{i['id']} ({i['modality']})" for i in res["images"])
              + (f"; not found: {', '.join(map(str, sorted(set(res['missing']))))}" if res["missing"] else ""))
    INDEX.parent.mkdir(parents=True, exist_ok=True)
    INDEX.write_text(json.dumps(index, indent=1) + "\n")
    print(f"[figures] {got} case(s) with figures, {skipped} without; index: {INDEX}")


if __name__ == "__main__":
    main()
