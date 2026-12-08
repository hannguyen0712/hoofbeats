from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import urlparse, parse_qs

BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com"
OPEN = re.compile(r"^CC", re.I)
REF = re.compile(r"\bFig(?:ure)?s?\.?\s*(\d+)", re.I)
MODALITY = [("MRI", r"\bMRI?\b|magnetic resonance|T1-?weighted|T2-?weighted"), ("CT", r"\bCT\b|computed tomograph"),
            ("Ultrasound", r"ultraso|sonograph|echocardiogra|doppler"), ("X-ray", r"x-ray|radiograph"),
            ("Photo", r"photograph|appearance|skin|mucosa|face|hump|striae|clinical (?:image|feature)|pigmentation")]
XLINK = "{http://www.w3.org/1999/xlink}href"


def get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "hoofbeats-fetch-figures"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


def https(s3_url: str) -> tuple[str, str | None]:
    u = urlparse(s3_url)
    return BUCKET + u.path, (parse_qs(u.query).get("md5") or [None])[0]


def versions(pmcid: str) -> list[str]:
    xml = get(f"{BUCKET}/?list-type=2&delimiter=/&prefix={pmcid}.").decode()
    found = re.findall(rf"<Prefix>({re.escape(pmcid)}\.\d+)/</Prefix>", xml)
    return sorted(set(found), key=lambda v: int(v.rsplit(".", 1)[1]))


def modality(caption: str) -> str:
    kinds = [m for m, rx in MODALITY if re.search(rx, caption, re.I)]
    return kinds[0] if len(kinds) == 1 else "Other"


def figures(xml: bytes) -> list[dict]:
    out = []
    for fig in ET.fromstring(xml).iter("fig"):
        label = " ".join("".join(fig.find("label").itertext()).split()) if fig.find("label") is not None else ""
        num = re.search(r"\d+", label)
        cap = " ".join("".join(fig.find("caption").itertext()).split()) if fig.find("caption") is not None else ""
        files = [g.get(XLINK) for g in fig.iter("graphic") if g.get(XLINK)]
        if num and files:
            out.append({"number": int(num.group()), "label": label, "caption": cap, "files": files})
    return out


def fetch(example: Path, out_dir: Path, version: str | None, dry: bool, log=print) -> list[dict]:
    case = json.loads(example.read_text())
    src = case.get("source") or {}
    pmcid, note = src.get("pmcid"), case.get("note_text") or ""
    cited = sorted({int(n) for n in REF.findall(note)})
    if not pmcid or not cited:
        log(f"{example.name}: no PMC article or no figure cited in the note; skipped")
        return []
    have = versions(pmcid)
    if not have:
        log(f"{example.name}: {pmcid} is not in the PMC Open Access cloud dataset; skipped")
        return []
    ver = version or have[0]
    meta = json.loads(get(f"{BUCKET}/{ver}/{ver}.json"))
    lic = meta.get("license_code") or ""
    if not OPEN.search(lic):
        log(f"{example.name}: {ver} licence is '{lic}', not open for reuse; skipped")
        return []
    media = {Path(urlparse(u).path).stem: u for u in meta.get("media_urls", [])}
    xml_url, _ = https(meta["xml_url"])
    images = []
    for fig in (f for f in figures(get(xml_url)) if f["number"] in cited):
        for name in fig["files"]:
            s3 = media.get(Path(name).stem)
            if not s3:
                log(f"{example.name}: {fig['label']}: {name} not among the article's media files")
                continue
            url, md5 = https(s3)
            dest = out_dir / Path(urlparse(url).path).name
            rel = Path(os.path.relpath(dest.resolve(), example.resolve().parent)).as_posix()
            images.append({"path": rel, "id": fig["label"], "modality": modality(fig["caption"])})
            log(f"{example.name}: {fig['label']} ({images[-1]['modality']}) <- {url}")
            if dry:
                continue
            data = get(url)
            if md5 and hashlib.md5(data).hexdigest() != md5:
                raise SystemExit(f"{url}: checksum does not match")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
    if images and not dry:
        case["images"] = images
        case["source"] = {**src, "figures": {"version": ver, "licence": lic,
                                             "from": f"{BUCKET}/{ver}/", "cited_in_note": cited}}
        example.write_text(json.dumps(case, indent=1, ensure_ascii=False) + "\n")
    return images


def main(argv=None):
    p = argparse.ArgumentParser(description="Download the figures a published example's note cites from the "
                                "PMC Cloud Service and add them to its images.")
    p.add_argument("examples", nargs="*", type=Path, help="example case files (default: examples/published/*.json)")
    p.add_argument("--out", type=Path, default=Path("examples/published/figures"))
    p.add_argument("--version", help="article version, e.g. PMC11266075.1 (default: the lowest available)")
    p.add_argument("--dry-run", action="store_true", help="list the figures without downloading or editing")
    a = p.parse_args(argv)
    files = a.examples or sorted(Path("examples/published").glob("*.json"))
    n = 0
    for f in files:
        try:
            n += len(fetch(f, a.out / f.stem, a.version, a.dry_run))
        except OSError as e:
            print(f"{f.name}: could not reach the PMC Cloud Service ({e})", file=sys.stderr)
    print(f"{n} figure file(s)" + (" found" if a.dry_run else " saved and added to the examples' images"))


if __name__ == "__main__":
    main()
