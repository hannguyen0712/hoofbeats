# figures: the figures a PMC case text cites, from the PMC Cloud Service (pmc-oa-opendata), cached under data/pmc/
from __future__ import annotations

import hashlib
import json
import re
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from .pmc import CACHE, IDCONV, get, open_licence

BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com"
FIGS = CACHE / "figures"
XLINK = "{http://www.w3.org/1999/xlink}href"
REF = re.compile(r"\b(?:fig(?:ure)?s?)\.?[\s ]*((?:\d+[A-Za-z]?(?:[\s ]*(?:[-–—,;]|and|&|to)[\s ]*"
                 r"(?:[A-Za-z](?![A-Za-z])|\d+[A-Za-z]?))*))", re.I)
SUPPL = re.compile(r"(?:supplement(?:ary|al)?|online|extended data|additional)\s*$", re.I)
MODALITY = [("MRI", r"\bMRI?\b|magnetic resonance|T[12]-?weighted|FLAIR"), ("CT", r"\bCT\b|computed tomograph|PET"),
            ("Ultrasound", r"ultraso|sonograph|echocardiogra|doppler"), ("X-ray", r"x-ray|radiograph"),
            ("Photo", r"photograph|clinical (?:image|feature|appearance)|appearance of|skin|mucosa|face|facial|lesions? on")]


def cited(text: str) -> list[int]:
    out = set()
    for m in REF.finditer(text or ""):
        if SUPPL.search(text[max(0, m.start() - 25):m.start()]):
            continue
        part = m.group(1)
        for a, b in re.findall(r"(\d+)[A-Za-z]?[\s ]*(?:[-–—]|to)[\s ]*(\d+)", part):
            if int(a) < int(b) <= int(a) + 20:
                out.update(range(int(a), int(b) + 1))
        out.update(int(n) for n in re.findall(r"\d+", part))
    return sorted(n for n in out if 0 < n < 100)


def pmcids(pmids: list[str]) -> dict[str, str]:
    out = {}
    for i in range(0, len(pmids), 200):
        batch = pmids[i:i + 200]
        key = hashlib.md5(",".join(batch).encode()).hexdigest()[:12]
        raw = get(IDCONV + ",".join(batch), CACHE / "idconv" / f"{key}.json")
        for r in json.loads(raw or b'{"records": []}').get("records", []):
            if r.get("pmcid"):
                out[str(r.get("pmid"))] = r["pmcid"]
    return out


def https(s3_url: str) -> tuple[str, str | None]:
    u = urlparse(s3_url)
    return BUCKET + u.path, (parse_qs(u.query).get("md5") or [None])[0]


def article(pmcid: str, version: str | None = None) -> tuple[str, dict] | None:
    # (version, metadata) of the article in the cloud dataset; the first version unless one is given
    tried = [version] if version else [f"{pmcid}.1"]
    for ver in tried:
        raw = get(f"{BUCKET}/{ver}/{ver}.json", CACHE / "cloud" / f"{ver}.json")
        if raw:
            return ver, json.loads(raw)
    if version:
        return None
    listing = get(f"{BUCKET}/?list-type=2&delimiter=/&prefix={pmcid}.", CACHE / "cloud" / f"{pmcid}.list.xml") or b""
    found = sorted(set(re.findall(rf"<Prefix>({re.escape(pmcid)}\.\d+)/</Prefix>", listing.decode())),
                   key=lambda v: int(v.rsplit(".", 1)[1]))
    for ver in found:
        raw = get(f"{BUCKET}/{ver}/{ver}.json", CACHE / "cloud" / f"{ver}.json")
        if raw:
            return ver, json.loads(raw)
    return None


def modality(caption: str) -> str:
    kinds = [m for m, rx in MODALITY if re.search(rx, caption, re.I)]
    return kinds[0] if len(kinds) == 1 else "Other"


def article_figures(xml: bytes) -> list[dict]:
    out = []
    for fig in ET.fromstring(xml).iter("fig"):
        label = " ".join("".join(fig.find("label").itertext()).split()) if fig.find("label") is not None else ""
        num = re.search(r"\d+", label)
        if not num or re.match(r"\s*(supplement|extended|S\d)", label, re.I) or fig.get("specific-use") == "suppl":
            continue
        cap = " ".join("".join(fig.find("caption").itertext()).split()) if fig.find("caption") is not None else ""
        files = [g.get(XLINK) for g in fig.iter("graphic") if g.get(XLINK)]
        if files:
            out.append({"number": int(num.group()), "label": label, "caption": cap, "files": files})
    return out


def figures(pmcid: str, numbers: list[int], version: str | None = None, log=print) -> dict:
    # downloads the numbered figures once into data/pmc/figures/<PMCID>/; image records point at the cached files
    res = {"pmcid": pmcid, "version": None, "licence": None, "images": [], "missing": []}
    art = article(pmcid, version)
    if art is None:
        res["skipped"] = "not in the PMC Open Access cloud dataset"
        return res
    ver, meta = art
    res.update(version=ver, licence=meta.get("license_code"))
    if not open_licence(res["licence"]):
        res["skipped"] = f"licence {res['licence']} is not Creative Commons"
        return res
    xml_url, _ = https(meta["xml_url"])
    xml = get(xml_url, CACHE / "cloud" / f"{ver}.xml")
    if not xml:
        res["skipped"] = "article XML not available"
        return res
    media = {Path(urlparse(u).path).stem: u for u in meta.get("media_urls", [])}
    figs = {f["number"]: f for f in article_figures(xml)}
    for n in numbers:
        fig = figs.get(n)
        if fig is None:
            res["missing"].append(n)
            continue
        for name in fig["files"]:
            s3 = media.get(Path(name).stem)
            if not s3:
                res["missing"].append(n)
                continue
            url, md5 = https(s3)
            dest = FIGS / pmcid / Path(urlparse(url).path).name
            if not dest.exists():
                data = get(url, dest)
                if not data or (md5 and hashlib.md5(data).hexdigest() != md5):
                    dest.unlink(missing_ok=True)
                    log(f"[figures] {url}: download failed or checksum does not match")
                    continue
            res["images"].append({"path": str(dest), "id": fig["label"], "modality": modality(fig["caption"])})
    return res


def copy_to(images: list[dict], folder: Path, base: Path) -> list[dict]:
    # copies cached figures next to a case file; paths become relative to the case file's folder
    out = []
    for im in images:
        dest = Path(folder) / Path(im["path"]).name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(im["path"], dest)
        rel = Path(dest).resolve().relative_to(Path(base).resolve())
        out.append({**im, "path": rel.as_posix()})
    return out
