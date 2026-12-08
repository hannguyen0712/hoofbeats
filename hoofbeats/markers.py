from __future__ import annotations

import csv
import re
from functools import lru_cache
from pathlib import Path

TABLE = Path(__file__).with_name("tumour_markers.tsv")
CONTEXTS = {
    "sebaceous": r"sebaceous (?:adenoma|carcinoma|epithelioma|neoplasm|tumou?r|lesion)|sebaceoma",
    "endometrial": r"endometri(?:al|um|oid) (?:carcinoma|cancer|adenocarcinoma|tumou?r)|uterine (?:carcinoma|cancer)",
    "colorectal": r"colo-?rectal|\bcolon (?:cancer|carcinoma|adenocarcinoma|mass|tumou?r)|rectal (?:cancer|carcinoma|adenocarcinoma)|caec|cecum|cecal",
    "paraganglioma": r"paraganglioma|ph(?:a)?eochromocytoma|\bP?PGL\b",
    "gist": r"gastrointestinal stromal|\bGISTs?\b",
    "rhabdoid": r"rhabdoid tumou?r|\bAT/?RTs?\b|atypical teratoid|malignant rhabdoid",
    "sccoht": r"small cell carcinoma of the ovary|hypercalc(?:a)?emic type|\bSCCOHT\b|\bSCCHT\b",
    "slct": r"sertoli[- ]leydig|\bSLCTs?\b|gynandroblastoma",
    "ppb": r"pleuropulmonary blastoma|\bPPB\b",
}
NORMAL_TOO = re.compile(r"\b(?:and|as well as|both)\b[^.;]{0,60}(?:(?:normal|non-?neoplastic|surrounding|background)(?: \w+){0,2} "
                        r"(?:cells|tissue|elements|mucosa|crypts|glands|epithelium)|endothelial|mesenchymal)", re.I)


@lru_cache(maxsize=None)
def table() -> dict[str, list[dict]]:
    out = {}
    with TABLE.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            out.setdefault(row["marker"], []).append(dict(row, p=float(row["p"]), families=row["families"].split(";")))
    return out

GERMLINE = re.compile(r"germ ?line|germinal|constitutional|peripheral blood|blood (sample|DNA)|lymphocyte|inherited|heterozyg|"
                      r"carrier|famil|mother|father|parent|sibling|brother|sister|proband|pedigree|segregat", re.I)
NEG = re.compile(r"\b(no|not|without|absence of|negative for|retained|intact|preserved|normal|rule out|ruled out|exclude)\b[^.;]{0,60}$", re.I)
KEPT = re.compile(r"positive|retained|intact|preserved|\+|gain|copy number|\bCNV", re.I)
LIST = re.compile(r"\((?:gain|loss)\)|copy number|\bCNV", re.I)
OWN = {"MLH1", "MSH2", "MSH6", "PMS2", "MMR", "IHC", "SDH", "SDHA", "SDHB", "INI1", "INI", "SMARCB1", "BAF47", "SMARCA4",
       "BRG1", "DICER1", "DNA", "RNA", "MSI", "H", "HSNF5"}
AFTER = re.compile(r"^[^.;]{0,40}\b(syndrome|negative|not (?:detected|found|identified)|wild[- ]type)\b", re.I)
MMR = r"(?:MLH1|MSH2|MSH6|PMS2)"
LOST = r"(?:loss|lost|absent|absence|negative|deficien\w*|not expressed|no expression)"
SPORADIC = re.compile(r"MLH1?[- ](?:gene )?promoter (?:hyper)?methylat|MLH1 (?:promoter )?(?:hyper)?methylated|"
                      r"hypermethylation of (?:the )?MLH1|BRAF[- ]?(?:p\.)?V600E", re.I)
BAD = re.compile(r"mutat|variant|sequenc|testing|syndrome|predisposition", re.I)
BAD_DICER1 = re.compile(r"syndrome|predisposition", re.I)
NOT_SPORADIC = re.compile(r"(?:no|without|absence of|negative for|unmethylated)[^.;]{0,30}(?:methylation|BRAF)|"
                          r"BRAF[^.;]{0,20}(?:wild[- ]type|negative|not detected)|unmethylated MLH1", re.I)

MARKERS = [
    {"marker": "mismatch repair deficiency in the tumour", "key": "mmr",
     "rx": re.compile(r"\bMSI[- ]?H\b|\bMSI[- ]high\b|high[- ]level microsatellite instab|microsatellite instab\w*[- ]high|"
                      r"microsatellite[- ]unstable|\bd ?MMR\b|\bMMR[- ]?(?:protein )?deficien|mismatch repair[- ](?:protein )?deficien|"
                      r"deficient mismatch repair|loss of (?:nuclear )?(?:immuno)?(?:expression|staining)? ?(?:of )?(?:the )?" + MMR
                      + r"|" + MMR + r"(?:(?:\s*(?:/|,|and)\s*)" + MMR + r")*(?: proteins?)?[^.;]{0,25}\b" + LOST, re.I)},
    {"marker": "SDHB loss in the tumour", "key": "sdhb",
     "rx": re.compile(r"SDHB[^.;]{0,40}\b" + LOST + r"|loss of (?:\w+ )?SDHB|\bSDH[- ]?(?:B[- ])?deficien", re.I)},
    {"marker": "SMARCB1 (INI1) loss in the tumour", "key": "smarcb1",
     "rx": re.compile(r"(?:INI[- ]?1|SMARCB1|BAF47|hSNF5)[^.;]{0,40}\b" + LOST + r"|loss of (?:\w+ )?(?:INI[- ]?1|SMARCB1|BAF47)",
                      re.I)},
    {"marker": "SMARCA4 (BRG1) loss in the tumour", "key": "smarca4",
     "rx": re.compile(r"(?:SMARCA4|BRG1)[^.;]{0,40}\b" + LOST + r"|loss of (?:\w+ )?(?:SMARCA4|BRG1)", re.I)},
    {"marker": "DICER1 hotspot variant in the tumour", "key": "dicer1",
     "rx": re.compile(r"DICER1[^.;]{0,60}(?:hot ?spot|RNase ?III ?b|somatic|E1705|D1709|G1809|D1810|E1813)|somatic[^.;]{0,40}DICER1|"
                      r"tumou?r (?:DNA|tissue|sample|sequencing)[^.;]{0,60}DICER1[^.;]{0,30}(?:mutation|variant)", re.I)},
]


def contexts(text: str) -> set[str]:
    return {k for k, rx in CONTEXTS.items() if re.search(rx, text or "", re.I)}


def _normal_cells(s: str, start: int) -> bool:
    hit = NORMAL_TOO.search(s[start:])
    return bool(hit) and not re.search(r"positive|control|intact|retained|preserved", s[start:start + hit.end()], re.I)


def read(text: str, weigh: bool = True) -> list[dict]:
    if not text:
        return []
    sents = re.split(r"(?<=[.;])\s+|\n+", text)
    note = contexts(text)
    sporadic = any(SPORADIC.search(s) and not NOT_SPORADIC.search(s) for s in sents)
    unmethylated = any(NOT_SPORADIC.search(s) for s in sents)
    out = {}
    for s in sents:
        if GERMLINE.search(s) or LIST.search(s):
            continue
        for m in MARKERS:
            dicer = m["key"] == "dicer1"
            bad = BAD_DICER1 if dicer else BAD
            hit = next((h for h in m["rx"].finditer(s) if not NEG.search(s[:h.start()]) and not bad.search(h.group(0))
                        and not KEPT.search(h.group(0)) and not AFTER.search(s[h.end():])
                        and (dicer or set(re.findall(r"\b[A-Z][A-Z0-9]{1,7}\b", h.group(0))) <= OWN)), None)
            if not hit or m["marker"] in out:
                continue
            have = set(note) | {"any"}
            if m["key"] == "mmr":
                isolated = re.search(r"MSH2|MSH6|PMS2", hit.group(0)) and not re.search("MLH1", hit.group(0))
                flags = {"sporadic": sporadic, "normal_cells": _normal_cells(s, hit.start()),
                         "methylation_excluded": bool(unmethylated or isolated) and bool(note & {"colorectal", "endometrial"})}
                have |= {k for k, v in flags.items() if v}
            row = next((x for x in table().get(m["key"], []) if x["context"] in have), None)
            if not weigh and row is not None and row["p"] <= 0:
                continue
            if not weigh:
                row = {"families": [], "p": None, "context": row["context"] if row else None, "basis": "", "source": ""}
            elif row is None or row["p"] <= 0:
                continue
            out[m["marker"]] = {"marker": m["marker"], "families": row["families"], "p": row["p"], "context": row["context"],
                                "basis": row["basis"], "source": row["source"], "evidence": s.strip()[:300]}
    return list(out.values())


# Tests on the tumour itself, suggested when the note names a tumour of their context and does not mention the test
# (a result already given is read by read()). p: share with an inherited cause if the result is abnormal, from
# tumour_markers.tsv (the highest for the contexts named).
TISSUE_TESTS = [
    {"key": "mmr", "contexts": ("colorectal", "endometrial", "sebaceous"),
     "test": "mismatch repair immunohistochemistry (MLH1, MSH2, MSH6, PMS2) or microsatellite instability testing of the "
             "tumour; if MLH1 is lost, MLH1 promoter methylation (or BRAF V600E in colorectal cancer)",
     "named": r"MLH1|MSH2|MSH6|PMS2|mismatch repair|\bd?MMR\b|microsatellite|\bMSI(?:-H)?\b|\bMSS\b",
     "germline": ["MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"],
     "next": "if MLH1 (with PMS2) is lost: MLH1 promoter methylation (or BRAF V600E in colorectal cancer) first, as "
             "methylation explains most of these; otherwise germline testing of MLH1, MSH2, MSH6, PMS2 and EPCAM"},
    {"key": "sdhb", "contexts": ("paraganglioma", "gist"), "test": "SDHB immunohistochemistry of the tumour",
     "named": r"\bSDH[ABCD]?\b|succinate dehydrogenase", "germline": ["SDHA", "SDHB", "SDHC", "SDHD", "SDHAF2"],
     "next": "germline testing of SDHA, SDHB, SDHC, SDHD and SDHAF2"},
    {"key": "smarcb1", "contexts": ("rhabdoid",), "test": "INI1 (SMARCB1) immunohistochemistry of the tumour",
     "named": r"\bINI-?1\b|SMARCB1|BAF47", "germline": ["SMARCB1"], "next": "germline testing of SMARCB1"},
    {"key": "smarca4", "contexts": ("sccoht",), "test": "BRG1 (SMARCA4) immunohistochemistry of the tumour",
     "named": r"\bBRG-?1\b|SMARCA4", "germline": ["SMARCA4"], "next": "germline testing of SMARCA4"},
    {"key": "dicer1", "contexts": ("slct", "ppb"), "test": "DICER1 sequencing of the tumour (RNase IIIb hotspots)",
     "named": r"DICER1", "germline": ["DICER1"],
     "next": "germline testing of DICER1 (a hotspot variant alone is usually somatic)"},
]


RELATIVE = re.compile(r"\b(mother|father|sister|brother|sibling|aunt|uncle|grand\w*|cousin|niece|nephew|son|daughter|"
                      r"relative|famil\w*|parent|maternal|paternal)\b", re.I)
NOT_HAD = re.compile(r"\b(no (?:\w+ ){0,2}history of|denies|rule out|r/o|ruled out|negative for|without|to exclude|"
                     r"(?:suspicious|suggestive|concerning|concern) (?:for|of))\b", re.I)
SITE_OF = {"colorectal": r"(?:carcinoma|cancer|adenocarcinoma|tumou?r|mass) of the (?:ascending |descending |transverse |"
                         r"sigmoid |right |left )?(?:colon|rectum|caecum|cecum|rectosigmoid)",
           "endometrial": r"(?:carcinoma|cancer|adenocarcinoma|tumou?r) of the (?:endometrium|uterus|uterine corpus)"}


def own_contexts(text: str) -> set[str]:
    # tumour contexts in sentences about the patient (a relative's tumour is usually not there to test)
    have = set()
    for s in re.split(r"(?<=[.;])\s+|\n+", text or ""):
        if RELATIVE.search(s):
            continue
        found = set()
        for part in re.split(r",|\bbut\b", s):           # "paraganglioma, with MR suggestive of recurrence": the
            if not NOT_HAD.search(part):                   # negation counts only in its own clause
                found |= contexts(part) | {k for k, rx in SITE_OF.items() if re.search(rx, part, re.I)}
        if not re.search(r"carcinoma|cancer|malignan", s, re.I):
            found -= {"colorectal", "endometrial"}      # "a cecal mass" is not yet a cancer to test
        have |= found
    return have


TISSUE_WORDS = r"immunohisto|\bIHC\b|stain|express|tumou?r|tissue|microsatellite|\bMSI|\bMSS\b|methylat|BRAF|hotspot|somatic"


def tissue_test_for(name: str) -> dict | None:
    # the tumour test a written test name is about ("MMR immunohistochemistry of the tumour", "SDHB staining"); a germline
    # gene test ("MLH1 gene testing") is not one
    if not re.search(TISSUE_WORDS, name or "", re.I) or re.search(r"germ ?line|blood|saliva|gene testing", name or "", re.I):
        return None
    return next((t for t in TISSUE_TESTS if re.search(t["named"], name, re.I)), None)


def mmr_next(text: str) -> str | None:
    # the next step from which mismatch repair proteins a tumour lost (the usual pairs: MLH1 with PMS2, MSH2 with MSH6)
    lost = set(re.findall(r"MLH1|MSH2|MSH6|PMS2", text or "", re.I))
    lost = {x.upper() for x in lost}
    if not lost:
        return None
    if "MLH1" in lost:
        return ("MLH1 promoter methylation (or BRAF V600E in colorectal cancer) first, as methylation explains most "
                "MLH1 loss; if unmethylated, germline testing of MLH1 and PMS2")
    if "MSH2" in lost:
        return "germline testing of MSH2 and EPCAM (and MSH6 if both are normal)"
    return f"germline testing of {' and '.join(sorted(lost))}"


def tissue_p(key: str, tumours=()) -> tuple[float | None, list[str], str]:
    # share of abnormal results with an inherited cause, its syndrome families and source: for the tumour types given
    # (the highest), else the marker's "any tumour" row, else its first tumour type. Rows for a special finding
    # (loss in normal cells, a sporadic explanation) and rows without a source are not used here
    test = next(t for t in TISSUE_TESTS if t["key"] == key)
    rows = [x for x in table().get(key, []) if x["p"] > 0 and x["context"] in set(test["contexts"]) | {"any"}
            and (x["source"] or "none") != "none"]           # an assumption without a source is not quoted
    mine = [x for x in rows if x["context"] in set(tumours)]
    best = (max(mine, key=lambda x: x["p"]) if mine else next((x for x in rows if x["context"] == "any"), None)
            or next((x for c in test["contexts"] for x in rows if x["context"] == c), None))
    return (best["p"], best["families"], best["source"]) if best else (None, [], "")


def tissue_tests(text: str) -> list[dict]:
    have, out = own_contexts(text), []
    for t in TISSUE_TESTS:
        ctx = [c for c in t["contexts"] if c in have]
        if not ctx or re.search(t["named"], text or "", re.I):
            continue
        rows = [x for x in table().get(t["key"], []) if x["context"] in ctx and x["p"] > 0]
        best = max(rows, key=lambda x: x["p"]) if rows else None
        out.append({"test": t["test"], "marker": t["key"], "tumour": ", ".join(ctx),
                    "families": best["families"] if best else [], "p_inherited_if_abnormal": best["p"] if best else None,
                    "basis": best["basis"] if best else "", "source": best["source"] if best else ""})
    return out
