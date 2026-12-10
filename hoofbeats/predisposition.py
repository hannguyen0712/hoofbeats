# Whole-patient referral rules and relatives read from notes, added to oncology.referral
from __future__ import annotations

import re
from functools import lru_cache

from .cancer_sets import tumour_term
from .data import resource
from .oncology import _age, degree, tumour_findings

NCCN_CRC = "NCCN Genetic/Familial High-Risk Assessment: Colorectal, Endometrial, and Gastric"
NCCN_HBOC = "NCCN Genetic/Familial High-Risk Assessment: Breast, Ovarian, Pancreatic"
HAMPEL = "ACMG/NSGC referral indications (Hampel et al., Genet Med 2015)"
JONGMANS = "Jongmans et al., Eur J Med Genet 2016 (childhood cancer selection tool)"
MEN1_CRIT = "MEN1 clinical criteria (Thakker et al., J Clin Endocrinol Metab 2012)"
MEN2_CRIT = "MEN2 clinical criteria (Wells et al., Thyroid 2015)"
VHL_CRIT = "VHL clinical criteria (Maher et al., Eur J Hum Genet 2011)"
JPS_PJS = "WHO criteria for juvenile polyposis (5 or more juvenile polyps) and Peutz-Jeghers syndrome (2 or more polyps)"

MALIGNANT = ("HP:0030731", "HP:0100242", "HP:0001909", "HP:0002665", "HP:0002861", "HP:0100836", "HP:0003006",
             "HP:0002667", "HP:0009919", "HP:0002884", "HP:0002885", "HP:0100528", "HP:0030408", "HP:0006775")
GROUPS = (("sarcoma", ("HP:0100242", "HP:0030448")), ("brain and nervous system", ("HP:0100006",)),
          ("blood", ("HP:0001909", "HP:0002665", "HP:0006775")))
GENERIC = {"HP:0030731", "HP:0002664", "HP:0100242", "HP:0030448"}
PRIMARY_CUE = re.compile(r"second(?:ary)? primary|double primar|triple primar|multiple primar|synchronous|metachronous|"
                         r"two (?:separate |distinct |independent )?primar|another primary|new primary", re.I)
BILATERAL = re.compile(r"(bilateral|contralateral|both) breast(?:s)?\b[^.]{0,40}?(cancer|carcinoma|malignan)|"
                       r"(cancer|carcinoma)[^.]{0,30}\b(both breasts|bilateral breasts|contralateral breast)", re.I)
TOXICITY = re.compile(r"(severe|excessive|unusual|unexpected|life-threatening)\w*\s+(\w+\s+){0,3}"
                      r"(toxicit|reaction|radiosensitiv|sensitivity to (radiation|chemotherapy|radiotherapy))", re.I)
CONSANGUINITY = re.compile(r"(?<!non-)(?<!non)(?<!not )consanguin|first[- ]cousins? (marriage|parents)|"
                           r"parents (are|were) (first )?cousins", re.I)
PAIRS = [("MEN1: two of parathyroid, pituitary and pancreatic tumours", ["MEN1"], MEN1_CRIT,
          [("parathyroid", ("HP:0008200", "HP:0002897", "HP:0000843")), ("pituitary", ("HP:0002893",)),
           ("duodenopancreatic neuroendocrine", ("HP:0030405", "HP:0034953", "HP:0012197"))]),
         ("MEN2: medullary thyroid carcinoma with pheochromocytoma or hyperparathyroidism", ["RET"], MEN2_CRIT,
          [("medullary thyroid", ("HP:0002865",)), ("pheochromocytoma or hyperparathyroidism", ("HP:0002666", "HP:0008200"))]),
         ("VHL: haemangioblastoma with a VHL visceral tumour", ["VHL"], VHL_CRIT,
          [("haemangioblastoma", ("HP:0010797", "HP:0009711")),
           ("renal cell carcinoma, pheochromocytoma or pancreatic tumour", ("HP:0005584", "HP:0002666", "HP:0030405"))]),
         ("Breast and ovarian cancer in the same person", ["BRCA1", "BRCA2", "PALB2", "BRIP1", "RAD51C", "RAD51D"], NCCN_HBOC,
          [("breast", ("HP:0003002",)), ("ovarian", ("HP:0025318",))])]
JONGMANS_TUMOURS = {"HP:0006744": "adrenocortical carcinoma", "HP:0034401": "atypical teratoid/rhabdoid tumour",
                    "HP:0030392": "choroid plexus carcinoma", "HP:0002884": "hepatoblastoma",
                    "HP:0012209": "juvenile myelomonocytic leukaemia", "HP:0100697": "malignant peripheral nerve sheath tumour",
                    "HP:0002865": "medullary thyroid carcinoma", "HP:0002885": "medulloblastoma",
                    "HP:0100528": "pleuropulmonary blastoma", "HP:0030408": "pineoblastoma", "HP:0034921": "pituitary blastoma",
                    "HP:0009919": "retinoblastoma", "HP:0003003": "colorectal cancer", "HP:0100743": "rectal cancer",
                    "HP:0025318": "ovarian carcinoma", "HP:0002666": "pheochromocytoma", "HP:0002671": "basal cell carcinoma"}
JONGMANS_FEATURES = {"HP:0001249": "intellectual disability", "HP:0001507": "growth abnormality",
                     "HP:0001528": "hemihypertrophy", "HP:0000957": "cafe-au-lait macules", "HP:0002721": "immunodeficiency",
                     "HP:0000256": "macrocephaly", "HP:0001999": "facial dysmorphism", "HP:0025820": "consanguineous parents"}

WORDS = {"ten": 10, "eleven": 11, "twelve": 12, "fifteen": 15, "twenty": 20, "thirty": 30, "forty": 40, "fifty": 50,
         "dozens": 24, "dozens of": 24, "hundreds": 100, "hundreds of": 100, "thousands": 1000, "thousands of": 1000,
         "numerous": 100, "innumerable": 100, "countless": 100, "carpeting": 100, "more than 100": 101,
         "two": 2, "three": 3, "four": 4, "five": 5, "six": 6, "seven": 7, "eight": 8, "nine": 9}
COUNT = (r"(\d{1,4}|ten|eleven|twelve|fifteen|twenty|thirty|forty|fifty|two|three|four|five|six|seven|eight|nine|"
         r"dozens(?: of)?|hundreds(?: of)?|thousands(?: of)?|numerous|innumerable|countless|carpeting|more than 100)")
ADENOMA = re.compile(COUNT + r"\s+(?:\w+\s+){0,3}?(?:adenomas|adenomatous polyps|tubular adenomas|tubulovillous adenomas|"
                     r"polyps[^.]{0,40}?adenoma)", re.I)
JUVENILE = re.compile(COUNT + r"\s+(?:\w+\s+){0,3}?(?:juvenile polyps|hamartomatous polyps|peutz[- ]jeghers[- ]type polyps)", re.I)

REL = re.compile(r"\b(?:(?P<side>maternal|paternal)\s+)?(?:(?P<poss>mother|father)'?s\s+)?"
                 r"(?P<who>great[- ]?grand(?:mother|father)|grand(?:mother|father)|half[- ](?:sister|brother)|mother|"
                 r"father|sister|brother|sibling|aunt|uncle|cousin|niece|nephew|son|daughter|twin|grand(?:son|daughter))s?\b",
                 re.I)
FAMILY_NEG = re.compile(r"\bno (known |significant |relevant |positive )?(family|familial) (history|hx)|"
                        r"family history (was|is|of cancer was) (negative|unremarkable|non-?contributory|not significant)|"
                        r"\bdenie[sd]\b[^.]{0,40}family|without (a |any )?family history", re.I)
CANCER = re.compile(r"((?:[\w'-]+\s+){0,3}(?:cancers?|carcinomas?|sarcomas?|tumou?rs?|leuka?emias?|lymphomas?|melanomas?|"
                    r"blastomas?|gliomas?|myelomas?|malignanc(?:y|ies)|neoplasms?|pheochromocytomas?|paragangliomas?|"
                    r"glioblastomas?|astrocytomas?|mesotheliomas?))", re.I)
AGE = re.compile(r"\b(?:at|aged|age|diagnosed at)\s+(?:the\s+)?(?:age\s+)?(?:of\s+)?(\d{1,2})\b|\b(\d{1,2})[- ]?(?:years?|yrs?|y)"
                 r"[- ]?(?:old|of age)?\b|in (?:his|her|their) (?:early |mid |late )?(\d)0s", re.I)
FEMALE = re.compile(r"mother|sister|aunt|niece|daughter|grandmother", re.I)
MALE = re.compile(r"father|brother|uncle|nephew|\bson\b|grandfather", re.I)


@lru_cache(maxsize=None)
def table(name: str) -> tuple[dict, ...]:
    return tuple(resource(name))


def under(ont, t, roots) -> bool:
    return bool(set(ont.ancestors(t)) & set(roots))


def side_of(relative: str) -> str:
    rel = (relative or "").lower()
    if re.search(r"maternal|mother'?s", rel) or rel.strip() == "mother":
        return "maternal"
    if re.search(r"paternal|father'?s", rel) or rel.strip() == "father":
        return "paternal"
    return ""


def sex_of(relative: str) -> str:
    rel = re.sub(r"(mother|father)'?s\s+", "", (relative or "").lower())
    return "female" if FEMALE.search(rel) else "male" if MALE.search(rel) else ""


def degree_of(relative: str) -> int | None:
    rel = (relative or "").lower()
    if re.search(r"(mother|father)'?s\s+(sister|brother|mother|father)", rel):
        return 2
    return degree(rel)


def _age_of(text: str):
    m = AGE.search(text)
    if not m:
        return None
    if m.group(3):
        return float(m.group(3)) * 10 + 5
    v = float(m.group(1) or m.group(2))
    return v if 0 < v < 110 else None


def relatives_from_text(text: str) -> list[dict]:
    out = []
    for sent in re.split(r"(?<=[.;])\s+|\n+", text or ""):
        if FAMILY_NEG.search(sent):
            continue
        hits, pending = list(REL.finditer(sent)), []
        for i, m in enumerate(hits):
            clause = sent[m.end():hits[i + 1].start() if i + 1 < len(hits) else len(sent)]
            who = " ".join(x for x in (m.group("side"), m.group("poss") and m.group("poss") + "'s", m.group("who")) if x)
            cancers = [c for c in CANCER.findall(clause) if not re.search(r"benign|no |without|negative", c, re.I)]
            if not cancers:
                if re.fullmatch(r"\s*(,|and|or|&|as well as|,\s*and)\s*(his|her|their|the patient's)?\s*", clause, re.I):
                    pending.append(who)
                continue
            terms = list(dict.fromkeys(t for t in (tumour_term(c, c) for c in cancers) if t))
            if not terms:
                continue
            age = _age_of(clause)
            for name in pending + [who]:
                out.append({"relative": name.lower(), "degree": degree_of(name), "sibling": bool(re.search(r"sister|brother|sibling", name, re.I)),
                            "side": side_of(name), "sex": sex_of(name), "terms": terms, "age": age, "evidence": sent.strip()[:200]})
            pending = []
    return out


def with_side(rel: list[dict]) -> list[dict]:
    return [{**x, "side": x.get("side") or side_of(x.get("relative", "")), "sex": x.get("sex") or sex_of(x.get("relative", "")),
             "degree": x["degree"] if x.get("degree") is not None else degree_of(x.get("relative", ""))} for x in rel]


def _count(word: str) -> int:
    w = word.lower().strip()
    return int(w) if w.isdigit() else WORDS.get(w, 0)


def polyp_counts(text: str) -> dict:
    return {"adenomas": max((_count(m.group(1)) for m in ADENOMA.finditer(text or "")), default=0),
            "hamartomatous": max((_count(m.group(1)) for m in JUVENILE.finditer(text or "")), default=0)}


def primaries(ont, tumours: list[str]) -> list[str]:
    # one tumour per organ or tumour group (sarcomas, nervous system, blood); bare 'carcinoma' or 'sarcoma' is skipped
    sites = [set(x["hpo"].split(";")) for x in table("population_cancers.tsv") if x["hpo"]]
    out, seen = [], set()
    for t in tumours:
        anc = set(ont.ancestors(t))
        if t in GENERIC or not anc & set(MALIGNANT):
            continue
        key = next((("group", g) for g, roots in GROUPS if anc & set(roots)), None) or \
            next((("site", i) for i, x in enumerate(sites) if x & anc), ("term", t))
        if key not in seen:
            seen.add(key)
            out.append(t)
    return out


def patient_rules(ont, present: list[str], tumours: list[str], age, text: str, rel: list[dict]) -> list[dict]:
    out = []
    prim = primaries(ont, tumours)
    if len(prim) >= 2 and (PRIMARY_CUE.search(text) or (age is not None and age < 18)):
        out.append({"rule": "Two or more primary cancers", "genes": [], "source": HAMPEL,
                    "reason": ", ".join(ont.name(t) for t in prim) + " in the same person"})
    if any(under(ont, t, ("HP:0003002",)) for t in tumours) and BILATERAL.search(text):
        out.append({"rule": "Bilateral breast cancer", "genes": ["BRCA1", "BRCA2", "PALB2", "TP53", "CHEK2"],
                    "source": NCCN_HBOC, "reason": "breast cancer in both breasts"})
    for name, genes, src, groups in PAIRS:
        hit = [label for label, roots in groups if any(under(ont, t, roots) for t in present)]
        if len(hit) >= 2:
            out.append({"rule": name, "genes": genes, "source": src, "reason": " and ".join(hit)})
    pc = polyp_counts(text)
    if pc["adenomas"] >= 10 or any(under(ont, t, ("HP:0005227",)) for t in present):
        out.append({"rule": "10 or more colorectal adenomas", "genes": ["APC", "MUTYH", "POLE", "POLD1", "NTHL1", "MSH3"],
                    "source": NCCN_CRC, "reason": f"{pc['adenomas'] or 'polyposis'} adenomas"})
    if pc["hamartomatous"] >= 2 or any(under(ont, t, ("HP:0004390", "HP:0004784")) for t in present):
        out.append({"rule": "Multiple hamartomatous or juvenile polyps", "genes": ["STK11", "SMAD4", "BMPR1A", "PTEN"],
                    "source": JPS_PJS, "reason": f"{pc['hamartomatous'] or 'hamartomatous polyposis'} polyps"})
    if age is not None and age < 18:
        out += jongmans(ont, present, tumours, prim, rel, text)
    return out


def jongmans(ont, present, tumours, prim, rel, text) -> list[dict]:
    out = []
    specific = sorted({name for t in tumours for h, name in JONGMANS_TUMOURS.items() if under(ont, t, (h,))})
    if specific:
        out.append({"rule": "Childhood: tumour type that suggests a predisposition", "genes": [], "source": JONGMANS,
                    "reason": ", ".join(specific)})
    if len(prim) >= 2:
        out.append({"rule": "Childhood: second malignancy", "genes": [], "source": JONGMANS,
                    "reason": ", ".join(ont.name(t) for t in prim)})
    feats = sorted({name for t in present for h, name in JONGMANS_FEATURES.items() if under(ont, t, (h,))})
    if CONSANGUINITY.search(text) and "consanguineous parents" not in feats:
        feats.append("consanguineous parents")
    if feats:
        out.append({"rule": "Childhood: features of a predisposition syndrome", "genes": [], "source": JONGMANS,
                    "reason": ", ".join(feats)})
    if (m := TOXICITY.search(text)):
        out.append({"rule": "Childhood: excessive treatment toxicity", "genes": [], "source": JONGMANS, "reason": m.group(0)})
    young = [x for x in rel if x.get("degree") in (1, 2) and x.get("age") is not None and x["age"] < 45]
    sides = [x.get("side") or "" for x in young]
    if any(sides.count(s) >= 2 for s in ("maternal", "paternal")) or (len(young) >= 2 and not any(sides)):
        out.append({"rule": "Childhood: relatives with cancer before 45", "genes": [], "source": JONGMANS,
                    "reason": "; ".join(f"{x['relative'] or 'relative'} at {x['age']:g}" for x in young)})
    return out


def relatives(c, family: list[dict] | None = None) -> list[dict]:
    # relatives entered with the case (oncology.family_meta), else read from the note
    if family:
        return with_side(family)
    return relatives_from_text((c.meta or {}).get("history") or "")


def _age_sex(c):
    age = _age(c)
    return (None if age != age else age), str((c.meta or {}).get("sex") or "").lower()


def assess(r, c, ref: dict, family: list[dict] | None = None) -> dict:
    # adds the whole-patient criteria to oncology.referral's result; meeting one raises the level like the other rules
    age, sex = _age_sex(c)
    text = (c.meta or {}).get("history") or ""
    present = [t for t in map(r.ont.resolve, c.present) if t]
    tumours, rel = tumour_findings(r, c), relatives(c, family)
    whole = patient_rules(r.ont, present, tumours, age, text, rel)
    ref.update(patient_rules=whole, relatives=rel)
    if whole:
        ref["refer"] = True
        if ref["level"] in ("low", "possible"):
            ref["level"] = "germline review suggested"
    return ref
