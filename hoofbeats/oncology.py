from __future__ import annotations

import math
import re
from dataclasses import replace

import numpy as np

CPS_GENES = frozenset("""
AIP AKT1 ALK ANKRD26 APC ATM AXIN2 BAP1 BLM BMPR1A BRCA1 BRCA2 BRIP1 CBL CDC73 CDH1 CDK4 CDKN1B CDKN1C CDKN2A CEBPA
CHEK1 CHEK2 CTC1 CTNNA1 DDB2 DDX41 DICER1 DIS3L2 DKC1 EGLN1 ELANE EPAS1 EPCAM ERCC2 ERCC3 ERCC4 ERCC5 ETV6 EXT1 EXT2
FANCA FANCB FANCC FANCD2 FANCE FANCF FANCG FANCI FANCL FANCM FH FLCN GATA2 GNAS GPC3 GPR101 GREM1 HAX1 HNF1A HOXB13
HRAS IKZF1 JAK2 KIF1B KIT KRAS LIG4 LZTR1 MAX MBD4 MDH2 MEN1 MITF MLH1 MPL MSH2 MSH3 MSH6 MUTYH NBN NF1 NF2 NRAS NTHL1
PALB2 PAX5 PDGFRA PHOX2B PIK3CA PMS2 POLD1 POLE POLH POT1 PRKAR1A PTCH1 PTCH2 PTEN PTPN11 RAD51C RAD51D RB1 RECQL4
REST RET RTEL1 RUNX1 SAMD9 SAMD9L SBDS SDHA SDHAF2 SDHB SDHC SDHD SLC25A11 SMAD4 SMARCA4 SMARCB1 SMARCE1 SRP72 STK11
SUFU TERC TERF2IP TERT TINF2 TMEM127 TP53 TRIM37 TRIP13 TSC1 TSC2 VHL WRN WT1 XPA XPC
""".split())
NAME = re.compile(r"cancer|tumou?r|neoplas|polyposis|carcinoma|leuk(a)?emia|lymphoma|sarcoma|blastoma|paraganglioma|"
                  r"pheochromocytoma|hamartoma|glioma|melanoma|myelodysplastic", re.I)
ALWAYS = re.compile(r"fanconi anemia", re.I)
NEOPLASM = "HP:0002664"
FLAG = 0.014
REFERRAL = {"mean": [-2.93385, -6.38693, -4.21204, 1.67603, 1.40699, 1.82658, 0.165035, 0.953147],
            "sd": [5.13371, 4.52777, 4.6428, 1.14544, 1.17108, 0.636067, 0.371212, 0.211324],
            "coef": [1.66277, -0.110636, -0.931403, -0.28585, -0.148098, 0.841906, 0.339501, -0.143088],
            "intercept": 0.088144, "possible": 0.323854, "suggested": 0.528733, "likely": 0.634949}
# the referral model was fitted on probabilities from the ranker with these settings (results/cancer_sets/flag.md, before
# findings were mixed toward 1 and broader duplicates dropped), so its inputs are always computed with them
REFERRAL_RANKER = {"relevance": 1.0, "most_specific": False, "use_family": False, "use_markers": False}
USE_MARKERS = False
FAMILY_RANKER: dict | None = {"family_weight": 4.0, "family_late": 1.0}
LEVELS = (("likely", "likely"), ("suggested", "germline review suggested"), ("possible", "possible"))


def neoplasm_terms(r) -> frozenset[str]:
    if not hasattr(r, "_neoplasm"):
        r._neoplasm = frozenset(r.ont.descendants(NEOPLASM) | {NEOPLASM})
    return r._neoplasm


def predisposition_diseases(r) -> frozenset[str]:
    if not hasattr(r, "_cps"):
        neo = neoplasm_terms(r)
        r._cps = frozenset(d for d in r.diseases if ALWAYS.search(r.db.names[d]) or (
            any(a.hpo_id in neo for a in r.db.annotations(d))
            and (r.db.disease_genes.get(d, set()) & CPS_GENES or NAME.search(r.db.names[d]))))
    return r._cps


def tumour_findings(r, c) -> list[str]:
    neo = neoplasm_terms(r)
    return sorted({t for t in map(r.ont.resolve, c.present) if t in neo})


def cps_share(r, probs) -> float:
    cps = predisposition_diseases(r)
    return float(sum(p for d, p in zip(r.diseases, probs) if d in cps))


def genes(r, d: str) -> set[str]:
    g = r.db.disease_genes.get(d, set())
    return (g & CPS_GENES) or set(g)


def panel(r, order: list[str], k: int = 10) -> list[str]:
    cps = predisposition_diseases(r)
    return sorted(set().union(*(genes(r, d) for d in order[:k] if d in cps)))


LFS_ENTRIES = r"^adrenocortical carcinoma, pediatric|^papilloma of choroid plexus|^glioma susceptibility 1$"


def family(name: str, gene_set=()) -> str:
    from .cancer_sets import ALIASES
    for label, _, kb in ALIASES:
        if re.search(kb, name, re.I):
            return label
    if set(gene_set) == {"TP53"} and re.search(LFS_ENTRIES, name, re.I):
        return "Li-Fraumeni"
    base = re.sub(r",?\s+(?:type\s+|group\s+|complementation group\s+)?(?:[0-9]+[a-z]?|[ivx]+[ab]?)$", "", name.split(";")[0], flags=re.I)
    return base.strip(" ,") or name


def panel_groups(r, order: list[str], k: int = 10) -> list[dict]:
    cps, groups, seen = predisposition_diseases(r), {}, set()
    for d in order[:k]:
        if d not in cps:
            continue
        gs = genes(r, d)
        new = sorted(gs - seen)
        seen |= set(new)
        g = groups.setdefault(family(r.db.names[d], gs), [])
        g += [x for x in new if x not in g]
    return [{"family": f, "genes": g} for f, g in groups.items() if g]


def spectrum(r, d: str, c, exclude: frozenset[str] = frozenset(), n: int = 6) -> list[dict]:
    neo, has = neoplasm_terms(r), set(tumour_findings(r, c))
    absent = {r.ont.resolve(t) for t in c.absent}
    rows = sorted(((a.hpo_id, a.freq) for a in r.db.annotations(d, exclude) if a.hpo_id in neo and not a.negated),
                  key=lambda x: -x[1])
    return [{"hpo_id": t, "term": r.ont.name(t), "freq": float(f), "present": t in has, "absent": t in absent} for t, f in rows[:n]]


def _age(c):
    try:
        return float(c.meta.get("age"))
    except (TypeError, ValueError):
        return math.nan


def referral(r, c, order: list[str], exclude: frozenset[str] = frozenset(), family: list[dict] | None = None,
             markers: list[dict] | None = None) -> dict:
    from .evaluate import using
    cps = predisposition_diseases(r)
    tum = set(tumour_findings(r, c))
    rest = replace(c, findings=[f for f in c.findings if r.ont.resolve(f.hpo_id) not in tum], genes=[])
    with using(r, **REFERRAL_RANKER):
        probs = r.score(replace(c, genes=[]), exclude).probs
        rest_share = cps_share(r, r.score(rest, exclude).probs) if rest.present else 0.0
    share = cps_share(r, probs)
    top = max((p for d, p in zip(r.diseases, probs) if d in cps), default=0.0)
    first = next((i for i, d in enumerate(order, 1) if d in cps), len(order))
    lg = lambda v: math.log(min(max(v, 1e-6), 1 - 1e-6) / (1 - min(max(v, 1e-6), 1 - 1e-6)))
    age = _age(c)
    x = [lg(share), lg(rest_share), lg(top), math.log1p(first), len(tum), math.log1p(len(c.present)),
         float(age < 18), float(age == age)]
    z = REFERRAL["intercept"] + sum(w * (v - m) / sd for w, v, m, sd in zip(REFERRAL["coef"], x, REFERRAL["mean"], REFERRAL["sd"]))
    score = 1 / (1 + math.exp(-z))
    scope = bool(tum) or share >= FLAG
    level = next((name for key, name in LEVELS if score >= REFERRAL[key]), "low") if scope else "low"
    rules = family_rules(r, c, family) if family else []
    alone = tumour_rules(r, c)
    if (rules or markers or alone) and level in ("low", "possible"):
        level = "germline review suggested"
    return {"score": score, "level": level,
            "refer": bool(rules or markers or alone) or (scope and score >= REFERRAL["suggested"]),
            "share": share, "in_scope": scope, "family_rules": rules, "markers": list(markers or []), "tumour_rules": alone}


def _germline_tumours() -> list[dict]:
    from .data import resource
    if not hasattr(_germline_tumours, "rows"):
        _germline_tumours.rows = resource("germline_tumours.tsv")
    return _germline_tumours.rows


def _dx_age(c) -> float:
    # the age taken as the age at diagnosis: the record's age, else a phenopacket's age at the last encounter (later)
    age = _age(c)
    if age != age:
        age = _num((c.meta or {}).get("age_years"))
    return math.nan if age is None else age


BETHESDA = "Revised Bethesda guidelines (Umar et al., J Natl Cancer Inst 2004)"
MMR = ["MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"]
LYNCH_CRC = ("HP:0003003", "HP:0100743", "HP:0006716", "HP:0031497")       # colon, rectal, HNPCC, mucinous colorectal
LYNCH_OTHER = {"HP:0012114": "endometrial", "HP:0012126": "stomach", "HP:0033770": "stomach", "HP:0031498": "stomach", "HP:0025318": "ovarian", "HP:0006725": "pancreatic",
               "HP:0030409": "renal pelvis", "HP:0100574": "biliary tract", "HP:0012174": "glioblastoma",
               "HP:0006771": "small bowel", "HP:0030410": "sebaceous", "HP:0009720": "sebaceous", "HP:0031525": "keratoacanthoma"}
MSI_HISTOLOGY = ("HP:0031497",)     # mucinous colorectal carcinoma (HPO's signet-ring and lymphocyte terms are not phenotypes)


def _lynch_types(r, terms) -> set[str]:
    out = set()
    for t in terms:
        anc = r.ont.ancestors(t)
        out |= {"colorectal"} if any(a in anc for a in LYNCH_CRC) else set()
        out |= {name for root, name in LYNCH_OTHER.items() if root in anc}
    return out


def bethesda(r, c) -> list[dict]:
    # Revised Bethesda criteria 2 and 3, which need only the patient (1, colorectal cancer before 50, is in
    # germline_tumours.tsv; 4 and 5 need relatives and are in family_rules). They call for tumour MSI or mismatch-repair
    # testing, then germline testing if it is abnormal.
    present = [t for t in map(r.ont.resolve, c.present) if t]
    kinds = _lynch_types(r, present)
    if "colorectal" not in kinds:
        return []
    out, age = [], _dx_age(c)
    if kinds - {"colorectal"}:
        out.append({"rule": "Revised Bethesda: colorectal and another Lynch cancer",
                    "reason": f"colorectal cancer and {', '.join(sorted(kinds - {'colorectal'}))} cancer at any age"})
    hist = sorted({r.ont.name(t) for t in present if any(a in MSI_HISTOLOGY for a in r.ont.ancestors(t))})
    if hist and age == age and age < 60:
        out.append({"rule": "Revised Bethesda: MSI-type histology before 60",
                    "reason": f"colorectal cancer with {', '.join(h.lower() for h in hist)} before 60"})
    return [dict(x, tumour="colorectal cancer", hpo_id="", genes=MMR, syndromes="Lynch", source=BETHESDA) for x in out]


def tumour_rules(r, c) -> list[dict]:
    # the patient's own tumours that guidelines say warrant germline testing on their own (resources/germline_tumours.tsv)
    age, sex = _dx_age(c), str((c.meta or {}).get("sex") or "").lower()
    out, seen = [], set()
    for t in tumour_findings(r, c):
        anc = r.ont.ancestors(t)
        for row in _germline_tumours():
            h = r.ont.resolve(row["hpo_id"])
            below = float(row["younger_than"]) if row["younger_than"].strip() else None
            if not h or h not in anc or (row["sex"].strip() and row["sex"].strip() != sex):
                continue
            if below is not None and not (age == age and age < below):
                continue
            key = (row["tumour"], row["sex"], row["younger_than"])
            if key in seen:
                continue
            seen.add(key)
            when = (f"in a {row['sex'].strip()}" if row["sex"].strip() else
                    f"before {below:g}" if below is not None else "at any age")
            out.append({"rule": f"{row['tumour'].capitalize()} {when}", "tumour": r.ont.name(t), "hpo_id": t,
                        "genes": row["genes"].split(";"), "syndromes": row["syndromes"], "source": row["source"],
                        "reason": f"{r.ont.name(t)} {when} warrants germline testing on its own"})
    return out + bethesda(r, c)


def check(r, c, order: list[str], exclude: frozenset[str] = frozenset(), k: int = 10, family: list[dict] | None = None,
          markers: list[dict] | None = None) -> dict:
    cps, ref = predisposition_diseases(r), referral(r, c, order, exclude, family, markers)
    from .predisposition import assess
    ref = assess(r, c, ref, family)
    return {"cps_share": ref["share"], "flag": ref["refer"], "referral": ref, "tumours": tumour_findings(r, c),
            "diseases": [{"id": d, "name": r.db.names[d], "genes": sorted(genes(r, d)),
                          "spectrum": spectrum(r, d, c, exclude)} for d in order[:k] if d in cps],
            "panel": panel(r, order, k), "panel_groups": panel_groups(r, order, k)}


DEGREES = ((r"great|cousin", 3), (r"half|grand|aunt|uncle|niece|nephew", 2),
           (r"mother|father|parent|brother|sister|sibling|son|daughter|child", 1))


def degree(relative: str) -> int | None:
    return next((d for pat, d in DEGREES if re.search(pat, relative or "", re.I)), None)


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def chompret_check(r, c, family: list[dict], age=None) -> dict:
    from .cancer_sets import LFS_SPECTRUM, chompret_reason, tumour_term
    age = _num(age)

    def spec(t):
        if t in LFS_SPECTRUM:
            return t
        hits = [a for a in r.ont.ancestors(t) if a in LFS_SPECTRUM]
        return max(hits, key=lambda a: len(r.ont.ancestors(a))) if hits else t
    patient = {"tumours": [{"hpo": spec(t), "age": age} for t in tumour_findings(r, c)]}
    rows, relatives = [], []
    for x in family or []:
        cancer, who = str(x.get("cancer") or "").strip(), str(x.get("relative") or "").strip()
        if not cancer:
            continue
        hpo, d = tumour_term(cancer, cancer), degree(who)
        rows.append({"relative": who or "relative", "cancer": cancer, "age": _num(x.get("age")), "degree": d,
                     "term": r.ont.name(hpo) if hpo else None, "lfs": hpo in LFS_SPECTRUM})
        if hpo:
            relatives.append({"degree": f"{d} degree" if d else "unknown",
                              "tumours": [{"hpo": hpo, "age": _num(x.get("age"))}]})
    reason = chompret_reason(patient, [q for q in relatives if q["degree"] != "unknown"])
    return {"met": bool(reason), "reason": reason, "relatives": rows, "patient_age": age,
            "patient_tumours": [r.ont.name(t["hpo"]) for t in patient["tumours"]]}


def family_index(r) -> dict[str, str]:
    fi = getattr(r, "_family_index", None)
    if fi is None:
        fi = {d: family(r.db.names[d], genes(r, d)) for d in r.diseases}
        r._family_index = fi
    return fi


def grouped(r, order: list[str], keep=None) -> list[dict]:
    fi, out, at = family_index(r), [], {}
    for d in order:
        if keep is not None and d not in keep:
            continue
        f = fi.get(d, d)
        if f not in at:
            at[f] = len(out)
            out.append({"family": f, "members": []})
        out[at[f]]["members"].append(d)
    return out


def family_rank(r, order: list[str], truth, keep=None) -> float:
    fi = family_index(r)
    want = {fi[d] for d in truth if d in fi}
    return next((i for i, g in enumerate(grouped(r, order, keep), 1) if g["family"] in want), math.nan)


MARKER_GENES = {"Lynch": ["EPCAM", "MLH1", "MSH2", "MSH6", "PMS2"], "Hereditary PGL/PCC": ["SDHA", "SDHAF2", "SDHB", "SDHC", "SDHD"],
                "Rhabdoid predisposition": ["SMARCA4", "SMARCB1"], "DICER1": ["DICER1"]}


def family_meta(family_history: list[dict]) -> list[dict]:
    from .cancer_sets import tumour_term
    out = []
    for x in family_history or []:
        cancer, who = str(x.get("cancer") or "").strip(), str(x.get("relative") or "").strip()
        hpo = tumour_term(cancer, cancer) if cancer else None
        if hpo:
            out.append({"relative": who, "degree": degree(who), "sibling": bool(re.search(r"brother|sister|sibling", who, re.I)),
                        "terms": [hpo], "age": _num(x.get("age"))})
    return out


LYNCH = ("HP:0003003", "HP:0012114", "HP:0100833", "HP:0100516")
HBOC_ANY = ("HP:0025318", "HP:0002894")
BREAST, PROSTATE = "HP:0003002", "HP:0012125"
RULE_GENES = {"Chompret (Li-Fraumeni)": ["TP53"], "Amsterdam II-style (Lynch)": ["EPCAM", "MLH1", "MSH2", "MSH6", "PMS2"],
              "Revised Bethesda (Lynch)": ["EPCAM", "MLH1", "MSH2", "MSH6", "PMS2"],
              "NCCN-style (hereditary breast and ovarian cancer)": ["BRCA1", "BRCA2", "PALB2", "TP53"]}


def family_rules(r, c, family: list[dict], age=None, tumours: list[dict] | None = None) -> list[dict]:
    from .cancer_sets import LFS_SPECTRUM, chompret_reason
    age = _num(age if age is not None else (c.meta or {}).get("age"))
    under = lambda t, roots: any(a in roots for a in r.ont.ancestors(t))

    def spec(t):
        hits = [a for a in r.ont.ancestors(t) if a in LFS_SPECTRUM]
        return max(hits, key=lambda a: len(r.ont.ancestors(a))) if hits else t
    me = tumours if tumours is not None else [{"hpo": t, "age": age} for t in tumour_findings(r, c)]
    rel = [x for x in family or [] if x.get("terms")]
    close = [x for x in rel if x.get("degree") in (1, 2)]
    people = [[(t["hpo"], t["age"]) for t in me]] + [[(t, x.get("age")) for t in x["terms"]] for x in close]
    out = []
    reason = chompret_reason({"tumours": [dict(t, hpo=spec(t["hpo"])) for t in me]},
                             [{"degree": f"{x['degree']} degree", "tumours": [{"hpo": spec(t), "age": x.get("age")} for t in x["terms"]]}
                              for x in close])
    if reason:
        out.append({"rule": "Chompret (Li-Fraumeni)", "reason": reason})
    lynch = [p for p in people if any(under(t, LYNCH) for t, _ in p)]
    if (len(lynch) >= 3 and any(x.get("degree") == 1 and any(under(t, LYNCH) for t in x["terms"]) for x in close)
            and any(a is not None and a < 50 for p in lynch for t, a in p if under(t, LYNCH))):
        out.append({"rule": "Amsterdam II-style (Lynch)",
                    "reason": "three or more Lynch-spectrum cancers among the patient and close relatives, one in a "
                              "first-degree relative and one before 50"})
    my_crc = [a for t, a in people[0] if "colorectal" in _lynch_types(r, [t])]
    kin = [x for x in close if _lynch_types(r, x["terms"])]
    if my_crc:
        young = any(a is not None and a < 50 for a in my_crc) or any(
            x.get("degree") == 1 and x.get("age") is not None and x["age"] < 50 for x in kin)
        if any(x.get("degree") == 1 for x in kin) and young:
            out.append({"rule": "Revised Bethesda (Lynch)",
                        "reason": "colorectal cancer in the patient and a Lynch-spectrum cancer in a first-degree "
                                  "relative, one of them before 50"})
        elif len(kin) >= 2:
            out.append({"rule": "Revised Bethesda (Lynch)",
                        "reason": "colorectal cancer in the patient and Lynch-spectrum cancers in two or more first- "
                                  "or second-degree relatives"})
    near = [[(t["hpo"], t["age"]) for t in me]] + [[(t, x.get("age")) for t in x["terms"]] for x in rel if x.get("degree") in (1, 2, 3)]
    first = [[(t["hpo"], t["age"]) for t in me]] + [[(t, x.get("age")) for t in x["terms"]] for x in rel if x.get("degree") == 1]
    bp = sum(under(t, (BREAST, PROSTATE)) for p in near for t, _ in p)
    if any(under(t, HBOC_ANY) for p in near for t, _ in p):
        why = "ovarian or pancreatic cancer in the patient or a relative up to third degree"
    elif any(under(t, (BREAST,)) and a is not None and a <= 50 for p in first for t, a in p):
        why = "breast cancer at 50 or younger in the patient or a first-degree relative"
    elif bp >= 3:
        why = "three or more breast or prostate cancers among the patient and relatives up to third degree"
    else:
        why = ""
    if why:
        out.append({"rule": "NCCN-style (hereditary breast and ovarian cancer)", "reason": why})
    return [dict(x, genes=RULE_GENES[x["rule"]]) for x in out]


def print_check(r, x: dict):
    ref = x["referral"]
    tier = {"criteria": "refer (a published criterion)", "pattern": "consider review (most probability on syndromes)",
            "low": "low"}.get(ref.get("tier"), ref["level"])
    print(f"\nCancer predisposition check: {tier} (referral model: {ref['level']}, score {ref['score']:.2f}; "
          f"{x['cps_share']:.0%} of the ranker's probability is on cancer predisposition syndromes)")
    print("   tumours reported: " + (", ".join(r.ont.name(t) for t in x["tumours"]) or "none"))
    print("   syndromes in the top list, with tumour types annotated in HPO (not lifetime risks):")
    for d in x["diseases"]:
        print(f"   - {d['name']} ({d['id']}; {', '.join(d['genes']) or 'no gene'}): "
              + "; ".join(s["term"] + (" (has)" if s["present"] else " (absent)" if s["absent"] else "") for s in d["spectrum"]))
    print(f"   germline genes to consider ({len(x['panel'])}): {', '.join(x['panel']) or 'none'}")
    for rule in ref.get("patient_rules") or []:
        print(f"   whole-patient criterion: {rule['rule']}: {rule['reason']} ({rule['source']})")
    if ref.get("premm5"):
        pm = ref["premm5"]
        print(f"   PREMM5 (Lynch): {pm['probability']:.1%}" + ("" if pm["lynch_cancer"] else " (no Lynch-spectrum cancer, so not used)"))
    if ref.get("expected_yield"):
        y = ref["expected_yield"]
        print(f"   expected germline testing yield: x{y['yield'] / y['prior']:.1f} that of unselected patients with cancer "
              f"({y['prior']:.0%}), from {y['driver']}; as a rate {y['yield']:.0%}, a relative score")


def order_ids(r, scores: np.ndarray) -> list[str]:
    return [r.diseases[i] for i in np.lexsort((np.arange(len(scores)), -scores))]
