from __future__ import annotations

import csv
import json
import random
import re
from collections import defaultdict
from pathlib import Path

from . import oncology as on
from .model import Case, Finding, Status

MORPHOLOGY = [
    (r"adrenal cortical|adrenocortical", "HP:0006744"), (r"choroid plexus (carcinoma|tumou?r)", "HP:0030392"),
    (r"choroid plexus papilloma", "HP:0200022"), (r"osteosarcoma", "HP:0002669"), (r"rhabdomyosarcoma", "HP:0002859"),
    (r"leiomyosarcoma", "HP:0100243"), (r"liposarcoma", "HP:0012034"), (r"fibrosarcoma", "HP:0100244"),
    (r"ewing", "HP:0012254"), (r"chondrosarcoma", "HP:0006765"), (r"synovial sarcoma", "HP:0012570"),
    (r"angiosarcoma", "HP:0200058"), (r"peripheral nerve sheath|mpnst", "HP:0100697"), (r"sarcoma", "HP:0030448"),
    (r"glioblastoma", "HP:0012174"), (r"astrocytoma", "HP:0009592"), (r"medulloblastoma", "HP:0002885"),
    (r"ependymoma", "HP:0002888"), (r"oligodendroglioma", "HP:0033681"), (r"glioma", "HP:0009733"),
    (r"meningioma", "HP:0002858"), (r"lymphoblastic", "HP:0006721"), (r"chronic lymphocytic", "HP:0005550"),
    (r"myeloid leuk|myelogenous leuk|acute myelo", "HP:0004808"), (r"leuk", "HP:0001909"),
    (r"non-?hodgkin", "HP:0012539"), (r"hodgkin", "HP:0012189"), (r"lymphoma", "HP:0002665"),
    (r"myeloma", "HP:0006775"), (r"myelodysplas", "HP:0002863"), (r"neuroblastoma", "HP:0003006"),
    (r"hepatoblastoma", "HP:0002884"), (r"nephroblastoma|wilms", "HP:0002667"), (r"retinoblastoma", "HP:0009919"),
    (r"melanoma", "HP:0002861"), (r"basal cell", "HP:0002671"), (r"pheochromocytoma", "HP:0002666"),
    (r"paraganglioma", "HP:0002668"), (r"hepatocellular", "HP:0001402"), (r"cholangio", "HP:0030153"),
    (r"phyllodes", "HP:0100013"), (r"in situ", None)]
TOPOGRAPHY = [
    (r"breast", "HP:0003002", "HP:0100013"), (r"lung|bronch", "HP:0030078", "HP:0100526"),
    (r"colon|rect|colorect", "HP:0003003", "HP:0003003"), (r"stomach|gastric", "HP:0033770", "HP:0006753"),
    (r"pancrea", "HP:0006725", "HP:0002894"), (r"prostate", "HP:0012125", "HP:0012125"),
    (r"ovar", "HP:0025318", "HP:0025318"), (r"kidney|renal", "HP:0005584", "HP:0005584"),
    (r"thyroid", "HP:0002890", "HP:0100031"), (r"endometri|corpus uteri|uter", "HP:0012114", "HP:0012114"),
    (r"cervix", "HP:0030079", "HP:0030079"), (r"bladder", "HP:0002862", "HP:0002862"),
    (r"esophag|oesophag", "HP:0011459", "HP:0011459"), (r"liver", "HP:0001402", "HP:0002896"),
    (r"skin", "HP:0002860", "HP:0008069"), (r"brain|cerebr|nervous|spinal", "HP:0100006", "HP:0100006"),
    (r"testi", "HP:0010788", "HP:0010788"), (r"larynx", "HP:0100605", "HP:0100605"),
    (r"bone", "HP:0010622", "HP:0010622"), (r"soft tissue|connective", "HP:0030448", "HP:0030448"),
    (r"adrenal", "HP:0100631", "HP:0100631")]
CARCINOMA = re.compile(r"carcinoma|adenocarcinoma|cancer", re.I)
LFS_SPECTRUM = {"HP:0003002", "HP:0030448", "HP:0002669", "HP:0002859", "HP:0100243", "HP:0012034", "HP:0100244",
                "HP:0012254", "HP:0006765", "HP:0012570", "HP:0200058", "HP:0100697", "HP:0006744", "HP:0030392",
                "HP:0200022", "HP:0012174", "HP:0009592", "HP:0002885", "HP:0002888", "HP:0033681", "HP:0009733",
                "HP:0100006", "HP:0010622"}
LFS = "OMIM:151623"


def tumour_term(morphology: str, topography: str) -> str | None:
    m, t = (morphology or "").lower(), (topography or "").lower()
    if not m and not t:
        return None
    for pat, hpo in MORPHOLOGY:
        if re.search(pat, m):
            if hpo is None:
                break
            return hpo
    if re.search(r"squamous", m) and not re.search(r"lung|esophag|oesophag|cervix|skin", t):
        return "HP:0002860"
    for pat, carcinoma, other in TOPOGRAPHY:
        if re.search(pat, t):
            return carcinoma if CARCINOMA.search(m) or not m else other
    return "HP:0002664"


def _num(x):
    try:
        return float(str(x).strip())
    except ValueError:
        return None


def _key(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", (name or "").lower()).strip("_")


def tp53_columns(header) -> dict:
    keys = {_key(h): h for h in header}
    pick = lambda *names: next((keys[n] for n in names if n in keys), None)
    age = pick("age_at_diagnosis", "age_at_dx", "agediagnosis") or next(
        (h for k, h in keys.items() if "age" in k and "diag" in k), None)
    return {"individual": pick("individual_id"), "code": pick("individual_code"), "family": pick("family_id"),
            "role": pick("familycase"), "degree": pick("familycase_group"), "sex": pick("sex"),
            "carrier": pick("germline_carrier"), "class": pick("class"), "pubmed": pick("pubmedlink", "pubmed", "ref_id"),
            "topography": pick("topography", "short_topo"), "morphology": pick("morphology"), "age": age}


def load_tp53(path, log=print) -> list[dict]:
    text = Path(path).read_text(encoding="utf-8-sig", errors="replace").splitlines()
    reader = csv.DictReader(text, delimiter="\t" if text and text[0].count("\t") > text[0].count(",") else ",")
    col = tp53_columns(reader.fieldnames or [])
    log("[tp53] columns: " + ", ".join(f"{k}={v}" for k, v in col.items()))
    missing = [k for k in ("individual", "family", "carrier", "morphology", "topography", "age") if not col[k]]
    if missing:
        log(f"[tp53] warning: no column found for {', '.join(missing)}")
    get = lambda row, k: (row.get(col[k]) or "").strip() if col[k] else ""
    people = defaultdict(lambda: {"tumours": []})
    n_rows = n_age = n_generic = 0
    for row in reader:
        n_rows += 1
        p = people[get(row, "individual") or f"{get(row, 'family')}:{get(row, 'code')}"]
        p.update(family=get(row, "family"), role=get(row, "role"), degree=get(row, "degree"), sex=get(row, "sex").lower(),
                 carrier=get(row, "carrier").lower(), cls=get(row, "class"),
                 pmids=sorted(set(p.get("pmids", [])) | set(re.findall(r"(\d{6,9})", get(row, "pubmed")))))
        term = tumour_term(get(row, "morphology"), get(row, "topography"))
        if term:
            age = _num(get(row, "age"))
            n_age += age is not None
            n_generic += term == "HP:0002664"
            p["tumours"].append({"hpo": term, "age": age, "site": get(row, "topography"), "type": get(row, "morphology")})
    n_t = sum(len(p["tumours"]) for p in people.values())
    log(f"[tp53] {n_rows} rows, {len(people)} individuals, {n_t} tumours: {n_age} with an age at diagnosis, "
        f"{n_generic} only mapped to 'Neoplasm'")
    fam = defaultdict(list)
    for pid, p in people.items():
        fam[p["family"]].append(pid)
    out = []
    for pid, p in people.items():
        if not p["tumours"] or not re.match(r"confirmed|obligat", p["carrier"]):
            continue
        relatives = [people[q] for q in fam[p["family"]] if q != pid]
        kin = [relative_meta(p, q) for q in relatives if q["tumours"]]
        c = Case(f"TP53:{pid}", [Finding(t, Status.PRESENT) for t in dict.fromkeys(x["hpo"] for x in p["tumours"])],
                 truth=[LFS], genes=["TP53"], source_pmids=[f"PMID:{x}" for x in p["pmids"]],
                 meta={"age": min((x["age"] for x in p["tumours"] if x["age"] is not None), default=None),
                       "sex": p["sex"], "family": kin})
        out.append({"case": c, "family": p["family"], "proband": p["role"].lower().startswith("proband"),
                    "class": p["cls"], "tumours": p["tumours"], "chompret": chompret(p, relatives),
                    "relatives_with_tumour": sum(bool(q["tumours"]) for q in relatives), "relatives": kin})
    return out


def _degree_of(text: str) -> int | None:
    t = (text or "").lower()
    for pat, d in ((r"\b(1|first)", 1), (r"\b(2|second)", 2), (r"\b(3|third)", 3)):
        if re.search(pat, t):
            return d
    return on.degree(t)


def relative_meta(p, q) -> dict:
    proband = lambda x: (x.get("role") or "").lower().startswith("proband")
    if proband(p):
        d, sib = _degree_of(q.get("degree")) or on.degree(q.get("role")), bool(re.search(r"brother|sister|sib", q.get("role") or "", re.I))
    elif proband(q):
        d, sib = _degree_of(p.get("degree")) or on.degree(p.get("role")), bool(re.search(r"brother|sister|sib", p.get("role") or "", re.I))
    else:
        d, sib = None, False
    ages = [t["age"] for t in q["tumours"] if t["age"] is not None]
    return {"degree": d, "sibling": sib, "terms": list(dict.fromkeys(t["hpo"] for t in q["tumours"])),
            "age": min(ages) if ages else None, "tumours": q["tumours"],
            "relative": (q.get("role") or "") if proband(p) else "", "sex": {"f": "female", "m": "male"}.get((q.get("sex") or "")[:1], "")}


def _close(rel) -> bool:
    d = (rel.get("degree") or "").lower()
    return bool(re.search(r"\b(1|2|first|second)|proband", d)) or not d


def chompret(p, relatives) -> bool:
    return bool(chompret_reason(p, relatives))


def chompret_reason(p, relatives) -> str:
    ts = p["tumours"]
    spectrum = [t for t in ts if t["hpo"] in LFS_SPECTRUM]
    early = [t for t in spectrum if t["age"] is not None and t["age"] < 46]
    ages = [t["age"] for t in ts if t["age"] is not None]
    if any(t["hpo"] in ("HP:0006744", "HP:0030392", "HP:0200022") for t in ts):
        return "adrenocortical carcinoma or choroid plexus tumour, at any age"
    if any(t["hpo"] == "HP:0003002" and t["age"] is not None and t["age"] < 31 for t in ts):
        return "breast cancer before 31"
    if len(ts) >= 2 and len(spectrum) >= 2 and any(t["hpo"] != "HP:0003002" for t in ts) and ages and min(ages) < 46:
        return "two or more Li-Fraumeni tumours, the first before 46"
    if early:
        breast = any(t["hpo"] == "HP:0003002" for t in early)
        for q in relatives:
            hits = [t for t in q["tumours"] if t["hpo"] in LFS_SPECTRUM and not (breast and t["hpo"] == "HP:0003002")]
            if _close(q) and hits and (any(t["age"] is not None and t["age"] < 56 for t in hits) or len(q["tumours"]) >= 2):
                return "a Li-Fraumeni tumour before 46 and a first- or second-degree relative with one before 56 or with several tumours"
    return ""


def iter_json_array(path, chunk=1 << 20):
    dec, buf, started = json.JSONDecoder(), "", False
    with open(path, encoding="utf-8") as f:
        while True:
            data = f.read(chunk)
            buf += data
            if not started:
                buf = buf.lstrip()
                if not buf:
                    if not data:
                        return
                    continue
                if buf[0] != "[":
                    yield from (json.loads(line) for line in (buf + f.read()).splitlines() if line.strip())
                    return
                buf, started = buf[1:], True
            while True:
                buf = buf.lstrip().lstrip(",").lstrip()
                if not buf or buf[0] == "]":
                    break
                try:
                    obj, end = dec.raw_decode(buf)
                except json.JSONDecodeError:
                    break
                yield obj
                buf = buf[end:]
            if not data:
                return


def _age_years(age):
    if isinstance(age, (int, float)):
        return float(age)
    unit = {"year": 1, "month": 1 / 12, "week": 1 / 52, "day": 1 / 365, "hour": 1 / 8760}
    try:
        return round(sum(float(v) * unit.get(str(u).rstrip("s"), 0) for v, u in age), 1)
    except (TypeError, ValueError):
        return None


def pmc_patients(path):
    for x in iter_json_array(path):
        yield {"id": f"pmcp:{x.get('patient_uid')}", "pmid": str(x.get("PMID") or ""), "pmcid": "",
               "title": x.get("title") or "", "text": x.get("patient") or "", "age": _age_years(x.get("age")),
               "sex": {"M": "male", "F": "female"}.get(x.get("gender")), "source": "pmc-patients"}


def _col(df, *names):
    low = {c.lower(): c for c in df.columns}
    return next((low[n] for n in names if n in low), None)


def _str(v) -> str:
    return "" if v is None or (isinstance(v, float) and v != v) else str(v).strip()


def _multicare_rows(folder):
    import pandas as pd
    folder = Path(folder)
    read = lambda name: pd.read_parquet(folder / f"{name}.parquet") if (folder / f"{name}.parquet").exists() else (
        pd.read_csv(folder / f"{name}.csv") if (folder / f"{name}.csv").exists() else None)
    cases, meta = read("cases"), read("metadata")
    info = {}
    if meta is not None and "article_metadata" in meta.columns:
        for art, m in zip(meta["article_id"], meta["article_metadata"]):
            info[_str(art)] = dict(m or {})
    elif meta is not None:
        art = _col(meta, "article_id", "pmcid")
        for row in meta.to_dict("records"):
            info[_str(row.get(art))] = {k.lower(): v for k, v in row.items()}
    if "cases" in cases.columns:
        for art, xs in zip(cases["article_id"], cases["cases"]):
            for x in (xs if xs is not None else []):
                yield _str(art), dict(x), info.get(_str(art), {})
    else:
        art = _col(cases, "article_id", "pmcid")
        for row in cases.to_dict("records"):
            x = {k.lower(): v for k, v in row.items()}
            yield _str(row.get(art)), x, info.get(_str(row.get(art)), {})


def multicare(folder):
    for art, x, m in _multicare_rows(folder):
        sex = _str(x.get("gender") or x.get("sex")).lower()
        pmid = _str(m.get("pmid")).split(".")[0]
        yield {"id": f"multicare:{_str(x.get('case_id') or x.get('patient_id')) or art}",
               "pmid": pmid if pmid.isdigit() else "", "pmcid": _str(m.get("pmcid")) or (art if art.startswith("PMC") else ""),
               "title": _str(m.get("title")), "text": _str(x.get("case_text") or x.get("text")),
               "age": _num(_str(x.get("age"))) if _str(x.get("age")) else None,
               "sex": "male" if sex.startswith("m") else "female" if sex.startswith("f") else None, "source": "multicare"}


ALIASES = [
    ("Li-Fraumeni", r"li[- ]?fraumeni", r"^li-fraumeni"),
    ("Lynch", r"lynch syndrome|hereditary non-?polyposis colo|\bhnpcc\b", r"^lynch syndrome|hereditary nonpolyposis|^muir-torre"),
    ("CMMRD", r"constitutional mismatch repair|\bcmmrd\b|biallelic mismatch repair", r"mismatch repair cancer syndrome"),
    ("Muir-Torre", r"muir[- ]torre", r"^muir-torre|^lynch syndrome"),
    ("FAP", r"familial adenomatous polyposis|\bfap\b|adenomatous polyposis coli|gardner'?s? syndrome|mutyh[- ]associated polyposis",
     r"adenomatous polyposis|desmoid disease"),
    ("Peutz-Jeghers", r"peutz[- ]jeghers", r"^peutz-jeghers"),
    ("Juvenile polyposis", r"juvenile polyposis", r"juvenile polyposis|polyposis syndrome, hereditary mixed"),
    ("Cowden", r"cowden|pten hamartoma|bannayan", r"^cowden"),
    ("VHL", r"von hippel[- ]lindau|\bvhl (syndrome|disease)", r"^von hippel-lindau"),
    ("NF1", r"neurofibromatosis,? type (1|i)\b|neurofibromatosis[- ]1\b|\bnf-?1\b|von recklinghausen",
     r"^neurofibromatosis, type 1|^neurofibromatosis-noonan|^watson syndrome|neurofibromatosis, familial spinal"),
    ("NF2", r"neurofibromatosis,? type (2|ii)\b|neurofibromatosis[- ]2\b|\bnf-?2\b", r"^neurofibromatosis, type ii"),
    ("Schwannomatosis", r"schwannomatosis", r"^schwannomatosis"),
    ("Gorlin", r"gorlin|nevoid basal cell carcinoma|basal cell nevus syndrome", r"^basal cell nevus syndrome"),
    ("MEN1", r"multiple endocrine neoplasia,? type (1|i)\b|\bmen-? ?1\b|wermer", r"^multiple endocrine neoplasia 1|multiple endocrine neoplasia, type iv"),
    ("MEN2", r"multiple endocrine neoplasia,? type (2|ii)|\bmen-? ?2[ab]?\b|sipple", r"^multiple endocrine neoplasia ii|multiple endocrine neoplasia, type iib|thyroid carcinoma, familial medullary"),
    ("Carney complex", r"carney complex", r"^carney complex|^myxoma, intracardiac"),
    ("Tuberous sclerosis", r"tuberous sclerosis", r"^tuberous sclerosis|^lymphangioleiomyomatosis"),
    ("Beckwith-Wiedemann", r"beckwith[- ]wiedemann", r"^beckwith-wiedemann"),
    ("DICER1", r"\bdicer1\b|pleuropulmonary blastoma", r"^pleuropulmonary blastoma|^goiter, multinodular 1|embryonal, 2|lung cysts, overgrowth"),
    ("Fanconi anemia", r"fanconi'?s? an(a)?emia", r"^fanconi anemia"),
    ("Bloom", r"bloom'?s? syndrome", r"^bloom syndrome"),
    ("Werner", r"werner'?s? syndrome", r"^werner syndrome"),
    ("Rothmund-Thomson", r"rothmund[- ]thomson", r"^rothmund-thomson|^baller-gerold"),
    ("Xeroderma pigmentosum", r"xeroderma pigmentosum", r"^xeroderma pigmentosum"),
    ("Ataxia-telangiectasia", r"ataxia[- ]telangiectasia", r"^ataxia-telangiectasia"),
    ("Nijmegen breakage", r"nijmegen breakage", r"^nijmegen breakage"),
    ("Dyskeratosis congenita", r"dyskeratosis congenita", r"^dyskeratosis congenita"),
    ("HDGC", r"hereditary diffuse gastric", r"gastric cancer, hereditary diffuse"),
    ("HBOC", r"hereditary breast (and|&) ovarian|\bhboc\b|\bbrca ?[12][- ](mutation|positive|associated|carrier)",
     r"breast-ovarian cancer, familial|familial breast-ovarian"),
    ("Heritable retinoblastoma", r"(hereditary|bilateral|heritable|familial) retinoblastoma", r"^retinoblastoma$"),
    ("BAP1", r"bap1", r"^tumor predisposition syndrome$|^melanoma, uveal, susceptibility to, 2"),
    ("Rhabdoid predisposition", r"rhabdoid tumou?r predisposition|\bsmarcb1\b|\bsmarca4\b", r"^rhabdoid tumor predisposition"),
    ("Birt-Hogg-Dube", r"birt[- ]hogg[- ]dub", r"^birt-hogg-dube"),
    ("HLRCC", r"hereditary leiomyomatosis and renal|\bhlrcc\b|fumarate hydratase", r"^hereditary leiomyomatosis|^fumarase deficiency"),
    ("Hereditary PGL/PCC", r"hereditary paraganglioma|paraganglioma[- ]ph(a)?eochromocytoma syndrome|\bsdh[abcd]\b|\bsdhaf2\b",
     r"^paragangliomas|^carney-stratakis"),
    ("Familial melanoma", r"familial (malignant |cutaneous )?melanoma|\bcdkn2a\b|melanoma[- ]astrocytoma|\bfamm\b",
     r"melanoma, cutaneous malignant, susceptibility|^melanoma-astrocytoma|^melanoma-pancreatic"),
]
GENE_WORD = re.compile(r"\b(" + "|".join(sorted(on.CPS_GENES, key=len, reverse=True)) + r")\b")
MUTATION = re.compile(r"mutat|variant|pathogenic|deletion|germline|frameshift|nonsense|splice|carrier", re.I)


def alias_truth(r) -> dict[str, list[str]]:
    names = r.db.names
    return {label: sorted(d for d in r.diseases if re.search(kb, names[d], re.I)) for label, _, kb in ALIASES}


# labels that a gene name alone can give. In a tumour paper's title a gene name usually describes the tumour ("SMARCA4-
# deficient thoracic tumour", "somatic DICER1 mutation"), so the title must also say the change is inherited.
GENE_ONLY = {"DICER1": r"\bdicer1\b", "BAP1": r"bap1", "Rhabdoid predisposition": r"\bsmarcb1\b|\bsmarca4\b",
             "HLRCC": r"fumarate hydratase", "Hereditary PGL/PCC": r"\bsdh[abcd]\b|\bsdhaf2\b",
             "Familial melanoma": r"\bcdkn2a\b"}
# gene words that can give a label without that check, but not when the title calls the change somatic or absent
GENE_WORDS = {**GENE_ONLY, "HBOC": r"\bbrca ?[12]\b", "NF1": r"\bnf-?1\b", "NF2": r"\bnf-?2\b"}
INHERITED = re.compile(r"germ-?line|syndrome|hereditary|heritable|familial|inherited|predispos|kindred|famil(y|ies)|"
                       r"sibling|twins|carrier|constitutional", re.I)
NOT_INHERITED = re.compile(r"somatic|wild-?type|sporadic|negative (for )?\S*\s?(mutation|variant)|"
                           r"(without|no) \S*\s?(hotspot )?(mutation|variant)", re.I)
NOT_THE_SYNDROME = re.compile(r"not associated with|without (a |an )?(known )?(hereditary|familial|genetic) syndrome", re.I)


def title_label(title: str, truth) -> str | None:
    # the one syndrome a case report's title names, or None (no syndrome, several, or the change is not inherited)
    if NOT_THE_SYNDROME.search(title):
        return None
    hits = []
    for lab, txt, _ in ALIASES:
        if not (re.search(txt, title, re.I) and truth.get(lab)):
            continue
        gene = GENE_WORDS.get(lab)
        by_gene = gene and not re.search(txt, re.sub(gene, " ", title, flags=re.I), re.I)
        if by_gene and (NOT_INHERITED.search(title) and not re.search(r"germ-?line", title, re.I)
                        or lab in GENE_ONLY and not INHERITED.search(title)):
            continue
        hits.append(lab)
    return hits[0] if len(set(hits)) == 1 else None


def label(rec, truth) -> str | None:
    return title_label(rec["title"], truth)


def mentions_cps(rec) -> bool:
    blob = rec["title"] + "\n" + rec["text"]
    return (bool(GENE_WORD.search(blob)) or any(re.search(txt, blob, re.I) for _, txt, _ in ALIASES)
            or bool(ABBREV.search(blob) or EPONYM.search(blob)))


def other_tumour(rec) -> bool:
    # a tumour note that names no syndrome or predisposition gene
    return bool(on.NAME.search(rec["title"])) and not mentions_cps(rec)


# what masking hides for labels whose title pattern also names a tumour: the syndrome words go, the tumour stays
# (a clinician sees "pleuropulmonary blastoma" or "bilateral retinoblastoma" before any diagnosis is made)
MASK = {"DICER1": r"\bdicer1\b(?:[- ](?:tumou?r predisposition )?syndrome)?|pleuropulmonary blastoma familial tumou?r "
                  r"(?:and dysplasia )?syndrome|\bppb[- ]ftds\b",
        "Heritable retinoblastoma": r"\b(hereditary|heritable|familial)\b(?= retinoblastoma)"}


# syndrome abbreviations (capitals only) and eponyms that ALIASES misses, e.g. "TSC", "Birt-Hogg-Dub\u00e9" with en dashes
ABBREV = re.compile(r"\b(?:TSC|BHD|PJS|JPS|XP|LFS|FAP|AFAP|VHL|HLRCC|PHTS|HBOC|CMMRD|BCNS|NBCCS|MEN ?(?:1|2|2A|2B|I|II|IIA|IIB))\b")
DASH = r"[\s\-\u2010-\u2015]*"
EPONYM = re.compile(rf"birt{DASH}hogg{DASH}dub[e\u00e9]|(?:von )?recklinghausen|bourneville|gorlin{DASH}goltz|\bgoltz\b|\bwermer|"
                    rf"\bsipple|\bturcot|bannayan{DASH}riley{DASH}ruvalcaba|nae?void basal{DASH}cell carcinoma syndrome|"
                    rf"basal{DASH}cell nae?vus syndrome|multiple endocrine neoplasia|muir{DASH}torre|\breed(?:'s)? syndrome|"
                    rf"hippel{DASH}lindau", re.I)
# wording that tells a reader the diagnosis is already known; kept in the text, recorded per note
CUES = {"inheritance wording": re.compile(r"\b(?:germ-?line|hereditary|heritable|inherited|autosomal dominant|pathogenic "
                                          r"variant|mutation carrier|predisposition syndrome)\b", re.I),
        "genetic test result": re.compile(r"genetic testing (?:revealed|showed|confirmed|identified)|molecular (?:testing|"
                                          r"analysis) (?:revealed|showed|confirmed)|heterozygous (?:pathogenic )?(?:variant|"
                                          r"mutation)|\bc\.\d+", re.I)}


def mask(text: str) -> str:
    for lab, txt, _ in ALIASES:
        text = re.sub(MASK.get(lab, txt), "[masked]", text, flags=re.I)
    text = EPONYM.sub("[masked]", ABBREV.sub("[masked]", text))
    return GENE_WORD.sub("[masked]", text)
def cues(text: str) -> list[str]:
    # on the unmasked note: what besides the syndrome's own name says the diagnosis is known (a spectrum check: case
    # reports of a diagnosed syndrome describe it more fully than an undiagnosed patient's note would)
    for lab, txt, _ in ALIASES:
        text = re.sub(MASK.get(lab, txt), "[masked]", text, flags=re.I)
    out = ["syndrome abbreviation or eponym"] if ABBREV.search(text) or EPONYM.search(text) else []
    return out + [k for k, r in CUES.items() if r.search(text)]




def genes_mentioned(text: str) -> list[str]:
    out = []
    for sent in re.split(r"(?<=[.;])\s+", text):
        if MUTATION.search(sent):
            out += GENE_WORD.findall(sent)
    return list(dict.fromkeys(out))


def select(records, r, per_label=60, negatives=600, seed=7, min_words=60):
    truth, pos, neg, rng = alias_truth(r), defaultdict(list), [], random.Random(seed)
    seen, n_neg = set(), 0
    for rec in records:
        key = rec.get("pmid") or rec.get("pmcid") or rec["id"]
        if len(rec["text"].split()) < min_words or (rec["id"] in seen):
            continue
        seen.add(rec["id"])
        lab = label(rec, truth)
        if lab:
            pos[lab].append({**rec, "label": lab, "truth": truth[lab], "paper": key})
        elif other_tumour(rec):
            n_neg += 1
            if len(neg) < negatives:
                neg.append({**rec, "label": None, "truth": [], "paper": key})
            elif (j := rng.randrange(n_neg)) < negatives:
                neg[j] = {**rec, "label": None, "truth": [], "paper": key}
    out = []
    for lab in sorted(pos):
        xs = sorted(pos[lab], key=lambda x: x["id"])
        rng.shuffle(xs)
        out += xs[:per_label]
    return out + sorted(neg, key=lambda x: x["id"])


def note_case(rec, ont, ext, names) -> Case:
    from .intake import parse_case
    from .markers import read as tumour_markers
    obj = {"case_id": rec["id"].replace(":", "_"), "note_text": mask(rec["text"]), "policy": "open"}
    if rec.get("age") is not None and 0 <= rec["age"] < 120:
        obj["age"] = rec["age"]
    if rec.get("sex") in ("male", "female"):
        obj["sex"] = rec["sex"]
    c = parse_case(obj, ont, ext, disease_names=names)
    c.truth, c.source_pmids = list(rec["truth"]), [f"PMID:{rec['pmid']}"] if rec.get("pmid") else []
    c.genes = genes_mentioned(rec["text"])
    c.meta["markers"] = tumour_markers(rec["text"])
    c.meta["cues"] = cues(rec["text"])
    return c
