# Whole-patient referral rules, syndrome diagnostic criteria, relatives read from notes, carrier-risk evidence and expected yield, added to oncology.referral
from __future__ import annotations

import math
import re
from functools import lru_cache

import numpy as np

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
PREMM5_SRC = ("PREMM5 (Kastrinos et al., J Clin Oncol 2017; appendix equation): test at 2.5% or more; applied here only "
              "with a Lynch-spectrum cancer in the patient or a first- or second-degree relative")
JPS_PJS = "WHO criteria for juvenile polyposis (5 or more juvenile polyps) and Peutz-Jeghers syndrome (2 or more polyps)"

COLORECTAL = ("HP:0003003", "HP:0100743", "HP:0006716", "HP:0031497")
PREMM5_SITES = {"HP:0012114": "endometrial", "HP:0012126": "stomach", "HP:0033770": "stomach", "HP:0025318": "ovary",
                "HP:0006725": "pancreas", "HP:0030409": "urinary tract", "HP:0002862": "urinary tract",
                "HP:0100574": "bile ducts", "HP:0006771": "small intestine", "HP:0100836": "brain",
                "HP:0030410": "sebaceous gland", "HP:0009720": "sebaceous gland"}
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

NF1_CRIT = "NF1 revised diagnostic criteria (Legius et al., Genet Med 2021;23:1506-13): two or more features"
TSC_CRIT = "TSC diagnostic criteria (Northrup et al., Pediatr Neurol 2021;123:50-66): two major, or one major and two minor features"
NF2_CRIT = "NF2-related schwannomatosis criteria (Plotkin et al., Genet Med 2022;24:1967-77): two major, or one major and two minor features"
BHD_CRIT = "Birt-Hogg-Dube criteria (Menko et al., Lancet Oncol 2009;10:1199-206): one major or two minor features"
HLRCC_CRIT = "HLRCC criteria (Menko et al., Fam Cancer 2014;13:637-44): multiple cutaneous leiomyomas, or two minor features"
CARNEY_CRIT = ("Carney complex criteria (Stratakis et al., J Clin Endocrinol Metab 2001;86:4041-6): two major "
               "manifestations")
AT_CRIT = ("ESID registry clinical diagnosis of ataxia-telangiectasia (Seidel et al., J Allergy Clin Immunol Pract "
           "2019;7:1763-70): ataxia and two of telangiectasia, raised alpha-fetoprotein, 7;14 translocation or radiosensitivity, "
           "cerebellar hypoplasia on MRI")
DC_CRIT = ("Dyskeratosis congenita criteria (Vulliamy et al., Blood 2006;107:2680-5): the mucocutaneous triad, or one triad "
           "feature with bone marrow failure and two other somatic features")
HDGC_CRIT = "IGCLC hereditary diffuse gastric cancer testing criteria (Blair et al., Lancet Oncol 2020;21:e386-97)"
JPS_CRIT = ("WHO juvenile polyposis criteria: more than five juvenile polyps of the colorectum, juvenile polyps throughout "
            "the gastrointestinal tract, or any number with a family history")
GORLIN_CRIT = ("Basal cell nevus syndrome criteria (Bree et al., Am J Med Genet A 2011;155A:2091-7): two major and one minor, "
               "or one major and three minor features")
WORDS_MANY = r"multiple|numerous|several|many|innumerable|countless"
MANY = r"\b(?:" + WORDS_MANY + r"|two|three|four|five|six|seven|eight|nine|ten|[2-9]|[1-9]\d{1,2})\s+(?:[\w-]+\s+){0,3}?"
SIX = r"\b(?:" + WORDS_MANY + r"|six|seven|eight|nine|ten|[6-9]|[1-9]\d{1,2})\s+(?:[\w-]+\s+){0,3}?"
CALM_CUE = re.compile(SIX + r"caf[eé]\W*au\W*lait|caf[eé]\W*au\W*lait\s+(?:spots|macules|patches)\s+\(?(?:>|more than)?\s*\d", re.I)
FRECKLE_CUE = re.compile(r"(?:axill|inguin|groin)\w*\s+(?:[\w-]+\s+){0,2}?(?:freckl|lentig)|"
                         r"(?:freckl|lentig)\w*\s+(?:[\w-]+\s+){0,4}?(?:axill|inguin|groin)", re.I)
BCC_CUE = re.compile(MANY + r"(?:basal cell carcinomas|bccs)\b", re.I)
OKC_CUE = re.compile(MANY + r"(?:(?:odontogenic\s+)?keratocysts|(?:jaw|mandibular|maxillary)\s+cysts)\b", re.I)
young = lambda age, text: age is not None and age < 20
LENTIGINES_CUE = re.compile(r"lentigin|spotty (?:skin )?pigmentation", re.I)
PPNAD_CUE = re.compile(r"\bPPNAD\b|pigmented (?:micro)?nodular adrenocortical|micronodular adrenal", re.I)
ACROMEGALY_CUE = re.compile(r"acromegal|growth hormone[- ](?:secreting|producing) (?:pituitary )?adenoma|somatotroph adenoma", re.I)
LCCSCT_CUE = re.compile(r"large[- ]cell calcifying sertoli|\bLCCSCT\b", re.I)
PMS_CUE = re.compile(r"(?:psammomatous )?melanotic schwannoma", re.I)
BREAST_MYXOMA_CUE = re.compile(r"(?:breast|mammary) myxoma|myxoid fibroadenoma|breast myxomatosis", re.I)
DUCTAL_ADENOMA_CUE = re.compile(r"ductal adenoma", re.I)
AT_KARYOTYPE_CUE = re.compile(r"t\(7;\s*14\)|7;\s*14 translocation|radiosensitiv", re.I)


def before_20(words: str):
    # a history such as "jaw cyst excision at the age of 8" in an adult's note
    pat = re.compile(r"(?:" + words + r")[^.;]{0,60}?\b(?:at|aged?)\s+(?:the\s+)?(?:age\s+)?(?:of\s+)?(\d{1,2})\b", re.I)
    return lambda text: any(int(m.group(1)) < 20 for m in pat.finditer(text))


BCC_YOUNG = before_20(r"basal cell carcinoma|\bbcc")
OKC_YOUNG = before_20(r"keratocyst|jaw cyst|(?:mandibular|maxillary) cyst|cysts? (?:of|in) the (?:jaw|mandible|maxilla)")
# feature: (label, HPO roots, roots that do not count for it, text cues that count on their own, condition on the term)
# rule: name, genes, source, major, minor, and the (major, minor) counts that meet it
DIAGNOSTIC = [
    ("NF1: two or more NIH features", ["NF1"], NF1_CRIT,
     [("multiple cafe-au-lait macules", ("HP:0007565",), (), CALM_CUE, None),
      ("axillary or inguinal freckling", ("HP:0000997", "HP:0030052"), (), FRECKLE_CUE, None),
      ("neurofibromas", ("HP:0001067",), (), None, None), ("optic pathway glioma", ("HP:0009734",), (), None, None),
      ("Lisch nodules", ("HP:0009737",), (), None, None),
      ("sphenoid dysplasia or tibial bowing", ("HP:6001124", "HP:0009736", "HP:0002982"), (), None, None)],
     [], [(2, 0)]),
    ("Tuberous sclerosis: major and minor features", ["TSC1", "TSC2"], TSC_CRIT,
     [("hypomelanotic macules", ("HP:0009719",), (), None, None), ("angiofibromas", ("HP:0010615",), (), None, None),
      ("ungual fibromas", ("HP:0100804", "HP:0009724"), (), None, None), ("shagreen patch", ("HP:0009721",), (), None, None),
      ("retinal hamartomas", ("HP:0009594",), (), None, None), ("cortical tubers", ("HP:0009717",), (), None, None),
      ("subependymal nodules", ("HP:0009716",), (), None, None),
      ("subependymal giant-cell astrocytoma", ("HP:0009718",), (), None, None),
      ("cardiac rhabdomyoma", ("HP:0009729",), (), None, None),
      ("lymphangioleiomyomatosis or angiomyolipomas", ("HP:0012798", "HP:0006772"), (), None, None)],
     [("confetti skin lesions", ("HP:0007449",), (), None, None), ("dental enamel pits", ("HP:0009722",), (), None, None),
      ("multiple renal cysts", ("HP:0005562",), (), None, None)], [(2, 0), (1, 2)]),
    ("NF2-related schwannomatosis: major and minor features", ["NF2"], NF2_CRIT,
     [("vestibular schwannoma", ("HP:0009588",), (), None, None), ("two or more meningiomas", ("HP:0033714",), (), None, None)],
     [("ependymoma", ("HP:0002888",), (), None, None), ("single meningioma", ("HP:0002858",), ("HP:0033714",), None, None),
      ("other schwannoma", ("HP:0100008",), ("HP:0009588",), None, None), ("juvenile cataract", ("HP:0001118",), (), None, None)],
     [(2, 0), (1, 2)]),
    ("Birt-Hogg-Dube: fibrofolliculomas, or lung cysts with renal cancer", ["FLCN"], BHD_CRIT,
     [("fibrofolliculomas or trichodiscomas", ("HP:0030436", "HP:0032228"), (), None, None)],
     [("lung cysts or spontaneous pneumothorax", ("HP:0005948", "HP:0032445", "HP:0002108"), (), None, None),
      ("renal cell carcinoma", ("HP:0005584",), (), None, None)], [(1, 0), (0, 2)]),
    ("HLRCC: cutaneous leiomyomas, or uterine leiomyomas with papillary renal cancer", ["FH"], HLRCC_CRIT,
     [("cutaneous leiomyomas", ("HP:0007437", "HP:0007620"), (), None, None)],
     [("uterine leiomyomas", ("HP:0000131",), (), None, None), ("papillary renal cell carcinoma", ("HP:0006766",), (), None, None)],
     [(1, 0), (0, 2)]),
    ("Gorlin: basal cell nevus syndrome features", ["PTCH1", "SUFU", "PTCH2"], GORLIN_CRIT,
     [("basal cell carcinoma before 20 or many", ("HP:0002671",), (), (BCC_CUE.search, BCC_YOUNG), young),
      ("odontogenic keratocyst before 20 or several", ("HP:0010603",), (), (OKC_CUE.search, OKC_YOUNG), young),
      ("palmar or plantar pits", ("HP:0010610", "HP:0010612"), (), None, None),
      ("calcification of the falx cerebri", ("HP:0005462",), (), None, None), ("medulloblastoma", ("HP:0002885",), (), None, None)],
     [("rib anomalies", ("HP:0000772",), (), None, None),
      ("vertebral anomalies, kyphoscoliosis, short 4th metacarpals or postaxial polydactyly",
       ("HP:0003468", "HP:0002414", "HP:0002751", "HP:0010044", "HP:0100259"), (), None, None),
      ("macrocephaly", ("HP:0000256",), (), None, None), ("cleft lip or palate", ("HP:0410030", "HP:0000175"), (), None, None),
      ("ovarian or cardiac fibroma", ("HP:0010618", "HP:0010617"), (), None, None),
      ("lymphomesenteric cysts", ("HP:0030451",), (), None, None),
      ("strabismus, hypertelorism, congenital cataract, glaucoma or coloboma",
       ("HP:0000486", "HP:0000316", "HP:0000519", "HP:0000501", "HP:0000589"), (), None, None)],
     [(2, 1), (1, 3)]),
    ("Carney complex: two major manifestations", ["PRKAR1A"], CARNEY_CRIT,
     [("spotty skin pigmentation (lentigines)", ("HP:0001003", "HP:0032451", "HP:0032454"), (), LENTIGINES_CUE, None),
      ("cutaneous or mucosal myxoma", ("HP:0030428",), (), None, None), ("cardiac myxoma", ("HP:0011672",), (), None, None),
      ("breast myxomatosis", (), (), BREAST_MYXOMA_CUE, None),
      ("primary pigmented nodular adrenocortical disease", ("HP:0001580",), (), PPNAD_CUE, None),
      ("acromegaly from a growth hormone adenoma", ("HP:0011760",), (), ACROMEGALY_CUE, None),
      ("large-cell calcifying Sertoli cell tumour or testicular calcification", ("HP:0012215",), (), LCCSCT_CUE, None),
      ("thyroid carcinoma or multinodular thyroid", ("HP:0002890", "HP:0005987"), ("HP:0002865",), None, None),
      ("psammomatous melanotic schwannoma", (), (), PMS_CUE, None), ("blue nevus", ("HP:0100814",), (), None, None),
      ("breast ductal adenoma", (), (), DUCTAL_ADENOMA_CUE, None), ("osteochondromyxoma", ("HP:0034951",), (), None, None)],
     [], [(2, 0)]),
    ("Ataxia-telangiectasia: ataxia and two supporting findings", ["ATM"], AT_CRIT,
     [("ataxia", ("HP:0001251",), (), None, None)],
     [("telangiectasia", ("HP:0001009",), (), None, None),
      ("raised alpha-fetoprotein", ("HP:0006254",), (), None, None),
      ("chromosome breakage or radiosensitivity", ("HP:0040012", "HP:0010997", "HP:0011133"), (), AT_KARYOTYPE_CUE, None),
      ("cerebellar hypoplasia or atrophy on MRI (atrophy counted too)", ("HP:0001321", "HP:0001272"), (), None, None)],
     [(1, 2)]),
    ("Dyskeratosis congenita: mucocutaneous triad, or one triad feature with marrow failure", ["DKC1", "TERT", "TERC",
                                                                                              "TINF2", "RTEL1"], DC_CRIT,
     [("abnormal skin pigmentation", ("=HP:0001000", "=HP:0000953", "HP:0007427", "HP:0007588", "HP:0001029", "HP:0001070",
                                      "HP:0009123"), (), None, None),
      ("nail dystrophy", ("HP:0001597",), (), None, None), ("oral leukoplakia", ("HP:0002745",), (), None, None),
      ("bone marrow failure", ("HP:0001915", "HP:0001876", "HP:0005528"), (), None, None)],
     [("epiphora", ("HP:0009926",), (), None, None), ("developmental delay", ("HP:0001263",), (), None, None),
      ("pulmonary fibrosis", ("HP:0002206",), (), None, None), ("short stature", ("HP:0004322",), (), None, None),
      ("dental caries or loss", ("HP:0000670", "HP:0006480"), (), None, None),
      ("oesophageal stricture", ("HP:0002043",), (), None, None),
      ("premature greying or hair loss", ("HP:0002216", "HP:0001596"), (), None, None),
      ("hyperhidrosis", ("HP:0000975",), (), None, None), ("cerebellar hypoplasia", ("HP:0001321",), (), None, None),
      ("microcephaly", ("HP:0000252",), (), None, None), ("liver fibrosis or cirrhosis", ("HP:0001395", "HP:0001394"), (), None, None),
      ("hypogonadism", ("HP:0000135",), (), None, None), ("osteoporosis", ("HP:0000939",), (), None, None),
      ("intrauterine growth retardation", ("HP:0001511",), (), None, None)],
     lambda big, small: (len(set(big) - {"bone marrow failure"}) >= 3
                         or (len(set(big) - {"bone marrow failure"}) >= 1 and "bone marrow failure" in big and len(small) >= 2)))]


def _hit(ont, t, roots) -> bool:
    # "=HP:..." counts that term only, not its descendants
    return any(t == r[1:] for r in roots if r.startswith("=")) or under(ont, t, [r for r in roots if not r.startswith("=")])


def features(ont, present, feats, text="", age=None) -> list[str]:
    found = lambda roots, skip: any(_hit(ont, t, roots) and not (skip and under(ont, t, skip)) for t in present)
    cued = lambda cue: cue is not None and any(c(text or "") for c in (cue if isinstance(cue, tuple) else (cue.search,)))
    return [label for label, roots, skip, cue, when in feats
            if (found(roots, skip) and (when is None or when(age, text))) or cued(cue)]


def diagnostic(ont, present, text="", age=None) -> list[dict]:
    out = []
    for name, genes, src, major, minor, enough in DIAGNOSTIC:
        big, small = features(ont, present, major, text, age), features(ont, present, minor, text, age)
        if enough(big, small) if callable(enough) else any(len(big) >= a and len(small) >= b for a, b in enough):
            out.append({"rule": name, "genes": genes, "source": src, "reason": ", ".join(big + small)})
    return out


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


def lynch_types(ont, terms) -> set[str]:
    # colorectal, endometrial and the other Lynch-related sites PREMM5 counts
    out = set()
    for t in terms:
        anc = set(ont.ancestors(t))
        out |= {"colorectal"} if anc & set(COLORECTAL) else set()
        out |= {name for root, name in PREMM5_SITES.items() if root in anc}
    return out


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


SENTENCES = re.compile(r"(?<=[.;])\s+|\n+")
DGC_WORDS = re.compile(r"signet[- ]ring|diffuse[- ]type|diffuse gastric|diffuse(?:ly)? infiltrat|linitis plastica|poorly cohesive", re.I)
GASTRIC = re.compile(r"gastr|stomach", re.I)
MALIGNANT_WORDS = re.compile(r"signet|carcinoma|cancer|tumou?r|malignan|neoplas|linitis", re.I)
LOBULAR = re.compile(r"lobular (?:breast )?(?:carcinoma|cancer)|lobular carcinoma in situ|\bILC\b|\bLCIS\b", re.I)
KIN = re.compile(r"\b(?:mother|father|sister|brother|sibling|aunt|uncle|cousin|niece|nephew|son|daughter|grand\w+|parent)s?\b", re.I)
NEGATED = re.compile(r"\bno\b|\bnot\b|negative|without|denie|unremarkable", re.I)
POLYP = re.compile(r"polyp", re.I)
JUV = re.compile(r"juvenile|hamartom", re.I)
MANY_POLYPS = re.compile(r"(?:numerous|dozens|hundreds|innumerable|countless|carpet\w*|more than (?:[6-9]|\d{2,})|"
                         r"\b(?:[6-9]|\d{2,})\b)\s+(?:[\w-]+\s+){0,4}?polyp", re.I)
UPPER, LOWER = re.compile(r"stomach|gastric|duoden", re.I), re.compile(r"colon|colorectal|rectum|rectal|cecum|cecal|jejun|ileum|ileal|small (?:bowel|intestine)", re.I)


def hdgc(ont, present, tumours, age, text, rel) -> list[dict]:
    # IGCLC 2020 criteria that a note can show; diffuse type is read from the note (signet ring, linitis plastica ...)
    sents = [x for x in SENTENCES.split(text or "") if x.strip()]
    gastric = any(under(ont, t, ("HP:0012126",)) for t in tumours)
    own = [x for x in sents if not KIN.search(x)]
    dgc_sents = [x for x in own if DGC_WORDS.search(x) and MALIGNANT_WORDS.search(x)]
    dgc = any(GASTRIC.search(x) for x in dgc_sents) or (gastric and bool(dgc_sents))
    kin_gastric = [x for x in rel if any(under(ont, t, ("HP:0012126",)) for t in x.get("terms", []))]
    kin_lobular = [x for x in sents if KIN.search(x) and LOBULAR.search(x) and not NEGATED.search(x)]
    lobular = any(under(ont, t, ("HP:0030076",)) for t in present) or any(LOBULAR.search(x) for x in own)
    cleft = any(under(ont, t, ("HP:0000202",)) for t in present) or any(
        under(ont, t, ("HP:0000202",)) for x in rel if x.get("degree") in (1, None) for t in x.get("terms", []))
    why = []
    if dgc and age is not None and age < 50:
        why.append("diffuse-type gastric cancer or signet ring cells before 50")
    if dgc and cleft:
        why.append("diffuse-type gastric cancer with cleft lip or palate in the patient or a first-degree relative")
    if dgc and lobular and (age is None or age < 70):
        why.append("diffuse-type gastric cancer and lobular breast cancer")
    if lobular and BILATERAL.search(text or "") and (age is None or age < 70):
        why.append("bilateral lobular breast cancer before 70")
    if dgc and kin_gastric:
        why.append("diffuse-type gastric cancer and gastric cancer in a relative")
    if dgc and kin_lobular:
        why.append("diffuse-type gastric cancer and lobular breast cancer in a relative")
    return [{"rule": "Hereditary diffuse gastric cancer: IGCLC criteria", "genes": ["CDH1", "CTNNA1"], "source": HDGC_CRIT,
             "reason": "; ".join(why)}] if why else []


def jps(text, rel) -> list[dict]:
    # WHO juvenile polyposis: juvenile (or hamartomatous) polyps, and more than five, in the stomach and the bowel, or a
    # relative with polyps
    sents = [x for x in SENTENCES.split(text or "") if x.strip()]
    histology = [x for x in sents if JUV.search(x) and POLYP.search(x) and not NEGATED.search(x)]
    if not histology:
        return []
    why = []
    if any(MANY_POLYPS.search(x) for x in sents):
        why.append("more than five polyps")
    polyp_sents = [x for x in sents if POLYP.search(x) and not NEGATED.search(x) and not KIN.search(x)]
    if any(UPPER.search(x) for x in polyp_sents) and any(LOWER.search(x) for x in polyp_sents):
        why.append("polyps in the stomach and the bowel")
    if any(KIN.search(x) and POLYP.search(x) and not NEGATED.search(x) for x in sents):
        why.append("a relative with polyps")
    if not why:
        return []
    if any(re.search(r"juvenile", x, re.I) for x in histology):
        return [{"rule": "Juvenile polyposis: WHO criteria", "genes": ["SMAD4", "BMPR1A"], "source": JPS_CRIT,
                 "reason": "juvenile polyps and " + ", ".join(why)}]
    # hamartomatous without "juvenile": Peutz-Jeghers, Cowden or juvenile polyposis
    return [{"rule": "Multiple hamartomatous or juvenile polyps", "genes": ["STK11", "SMAD4", "BMPR1A", "PTEN"],
             "source": JPS_PJS, "reason": "hamartomatous polyps and " + ", ".join(why)}]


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
    out += diagnostic(ont, present, text, age)
    out += hdgc(ont, present, tumours, age, text, rel)
    out += [x for x in jps(text, rel) if x["rule"] not in {y["rule"] for y in out}]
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


PREMM5 = {"MLH1": [-5.325, 0.904, 2.586, 3.183, 1.621, 1.276, 1.560, 0.804, 0.397, -0.0557, 0.0115, -0.0476],
          "MSH2/EPCAM": [-4.427, 0.937, 1.799, 2.593, 1.924, 1.585, 1.337, 0.670, 0.607, -0.0441, 0.0002, -0.0482],
          "MSH6": [-4.675, 0.816, 1.265, -53.205, 1.759, 0.538, 0.545, 0.923, 0.313, -0.0095, 0.0344, -0.0363],
          "PMS2": [-4.913, 0.294, 0.989, -0.354, 0.739, 0.395, -0.002, -0.426, -0.105, -0.0086, 0.0008, -0.0074]}
PREMM5_LIMITS = {("colorectal", 0): (27, 77), ("colorectal", 1): (28, 81), ("colorectal", 2): (30, 85),
                 ("endometrial", 0): (31, 67), ("endometrial", 1): (28, 69), ("endometrial", 2): (34, 70)}
CRC_TWO = re.compile(r"(synchronous|metachronous|two|second|double|multiple)\s+(?:primary\s+)?"
                     r"(colon|colorectal|rectal|colonic)\s+(cancers?|carcinomas?|adenocarcinomas?|tumou?rs?)", re.I)


def premm5(ont, tumours: list[str], age, sex: str, text: str, rel: list[dict]) -> dict | None:
    # probability of a pathogenic variant in MLH1, MSH2/EPCAM, MSH6 or PMS2 (the record's age as age at testing and at
    # diagnosis); needs the patient's age and sex
    if age is None or sex not in ("male", "female"):
        return None
    kinds = lynch_types(ont, tumours)
    other = set(PREMM5_SITES.values()) - {"endometrial"}
    n_crc = sum("colorectal" in lynch_types(ont, [t]) for t in tumours)
    n_crc = 2 if n_crc >= 2 or ("colorectal" in kinds and CRC_TWO.search(text or "")) else int("colorectal" in kinds)
    kin = lambda kind, d: [x for x in rel if x.get("degree") == d and kind in lynch_types(ont, x["terms"])]

    def weighted(kind):
        f, s = len(kin(kind, 1)), len(kin(kind, 2))
        return (1 if f == 1 else 2 if f >= 2 else 0) + (0.5 if s == 1 else 1 if s >= 2 else 0)

    def ages(kind):
        total = 0.0
        groups = [[age] if kind in kinds else [], [x["age"] for x in kin(kind, 1) if x.get("age")],
                  [x["age"] for x in kin(kind, 2) if x.get("age")]]
        for g, values in enumerate(groups):
            if values:
                lo, hi = PREMM5_LIMITS[(kind, g)]
                total += min(max(min(values), lo), hi) - 45
        return total
    other_kin = lambda d: any(lynch_types(ont, x["terms"]) & other for x in rel if x.get("degree") == d)
    v = [1.0, float(sex == "male"), float(n_crc == 1), float(n_crc >= 2), float("endometrial" in kinds),
         float(bool(kinds & other)), weighted("colorectal"), weighted("endometrial"),
         1.0 * other_kin(1) + 0.5 * other_kin(2), ages("colorectal"), ages("endometrial"), min(max(age, 22), 83)]
    lp = {g: sum(b * x for b, x in zip(beta, v)) for g, beta in PREMM5.items()}
    den = 1 + sum(math.exp(x) for x in lp.values())
    genes = {g: math.exp(x) / den for g, x in lp.items()}
    total = sum(genes.values())
    lynch = bool(kinds) or any(lynch_types(ont, x["terms"]) for x in rel if x.get("degree") in (1, 2))
    return {"probability": total, "genes": genes, "test": total >= 0.025 and lynch, "lynch_cancer": lynch,
            "source": PREMM5_SRC}


BANDS = (("lt20", 0, 20), ("a20_34", 20, 35), ("a35_44", 35, 45), ("a45_54", 45, 55), ("a55_64", 55, 65),
         ("a65_74", 65, 75), ("a75_84", 75, 85), ("a85", 85, 200))
SYNDROME_NAMES = {"Li-Fraumeni": r"li-fraumeni|^adrenocortical carcinoma, pediatric|^papilloma of choroid plexus|"
                                 r"^glioma susceptibility 1$",
                  "Lynch": r"lynch syndrome|hereditary nonpolyposis|muir-torre",
                  "HBOC": r"breast-ovarian cancer, familial"}


def _band(age: float) -> str:
    return next(b for b, lo, hi in BANDS if lo <= age < hi)


def _sites(row) -> set[str]:
    return set(row["hpo"].split(";"))


@lru_cache(maxsize=None)
def _risk_rows(gene: str) -> tuple[dict, ...]:
    return tuple(r for r in table("age_risk.tsv") if r["gene"] == gene)


def risk_genes() -> list[str]:
    return sorted({r["gene"] for r in table("age_risk.tsv")})


def population_share(ont, hpo: set[str], age: float) -> float:
    # this site's share of all new cancers at this age (SEER Table 1.10)
    rows = table("population_cancers.tsv")
    b = _band(age)
    total = float(rows[0]["cases"]) * float(rows[0][b])
    for x in rows[1:]:
        if _sites(x) & hpo or any(set(ont.ancestors(h)) & _sites(x) for h in hpo):
            return float(x["cases"]) * float(x[b]) / total
    return 0.0


def _ratio(rows, age: float, sex: str) -> float | None:
    hit = [r for r in rows if float(r["age_from"]) <= age < float(r["age_to"]) and (not r["sex"] or not sex or r["sex"] == sex)]
    return sum(float(r["ratio"]) for r in hit) / len(hit) if hit else None


def age_lr(ont, gene: str, term: str, age: float | None, sex: str = "") -> float | None:
    # how much more likely a cancer patient with this tumour at this age is to carry `gene`. Hazard rows: the
    # carrier/population ratio for the tumour divided by the same ratio averaged over all cancers at that age (the
    # patient has cancer); conditional rows are already among cancer patients
    if age is None:
        return None
    rows = _risk_rows(gene)
    anc = set(ont.ancestors(term))
    sites = {}
    for r in rows:
        sites.setdefault(r["site"], []).append(r)
    mine = next((v for v in sites.values() if _sites(v[0]) & anc), None)
    if mine is None:
        return None
    norm, covered = 0.0, 0.0
    for v in sites.values():
        ratio = _ratio(v, age, sex)
        if ratio is None:
            continue
        w = population_share(ont, _sites(v[0]), age)
        norm, covered = norm + w * ratio, covered + w
    ratio = _ratio(mine, age, sex)
    if ratio is None or mine[0].get("kind") == "conditional":
        return ratio
    return ratio / (norm + max(0.0, 1.0 - covered))


def tumour_log_lr(ont, gene: str, tumours: list[str], age: float | None, sex: str = "") -> float:
    # one value per tumour site; tumours without a row for this gene give no evidence either way
    out, seen = 0.0, set()
    for t in tumours:
        lr = age_lr(ont, gene, t, age, sex)
        site = next((r["site"] for r in _risk_rows(gene) if _sites(r) & set(ont.ancestors(t))), None)
        if lr is not None and site not in seen:
            seen.add(site)
            out += math.log(max(lr, 1e-6))
    return out


def syndrome_genes(r) -> dict[str, list[str]]:
    # disease -> the genes with published carrier risks that cause it, for Li-Fraumeni, Lynch and BRCA1/2 entries
    by_syndrome = {}
    for row in table("age_risk.tsv"):
        by_syndrome.setdefault(row["syndrome"], set()).add(row["gene"])
    out = {}
    for d in r.diseases:
        name = r.db.names.get(d, "")
        for syndrome, pattern in SYNDROME_NAMES.items():
            genes = sorted(by_syndrome.get(syndrome, set()) & set(r.db.disease_genes.get(d, ())))
            if genes and re.search(pattern, name, re.I):
                out[d] = genes
    return out


UNKNOWN_AGE = 50.0
SIDED = re.compile(r"mother|father|parent|grand|aunt|uncle|cousin|half", re.I)
DOWN = re.compile(r"\bson\b|daughter|child|niece|nephew|grandson|granddaughter", re.I)


def carrier_chance(rel: dict, origin: str) -> float:
    # chance a relative carries the patient's dominant variant if it came from the `origin` parent (no de novo)
    who, d, side = (rel.get("relative") or "").lower(), rel.get("degree"), rel.get("side") or ""
    if d is None:
        return 0.25
    if DOWN.search(who) and not re.search(r"grand(mother|father)", who):
        return 0.5 ** d
    if re.search(r"sister|brother|sibling|twin", who) and not re.search(r"half|grand", who):
        return 0.5
    if not SIDED.search(who):
        return 0.5 ** d
    if side and side != origin:
        return 0.0
    return 0.5 ** (d - 1)


def pedigree_log_lr(ont, gene: str, rel: list[dict]) -> float:
    # dominant inheritance from one parent, either side equally likely; each relative's cancers scored like the
    # patient's (age_lr), weighted by the chance that relative carries the variant
    if not rel:
        return 0.0
    hyp = []
    for origin in ("maternal", "paternal"):
        total = 0.0
        for x in rel:
            lr = 1.0
            for t in x.get("terms", []):
                v = age_lr(ont, gene, t, x.get("age") if x.get("age") is not None else UNKNOWN_AGE, x.get("sex") or "")
                lr *= v if v is not None else 1.0
            k = carrier_chance(x, origin)
            f = k * lr + 1 - k
            if not x.get("side") and SIDED.search(x.get("relative") or "") and not re.search(r"sister|brother", x.get("relative") or ""):
                f = 0.5 * f + 0.5
            total += math.log(max(f, 1e-9))
        hyp.append(total)
    m = max(hyp)
    return m + math.log(0.5 * sum(math.exp(h - m) for h in hyp))


INTERCEPT = "Samadder et al., JAMA Oncol 2021 (INTERCEPT): 13.3% of 2,984 unselected adults with cancer; OR 1.38 below 50"
ZHANG = "Zhang et al., N Engl J Med 2015: 8.5% of 1,120 children and adolescents with cancer; TP53 50, BRCA2 6, PMS2 4 of 95 carriers"
TEMPUS = "Yap et al., JAMA Netw Open 2022, Table 2: share of 2,534 carriers among 34,642 patients with cancer"
CARRIERS = {"BRCA2": 388, "BRCA1": 328, "TP53": 63, "PMS2": 53, "MSH6": 42, "MLH1": 25, "MSH2": 25}
ALL_CARRIERS = 2534


CHILD_CARRIERS = {"TP53": 50, "BRCA2": 6, "PMS2": 4}
ALL_CHILD_CARRIERS = 95
CHILD_DIRECT = {"HP:0006744": (27 / 39, "TP53 in 27 of 39 children with adrenocortical tumours (Zhang et al., N Engl J Med 2015)")}


def expected_yield(ont, tumours: list[str], age, sex: str, rel: list[dict]) -> dict:
    # chance that germline panel testing finds a pathogenic variant: the yield in unselected cancer patients, updated
    # by the tumour and family evidence for the genes with published carrier risks (others count as uninformative)
    child = age is not None and age < 18
    if child:
        prior, counts, total, src = 0.085, CHILD_CARRIERS, ALL_CHILD_CARRIERS, ZHANG
        odds = prior / (1 - prior)
    else:
        prior, counts, total, src = 0.133, CARRIERS, ALL_CARRIERS, f"{INTERCEPT}; {TEMPUS}"
        odds = prior / (1 - prior) * (1.38 if age is not None and age < 50 else 1.0)
    share = {g: n / total for g, n in counts.items()}
    lr = {g: math.exp(tumour_log_lr(ont, g, tumours, age, sex) + pedigree_log_lr(ont, g, rel)) for g in share}
    mix = sum(share[g] * lr[g] for g in share) + (1 - sum(share.values()))
    post = odds * mix
    out = {"yield": post / (1 + post), "prior": odds / (1 + odds), "lr": mix, "source": src, "driver": "tumour, age and family history",
           "by_gene": {g: share[g] * lr[g] / mix * post / (1 + post) for g in share}}
    for t in tumours if child else []:
        for h, (p, why) in CHILD_DIRECT.items():
            if h in ont.ancestors(t) and p > out["yield"]:
                out["yield"], out["driver"] = p, why
    return out


def best_yield(r, c, tumours, age, sex, rel, pm) -> dict:
    # the panel model, or a direct published estimate when one is higher: PREMM5 (Lynch), or the germline fraction of a
    # tumour result updated by the family history for that syndrome's genes
    from .oncology import MARKER_GENES
    y = expected_yield(r.ont, tumours, age, sex, rel)
    cands = [(pm["probability"], "PREMM5")] if pm and pm["lynch_cancer"] else []
    for m in (c.meta or {}).get("markers") or []:
        genes = [g for f in m["families"] for g in MARKER_GENES.get(f, []) if g in risk_genes()]
        lr = (sum(math.exp(pedigree_log_lr(r.ont, g, rel)) for g in genes) / len(genes)) if genes else 1.0
        odds = m["p"] / max(1e-9, 1 - m["p"]) * lr
        cands.append((odds / (1 + odds), f"{m['marker']} with the family history"))
    for p, why in cands:
        if p > y["yield"]:
            y["yield"], y["driver"] = p, why
    return y


WEIGHTS = {"tumour_age": 4.0, "pedigree": 8.0}      # tuned on the dev case-report notes by syndrome-family MRR (oncology repo, onco notes --tune)


def evidence(r, c, rel: list[dict] | None = None) -> np.ndarray:
    # weighted log likelihood ratios from published carrier risks for the syndromes that have them, one per disease of r
    if not hasattr(r, "_syndrome_genes"):
        r._syndrome_genes = syndrome_genes(r)
    age, sex = _age_sex(c)
    tumours, rel = tumour_findings(r, c), relatives(c) if rel is None else rel
    per_gene = {"tumour_age": {g: tumour_log_lr(r.ont, g, tumours, age, sex) for g in risk_genes()},
                "pedigree": {g: pedigree_log_lr(r.ont, g, rel) for g in risk_genes()}}
    out = np.zeros(len(r.diseases))
    for d, genes in r._syndrome_genes.items():
        for k, by_gene in per_gene.items():
            out[r.d_index[d]] += WEIGHTS[k] * math.log(sum(math.exp(by_gene[g]) for g in genes) / len(genes))
    return out


def ranked(cr, c, exclude=frozenset(), rel: list[dict] | None = None) -> list[str]:
    # the combined ranking (similar.CombinedRanker) with the carrier-risk evidence added
    s = cr.scores(c, exclude) + evidence(cr.r, c, rel)
    return [cr.r.diseases[i] for i in np.lexsort((np.arange(len(s)), -s))]


def relatives(c, family: list[dict] | None = None) -> list[dict]:
    # relatives entered with the case (oncology.family_meta), else read from the note
    if family:
        return with_side(family)
    return relatives_from_text((c.meta or {}).get("history") or "")


def _age_sex(c):
    age = _age(c)
    return (None if age != age else age), str((c.meta or {}).get("sex") or "").lower()


TIER2_SHARE = 0.85     # tier 2: no criterion, but this share of the probability on syndromes (chosen on dev notes)


def assess(r, c, ref: dict, family: list[dict] | None = None) -> dict:
    # adds the whole-patient criteria to oncology.referral's result; meeting one raises the level like the other rules
    age, sex = _age_sex(c)
    text = (c.meta or {}).get("history") or ""
    present = [t for t in map(r.ont.resolve, c.present) if t]
    tumours, rel = tumour_findings(r, c), relatives(c, family)
    whole = patient_rules(r.ont, present, tumours, age, text, rel)
    pm = premm5(r.ont, tumours, age, sex, text, rel)
    if pm and pm["test"]:
        whole.append({"rule": "PREMM5 2.5% or more (Lynch)", "genes": ["MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"],
                      "source": PREMM5_SRC, "reason": f"PREMM5 {pm['probability']:.1%}"})
    age_ev = [{"gene": g, "tumour": r.ont.name(t), "lr": lr} for g in risk_genes() for t in tumours
              if (lr := age_lr(r.ont, g, t, age, sex)) is not None]
    ped = [{"gene": g, "lr": math.exp(pedigree_log_lr(r.ont, g, rel))} for g in risk_genes()] if rel else []
    ref.update(patient_rules=whole, relatives=rel, premm5=pm, age_evidence=sorted(age_ev, key=lambda x: -x["lr"]),
               pedigree_evidence=sorted(ped, key=lambda x: -x["lr"]),
               expected_yield=best_yield(r, c, tumours, age, sex, rel, pm) if tumours else None)
    if whole:
        ref["refer"] = True
        if ref["level"] in ("low", "possible"):
            ref["level"] = "germline review suggested"
    # tier 1: a published criterion; tier 2: none, but most of the probability is on syndromes. The referral model's
    # level and score stay on the card; its "suggested" level referred about three in four tumour patients without a
    # syndrome on held-out Phenopacket Store patients, so it no longer decides the referral.
    from .oncology import REFERRAL
    ref["model"] = bool(ref["in_scope"] and ref["score"] >= REFERRAL["suggested"])
    ref["tier"] = ("criteria" if whole or ref["family_rules"] or ref["markers"] or ref["tumour_rules"]
                   else "pattern" if ref["share"] >= TIER2_SHARE else "low")
    ref["refer"] = ref["tier"] != "low"
    return ref
