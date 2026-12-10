# Part 5: Data and evaluation

Every number here comes from a saved file in the repo; the file is named next to each table. To produce them again
(same seed, same commands, about 5 minutes on a laptop, no GPU):

```bash
bash scripts/run_part5.sh        # benchmark (500 and all cases), next-test loop, evaluation/eval_part5.py, report
```

`evaluation/eval_part5.py` adds what the built-in commands do not print: Top-5, a 95% interval on every metric, and the data
section. Intervals are bootstrap intervals that resample whole diseases (cases of one disease are not independent),
via `boot_ci` in `hoofbeats/report.py`; differences between conditions are paired per case. Ties count against the
true disease. Status: run on Nov 11 with `main` at `ee59354`; to be re-run at the code freeze.

## Data

Full counts: `results/part5/data.md` (`python evaluation/eval_part5.py data`).

| Source | What it is | Size | Used for |
|---|---|---|---|
| HPO + `phenotype.hpoa` (2026-09-01) | disease-finding annotations with the papers behind them | 20,482 HPO terms; 8,465 OMIM diseases; 152,141 annotations from 14,063 references; 6,704 diseases with a known gene | the ranker's knowledge base |
| Phenopacket Store 0.1.27 | published patients already coded in HPO (present and excluded findings, diagnosis, gene, source paper) | 10,377 phenopackets; 10,345 usable (a present finding, disease in the knowledge base); 778 diseases; 697 genes; 1,751 papers; median 7 present and 7 absent findings per case | main ranking benchmark, next-test loop, Part 4 cases |
| MIMIC-IV demo 2.2 (open, ODbL) | de-identified hospital records | 100 patients; 275 admissions; 4,506 diagnosis rows (1,472 ICD codes); 107,727 lab events (498 lab items) | common-disease lab profiles (`learn-common`) |
| MedPix 2.0 | radiology teaching cases with images, history and the radiologist's findings | 671 cases; 2,050 images; 192 with a diagnosis mapped to the knowledge base; 340 with radiologist findings | text and image reading (Stage 1, Stage A) |
| PMC case reports (Part 1) | full text of Phenopacket Store papers under a Creative Commons licence | 236 cases from 203 papers (dev 64, test 172) | Stage 1 extraction on real text |
| Example case files (`examples/`) | hand-written notes with labs, vitals or image findings | 6 (5 with a note; 3 held out) | end-to-end demo cases |

**Leakage control.** Phenopacket Store patients come from the same papers the HPO annotations were built from. Before
scoring a case, every annotation backed *only* by that case's own paper is removed. For 2,023 of the 10,345 usable
cases (20%) this removes every annotation of the true disease: the knowledge base knew the disease only from the
case itself. Those cases cannot be ranked correctly without leakage, so results are reported on all cases and on the
**evaluable** cases (the true disease keeps annotations after the removal).

**Benchmark samples** (seed 13, at most 5 cases per disease so a few diseases cannot dominate): 500 cases (290
diseases, 357 evaluable) and all cases (3,006 cases, 778 diseases, 1,969 evaluable).

## Main result: rare-disease ranking (Phenopacket Store)

The shipped ranker (present and absent findings, leakage control on). Percentages, 95% intervals in brackets.
Source: `results/main/benchmark.csv`, `results/full/benchmark.csv` → `results/part5/main_results.md`.

| Cases | n | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|---|
| 500 sample, all | 500 | 19.2 (14.2–24.2) | 26.4 (20.7–32.1) | 29.8 (23.9–35.5) | 34.0 (27.7–40.0) | 24.4 (19.4–29.5) |
| 500 sample, evaluable | 357 | 26.9 (20.7–33.4) | 37.0 (30.1–44.0) | 41.7 (34.6–49.0) | 47.6 (40.4–55.5) | 34.2 (28.0–40.6) |
| **all cases** | 3,006 | **18.8** (16.4–21.2) | **25.3** (22.6–28.1) | **28.5** (25.6–31.4) | **32.9** (29.8–36.0) | 23.5 (21.0–26.0) |
| **all cases, evaluable** | 1,969 | **28.7** (25.4–32.0) | **38.6** (35.0–42.4) | **43.5** (39.8–47.3) | **50.3** (46.4–54.0) | 35.9 (32.6–39.3) |

The all-case run is the one to quote: same method, six times the cases, intervals about half as wide. The 500
sample is the one the team asked for and lies inside the all-case intervals.

## Combined ranking: ranker + similar patients + disease profiles

`hoofbeats/similar.py` adds two signals to the ranker's score:

- **Similar patients:** the similarity of the disease's most similar published patient (10,345 Phenopacket Store
  patients). Patients from the case's own paper, the case itself and patients with exactly the same present findings
  are never used. Case search in DeepRare inspired this part.
- **Disease profiles:** how closely the findings match everything the disease is annotated with, under the ranker's
  leakage rule.

Both use simGIC (shared / total information content, with HPO ancestors).
Score = ranker + 64 x profile + 48 x patient. The weights were chosen by MRR on the dev split (842 cases), and the test
split (2,164 cases; no disease or paper is in both) was run once with them. Sources: `results/similar/dev.md`,
`results/similar/test.md`; the rules and how the method was chosen are at the top of `evaluation/eval_similar.py`.

Held-out test, all 2,164 cases (%, 95% intervals that resample diseases; chart:
`results/similar/combined_vs_ranker.png`):

| Method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 19.3 (16.5–22.3) | 25.5 | 28.3 | 33.3 | 23.9 |
| + disease profiles | 19.4 (16.6–22.2) | 26.8 | 29.5 | 34.0 | 24.4 |
| + similar patients | 22.4 (19.3–25.5) | 30.3 | 32.9 | 36.4 | 27.5 |
| **combined** | **24.5 (21.2–27.9)** | **32.6** | **36.1** | **40.5** | **30.1** |
| control: favour library diseases | 20.2 (17.3–23.3) | 27.6 | 30.4 | 34.3 | 25.2 |
| control: favour library diseases + profiles | 21.7 (18.7–24.7) | 29.9 | 33.2 | 37.5 | 27.3 |

- **Combined − ranker:** Top-1 +5.2 points (+3.0 to +7.3), Top-10 +7.2 (+5.2 to +9.1), MRR +6.2 (+4.3 to +8.0).
  On the 1,435 evaluable cases, Top-1 goes from 29.1% to 36.9% (+7.8, +4.5 to +11.1) and Top-10 from 50.2% to 61.0%.
- **Controls:** the library covers 778 of 8,465 diseases and every benchmark case has one of those, so simply favouring
  them raises scores. Combined beats the stronger control by +2.8 points of Top-1 (+1.2 to +4.5) and +2.8 of MRR
  (+1.6 to +4.0). That part of the gain is the fairer measure of what the patients' findings add.
- **It depends on coverage.** When the true disease has a usable library patient (1,109 cases), Top-1 goes from 32.9%
  to 45.4% (+12.5, +9.3 to +16.0). When it has none (1,055 cases), it falls from 5.0% to 2.5% (−2.6, −4.4 to −0.7).
  The overall gain therefore depends on this benchmark's coverage and may be smaller, or reversed, for other patients.
- The same knowledge base and leakage rule apply to every method, with the limits listed under "Caveats". Intervals do
  not include the uncertainty from choosing the weights.

`python -m hoofbeats --common none --combined diagnose <case>` shows this ranking, with the most similar patient for
each disease, next to the ranker's own list. It is optional, for rare diseases only, and shows no probabilities because
its scores are not calibrated. Evidence and test suggestions still come from the ranker.

### Stricter leakage check

The leakage rule keeps an annotation that another paper also supports, and its n/m frequency can still count the test
case's own patients (see "Caveats"). The check below also subtracts the case's paper's patients from every shared n/m
frequency of the diseases that paper supports, before scoring. "Recounted" is the plain n/m that is left; "with prior"
applies each knowledge base's series prior to it. Rows the paper alone supports are removed as before. The library
already leaves out the case's own paper. Same 2,164 test cases as above, run once (dev, 842 cases, first: same
picture); under the current rule the numbers equal the table above.

| Test, Top-1 % | current rule | recounted | with prior |
|---|---|---|---|
| ranker | 19.3 (16.5–22.3) | 15.8 (13.2–18.3) | 15.0 (12.6–17.6) |
| control: favour library diseases + profiles | 21.7 | 18.7 | 18.1 |
| **combined** | **24.5 (21.2–27.9)** | **22.3 (19.2–25.4)** | **22.5 (19.4–25.6)** |

- **Every method drops**, so the absolute scores above are too high. The combined ranking drops least (−2.0 to −2.2
  points against −3.6 to −4.3 for the ranker).
- **The combined ranking's lead grows:** +5.2 (+3.0 to +7.3) over the ranker under the current rule, +6.6 (+4.4 to
  +8.8) and +7.5 (+5.5 to +9.6) under the stricter one; over the stronger control +2.8 → +3.7 and +4.4 (+2.9 to +6.1).
  Its gain does not come from the leak: patients from other papers are not affected by it.
- Dev (842): combined − ranker +8.4 → +9.9 / +11.4; combined − control +3.4 → +4.3 / +4.8. The website's combined
  ranking: +5.2 → +5.8 / +7.0 on test.
- The subtraction needs patient-level findings, so it covers frequencies backed by Phenopacket Store patients only.
  Don't call any result "leakage-free".
- Code and rules: `evaluation/eval_leakage.py` (`python evaluation/eval_leakage.py dev`, then `test`); results `results/leakage/dev.md`,
  `results/leakage/test.md`, with every case's ranks in the `.csv` files.

### On the website

The website orders its rare-disease list with the combined ranking (settings of `CombinedRanker`, with the published
patients in `data/kb/patient_library.json.gz`). `RANKING=original` switches back to the ranker alone; with it the
results page is identical to before. The ranking is not used when common diseases are loaded.

- **Robustness (test, 2,164 cases; PMC text: the 148 held-out case reports read by the current reader).** Top-1 / MRR, ranker -> combined:

  | input | Top-1 | MRR |
  |---|---|---|
  | curated findings | 19.3 -> 24.5 (+5.2, +3.7 to +6.7) | 24.5 -> 30.6 |
  | + 2 unrelated findings | 15.1 -> 25.0 (+9.9, +8.5 to +11.4) | 20.0 -> 30.5 |
  | + broader duplicates | 19.3 -> 25.8 | 24.5 -> 31.0 |
  | half the findings missing | 13.6 -> 15.7 (+2.1, +0.7 to +3.6) | 18.1 -> 21.7 |
  | PMC case-report text | 11.5 -> 15.5 (+4.1, -0.7 to +8.8) | 16.6 -> 22.9 (+6.3, +2.7 to +10.0) |

  The dev split (842 cases) was used to compare variants first: the combined ranking with the robustness settings
  inside it, or built on the website's ranker, was not better. Intervals resample cases.
- **Safety net.** A disease without a published patient gets no help from the patients (Wilson disease in the example
  moves from 1st to 3rd). So the disease the ranker alone puts first is always shown, added at the end of the list and
  labelled, and each disease says when it has no published patient to compare with. The right disease is among those
  shown (top 3 + the ranker's first) in 35.1% of test cases, against 26.6% in the ranker's top 3 (+8.5, +7.1 to
  +9.8; 215 cases gain it, 32 lose it); with PMC text 26.4% against 18.9%.
- **Probabilities** are calibrated for the combined score as for the ranker (`CombinedRanker.CALIB`, the same 400
  fitting cases). On the next 1,000: the top disease is shown at 35.2% on average and is right in 37.4% (ranker: 21.9%
  and 28.7%), log loss 4.05 against 5.10; expected calibration error 8.6 against 6.8, mainly because 60-70% values are
  right 88% of the time (they understate). The exome-first rule keeps its threshold (0.37).
- **Example cases** (true disease's rank, ranker -> combined): Marfan 1 -> 1, MEN2A 1 -> 1, tuberous sclerosis 2 -> 1,
  Wilson 1 -> 3, myotonic dystrophy 15 -> 6, Fabry 50 -> 31, HHT 11 -> 10.
- **Oncology examples**: five de-identified published patients from Phenopacket Store (`examples/published/`), each
  scored with its own paper removed from the knowledge base and the patient library (`source_pmids`). Combined rank
  of the true syndrome: MEN2A (PMID 24331334) 8, and 2 after the paper's RET result (MEN2B first); MEN1 (PMID
  26239674) 1; Peutz-Jeghers (PMID 15200509) 1; Carney complex (PMID 39050568) 1; rhabdoid tumour predisposition 1
  (PMID 39117932) 3, and 1 after SMARCB1. The site shows no made-up patients.
- **Oncology views.** A "Cancer syndromes only" tab lists the top 10 of the 304 syndromes from the same ranking (66.3%
  Top-10 on the masked notes). The findings page takes a family history table (relative, cancer, age at diagnosis),
  also filled from Epic's FamilyMemberHistory; it feeds only the Chompret criteria shown on the card, not the ranking
  or the referral level. An Evidence page shows the tables above, the weak spots and the six reviewed cases.
- The explanations, strength dots and test suggestions still come from the ranker's per-finding likelihood ratios.
  Each disease also shows its most similar published patient and the findings they share. Scripts:
  `scratch/combined/` (not in the repository); the unit test is `test_website_ranking_follows_the_combined_order_with_calibrated_probabilities`.

## Ranker settings, alone and inside the combined ranking (test2)

`python evaluation/eval_ranker.py dev` (then `test2`) tries four settings inside the ranker:

| setting | what it does | shipped value |
|---|---|---|
| partial | an LR from a broader HPO term counts as LR ** partial | 1 |
| floor | lowest LR a present finding can give a disease | 0.05 |
| hub | penalty for diseases annotated with very many findings, which won most wrong Top-1s on dev | 0 |
| series | the prior for "n of m patients" frequencies | 2,0.5 |

For each ranker setting, the combined weights are chosen again. Settings were chosen by grouped 5-fold
cross-validation on dev.

The test split had already been used once, so the result was confirmed on a new held-out set, **test2**
(`configs/eval_test2_v1.json`, frozen before any setting was tried on it). It holds 1,137 Phenopacket Store patients
never ranked before, from 278 test-side diseases, with no dev disease or paper. They are new patients but not new
diseases. Sources: `results/ranker/dev.md`, `results/ranker/test2.md`.

Chosen on dev:
- **new combined:** partial 0.25, floor 0.2, series 8,0.2, beta 48, lambda 48. This is now what
  `diagnose --combined` uses.
- **new ranker:** partial 0.5, floor 0.1, hub 0.25, series 8,0.2. This is reported only; the shipped ranker is
  unchanged, because its probabilities and tests are calibrated on it. The hub settings are near-tied on dev:
  re-running dev with the hub penalty's random findings drawn in a fixed order picks partial 0.25, floor 0.05
  (`results/ranker/dev.md`). The new combined choice and the dev decision are unchanged. test2 ran once with the
  settings in `results/ranker/test2_started.json`.

test2, all 1,137 cases (%, 95% intervals that resample diseases):

| method | Top-1 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|
| current ranker | 19.3 | 33.7 | 43.6 | 24.4 |
| current combined | 25.5 | 42.6 | 51.3 | 31.4 |
| new ranker | 20.3 | 37.3 | 46.7 | 26.0 |
| **new combined** | **26.2** | **42.6** | **52.2** | **32.4** |

- **New combined − current combined:** MRR +1.1 (+0.3 to +1.9), Top-1 +0.7 (−0.5 to +2.0), Top-10 +0.0. The rule
  fixed before the run (MRR interval above 0, Top-1 not lower) passed on dev and on test2. The gain is small but
  held out.
- **New ranker − current ranker:** MRR +1.7 (+0.2 to +3.2), Top-10 +3.6 (+1.8 to +5.5).
- **The combined ranking replicates on new patients:** +6.2 points of Top-1 over the ranker (+3.1 to +9.4),
  against +5.2 on the test split.
- **Coverage still decides most of it.** When the true disease has no other published patient (456 cases), the
  combined rankings stay at about 2% Top-1. The new ranker alone does best there: 7.0% against 3.9% for the current
  ranker.

## Alternative ranking systems (dev)

`python evaluation/eval_ranker.py alt-dev` compares other ways of ranking with the current combined ranking on dev. Fitted methods use grouped
5-fold cross-validation. Its rules were set before the run, together with a new held-out set, **test3**
(`configs/eval_test3_v1.json`: 725 never-ranked patients, 166 diseases). The best alternative would run once on
test3 only if it beat the current combined ranking on dev. None did, so **test3 is still unused**. Source:
`results/alt/dev.md`.

Dev, all 842 cases (%, 95% intervals that resample diseases):

| method | Top-1 | Top-10 | MRR | MRR vs current combined, pts |
|---|---|---|---|---|
| **current combined** (LR + 48 x profile + 48 x patient) | **27.2** | 41.2 | **32.1** | – |
| boosted trees over LR, profile, patient and Resnik scores and ranks | 26.2 | 42.2 | 31.7 | −0.4 (−1.6 to +0.8) |
| linear listwise model over the same features | 25.5 | **42.8** | 31.5 | −0.6 (−1.6 to +0.3) |
| reciprocal rank fusion of the four signals | 22.9 | 39.5 | 29.0 | −3.1 (−4.9 to −1.4) |
| LR ranker alone | 18.8 | 34.0 | 24.5 | −7.6 |
| similar patients alone | 18.5 | 33.3 | 24.0 | −8.1 |
| Resnik similarity (Phenomizer-style) alone | 15.0 | 30.3 | 20.3 | −11.8 |
| disease profiles (simGIC) alone | 7.1 | 21.1 | 11.7 | −20.4 |

- **No alternative beats the current combined ranking.** The learned rankers match it, within about 0.5 MRR, and
  fusion and every single signal are worse. A learned model adds nothing beyond the three-term weighted sum with these
  signals; better accuracy needs new information, not another way of combining it.
- **Boosted trees vary slightly between runs** (MRR ±0.1), because the similarity scores they read are sums over
  sets of terms.
- **The comparison slightly favours the current combined.** Its weights were chosen on all of dev, while the fitted
  methods are cross-validated.
- **Without a library patient for the true disease** (435 dev cases), every method stays at 0–5% Top-1. The LR
  ranker alone is best there; similar patients alone cannot rank such a disease at all.
- **Not compared:** external systems (LIRICAL, Exomiser, PubCaseFinder) and LLM-based rankers.

## External comparison, gene results and coverage (`evaluation/eval_external.py`)

LIRICAL 2.0.3 on 300 random test2 cases, with the same HPO release and leakage control:

| method | Top-1 | Top-10 | MRR | Top-1 vs LIRICAL, pts |
|---|---|---|---|---|
| LIRICAL 2.0.3 | 17.3 | 32.0 | 22.3 | – |
| ranker | 19.3 | 36.0 | 25.1 | +2.0 (−1.6 to +5.7) |
| combined | 30.7 | 45.0 | 35.9 | +13.3 (+8.9 to +18.5) |

Without leakage control: LIRICAL 60.3%, ranker 64.3%.

Gene weight in the combined ranking (LR 1e10, chosen on dev), run once on test3 (720 cases with a reported gene):

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined, no gene | 27.2 | 44.0 | 33.3 |
| ranker + gene (LR 100) | 38.2 | 51.8 | 43.0 |
| combined + gene (LR 1e10) | 52.6 | 72.6 | 59.0 |

`diagnose --combined` now uses reported genes this way (+14.4 Top-1 over ranker + gene, +9.9 to +19.2).

Orphanet annotations for 339 OMIM diseases (dev): combined MRR +0.4 (−0.2 to +1.1); not adopted.

## Cancer predisposition syndromes (`evaluation/eval_oncology.py`)

304 syndromes: an HPO neoplasm annotation plus a predisposition gene or a cancer word in the name, and every Fanconi
anemia group. Up to 10 patients per disease and group; held = diseases not on the dev side. Top-1 / Top-10, %:

| method | CPS, tumour reported (42 / 10 diseases) | CPS, no tumour (23 / 7) | other tumour patients (126 / 52) |
|---|---|---|---|
| ranker | 52.4 / 66.7 | 26.1 / 52.2 | 18.3 / 23.8 |
| combined | 26.2 / 66.7 | 34.8 / 47.8 | 21.4 / 28.6 |
| combined, cancer-clinic prior (odds x27) | 26.2 / 66.7 | 34.8 / 52.2 | 21.4 / 28.6 |
| ranker + gene | 59.5 / 69.0 | 39.1 / 78.3 | 23.0 / 32.5 |
| combined + gene | 57.1 / 76.2 | 56.5 / 91.3 | 33.3 / 75.4 |

Referral flag (CPS share ≥ 1.4%, set on dev for 90% sensitivity), held: sensitivity 89.2% (78.6 to 100), specificity
60.3% (42.6 to 80.9) against other tumour patients, AUC 0.86. Genes of the CPS in the combined top 10 contain the
causal gene for 69.2% (42.8 to 92.0), median 4 genes. The cancer-clinic prior is not adopted. Six reviewed cases:
`results/oncology/demo.json`.

### Tumours that warrant germline testing on their own (`evaluation/eval_tumour_rules.py`, Dec 8)

Guidelines recommend germline testing for every patient with some tumours, whatever the family history: adrenocortical
and choroid plexus carcinoma (TP53), pheochromocytoma and paraganglioma, medullary thyroid carcinoma (RET),
hemangioblastoma, retinoblastoma, pleuropulmonary and pituitary blastoma (DICER1), rhabdoid tumours and AT/RT,
sebaceous carcinoma, bilateral vestibular schwannoma, SEGA, ovarian and pancreatic cancer, male breast cancer, and
breast (50 or younger), colorectal and endometrial cancer (before 50). The table with genes and sources is
`hoofbeats/resources/germline_tumours.tsv`; more specific HPO terms count. A met rule raises the referral to at least
germline review suggested and adds its genes to the panel, like the family-history rules. Age-limited rules need an
age; the age on the record is taken as the age at diagnosis.

On the oncology pool (`results/oncology/tumour_rules.md`): fires for 13 of 90 syndrome patients with a tumour, and the
reported gene is among the rule's genes for 12 (the other: AKT1 Cowden with breast cancer, where the rule names PTEN);
fires for none of 143 patients with tumours from other diseases and none of 86 syndrome patients without a tumour.
Phenopackets give the age at the last encounter, so the age-limited rules are undercounted here. Ten of the 13 are
rhabdoid tumour predisposition: the rule mostly adds the syndromes the ranking already finds; its value is the
guideline reason on the card, not the ranking.

Revised Bethesda criteria for Lynch (Umar et al., JNCI 2004; `oncology.bethesda`, `family_rules`): colorectal cancer
with another Lynch-spectrum cancer, or with mucinous histology before 60 (HPO's signet-ring and lymphocyte terms are
not phenotypes, so the reader cannot give them); with relatives, colorectal cancer plus a Lynch-spectrum cancer in a
first-degree relative with one of them before 50, or in two first- or second-degree relatives. Colorectal cancer
before 50 is in the table. They call for tumour MSI or mismatch-repair testing first.

On the masked case-report notes (`evaluation/eval_tumour_rules.py notes`; `results/oncology/tumour_rules_notes_*.md`), any rule
fires for 25.5% of 775 dev syndrome notes and 4.9% of 577 other tumour notes (test: 22.9% of 804 and 5.9% of 609); a
gene of the true syndrome is among the rule's genes for 170 of 198 (test 152 of 184). Lynch, Muir-Torre and CMMRD
notes meeting any rule: 37 of 71 dev, 36 of 69 test. Bethesda fires for 19 dev syndrome notes (16 in the Lynch family)
and 1 other tumour note; test 23 (19) and 2. Other tumour notes were selected for naming no predisposition gene, so
some fires there may be real carriers. All of this came after reading both halves' titles; treat test as a re-test.

## TP53 database: germline carriers (`evaluation/eval_cancer_sets.py tp53`)

1,827 confirmed or obligatory TP53 carriers with a tumour, from 1,418 families (NCI TP53 Database r21). Findings:
their tumours only, mapped to HPO. The families' papers are removed from the knowledge base. Top-1 / Top-10, %;
intervals (bootstrap over families) are in `results/cancer_sets/tp53.md`.

| method | all carriers | one tumour (1,243) | two or more (584) | first tumour before 18 (626) |
|---|---|---|---|---|
| ranker, Li-Fraumeni | 7.1 / 29.8 | 0.0 / 18.1 | 22.1 / 54.8 | 9.6 / 43.8 |
| combined, Li-Fraumeni | 0.8 / 19.8 | 0.0 / 18.0 | 2.6 / 23.6 | 1.0 / 36.7 |
| ranker + gene, Li-Fraumeni | 21.3 / 88.7 | 7.8 / 85.1 | 50.2 / 96.4 | 16.9 / 79.6 |
| ranker, any TP53 disease | 21.6 / 44.3 | 19.7 / 34.9 | 25.5 / 64.4 | 45.8 / 64.7 |
| combined, any TP53 disease | 48.1 / 76.7 | 50.8 / 73.9 | 42.5 / 82.9 | 38.2 / 76.0 |

OMIM links TP53 to 12 diseases, several of them Li-Fraumeni tumours listed on their own (pediatric adrenocortical
carcinoma, choroid plexus papilloma). The combined ranking usually finds one of these first, and the Li-Fraumeni
entry only lower; one tumour alone never puts Li-Fraumeni first. Chompret criteria (tumours, ages, relatives): 50.0%
(47.6 to 52.6) of carriers, 65.6% with two or more tumours. TP53 is among the suggested genes for 76.7%. The referral
flag fires for every carrier, but every profile here is tumours only, so this says nothing about its specificity.

## Case-report notes: PMC-Patients and MultiCaRe (`evaluation/eval_cancer_sets.py notes`)

PMC-Patients V2 and MultiCaRe v3 (open-access PMC case reports): 1,750 notes whose title names one of 36
predisposition syndromes (1,520 papers, up to 60 per syndrome and source), and 1,186 tumour notes that name no syndrome
or predisposition gene. A paper in both sources is used once. Syndrome names and gene symbols are masked; the rules
reader (no LLM, no spaCy lemma matching) reads the rest; each note's paper is removed from the knowledge base. A hit
is any disease in the named syndrome's family. Top-1 / Top-10, %; intervals (bootstrap over syndromes), each source
alone and the per-syndrome table are in `results/cancer_sets/notes.md`.

| method | Top-1 | Top-10 |
|---|---|---|
| ranker | 16.4 | 35.6 |
| combined | 25.8 | 50.3 |
| combined, rank among syndromes only | 35.9 | 66.3 |
| ranker + gene | 24.3 | 45.8 |
| combined + gene | 40.8 | 70.2 |

The two sources agree (combined Top-10: PMC-Patients 50.5, MultiCaRe 49.6). Median findings read per note: 6.
Referral flag: sensitivity 72.2% (68.0 to 75.9) on syndrome notes, specificity 38.5% (35.8 to 41.3) on other tumour
notes, far below the Phenopacket Store estimate (60%); syndrome notes put a median 20% of the probability on
syndromes and other tumour notes 5%, so the 1.4% threshold is too low for notes. The suggested genes contain the
syndrome's gene for 53.5% (44.4 to 61.6). Best Top-10 (15+ notes): Peutz-Jeghers 85%, MEN1 81%, tuberous sclerosis
81%, NF1 78%. Worst: rhabdoid predisposition 5%, DICER1 17%, ataxia-telangiectasia 25%, Lynch 27%, FAP 28%, where
the note mostly describes the tumour. The tumour notes are labelled from their titles only, so some may be
undiagnosed syndromes.

### Labels, masking and tumour names (Dec 8)

The two worst syndromes were mostly a labelling problem. A title that names SMARCB1 or SMARCA4 was labelled rhabdoid
tumour predisposition, but almost all of those papers describe adult tumours that lost the protein ("SMARCA4-deficient
thoracic tumour"): median age 46 (dev) and 54 (test) for an infant syndrome. DICER1 had papers about somatic or absent
DICER1 changes, and masking removed "pleuropulmonary blastoma", DICER1's defining tumour.

- Labels (`cancer_sets.title_label`): a label that rests on a gene name alone (DICER1, BAP1, SMARCB1/SMARCA4, FH,
  SDHx, CDKN2A) also needs the title to say the change is inherited; gene-word labels are not given when the title
  calls the change somatic, wild-type, sporadic or negative. Syndrome names keep their label.
- Masking hides the syndrome words and gene symbols and keeps the tumour ("pleuropulmonary blastoma", "bilateral
  retinoblastoma").
- The reader now knows 26 tumour abbreviations (AT/RT, PPB, MTC, PHEO, PGL, CRC ...; ambiguous ones need a tumour or
  organ word nearby) and 25 tumour names HPO has no label for (`resources/tumour_synonyms.tsv`: colorectal, rectal,
  endometrial and thyroid cancer, pancreatic neuroendocrine tumour, adenomatous polyps, SCCOHT ...). "Colorectal
  cancer" was read as "Neoplasm", so Lynch notes lost their main tumour. No finding changes in the 64 PMC dev texts.

Saved ranks under the new labels (`evaluation/eval_cancer_sets.py relabel`, `results/cancer_sets/relabel.md`; nothing ranked
again; notes that no longer name a syndrome are left out):

| Test half, % | syndrome notes | combined Top-10 | among syndromes, by family, Top-10 |
|---|---|---|---|
| as saved | 897 | 47.9 (38.1 to 56.8) | 69.0 (59.3 to 77.4) |
| relabelled | 804 | 51.6 (42.2 to 60.1) | 74.0 (66.0 to 80.9) |

Only 2 of 39 rhabdoid notes and 19 of 33 DICER1 notes on test describe an inherited change. The label rule was written
after reading the titles of both halves, so these numbers describe a cleaner set, not a held-out test of the rule.
The masking and reader changes need the note texts (`notes --half dev`) before their effect can be measured.


Rerun on the notes with Han's files (Dec 8; `notes --half dev`, then `--half test`, which the lock records as a re-test
because the reader changed). Same notes before and after (relabelled), Top-10, %:

| half (syndrome notes) | combined | among syndromes, by family | ranker | combined + gene |
|---|---|---|---|---|
| dev (775) | 57.2 → 62.8 (+5.7, +2.5 to +10.8) | 74.1 → 79.0 (+4.9, +1.4 to +9.4) | 39.0 → 40.9 | 75.5 → 78.5 |
| test (804) | 51.6 → 56.1 (+4.5, +1.7 to +7.8) | 74.0 → 78.1 (+4.1, +1.5 to +7.3) | 38.4 → 40.9 | 71.0 → 74.0 |

Largest test gains: DICER1 16 → 58 (masking keeps pleuropulmonary blastoma), Lynch 27 → 43, FAP 35 → 50, Gorlin 39 →
50, MEN2 74 → 83; losses: one BAP1 and one VHL note. Flag sensitivity and specificity unchanged (test 73.4 / 40.7).
## Text reading against curated findings (`evaluation/eval_cancer_sets.py pairs`)

67 PMC-Patients notes from papers with exactly one note and one Phenopacket Store patient (54 diseases); gold is the
phenopacket's present terms. Rules reader, no LLM, no spaCy lemma matching. Intervals: bootstrap over diseases;
sources `results/cancer_sets/pairs.md` and `pairs_no_rewrites.md`.

| measure | rewording rules off | rewording rules on (shipped) | on − off, pts |
|---|---|---|---|
| recall, exact | 43.0 | 45.5 | +2.5 (+1.4 to +3.8) |
| recall, ancestor or descendant | 55.7 | 57.3 | +1.5 (+0.4 to +3.0) |
| precision, exact | 47.2 | 47.0 | −0.2 (−1.2 to +0.8) |
| precision, ancestor or descendant | 58.6 | 57.2 | −1.4 (−2.5 to −0.4) |
| ranker Top-10 from the note | 28.4 | 31.3 | +3.0 (+0.0 to +7.8) |
| ranker MRR from the note | 17.9 | 18.6 | +0.8 (+0.1 to +1.7) |

From the curated findings the ranker reaches Top-10 58.2% and MRR 45.8, so reading still costs about half. The
rewording rules read 43 more findings (754 against 711) in 28 notes, and moved the true disease up in 20 notes and
down in 9. Only syndrome names are masked here, so other diseases' names in the note may help the ranks.

## Referral flag for notes (`evaluation/eval_cancer_sets.py flag`)

The 1.4% share threshold flags too many ordinary tumour notes. The 2,936 notes above were split by paper: on the
tune half (1,430) the share alone separates syndrome from other tumour notes weakly (AUC 0.60), so no threshold fixes
it. A logistic model was fitted there instead, on the share, the share from non-tumour findings only, the top
syndrome's probability, the first syndrome's rank in the combined list, the number of tumour and other findings, and
age under 18. Its cut-offs were fixed on the tune half (cross-validated by paper), with the rule to adopt it if its
balanced accuracy on the test half beat the current flag with an interval above 0. Test half, run once (1,506 notes:
897 syndrome, 609 other tumour; intervals over papers; `results/cancer_sets/flag.md`):

| referral rule | sensitivity | specificity |
|---|---|---|
| current flag (share ≥ 1.4%) | 74.4 (71.4 to 77.5) | 40.6 (36.8 to 44.6) |
| model: possible | 90.5 (88.6 to 92.3) | 16.4 (13.5 to 19.5) |
| **model: germline review suggested** | **54.5** (51.0 to 58.1) | **74.5** (71.3 to 77.9) |
| model: likely | 37.1 (33.7 to 40.4) | 91.3 (89.0 to 93.5) |

AUC 0.69 (share alone 0.63); balanced accuracy +7.1 points (+3.7 to +10.1). Adopted: `diagnose --oncology` and the
website's results page now report these four levels. Below "possible" ("low") are 9.5% of syndrome notes. The model
was fitted on cancer case reports only and scores some non-cancer patients high (the Marfan example), so it is applied
only when a tumour is read or at least 1.4% of the probability is on syndromes; otherwise the level is "low". This
gate was added after the test run: on the test half it lowers sensitivity to 51.4% and leaves specificity at 74.7%.
The ranker now mixes each finding toward 1 and drops broader duplicates; the referral model's inputs are still computed
with the settings it was fitted with (`oncology.REFERRAL_RANKER`: relevance 1, every present term), so these numbers
hold for the website card and `diagnose --oncology`.

## Accuracy by organ system

`evaluation/eval_systems.py` splits the saved ranks of the 2,164 test cases by organ system; nothing is ranked again. A case belongs
to the HPO organ system (one of the 23 children of "Phenotypic abnormality") that covers most of its present findings.
Ties count in each system (293 cases), so the groups overlap. The 16 systems with 30 or more cases are all shown, whatever
their result. Sources: `results/systems/systems.md`; chart: `results/systems/systems.png`.

Number of systems (of 16) where the combined ranking is higher, the same or lower. Top-1 was chosen as the main measure
before these results were split by system:

| Measure | Higher | Same | Lower | Higher, interval above 0 |
|---|---|---|---|---|
| **Top-1 (main)** | 12 | 1 | 3 | 6 |
| Top-5 | 13 | 1 | 2 | 8 |
| Top-10 | 15 | 1 | 0 | 9 |

No system has a difference whose interval is entirely below 0. The six systems where the Top-1 interval is above 0:

| System | Cases | Ranker Top-1 | Combined Top-1 | Difference, points |
|---|---|---|---|---|
| Integument | 65 | 40.0 | 55.4 | +15.4 (+1.8 to +30.3) |
| Digestive system | 47 | 6.4 | 19.1 | +12.8 (+3.7 to +25.6) |
| Cardiovascular system | 117 | 24.8 | 36.8 | +12.0 (+2.6 to +21.7) |
| Head or neck | 306 | 15.0 | 21.2 | +6.2 (+1.3 to +11.4) |
| Immune system | 153 | 24.8 | 29.4 | +4.6 (+0.7 to +8.9) |
| Nervous system | 865 | 11.9 | 16.3 | +4.4 (+1.6 to +7.2) |

- **Lower Top-1:** neoplasm (30 cases, 23.3 → 3.3; −20.0, −52.6 to +0.0), limbs (47, 31.9 → 23.4; −8.5, −20.0 to +2.1) and
  metabolism/homeostasis (121, 38.0 → 37.2; −0.8, −9.8 to +8.9). Ear (31 cases) does not change. Only 3% of the
  neoplasm cases and 13% of the ear cases have an allowed library patient with the true disease, the two lowest shares
  shown. For limbs the share is 62%, so coverage alone does not explain every drop.
- **Hardest large group:** the nervous system (865 cases), with a Top-1 of 16.3% with the combined ranking.
- **Evaluable cases:** Top-1 is higher in 9 of 11 systems (interval above 0 in 5) and lower in 2 (metabolism/homeostasis
  and limbs).
- **Limits:** many groups are small. Intervals are not corrected for looking at 16 systems, so the results of single
  systems only describe these cases. Cases are grouped by findings, not by disease. The other limits of the combined
  ranking apply.

## From patient text to diagnosis (PMC case reports)

`evaluation/eval_text.py` runs the system end to end: Stage 1 reads a published case report, and its findings are ranked. Reading
uses rules + numbers, as on the website; the language-model reader was not used, because its replies from the Stage 1
run are not available. The cases are Part 1's frozen PMC set, and every text matched its frozen hash. The case's own
paper is left out of the knowledge base (current rule) and of the patient library. Nothing was tuned here. The test split
(172 cases; 1 has a disease outside the knowledge base) was run once. The main measure, MRR for combined − ranker on
text, was fixed after dev and before that run. Sources: `results/text/dev.md`, `results/text/test.md`; rules at the top
of `evaluation/eval_text.py`.

Test, all 171 cases (131 diseases; %, 95% intervals that resample diseases; chart:
`results/text/text_to_diagnosis.png`):

| Input | Ranking | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| **text** | ranker | 8.8 (4.7–13.5) | 18.7 | 23.4 | 14.2 |
| **text** | **combined** | **16.4 (10.3–22.7)** | **28.7** | **33.3** | **23.0** |
| curated findings | ranker | 29.2 (22.2–37.0) | 40.4 | 46.2 | 35.4 |
| curated findings | combined | 36.3 (28.5–45.1) | 47.4 | 55.6 | 42.3 |

- **Combined − ranker on text:** MRR +8.8 points (+5.0 to +12.7; main measure), Top-1 +7.6 (+2.9 to +12.5), Top-5 +9.9
  (+5.1 to +15.2), Top-10 +9.9 (+5.1 to +14.8). Top-1 is gained in 14 cases and lost in 1. Dev (62 cases) agrees: MRR
  +7.1 (+1.5 to +13.9).
- **Diseases not used to choose the combined weights (119 cases, computed afterwards from the saved ranks):** Top-1
  8.4 → 19.3 (+10.9, +5.1 to +17.6), MRR +10.1 (+5.5 to +15.4). On the other 52 cases, Top-1 did not change.
- **Cost of reading (ranker):** Top-1 falls by 20.5 points (14.0 to 27.4) from curated findings to text. Missed findings
  alone cost 20.5 and extra findings alone 6.4. These overlap and should not be added. An extra finding is not always
  wrong, because curated lists are incomplete.
- **Reading:** 724 of 2,101 curated present findings (34.5%) and 35 of 1,028 absent ones (3.4%) were found with the same
  term and status. Many curated findings are not in the paragraphs that are read, so this is not recall on stated
  findings. In 27 cases no present finding was read.
- **Limits:** this test has no library control. Every case comes from Phenopacket Store, so part of the gain can come from
  favouring the diseases its library covers. On dev text, combined is not clearly better than the library + profiles
  control (MRR +2.3, −1.2 to +6.4; Top-1 +1.6, −3.4 to +6.8). The held-out comparison with the controls, on curated
  findings, is in the section above. Of the 171 patients, 79 are also in that section's test split and 34 in its dev
  split, so the two tests are not independent. These are published case reports, not clinic notes, and the same leakage
  limits apply.

## Ablations

**Ranker inputs** (all cases, evaluable, n = 1,969; Δ = paired change in Top-1 against the shipped ranker).
Source: `results/full/benchmark.csv`.

| Condition | Top-1 | Top-10 | Δ Top-1, pts |
|---|---|---|---|
| shipped ranker (present + absent) | 28.7 | 50.3 | – |
| **no leakage control** | 66.0 | 81.4 | **+37.3** (+33.7 to +41.1) |
| + causal gene reported | 51.5 | 70.4 | +22.8 (+20.4 to +25.4) |
| present findings only | 28.1 | 50.1 | −0.6 (−1.3 to +0.0) |
| every absent finding at full weight (old rule) | 24.9 | 44.7 | −3.8 (−5.1 to −2.4) |
| + onset | 28.0 | 50.1 | −0.7 (−1.6 to +0.3) |
| + sex | 28.8 | 50.3 | +0.1 (+0.0 to +0.3) |

- Without leakage control, Top-1 more than doubles (all cases: 18.8% → 70.3%). Benchmarks that skip this step
  overstate accuracy; this is one of the project's main findings.
- Counting every absent finding at full weight hurts; the current rule (weight 0.5, only for features the disease
  shows in ≥ 80% of cases) is about the same as ignoring absent findings (−0.6, interval touching 0). The rule was
  tuned on these same cases, so it is not a held-out result.
- Onset and sex do not change accuracy.

**Without the LLM reader** (Stage 1, PMC dev, 69 hand-checked terms). Source: `docs/STAGE1_PROGRESS.md`.
Hand-checked recall strict / lenient: rules alone 55.1% / 62.3%, rules + LLM reader 69.6% / 78.3%; precision with
every extra judged: rules alone 79.9% / 88.0%, with the LLM reader 75.2% / 81.7%. The PMC test-set run is still to do.

**Without images** (MedPix, 40 cases with images and a knowledge-base diagnosis, Qwen3.5-9B describing the images,
rules + numbers reader). Source: `results/compare/runs/20261110-095729_medpix-context_qwen3.5-9b.txt` and, for the
intervals, `results/compare/medpix_context_ctx-qwen3.5-9b.csv` (the later run without the history, which overwrote
the CSV).

| Stage 1 reads | Top-1 | Top-3 | Top-10 |
|---|---|---|---|
| history and exam text only | 2.5 | 7.5 | 12.5 |
| + image context | 10.0 | 12.5 | 17.5 |
| + image context, findings checked by the vision model | 7.5 | 10.0 | 15.0 |
| + radiologist's findings (upper bound) | 7.5 | 12.5 | 20.0 |

On the saved per-case run, the image context changes Top-1 by +7.5 points (+0.0 to +18.2): a direction, not a
result, with 40 cases. MedPix is hard for this ranker in general: on all 192 mapped cases, Top-10 is 9.9% from the
history and exam text and 16.1% with the radiologist's findings added (`results/medpix/runs/20261109-182258_medpix.txt`).

**LLM re-ranking** (Qwen3.5-9B, 100 evaluable cases, the same cases for all three). Source:
`results/compare/runs/20261110-115141_llm-bench_qwen3.5-9b.txt`.

| Ranking | Top-1 | Top-10 | Δ Top-1 vs ranker, pts |
|---|---|---|---|
| ranker alone | 23.0 | 45.0 | – |
| ranker + LLM re-rank of the top 10 | 24.0 | 45.0 | +1.0 (+0.0 to +3.3) |
| LLM alone | 7.0 | 12.0 | −16.0 (−28.7 to −3.9) |

Re-ranking moved 1 case up and none down; the LLM alone is far below the ranker.

**Rare vs common:** not run yet. The common list stays empty until common-disease profiles are in `data/kb`
(`learn-common`, Part 2).

## Next-test loop (Phenopacket Store)

300 evaluable cases, 5 questions each; a simulator answers from the record (yes, no, or unknown). Source:
`results/main/sequential.csv`.

| Question policy | Answered | Top-1 start → end | Top-10 start → end | Δ Top-1, pts | vs random, pts |
|---|---|---|---|---|---|
| information gain | 14.3% | 16.0 → 18.0 | 37.3 → 39.3 | +2.0 (+0.0 to +4.1) | +1.7 (−0.3 to +3.8) |
| most frequent feature | 14.0% | 16.0 → 16.7 | 37.3 → 37.7 | +0.7 (+0.0 to +1.7) | +0.3 (−0.7 to +1.6) |
| random | 3.4% | 16.0 → 16.3 | 37.3 → 37.7 | +0.3 (+0.0 to +1.1) | – |

Information-gain questions help a little, but the difference from random questions is not significant: only 14% of
questions can be answered from a published record. Part 3's `workup-eval` (real tests from MAxO, LOINC2HPO and GTR)
is the fuller evaluation of test suggestions.

## Numbers from the other parts (already done; sources)

| Part | Result | Source |
|---|---|---|
| 1 | Text extraction, strict F1: dev 0.44, held-out 0.39 (first blind run; 0.41 now) | `docs/STAGE1_PROGRESS.md` §3 |
| 1 | PMC dev, hand-checked recall 55.1% (rules) → 69.6% (+ LLM reader); vocabulary-visible recall 90.4% | `docs/STAGE1_PROGRESS.md` |
| 4 | Model explanations kept by the checks: 325 of 326 sentences (99.7%), prompt v3, 30 held-out cases | `PART4.md` |
| 4 | Adversarial set: 100% of 671 wrong sentences removed, 98.4% of 377 correct ones kept (built from the error kinds the checks target) | `PART4.md` |
| 4 | Hand labels: pilot, one annotator; the second annotator and Cohen's kappa are pending | `PART4.md` |

## Not done yet

- **Rare vs common** lists: needs the common-disease profiles (Part 2).
- **Stage 1 on the PMC test set**: ready, waiting on the re-freeze decision (Part 1).
- **Second labeller** for Part 4 (Cohen's kappa).
- **External baselines** (LIRICAL, RareBench, DeepRare): not set up.
- **Final re-run at the code freeze**: `bash scripts/run_part5.sh`.

## Caveats for the report

- Leakage control removes an annotation only when the case's own paper is its *only* source. An annotation that
  another paper also supports is kept, and its frequency may still count the test case's patients. The leakage
  numbers above are therefore a lower bound on the leakage effect. Subtracting those patients lowers the ranker's
  test Top-1 from 19.3% to 15.0-15.8%, and the combined ranking's lead grows ("Stricter leakage check").
- The absent-finding rule and the calibration were chosen on Phenopacket Store cases; there is no separate frozen
  test split for the ranker.
- `report` lists a Qwen3.6-27B re-rank row from a run that stopped after 1 case; leave it out of the report.
- LLMs may have read these published cases in training, so LLM gains are upper bounds.
