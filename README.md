# hoofbeats

hoofbeats supports the diagnosis of rare and common diseases. It takes a patient's notes, labs, images and HPO
terms, and ranks every disease in our knowledge base. Each disease on the screen comes with an explanation whose
sentences are checked against the evidence, the tests that would confirm or rule it out, and a way to re-score the
case when results come back.

## How it works

```
case file          Stage A            Stage 1               Stage 2                Stage 3
---------          -------            -------               -------                -------
notes        ─┐
labs, vitals  │    images are   ─>   findings:        ─>   every disease     ─>   explanations that cite
images        ├─>  described         HPO term, status,      scored with             evidence, checked
genes         │    as text           quote, grounding       likelihood ratios       sentence by sentence
HPO terms    ─┘                                             + calibrated             │
                                                            probabilities            ├─> tests to confirm or rule out
                                                                                     └─> follow-up: re-score with results
```

**Stage A: image context.** A local vision model describes each image in words. It is told not to name a
diagnosis, and any disease name it writes is never turned into a finding. The description is then read by the same
Stage 1 readers as the note, so image findings are grounded and scored like any other finding.

**Stage 1: findings.** Everything becomes one list. Each finding has an HPO term, a status (present, absent, family
history or uncertain), where it came from, and the words or value behind it.
- Rules read the note: dictionary matches on HPO names and synonyms, with negation, hedging and family-history
  rules.
- A local LLM reads the note too, mostly to catch paraphrases. Every finding it reports must quote the note word
  for word, and SapBERT links the quote to an HPO term.
- A numbers reader judges labs and vitals against their reference ranges.
- HPO terms given as input are used as they are.

**Stage 2: scoring.** The ranker follows LIRICAL. For each disease, every finding adds a log likelihood ratio:
- present: `f(u,d) / bg(u)`, the best match over the term and its ancestors, with a floor of 0.05
- absent: `(1 - f) / (1 - bg)` at half weight, and only for features the disease shows in at least 80% of cases
- `f` is how often the disease shows the feature (from `phenotype.hpoa`), and `bg` is how often diseases show it
  on average
- a reported causal gene, and a prevalence prior when common diseases are loaded, add their own terms
- optional, for the cancer predisposition check: relatives' tumours, weighted by degree of relationship and mode of
  inheritance (`use_family`), and tumour results read from the note, weighted by the germline fraction for that
  tumour type (`use_markers`, `hoofbeats/tumour_markers.tsv`)

Before a Phenopacket Store case is scored, we remove every annotation supported only by that case's own paper.
This is our leakage control. Without it, the ranker recognises the paper instead of diagnosing the patient.

Two options change the weights. `--reliability` says how often findings from a source are real: a finding with
reliability `p` counts as `p*LR + (1-p)`, so unreliable findings move toward no information. `--weights` uses
evidence weights learned by `train` with grouped cross-validation.

Probabilities come from a softmax over the top 20 diseases, at a temperature fitted on held-out diseases, scaled by
how often the true disease is in the top 20 at all.

Rare diseases come from the HPO annotations (8,465 OMIM diseases; Orphanet is optional). Common diseases are lab
profiles learned from MIMIC-IV: for each diagnosis, the share of admissions with each abnormal lab, smoothed as
`(abnormal + 1) / (measured + 2)`.

**Stage 3: grounding and review.** Each disease gets an evidence pack: the patient's findings with their quotes,
and knowledge-base facts, each re-checked. The LLM writes sentences that must end with the IDs they use, like
`[P2, K2]`. Six checks then remove a sentence if it cites nothing, cites the wrong disease's evidence, misstates a
finding's status, does not name what it cites, gets a number wrong, or claims more than the evidence shows. When a
finding matches through a broader HPO term, the sentence must keep that broader term, since the frequency belongs to
it. The review screen (`review_app.py`) shows the result; clicking a finding, or the Evidence button on a sentence, shows its evidence. Details are in
[PART4.md](PART4.md).

**Tests and follow-ups.** For every disease on screen, `workup` suggests up to three tests to confirm it and three
to rule it out, its gene test, and exome or genome sequencing. `followup` re-scores the case when results come in.

## Repository layout

```
review_app.py               review screen (Streamlit): streamlit run review_app.py
hoofbeats/                  the system as a Python package (python -m hoofbeats ...)
  __main__.py               command line: download, diagnose, evaluation commands
  data.py, intake.py        loaders (Phenopacket Store, MIMIC, MedPix, Orphanet), case files, the rules reader
  llm.py                    LLM client, re-ranking, reply cache, privacy guard
  config.py                 the frozen Stage 1 configuration (configs/stage1_v1.json)
  llm_reader.py, llm_extract.py, linker.py, numbers.py, fusion.py
                            Stage 1: LLM reader, SapBERT linker, labs and vitals, merging findings
  context.py, ask.py        images: vision-model descriptions and targeted questions
  model.py                  ontology, disease profiles, likelihood-ratio ranker, explanations
  similar.py, train.py      combined ranking (published-patient and profile similarity), learned weights
  workup.py, followup.py    test suggestions and calibrated probabilities; follow-up results
  common_hpo.py             symptom-based common-disease profiles
  grounding.py              findings tied to their exact source words and offsets
  oncology.py, markers.py, cancer_sets.py
                            cancer predisposition: syndrome families, referral level, tumour results, test sets
  predisposition.py         whole-patient criteria, PREMM5, carrier risks by age, pedigree likelihood, expected yield
  pubmed.py, figures.py     PubMed evidence and case-report figures
  fhir.py                   Epic launch (SMART on FHIR, read-only)
  pmc.py, pmc_checks.py, evaluate.py, extract_eval.py, llm_eval.py, chooser_eval.py, report.py
                            evaluation helpers, hand-check sheets, figures and tables from saved runs
  resources/                hand-made tables: abbreviations, negation cues, lab ranges, tumour rules, test burden
pipeline/                   what the review screen runs for one case
  demo_part4.py             one case through the whole pipeline: reading, ranking, explanations, tests
  grounding.py              Stage 3: evidence packs, cited explanations and the six sentence checks (V1-V6)
  literature_part4.py       paper highlights for the evidence items
  llm_part4.py              model-written explanations for a list of cases (run on Sol)
  demo_oncology.py          the oncology card on the published demo patients
  walkthrough_part4.py      one case printed stage by stage
evaluation/                 the evaluations behind the report (commands in PART4.md and PART5.md)
  eval_*.py                 ranking, leakage, similarity, text, external baseline (LIRICAL), oncology, cancer test
                            sets, tumour rules, predisposition features, referral baselines, expected yield, grounding
  e2e_part4.py              end-to-end check of the review screen's pipeline on the example cases
  adversarial_part4.py, recheck_part4.py, lit_eval_part4.py
                            grounding tests: adversarial set, re-checks of saved sentences, paper highlights
  make_label_sheet.py, score_labels.py
                            blind labelling sheets for model sentences and their agreement scores
  part4_cases*.txt, part4_adversarial.jsonl
                            grounding case lists and the adversarial test set
tests/tests.py              offline tests: python tests/tests.py
examples/                   synthetic and published demo cases (examples/heldout: notes never used for tuning)
configs/                    frozen dev/test splits and the Stage 1 configuration
data/kb/                    knowledge base files (HPO, annotations, test catalogues); the rest of data/ is downloaded
results/                    saved runs behind every number in the report
pmc_eval/                   PMC reading test set: manifest and hand-check sheets
scripts/                    Sol job scripts (including the grounding model runs), figure fetching, Part 5 re-run
docs/                       Sol guide, Stage 1 notes, test-suggestion notes and a local results viewer
Dockerfile, docker-compose.yml, Caddyfile, .streamlit/
                            deployment of the review screen
PART4.md, PART5.md          details and results for grounding and the review screen (4), data and evaluation (5)
```

All commands run from the repository root, for example `python evaluation/eval_ranker.py`.

## Setup

```bash
python3 -m venv .venv && source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest tests
python -m hoofbeats download                      # HPO + Phenopacket Store -> data/
python -m hoofbeats download-tests                # MAxO + LOINC2HPO + GTR -> data/kb (test suggestions)
git clone --depth 1 https://github.com/CHILab1/MedPix-2.0.git data/medpix-src
wget -r -N -c -np -nH --cut-dirs=1 -P data https://physionet.org/files/mimic-iv-demo/2.2/
curl -L -o data/kb/ORPHA_ICD10_mapping_en.xml \
  https://raw.githubusercontent.com/orphanet-rare-diseases-issues/RD-CODE/master/ORPHA_ICD10_mapping/ORPHA_ICD10_mapping_en.xml
```

The SapBERT linker needs `pip install -r requirements-llm.txt`. A CPU is enough.

LLM backends are global flags, so they go before the command:

```bash
# Qwen3.5-9B on a local Ollama; thinking off, or it never finishes an answer
QWEN=(--llm --llm-endpoint http://localhost:11434/v1/chat/completions --llm-model qwen3.5:9b \
      --llm-extra '{"reasoning_effort": "none"}')
# MedGemma on a local Ollama (set its context length to 16k)
MEDGEMMA=(--llm --llm-endpoint http://localhost:11434/v1/chat/completions \
          --llm-model hf.co/unsloth/medgemma-1.5-4b-it-GGUF:Q4_K_M)
# Gemini, free tier: public data only
GEM=https://generativelanguage.googleapis.com/v1beta/openai/chat/completions
FLASH=(--llm --llm-endpoint $GEM --llm-model gemini-3.8-flash --llm-key-env GEMINI_API_KEY \
       --llm-max-tokens 8192 --llm-extra '{"reasoning_effort": "low"}')
```

## Running

### One case

```bash
python -m hoofbeats --common none diagnose examples/marfan_note.json --out results
python -m hoofbeats --common none workup examples/marfan_note.json
python -m hoofbeats --common none followup examples/marfan_note.json examples/followup/marfan_followup.json --out results
streamlit run review_app.py
```

Without `--llm-endpoint`, `diagnose` runs Stage 1 with rules and numbers only, and says so.

Images in the app. The online demo (`PUBLIC_DEMO=1`) describes uploaded images with Gemini's free tier: add
`GEMINI_API_KEY = "..."` to the app's Streamlit secrets, or for the Docker setup a line `GEMINI_API_KEY=...` in a
`.env` file next to `docker-compose.yml` (kept out of git and the image; `GEMINI_MODEL` picks another Gemini model). The demo holds
no real patient data. Anywhere else, images only go to a model on the same computer (`VISION_MODEL`,
`VISION_ENDPOINT`, optional `VISION_API_KEY` and `VISION_EXTRA`), e.g. Qwen3.5-9B under vLLM on Sol with
`VISION_EXTRA='{"chat_template_kwargs": {"enable_thinking": false}}'`. A case's images go to the model together
(`VISION_IMAGES_PER_CALL`, default 2). When no image model can be used, the app says why and ranks without them.

### Cancer predisposition test sets (TP53 database, PMC-Patients, MultiCaRe)

`evaluation/eval_cancer_sets.py` tests the oncology check on three outside sources; results go to `results/cancer_sets/`.

```bash
python evaluation/eval_cancer_sets.py tp53 GermlineDownload_r21.csv
python evaluation/eval_cancer_sets.py filter pmc PMC-Patients-V2.json
python evaluation/eval_cancer_sets.py filter multicare multicare/
python evaluation/eval_cancer_sets.py family tune GermlineDownload_r21.csv
python evaluation/eval_cancer_sets.py family test GermlineDownload_r21.csv
python evaluation/eval_cancer_sets.py notes data/cancer_sets/pmc_selected.jsonl data/cancer_sets/multicare_selected.jsonl --half dev
python evaluation/eval_cancer_sets.py notes data/cancer_sets/pmc_selected.jsonl data/cancer_sets/multicare_selected.jsonl --half test
python evaluation/eval_cancer_sets.py pairs
python evaluation/eval_cancer_sets.py relabel      # saved note results under the current title labels (fetches PubMed titles once)
```

- `tp53`: every confirmed or obligatory TP53 carrier with a tumour. Their tumours, mapped to HPO, are the findings;
  the answer is Li-Fraumeni syndrome. Reports the ranking, the referral flag, and the Chompret criteria, which also
  use tumour ages and relatives.
- `filter`: streams the large files and keeps notes whose title names one predisposition syndrome (up to 60 per
  syndrome), plus a sample of tumour notes that name no syndrome or predisposition gene. It also keeps PMC-Patients
  notes from Phenopacket Store papers. MultiCaRe needs `cases.parquet` and `metadata.parquet` (pyarrow). With
  `--fresh` it leaves out every paper already in `*_selected.jsonl` or an earlier `*_fresh*.jsonl` and writes
  `<source>_fresh.jsonl`, a test set of papers never used; `--tag fresh2` makes the next one, and an existing file
  is never overwritten.
- `family`: adds relatives' tumours to the ranking. `tune` picks the weight on half the families; `test` runs once
  on the other half and locks the settings. Also reports referral with the family-history rules (Chompret, Amsterdam
  II-style, NCCN-style).
- `notes`: masks syndrome names and gene symbols, reads the note with the rules reader, and scores the ranking (per
  catalogue entry and by syndrome family, with and without tumour results), flag and suggested genes. A paper found
  in both sources is used once. Change the reader or `tumour_markers.tsv` on `--half dev` only; the first
  `--half test` run records the reader version, and later runs with a changed reader are marked as re-tests.
- `pairs`: compares what the reader takes from a note with the curated phenopacket of the same patient, and the
  ranking from each.

### Whole-patient criteria, carrier risks and expected yield

`hoofbeats/predisposition.py` adds to the cancer predisposition check (it runs inside `oncology.check`, so the card,
`diagnose --oncology` and the evaluations all get it):

- **Whole-patient criteria.** Two or more primary cancers, bilateral breast cancer, two tumours of one syndrome
  (MEN1, MEN2, VHL, breast and ovarian), polyp counts, the Jongmans checklist for children, and the published clinical
  diagnostic criteria for NF1, tuberous sclerosis, NF2-related schwannomatosis, Birt-Hogg-Dube, HLRCC, Gorlin
  syndrome, Carney complex (Stratakis 2001), ataxia-telangiectasia (ESID registry; cerebellar atrophy counted as well
  as hypoplasia) and dyskeratosis congenita (Vulliamy 2006), counted as major and minor features. Counts, ages and
  wording the findings cannot hold ("numerous cafe-au-lait spots", "a jaw cyst removed at the age of 8", "PPNAD") are
  read from the note. Hereditary diffuse gastric cancer (IGCLC 2020: diffuse-type gastric cancer or signet ring cells
  before 50, with cleft lip or palate, with lobular breast cancer, or with gastric or lobular breast cancer in a
  relative) and juvenile polyposis (WHO: juvenile polyps with more than five polyps, polyps in the stomach and the
  bowel, or a relative with polyps) are read from the note. Each raises the level to at least germline
  review suggested, with its source.
- **PREMM5** for Lynch syndrome (Kastrinos et al., J Clin Oncol 2017), from the patient's and relatives' cancers and
  ages; a criterion at 2.5% or more when a Lynch-spectrum cancer is present.
- **Referral tiers.** `referral["tier"]` is `criteria` (tier 1, *refer*: a published criterion is met: family
  history, a tumour result, a tumour testing guideline or a whole-patient criterion, each with its source), `pattern`
  (tier 2, *consider review*: no criterion, but 85% or more of the probability is on syndromes, `TIER2_SHARE`) or
  `low`; `referral["refer"]` is tier 1 or 2, and the card shows the tier. The referral model's level and score are
  still computed and shown beside it, but no longer decide the referral: its *germline review suggested* referred
  about three in four held-out Phenopacket Store tumour patients without a syndrome (tiers: one in twenty) and 4% of
  published patients without cancer (tiers: 0.2%), and on the dev notes it gained 12 points of sensitivity for 17
  of specificity (`evaluation/eval_oncology.py`, `evaluation/eval_predisposition.py notes`).
- **Relatives** come from the family history table, or else from the note, with degree, side of the family, sex and age.
- **Tumour and age evidence.** `resources/age_risk.tsv` (built by `scripts/build_age_risk.py`, which holds every cited
  input) gives how much more often carriers develop each cancer at each age than the population: Lynch syndrome by gene
  and sex (Prospective Lynch Syndrome Database), BRCA1/2 (Antoniou et al. 2003) and Li-Fraumeni (Mai et al. 2016),
  against SEER (`resources/population_cancers.tsv`). A cancer at an age gives a likelihood ratio among cancer patients
  of that age.
- **Pedigree likelihood.** Each relative's cancers are scored the same way, weighted by the chance that relative carries
  the patient's variant under dominant inheritance from either parent.
- Both are added to the combined ranking of the matching syndromes (Li-Fraumeni, Lynch, HBOC) with weights 4 and 8,
  tuned on the dev case-report notes by syndrome-family MRR in the oncology repository.
- **Expected yield.** How much more likely a germline panel is to find a pathogenic variant than in unselected
  patients with cancer: 13.3% of unselected adults (INTERCEPT; odds x1.38 below 50) and 8.5% of children (Zhang et
  al. 2015), updated by the gene likelihood ratios weighted by each gene's share of carriers; PREMM5 or a tumour
  result's germline fraction is used when higher. It is shown as a ratio ("x2.2 that of unselected patients with
  cancer") with the model's rate beside it: `python evaluation/eval_yield_calibration.py` checks it against published yields by
  cancer type (INTERCEPT, Tempus, Zhang), relative to each cohort's overall rate, for a patient with one tumour and no
  family history. The order is mostly right (Spearman 0.69 over 16 groups, median 1.15-fold error), but ovarian
  cancer is overstated and cancers without carrier tables (melanoma, bladder, lung) stay at the starting rate, so the
  rate is not a calibrated risk.

```bash
python evaluation/eval_predisposition.py notes                  # dev half -> results/oncology/predisposition_dev.md
python evaluation/eval_predisposition.py notes --half fresh     # papers never used before (evaluation/eval_cancer_sets.py filter --fresh), once
python evaluation/eval_predisposition.py notes --half fresh2    # the next new set (filter --fresh --tag fresh2), once
python evaluation/eval_predisposition.py tp53 GermlineDownload_r21.csv     # test families
```

`notes` reports the ranking with and without the carrier evidence, sensitivity and specificity of each referral
signal and of the two tiers, the signals added one at a time (published guideline rules first, with 95% bootstrap
intervals over syndromes for sensitivity and over papers for specificity), and AUCs. Family ranks count only the
syndrome families (a random order would put the right one in the top 10 for about 5% of notes, as the report says).
`evaluation/eval_oncology.py` lists, for each group of Phenopacket Store patients, the diseases where the ranker and the
combined ranking disagree at Top-1 and what the combined ranking puts first: for held-out patients with a tumour,
ten metachondromatosis patients with the same two findings, ranked below a one-term bone dysplasia that is not a
CPS, explain why the combined ranking trails the ranker there; `tp53` ranks Li-Fraumeni four ways (no evidence, tumour and age, pedigree, both). Each fresh set
writes `results/oncology/predisposition_<half>_started.json`, and a second run needs `--again`. The note test half
was read once by `evaluation/eval_cancer_sets.py`, so it is not offered here.

Masking also removes syndrome abbreviations and eponyms ("TSC", "Birt-Hogg-Dube", "Gorlin-Goltz"). Each note records
its cues (`cancer_sets.cues`): a leftover abbreviation, inheritance wording or a genetic test result, which tell a
reader the diagnosis is already known. `notes` reports syndrome notes with and without a cue; the no-cue row is the
better estimate for an undiagnosed patient. `python evaluation/eval_predisposition.py cues fresh` adds the column to a run made
before cues were recorded, without scoring again.

**Results.** Generated by `python evaluation/eval_numbers.py --readme README.md` from the saved results
(`results/oncology/numbers.md` lists every number with its file, and `numbers.tex` holds them as LaTeX macros for
a paper). The dev column is the current system; each fresh column is the system as it was on the day of its run.

<!-- numbers:predisposition-notes -->
|  | dev |
|---|---|
| syndrome / other tumour notes | 775 / 577 |
| tier 1 (refer): sensitivity / specificity % | 58.8 / 89.9 |
| tiers 1 and 2: sensitivity / specificity % | 63.9 / 87.3 |
| tier 1 sensitivity, notes without / with a cue % | 53.4 / 63.4 |
| published guideline rules alone: sensitivity / specificity % | 29.7 / 95.0 |
| share >= 1.4% (earlier flag): sensitivity / specificity % | 70.5 / 36.9 |
| AUC: share / expected yield / PREMM5 | 0.62 / 0.61 / 0.83 |
| family Top-1 / Top-3 %, without → with the evidence | 43.7 → 46.2 / 65.4 → 67.2 |
<!-- /numbers -->

<!-- numbers:predisposition-heldout -->
| held-out Phenopacket Store patients | value |
|---|---|
| tier 1: sensitivity, CPS patients | 40.0% (11.4 to 67.4) |
| tier 1: specificity, other tumour patients | 96.0% (86.8 to 100.0) |
| tiers 1 and 2: sensitivity, CPS patients | 60.0% (35.3 to 84.2) |
| tiers 1 and 2: specificity, other tumour patients | 95.2% (85.7 to 100.0) |
| published patients without cancer referred (control) | 0.2% (1 of 500) |
<!-- /numbers -->

**Language-model baseline.** `evaluation/eval_llm_referral.py` asks a language model alone whether to refer, given the same
masked note (sentences that held a masked name are dropped), and compares it with the tiers on the same notes:

```bash
sbatch scripts/sol_llm_referral.sbatch                        # Sol: vLLM with Qwen2.5-7B-Instruct, dev notes
ARGS="--half fresh" sbatch scripts/sol_llm_referral.sbatch    # a fresh set; the model is not tuned on it
LLM_ENDPOINT=http://127.0.0.1:11434/v1/chat/completions LLM_MODEL=qwen2.5:7b-instruct python evaluation/eval_llm_referral.py
```

It writes `results/oncology/llm_referral/notes_<half>_<model>.csv` and `.md`: sensitivity and specificity for the
model and for tiers 1 and 1 + 2, on all notes and on syndrome notes without a cue, and the AUC of the model's
probability. Run `evaluation/eval_predisposition.py notes` on the same set first so the tiers can be compared. In the oncology
repository, Qwen2.5-7B-Instruct referred 53.1% of fresh syndrome notes at 83.3% specificity, against 57.7% at 87.1%
for the tiers. `scripts/sol_run.sh` runs such a script when `SCRIPT` is set.

### Case notes for the published examples

The website's examples (`examples/published/`) are de-identified published patients from Phenopacket Store. To show
their case text instead of the curated findings, fetch it from PubMed Central open access (needs internet; articles
with a no-derivatives licence or outside open access are skipped and keep their curated findings):

```bash
python scripts/add_case_notes.py                    # shows what it found in results/case_notes_review.md
python scripts/add_case_notes.py --write --check    # saves note_text and prints each example's rank
python scripts/add_case_notes.py examples/published/men2a.json --paragraphs men2a.json=4,5 --write --check
```

Syndrome names and gene symbols are masked (`--no-mask` keeps them); `--keep-terms` keeps the curated findings beside
the note. Each patient's own paper stays excluded from the knowledge base.

The figures a PMC case text cites ("Figure 2A", "Figs. 3-5"; supplementary figures are skipped) come from the PMC
Cloud Service. `hoofbeats/figures.py` finds them in the article, checks the licence (Creative Commons only) and each
file's checksum, and caches them unchanged under `data/pmc/figures/<PMCID>/`; cases with only a PMID are looked up
with the NCBI ID converter. Case files get the figures copied next to them and added to their `images`, so the site
shows them in the imaging section and the image model describes them; for the PMC text set and the case-report
notes, `data/pmc/figures/index.json` lists each case's figures and nothing frozen is changed:

```bash
python scripts/fetch_figures.py --dry-run                       # the published examples: figures cited
python scripts/fetch_figures.py                                 # download and add them to the examples
python scripts/fetch_figures.py my_case.json                    # any case file with source.pmcid or source_pmids
python scripts/fetch_figures.py --manifest                      # the PMC text set (after python evaluation/eval_text.py fetch)
python scripts/fetch_figures.py data/cancer_sets/pmc_selected.jsonl   # case-report notes (id, pmid/pmcid, text)
python scripts/fetch_figures.py --all                           # all of the above
```

### Epic (SMART on FHIR)

`hoofbeats/fhir.py` reads one patient from Epic over FHIR R4 into a case file. It reads the patient, problem list and
past history, labs, vital signs, genomic results, family history, the 5 latest clinical notes and imaging reports.
Notes, problems and family history go into `note_text` under their own headings, so Stage 1 reads them like any note.
Numeric labs go to `labs`, vitals to `vitals`, and genes with a pathogenic or likely pathogenic result to `genes`.
Access is read-only. `--login` signs in through the browser (standalone launch, PKCE); `--backend-key` uses SMART
backend services; `--token` takes a token you already have.

```bash
python -m hoofbeats epic-import --iss https://fhir.epic.com/interconnect-fhir-oauth/api/FHIR/R4 \
    --client-id $EPIC_CLIENT_ID --login
python -m hoofbeats epic-import --iss $ISS --client-id $EPIC_CLIENT_ID --backend-key key.pem --kid k1 --patient $ID
python -m hoofbeats epic-import --iss $ISS --token $TOKEN --patient $ID
```

Launch from Epic. Register the app at fhir.epic.com with the app's URL as both launch URL and redirect URI, and the
scopes in `fhir.SCOPE_EHR`. Then set these for `review_app.py`:

- `EPIC_CLIENT_ID`, plus `EPIC_CLIENT_SECRET` for a confidential client
- `SMART_REDIRECT_URI`: the app's URL
- `SMART_ALLOWED_ISS`: the FHIR base URLs to accept, comma-separated; default the Epic sandbox

Epic opens the app with `iss` and `launch`. The app signs in with PKCE, reads that patient and opens the findings
page already filled in.

Demo from Epic's sandbox, once the app is registered: set the variables above on the demo server, open the app from
a sandbox test patient in Epic's launchpad, check that the findings page shows the notes, labs, gene results and the
family history table, then run the diagnosis; the cancer predisposition card uses all of them. Choose a test patient
with a tumour or a family history of cancer, or the card stays low. The same path is tested offline on an
Epic-shaped record (`TestFhir`).

Data policy. Patients from Epic's sandbox (`EPIC_SANDBOX_HOSTS`, default `fhir.epic.com`) are public test data and
marked `open`. Patients from any other Epic system are `local_only`: no online LLM or image model. The public demo
(`PUBLIC_DEMO=1`) refuses launches from anything but the sandbox.

### Rare-disease ranking (Phenopacket Store)

```bash
python -m hoofbeats --common none benchmark  --sample 0 --out results/main     # all 3,006 cases
python -m hoofbeats --common none sequential --sample 0 --out results/main
python -m hoofbeats --common none train --sample 0 --weights-out results/train/weights.json
python -m hoofbeats --common none --weights results/train/weights.json benchmark --sample 0 --out results/weighted
python -m hoofbeats --common none workup-eval --sample 300 --out results/workup_eval
```

- `--sample 0` means every case, with at most five per disease.
- `benchmark` also runs the ablations: absent findings, leakage control, gene, onset and sex.
- `train --kb-size` adds features for how many annotations and papers a disease has. They are off by default
  because they learn the footprint of leakage control rather than anything about the patient.
- `diagnose --combined` adds a second list: the ranker plus similar published patients and disease profiles
  (`hoofbeats/similar.py`). Its weights and ranker settings were chosen on dev and confirmed once on test2, a
  held-out set of never-ranked patients (`python evaluation/eval_ranker.py dev`, then `test2`; `alt-dev` compares other ranking systems; results in PART5.md).
- With `--combined`, a case's reported genes' diseases come first (`evaluation/eval_external.py`; results in PART5.md).
- The website orders its rare-disease list with the combined ranking and calibrated % (`CombinedRanker.CALIB`), shows
  each disease's most similar published patient, and always keeps the ranker's own first choice on the list.
  `RANKING=original` shows the ranker alone (results in PART5.md, "On the website").
- `python evaluation/eval_leakage.py dev|test` repeats the ranker and combined results with a stricter leakage rule: the case's
  own patients are also taken out of frequencies that other papers share (results in PART5.md).
- `diagnose --oncology` adds a cancer predisposition check: the share of the ranker's probability on predisposition
  syndromes, a referral level (low, possible, germline review suggested, likely) from a small model fitted on
  case-report notes (`evaluation/eval_cancer_sets.py flag`), their HPO tumour annotations and germline genes to consider
  (`hoofbeats/oncology.py`; `evaluation/eval_oncology.py`, `pipeline/demo_oncology.py`; results in PART5.md). The website's results page
  shows the same check as a card: the level, the leading syndromes with their rank in the full list and their tumour
  types, the genes to consider and, after a gene result, the new leaders. Tumours that guidelines say warrant germline
  testing on their own (medullary thyroid carcinoma, colorectal cancer before 50 and others, with sources in
  `hoofbeats/resources/germline_tumours.tsv`) raise the level to at least germline review suggested and add their
  genes (`python evaluation/eval_tumour_rules.py`). The Revised Bethesda criteria for Lynch are checked too (tumour MSI or
  mismatch-repair testing first). It uses the rare-disease knowledge base and
  the combined ranking, with the published patients from `data/kb/patient_library.json.gz` (220 KB, committed, so the
  deployed site has them; rebuild with `python -m hoofbeats.similar data/phenopacket-store data/kb/patient_library.json.gz`
  after a new Phenopacket Store release). `LIBRARY` points elsewhere; `ONCOLOGY_CARD=0` turns the card off. It adds
  about 6 s and 220 MB to each analysis.
- `--partial-weight` and `--lr-floor` change the main ranker: how much a match through a broader HPO term counts, and
  the lowest LR a present finding can give. The defaults (1 and 0.05) are the shipped ranker.

### Language models

```bash
python -m hoofbeats --common none "${QWEN[@]}" llm-bench --llm-cases 100 --out results/compare
python -m hoofbeats --common none "${QWEN[@]}" llm-bench --llm-cases 100 --rerank-shuffle --out results/compare
```

`llm-bench` runs the same cases three ways: the ranker alone, the ranker with the LLM re-ranking its top 10, and
the LLM alone, on the first 100 evaluable cases of the default 300-case sample. Each comparison gets a paired confidence interval and a count of the cases that moved up or down.
`--rerank-shuffle` shows the LLM the shortlist in a random order, to test whether it just keeps the order it was
given. Run it on the same cases as the unshuffled run and compare the two.

### Images (MedPix)

```bash
python -m hoofbeats --common none "${QWEN[@]}" medpix --medpix data/medpix-src/MedPix-2-0 \
  --orphadata-xml data/kb/ORPHA_ICD10_mapping_en.xml --only-labeled --max-images 2 --images-per-call 2 \
  --out results/medpix_all
python -m hoofbeats --common none "${QWEN[@]}" medpix-context --medpix data/medpix-src/MedPix-2-0 \
  --split all --limit 40 --max-images 2 --conditions text,context,verified,reference \
  --reliability-out results/medpix_context/rel.json --out results/medpix_context
python -m hoofbeats --common none "${QWEN[@]}" medpix-context --medpix data/medpix-src/MedPix-2-0 \
  --split all --limit 40 --max-images 2 --conditions context --context-no-history --out results/medpix_context
```

- `medpix` runs all 192 cases whose diagnosis is in the knowledge base. It compares the history and exam text,
  the text with the LLM's image findings, the image findings alone, and the text with the radiologist's findings.
- `medpix-context` runs Stage A on a smaller set. `text` is the history and exam alone, `context` adds the image description, `verified` keeps only findings the
  vision model confirms on a second look, and `reference` adds the radiologist's findings as an upper bound.
- `--context-no-history` shows the vision model only the images, age and sex. If image context still helps, the
  gain comes from the images and not from the history.
- `--reliability-out` writes how often the described findings match the radiologist's. Measure it on one set of
  cases and pass it with `--reliability` on others (`--exclude-cases` keeps the two sets apart).
- `--context-samples 5` describes each image five times (the first at temperature 0, the others sampled) and keeps
  only the findings at least `--context-agree` of them report (default 2). Findings the model makes up once are
  dropped, and real findings the first description missed are kept. It needs five times the vision-model requests.
  In `medpix-context`, the `consensus` condition shows it next to `context`:

  ```bash
  python -m hoofbeats --common none "${QWEN[@]}" --context-samples 5 medpix-context \
    --medpix data/medpix-src/MedPix-2-0 --split all --limit 40 --max-images 2 \
    --conditions text,context,consensus,reference --out results/medpix_context
  ```
- `--context-read findings` makes Stage 1 read only each image finding's name, location and confidence, and the
  pertinent negatives, not the explanations and summary around them.
- Both options are off by default, and they work the same way in `diagnose`, `multimodal` and `medpix-context`.
- With `--llm-endpoint` (and `--llm-model`), `medpix-context` reads the history, the image descriptions and the
  radiologist's findings with the full Stage 1 (rules, numbers, LLM reader and SapBERT linker), as `diagnose` does;
  without it, with the rules and numbers only. The precision and recall scores and the `consensus` votes use the same
  reader. The rules alone map many radiology phrases to nothing ("enlarged spleen", "renal mass", "ventricular
  enlargement"), so compare models under the full Stage 1.
- The `asked` condition ranks with the image description (the `consensus` one when that condition runs too), then
  asks the vision model about the top `--ask-diseases` diseases' imaging findings that the case does not state yet,
  at most `--ask-findings` per case. Each is asked both ways ("Is there X?", "Is the image free of X?"), and its
  belief is (P(yes) + 1 - P(yes, free of X)) / 2 from the first answer token's probabilities, so a model that says
  yes to everything stays at 0.5. Findings at or above `--ask-threshold` (default 0.7) are added. Only findings of
  the imaged body region are asked, and never tumour types. `--ask-model` / `--ask-endpoint` pick another model
  for the questions (its server must return logprobs). The summary scores the asked findings at thresholds 0.5 to
  0.9; choose one on one split and report it on another.
- The summary table now has the median rank, and each image score also has a lenient version that counts close
  terms as agreeing (siblings under a narrow "Abnormal ..." parent, such as ventriculomegaly and hydrocephalus).
- `scripts/sol_vision_models.sbatch` runs Qwen2.5-VL-7B, Qwen3.5-9B (one and two images per request) and
  Lingshu-7B on the 99 hand-checked cases under the full Stage 1, with consensus and `asked` (questions answered by
  Lingshu-7B). Download the models first (see the top of the script).
- Body-part filter (on by default): a present finding read from `image_context` must belong to the organ systems of
  the imaged body part (the images' `location`), plus tumours, oedema and vessels, which can be anywhere. Most
  findings outside it are links the reader forces for words HPO has no term for ("midline shift" read as an ECG or
  spine term), and each one lifts hundreds of unrelated diseases above the true one. Dropped findings are listed in
  the case's provenance (`outside_body_part`) and warnings. Images without a known location are not filtered;
  `--no-image-region-filter` turns it off. In medpix-context the radiologist's findings (`reference`) are not
  filtered, and each row now saves the scored HPO terms (`terms`) for analysis per finding.
- `--series-prior a,mu` sets how n/m annotation frequencies are shrunk: (n + a*mu)/(m + a). The default 2,0.5 is the
  old (n+1)/(m+2). Diseases known from one report with 100+ features, each at 1/1 = 67%, take some credit for
  almost any finding; 4,0.3 pulls single-patient features down to 44%. It changes the ranker for every case, so check
  it on the rare benchmark before making it the default.
- `--reliability '{"image_context": 0.2}'` counts image findings at 20% (each LR becomes 0.2*LR + 0.8): a wrong
  image finding then costs little, and a right one still helps.
- `scripts/sol_ranking_fixes.sbatch` compares these on the same 99 cases, reusing the vision-models run's cache:
  no fixes, body-part filter, + reliability, + series prior, all, for Qwen3.5-9B (2 images per request) and
  Qwen2.5-VL-7B.

### Rare and common diseases (MIMIC-IV demo)

```bash
python -m hoofbeats learn-common --mimic data/mimic-iv-demo/2.2 --min-adm 3 \
  --orphadata-xml data/kb/ORPHA_ICD10_mapping_en.xml
python -m hoofbeats mimic --mimic data/mimic-iv-demo/2.2 \
  --orphadata-xml data/kb/ORPHA_ICD10_mapping_en.xml --out results/mimic
```

`learn-common` holds out patients, not admissions. `mimic` scores the held-out admissions three ways (prior only,
labs only, labs and prior), against the primary diagnosis and against any diagnosis.

### Common diseases from symptoms (HPO common-disease annotations)

Lab profiles only score labs. Symptom profiles add common diseases scored from any finding, with the same
likelihood ratios as rare diseases. They come from the HPO common-disease annotations (Groza et al., AJHG 2015:
3,145 diseases keyed by MeSH, mined from PubMed abstracts). Put the files in `data/kb/common-diseases/`, or a
single table in `data/kb/common_hpo.tsv`, and every command picks them up unless it runs with `--common none`:

```bash
python -m hoofbeats --common-hpo data/kb/common-diseases diagnose examples/wilson_labs.json --out results
COMMON_HPO=data/kb/common-diseases streamlit run review_app.py        # the review screen
```

- Accepted files: HPOA-style tables (`database_id, disease_name, qualifier, hpo_id, reference, frequency`), the
  older per-disease `.tab` files with or without a header, and a folder of either. MeSH ids such as `D003924`
  become `MESH:D003924`. An id that is already a rare disease or lab profile is skipped, never overwritten.
- The mined annotations give no frequencies, so each counts at `--common-hpo-freq` (default 30%). Explanations
  for those diseases state no frequency, and list nothing as "usually present". A `frequency` column is used when
  present, so a curated table can replace the estimates.
- Priors: a `prevalence` column (0.001, 0.1%, 1/1000) sets a disease's prior. Without one, all symptom-profile
  diseases share `--common-hpo-mass` (default 0.5) evenly, next to 4% for all rare diseases together.
- The rare-disease list does not change order in our checks, but adding diseases changes each finding's
  background frequency, so ranking numbers in this README were measured with `--common none`.
- Known gaps: diseases with many mined annotations match more findings, so they are favoured; a disease can appear
  twice when it has both a lab profile (ICD-10) and a symptom profile (MeSH); none of this is evaluated yet.

### Stage 1 on ASU Sol

The LLM reader runs in a vLLM server on the same GPU node, bound to 127.0.0.1. hoofbeats refuses any other
endpoint for patient text. The one-time setup is in [docs/SOL.md](docs/SOL.md). From the repo root on Sol:

```bash
sbatch scripts/sol_diagnose.sbatch                                       # all example cases
bash scripts/sol_run.sh --common none diagnose examples/marfan_note.json --out results   # inside an allocation
```

`scripts/sol_run.sh` starts vLLM, runs the command against it and stops it. Replies are cached in
`results/llm_cache/`. After you copy that folder back, the same command runs on a laptop with
`--llm-offline --llm-cache results/llm_cache`.

### Reproducing the report numbers

```bash
bash scripts/run_part5.sh               # benchmark (500 and all cases), sequential (300), evaluation/eval_part5.py, report
NOTE="final" bash scripts/run_part5.sh  # the same, with the runs labelled
python evaluation/eval_part5.py tables             # only the tables, from runs already saved
```

This takes about five minutes on a laptop without a GPU. `evaluation/eval_part5.py` adds what the commands do not print:
Top-5, a 95% interval on every metric, and the dataset counts. It writes `results/part5/`. [PART5.md](PART5.md)
names the saved file behind every number.

### Output

Every run writes `<out>/runs/<id>.txt`, a readable log with the settings, output, metrics and any error, and
`runs/latest.txt` is always the newest. `report --results results --latex` makes a new numbered folder of figures,
CSV and LaTeX tables each time. LLM replies are cached in `<out>/llm_cache/`, so a run that stopped on a quota only
sends the requests it has not sent yet. `--dry-run` counts the requests a command would send, and `--note "..."`
labels a run.

To browse results, run `python -m http.server 8000 --bind 127.0.0.1` and open `localhost:8000/docs/`.

## Current results

Phenopacket Store 0.1.27, HPO 2026-09-01, seed 13. Intervals are 95% and resample diseases, not cases.
"Evaluable" means the true disease still has annotations after leakage control (1,969 of 3,006 cases).

| Ranking, 3,006 cases | Top-1 | Top-10 |
|---|---|---|
| all cases | 18.8 (16.4–21.2) | 32.9 |
| evaluable cases | 28.7 (25.4–32.0) | 50.3 |
| no leakage control | 70.3 | 85.1 |

- **Leakage control matters most.** Without it, Top-1 is 3.7 times higher.
- **A causal gene** adds 22.8 points of Top-1. Counting every absent finding at full weight costs 3.8 points. Age
  of onset and sex change nothing.
- **Learned weights** raise evaluable Top-1 to 30.6% on held-out diseases and papers (+1.9, +0.2 to +3.5).
- **Probabilities:** the expected calibration error is 0.064, against 0.192 for a softmax over all diseases.
- **Sequential questions** (1,914 cases): asking about the finding with the most information gain adds 1.2 points
  of Top-1 after five questions (+0.4 to +2.0). Only 13–15% of the questions can be answered from a published
  record.
- **Test suggestions** (300 cases): the first suggested test reveals a hidden finding in 82% of cases, against 12%
  for a random test.
- **Qwen3.5-9B** (100 cases): re-ranking adds 1.0 point of Top-1 (0.0 to +3.3), moving one case up and none
  down. With the shortlist shuffled, Top-1 does not change (0.0, −2.7 to +3.2; 4 cases up, 5 down). Alone, the
  model is 16.0 points below the ranker.
- **Images, 40 MedPix cases** (Stage A): image context raises Top-1 from 2.5% to 10.0%, and to 10.0% without the
  history too. But only 4 of the 70 described findings match the radiologist's.
- **Images, all 192 MedPix cases**: the LLM's image findings add 1.6 points of Top-1 (0.0 to +4.2) and 0.5 points
  of Top-10 (−1.8 to +2.6) to the text. The radiologist's findings add 6.2 points of Top-10 (+2.1 to +10.7). The
  LLM's findings match the radiologist's 19.4% of the time.
- **MIMIC-IV demo** (59 primary diagnoses): labs and prior put 13.6% in the top three, the prior alone none. No
  rare diagnosis reaches the top ten when ranked with common ones.
- **Stage 1** (172 PMC test cases): all readers together find 74.7% of the gold terms stated in the text, at about
  76% estimated precision.
- **Cancer predisposition, TP53 database** (890 carriers in 714 held-out families): relatives' tumours raise
  Li-Fraumeni Top-10 from 19.6% to 35.7% (+16.2, +12.9 to +19.6); the family-history rules raise referral
  sensitivity from 59.3% to 74.5%. Ranking by syndrome family raises Top-10 from 19.8% to 64.4% (all 1,827
  carriers).
- **Cancer predisposition, case reports** (test half: 897 syndrome notes, 609 tumour notes without one): Top-10
  among syndromes is 65.0% per entry and 69.0% by family (Li-Fraumeni 34% → 66%). Tumour results add 0.7 points
  to ranking and raise referral for Lynch from 78% to 90%, CMMRD 88% → 100% and Muir-Torre 90% → 100%, with
  specificity 40.6% → 40.4%. About 11 of 135 tumour-result reads were wrong on manual review (before weighting by
  tumour type).
- **Grounding** (314 model-written sentences on 30 held-out cases): wrong sentences among those shown fell from
  6.4% to 0.3%. On an adversarial set of 1,218 sentences, the new checks remove every wrong sentence and keep 98.5%
  of the correct ones.

## Rules we keep

- The model never sees the answer. The case's own paper is removed from the knowledge base, diagnoses are removed
  from notes, and MedPix captions and radiologist findings are only used for scoring.
- Patient text and images stay on our own machines. The readers refuse remote endpoints, and this is enforced in
  code. Credentialed MIMIC data stays under `/secure` and is never committed or pasted anywhere.
- Gemini's free tier may use prompts for training, so we only send it public data.
- Ties count against the true disease, and we report evaluable cases next to all cases.
- LLM output is checked before anyone sees it.

## Known gaps

- The true disease is outside the top 50 for about a third of evaluable cases. Tests and re-ranking cannot fix
  that, which is why exome or genome sequencing is always suggested.
- Common-disease profiles only see labs, and the demo has 3 to 12 admissions per disease.
- The local vision model captures little of what a radiologist reports.
- The LLM and image runs are small, so their intervals are wide. Published cases may be in the models' training
  data, so their gains are upper bounds.
- The grounding labels: one sheet was made with AI help and checked by one of us; a second sheet was labelled by
  hand by two other team members together, blind to the checks (Cohen's kappa 0.95). Both cover 30 test cases.
- External baselines (LIRICAL, RareBench, DeepRare) are not set up yet.
- Case-report labels come from note titles. Most notes labelled rhabdoid predisposition are adult SMARCA4- or
  SMARCB1-deficient carcinomas, not predisposition cases. The tumour-result reader and table were set after reading
  results on all notes, before the dev/test split existed.
- The family-history rules approximate guidelines without a pedigree, and their false-flag rate is unmeasured: every
  TP53 carrier has the syndrome. The TP53 family test was run twice (the weight range was widened after the first).
- Phenopacket Store cases arrive already coded in HPO, so the ranking results leave out reading errors. The
  end-to-end evaluation on PMC cases is next.

## Data and credits

HPO and annotations (HPO license), Phenopacket Store (BSD-3), MAxO, LOINC2HPO, NCBI GTR, Orphanet ICD-10 mapping
(CC BY 4.0), MIMIC-IV demo (ODbL), MIMIC-IV (PhysioNet credentialed), MedPix 2.0 (no license stated; ask before
redistributing), MedGemma (HAI-DEF terms). Scoring follows LIRICAL (Robinson et al., AJHG 2020).

This is a research tool. It is not for clinical decisions.
## License

The code and documentation in this repository are released under the GNU General Public License v3.0 (see `LICENSE`). The license does not cover third-party data, ontologies or models, which keep their own licenses and notices (see Data and credits above).

© 2026 Anushree Bhure, Han Nguyen, Deepanjali Thota, Kumar Chaudhary, Varshan Reddy Mallipeddi

Developed as a course project for CSE 576: Topics in NLP, Fall 2026, at Arizona State University.
Course instructor: Dr. Vivek Gupta.
