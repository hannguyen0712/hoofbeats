# Baseline, 2026-12-07: image context, next tests, follow-ups

Made from GitHub main as of 2026-12-06 (the `hoofbeats-main_21.zip` copy). Your local checkout on the Desktop is
from 2026-11-28, so pull main before re-running.

## Files
- `baseline_parts.py`: makes the scorecard. Re-run it after every change and compare:
  `python results/baseline_2026-12-07/baseline_parts.py --out results/scorecard_<date> --workup <new workup-eval folder> --compare results/baseline_2026-12-07/scorecard/scorecard.json`
- `followup_probes.json`: 22 written gene results and 16 other results with a proposed correct reading
  (have a genetic counsellor confirm the "expected" column).
- `workup_eval/`: output of `python -m hoofbeats --common none workup-eval --sample 300 --out ...` (CPU, about 2 min;
  with the GTR files in data/kb).
- `next_tests_cancer/`: the same on the 674 cancer predisposition phenopackets (`scripts/cancer_baseline_sets.py`),
  `--calibration-cases 0 --sample 1000` (76 evaluable cases).
- `scorecard/scorecard.json` and the per-case CSVs behind it.

## Numbers
Images (saved MedPix runs, Qwen3.5-9B, both images; no model was re-run):

| Set | Text Top-10 | + image Top-10 | Radiologist Top-10 | Image moved truth up / down | Image precision / recall |
|---|---|---|---|---|---|
| 99 dev cases, all three scoring fixes | 12.1 | 18.2 | 27.3 | 61 / 31 | 19.4 / 24.9 |
| 45 oncology-titled of them | 6.7 | 11.1 | 20.0 | 31 / 10 | 19.9 / 22.6 |
| 99 dev cases, default scoring | 12.1 | 16.2 | 21.2 | 53 / 42 | same |
| 40 shared cases (context / verified / definite) | 12.5 | 15.0 | 20.0 | | |

The calibration run in `results/calib` shares 40 cases with the 99-case set.

Next tests (300 held-out phenopackets, half the findings hidden):

| Policy | Top-1 after 1 test | Top-10 after 1 test | First test showed a hidden finding |
|---|---|---|---|
| workup (current ordering) | 24.7 | 48.3 | 79.7% |
| most-frequent finding | 22.7 | 48.0 | 66.3% |
| random | 22.3 | 45.0 | 11.7% |

The paper says 82% vs 12%; this run gives 79.7% vs 11.7%.
Causal gene among the gene tests of the top 1 / 3 / 5 / 10 diseases: 34.2 / 44.3 / 49.7 / 57.4%; best registered GTR
panel for the top 5: 55.4%.
Catalog: 741 tests; 13 of 25 oncology tests on the list are present by name (see `next_tests_oncology_coverage.csv`;
calcitonin and PTH are there as LOINC groups named "circulating calcium-phosphate regulating hormone concentration"
and "the parathyroid physiology"). Not there: tumour MMR/MSI, SDHB/INI1/BRG1 IHC, metanephrines, chromogranin,
germline panel or genetics referral.

Cancer phenopackets (76 cases): Top-1 25.0% before any test; after one test 30.3% (workup), 26.3% (most-frequent),
26.3% (random); the test showed a hidden finding in 76% / 71% / 12%. Causal gene among the gene tests of the top
1 / 5 / 10 diseases: 40.8 / 57.9 / 67.1%; best registered GTR panel: 75.0%.

Follow-ups (`followup_probes.json`): gene results 17/22 read as expected; other results 7/16.
Wrong now: "Pathogenic variant not detected" and "... was not identified" are added as causal; "Result: negative for
pathogenic variants" does nothing; "Heterozygous pathogenic variant in MLH1" and "A pathogenic CHEK2 variant was found"
do nothing; tumour and lab results (MMR loss, MSI, SDHB, calcitonin, metanephrines, polyps) are all read as "other".
