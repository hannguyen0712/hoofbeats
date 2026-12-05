# Oncology: cancer predisposition syndromes (2026-12-05)

304 syndromes (a neoplasm annotation and a gene from the CPS list or a cancer word in the name, plus every Fanconi anemia group). Up to 10 patients per disease and group; dev = diseases on the dev side, held = the rest. Annotations supported only by the patient's own paper are removed. Referral threshold chosen on dev (90% sensitivity): 0.014.

## dev, cps (63 patients, 7 diseases)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 11.1 (1.4 to 25.4) | 38.1 (15.6 to 62.9) | 20.3 (6.6 to 38.1) |
| combined | 39.7 (15.8 to 64.7) | 66.7 (37.1 to 89.1) | 48.4 (23.6 to 72.3) |
| combined, cancer-clinic prior | 42.9 (19.0 to 67.2) | 68.3 (39.1 to 90.5) | 51.5 (25.7 to 74.1) |
| ranker + gene | 44.4 (23.1 to 63.2) | 63.5 (33.3 to 90.2) | 51.6 (27.3 to 73.2) |
| combined + gene | 66.7 (36.5 to 88.7) | 84.1 (52.4 to 100.0) | 74.5 (45.1 to 93.9) |

## dev, cps + tumour (48 patients, 9 diseases)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 14.6 (0.0 to 31.2) | 31.2 (4.8 to 62.2) | 21.2 (3.3 to 43.1) |
| combined | 39.6 (12.2 to 67.2) | 70.8 (43.5 to 92.3) | 48.8 (21.5 to 73.0) |
| combined, cancer-clinic prior | 39.6 (12.2 to 67.2) | 75.0 (47.1 to 97.0) | 50.3 (23.0 to 73.8) |
| ranker + gene | 25.0 (4.9 to 44.5) | 72.9 (36.4 to 94.9) | 39.7 (17.6 to 59.4) |
| combined + gene | 77.1 (48.7 to 95.4) | 89.6 (63.0 to 100.0) | 83.2 (57.2 to 97.2) |

## dev, other + tumour (17 patients, 14 diseases)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 0.0 (0.0 to 0.0) | 17.6 (0.0 to 36.8) | 5.1 (0.3 to 10.4) |
| combined | 11.8 (0.0 to 27.8) | 11.8 (0.0 to 27.8) | 12.9 (0.7 to 28.6) |
| combined, cancer-clinic prior | 11.8 (0.0 to 27.8) | 11.8 (0.0 to 27.8) | 12.6 (0.6 to 28.5) |
| ranker + gene | 11.8 (0.0 to 27.8) | 29.4 (6.2 to 52.9) | 16.6 (3.3 to 32.2) |
| combined + gene | 35.3 (12.5 to 60.0) | 41.2 (17.6 to 66.7) | 36.6 (13.9 to 60.5) |

## dev: referral flag and gene panel

| measure | value |
|---|---|
| sensitivity, CPS patients | 90.1 (76.0 to 100.0) |
| specificity, other tumour patients | 76.5 (50.0 to 100.0) |
| AUC | 0.93 |
| causal gene in panel (CPS of combined top 10) | 68.5 (42.4 to 86.9) |
| median panel size | 4 genes |

## held, cps (23 patients, 7 diseases)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 26.1 (6.7 to 63.6) | 52.2 (21.7 to 95.5) | 35.0 (13.0 to 74.2) |
| combined | 34.8 (9.1 to 80.0) | 47.8 (15.4 to 95.5) | 39.9 (12.6 to 85.9) |
| combined, cancer-clinic prior | 34.8 (9.1 to 80.0) | 52.2 (24.2 to 95.5) | 41.9 (14.2 to 87.5) |
| ranker + gene | 39.1 (10.0 to 87.5) | 78.3 (44.4 to 100.0) | 53.4 (26.9 to 91.7) |
| combined + gene | 56.5 (20.7 to 95.5) | 91.3 (75.0 to 100.0) | 68.7 (47.8 to 96.6) |

## held, cps + tumour (42 patients, 10 diseases)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 52.4 (13.2 to 86.7) | 66.7 (29.4 to 95.9) | 57.9 (21.5 to 89.0) |
| combined | 26.2 (2.5 to 65.7) | 66.7 (30.4 to 95.8) | 41.2 (14.4 to 70.9) |
| combined, cancer-clinic prior | 26.2 (2.5 to 65.7) | 66.7 (30.4 to 95.8) | 41.7 (15.0 to 71.6) |
| ranker + gene | 59.5 (23.7 to 89.7) | 69.0 (30.0 to 98.4) | 64.1 (27.1 to 93.0) |
| combined + gene | 57.1 (20.6 to 90.0) | 76.2 (45.0 to 100.0) | 64.7 (30.0 to 93.4) |

## held, other + tumour (126 patients, 52 diseases)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 18.3 (6.1 to 32.2) | 23.8 (11.3 to 38.2) | 20.7 (8.7 to 34.7) |
| combined | 21.4 (9.4 to 35.8) | 28.6 (13.9 to 45.2) | 23.9 (11.1 to 38.8) |
| combined, cancer-clinic prior | 21.4 (9.4 to 35.8) | 28.6 (13.9 to 45.2) | 23.7 (11.1 to 38.3) |
| ranker + gene | 23.0 (10.4 to 37.8) | 32.5 (17.4 to 48.8) | 25.5 (12.7 to 39.8) |
| combined + gene | 33.3 (18.0 to 51.2) | 75.4 (61.3 to 85.7) | 44.7 (30.9 to 58.5) |

## held: referral flag and gene panel

| measure | value |
|---|---|
| sensitivity, CPS patients | 89.2 (78.6 to 100.0) |
| specificity, other tumour patients | 60.3 (42.6 to 80.9) |
| AUC | 0.86 |
| causal gene in panel (CPS of combined top 10) | 69.2 (42.8 to 92.0) |
| median panel size | 4 genes |
