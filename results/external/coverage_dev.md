# coverage (coverage_dev)

Orphanet's HPO annotations are added to each OMIM disease that MONDO calls exactly equivalent to one Orphanet disease (339 diseases, 9,458 annotation rows; data/kb_orpha). Ranker and combined use the combined ranking's settings. Nothing is fitted. Orphanet rows cite Orphanet, not papers, so leakage control cannot remove them.

## Decision

combined + Orphanet annotations against combined: MRR +0.4 (-0.2 to +1.1) (interval must be above 0), Top-1 +0.5 (-0.4 to +1.5) (must not be lower). **Not passed** on coverage_dev.

## All cases (842)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + Orphanet annotations | 27.7 (22.4 to 33.1) | 36.9 (30.8 to 43.1) | 41.1 (34.7 to 47.5) | 49.4 (42.6 to 56.0) | 32.5 (26.9 to 38.1) |
| combined | 27.2 (21.9 to 32.5) | 36.8 (30.8 to 42.9) | 41.2 (34.9 to 47.6) | 49.2 (42.4 to 55.6) | 32.1 (26.6 to 37.6) |
| ranker + Orphanet annotations | 20.0 (15.3 to 24.7) | 31.1 (25.1 to 37.0) | 34.1 (28.1 to 40.1) | 42.9 (36.6 to 49.2) | 25.3 (20.4 to 30.3) |
| ranker | 18.8 (14.3 to 23.3) | 30.6 (24.7 to 36.6) | 34.0 (27.9 to 39.9) | 43.2 (36.8 to 49.5) | 24.5 (19.6 to 29.4) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + Orphanet annotations − combined | +0.5 (-0.4 to +1.5) | -0.1 (-0.4 to +0.0) | +0.4 (-0.2 to +1.1) |
| ranker + Orphanet annotations − ranker | +1.2 (-0.4 to +3.1) | +0.1 (-0.8 to +1.4) | +0.8 (-0.4 to +2.3) |

## Evaluable cases (534)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + Orphanet annotations | 43.6 (37.1 to 50.5) | 58.2 (51.3 to 65.2) | 64.8 (57.7 to 71.9) | 77.9 (71.7 to 84.1) | 51.2 (44.7 to 57.9) |
| combined | 42.9 (36.2 to 49.7) | 58.1 (51.3 to 65.0) | 65.0 (57.9 to 72.1) | 77.5 (71.4 to 83.7) | 50.6 (44.2 to 57.1) |
| ranker + Orphanet annotations | 31.5 (24.6 to 38.2) | 49.1 (41.8 to 56.8) | 53.7 (46.5 to 61.3) | 67.6 (60.9 to 74.3) | 39.8 (33.3 to 46.2) |
| ranker | 29.6 (23.0 to 36.0) | 48.3 (41.1 to 56.1) | 53.6 (46.3 to 61.2) | 68.2 (61.6 to 74.8) | 38.5 (32.1 to 44.9) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + Orphanet annotations − combined | +0.7 (-0.6 to +2.3) | -0.2 (-0.6 to +0.0) | +0.6 (-0.3 to +1.7) |
| ranker + Orphanet annotations − ranker | +1.9 (-0.6 to +4.9) | +0.2 (-1.3 to +2.1) | +1.3 (-0.5 to +3.7) |

## True disease has an allowed library patient (407)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + Orphanet annotations | 52.3 (44.9 to 59.6) | 67.1 (59.5 to 74.4) | 74.0 (66.7 to 81.1) | 86.5 (80.7 to 91.6) | 60.1 (53.1 to 66.9) |
| combined | 51.6 (44.2 to 58.8) | 66.8 (59.2 to 74.0) | 74.0 (66.7 to 81.1) | 86.5 (80.7 to 91.6) | 59.6 (52.5 to 66.5) |
| ranker + Orphanet annotations | 35.1 (27.6 to 42.7) | 54.8 (46.3 to 62.9) | 59.2 (51.0 to 67.1) | 72.0 (64.5 to 79.2) | 44.2 (37.0 to 51.6) |
| ranker | 33.4 (26.1 to 40.9) | 53.8 (45.4 to 62.1) | 59.0 (50.9 to 67.1) | 73.0 (65.6 to 80.0) | 43.1 (35.8 to 50.6) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + Orphanet annotations − combined | +0.7 (-0.2 to +1.9) | +0.0 (+0.0 to +0.0) | +0.5 (-0.1 to +1.2) |
| ranker + Orphanet annotations − ranker | +1.7 (-0.8 to +4.9) | +0.2 (-1.4 to +2.6) | +1.1 (-0.8 to +3.8) |

## True disease has no allowed library patient (435)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + Orphanet annotations | 4.6 (1.8 to 8.0) | 8.7 (4.7 to 13.5) | 10.3 (5.8 to 15.6) | 14.7 (9.2 to 20.8) | 6.6 (3.5 to 10.3) |
| combined | 4.4 (1.9 to 7.3) | 8.7 (4.7 to 13.5) | 10.6 (6.0 to 15.8) | 14.3 (8.8 to 20.2) | 6.4 (3.5 to 9.7) |
| ranker + Orphanet annotations | 5.7 (2.4 to 9.8) | 9.0 (4.7 to 13.9) | 10.6 (5.9 to 15.8) | 15.6 (10.1 to 21.5) | 7.5 (3.9 to 11.9) |
| ranker | 5.1 (2.1 to 8.7) | 9.0 (4.6 to 14.1) | 10.6 (5.9 to 15.8) | 15.4 (9.9 to 21.4) | 7.0 (3.7 to 10.9) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + Orphanet annotations − combined | +0.2 (-1.1 to +2.0) | -0.2 (-0.7 to +0.0) | +0.2 (-0.6 to +1.5) |
| ranker + Orphanet annotations − ranker | +0.7 (-0.7 to +2.7) | +0.0 (-0.9 to +0.9) | +0.6 (-0.4 to +2.0) |
