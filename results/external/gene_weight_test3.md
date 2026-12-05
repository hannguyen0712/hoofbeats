# genes (gene_weight_test3)

Cases that report a causal gene. The combined ranking adds log(gene LR) to every disease of the reported gene. Gene LR 1e+10, chosen on dev.

## Decision

combined + gene LR 1e+10 against ranker + gene: MRR +16.0 (+12.0 to +20.2) (interval must be above 0), Top-1 +14.4 (+9.9 to +19.2) (must not be lower). **Passed** on gene_weight_test3.

## All cases (720)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene LR 1e+10 | 52.6 (45.5 to 59.7) | 67.6 (61.1 to 74.3) | 72.6 (66.1 to 79.1) | 79.6 (73.5 to 85.3) | 59.0 (52.5 to 65.6) |
| ranker + gene | 38.2 (31.8 to 44.9) | 47.9 (40.8 to 54.8) | 51.8 (44.6 to 59.0) | 57.9 (50.6 to 64.9) | 43.0 (36.5 to 49.7) |
| combined, no gene | 27.2 (21.8 to 32.7) | 39.3 (32.9 to 45.9) | 44.0 (37.1 to 51.0) | 54.4 (47.1 to 61.2) | 33.3 (27.5 to 39.1) |
| combined + gene LR 100 | 32.8 (26.8 to 38.9) | 44.9 (38.0 to 52.0) | 48.3 (41.5 to 55.3) | 61.4 (54.1 to 68.2) | 38.7 (32.4 to 44.9) |
| combined + gene LR 1000 | 35.8 (29.7 to 42.2) | 47.1 (40.2 to 54.0) | 51.7 (44.6 to 58.6) | 63.7 (56.6 to 70.7) | 41.3 (35.1 to 47.8) |
| combined + gene LR 10000 | 37.9 (31.5 to 44.3) | 49.6 (42.6 to 56.4) | 54.4 (47.1 to 61.2) | 67.1 (60.1 to 73.9) | 43.5 (37.1 to 50.0) |
| combined + gene LR 1e+06 | 41.8 (35.3 to 48.8) | 56.8 (49.7 to 63.6) | 61.7 (54.8 to 68.4) | 73.3 (66.9 to 79.7) | 48.4 (41.7 to 55.1) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene LR 1e+10 − ranker + gene | +14.4 (+9.9 to +19.2) | +20.8 (+16.3 to +25.8) | +16.0 (+12.0 to +20.2) |
| combined + gene LR 1e+10 − combined, no gene | +25.4 (+20.7 to +30.5) | +28.6 (+23.3 to +34.1) | +25.7 (+21.9 to +29.9) |

## Evaluable cases (537)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene LR 1e+10 | 69.6 (62.7 to 76.2) | 88.5 (83.5 to 93.0) | 92.2 (87.5 to 96.2) | 96.8 (93.5 to 99.4) | 77.0 (71.4 to 82.3) |
| ranker + gene | 51.2 (44.0 to 58.3) | 64.2 (57.3 to 71.0) | 69.5 (62.7 to 76.1) | 77.7 (71.3 to 83.7) | 57.6 (50.8 to 64.2) |
| combined, no gene | 36.5 (30.2 to 43.1) | 52.7 (45.1 to 60.2) | 58.8 (51.2 to 66.1) | 72.8 (66.0 to 79.2) | 44.7 (38.1 to 50.9) |
| combined + gene LR 100 | 43.9 (37.2 to 50.8) | 60.0 (52.4 to 67.2) | 64.6 (57.4 to 71.7) | 81.9 (75.7 to 87.8) | 51.8 (45.1 to 58.4) |
| combined + gene LR 1000 | 48.0 (41.1 to 54.9) | 62.9 (55.7 to 70.1) | 69.1 (62.1 to 75.7) | 84.9 (78.8 to 90.4) | 55.3 (48.6 to 62.1) |
| combined + gene LR 10000 | 50.8 (43.9 to 57.6) | 66.3 (59.3 to 73.1) | 72.6 (65.6 to 79.1) | 87.7 (82.1 to 92.7) | 58.2 (51.3 to 64.6) |
| combined + gene LR 1e+06 | 56.1 (48.7 to 63.2) | 75.6 (68.9 to 81.9) | 81.8 (75.8 to 87.3) | 92.9 (88.6 to 96.5) | 64.4 (57.8 to 70.7) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene LR 1e+10 − ranker + gene | +18.4 (+12.7 to +24.3) | +22.7 (+17.3 to +28.6) | +19.4 (+14.6 to +24.6) |
| combined + gene LR 1e+10 − combined, no gene | +33.1 (+27.3 to +38.9) | +33.3 (+26.8 to +39.8) | +32.4 (+27.8 to +37.0) |

## True disease has an allowed library patient (462)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene LR 1e+10 | 75.1 (68.4 to 82.0) | 89.2 (83.9 to 94.0) | 91.1 (86.1 to 95.6) | 95.0 (91.1 to 98.1) | 80.7 (75.0 to 86.4) |
| ranker + gene | 53.9 (45.9 to 61.7) | 64.3 (56.2 to 71.8) | 68.8 (60.9 to 76.2) | 77.7 (70.8 to 84.3) | 59.2 (51.2 to 66.6) |
| combined, no gene | 40.9 (33.7 to 48.1) | 58.0 (50.2 to 65.9) | 64.9 (57.1 to 72.5) | 76.4 (69.2 to 83.5) | 49.5 (42.3 to 56.7) |
| combined + gene LR 100 | 48.9 (41.3 to 56.4) | 66.2 (58.8 to 73.7) | 70.3 (63.0 to 77.6) | 84.8 (78.8 to 90.7) | 57.0 (49.7 to 64.1) |
| combined + gene LR 1000 | 53.0 (45.2 to 60.4) | 68.4 (61.0 to 75.9) | 73.8 (66.7 to 81.0) | 87.7 (82.2 to 93.1) | 60.4 (53.0 to 67.5) |
| combined + gene LR 10000 | 56.3 (48.4 to 64.1) | 71.4 (64.1 to 78.7) | 76.6 (69.8 to 83.7) | 89.0 (83.8 to 93.8) | 63.3 (55.8 to 70.6) |
| combined + gene LR 1e+06 | 61.7 (53.7 to 69.6) | 79.4 (72.9 to 85.7) | 85.1 (79.3 to 90.8) | 91.6 (86.6 to 95.8) | 69.2 (62.2 to 76.2) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene LR 1e+10 − ranker + gene | +21.2 (+15.2 to +27.6) | +22.3 (+16.6 to +28.6) | +21.5 (+16.1 to +27.4) |
| combined + gene LR 1e+10 − combined, no gene | +34.2 (+28.6 to +40.1) | +26.2 (+19.9 to +32.7) | +31.2 (+26.3 to +36.2) |

## True disease has no allowed library patient (258)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene LR 1e+10 | 12.4 (6.2 to 19.7) | 29.1 (19.5 to 39.2) | 39.5 (28.8 to 50.8) | 51.9 (40.9 to 64.0) | 20.2 (13.5 to 27.6) |
| ranker + gene | 10.1 (4.2 to 17.3) | 18.6 (9.9 to 28.0) | 21.3 (11.9 to 31.3) | 22.5 (13.0 to 32.6) | 13.9 (7.3 to 21.8) |
| combined, no gene | 2.7 (0.4 to 6.0) | 5.8 (1.8 to 11.0) | 6.6 (2.3 to 11.9) | 15.1 (7.5 to 23.3) | 4.4 (1.5 to 8.1) |
| combined + gene LR 100 | 3.9 (1.1 to 7.5) | 6.6 (2.2 to 12.0) | 8.9 (3.7 to 15.2) | 19.4 (10.6 to 28.8) | 5.8 (2.4 to 9.9) |
| combined + gene LR 1000 | 5.0 (1.5 to 9.3) | 8.9 (3.7 to 15.2) | 12.0 (5.3 to 19.5) | 20.9 (11.5 to 30.7) | 7.2 (3.2 to 11.9) |
| combined + gene LR 10000 | 5.0 (1.5 to 9.3) | 10.5 (4.7 to 17.1) | 14.7 (6.7 to 23.4) | 27.9 (17.4 to 39.1) | 8.2 (4.0 to 13.0) |
| combined + gene LR 1e+06 | 6.2 (2.2 to 10.9) | 16.3 (8.5 to 24.4) | 19.8 (11.5 to 28.9) | 40.7 (29.8 to 52.2) | 11.2 (6.3 to 16.9) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene LR 1e+10 − ranker + gene | +2.3 (-1.1 to +5.8) | +18.2 (+11.4 to +25.8) | +6.3 (+3.2 to +9.4) |
| combined + gene LR 1e+10 − combined, no gene | +9.7 (+4.6 to +15.5) | +32.9 (+23.5 to +42.2) | +15.8 (+10.7 to +21.5) |
