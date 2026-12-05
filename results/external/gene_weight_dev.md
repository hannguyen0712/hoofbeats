# genes (gene_weight_dev)

Cases that report a causal gene. The combined ranking adds log(gene LR) to every disease of the reported gene. Fold choices: combined + gene LR 1e+10, combined + gene LR 1e+10, combined + gene LR 1e+10, combined + gene LR 1e+10, combined + gene LR 1e+10. Chosen on all of dev, for test3: LR 1e+10.

## Decision

combined + gene, LR chosen by CV against ranker + gene: MRR +16.2 (+12.9 to +19.8) (interval must be above 0), Top-1 +15.3 (+11.4 to +19.3) (must not be lower). **Passed** on gene_weight_dev.

## All cases (842)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene, LR chosen by CV | 47.6 (41.1 to 54.3) | 59.0 (52.4 to 65.9) | 62.7 (56.5 to 69.2) | 68.2 (62.0 to 74.4) | 53.1 (46.8 to 59.6) |
| ranker + gene | 32.3 (27.0 to 38.1) | 42.9 (36.4 to 49.6) | 45.7 (39.3 to 52.4) | 52.6 (46.0 to 59.2) | 36.9 (31.4 to 42.8) |
| combined, no gene | 27.2 (21.9 to 32.5) | 36.8 (30.8 to 42.9) | 41.2 (34.9 to 47.6) | 49.2 (42.4 to 55.6) | 32.1 (26.6 to 37.6) |
| combined + gene LR 100 | 31.4 (25.7 to 37.1) | 41.8 (35.5 to 48.2) | 45.2 (38.7 to 51.7) | 53.8 (46.7 to 60.7) | 36.2 (30.5 to 42.0) |
| combined + gene LR 1000 | 34.0 (28.3 to 39.6) | 44.1 (37.6 to 50.6) | 48.2 (41.5 to 54.8) | 56.2 (49.3 to 63.0) | 38.7 (32.9 to 44.6) |
| combined + gene LR 10000 | 35.6 (29.7 to 41.4) | 46.6 (39.8 to 53.3) | 50.7 (43.8 to 57.4) | 59.1 (52.5 to 65.7) | 40.9 (34.9 to 46.9) |
| combined + gene LR 1e+06 | 39.5 (33.3 to 45.7) | 51.1 (44.2 to 57.9) | 54.9 (48.0 to 61.8) | 63.9 (57.4 to 70.6) | 45.1 (38.7 to 51.4) |
| combined + gene LR 1e+10 | 47.6 (41.1 to 54.3) | 59.0 (52.4 to 65.9) | 62.7 (56.5 to 69.2) | 68.2 (62.0 to 74.4) | 53.1 (46.8 to 59.6) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene, LR chosen by CV − ranker + gene | +15.3 (+11.4 to +19.3) | +17.0 (+13.3 to +21.0) | +16.2 (+12.9 to +19.8) |
| combined + gene, LR chosen by CV − combined, no gene | +20.4 (+16.5 to +24.5) | +21.5 (+17.0 to +26.1) | +21.0 (+17.7 to +24.7) |

## Evaluable cases (534)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene, LR chosen by CV | 75.1 (68.8 to 81.2) | 90.3 (86.5 to 93.8) | 94.8 (91.8 to 97.2) | 99.1 (97.7 to 100.0) | 82.2 (77.4 to 86.8) |
| ranker + gene | 50.9 (44.0 to 57.7) | 67.6 (60.8 to 74.3) | 72.1 (65.5 to 78.4) | 83.0 (77.8 to 87.9) | 58.2 (51.9 to 64.4) |
| combined, no gene | 42.9 (36.2 to 49.7) | 58.1 (51.3 to 65.0) | 65.0 (57.9 to 72.1) | 77.5 (71.4 to 83.7) | 50.6 (44.2 to 57.1) |
| combined + gene LR 100 | 49.4 (42.8 to 56.5) | 65.9 (59.0 to 72.8) | 71.3 (64.6 to 78.0) | 84.8 (79.4 to 90.1) | 57.0 (50.6 to 63.4) |
| combined + gene LR 1000 | 53.6 (46.8 to 60.4) | 69.5 (62.7 to 76.4) | 76.0 (69.6 to 82.3) | 88.0 (83.1 to 92.4) | 61.0 (54.7 to 67.4) |
| combined + gene LR 10000 | 56.2 (49.5 to 62.7) | 73.4 (66.6 to 80.2) | 79.8 (73.6 to 85.6) | 91.6 (87.3 to 95.2) | 64.3 (58.0 to 70.3) |
| combined + gene LR 1e+06 | 62.4 (55.6 to 69.0) | 80.1 (74.0 to 86.0) | 84.8 (79.5 to 90.0) | 96.8 (94.4 to 98.8) | 70.7 (64.8 to 76.3) |
| combined + gene LR 1e+10 | 75.1 (68.8 to 81.2) | 90.3 (86.5 to 93.8) | 94.8 (91.8 to 97.2) | 99.1 (97.7 to 100.0) | 82.2 (77.4 to 86.8) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene, LR chosen by CV − ranker + gene | +24.2 (+18.6 to +29.8) | +22.7 (+17.1 to +28.4) | +23.9 (+19.0 to +28.7) |
| combined + gene, LR chosen by CV − combined, no gene | +32.2 (+27.2 to +37.5) | +29.8 (+23.4 to +36.1) | +31.6 (+27.1 to +36.0) |

## True disease has an allowed library patient (407)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene, LR chosen by CV | 84.8 (78.7 to 89.8) | 92.4 (87.3 to 96.4) | 93.9 (89.1 to 97.4) | 95.6 (91.2 to 98.8) | 88.7 (83.5 to 92.9) |
| ranker + gene | 56.3 (48.8 to 63.5) | 71.5 (63.7 to 78.6) | 75.7 (68.5 to 82.3) | 84.5 (78.6 to 90.0) | 62.8 (55.8 to 69.5) |
| combined, no gene | 51.6 (44.2 to 58.8) | 66.8 (59.2 to 74.0) | 74.0 (66.7 to 81.1) | 86.5 (80.7 to 91.6) | 59.6 (52.5 to 66.5) |
| combined + gene LR 100 | 58.2 (50.7 to 65.8) | 75.9 (68.9 to 82.3) | 80.6 (74.2 to 86.7) | 91.6 (86.4 to 95.7) | 66.0 (59.2 to 72.5) |
| combined + gene LR 1000 | 62.7 (55.2 to 69.8) | 79.1 (72.5 to 85.3) | 85.5 (79.4 to 90.7) | 93.4 (88.6 to 97.0) | 70.0 (63.3 to 76.2) |
| combined + gene LR 10000 | 65.6 (58.4 to 72.6) | 83.3 (77.0 to 89.1) | 88.5 (82.7 to 93.2) | 94.3 (89.8 to 97.8) | 73.3 (66.9 to 79.3) |
| combined + gene LR 1e+06 | 71.5 (64.6 to 77.8) | 88.9 (82.8 to 93.8) | 91.6 (86.3 to 95.8) | 95.1 (90.5 to 98.5) | 79.1 (73.3 to 84.4) |
| combined + gene LR 1e+10 | 84.8 (78.7 to 89.8) | 92.4 (87.3 to 96.4) | 93.9 (89.1 to 97.4) | 95.6 (91.2 to 98.8) | 88.7 (83.5 to 92.9) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene, LR chosen by CV − ranker + gene | +28.5 (+22.1 to +34.9) | +18.2 (+12.6 to +24.0) | +25.9 (+20.5 to +31.3) |
| combined + gene, LR chosen by CV − combined, no gene | +33.2 (+27.3 to +39.3) | +19.9 (+13.9 to +26.1) | +29.1 (+23.6 to +34.6) |

## True disease has no allowed library patient (435)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| combined + gene, LR chosen by CV | 12.9 (8.2 to 18.1) | 27.8 (20.9 to 35.2) | 33.6 (25.9 to 41.4) | 42.5 (34.5 to 51.0) | 19.8 (14.6 to 25.4) |
| ranker + gene | 9.9 (5.3 to 14.9) | 16.1 (10.0 to 22.7) | 17.7 (11.2 to 24.6) | 22.8 (15.5 to 30.2) | 12.7 (7.8 to 18.1) |
| combined, no gene | 4.4 (1.9 to 7.3) | 8.7 (4.7 to 13.5) | 10.6 (6.0 to 15.8) | 14.3 (8.8 to 20.2) | 6.4 (3.5 to 9.7) |
| combined + gene LR 100 | 6.2 (3.1 to 9.8) | 9.9 (5.5 to 15.0) | 12.2 (7.2 to 17.8) | 18.4 (12.3 to 24.8) | 8.3 (4.7 to 12.4) |
| combined + gene LR 1000 | 7.1 (3.5 to 11.4) | 11.3 (6.5 to 16.6) | 13.3 (8.0 to 19.2) | 21.4 (14.8 to 28.2) | 9.4 (5.5 to 13.8) |
| combined + gene LR 10000 | 7.6 (4.0 to 11.8) | 12.2 (7.2 to 17.9) | 15.4 (9.7 to 21.3) | 26.2 (19.2 to 33.7) | 10.5 (6.4 to 15.1) |
| combined + gene LR 1e+06 | 9.7 (5.5 to 14.6) | 15.6 (9.9 to 21.6) | 20.5 (14.2 to 27.4) | 34.7 (26.7 to 43.0) | 13.3 (8.8 to 18.2) |
| combined + gene LR 1e+10 | 12.9 (8.2 to 18.1) | 27.8 (20.9 to 35.2) | 33.6 (25.9 to 41.4) | 42.5 (34.5 to 51.0) | 19.8 (14.6 to 25.4) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined + gene, LR chosen by CV − ranker + gene | +3.0 (-0.2 to +6.2) | +15.9 (+10.8 to +21.7) | +7.1 (+3.8 to +10.4) |
| combined + gene, LR chosen by CV − combined, no gene | +8.5 (+5.1 to +12.3) | +23.0 (+16.6 to +30.0) | +13.5 (+9.8 to +17.3) |
