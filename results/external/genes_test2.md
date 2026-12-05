# genes (genes_test2)

1132 of 1137 test2 cases report a causal gene. A listed gene multiplies its diseases' likelihood by 100 (10 for weak evidence); extra candidate genes are drawn at random from genes with a disease, seeded per case. Nothing is fitted.

## Decision

combined | causal gene against combined | no gene: MRR +5.6 (+4.4 to +6.8) (interval must be above 0), Top-1 +6.5 (+4.8 to +8.5) (must not be lower). **Passed** on genes_test2.

## All cases (1132)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| ranker | no gene | 19.3 (15.6 to 23.4) | 30.0 (25.2 to 35.0) | 33.8 (28.9 to 39.0) | 43.8 (38.2 to 49.3) | 24.5 (20.4 to 28.7) |
| combined | no gene | 26.3 (21.8 to 30.7) | 39.1 (33.6 to 44.7) | 42.8 (37.3 to 48.5) | 52.5 (46.5 to 58.1) | 32.6 (27.9 to 37.3) |
| ranker | causal gene | 37.8 (32.7 to 42.8) | 46.9 (41.7 to 52.4) | 49.6 (44.2 to 55.1) | 55.7 (50.2 to 61.3) | 42.3 (37.3 to 47.6) |
| combined | causal gene | 32.9 (28.0 to 38.0) | 43.3 (37.8 to 49.0) | 47.5 (41.8 to 53.2) | 57.6 (51.8 to 63.1) | 38.1 (33.1 to 43.2) |
| ranker | causal gene among 5 candidates | 36.9 (31.9 to 41.9) | 46.9 (41.7 to 52.4) | 49.6 (44.2 to 55.1) | 55.7 (50.2 to 61.3) | 41.8 (36.8 to 46.9) |
| combined | causal gene among 5 candidates | 32.9 (28.0 to 38.0) | 43.3 (37.8 to 49.0) | 47.5 (41.8 to 53.2) | 57.6 (51.8 to 63.1) | 38.1 (33.1 to 43.2) |
| ranker | causal gene among 20 candidates | 35.2 (30.1 to 40.2) | 46.5 (41.2 to 51.9) | 49.3 (43.8 to 54.8) | 55.7 (50.1 to 61.2) | 40.5 (35.5 to 45.7) |
| combined | causal gene among 20 candidates | 32.9 (28.0 to 38.0) | 43.3 (37.8 to 49.0) | 47.4 (41.7 to 53.0) | 57.6 (51.8 to 63.1) | 38.1 (33.1 to 43.2) |
| ranker | causal gene, weak evidence (LR 10) | 30.7 (25.7 to 35.7) | 39.8 (34.4 to 45.3) | 43.6 (38.2 to 49.1) | 52.1 (46.6 to 57.7) | 35.3 (30.3 to 40.3) |
| combined | causal gene, weak evidence (LR 10) | 29.2 (24.4 to 34.0) | 42.0 (36.5 to 47.6) | 45.5 (40.0 to 51.1) | 54.7 (48.8 to 60.2) | 35.3 (30.4 to 40.2) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | causal gene − combined | no gene | +6.5 (+4.8 to +8.5) | +4.8 (+3.4 to +6.3) | +5.6 (+4.4 to +6.8) |
| combined | causal gene among 5 candidates − combined | no gene | +6.5 (+4.8 to +8.5) | +4.8 (+3.4 to +6.3) | +5.6 (+4.4 to +6.8) |
| combined | causal gene among 20 candidates − combined | no gene | +6.5 (+4.8 to +8.5) | +4.7 (+3.3 to +6.2) | +5.5 (+4.4 to +6.8) |
| combined | causal gene, weak evidence (LR 10) − combined | no gene | +2.9 (+1.9 to +4.0) | +2.7 (+1.8 to +3.7) | +2.7 (+2.1 to +3.3) |
| ranker | causal gene − ranker | no gene | +18.5 (+15.2 to +21.8) | +15.8 (+12.8 to +19.2) | +17.8 (+15.0 to +20.9) |
| combined | no gene − ranker | no gene | +7.0 (+3.9 to +10.1) | +8.9 (+6.1 to +11.8) | +8.1 (+5.5 to +10.6) |

## Evaluable cases (809)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| ranker | no gene | 27.1 (22.0 to 32.1) | 42.0 (35.9 to 47.9) | 47.3 (41.3 to 53.3) | 61.3 (55.3 to 67.3) | 34.3 (29.2 to 39.3) |
| combined | no gene | 36.8 (31.2 to 42.4) | 54.8 (48.9 to 60.9) | 59.7 (53.8 to 65.8) | 73.3 (68.1 to 78.6) | 45.6 (40.1 to 50.9) |
| ranker | causal gene | 52.9 (47.6 to 58.5) | 65.6 (60.4 to 71.3) | 69.5 (64.3 to 74.9) | 78.0 (73.3 to 82.8) | 59.2 (54.2 to 64.5) |
| combined | causal gene | 46.0 (40.3 to 51.8) | 60.6 (54.8 to 66.6) | 66.4 (60.6 to 72.1) | 80.5 (75.5 to 85.3) | 53.3 (47.8 to 58.9) |
| ranker | causal gene among 5 candidates | 51.7 (46.3 to 57.3) | 65.6 (60.4 to 71.3) | 69.5 (64.3 to 74.9) | 78.0 (73.3 to 82.8) | 58.4 (53.5 to 63.8) |
| combined | causal gene among 5 candidates | 46.0 (40.3 to 51.8) | 60.6 (54.8 to 66.6) | 66.4 (60.6 to 72.1) | 80.5 (75.5 to 85.3) | 53.3 (47.7 to 58.9) |
| ranker | causal gene among 20 candidates | 49.2 (43.6 to 55.1) | 65.0 (59.8 to 70.7) | 69.0 (63.8 to 74.5) | 77.9 (73.1 to 82.7) | 56.7 (51.5 to 62.2) |
| combined | causal gene among 20 candidates | 46.0 (40.3 to 51.8) | 60.6 (54.8 to 66.6) | 66.3 (60.5 to 72.0) | 80.5 (75.5 to 85.3) | 53.3 (47.7 to 58.9) |
| ranker | causal gene, weak evidence (LR 10) | 42.9 (37.2 to 48.9) | 55.6 (49.8 to 61.9) | 61.1 (55.3 to 67.1) | 72.9 (67.6 to 78.0) | 49.4 (43.9 to 55.1) |
| combined | causal gene, weak evidence (LR 10) | 40.9 (35.2 to 46.5) | 58.7 (52.8 to 64.8) | 63.5 (57.7 to 69.4) | 76.4 (71.1 to 81.4) | 49.3 (43.8 to 54.8) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | causal gene − combined | no gene | +9.1 (+6.6 to +11.7) | +6.7 (+4.8 to +8.7) | +7.7 (+6.2 to +9.4) |
| combined | causal gene among 5 candidates − combined | no gene | +9.1 (+6.6 to +11.7) | +6.7 (+4.8 to +8.7) | +7.7 (+6.2 to +9.4) |
| combined | causal gene among 20 candidates − combined | no gene | +9.1 (+6.6 to +11.7) | +6.6 (+4.7 to +8.6) | +7.7 (+6.2 to +9.3) |
| combined | causal gene, weak evidence (LR 10) − combined | no gene | +4.1 (+2.7 to +5.6) | +3.8 (+2.5 to +5.3) | +3.8 (+3.0 to +4.6) |
| ranker | causal gene − ranker | no gene | +25.8 (+22.0 to +30.1) | +22.1 (+18.2 to +26.3) | +25.0 (+21.6 to +29.0) |
| combined | no gene − ranker | no gene | +9.8 (+5.8 to +13.8) | +12.4 (+8.4 to +16.6) | +11.3 (+7.9 to +14.7) |

## True disease has an allowed library patient (681)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| ranker | no gene | 29.5 (24.2 to 35.1) | 44.9 (38.5 to 51.3) | 50.8 (44.7 to 57.2) | 64.9 (58.8 to 71.3) | 36.9 (31.6 to 42.5) |
| combined | no gene | 42.3 (36.6 to 48.5) | 61.1 (55.0 to 67.4) | 66.7 (60.8 to 72.8) | 78.9 (73.6 to 84.2) | 51.3 (45.9 to 57.1) |
| ranker | causal gene | 55.9 (50.1 to 62.1) | 67.4 (61.8 to 73.2) | 71.1 (65.5 to 76.6) | 79.9 (74.6 to 84.9) | 61.7 (56.4 to 67.5) |
| combined | causal gene | 51.1 (45.1 to 57.5) | 67.4 (61.5 to 73.3) | 72.4 (66.8 to 78.2) | 85.5 (81.0 to 90.0) | 58.9 (53.5 to 64.7) |
| ranker | causal gene among 5 candidates | 55.1 (49.3 to 61.2) | 67.4 (61.8 to 73.2) | 71.1 (65.5 to 76.6) | 79.9 (74.6 to 84.9) | 61.1 (55.8 to 66.9) |
| combined | causal gene among 5 candidates | 51.1 (45.1 to 57.5) | 67.4 (61.5 to 73.3) | 72.4 (66.8 to 78.2) | 85.5 (81.0 to 90.0) | 58.9 (53.5 to 64.7) |
| ranker | causal gene among 20 candidates | 53.0 (46.9 to 59.5) | 66.8 (61.2 to 72.7) | 70.5 (65.0 to 76.0) | 79.7 (74.5 to 84.8) | 59.7 (54.1 to 65.6) |
| combined | causal gene among 20 candidates | 51.1 (45.1 to 57.5) | 67.4 (61.5 to 73.3) | 72.2 (66.5 to 78.1) | 85.5 (81.0 to 90.0) | 58.9 (53.5 to 64.7) |
| ranker | causal gene, weak evidence (LR 10) | 46.1 (39.9 to 52.7) | 58.1 (52.2 to 64.7) | 63.4 (57.4 to 69.5) | 74.7 (69.3 to 80.1) | 52.3 (46.4 to 58.6) |
| combined | causal gene, weak evidence (LR 10) | 46.4 (40.8 to 52.7) | 65.5 (59.6 to 71.5) | 70.3 (64.6 to 76.3) | 81.8 (77.0 to 86.7) | 55.2 (49.7 to 60.9) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | causal gene − combined | no gene | +8.8 (+6.4 to +11.5) | +5.7 (+3.9 to +7.9) | +7.6 (+6.1 to +9.3) |
| combined | causal gene among 5 candidates − combined | no gene | +8.8 (+6.4 to +11.5) | +5.7 (+3.9 to +7.9) | +7.6 (+6.1 to +9.3) |
| combined | causal gene among 20 candidates − combined | no gene | +8.8 (+6.4 to +11.5) | +5.6 (+3.8 to +7.7) | +7.6 (+6.1 to +9.3) |
| combined | causal gene, weak evidence (LR 10) − combined | no gene | +4.1 (+2.6 to +5.8) | +3.7 (+2.3 to +5.3) | +3.9 (+3.0 to +4.8) |
| ranker | causal gene − ranker | no gene | +26.4 (+21.9 to +31.4) | +20.3 (+16.2 to +24.6) | +24.8 (+21.0 to +28.9) |
| combined | no gene − ranker | no gene | +12.8 (+8.3 to +17.3) | +15.9 (+11.4 to +20.1) | +14.3 (+10.5 to +18.3) |

## True disease has no allowed library patient (451)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| ranker | no gene | 4.0 (1.3 to 7.6) | 7.5 (3.5 to 12.4) | 8.2 (4.1 to 13.3) | 12.0 (6.7 to 18.0) | 5.7 (2.5 to 9.6) |
| combined | no gene | 2.2 (0.4 to 4.4) | 6.0 (2.5 to 10.3) | 6.7 (3.0 to 11.0) | 12.6 (7.1 to 18.6) | 4.3 (1.8 to 7.3) |
| ranker | causal gene | 10.4 (5.9 to 15.6) | 16.0 (10.0 to 22.8) | 17.3 (10.9 to 24.3) | 19.3 (12.5 to 26.6) | 13.1 (8.1 to 18.8) |
| combined | causal gene | 5.3 (2.0 to 9.4) | 6.9 (3.2 to 11.2) | 10.0 (5.3 to 15.4) | 15.5 (9.4 to 21.9) | 6.7 (3.1 to 10.9) |
| ranker | causal gene among 5 candidates | 9.5 (5.3 to 14.5) | 16.0 (10.0 to 22.8) | 17.3 (10.9 to 24.3) | 19.3 (12.5 to 26.6) | 12.5 (7.6 to 18.1) |
| combined | causal gene among 5 candidates | 5.3 (2.0 to 9.4) | 6.9 (3.2 to 11.2) | 10.0 (5.3 to 15.4) | 15.5 (9.4 to 21.9) | 6.7 (3.1 to 10.9) |
| ranker | causal gene among 20 candidates | 8.2 (4.3 to 12.8) | 15.7 (9.7 to 22.5) | 17.3 (10.9 to 24.3) | 19.3 (12.5 to 26.6) | 11.6 (6.9 to 16.9) |
| combined | causal gene among 20 candidates | 5.3 (2.0 to 9.4) | 6.9 (3.2 to 11.2) | 10.0 (5.3 to 15.4) | 15.5 (9.4 to 21.9) | 6.7 (3.1 to 10.9) |
| ranker | causal gene, weak evidence (LR 10) | 7.3 (3.6 to 11.9) | 12.0 (6.8 to 18.0) | 13.7 (8.1 to 20.1) | 18.0 (11.4 to 25.0) | 9.7 (5.5 to 14.9) |
| combined | causal gene, weak evidence (LR 10) | 3.3 (0.9 to 6.5) | 6.4 (2.8 to 10.7) | 8.0 (3.9 to 12.8) | 13.7 (8.0 to 19.7) | 5.3 (2.3 to 8.7) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | causal gene − combined | no gene | +3.1 (+0.9 to +6.2) | +3.3 (+1.3 to +5.7) | +2.4 (+1.1 to +4.1) |
| combined | causal gene among 5 candidates − combined | no gene | +3.1 (+0.9 to +6.2) | +3.3 (+1.3 to +5.7) | +2.4 (+1.1 to +4.1) |
| combined | causal gene among 20 candidates − combined | no gene | +3.1 (+0.9 to +6.2) | +3.3 (+1.3 to +5.7) | +2.4 (+1.1 to +4.1) |
| combined | causal gene, weak evidence (LR 10) − combined | no gene | +1.1 (+0.2 to +2.4) | +1.3 (+0.4 to +2.4) | +1.0 (+0.4 to +1.7) |
| ranker | causal gene − ranker | no gene | +6.4 (+3.0 to +10.5) | +9.1 (+4.7 to +13.8) | +7.4 (+4.0 to +11.3) |
| combined | no gene − ranker | no gene | -1.8 (-4.8 to +0.7) | -1.6 (-3.9 to +0.2) | -1.4 (-3.2 to +0.3) |
