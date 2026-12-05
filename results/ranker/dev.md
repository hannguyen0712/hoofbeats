# ranker settings (dev)

Each dev case is scored with settings chosen on the other folds. Fold 0: new ranker (partial 0.25, floor 0.05, hub 0.25, series 8,0.2); new combined (partial 0.25, floor 0.05, hub 0.0, series 8,0.2, beta 48, lambda 48). Fold 1: new ranker (partial 0.5, floor 0.1, hub 0.25, series 8,0.2); new combined (partial 0.25, floor 0.05, hub 0.0, series 8,0.2, beta 48, lambda 48). Fold 2: new ranker (partial 0.5, floor 0.05, hub 0.25, series 2,0.5); new combined (partial 0.25, floor 0.2, hub 0.0, series 8,0.2, beta 48, lambda 48). Fold 3: new ranker (partial 0.25, floor 0.2, hub 0.25, series 8,0.2); new combined (partial 0.25, floor 0.05, hub 0.0, series 8,0.2, beta 48, lambda 48). Fold 4: new ranker (partial 0.25, floor 0.05, hub 0.25, series 8,0.2); new combined (partial 0.25, floor 0.2, hub 0.0, series 8,0.2, beta 48, lambda 48).

Chosen on all of dev, for test2: new ranker (partial 0.25, floor 0.05, hub 0.25, series 8,0.2); new combined (partial 0.25, floor 0.2, hub 0.0, series 8,0.2, beta 48, lambda 48).

## Decision

new combined against current combined: MRR +1.2 (+0.2 to +2.2) (interval must be above 0), Top-1 +1.2 (-0.1 to +2.6) (must not be lower). **Passed** on dev.

## All cases (842)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 17.5 (13.0 to 22.4) | 29.0 (23.5 to 34.7) | 32.1 (26.3 to 37.9) | 41.2 (35.0 to 47.6) | 22.6 (17.9 to 27.5) |
| current combined | 25.9 (20.8 to 30.9) | 35.5 (29.6 to 41.6) | 39.3 (33.1 to 45.7) | 48.3 (41.5 to 55.1) | 30.8 (25.4 to 36.2) |
| new ranker | 19.1 (14.7 to 23.8) | 31.7 (26.0 to 37.7) | 34.6 (28.5 to 40.5) | 42.2 (36.0 to 48.5) | 24.9 (20.1 to 29.9) |
| new combined | 27.1 (21.9 to 32.3) | 36.9 (30.9 to 43.0) | 41.2 (34.9 to 47.6) | 48.7 (41.8 to 55.4) | 32.0 (26.6 to 37.5) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new combined − current combined | +1.2 (-0.1 to +2.6) | +1.9 (+0.6 to +3.4) | +1.2 (+0.2 to +2.2) |
| new ranker − current ranker | +1.7 (-0.1 to +3.4) | +2.5 (+1.2 to +4.0) | +2.3 (+0.9 to +3.6) |
| current combined − current ranker | +8.4 (+5.0 to +12.0) | +7.2 (+4.6 to +10.1) | +8.3 (+5.4 to +11.4) |
| new combined − current ranker | +9.6 (+6.4 to +13.0) | +9.1 (+6.1 to +12.5) | +9.4 (+6.6 to +12.3) |

## Evaluable cases (534)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 27.5 (21.3 to 33.9) | 45.7 (38.6 to 53.0) | 50.6 (43.3 to 58.1) | 65.0 (58.2 to 71.5) | 35.6 (29.3 to 41.8) |
| current combined | 40.8 (34.4 to 47.6) | 56.0 (49.1 to 63.1) | 62.0 (55.2 to 69.1) | 76.2 (69.9 to 82.6) | 48.6 (42.5 to 55.1) |
| new ranker | 30.1 (23.7 to 36.9) | 50.0 (42.8 to 57.5) | 54.5 (47.3 to 61.8) | 66.5 (59.8 to 73.2) | 39.2 (32.7 to 45.8) |
| new combined | 42.7 (36.1 to 49.4) | 58.2 (51.4 to 65.3) | 65.0 (58.0 to 72.1) | 76.8 (70.6 to 83.1) | 50.5 (44.0 to 57.0) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new combined − current combined | +1.9 (-0.2 to +4.1) | +3.0 (+1.1 to +5.3) | +1.8 (+0.3 to +3.4) |
| new ranker − current ranker | +2.6 (-0.0 to +5.6) | +3.9 (+1.8 to +6.3) | +3.6 (+1.6 to +5.8) |
| current combined − current ranker | +13.3 (+7.8 to +18.8) | +11.4 (+7.4 to +15.7) | +13.0 (+8.5 to +17.5) |
| new combined − current ranker | +15.2 (+9.9 to +20.4) | +14.4 (+9.7 to +19.2) | +14.8 (+10.6 to +19.2) |

## True disease has an allowed library patient (407)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 30.5 (23.2 to 37.8) | 51.1 (42.7 to 59.3) | 56.3 (47.9 to 64.5) | 69.5 (62.1 to 76.5) | 39.3 (32.1 to 46.7) |
| current combined | 49.1 (41.7 to 56.6) | 65.1 (57.1 to 72.6) | 71.0 (63.3 to 78.5) | 84.0 (78.1 to 89.5) | 57.2 (50.2 to 64.0) |
| new ranker | 34.2 (26.8 to 41.9) | 55.0 (46.5 to 63.3) | 59.7 (51.6 to 67.8) | 70.8 (63.2 to 78.3) | 43.5 (36.2 to 50.9) |
| new combined | 51.4 (43.9 to 58.6) | 66.8 (59.3 to 74.0) | 74.2 (66.8 to 81.1) | 85.3 (79.4 to 90.5) | 59.4 (52.2 to 66.3) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new combined − current combined | +2.2 (-0.3 to +4.9) | +3.2 (+0.7 to +6.0) | +2.2 (+0.5 to +4.1) |
| new ranker − current ranker | +3.7 (+0.7 to +6.9) | +3.4 (+0.8 to +5.9) | +4.2 (+2.0 to +6.7) |
| current combined − current ranker | +18.7 (+12.6 to +24.9) | +14.7 (+9.9 to +19.9) | +17.9 (+12.8 to +23.1) |
| new combined − current ranker | +20.9 (+15.3 to +26.9) | +17.9 (+12.5 to +23.5) | +20.1 (+15.3 to +25.1) |

## True disease has no allowed library patient (435)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 5.3 (2.0 to 9.0) | 8.3 (4.0 to 13.2) | 9.4 (5.1 to 14.4) | 14.7 (9.2 to 20.9) | 6.9 (3.4 to 11.1) |
| current combined | 4.1 (1.7 to 7.0) | 7.8 (4.1 to 12.0) | 9.7 (5.3 to 14.7) | 14.9 (9.3 to 21.0) | 6.1 (3.1 to 9.5) |
| new ranker | 5.1 (2.2 to 8.6) | 9.9 (5.5 to 15.0) | 11.0 (6.3 to 16.4) | 15.4 (9.6 to 21.6) | 7.5 (4.1 to 11.3) |
| new combined | 4.4 (1.9 to 7.3) | 9.0 (4.9 to 13.8) | 10.3 (5.8 to 15.6) | 14.5 (9.0 to 20.6) | 6.4 (3.5 to 9.7) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new combined − current combined | +0.2 (-0.7 to +1.3) | +0.7 (-0.2 to +1.8) | +0.2 (-0.7 to +1.0) |
| new ranker − current ranker | -0.2 (-2.3 to +1.9) | +1.6 (+0.2 to +3.1) | +0.5 (-0.8 to +1.9) |
| current combined − current ranker | -1.1 (-3.8 to +1.2) | +0.2 (-1.0 to +1.7) | -0.8 (-2.6 to +1.0) |
| new combined − current ranker | -0.9 (-3.5 to +1.6) | +0.9 (-0.5 to +2.6) | -0.6 (-2.3 to +1.1) |
