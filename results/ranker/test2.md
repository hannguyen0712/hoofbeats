# Ranker settings (test2)

Settings chosen on all of dev: new ranker (partial 0.5, floor 0.1, hub 0.25, series 8,0.2); new combined (partial 0.25, floor 0.2, hub 0.0, series 8,0.2, beta 48, lambda 48).

## All cases (1137)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 19.3 (15.4 to 23.3) | 29.9 (25.3 to 35.1) | 33.7 (28.8 to 39.0) | 43.6 (38.2 to 49.2) | 24.4 (20.5 to 28.7) |
| current combined | 25.5 (21.1 to 30.1) | 38.3 (33.2 to 43.7) | 42.6 (37.2 to 48.0) | 51.3 (45.8 to 56.9) | 31.4 (27.0 to 36.1) |
| new ranker | 20.3 (16.5 to 24.5) | 32.0 (27.1 to 37.1) | 37.3 (32.4 to 42.6) | 46.7 (41.2 to 52.1) | 26.0 (22.0 to 30.3) |
| new combined | 26.2 (21.8 to 30.9) | 39.0 (33.7 to 44.4) | 42.6 (37.2 to 48.0) | 52.2 (46.7 to 57.9) | 32.4 (27.9 to 37.2) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new ranker − current ranker | +1.1 (-1.0 to +3.1) | +3.6 (+1.8 to +5.5) | +1.7 (+0.2 to +3.2) |
| new combined − current combined | +0.7 (-0.5 to +2.0) | +0.0 (-1.2 to +1.1) | +1.1 (+0.3 to +1.9) |
| current combined − current ranker | +6.2 (+3.1 to +9.4) | +8.9 (+6.1 to +11.8) | +7.0 (+4.4 to +9.7) |
| new combined − current ranker | +6.9 (+4.0 to +10.0) | +8.9 (+6.1 to +11.9) | +8.1 (+5.6 to +10.7) |

## Decision

- yes: MRR above current combined (interval above 0)
- yes: Top-1 not below current combined

**Passed** on test2.

## Evaluable cases (814)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 26.9 (21.9 to 31.7) | 41.8 (35.8 to 47.4) | 47.1 (41.1 to 52.9) | 60.9 (55.0 to 66.8) | 34.0 (29.0 to 39.0) |
| current combined | 35.6 (30.1 to 41.1) | 53.6 (47.4 to 59.5) | 59.5 (53.4 to 65.4) | 71.5 (65.7 to 76.8) | 43.8 (38.3 to 49.2) |
| new ranker | 28.4 (23.6 to 33.3) | 44.7 (38.8 to 50.7) | 52.1 (46.4 to 58.0) | 65.2 (59.7 to 70.8) | 36.4 (31.4 to 41.4) |
| new combined | 36.6 (31.1 to 42.1) | 54.4 (48.1 to 60.7) | 59.3 (53.0 to 65.5) | 72.9 (67.0 to 78.2) | 45.3 (39.8 to 50.7) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new ranker − current ranker | +1.5 (-1.4 to +4.5) | +5.0 (+2.4 to +7.7) | +2.3 (+0.3 to +4.6) |
| new combined − current combined | +1.0 (-0.9 to +2.8) | -0.1 (-1.9 to +1.4) | +1.5 (+0.3 to +2.7) |
| current combined − current ranker | +8.7 (+4.5 to +13.0) | +12.4 (+8.4 to +16.5) | +9.8 (+6.1 to +13.4) |
| new combined − current ranker | +9.7 (+5.6 to +13.7) | +12.3 (+8.4 to +16.1) | +11.2 (+7.8 to +14.6) |

## True disease has an allowed library patient (681)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 29.5 (24.2 to 35.1) | 44.9 (38.5 to 51.3) | 50.8 (44.7 to 57.2) | 64.9 (58.8 to 71.3) | 36.9 (31.6 to 42.5) |
| current combined | 41.3 (35.7 to 47.4) | 60.4 (54.3 to 66.4) | 65.9 (60.1 to 72.0) | 78.0 (72.7 to 83.3) | 50.0 (44.6 to 55.7) |
| new ranker | 29.2 (24.2 to 34.7) | 47.4 (41.2 to 54.0) | 54.6 (48.6 to 60.9) | 68.0 (62.2 to 73.9) | 38.1 (32.9 to 43.6) |
| new combined | 42.3 (36.6 to 48.5) | 61.1 (55.0 to 67.4) | 66.7 (60.8 to 72.8) | 78.9 (73.6 to 84.2) | 51.3 (45.9 to 57.1) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new ranker − current ranker | -0.3 (-3.3 to +2.5) | +3.8 (+1.2 to +6.4) | +1.1 (-1.0 to +3.1) |
| new combined − current combined | +1.0 (-1.0 to +3.1) | +0.7 (-0.5 to +2.1) | +1.3 (+0.1 to +2.7) |
| current combined − current ranker | +11.7 (+7.2 to +16.4) | +15.1 (+10.7 to +19.5) | +13.0 (+9.2 to +17.0) |
| new combined − current ranker | +12.8 (+8.3 to +17.3) | +15.9 (+11.4 to +20.1) | +14.3 (+10.5 to +18.3) |

## True disease has no allowed library patient (456)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| current ranker | 3.9 (1.3 to 7.5) | 7.5 (3.4 to 12.2) | 8.1 (3.9 to 13.2) | 11.8 (6.5 to 18.0) | 5.6 (2.4 to 9.4) |
| current combined | 2.0 (0.2 to 4.3) | 5.5 (2.2 to 9.4) | 7.7 (3.7 to 12.4) | 11.4 (6.2 to 17.1) | 3.6 (1.4 to 6.3) |
| new ranker | 7.0 (3.1 to 11.7) | 9.0 (4.4 to 14.3) | 11.4 (6.1 to 17.2) | 14.9 (8.6 to 21.9) | 8.1 (3.9 to 13.0) |
| new combined | 2.2 (0.4 to 4.3) | 5.9 (2.4 to 10.2) | 6.6 (2.9 to 10.8) | 12.5 (7.0 to 18.6) | 4.2 (1.8 to 7.2) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| new ranker − current ranker | +3.1 (+0.7 to +6.1) | +3.3 (+0.9 to +6.1) | +2.5 (+0.6 to +4.8) |
| new combined − current combined | +0.2 (-0.7 to +1.1) | -1.1 (-3.6 to +0.7) | +0.7 (-0.2 to +1.7) |
| current combined − current ranker | -2.0 (-5.2 to +1.1) | -0.4 (-2.5 to +2.1) | -2.0 (-4.6 to +0.2) |
| new combined − current ranker | -1.8 (-4.9 to +0.7) | -1.5 (-4.0 to +0.2) | -1.4 (-3.3 to +0.3) |
