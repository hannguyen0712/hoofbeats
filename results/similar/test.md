# Similar patients and disease profiles (test split)

Settings (mu, beta, lambda) chosen on dev: + patients (0.0, 0.0, 16.0), + profiles (0.0, 16.0, 0.0), in library (2.0, 0.0, 0.0), in library + profiles (6.0, 32.0, 0.0), combined (0.0, 64.0, 48.0).

## All 2164 cases

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 19.3 (16.5 to 22.3) | 25.5 (22.3 to 28.9) | 28.3 (25.0 to 31.9) | 33.3 (29.7 to 37.0) | 23.9 (21.0 to 27.0) |
| + patients | 22.4 (19.3 to 25.5) | 30.3 (26.6 to 34.0) | 32.9 (29.0 to 36.7) | 36.4 (32.3 to 40.4) | 27.5 (24.2 to 30.8) |
| + profiles | 19.4 (16.6 to 22.2) | 26.8 (23.6 to 30.2) | 29.5 (26.2 to 33.0) | 34.0 (30.5 to 37.7) | 24.4 (21.5 to 27.4) |
| in library | 20.2 (17.3 to 23.3) | 27.6 (24.2 to 31.2) | 30.4 (26.8 to 34.1) | 34.3 (30.6 to 38.1) | 25.2 (22.2 to 28.3) |
| in library + profiles | 21.7 (18.7 to 24.7) | 29.9 (26.5 to 33.6) | 33.2 (29.6 to 37.0) | 37.5 (33.7 to 41.3) | 27.3 (24.2 to 30.5) |
| combined | 24.5 (21.2 to 27.9) | 32.6 (28.9 to 36.5) | 36.1 (32.2 to 40.0) | 40.5 (36.4 to 44.4) | 30.1 (26.6 to 33.5) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | +5.2 (+3.0 to +7.3) | +7.8 (+5.8 to +9.8) | +7.2 (+5.2 to +9.1) | +6.2 (+4.3 to +8.0) |
| combined − + patients | +2.1 (+0.4 to +3.8) | +3.3 (+1.9 to +4.7) | +4.1 (+2.8 to +5.5) | +2.5 (+1.3 to +3.7) |
| combined − + profiles | +5.1 (+3.1 to +7.2) | +6.7 (+4.8 to +8.6) | +6.5 (+4.6 to +8.3) | +5.6 (+4.0 to +7.4) |
| combined − in library | +4.3 (+2.2 to +6.4) | +5.8 (+3.9 to +7.6) | +6.1 (+4.3 to +7.9) | +4.8 (+3.1 to +6.6) |
| combined − in library + profiles | +2.8 (+1.2 to +4.5) | +2.9 (+1.6 to +4.1) | +3.0 (+1.8 to +4.1) | +2.8 (+1.6 to +4.0) |

## Decision

- yes: MRR above 'ranker' (interval above 0)
- yes: Top-1 not below 'ranker'
- yes: MRR above 'in library' (interval above 0)
- yes: Top-1 not below 'in library'
- yes: MRR above 'in library + profiles' (interval above 0)
- yes: Top-1 not below 'in library + profiles'

**Passed** on test.

## Evaluable cases (1435)

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 29.1 (25.1 to 33.0) | 38.4 (33.9 to 42.7) | 42.7 (38.3 to 47.1) | 50.2 (45.8 to 54.6) | 36.0 (32.0 to 39.9) |
| + patients | 33.8 (29.5 to 37.9) | 45.7 (41.1 to 50.3) | 49.5 (45.0 to 54.1) | 54.8 (50.3 to 59.6) | 41.5 (37.4 to 45.7) |
| + profiles | 29.2 (25.5 to 33.2) | 40.4 (36.2 to 44.6) | 44.5 (40.2 to 48.8) | 51.3 (47.1 to 55.7) | 36.8 (33.0 to 40.6) |
| in library | 30.5 (26.4 to 34.4) | 41.6 (37.3 to 46.1) | 45.8 (41.3 to 50.3) | 51.8 (47.3 to 56.5) | 38.0 (34.0 to 42.0) |
| in library + profiles | 32.7 (28.7 to 36.8) | 45.2 (40.8 to 49.6) | 50.1 (45.7 to 54.5) | 56.6 (52.2 to 61.0) | 41.1 (37.2 to 45.1) |
| combined | 36.9 (32.5 to 41.2) | 49.1 (44.7 to 53.7) | 54.5 (50.0 to 59.0) | 61.0 (56.7 to 65.4) | 45.3 (41.1 to 49.4) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | +7.8 (+4.5 to +11.1) | +11.8 (+9.0 to +14.8) | +10.9 (+8.2 to +13.7) | +9.3 (+6.5 to +12.1) |
| combined − + patients | +3.1 (+0.6 to +5.7) | +4.9 (+2.9 to +7.0) | +6.2 (+4.3 to +8.2) | +3.8 (+1.9 to +5.7) |
| combined − + profiles | +7.7 (+4.5 to +10.7) | +10.0 (+7.3 to +12.8) | +9.8 (+7.0 to +12.4) | +8.5 (+5.9 to +11.0) |
| combined − in library | +6.5 (+3.3 to +9.6) | +8.7 (+6.1 to +11.4) | +9.3 (+6.6 to +12.0) | +7.3 (+4.8 to +9.8) |
| combined − in library + profiles | +4.3 (+1.8 to +6.6) | +4.4 (+2.6 to +6.3) | +4.5 (+2.8 to +6.2) | +4.2 (+2.5 to +5.9) |

## True disease has an allowed library patient (1109)

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 32.9 (28.3 to 37.1) | 42.0 (37.0 to 46.7) | 47.0 (42.0 to 51.9) | 54.5 (49.4 to 59.3) | 39.9 (35.4 to 44.0) |
| + patients | 40.9 (35.9 to 45.8) | 53.9 (48.6 to 58.9) | 57.9 (52.8 to 62.8) | 63.3 (58.2 to 68.3) | 49.1 (44.3 to 53.8) |
| + profiles | 31.9 (27.5 to 36.4) | 43.3 (38.4 to 48.0) | 47.9 (42.9 to 52.6) | 54.9 (50.0 to 59.7) | 39.7 (35.3 to 44.0) |
| in library | 35.8 (31.1 to 40.2) | 48.2 (42.9 to 53.0) | 52.6 (47.4 to 57.5) | 58.4 (53.3 to 63.3) | 43.8 (39.2 to 48.2) |
| in library + profiles | 39.0 (34.2 to 43.8) | 52.1 (47.2 to 56.8) | 57.4 (52.4 to 62.1) | 64.3 (59.4 to 68.9) | 48.0 (43.5 to 52.3) |
| combined | 45.4 (40.5 to 50.1) | 58.4 (53.2 to 63.5) | 64.0 (59.0 to 68.7) | 70.5 (65.5 to 75.1) | 54.2 (49.5 to 58.6) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | +12.5 (+9.3 to +16.0) | +17.0 (+13.8 to +20.4) | +16.1 (+12.9 to +19.4) | +14.3 (+11.5 to +17.2) |
| combined − + patients | +4.5 (+1.7 to +7.4) | +6.1 (+3.9 to +8.5) | +7.2 (+5.0 to +9.6) | +5.1 (+3.1 to +7.0) |
| combined − + profiles | +13.5 (+10.3 to +16.9) | +16.1 (+13.3 to +19.2) | +15.6 (+12.9 to +18.5) | +14.5 (+12.0 to +17.2) |
| combined − in library | +9.6 (+6.3 to +13.2) | +11.5 (+8.3 to +14.7) | +12.1 (+9.0 to +15.3) | +10.4 (+7.6 to +13.2) |
| combined − in library + profiles | +6.4 (+3.6 to +9.2) | +6.6 (+4.5 to +8.9) | +6.2 (+4.2 to +8.3) | +6.2 (+4.1 to +8.3) |

## True disease has no allowed library patient (1055)

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 5.0 (3.1 to 7.2) | 8.1 (5.5 to 11.0) | 8.7 (6.1 to 11.8) | 11.0 (8.0 to 14.4) | 7.1 (5.0 to 9.6) |
| + patients | 2.9 (1.5 to 4.7) | 5.5 (3.5 to 7.7) | 6.5 (4.3 to 9.0) | 8.1 (5.4 to 11.0) | 4.9 (3.2 to 6.9) |
| + profiles | 6.2 (4.0 to 8.6) | 9.5 (6.8 to 12.5) | 10.1 (7.3 to 13.4) | 12.0 (9.0 to 15.5) | 8.4 (6.0 to 11.2) |
| in library | 3.8 (2.2 to 5.7) | 6.0 (3.9 to 8.3) | 7.0 (4.7 to 9.7) | 9.0 (6.2 to 12.2) | 5.7 (3.9 to 7.8) |
| in library + profiles | 3.4 (1.9 to 5.2) | 6.6 (4.4 to 9.1) | 7.8 (5.3 to 10.5) | 9.4 (6.7 to 12.4) | 5.5 (3.8 to 7.5) |
| combined | 2.5 (1.2 to 4.1) | 5.4 (3.3 to 7.8) | 6.8 (4.4 to 9.5) | 8.9 (6.3 to 11.8) | 4.7 (3.1 to 6.5) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | -2.6 (-4.4 to -0.7) | -1.9 (-3.4 to -0.5) | -2.1 (-3.6 to -0.7) | -2.4 (-3.8 to -1.0) |
| combined − + patients | -0.5 (-2.1 to +1.2) | +0.3 (-1.2 to +1.9) | +0.9 (-0.3 to +2.0) | -0.1 (-1.4 to +1.2) |
| combined − + profiles | -3.7 (-5.5 to -2.2) | -3.3 (-5.0 to -1.9) | -3.1 (-4.8 to -1.7) | -3.7 (-5.1 to -2.5) |
| combined − in library | -1.3 (-3.1 to +0.4) | -0.2 (-1.5 to +1.2) | -0.1 (-1.5 to +1.3) | -0.9 (-2.3 to +0.5) |
| combined − in library + profiles | -0.9 (-2.4 to +0.5) | -0.9 (-1.8 to -0.2) | -0.5 (-1.4 to +0.3) | -0.8 (-1.6 to +0.0) |
