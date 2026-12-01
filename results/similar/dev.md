# Similar patients and disease profiles (dev split)

Each case is scored with settings (mu, beta, lambda) chosen on the other folds. Fold 0: + patients (0.0, 0.0, 48.0), + profiles (0.0, 16.0, 0.0), in library (2.0, 0.0, 0.0), in library + profiles (6.0, 32.0, 0.0), combined (0.0, 32.0, 24.0). Fold 1: + patients (0.0, 0.0, 16.0), + profiles (0.0, 8.0, 0.0), in library (2.0, 0.0, 0.0), in library + profiles (6.0, 32.0, 0.0), combined (0.0, 32.0, 24.0). Fold 2: + patients (0.0, 0.0, 16.0), + profiles (0.0, 8.0, 0.0), in library (2.0, 0.0, 0.0), in library + profiles (6.0, 32.0, 0.0), combined (0.0, 64.0, 48.0). Fold 3: + patients (0.0, 0.0, 64.0), + profiles (0.0, 32.0, 0.0), in library (3.0, 0.0, 0.0), in library + profiles (12.0, 64.0, 0.0), combined (0.0, 64.0, 48.0). Fold 4: + patients (0.0, 0.0, 24.0), + profiles (0.0, 24.0, 0.0), in library (2.0, 0.0, 0.0), in library + profiles (6.0, 32.0, 0.0), combined (0.0, 64.0, 48.0). Chosen on all of dev, for test: + patients (0.0, 0.0, 16.0), + profiles (0.0, 16.0, 0.0), in library (2.0, 0.0, 0.0), in library + profiles (6.0, 32.0, 0.0), combined (0.0, 64.0, 48.0).

## All 842 cases

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 17.5 (13.0 to 22.4) | 24.9 (19.8 to 30.2) | 29.0 (23.5 to 34.7) | 32.1 (26.3 to 37.9) | 22.6 (17.9 to 27.5) |
| + patients | 21.6 (16.9 to 26.8) | 29.7 (24.2 to 35.6) | 32.9 (27.1 to 38.9) | 35.6 (29.6 to 41.8) | 26.9 (22.0 to 32.3) |
| + profiles | 17.5 (13.2 to 22.1) | 26.0 (20.6 to 31.4) | 29.6 (24.1 to 35.2) | 33.7 (28.0 to 39.6) | 23.1 (18.4 to 27.8) |
| in library | 19.6 (14.9 to 24.5) | 26.5 (21.3 to 32.0) | 29.9 (24.4 to 35.7) | 33.0 (27.1 to 39.1) | 24.5 (19.6 to 29.5) |
| in library + profiles | 22.2 (17.6 to 27.3) | 30.5 (25.1 to 36.2) | 33.8 (28.2 to 39.8) | 37.6 (31.4 to 43.9) | 27.6 (22.6 to 32.9) |
| combined | 25.4 (20.4 to 30.6) | 33.1 (27.5 to 39.1) | 35.2 (29.2 to 41.3) | 38.7 (32.5 to 45.1) | 30.4 (25.0 to 35.8) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | +8.0 (+4.8 to +11.4) | +6.2 (+3.6 to +8.9) | +6.7 (+4.2 to +9.4) | +7.8 (+5.0 to +10.7) |
| combined − + patients | +3.8 (+1.3 to +6.3) | +2.3 (+0.4 to +4.4) | +3.1 (+1.0 to +5.4) | +3.5 (+1.7 to +5.5) |
| combined − + profiles | +8.0 (+4.9 to +11.3) | +5.6 (+3.4 to +8.1) | +5.0 (+2.7 to +7.4) | +7.3 (+4.8 to +10.0) |
| combined − in library | +5.8 (+2.6 to +9.0) | +5.2 (+2.8 to +7.9) | +5.7 (+3.6 to +8.1) | +5.9 (+3.3 to +8.6) |
| combined − in library + profiles | +3.2 (+1.2 to +5.5) | +1.3 (-0.6 to +3.1) | +1.1 (-0.6 to +2.7) | +2.7 (+1.1 to +4.5) |

## Decision

- yes: MRR above 'ranker' (interval above 0)
- yes: Top-1 not below 'ranker'
- yes: MRR above 'in library' (interval above 0)
- yes: Top-1 not below 'in library'
- yes: MRR above 'in library + profiles' (interval above 0)
- yes: Top-1 not below 'in library + profiles'

**Passed** on dev.

## Evaluable cases (534)

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 27.5 (21.3 to 33.9) | 39.3 (32.2 to 46.5) | 45.7 (38.6 to 53.0) | 50.6 (43.3 to 58.1) | 35.6 (29.3 to 41.8) |
| + patients | 34.1 (27.6 to 40.9) | 46.8 (39.9 to 54.0) | 51.9 (44.7 to 59.2) | 56.2 (48.7 to 63.5) | 42.3 (35.9 to 49.0) |
| + profiles | 27.5 (21.5 to 33.8) | 41.0 (34.0 to 48.3) | 46.6 (39.5 to 53.8) | 53.2 (46.1 to 60.1) | 36.4 (30.3 to 42.7) |
| in library | 30.9 (24.3 to 37.2) | 41.8 (34.7 to 49.1) | 47.2 (39.9 to 54.9) | 52.1 (44.9 to 59.4) | 38.6 (32.1 to 45.1) |
| in library + profiles | 35.0 (28.7 to 41.3) | 48.1 (41.4 to 55.3) | 53.4 (46.5 to 60.6) | 59.4 (52.5 to 66.7) | 43.6 (37.6 to 49.9) |
| combined | 40.1 (33.8 to 46.8) | 52.2 (45.5 to 59.1) | 55.4 (48.4 to 62.5) | 61.0 (54.2 to 68.2) | 47.8 (41.8 to 54.5) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | +12.5 (+7.2 to +17.9) | +9.7 (+5.7 to +13.9) | +10.5 (+6.7 to +14.5) | +12.2 (+7.9 to +16.6) |
| combined − + patients | +6.0 (+2.0 to +10.0) | +3.6 (+0.6 to +6.7) | +4.9 (+1.4 to +8.4) | +5.5 (+2.6 to +8.4) |
| combined − + profiles | +12.5 (+7.9 to +17.6) | +8.8 (+5.5 to +12.2) | +7.9 (+4.4 to +11.4) | +11.5 (+7.7 to +15.6) |
| combined − in library | +9.2 (+3.8 to +14.2) | +8.2 (+4.4 to +12.2) | +9.0 (+5.6 to +12.5) | +9.3 (+5.1 to +13.2) |
| combined − in library + profiles | +5.1 (+1.9 to +8.4) | +2.1 (-0.9 to +4.8) | +1.7 (-1.0 to +4.1) | +4.3 (+1.7 to +7.0) |

## True disease has an allowed library patient (407)

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 30.5 (23.2 to 37.8) | 43.7 (35.9 to 51.6) | 51.1 (42.7 to 59.3) | 56.3 (47.9 to 64.5) | 39.3 (32.1 to 46.7) |
| + patients | 41.8 (33.8 to 49.5) | 57.0 (48.9 to 64.7) | 62.4 (54.6 to 70.1) | 67.6 (59.8 to 74.9) | 51.2 (43.7 to 58.4) |
| + profiles | 29.5 (22.5 to 36.6) | 45.2 (37.0 to 53.4) | 51.8 (43.7 to 59.9) | 58.2 (50.1 to 65.9) | 39.4 (32.5 to 46.5) |
| in library | 35.4 (27.7 to 43.2) | 47.9 (39.8 to 55.9) | 54.1 (45.4 to 62.2) | 59.7 (51.4 to 67.7) | 44.0 (36.5 to 51.6) |
| in library + profiles | 41.0 (33.8 to 48.2) | 55.0 (47.2 to 62.6) | 61.2 (53.3 to 68.5) | 67.8 (60.0 to 75.0) | 50.3 (43.4 to 57.2) |
| combined | 47.4 (39.9 to 54.8) | 60.7 (52.6 to 68.1) | 64.1 (56.0 to 71.9) | 69.3 (61.5 to 77.0) | 55.7 (48.4 to 62.8) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | +17.0 (+10.9 to +23.0) | +13.0 (+8.2 to +18.2) | +13.0 (+8.4 to +17.7) | +16.4 (+11.5 to +21.5) |
| combined − + patients | +5.7 (+1.2 to +10.2) | +1.7 (-1.0 to +4.6) | +1.7 (-1.3 to +4.6) | +4.5 (+1.5 to +7.6) |
| combined − + profiles | +17.9 (+12.5 to +23.8) | +12.3 (+8.3 to +16.6) | +11.1 (+6.9 to +15.5) | +16.4 (+11.9 to +21.1) |
| combined − in library | +12.0 (+6.0 to +17.9) | +10.1 (+5.5 to +15.1) | +9.6 (+5.5 to +14.0) | +11.8 (+7.0 to +16.7) |
| combined − in library + profiles | +6.4 (+2.5 to +10.7) | +2.9 (-0.7 to +6.5) | +1.5 (-1.9 to +4.7) | +5.5 (+2.4 to +8.8) |

## True disease has no allowed library patient (435)

| method | Top-1 | Top-3 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | 5.3 (2.0 to 9.0) | 7.4 (3.4 to 12.0) | 8.3 (4.0 to 13.2) | 9.4 (5.1 to 14.4) | 6.9 (3.4 to 11.1) |
| + patients | 2.8 (0.7 to 5.4) | 4.1 (1.6 to 7.7) | 5.3 (2.5 to 9.0) | 5.7 (2.7 to 9.7) | 4.1 (1.8 to 7.1) |
| + profiles | 6.2 (2.8 to 10.4) | 8.0 (4.0 to 12.7) | 8.7 (4.5 to 13.5) | 10.8 (6.3 to 15.9) | 7.8 (4.2 to 12.2) |
| in library | 4.8 (1.8 to 8.4) | 6.4 (2.9 to 10.8) | 7.4 (3.5 to 11.8) | 8.0 (4.0 to 12.7) | 6.2 (3.0 to 10.1) |
| in library + profiles | 4.6 (2.0 to 8.0) | 7.6 (3.6 to 12.1) | 8.3 (4.2 to 12.9) | 9.4 (5.3 to 14.3) | 6.5 (3.4 to 10.3) |
| combined | 4.8 (2.1 to 8.0) | 7.4 (3.7 to 11.5) | 8.0 (4.2 to 12.5) | 10.1 (5.8 to 15.2) | 6.6 (3.4 to 10.2) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| combined − ranker | -0.5 (-2.9 to +1.9) | -0.2 (-1.4 to +0.9) | +0.7 (-0.5 to +2.2) | -0.3 (-2.1 to +1.4) |
| combined − + patients | +2.1 (+0.0 to +4.6) | +2.8 (+0.5 to +5.7) | +4.4 (+1.6 to +7.8) | +2.5 (+0.6 to +5.1) |
| combined − + profiles | -1.4 (-3.0 to -0.2) | -0.7 (-1.5 to +0.0) | -0.7 (-1.8 to +0.0) | -1.2 (-2.3 to -0.4) |
| combined − in library | +0.0 (-1.8 to +1.9) | +0.7 (-0.7 to +2.4) | +2.1 (+0.7 to +3.8) | +0.4 (-0.9 to +1.9) |
| combined − in library + profiles | +0.2 (-0.9 to +1.6) | -0.2 (-0.7 to +0.0) | +0.7 (+0.0 to +1.6) | +0.1 (-0.7 to +0.9) |
