# Stricter leakage check (test split, 2164 cases)

Rules and methods: top of `eval_leakage.py`.

| Top-1, % | current rule | recounted | with prior |
|---|---|---|---|
| paper ranker | 19.3 (16.5 to 22.3) | 15.8 (13.2 to 18.3) | 15.0 (12.6 to 17.6) |
| paper combined | 24.5 (21.2 to 27.9) | 22.3 (19.2 to 25.4) | 22.5 (19.4 to 25.6) |
| control | 21.7 (18.7 to 24.7) | 18.7 (16.0 to 21.5) | 18.1 (15.4 to 20.9) |
| website ranker | 19.3 (16.5 to 22.3) | 18.2 (15.4 to 21.0) | 15.6 (13.0 to 18.4) |
| website combined | 24.5 (21.4 to 27.9) | 24.0 (20.9 to 27.3) | 22.6 (19.6 to 25.8) |

| Top-10, % / MRR | current rule | recounted | with prior |
|---|---|---|---|
| paper ranker | 33.3 / 23.9 | 28.9 / 20.2 | 28.6 / 19.7 |
| paper combined | 40.5 / 30.1 | 38.2 / 28.0 | 38.9 / 28.3 |
| control | 37.5 / 27.3 | 34.2 / 24.2 | 34.8 / 24.2 |
| website ranker | 34.6 / 24.5 | 32.9 / 23.3 | 30.8 / 20.9 |
| website combined | 41.3 / 30.6 | 40.5 / 29.9 | 39.5 / 28.6 |

Differences in Top-1, points:

| | current rule | recounted | with prior |
|---|---|---|---|
| paper combined − paper ranker | +5.2 (+3.0 to +7.3) | +6.6 (+4.4 to +8.8) | +7.5 (+5.5 to +9.6) |
| paper combined − control | +2.8 (+1.2 to +4.5) | +3.7 (+2.1 to +5.2) | +4.4 (+2.9 to +6.1) |
| website combined − website ranker | +5.2 (+3.2 to +7.2) | +5.8 (+3.8 to +7.9) | +7.0 (+4.9 to +9.1) |

Change from the current rule, Top-1 points:

| | recounted | with prior |
|---|---|---|
| paper ranker | -3.6 (-5.1 to -2.1) | -4.3 (-5.6 to -3.1) |
| paper combined | -2.2 (-3.2 to -1.2) | -2.0 (-3.0 to -1.0) |
| control | -3.0 (-4.4 to -1.6) | -3.6 (-5.0 to -2.2) |
| website ranker | -1.2 (-2.5 to +0.2) | -3.7 (-4.9 to -2.5) |
| website combined | -0.6 (-1.4 to +0.3) | -1.9 (-2.8 to -1.0) |
