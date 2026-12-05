# Stricter leakage check (dev split, 842 cases)

Rules and methods: top of `eval_leakage.py`.

| Top-1, % | current rule | recounted | with prior |
|---|---|---|---|
| paper ranker | 17.5 (13.0 to 22.4) | 13.2 (9.5 to 17.3) | 12.1 (8.6 to 16.1) |
| paper combined | 25.9 (20.8 to 30.9) | 23.0 (18.3 to 28.0) | 23.5 (18.8 to 28.5) |
| control | 22.4 (17.8 to 27.7) | 18.8 (14.6 to 23.3) | 18.8 (14.6 to 23.3) |
| website ranker | 18.5 (14.1 to 23.4) | 16.4 (12.0 to 20.9) | 13.7 (9.9 to 17.9) |
| website combined | 27.2 (21.9 to 32.5) | 26.2 (21.3 to 31.6) | 23.9 (19.0 to 29.0) |

| Top-10, % / MRR | current rule | recounted | with prior |
|---|---|---|---|
| paper ranker | 32.1 / 22.6 | 26.8 / 18.1 | 28.0 / 17.9 |
| paper combined | 39.3 / 30.8 | 36.9 / 28.2 | 37.9 / 28.8 |
| control | 37.6 / 27.8 | 33.0 / 23.8 | 34.2 / 24.3 |
| website ranker | 32.4 / 23.4 | 30.5 / 21.4 | 28.9 / 19.2 |
| website combined | 41.2 / 32.1 | 39.9 / 31.1 | 39.0 / 29.3 |

Differences in Top-1, points:

| | current rule | recounted | with prior |
|---|---|---|---|
| paper combined − paper ranker | +8.4 (+5.0 to +12.0) | +9.9 (+6.6 to +13.4) | +11.4 (+7.9 to +15.1) |
| paper combined − control | +3.4 (+1.0 to +6.2) | +4.3 (+1.6 to +6.8) | +4.8 (+2.3 to +7.4) |
| website combined − website ranker | +8.7 (+5.4 to +12.1) | +9.9 (+6.3 to +13.8) | +10.2 (+6.6 to +14.1) |

Change from the current rule, Top-1 points:

| | recounted | with prior |
|---|---|---|
| paper ranker | -4.3 (-6.7 to -2.2) | -5.3 (-7.6 to -3.4) |
| paper combined | -2.9 (-4.1 to -1.7) | -2.4 (-3.8 to -1.1) |
| control | -3.7 (-5.5 to -2.1) | -3.7 (-5.3 to -2.2) |
| website ranker | -2.1 (-4.3 to -0.5) | -4.9 (-7.0 to -3.1) |
| website combined | -1.0 (-2.1 to +0.1) | -3.3 (-4.8 to -1.9) |
