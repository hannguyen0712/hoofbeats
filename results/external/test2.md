# External comparison: LIRICAL (test2)

300 of 1137 test2 cases. LIRICAL 2.0.3, phenotype-only, the same HPO release (2026-09-01). Leakage control for LIRICAL: annotation rows whose references are all the case's own papers are removed from its phenotype.hpoa. Ties count against the true disease; a disease LIRICAL does not list counts as a miss.

## All cases (300)

| method | Top-1 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|
| LIRICAL 2.0.3 | 17.3 (12.3 to 22.6) | 32.0 (25.6 to 38.7) | 42.0 (35.3 to 49.2) | 22.3 (17.1 to 27.7) |
| current ranker | 19.3 (13.7 to 25.1) | 36.0 (29.4 to 42.7) | 44.7 (37.6 to 52.3) | 25.1 (19.3 to 31.1) |
| new ranker | 21.3 (15.6 to 27.5) | 38.7 (32.1 to 45.6) | 49.0 (42.1 to 56.3) | 27.0 (21.3 to 33.1) |
| current combined | 30.0 (23.3 to 36.8) | 45.0 (38.1 to 52.2) | 53.3 (46.3 to 60.9) | 35.3 (28.8 to 41.9) |
| new combined | 30.7 (24.0 to 37.3) | 45.0 (38.0 to 52.4) | 54.0 (46.9 to 61.5) | 35.9 (29.6 to 42.5) |
| LIRICAL, no leakage control | 60.3 (53.4 to 66.6) | 77.7 (71.8 to 83.0) | 82.3 (76.9 to 87.4) | 67.0 (60.9 to 72.6) |
| current ranker, no leakage control | 64.3 (57.5 to 70.5) | 81.3 (75.7 to 86.4) | 86.0 (81.0 to 90.9) | 70.8 (64.8 to 76.3) |

| difference, points | Top-1 | MRR |
|---|---|---|
| current ranker − LIRICAL 2.0.3 | +2.0 (-1.6 to +5.7) | +2.8 (-0.0 to +5.6) |
| new ranker − LIRICAL 2.0.3 | +4.0 (+0.0 to +8.2) | +4.7 (+1.7 to +7.8) |
| current combined − LIRICAL 2.0.3 | +12.7 (+8.4 to +17.4) | +13.0 (+9.2 to +17.1) |
| new combined − LIRICAL 2.0.3 | +13.3 (+8.9 to +18.5) | +13.6 (+9.7 to +17.9) |
| current ranker, no leakage control − LIRICAL, no leakage control | +4.0 (-0.7 to +9.0) | +3.8 (+0.1 to +7.7) |

## Evaluable cases (225)

| method | Top-1 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|
| LIRICAL 2.0.3 | 23.1 (16.8 to 29.8) | 42.7 (35.0 to 50.7) | 56.0 (48.4 to 64.0) | 29.7 (23.2 to 36.4) |
| current ranker | 25.8 (18.9 to 33.0) | 48.0 (40.2 to 55.9) | 59.6 (51.3 to 67.8) | 33.4 (26.6 to 40.2) |
| new ranker | 28.4 (21.0 to 35.7) | 51.6 (43.6 to 59.6) | 65.3 (57.5 to 73.5) | 36.0 (29.0 to 43.0) |
| current combined | 40.0 (32.0 to 48.1) | 60.0 (52.2 to 67.9) | 71.1 (63.6 to 78.1) | 47.1 (39.6 to 54.7) |
| new combined | 40.9 (33.2 to 49.0) | 60.0 (51.9 to 67.8) | 72.0 (64.8 to 79.3) | 47.9 (40.3 to 55.6) |
| LIRICAL, no leakage control | 56.9 (49.0 to 64.7) | 75.6 (68.9 to 81.8) | 80.9 (74.7 to 86.7) | 64.1 (57.1 to 71.3) |
| current ranker, no leakage control | 60.9 (53.2 to 68.9) | 79.1 (72.8 to 85.3) | 84.9 (79.2 to 90.4) | 67.8 (60.9 to 74.8) |

| difference, points | Top-1 | MRR |
|---|---|---|
| current ranker − LIRICAL 2.0.3 | +2.7 (-2.2 to +7.5) | +3.7 (+0.0 to +7.4) |
| new ranker − LIRICAL 2.0.3 | +5.3 (+0.0 to +10.6) | +6.3 (+2.5 to +10.4) |
| current combined − LIRICAL 2.0.3 | +16.9 (+11.1 to +22.8) | +17.4 (+12.5 to +22.6) |
| new combined − LIRICAL 2.0.3 | +17.8 (+12.1 to +23.9) | +18.1 (+13.1 to +23.2) |
| current ranker, no leakage control − LIRICAL, no leakage control | +4.0 (-1.6 to +9.4) | +3.7 (-0.4 to +7.7) |
