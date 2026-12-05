# alt ranking systems (dev)

Fitted methods: each dev case is scored by a model fitted on the other 4 folds. The method with the best MRR (first row) runs once on test3 only if it passes.

## Decision

boosted trees against current combined: MRR -0.4 (-1.6 to +0.8) (interval must be above 0), Top-1 -1.0 (-2.5 to +0.7) (must not be lower). **Not passed** on dev.

## All cases (842)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| boosted trees | 26.2 (21.1 to 31.7) | 38.0 (31.7 to 44.1) | 42.2 (35.6 to 48.5) | 50.5 (43.8 to 56.9) | 31.7 (26.4 to 37.2) |
| current combined | 27.2 (21.9 to 32.5) | 36.8 (30.8 to 42.9) | 41.2 (34.9 to 47.6) | 49.2 (42.4 to 55.6) | 32.1 (26.6 to 37.6) |
| LR alone | 18.8 (14.3 to 23.3) | 30.6 (24.7 to 36.6) | 34.0 (27.9 to 39.9) | 43.2 (36.8 to 49.5) | 24.5 (19.6 to 29.4) |
| Resnik alone | 15.0 (11.1 to 19.2) | 25.9 (20.8 to 31.3) | 30.3 (24.6 to 36.0) | 42.0 (35.9 to 48.4) | 20.3 (16.1 to 24.6) |
| profile alone | 7.1 (4.9 to 9.7) | 16.3 (12.4 to 20.6) | 21.1 (16.6 to 26.2) | 33.8 (28.5 to 39.8) | 11.7 (9.0 to 14.8) |
| patient alone | 18.5 (14.1 to 23.0) | 30.0 (24.3 to 35.6) | 33.3 (27.4 to 39.1) | 41.0 (34.3 to 47.5) | 24.0 (19.1 to 28.7) |
| rank fusion | 22.9 (18.0 to 27.9) | 35.7 (29.8 to 41.7) | 39.5 (33.3 to 45.8) | 49.4 (42.8 to 56.1) | 29.0 (23.8 to 34.1) |
| linear listwise | 25.5 (20.4 to 30.6) | 37.5 (31.4 to 43.7) | 42.8 (36.2 to 49.3) | 50.5 (43.8 to 57.1) | 31.5 (26.1 to 36.9) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| boosted trees − current combined | -1.0 (-2.5 to +0.7) | +1.0 (-1.0 to +2.8) | -0.4 (-1.6 to +0.8) |
| LR alone − current combined | -8.4 (-11.8 to -5.4) | -7.2 (-10.3 to -4.3) | -7.6 (-10.4 to -5.1) |
| Resnik alone − current combined | -12.2 (-15.8 to -8.9) | -10.9 (-14.3 to -7.7) | -11.8 (-14.9 to -9.0) |
| profile alone − current combined | -20.1 (-24.6 to -15.7) | -20.1 (-24.9 to -15.2) | -20.4 (-24.8 to -16.2) |
| patient alone − current combined | -8.7 (-11.9 to -5.7) | -8.0 (-11.8 to -4.5) | -8.1 (-10.9 to -5.6) |
| rank fusion − current combined | -4.3 (-6.9 to -1.9) | -1.7 (-3.2 to -0.2) | -3.1 (-4.9 to -1.4) |
| linear listwise − current combined | -1.7 (-3.3 to -0.1) | +1.5 (+0.2 to +2.9) | -0.6 (-1.6 to +0.3) |

## Evaluable cases (534)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| boosted trees | 41.4 (34.5 to 48.3) | 59.4 (52.5 to 66.2) | 65.7 (58.8 to 72.9) | 78.7 (72.6 to 84.3) | 49.8 (43.3 to 56.4) |
| current combined | 42.9 (36.2 to 49.7) | 58.1 (51.3 to 65.0) | 65.0 (57.9 to 72.1) | 77.5 (71.4 to 83.7) | 50.6 (44.2 to 57.1) |
| LR alone | 29.6 (23.0 to 36.0) | 48.3 (41.1 to 56.1) | 53.6 (46.3 to 61.2) | 68.2 (61.6 to 74.8) | 38.5 (32.1 to 44.9) |
| Resnik alone | 23.6 (17.6 to 29.4) | 40.8 (33.9 to 47.8) | 47.8 (40.5 to 55.4) | 66.3 (59.4 to 73.0) | 32.0 (26.0 to 37.6) |
| profile alone | 11.2 (7.7 to 15.3) | 25.7 (19.9 to 31.9) | 33.3 (26.5 to 40.1) | 53.4 (46.7 to 60.1) | 18.5 (14.3 to 22.8) |
| patient alone | 29.2 (23.4 to 35.4) | 46.8 (39.6 to 54.1) | 51.9 (44.4 to 59.3) | 63.7 (55.9 to 71.1) | 37.6 (31.6 to 44.0) |
| rank fusion | 36.1 (29.6 to 43.2) | 56.4 (49.4 to 63.3) | 62.4 (55.4 to 69.6) | 77.9 (71.9 to 83.9) | 45.7 (39.5 to 52.3) |
| linear listwise | 40.3 (33.9 to 47.1) | 59.2 (52.1 to 66.2) | 67.4 (60.5 to 74.3) | 79.6 (73.7 to 85.3) | 49.6 (43.3 to 56.1) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| boosted trees − current combined | -1.5 (-4.0 to +1.1) | +0.7 (-2.0 to +3.6) | -0.8 (-2.8 to +1.2) |
| LR alone − current combined | -13.3 (-18.4 to -8.1) | -11.4 (-15.9 to -6.8) | -12.1 (-16.2 to -8.0) |
| Resnik alone − current combined | -19.3 (-24.2 to -14.3) | -17.2 (-21.9 to -12.5) | -18.7 (-22.7 to -14.6) |
| profile alone − current combined | -31.6 (-37.5 to -25.6) | -31.6 (-38.3 to -25.5) | -32.1 (-37.8 to -26.6) |
| patient alone − current combined | -13.7 (-18.8 to -9.1) | -13.1 (-19.0 to -8.0) | -13.1 (-17.2 to -9.2) |
| rank fusion − current combined | -6.7 (-10.7 to -2.8) | -2.6 (-5.0 to -0.4) | -4.9 (-7.8 to -2.1) |
| linear listwise − current combined | -2.6 (-5.2 to +0.0) | +2.4 (+0.4 to +4.6) | -1.0 (-2.6 to +0.6) |

## True disease has an allowed library patient (407)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| boosted trees | 50.1 (42.4 to 58.0) | 70.0 (63.0 to 76.9) | 76.4 (69.6 to 82.9) | 88.9 (84.2 to 92.9) | 59.4 (52.3 to 66.3) |
| current combined | 51.6 (44.2 to 58.8) | 66.8 (59.2 to 74.0) | 74.0 (66.7 to 81.1) | 86.5 (80.7 to 91.6) | 59.6 (52.5 to 66.5) |
| LR alone | 33.4 (26.1 to 40.9) | 53.8 (45.4 to 62.1) | 59.0 (50.9 to 67.1) | 73.0 (65.6 to 80.0) | 43.1 (35.8 to 50.6) |
| Resnik alone | 26.5 (19.9 to 33.1) | 45.2 (37.4 to 52.7) | 53.3 (45.0 to 61.2) | 70.0 (62.5 to 77.2) | 35.6 (29.0 to 42.1) |
| profile alone | 12.0 (7.7 to 16.5) | 27.0 (20.4 to 34.1) | 35.4 (28.0 to 43.3) | 54.8 (46.9 to 62.9) | 19.3 (14.6 to 24.3) |
| patient alone | 38.3 (31.2 to 45.4) | 62.2 (54.5 to 69.6) | 68.8 (61.4 to 75.9) | 84.8 (79.0 to 90.2) | 49.6 (42.7 to 55.9) |
| rank fusion | 46.2 (38.7 to 53.7) | 65.8 (58.3 to 73.4) | 71.3 (64.1 to 78.7) | 85.3 (79.4 to 90.5) | 55.6 (48.7 to 62.6) |
| linear listwise | 50.6 (43.0 to 57.9) | 68.1 (60.7 to 75.4) | 77.4 (70.2 to 83.9) | 88.0 (82.4 to 92.6) | 59.7 (52.6 to 66.3) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| boosted trees − current combined | -1.5 (-4.2 to +1.5) | +2.5 (-1.2 to +6.2) | -0.2 (-2.0 to +1.7) |
| LR alone − current combined | -18.2 (-24.3 to -12.4) | -15.0 (-20.5 to -9.8) | -16.5 (-21.3 to -11.7) |
| Resnik alone − current combined | -25.1 (-31.0 to -19.6) | -20.6 (-26.4 to -15.0) | -24.0 (-28.9 to -19.4) |
| profile alone − current combined | -39.6 (-46.4 to -32.6) | -38.6 (-46.3 to -30.8) | -40.3 (-46.4 to -34.0) |
| patient alone − current combined | -13.3 (-19.0 to -7.8) | -5.2 (-10.5 to -0.3) | -10.0 (-14.5 to -5.8) |
| rank fusion − current combined | -5.4 (-10.1 to -0.7) | -2.7 (-5.4 to +0.0) | -4.0 (-7.1 to -0.8) |
| linear listwise − current combined | -1.0 (-3.7 to +1.7) | +3.4 (+1.2 to +5.9) | +0.1 (-1.5 to +1.7) |

## True disease has no allowed library patient (435)

| method | Top-1 | Top-5 | Top-10 | Top-50 | MRR |
|---|---|---|---|---|---|
| boosted trees | 3.9 (1.6 to 7.0) | 8.0 (4.2 to 12.7) | 10.1 (5.6 to 15.3) | 14.5 (8.9 to 20.4) | 5.9 (3.0 to 9.2) |
| current combined | 4.4 (1.9 to 7.3) | 8.7 (4.7 to 13.5) | 10.6 (6.0 to 15.8) | 14.3 (8.8 to 20.2) | 6.4 (3.5 to 9.7) |
| LR alone | 5.1 (2.1 to 8.7) | 9.0 (4.6 to 14.1) | 10.6 (5.9 to 15.8) | 15.4 (9.9 to 21.4) | 7.0 (3.7 to 10.9) |
| Resnik alone | 4.1 (1.7 to 7.3) | 7.8 (3.7 to 12.7) | 8.7 (4.5 to 13.6) | 15.9 (10.4 to 21.9) | 6.0 (3.1 to 9.6) |
| profile alone | 2.5 (0.7 to 4.7) | 6.2 (3.1 to 9.9) | 7.8 (4.4 to 12.0) | 14.3 (9.2 to 20.0) | 4.6 (2.3 to 7.4) |
| patient alone | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.0) | 0.0 (0.0 to 0.1) |
| rank fusion | 1.1 (0.0 to 2.9) | 7.6 (3.9 to 11.9) | 9.9 (5.5 to 14.8) | 15.9 (10.3 to 22.0) | 4.1 (2.2 to 6.7) |
| linear listwise | 2.1 (0.7 to 3.9) | 9.0 (5.2 to 13.4) | 10.3 (5.8 to 15.5) | 15.4 (9.7 to 21.5) | 5.1 (2.8 to 7.8) |

| difference, points | Top-1 | Top-10 | MRR |
|---|---|---|---|
| boosted trees − current combined | -0.5 (-2.4 to +1.3) | -0.5 (-1.8 to +0.5) | -0.5 (-2.2 to +1.0) |
| LR alone − current combined | +0.7 (-1.5 to +2.9) | +0.0 (-1.3 to +1.0) | +0.6 (-0.7 to +2.2) |
| Resnik alone − current combined | -0.2 (-2.3 to +1.7) | -1.8 (-4.3 to +0.0) | -0.4 (-1.9 to +0.9) |
| profile alone − current combined | -1.8 (-3.9 to -0.2) | -2.8 (-5.2 to -0.7) | -1.7 (-3.9 to +0.0) |
| patient alone − current combined | -4.4 (-7.3 to -1.9) | -10.6 (-15.8 to -6.0) | -6.3 (-9.7 to -3.4) |
| rank fusion − current combined | -3.2 (-5.9 to -1.2) | -0.7 (-2.3 to +0.5) | -2.2 (-4.5 to -0.6) |
| linear listwise − current combined | -2.3 (-4.6 to -0.7) | -0.2 (-1.6 to +0.9) | -1.2 (-2.8 to -0.1) |
