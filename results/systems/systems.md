# Accuracy by organ system (test split, 2164 cases)

2164 cases have a system; 293 of them are tied and count in more than one. Systems with fewer than 30 cases, not shown: Abnormal cellular phenotype (3), Constitutional symptom (1), Growth abnormality (28), Prenatal development or birth (9). Intervals are not corrected for the number of systems. The rules are at the top of `eval_systems.py`.

## All cases

Systems where the combined ranking is:

| measure | higher | the same | lower | higher, interval above 0 | lower, interval below 0 |
|---|---|---|---|---|---|
| Top-1 (main) | 12 | 1 (Ear) | 3 (Metabolism/homeostasis, Limbs, Neoplasm) | 6 | 0 |
| Top-5 | 13 | 1 (Metabolism/homeostasis) | 2 (Limbs, Neoplasm) | 8 | 0 |
| Top-10 | 15 | 1 (Neoplasm) | 0 | 9 | 0 |

| organ system | cases | diseases | have a library patient | Top-1, ranker | Top-1, combined | Top-1 difference, points | Top-5, ranker → combined | Top-10, ranker → combined |
|---|---|---|---|---|---|---|---|---|
| Integument | 65 | 34 | 62% | 40.0 (22.4 to 58.7) | 55.4 (35.6 to 73.6) | +15.4 (+1.8 to +30.3) | 50.8 → 58.5 | 58.5 → 64.6 |
| Blood and blood-forming tissues | 71 | 29 | 68% | 31.0 (16.1 to 47.2) | 40.8 (23.3 to 59.7) | +9.9 (-11.5 to +31.1) | 49.3 → 59.2 | 53.5 → 60.6 |
| Genitourinary system | 100 | 41 | 60% | 32.0 (18.2 to 45.0) | 40.0 (23.8 to 54.5) | +8.0 (-1.1 to +18.8) | 42.0 → 53.0 | 48.0 → 56.0 |
| Endocrine system | 32 | 13 | 50% | 31.2 (6.9 to 59.0) | 37.5 (6.7 to 65.8) | +6.2 (-15.4 to +25.6) | 43.8 → 46.9 | 46.9 → 50.0 |
| Metabolism/homeostasis | 121 | 61 | 55% | 38.0 (26.5 to 50.0) | 37.2 (23.6 to 50.8) | -0.8 (-9.8 to +8.9) | 47.1 → 47.1 | 52.1 → 53.7 |
| Cardiovascular system | 117 | 52 | 64% | 24.8 (14.2 to 36.1) | 36.8 (25.6 to 48.3) | +12.0 (+2.6 to +21.7) | 38.5 → 53.8 | 45.3 → 59.0 |
| Respiratory system | 35 | 17 | 57% | 14.3 (3.0 to 29.8) | 34.3 (10.0 to 58.5) | +20.0 (+0.0 to +38.5) | 28.6 → 40.0 | 31.4 → 48.6 |
| Immune system | 153 | 55 | 58% | 24.8 (14.0 to 36.8) | 29.4 (17.6 to 42.5) | +4.6 (+0.7 to +8.9) | 32.0 → 37.9 | 39.2 → 47.1 |
| Musculoskeletal system | 354 | 151 | 51% | 25.1 (18.5 to 32.8) | 26.8 (19.8 to 34.9) | +1.7 (-4.3 to +7.6) | 36.4 → 39.5 | 40.1 → 45.2 |
| Limbs | 47 | 24 | 62% | 31.9 (13.5 to 54.3) | 23.4 (6.4 to 44.2) | -8.5 (-20.0 to +2.1) | 51.1 → 44.7 | 55.3 → 61.7 |
| Eye | 169 | 59 | 48% | 18.3 (10.3 to 28.1) | 22.5 (14.1 to 31.3) | +4.1 (-4.1 to +12.7) | 28.4 → 38.5 | 34.9 → 43.8 |
| Head or neck | 306 | 143 | 49% | 15.0 (9.9 to 20.6) | 21.2 (15.0 to 27.7) | +6.2 (+1.3 to +11.4) | 22.9 → 33.0 | 27.5 → 35.9 |
| Digestive system | 47 | 24 | 45% | 6.4 (0.0 to 14.3) | 19.1 (6.5 to 36.1) | +12.8 (+3.7 to +25.6) | 8.5 → 21.3 | 12.8 → 27.7 |
| Nervous system | 865 | 257 | 49% | 11.9 (8.8 to 15.5) | 16.3 (12.4 to 20.4) | +4.4 (+1.6 to +7.2) | 18.7 → 26.5 | 23.4 → 30.3 |
| Ear | 31 | 14 | 13% | 12.9 (0.0 to 33.3) | 12.9 (0.0 to 33.3) | +0.0 (+0.0 to +0.0) | 12.9 → 16.1 | 12.9 → 16.1 |
| Neoplasm | 30 | 10 | 3% | 23.3 (0.0 to 55.3) | 3.3 (0.0 to 13.6) | -20.0 (-52.6 to +0.0) | 26.7 → 23.3 | 26.7 → 26.7 |

## Evaluable cases

Systems where the combined ranking is:

| measure | higher | the same | lower | higher, interval above 0 | lower, interval below 0 |
|---|---|---|---|---|---|
| Top-1 (main) | 9 | 0 | 2 (Metabolism/homeostasis, Limbs) | 5 | 0 |
| Top-5 | 9 | 1 (Metabolism/homeostasis) | 1 (Limbs) | 7 | 0 |
| Top-10 | 11 | 0 | 0 | 8 | 0 |

| organ system | cases | diseases | have a library patient | Top-1, ranker | Top-1, combined | Top-1 difference, points | Top-5, ranker → combined | Top-10, ranker → combined |
|---|---|---|---|---|---|---|---|---|
| Integument | 51 | 28 | 78% | 51.0 (30.8 to 70.6) | 70.6 (50.0 to 85.7) | +19.6 (+2.0 to +37.8) | 64.7 → 74.5 | 74.5 → 82.4 |
| Genitourinary system | 65 | 24 | 92% | 49.2 (31.9 to 65.1) | 61.5 (43.1 to 78.7) | +12.3 (-2.7 to +29.1) | 64.6 → 81.5 | 73.8 → 86.2 |
| Blood and blood-forming tissues | 49 | 22 | 96% | 44.9 (25.5 to 64.6) | 59.2 (38.0 to 78.1) | +14.3 (-15.8 to +43.4) | 71.4 → 85.7 | 77.6 → 87.8 |
| Cardiovascular system | 84 | 38 | 89% | 34.5 (20.9 to 47.7) | 51.2 (39.7 to 61.8) | +16.7 (+4.2 to +28.4) | 53.6 → 75.0 | 63.1 → 82.1 |
| Immune system | 92 | 33 | 96% | 41.3 (25.9 to 58.3) | 48.9 (31.8 to 66.7) | +7.6 (+1.2 to +14.4) | 53.3 → 63.0 | 65.2 → 78.3 |
| Metabolism/homeostasis | 92 | 43 | 72% | 50.0 (37.4 to 62.6) | 48.9 (33.7 to 64.6) | -1.1 (-12.6 to +11.5) | 62.0 → 62.0 | 68.5 → 70.7 |
| Musculoskeletal system | 260 | 113 | 68% | 34.2 (25.9 to 43.5) | 36.5 (27.5 to 46.6) | +2.3 (-5.7 to +10.3) | 49.6 → 53.8 | 54.6 → 61.5 |
| Eye | 120 | 41 | 68% | 25.8 (14.8 to 38.5) | 31.7 (21.4 to 42.4) | +5.8 (-6.2 to +17.0) | 40.0 → 54.2 | 49.2 → 61.7 |
| Head or neck | 215 | 99 | 68% | 21.4 (14.3 to 29.4) | 30.2 (22.1 to 39.0) | +8.8 (+1.8 to +16.1) | 32.6 → 47.0 | 39.1 → 51.2 |
| Nervous system | 533 | 166 | 76% | 19.3 (14.1 to 24.9) | 26.5 (20.6 to 32.7) | +7.1 (+2.7 to +12.0) | 30.4 → 43.0 | 37.9 → 49.2 |
| Limbs | 44 | 21 | 66% | 34.1 (12.8 to 58.3) | 25.0 (6.4 to 47.8) | -9.1 (-22.7 to +2.4) | 54.5 → 47.7 | 59.1 → 65.9 |
