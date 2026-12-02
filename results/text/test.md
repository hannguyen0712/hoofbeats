# Patient text to diagnosis (PMC test split)

171 case reports, 131 diseases, 143 evaluable; skipped: {'true disease not in the knowledge base': 1}. Reading: Stage 1 with rules + numbers (no language model). 52 cases have a disease from the Phenopacket dev split, which was used to choose the combined weights. In 27 cases no present finding was read.

## Reading

Same HPO term and status. Curated lists also hold findings that are not in the located text, so recall here is not the reader's recall on stated findings.

| status | curated | read from text | in both | share of curated found |
|---|---|---|---|---|
| present | 2101 | 1350 | 724 | 34.5% |
| absent | 1028 | 161 | 35 | 3.4% |

## All cases (171)

| ranking | input | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | curated | 29.2 (22.2 to 37.0) | 40.4 (32.9 to 48.6) | 46.2 (38.4 to 54.5) | 35.4 (28.7 to 43.0) |
| ranker | found only | 8.8 (4.5 to 13.5) | 18.7 (12.8 to 25.3) | 22.2 (15.9 to 28.8) | 13.8 (9.4 to 18.6) |
| ranker | curated + extra | 22.8 (16.2 to 30.0) | 37.4 (29.9 to 45.9) | 43.3 (35.5 to 51.2) | 30.5 (23.9 to 37.7) |
| ranker | text | 8.8 (4.7 to 13.5) | 18.7 (12.5 to 25.4) | 23.4 (16.8 to 30.7) | 14.2 (9.7 to 19.2) |
| combined | curated | 36.3 (28.5 to 45.1) | 47.4 (39.3 to 55.7) | 55.6 (47.3 to 64.0) | 42.3 (35.0 to 50.4) |
| combined | found only | 11.7 (7.3 to 16.5) | 24.0 (17.2 to 31.1) | 32.7 (25.3 to 40.4) | 17.7 (12.8 to 22.9) |
| combined | curated + extra | 34.5 (26.7 to 42.3) | 46.8 (38.3 to 55.1) | 53.8 (45.5 to 61.8) | 41.2 (33.7 to 48.9) |
| combined | text | 16.4 (10.3 to 22.7) | 28.7 (21.7 to 36.0) | 33.3 (26.0 to 40.9) | 23.0 (16.9 to 29.0) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| ranker on text − ranker on curated | -20.5 (-27.4 to -14.0) | -21.6 (-28.7 to -15.0) | -22.8 (-30.8 to -15.4) | -21.2 (-27.0 to -15.6) |
| combined on text − combined on curated | -19.9 (-27.3 to -13.0) | -18.7 (-26.0 to -11.9) | -22.2 (-30.4 to -14.9) | -19.3 (-25.7 to -13.1) |
| ranker on found only − ranker on curated | -20.5 (-27.8 to -14.0) | -21.6 (-28.6 to -14.9) | -24.0 (-31.1 to -17.0) | -21.6 (-28.1 to -15.9) |
| combined on found only − combined on curated | -24.6 (-31.5 to -17.9) | -23.4 (-30.7 to -16.2) | -22.8 (-31.8 to -14.7) | -24.6 (-30.6 to -18.5) |
| ranker on curated + extra − ranker on curated | -6.4 (-10.7 to -2.9) | -2.9 (-6.3 to +0.0) | -2.9 (-7.3 to +1.1) | -4.9 (-7.9 to -2.2) |
| combined on curated + extra − combined on curated | -1.8 (-5.7 to +1.8) | -0.6 (-4.0 to +2.3) | -1.8 (-5.4 to +1.7) | -1.2 (-4.1 to +1.8) |
| combined on text − ranker on text | +7.6 (+2.9 to +12.5) | +9.9 (+5.1 to +15.2) | +9.9 (+5.1 to +14.8) | +8.8 (+5.0 to +12.7) |
| combined on curated − ranker on curated | +7.0 (+1.2 to +13.1) | +7.0 (+2.2 to +12.1) | +9.4 (+4.0 to +15.2) | +6.9 (+2.5 to +11.5) |

## Evaluable cases (143)

| ranking | input | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | curated | 35.0 (26.8 to 43.7) | 48.3 (39.4 to 57.0) | 55.2 (46.1 to 64.1) | 42.3 (34.5 to 50.5) |
| ranker | found only | 10.5 (5.3 to 16.5) | 22.4 (15.0 to 29.8) | 26.6 (19.0 to 34.3) | 16.5 (11.1 to 22.2) |
| ranker | curated + extra | 27.3 (19.9 to 35.3) | 44.8 (35.6 to 53.7) | 51.7 (43.2 to 60.3) | 36.4 (29.0 to 44.2) |
| ranker | text | 10.5 (5.4 to 16.3) | 22.4 (15.1 to 30.5) | 28.0 (20.1 to 36.8) | 16.9 (11.5 to 23.0) |
| combined | curated | 43.4 (34.5 to 52.5) | 56.6 (47.8 to 65.1) | 66.4 (57.6 to 74.5) | 50.6 (42.6 to 58.7) |
| combined | found only | 14.0 (8.5 to 19.3) | 28.7 (20.3 to 36.9) | 39.2 (30.3 to 47.9) | 21.2 (15.4 to 26.9) |
| combined | curated + extra | 41.3 (32.6 to 50.3) | 55.9 (46.9 to 65.3) | 64.3 (55.6 to 72.4) | 49.2 (41.2 to 57.6) |
| combined | text | 19.6 (12.9 to 27.3) | 34.3 (25.7 to 42.8) | 39.9 (31.7 to 48.6) | 27.5 (20.8 to 35.1) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| ranker on text − ranker on curated | -24.5 (-32.6 to -16.9) | -25.9 (-34.5 to -17.7) | -27.3 (-36.5 to -17.9) | -25.4 (-32.6 to -18.6) |
| combined on text − combined on curated | -23.8 (-32.2 to -15.9) | -22.4 (-30.8 to -13.8) | -26.6 (-35.8 to -17.0) | -23.1 (-30.2 to -15.9) |
| ranker on found only − ranker on curated | -24.5 (-32.9 to -16.6) | -25.9 (-34.5 to -17.7) | -28.7 (-37.5 to -20.4) | -25.9 (-33.3 to -19.0) |
| combined on found only − combined on curated | -29.4 (-37.4 to -21.8) | -28.0 (-36.4 to -19.5) | -27.3 (-37.3 to -16.9) | -29.4 (-36.3 to -22.5) |
| ranker on curated + extra − ranker on curated | -7.7 (-12.3 to -3.4) | -3.5 (-7.6 to +0.7) | -3.5 (-8.7 to +1.4) | -5.9 (-9.2 to -2.5) |
| combined on curated + extra − combined on curated | -2.1 (-6.6 to +2.2) | -0.7 (-4.3 to +2.9) | -2.1 (-6.5 to +2.1) | -1.4 (-4.8 to +2.1) |
| combined on text − ranker on text | +9.1 (+4.1 to +14.8) | +11.9 (+5.7 to +17.9) | +11.9 (+6.4 to +17.9) | +10.6 (+6.3 to +15.1) |
| combined on curated − ranker on curated | +8.4 (+1.4 to +15.5) | +8.4 (+2.7 to +14.5) | +11.2 (+4.4 to +17.8) | +8.3 (+3.0 to +13.7) |
