# Patient text to diagnosis (PMC dev split)

62 case reports, 52 diseases, 52 evaluable; skipped: {'true disease not in the knowledge base': 2}. Reading: Stage 1 with rules + numbers (no language model). 19 cases have a disease from the Phenopacket dev split, which was used to choose the combined weights. In 6 cases no present finding was read.

## Reading

Same HPO term and status. Curated lists also hold findings that are not in the located text, so recall here is not the reader's recall on stated findings.

| status | curated | read from text | in both | share of curated found |
|---|---|---|---|---|
| present | 656 | 535 | 244 | 37.2% |
| absent | 523 | 76 | 17 | 3.3% |

## All cases (62)

| ranking | input | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | curated | 35.5 (23.2 to 49.2) | 48.4 (35.4 to 63.5) | 53.2 (40.0 to 69.0) | 41.9 (30.1 to 55.7) |
| ranker | found only | 12.9 (4.8 to 22.4) | 24.2 (13.1 to 37.1) | 30.6 (18.8 to 44.8) | 18.5 (10.2 to 28.5) |
| ranker | curated + extra | 21.0 (10.9 to 32.8) | 37.1 (24.6 to 50.8) | 48.4 (35.3 to 63.8) | 29.1 (19.1 to 40.5) |
| ranker | text | 9.7 (3.1 to 17.7) | 12.9 (5.0 to 22.0) | 24.2 (13.6 to 36.2) | 12.9 (6.3 to 21.0) |
| combined | curated | 46.8 (34.3 to 60.3) | 61.3 (47.8 to 75.8) | 62.9 (50.0 to 77.6) | 52.3 (40.7 to 65.9) |
| combined | found only | 14.5 (5.9 to 24.6) | 29.0 (17.5 to 42.4) | 30.6 (19.0 to 44.1) | 21.0 (11.8 to 31.7) |
| combined | curated + extra | 33.9 (22.0 to 46.7) | 53.2 (39.7 to 68.3) | 59.7 (46.8 to 74.6) | 43.0 (31.5 to 55.2) |
| combined | text | 14.5 (6.5 to 23.9) | 24.2 (13.8 to 36.7) | 30.6 (18.8 to 43.5) | 20.0 (11.5 to 29.8) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| ranker on text − ranker on curated | -25.8 (-38.7 to -15.3) | -35.5 (-49.2 to -23.3) | -29.0 (-42.4 to -16.7) | -29.1 (-41.1 to -18.8) |
| combined on text − combined on curated | -32.3 (-44.3 to -21.3) | -37.1 (-50.0 to -24.2) | -32.3 (-45.0 to -19.7) | -32.3 (-43.3 to -22.8) |
| ranker on found only − ranker on curated | -22.6 (-34.5 to -12.1) | -24.2 (-37.3 to -12.7) | -22.6 (-34.5 to -11.7) | -23.5 (-34.3 to -14.5) |
| combined on found only − combined on curated | -32.3 (-44.8 to -21.3) | -32.3 (-45.2 to -19.7) | -32.3 (-45.9 to -19.7) | -31.3 (-41.9 to -22.0) |
| ranker on curated + extra − ranker on curated | -14.5 (-24.6 to -6.6) | -11.3 (-20.7 to -4.3) | -4.8 (-12.1 to +1.6) | -12.8 (-21.4 to -6.4) |
| combined on curated + extra − combined on curated | -12.9 (-21.9 to -5.0) | -8.1 (-17.2 to -1.6) | -3.2 (-8.2 to +0.0) | -9.3 (-16.4 to -3.1) |
| combined on text − ranker on text | +4.8 (-1.6 to +12.5) | +11.3 (+4.7 to +20.0) | +6.5 (-3.2 to +16.4) | +7.1 (+1.5 to +13.9) |
| combined on curated − ranker on curated | +11.3 (+0.0 to +21.7) | +12.9 (+3.3 to +24.2) | +9.7 (+1.6 to +20.6) | +10.4 (+1.6 to +19.5) |

## Evaluable cases (52)

| ranking | input | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|---|
| ranker | curated | 42.3 (28.8 to 56.0) | 57.7 (42.9 to 72.2) | 63.5 (49.0 to 78.0) | 50.0 (36.5 to 63.0) |
| ranker | found only | 15.4 (5.9 to 25.5) | 28.8 (16.0 to 42.6) | 36.5 (22.8 to 50.9) | 22.0 (12.4 to 32.0) |
| ranker | curated + extra | 25.0 (13.2 to 37.3) | 44.2 (29.4 to 58.8) | 57.7 (42.9 to 72.2) | 34.7 (23.2 to 46.3) |
| ranker | text | 11.5 (3.7 to 21.2) | 15.4 (5.8 to 26.0) | 28.8 (16.0 to 42.3) | 15.3 (7.1 to 24.8) |
| combined | curated | 55.8 (41.7 to 69.2) | 73.1 (59.6 to 85.2) | 75.0 (62.3 to 86.8) | 62.4 (49.9 to 74.2) |
| combined | found only | 17.3 (6.1 to 29.4) | 34.6 (20.7 to 49.0) | 36.5 (22.2 to 51.0) | 25.0 (13.7 to 36.4) |
| combined | curated + extra | 40.4 (27.3 to 54.0) | 63.5 (49.1 to 77.4) | 71.2 (58.0 to 83.6) | 51.2 (39.4 to 63.5) |
| combined | text | 17.3 (7.5 to 28.0) | 28.8 (15.7 to 42.6) | 36.5 (22.2 to 51.0) | 23.8 (12.9 to 34.9) |

| difference, points | Top-1 | Top-5 | Top-10 | MRR |
|---|---|---|---|---|
| ranker on text − ranker on curated | -30.8 (-44.9 to -18.2) | -42.3 (-56.6 to -28.3) | -34.6 (-50.0 to -19.3) | -34.7 (-47.4 to -22.5) |
| combined on text − combined on curated | -38.5 (-51.0 to -25.9) | -44.2 (-58.5 to -29.8) | -38.5 (-52.7 to -25.0) | -38.5 (-49.6 to -27.2) |
| ranker on found only − ranker on curated | -26.9 (-40.4 to -14.8) | -28.8 (-42.3 to -14.8) | -26.9 (-39.6 to -15.1) | -28.0 (-39.8 to -17.0) |
| combined on found only − combined on curated | -38.5 (-51.9 to -26.2) | -38.5 (-51.9 to -24.1) | -38.5 (-52.0 to -24.0) | -37.4 (-48.0 to -26.5) |
| ranker on curated + extra − ranker on curated | -17.3 (-28.0 to -7.5) | -13.5 (-23.5 to -5.3) | -5.8 (-15.1 to +1.9) | -15.3 (-24.3 to -7.2) |
| combined on curated + extra − combined on curated | -15.4 (-25.5 to -6.1) | -9.6 (-20.4 to -1.9) | -3.8 (-9.6 to +0.0) | -11.1 (-19.2 to -4.2) |
| combined on text − ranker on text | +5.8 (-2.0 to +14.3) | +13.5 (+5.6 to +23.5) | +7.7 (-3.8 to +19.6) | +8.5 (+1.9 to +16.4) |
| combined on curated − ranker on curated | +13.5 (+0.0 to +26.3) | +15.4 (+4.0 to +28.1) | +11.5 (+2.0 to +23.6) | +12.4 (+2.4 to +22.7) |
