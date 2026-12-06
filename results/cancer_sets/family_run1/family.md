# Family history on the TP53 database (2026-12-05)

Settings {'family_weight': 2.0, 'family_late': 1.0, 'use_family': True} were chosen on 937 carriers in 704 tune families and run once on the 890 carriers in 714 test families (split by md5 parity of the family id). Findings: the carrier's tumours; with family, also each relative's tumours, weighted by degree of relationship (degrees are to the proband, so a non-proband's relatives other than the proband count as unknown degree). Truth: Li-Fraumeni syndrome (OMIM:151623); the families' papers are removed from the knowledge base. Intervals: bootstrap over families. Referral rules are approximations without pedigree structure (no generations, no sides, no male breast cancer). All carriers have Li-Fraumeni, so only sensitivity is measured here.

## all test carriers (890 carriers, 714 families)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 7.5 (5.8 to 9.4) | 29.7 (26.6 to 32.7) | 16.2 (14.5 to 18.0) |
| ranker + family | 24.7 (20.9 to 28.6) | 52.1 (47.9 to 56.3) | 34.8 (31.4 to 38.4) |
| combined | 1.1 (0.5 to 1.9) | 19.6 (16.9 to 22.0) | 9.1 (8.1 to 10.1) |
| combined + family | 3.4 (2.1 to 4.9) | 35.1 (30.9 to 39.1) | 14.5 (12.9 to 16.3) |
| among syndromes | 1.1 (0.5 to 1.9) | 20.0 (17.4 to 22.6) | 12.0 (10.8 to 13.1) |
| among syndromes + family | 3.4 (2.1 to 4.9) | 38.4 (34.3 to 42.5) | 16.9 (15.2 to 18.7) |

| Top-10 change with family | difference |
|---|---|
| ranker | +22.5 (+19.0 to +26.1) |
| combined | +15.5 (+12.3 to +18.8) |
| among syndromes | +18.4 (+15.0 to +21.9) |

| referral | sensitivity |
|---|---|
| referral model alone (germline review suggested or higher) | 59.3 (56.1 to 62.9) |
| Chompret criteria | 44.9 (41.4 to 48.7) |
| any family rule (Chompret, Amsterdam II-style, NCCN-style) | 62.8 (59.5 to 66.4) |
| referral model or any family rule (the site's level) | 87.4 (85.1 to 89.7) |

## probands (628 carriers, 625 families)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 8.0 (5.9 to 10.0) | 32.2 (28.6 to 35.9) | 17.2 (15.3 to 19.3) |
| ranker + family | 21.2 (18.0 to 24.5) | 47.9 (44.0 to 51.8) | 31.2 (28.2 to 34.2) |
| combined | 1.4 (0.6 to 2.4) | 21.7 (18.4 to 25.0) | 10.2 (9.0 to 11.5) |
| combined + family | 3.0 (1.8 to 4.5) | 31.4 (27.6 to 35.0) | 14.2 (12.6 to 15.8) |
| among syndromes | 1.4 (0.6 to 2.4) | 22.1 (18.9 to 25.6) | 13.5 (12.0 to 15.1) |
| among syndromes + family | 3.0 (1.8 to 4.5) | 34.4 (30.7 to 38.1) | 16.8 (15.1 to 18.5) |

| Top-10 change with family | difference |
|---|---|
| ranker | +15.8 (+12.9 to +18.8) |
| combined | +9.7 (+7.5 to +12.1) |
| among syndromes | +12.3 (+9.7 to +15.0) |

| referral | sensitivity |
|---|---|
| referral model alone (germline review suggested or higher) | 62.9 (58.9 to 66.6) |
| Chompret criteria | 45.5 (41.6 to 49.5) |
| any family rule (Chompret, Amsterdam II-style, NCCN-style) | 62.9 (58.9 to 66.6) |
| referral model or any family rule (the site's level) | 89.0 (86.4 to 91.5) |

## with a relative with a tumour (426 carriers, 250 families)

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 7.5 (5.2 to 10.1) | 32.4 (27.9 to 36.9) | 16.7 (14.5 to 19.2) |
| ranker + family | 43.4 (36.7 to 50.6) | 79.3 (73.1 to 85.2) | 55.6 (49.6 to 61.5) |
| combined | 0.9 (0.2 to 2.0) | 20.9 (17.1 to 24.9) | 8.7 (7.4 to 10.3) |
| combined + family | 5.6 (3.1 to 8.6) | 53.3 (46.7 to 60.1) | 20.1 (17.1 to 23.4) |
| among syndromes | 0.9 (0.2 to 2.0) | 21.6 (17.8 to 25.7) | 11.5 (9.8 to 13.4) |
| among syndromes + family | 5.6 (3.1 to 8.6) | 60.1 (53.2 to 66.6) | 21.8 (18.7 to 25.1) |

| Top-10 change with family | difference |
|---|---|
| ranker | +46.9 (+40.7 to +52.7) |
| combined | +32.4 (+26.2 to +38.4) |
| among syndromes | +38.5 (+32.4 to +44.6) |

| referral | sensitivity |
|---|---|
| referral model alone (germline review suggested or higher) | 54.9 (49.5 to 60.3) |
| Chompret criteria | 51.9 (46.1 to 57.8) |
| any family rule (Chompret, Amsterdam II-style, NCCN-style) | 70.7 (65.6 to 75.5) |
| referral model or any family rule (the site's level) | 86.6 (83.0 to 90.0) |
