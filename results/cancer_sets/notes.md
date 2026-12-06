# Case-report notes: cancer predisposition syndromes (2026-12-05)

Sources: multicare, pmc-patients. 1750 notes whose title names one syndrome (36 syndromes), 1186 tumour notes that name no syndrome or predisposition gene. Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. 'By family' ranks syndrome families (cancer_sets.ALIASES, plus pediatric adrenocortical carcinoma, choroid plexus papilloma and glioma susceptibility 1 as Li-Fraumeni) by their best entry. '+ markers' adds tumour results read from the unmasked text outside germline sentences (mismatch repair deficiency, SDHB, SMARCB1/INI1 or SMARCA4 loss, DICER1 hotspot), each weighted by a fixed published germline fraction, not tuned here. Other tumour notes were selected for naming no predisposition gene, so notes reporting e.g. 'loss of MLH1' are under-represented and marker specificity is optimistic. Intervals: bootstrap over syndromes for syndrome notes.

## all: 1750 syndrome notes, 1186 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.3 (10.9 to 22.1) | 35.7 (28.1 to 43.4) | 23.0 (17.0 to 29.4) |
| combined | 26.0 (17.0 to 35.6) | 50.5 (41.2 to 59.2) | 34.4 (25.3 to 43.7) |
| among syndromes | 36.0 (25.6 to 46.8) | 66.3 (56.4 to 75.2) | 46.7 (36.7 to 56.7) |
| ranker + gene | 24.3 (18.5 to 30.4) | 45.8 (38.5 to 52.7) | 31.7 (25.6 to 38.0) |
| combined + gene | 41.0 (32.4 to 49.3) | 70.3 (63.5 to 75.8) | 51.8 (44.3 to 58.7) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 26.0 (17.0 to 35.6) | 50.5 (41.2 to 59.2) | 34.4 (25.3 to 43.7) |
| combined + markers | 26.3 (17.5 to 36.0) | 51.1 (42.3 to 59.5) | 34.8 (25.9 to 43.9) |
| among syndromes | 36.0 (25.6 to 46.8) | 66.3 (56.4 to 75.2) | 46.7 (36.7 to 56.7) |
| among syndromes + markers | 36.6 (26.5 to 47.1) | 67.1 (57.9 to 75.6) | 47.3 (37.8 to 57.1) |
| combined, by family | 26.3 (17.5 to 35.7) | 52.7 (43.6 to 61.3) | 35.1 (26.3 to 44.1) |
| combined + markers, by family | 26.6 (17.9 to 36.0) | 53.5 (44.9 to 61.6) | 35.6 (26.9 to 44.5) |
| among syndromes, by family | 36.4 (26.1 to 47.0) | 69.4 (59.8 to 78.0) | 47.8 (38.1 to 57.5) |
| among syndromes + markers, by family | 37.0 (26.9 to 47.3) | 70.2 (61.1 to 78.4) | 48.5 (39.1 to 57.9) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 72.1 (67.9 to 75.9) |
| flag specificity (other tumour notes) | 38.4 (35.7 to 41.2) |
| flag or tumour marker, sensitivity | 74.3 (69.6 to 78.7) |
| flag or tumour marker, specificity | 38.4 (35.7 to 41.1) |
| syndrome notes with a tumour marker read | 134 |
| other tumour notes with a tumour marker read | 1 |
| causal gene family among suggested genes | 53.7 (44.6 to 61.7) |
| median findings read per note | 6 |

## multicare: 427 syndrome notes, 586 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.6 (9.7 to 24.8) | 35.6 (26.4 to 44.6) | 22.9 (15.2 to 31.2) |
| combined | 28.8 (13.6 to 43.4) | 49.6 (36.9 to 61.0) | 36.1 (21.7 to 49.4) |
| among syndromes | 35.1 (18.5 to 50.5) | 62.5 (49.1 to 73.8) | 45.5 (30.4 to 59.2) |
| ranker + gene | 24.8 (18.1 to 31.9) | 45.7 (36.4 to 54.3) | 31.8 (24.5 to 39.2) |
| combined + gene | 42.9 (28.9 to 54.9) | 68.1 (59.0 to 74.7) | 51.9 (40.4 to 61.7) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 28.8 (13.6 to 43.4) | 49.6 (36.9 to 61.0) | 36.1 (21.7 to 49.4) |
| combined + markers | 29.3 (14.4 to 43.6) | 50.1 (37.7 to 61.2) | 36.5 (22.6 to 49.7) |
| among syndromes | 35.1 (18.5 to 50.5) | 62.5 (49.1 to 73.8) | 45.5 (30.4 to 59.2) |
| among syndromes + markers | 36.1 (20.0 to 51.2) | 63.7 (51.0 to 74.3) | 46.3 (31.7 to 59.6) |
| combined, by family | 29.3 (14.4 to 43.8) | 51.3 (38.9 to 62.1) | 36.8 (22.7 to 50.0) |
| combined + markers, by family | 29.7 (15.0 to 44.1) | 52.0 (40.0 to 62.5) | 37.3 (23.6 to 50.4) |
| among syndromes, by family | 35.6 (19.2 to 50.9) | 65.8 (52.2 to 77.0) | 46.4 (31.3 to 60.0) |
| among syndromes + markers, by family | 36.5 (20.7 to 51.7) | 66.7 (54.1 to 77.3) | 47.3 (33.0 to 60.4) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 74.9 (70.3 to 79.5) |
| flag specificity (other tumour notes) | 40.4 (36.5 to 44.5) |
| flag or tumour marker, sensitivity | 77.8 (72.1 to 83.6) |
| flag or tumour marker, specificity | 40.4 (36.5 to 44.5) |
| syndrome notes with a tumour marker read | 37 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 53.2 (41.1 to 63.5) |
| median findings read per note | 5 |

## pmc-patients: 1323 syndrome notes, 600 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.2 (10.8 to 21.9) | 35.7 (27.9 to 43.6) | 23.1 (17.1 to 29.5) |
| combined | 25.1 (17.4 to 33.3) | 50.8 (41.5 to 59.2) | 33.9 (25.9 to 41.7) |
| among syndromes | 36.3 (26.7 to 45.9) | 67.5 (57.9 to 76.4) | 47.0 (37.6 to 56.1) |
| ranker + gene | 24.1 (18.1 to 30.2) | 45.8 (38.2 to 52.7) | 31.7 (25.3 to 37.8) |
| combined + gene | 40.4 (32.7 to 48.2) | 71.1 (64.6 to 76.8) | 51.7 (44.9 to 58.3) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 25.1 (17.4 to 33.3) | 50.8 (41.5 to 59.2) | 33.9 (25.9 to 41.7) |
| combined + markers | 25.4 (17.9 to 33.5) | 51.5 (42.8 to 59.6) | 34.3 (26.4 to 42.1) |
| among syndromes | 36.3 (26.7 to 45.9) | 67.5 (57.9 to 76.4) | 47.0 (37.6 to 56.1) |
| among syndromes + markers | 36.7 (27.3 to 46.1) | 68.3 (59.2 to 76.7) | 47.6 (38.5 to 56.5) |
| combined, by family | 25.3 (17.9 to 33.5) | 53.1 (44.1 to 61.6) | 34.6 (26.9 to 42.4) |
| combined + markers, by family | 25.6 (18.2 to 33.6) | 54.0 (45.6 to 61.9) | 35.0 (27.4 to 42.8) |
| among syndromes, by family | 36.7 (27.4 to 46.2) | 70.5 (61.2 to 79.2) | 48.3 (39.0 to 57.2) |
| among syndromes + markers, by family | 37.1 (28.3 to 46.4) | 71.3 (62.5 to 79.5) | 48.8 (40.0 to 57.4) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 71.2 (66.3 to 75.3) |
| flag specificity (other tumour notes) | 36.5 (32.8 to 40.2) |
| flag or tumour marker, sensitivity | 73.2 (68.0 to 77.8) |
| flag or tumour marker, specificity | 36.3 (32.5 to 40.0) |
| syndrome notes with a tumour marker read | 97 |
| other tumour notes with a tumour marker read | 1 |
| causal gene family among suggested genes | 53.8 (44.8 to 61.9) |
| median findings read per note | 6 |

## By syndrome (Top-10)

| syndrome | notes | combined | among syndromes | among syndromes, by family | + tumour markers, by family | notes with a marker | flagged | flagged or marker |
|---|---|---|---|---|---|---|---|---|
| Ataxia-telangiectasia | 48 | 25 | 79 | 81 | 81 | 0 | 27 | 27 |
| BAP1 | 20 | 30 | 40 | 40 | 40 | 0 | 65 | 65 |
| Beckwith-Wiedemann | 19 | 53 | 89 | 89 | 89 | 0 | 53 | 53 |
| Birt-Hogg-Dube | 58 | 55 | 76 | 79 | 79 | 1 | 71 | 72 |
| Bloom | 10 | 50 | 90 | 90 | 90 | 0 | 50 | 50 |
| CMMRD | 17 | 47 | 59 | 65 | 65 | 9 | 82 | 94 |
| Carney complex | 40 | 68 | 75 | 75 | 75 | 0 | 88 | 88 |
| Cowden | 71 | 63 | 79 | 80 | 80 | 0 | 77 | 77 |
| DICER1 | 64 | 17 | 33 | 42 | 44 | 7 | 75 | 77 |
| Dyskeratosis congenita | 32 | 56 | 88 | 94 | 94 | 0 | 53 | 53 |
| FAP | 80 | 28 | 36 | 39 | 39 | 1 | 74 | 74 |
| Familial melanoma | 25 | 44 | 48 | 48 | 48 | 0 | 76 | 76 |
| Fanconi anemia | 42 | 45 | 88 | 90 | 90 | 0 | 55 | 55 |
| Gorlin | 70 | 46 | 74 | 79 | 79 | 0 | 70 | 70 |
| HBOC | 76 | 39 | 42 | 42 | 42 | 1 | 78 | 78 |
| HDGC | 14 | 43 | 50 | 57 | 57 | 0 | 79 | 79 |
| HLRCC | 41 | 44 | 49 | 56 | 56 | 0 | 93 | 93 |
| Hereditary PGL/PCC | 46 | 50 | 57 | 57 | 61 | 6 | 78 | 78 |
| Heritable retinoblastoma | 14 | 71 | 79 | 86 | 86 | 0 | 93 | 93 |
| Juvenile polyposis | 26 | 62 | 92 | 92 | 92 | 0 | 65 | 65 |
| Li-Fraumeni | 60 | 35 | 47 | 68 | 68 | 0 | 90 | 90 |
| Lynch | 97 | 27 | 35 | 37 | 41 | 48 | 79 | 91 |
| MEN1 | 81 | 81 | 93 | 93 | 93 | 0 | 68 | 68 |
| MEN2 | 38 | 74 | 89 | 89 | 89 | 0 | 84 | 84 |
| Muir-Torre | 26 | 42 | 54 | 58 | 65 | 9 | 85 | 96 |
| NF1 | 118 | 78 | 86 | 88 | 88 | 1 | 64 | 64 |
| NF2 | 40 | 65 | 78 | 78 | 78 | 0 | 78 | 78 |
| Nijmegen breakage | 10 | 30 | 100 | 100 | 100 | 0 | 30 | 30 |
| Peutz-Jeghers | 75 | 85 | 92 | 92 | 92 | 0 | 87 | 87 |
| Rhabdoid predisposition | 85 | 5 | 13 | 14 | 20 | 50 | 68 | 92 |
| Rothmund-Thomson | 9 | 33 | 67 | 78 | 78 | 0 | 22 | 22 |
| Schwannomatosis | 21 | 52 | 76 | 76 | 76 | 1 | 67 | 67 |
| Tuberous sclerosis | 104 | 81 | 90 | 93 | 93 | 0 | 76 | 76 |
| VHL | 92 | 48 | 73 | 76 | 76 | 0 | 72 | 72 |
| Werner | 21 | 57 | 95 | 95 | 95 | 0 | 57 | 57 |
| Xeroderma pigmentosum | 60 | 47 | 65 | 70 | 70 | 0 | 68 | 68 |
