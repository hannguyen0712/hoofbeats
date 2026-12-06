# Case-report notes: cancer predisposition syndromes (dev half) (2026-12-06)

Sources: multicare, pmc-patients. 853 notes whose title names one syndrome (36 syndromes), 577 tumour notes that name no syndrome or predisposition gene. Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. 'By family' ranks syndrome families (cancer_sets.ALIASES, plus pediatric adrenocortical carcinoma, choroid plexus papilloma and glioma susceptibility 1 as Li-Fraumeni) by their best entry. '+ markers' adds tumour results read from the unmasked text outside germline sentences (mismatch repair deficiency, SDHB, SMARCB1/INI1 or SMARCA4 loss, DICER1 hotspot), each weighted by the germline fraction for that tumour type in hoofbeats/tumour_markers.tsv (cited; not tuned here), and ignored for tumour types without a row. Other tumour notes were selected for naming no predisposition gene, so notes reporting e.g. 'loss of MLH1' are under-represented and marker specificity is optimistic. Intervals: bootstrap over syndromes for syndrome notes.

## all: 853 syndrome notes, 577 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.8 (11.4 to 22.6) | 35.8 (27.8 to 44.2) | 23.3 (17.0 to 30.0) |
| combined | 25.4 (16.8 to 34.6) | 53.2 (43.4 to 62.5) | 34.7 (26.0 to 43.7) |
| among syndromes | 36.7 (26.5 to 47.3) | 67.6 (57.3 to 77.2) | 48.1 (38.4 to 58.0) |
| ranker + gene | 25.1 (19.3 to 31.4) | 47.7 (40.2 to 55.0) | 32.8 (26.4 to 39.7) |
| combined + gene | 41.6 (32.8 to 50.3) | 72.5 (65.0 to 78.9) | 52.5 (44.9 to 59.8) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 25.4 (16.8 to 34.6) | 53.2 (43.4 to 62.5) | 34.7 (26.0 to 43.7) |
| combined + markers | 25.9 (17.3 to 35.0) | 53.2 (43.4 to 62.5) | 35.1 (26.4 to 44.1) |
| among syndromes | 36.7 (26.5 to 47.3) | 67.6 (57.3 to 77.2) | 48.1 (38.4 to 58.0) |
| among syndromes + markers | 37.0 (27.0 to 47.5) | 68.2 (58.1 to 77.6) | 48.5 (38.7 to 58.2) |
| combined, by family | 25.7 (17.0 to 34.8) | 54.6 (45.0 to 63.7) | 35.4 (26.9 to 44.4) |
| combined + markers, by family | 26.1 (17.7 to 35.2) | 54.7 (45.4 to 63.7) | 35.8 (27.2 to 44.7) |
| among syndromes, by family | 37.0 (27.0 to 47.8) | 69.8 (59.6 to 79.0) | 49.1 (39.5 to 58.9) |
| among syndromes + markers, by family | 37.4 (27.3 to 48.1) | 70.5 (60.6 to 79.7) | 49.5 (40.0 to 59.1) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 69.9 (64.8 to 74.5) |
| flag specificity (other tumour notes) | 36.2 (32.1 to 40.4) |
| flag or tumour marker, sensitivity | 71.4 (66.1 to 76.1) |
| flag or tumour marker, specificity | 36.2 (32.1 to 40.4) |
| syndrome notes with a tumour marker read | 42 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 55.9 (46.4 to 64.9) |
| median findings read per note | 6 |

## multicare: 206 syndrome notes, 287 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 19.9 (10.9 to 30.6) | 36.9 (25.9 to 48.1) | 25.2 (15.8 to 35.8) |
| combined | 26.7 (12.1 to 42.3) | 49.0 (36.4 to 62.1) | 34.1 (20.3 to 48.5) |
| among syndromes | 33.5 (17.7 to 50.0) | 62.1 (48.1 to 75.5) | 44.0 (29.9 to 58.3) |
| ranker + gene | 30.1 (20.6 to 40.4) | 48.1 (38.3 to 57.8) | 36.2 (26.7 to 46.3) |
| combined + gene | 42.2 (28.2 to 56.2) | 67.0 (55.9 to 76.3) | 50.9 (38.8 to 63.0) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 26.7 (12.1 to 42.3) | 49.0 (36.4 to 62.1) | 34.1 (20.3 to 48.5) |
| combined + markers | 27.7 (13.3 to 43.1) | 49.0 (36.4 to 62.1) | 34.7 (21.1 to 48.9) |
| among syndromes | 33.5 (17.7 to 50.0) | 62.1 (48.1 to 75.5) | 44.0 (29.9 to 58.3) |
| among syndromes + markers | 34.5 (19.0 to 50.5) | 62.6 (48.9 to 75.8) | 44.7 (30.9 to 58.8) |
| combined, by family | 26.7 (12.1 to 42.3) | 50.5 (38.4 to 63.3) | 34.5 (20.6 to 48.8) |
| combined + markers, by family | 27.7 (13.3 to 43.1) | 50.5 (38.4 to 63.3) | 35.1 (21.5 to 49.2) |
| among syndromes, by family | 33.5 (17.7 to 50.0) | 63.6 (49.8 to 76.9) | 44.7 (30.6 to 59.1) |
| among syndromes + markers, by family | 34.5 (19.0 to 50.5) | 64.6 (51.1 to 77.3) | 45.4 (31.5 to 59.5) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 74.8 (69.2 to 80.3) |
| flag specificity (other tumour notes) | 37.6 (32.1 to 43.6) |
| flag or tumour marker, sensitivity | 76.2 (70.0 to 82.7) |
| flag or tumour marker, specificity | 37.6 (32.1 to 43.6) |
| syndrome notes with a tumour marker read | 16 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 51.5 (38.9 to 63.6) |
| median findings read per note | 5 |

## pmc-patients: 647 syndrome notes, 290 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 15.8 (10.8 to 21.0) | 35.4 (27.4 to 44.2) | 22.7 (16.7 to 29.0) |
| combined | 25.0 (17.5 to 32.8) | 54.6 (44.3 to 64.1) | 34.9 (27.1 to 42.9) |
| among syndromes | 37.7 (28.5 to 47.3) | 69.4 (59.1 to 79.0) | 49.3 (40.0 to 58.7) |
| ranker + gene | 23.5 (17.7 to 29.7) | 47.6 (39.4 to 55.3) | 31.8 (25.3 to 38.5) |
| combined + gene | 41.4 (33.4 to 49.2) | 74.2 (66.9 to 80.8) | 53.0 (46.0 to 59.7) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 25.0 (17.5 to 32.8) | 54.6 (44.3 to 64.1) | 34.9 (27.1 to 42.9) |
| combined + markers | 25.3 (17.8 to 33.2) | 54.6 (44.3 to 64.1) | 35.2 (27.3 to 43.2) |
| among syndromes | 37.7 (28.5 to 47.3) | 69.4 (59.1 to 79.0) | 49.3 (40.0 to 58.7) |
| among syndromes + markers | 37.9 (28.7 to 47.6) | 70.0 (59.9 to 79.4) | 49.7 (40.3 to 59.0) |
| combined, by family | 25.3 (18.1 to 32.9) | 56.0 (46.0 to 65.3) | 35.7 (27.9 to 43.6) |
| combined + markers, by family | 25.7 (18.3 to 33.4) | 56.1 (46.3 to 65.4) | 36.0 (28.2 to 43.9) |
| among syndromes, by family | 38.2 (29.0 to 47.7) | 71.7 (61.9 to 80.7) | 50.5 (41.4 to 59.6) |
| among syndromes + markers, by family | 38.3 (29.2 to 47.9) | 72.3 (62.6 to 81.3) | 50.8 (41.7 to 59.9) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 68.3 (62.7 to 73.7) |
| flag specificity (other tumour notes) | 34.8 (29.6 to 40.0) |
| flag or tumour marker, sensitivity | 69.9 (63.9 to 75.2) |
| flag or tumour marker, specificity | 34.8 (29.6 to 40.0) |
| syndrome notes with a tumour marker read | 26 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 57.3 (47.5 to 66.6) |
| median findings read per note | 6 |

## By syndrome (Top-10)

| syndrome | notes | combined | among syndromes | among syndromes, by family | + tumour markers, by family | notes with a marker | flagged | flagged or marker |
|---|---|---|---|---|---|---|---|---|
| Ataxia-telangiectasia | 23 | 30 | 83 | 83 | 83 | 0 | 26 | 26 |
| BAP1 | 10 | 30 | 30 | 30 | 30 | 0 | 50 | 50 |
| Beckwith-Wiedemann | 9 | 56 | 89 | 89 | 89 | 0 | 44 | 44 |
| Birt-Hogg-Dube | 29 | 45 | 76 | 76 | 76 | 1 | 69 | 72 |
| Bloom | 4 | 0 | 75 | 75 | 75 | 0 | 25 | 25 |
| CMMRD | 9 | 56 | 67 | 67 | 78 | 4 | 78 | 89 |
| Carney complex | 20 | 75 | 85 | 85 | 85 | 0 | 85 | 85 |
| Cowden | 35 | 71 | 83 | 86 | 86 | 0 | 89 | 89 |
| DICER1 | 31 | 19 | 32 | 42 | 42 | 0 | 61 | 61 |
| Dyskeratosis congenita | 12 | 75 | 100 | 100 | 100 | 0 | 33 | 33 |
| FAP | 40 | 20 | 28 | 32 | 32 | 1 | 72 | 72 |
| Familial melanoma | 12 | 58 | 58 | 58 | 58 | 0 | 83 | 83 |
| Fanconi anemia | 21 | 48 | 95 | 95 | 95 | 0 | 52 | 52 |
| Gorlin | 26 | 58 | 73 | 77 | 77 | 0 | 69 | 69 |
| HBOC | 45 | 44 | 44 | 44 | 44 | 0 | 76 | 76 |
| HDGC | 11 | 45 | 55 | 64 | 64 | 0 | 73 | 73 |
| HLRCC | 19 | 53 | 58 | 68 | 68 | 0 | 89 | 89 |
| Hereditary PGL/PCC | 24 | 50 | 54 | 54 | 62 | 4 | 75 | 75 |
| Heritable retinoblastoma | 8 | 62 | 75 | 75 | 75 | 0 | 88 | 88 |
| Juvenile polyposis | 13 | 85 | 92 | 92 | 92 | 0 | 85 | 85 |
| Li-Fraumeni | 28 | 50 | 61 | 71 | 71 | 0 | 89 | 89 |
| Lynch | 46 | 26 | 35 | 37 | 41 | 20 | 80 | 91 |
| MEN1 | 42 | 86 | 98 | 98 | 98 | 0 | 60 | 60 |
| MEN2 | 15 | 73 | 87 | 87 | 87 | 0 | 80 | 80 |
| Muir-Torre | 16 | 50 | 56 | 56 | 62 | 5 | 81 | 94 |
| NF1 | 52 | 81 | 88 | 90 | 90 | 1 | 62 | 62 |
| NF2 | 23 | 70 | 83 | 83 | 83 | 0 | 74 | 74 |
| Nijmegen breakage | 2 | 50 | 100 | 100 | 100 | 0 | 0 | 0 |
| Peutz-Jeghers | 36 | 92 | 94 | 94 | 94 | 0 | 89 | 89 |
| Rhabdoid predisposition | 46 | 7 | 15 | 17 | 17 | 6 | 59 | 67 |
| Rothmund-Thomson | 3 | 33 | 100 | 100 | 100 | 0 | 33 | 33 |
| Schwannomatosis | 9 | 44 | 78 | 78 | 78 | 0 | 33 | 33 |
| Tuberous sclerosis | 47 | 77 | 87 | 89 | 89 | 0 | 70 | 70 |
| VHL | 52 | 52 | 79 | 81 | 81 | 0 | 69 | 69 |
| Werner | 9 | 44 | 89 | 89 | 89 | 0 | 67 | 67 |
| Xeroderma pigmentosum | 26 | 58 | 73 | 73 | 73 | 0 | 77 | 77 |
