# Case-report notes: cancer predisposition syndromes (test half) (2026-12-06)

First run on the test half (reader and table version f7b69f6e8828).

Sources: multicare, pmc-patients. 897 notes whose title names one syndrome (36 syndromes), 609 tumour notes that name no syndrome or predisposition gene. Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. 'By family' ranks syndrome families (cancer_sets.ALIASES, plus pediatric adrenocortical carcinoma, choroid plexus papilloma and glioma susceptibility 1 as Li-Fraumeni) by their best entry. '+ markers' adds tumour results read from the unmasked text outside germline sentences (mismatch repair deficiency, SDHB, SMARCB1/INI1 or SMARCA4 loss, DICER1 hotspot), each weighted by the germline fraction for that tumour type in hoofbeats/tumour_markers.tsv (cited; not tuned here), and ignored for tumour types without a row. Other tumour notes were selected for naming no predisposition gene, so notes reporting e.g. 'loss of MLH1' are under-represented and marker specificity is optimistic. Intervals: bootstrap over syndromes for syndrome notes.

## all: 897 syndrome notes, 609 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 15.8 (9.8 to 22.1) | 35.6 (28.1 to 43.0) | 22.8 (16.5 to 29.3) |
| combined | 26.5 (16.8 to 36.7) | 47.9 (38.1 to 56.8) | 34.1 (24.5 to 43.7) |
| among syndromes | 35.3 (24.3 to 46.6) | 65.0 (55.1 to 73.5) | 45.3 (34.9 to 55.9) |
| ranker + gene | 23.5 (17.2 to 29.9) | 43.9 (36.3 to 51.4) | 30.7 (24.0 to 37.1) |
| combined + gene | 40.5 (31.8 to 48.9) | 68.3 (61.4 to 74.1) | 51.0 (43.5 to 58.1) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 26.5 (16.8 to 36.7) | 47.9 (38.1 to 56.8) | 34.1 (24.5 to 43.7) |
| combined + markers | 26.8 (17.2 to 36.8) | 48.5 (38.9 to 57.2) | 34.4 (24.9 to 43.9) |
| among syndromes | 35.3 (24.3 to 46.6) | 65.0 (55.1 to 73.5) | 45.3 (34.9 to 55.9) |
| among syndromes + markers | 36.0 (25.3 to 47.1) | 65.7 (56.5 to 73.9) | 45.9 (35.7 to 56.1) |
| combined, by family | 26.9 (17.3 to 36.9) | 50.8 (41.6 to 59.5) | 34.9 (25.5 to 44.4) |
| combined + markers, by family | 27.1 (17.6 to 37.0) | 51.5 (42.4 to 59.9) | 35.2 (26.0 to 44.7) |
| among syndromes, by family | 35.8 (25.0 to 46.8) | 69.0 (59.3 to 77.4) | 46.6 (36.3 to 56.7) |
| among syndromes + markers, by family | 36.5 (26.0 to 47.5) | 69.7 (60.5 to 77.8) | 47.1 (37.2 to 57.1) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 74.2 (69.8 to 78.4) |
| flag specificity (other tumour notes) | 40.6 (36.8 to 44.5) |
| flag or tumour marker, sensitivity | 75.1 (70.3 to 79.5) |
| flag or tumour marker, specificity | 40.4 (36.6 to 44.3) |
| syndrome notes with a tumour marker read | 46 |
| other tumour notes with a tumour marker read | 1 |
| causal gene family among suggested genes | 51.5 (42.2 to 59.6) |
| median findings read per note | 6 |

## multicare: 221 syndrome notes, 299 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 13.6 (7.1 to 21.6) | 34.4 (26.3 to 43.5) | 20.7 (14.4 to 28.5) |
| combined | 30.8 (15.6 to 46.4) | 50.2 (36.5 to 62.4) | 37.9 (23.2 to 51.9) |
| among syndromes | 36.7 (19.9 to 53.0) | 62.9 (49.5 to 73.7) | 46.8 (31.5 to 61.2) |
| ranker + gene | 19.9 (13.5 to 27.6) | 43.4 (33.8 to 55.1) | 27.7 (20.5 to 36.3) |
| combined + gene | 43.4 (30.1 to 56.3) | 69.2 (60.9 to 75.5) | 52.9 (42.2 to 62.8) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 30.8 (15.6 to 46.4) | 50.2 (36.5 to 62.4) | 37.9 (23.2 to 51.9) |
| combined + markers | 30.8 (15.6 to 46.4) | 50.7 (37.0 to 62.6) | 38.0 (23.4 to 52.0) |
| among syndromes | 36.7 (19.9 to 53.0) | 62.9 (49.5 to 73.7) | 46.8 (31.5 to 61.2) |
| among syndromes + markers | 37.6 (21.1 to 53.5) | 63.8 (51.1 to 74.0) | 47.6 (32.5 to 61.8) |
| combined, by family | 31.7 (16.5 to 47.4) | 52.0 (39.1 to 63.6) | 38.9 (24.5 to 53.1) |
| combined + markers, by family | 31.7 (16.5 to 47.4) | 52.5 (39.5 to 63.8) | 39.1 (24.8 to 53.2) |
| among syndromes, by family | 37.6 (21.1 to 53.7) | 67.9 (54.9 to 78.4) | 48.0 (32.9 to 62.2) |
| among syndromes + markers, by family | 38.5 (22.2 to 54.5) | 68.3 (55.8 to 78.5) | 48.8 (34.2 to 62.8) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 75.1 (69.6 to 80.8) |
| flag specificity (other tumour notes) | 43.1 (37.1 to 48.8) |
| flag or tumour marker, sensitivity | 77.4 (71.4 to 83.7) |
| flag or tumour marker, specificity | 43.1 (37.1 to 48.8) |
| syndrome notes with a tumour marker read | 11 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 54.8 (41.7 to 65.7) |
| median findings read per note | 5 |

## pmc-patients: 676 syndrome notes, 310 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.6 (10.1 to 23.3) | 35.9 (27.9 to 43.7) | 23.5 (16.9 to 30.3) |
| combined | 25.1 (16.6 to 34.4) | 47.2 (37.9 to 55.9) | 32.8 (24.3 to 41.7) |
| among syndromes | 34.9 (24.7 to 45.3) | 65.7 (56.1 to 74.4) | 44.8 (34.9 to 54.4) |
| ranker + gene | 24.7 (17.8 to 31.8) | 44.1 (36.0 to 51.6) | 31.6 (24.5 to 38.6) |
| combined + gene | 39.5 (31.3 to 48.0) | 68.0 (61.1 to 74.3) | 50.4 (43.0 to 57.7) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 25.1 (16.6 to 34.4) | 47.2 (37.9 to 55.9) | 32.8 (24.3 to 41.7) |
| combined + markers | 25.4 (17.2 to 34.6) | 47.8 (38.7 to 56.3) | 33.2 (24.7 to 41.9) |
| among syndromes | 34.9 (24.7 to 45.3) | 65.7 (56.1 to 74.4) | 44.8 (34.9 to 54.4) |
| among syndromes + markers | 35.5 (25.6 to 45.6) | 66.3 (57.2 to 74.8) | 45.3 (35.6 to 54.8) |
| combined, by family | 25.3 (16.9 to 34.5) | 50.4 (41.5 to 59.0) | 33.5 (25.1 to 42.3) |
| combined + markers, by family | 25.6 (17.3 to 34.7) | 51.2 (42.3 to 59.5) | 33.9 (25.5 to 42.6) |
| among syndromes, by family | 35.2 (25.3 to 45.5) | 69.4 (59.9 to 78.0) | 46.1 (36.6 to 55.5) |
| among syndromes + markers, by family | 35.8 (26.2 to 45.9) | 70.1 (61.1 to 78.5) | 46.6 (37.2 to 55.8) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 74.0 (68.8 to 78.3) |
| flag specificity (other tumour notes) | 38.1 (32.9 to 43.5) |
| flag or tumour marker, sensitivity | 74.4 (69.0 to 78.9) |
| flag or tumour marker, specificity | 37.7 (32.6 to 42.9) |
| syndrome notes with a tumour marker read | 35 |
| other tumour notes with a tumour marker read | 1 |
| causal gene family among suggested genes | 50.4 (41.6 to 58.8) |
| median findings read per note | 6 |

## By syndrome (Top-10)

| syndrome | notes | combined | among syndromes | among syndromes, by family | + tumour markers, by family | notes with a marker | flagged | flagged or marker |
|---|---|---|---|---|---|---|---|---|
| Ataxia-telangiectasia | 25 | 20 | 76 | 80 | 80 | 0 | 28 | 28 |
| BAP1 | 10 | 30 | 50 | 50 | 50 | 0 | 80 | 80 |
| Beckwith-Wiedemann | 10 | 50 | 90 | 90 | 90 | 0 | 60 | 60 |
| Birt-Hogg-Dube | 29 | 66 | 76 | 83 | 83 | 0 | 72 | 72 |
| Bloom | 6 | 83 | 100 | 100 | 100 | 0 | 67 | 67 |
| CMMRD | 8 | 38 | 50 | 62 | 62 | 5 | 88 | 100 |
| Carney complex | 20 | 60 | 65 | 65 | 65 | 0 | 90 | 90 |
| Cowden | 36 | 56 | 75 | 75 | 75 | 0 | 67 | 67 |
| DICER1 | 33 | 15 | 33 | 42 | 45 | 2 | 88 | 88 |
| Dyskeratosis congenita | 20 | 45 | 80 | 90 | 90 | 0 | 65 | 65 |
| FAP | 40 | 35 | 45 | 45 | 45 | 0 | 75 | 75 |
| Familial melanoma | 13 | 31 | 38 | 38 | 38 | 0 | 69 | 69 |
| Fanconi anemia | 21 | 43 | 81 | 86 | 86 | 0 | 57 | 57 |
| Gorlin | 44 | 39 | 75 | 80 | 80 | 0 | 70 | 70 |
| HBOC | 31 | 32 | 39 | 39 | 39 | 1 | 81 | 81 |
| HDGC | 3 | 33 | 33 | 33 | 33 | 0 | 100 | 100 |
| HLRCC | 22 | 36 | 41 | 45 | 45 | 0 | 95 | 95 |
| Hereditary PGL/PCC | 22 | 50 | 59 | 59 | 59 | 2 | 82 | 82 |
| Heritable retinoblastoma | 6 | 83 | 83 | 100 | 100 | 0 | 100 | 100 |
| Juvenile polyposis | 13 | 38 | 92 | 92 | 92 | 0 | 46 | 46 |
| Li-Fraumeni | 32 | 22 | 34 | 66 | 66 | 0 | 91 | 91 |
| Lynch | 51 | 27 | 35 | 37 | 41 | 28 | 78 | 90 |
| MEN1 | 39 | 77 | 87 | 87 | 87 | 0 | 77 | 77 |
| MEN2 | 23 | 74 | 91 | 91 | 91 | 0 | 87 | 87 |
| Muir-Torre | 10 | 30 | 50 | 60 | 70 | 4 | 90 | 100 |
| NF1 | 66 | 76 | 83 | 86 | 86 | 0 | 67 | 67 |
| NF2 | 17 | 59 | 71 | 71 | 71 | 0 | 82 | 82 |
| Nijmegen breakage | 8 | 25 | 100 | 100 | 100 | 0 | 38 | 38 |
| Peutz-Jeghers | 39 | 79 | 90 | 90 | 90 | 0 | 85 | 85 |
| Rhabdoid predisposition | 39 | 3 | 10 | 10 | 15 | 4 | 79 | 79 |
| Rothmund-Thomson | 6 | 33 | 50 | 67 | 67 | 0 | 17 | 17 |
| Schwannomatosis | 12 | 58 | 75 | 75 | 75 | 0 | 92 | 92 |
| Tuberous sclerosis | 57 | 84 | 93 | 96 | 96 | 0 | 81 | 81 |
| VHL | 40 | 42 | 65 | 70 | 70 | 0 | 75 | 75 |
| Werner | 12 | 67 | 100 | 100 | 100 | 0 | 50 | 50 |
| Xeroderma pigmentosum | 34 | 38 | 59 | 68 | 68 | 0 | 62 | 62 |
