# Case-report notes: cancer predisposition syndromes (dev half) (2026-12-08)

Sources: multicare, pmc-patients. 775 notes whose title names one syndrome (36 syndromes), 577 tumour notes that name no syndrome or predisposition gene. Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. 'By family' ranks syndrome families (cancer_sets.ALIASES, plus pediatric adrenocortical carcinoma, choroid plexus papilloma and glioma susceptibility 1 as Li-Fraumeni) by their best entry. '+ markers' adds tumour results read from the unmasked text outside germline sentences (mismatch repair deficiency, SDHB, SMARCB1/INI1 or SMARCA4 loss, DICER1 hotspot), each weighted by the germline fraction for that tumour type in hoofbeats/tumour_markers.tsv (cited; not tuned here), and ignored for tumour types without a row. Other tumour notes were selected for naming no predisposition gene, so notes reporting e.g. 'loss of MLH1' are under-represented and marker specificity is optimistic. Intervals: bootstrap over syndromes for syndrome notes. 202 syndrome notes whose title no longer names the syndrome under cancer_sets.title_label are left out.

## all: 775 syndrome notes, 577 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 20.4 (14.6 to 26.5) | 40.9 (33.2 to 48.5) | 27.5 (21.1 to 34.2) |
| combined | 30.8 (21.8 to 40.1) | 62.8 (54.6 to 70.4) | 41.3 (32.6 to 49.8) |
| among syndromes | 43.4 (33.2 to 53.5) | 76.9 (69.0 to 83.9) | 55.5 (46.4 to 64.5) |
| ranker + gene | 29.2 (23.1 to 35.5) | 52.4 (46.8 to 58.2) | 37.3 (31.4 to 43.6) |
| combined + gene | 47.0 (38.3 to 55.7) | 78.5 (73.8 to 82.9) | 58.4 (51.5 to 65.2) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 30.8 (21.8 to 40.1) | 62.8 (54.6 to 70.4) | 41.3 (32.6 to 49.8) |
| combined + markers | 31.0 (22.0 to 40.2) | 62.8 (54.6 to 70.4) | 41.5 (32.9 to 50.0) |
| among syndromes | 43.4 (33.2 to 53.5) | 76.9 (69.0 to 83.9) | 55.5 (46.4 to 64.5) |
| among syndromes + markers | 43.5 (33.3 to 53.7) | 77.2 (69.4 to 84.2) | 55.7 (46.7 to 64.6) |
| combined, by family | 31.1 (22.2 to 40.3) | 64.3 (56.3 to 71.4) | 42.0 (33.6 to 50.3) |
| combined + markers, by family | 31.2 (22.3 to 40.4) | 64.3 (56.3 to 71.4) | 42.2 (34.0 to 50.5) |
| among syndromes, by family | 43.7 (33.8 to 53.7) | 79.0 (71.6 to 85.5) | 56.6 (47.6 to 65.2) |
| among syndromes + markers, by family | 43.9 (33.9 to 53.9) | 79.1 (71.7 to 85.6) | 56.8 (48.0 to 65.4) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 70.5 (64.8 to 75.4) |
| flag specificity (other tumour notes) | 36.9 (32.8 to 41.1) |
| flag or tumour marker, sensitivity | 71.6 (65.4 to 76.9) |
| flag or tumour marker, specificity | 36.9 (32.8 to 41.1) |
| syndrome notes with a tumour marker read | 32 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 65.2 (58.0 to 72.1) |
| median findings read per note | 6 |

## multicare: 182 syndrome notes, 287 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 23.6 (13.5 to 34.5) | 42.9 (31.5 to 53.7) | 29.7 (19.7 to 40.2) |
| combined | 31.3 (14.9 to 47.1) | 57.1 (45.5 to 68.3) | 39.3 (24.5 to 53.6) |
| among syndromes | 40.1 (23.1 to 55.6) | 70.9 (58.6 to 81.9) | 50.7 (36.2 to 64.2) |
| ranker + gene | 35.2 (26.1 to 45.2) | 54.4 (46.7 to 62.9) | 41.7 (33.5 to 51.0) |
| combined + gene | 45.6 (30.2 to 59.5) | 72.5 (64.8 to 79.6) | 55.2 (43.1 to 66.5) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 31.3 (14.9 to 47.1) | 57.1 (45.5 to 68.3) | 39.3 (24.5 to 53.6) |
| combined + markers | 31.9 (15.4 to 47.7) | 57.1 (45.5 to 68.3) | 40.1 (25.4 to 54.1) |
| among syndromes | 40.1 (23.1 to 55.6) | 70.9 (58.6 to 81.9) | 50.7 (36.2 to 64.2) |
| among syndromes + markers | 40.7 (23.7 to 56.2) | 70.9 (58.6 to 81.9) | 51.3 (37.1 to 64.6) |
| combined, by family | 31.3 (14.9 to 47.1) | 58.2 (47.0 to 69.1) | 39.7 (25.0 to 53.9) |
| combined + markers, by family | 31.9 (15.4 to 47.7) | 58.2 (47.0 to 69.1) | 40.5 (25.9 to 54.5) |
| among syndromes, by family | 40.1 (23.1 to 55.6) | 73.1 (61.5 to 83.3) | 51.4 (36.9 to 65.0) |
| among syndromes + markers, by family | 40.7 (23.7 to 56.2) | 73.1 (61.5 to 83.3) | 52.0 (37.8 to 65.3) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 74.2 (68.1 to 80.0) |
| flag specificity (other tumour notes) | 38.3 (32.8 to 44.3) |
| flag or tumour marker, sensitivity | 75.8 (68.7 to 83.0) |
| flag or tumour marker, specificity | 38.3 (32.8 to 44.3) |
| syndrome notes with a tumour marker read | 14 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 58.8 (47.4 to 69.2) |
| median findings read per note | 5 |

## pmc-patients: 593 syndrome notes, 290 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 19.4 (13.8 to 25.2) | 40.3 (32.9 to 48.2) | 26.8 (20.7 to 33.3) |
| combined | 30.7 (23.2 to 38.5) | 64.6 (56.7 to 71.7) | 41.9 (34.6 to 49.2) |
| among syndromes | 44.4 (35.0 to 53.6) | 78.8 (72.0 to 85.0) | 56.9 (48.7 to 65.2) |
| ranker + gene | 27.3 (21.2 to 33.7) | 51.8 (45.4 to 58.1) | 36.0 (29.8 to 42.5) |
| combined + gene | 47.4 (39.4 to 55.3) | 80.3 (75.5 to 84.6) | 59.3 (53.2 to 65.4) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 30.7 (23.2 to 38.5) | 64.6 (56.7 to 71.7) | 41.9 (34.6 to 49.2) |
| combined + markers | 30.7 (23.2 to 38.5) | 64.6 (56.7 to 71.7) | 41.9 (34.6 to 49.2) |
| among syndromes | 44.4 (35.0 to 53.6) | 78.8 (72.0 to 85.0) | 56.9 (48.7 to 65.2) |
| among syndromes + markers | 44.4 (35.0 to 53.6) | 79.1 (72.5 to 85.2) | 57.0 (48.9 to 65.2) |
| combined, by family | 31.0 (23.5 to 38.8) | 66.1 (58.7 to 72.8) | 42.7 (35.6 to 49.7) |
| combined + markers, by family | 31.0 (23.5 to 38.8) | 66.1 (58.7 to 72.8) | 42.8 (35.7 to 49.7) |
| among syndromes, by family | 44.9 (35.7 to 53.7) | 80.8 (74.5 to 86.5) | 58.1 (50.0 to 65.8) |
| among syndromes + markers, by family | 44.9 (35.7 to 53.7) | 80.9 (74.6 to 86.7) | 58.3 (50.2 to 65.9) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 69.3 (63.0 to 75.0) |
| flag specificity (other tumour notes) | 35.5 (30.0 to 40.7) |
| flag or tumour marker, sensitivity | 70.3 (63.7 to 76.1) |
| flag or tumour marker, specificity | 35.5 (30.0 to 40.7) |
| syndrome notes with a tumour marker read | 18 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 67.1 (60.2 to 73.7) |
| median findings read per note | 6 |

## By syndrome (Top-10)

| syndrome | notes | combined | among syndromes | among syndromes, by family | + tumour markers, by family | notes with a marker | flagged | flagged or marker |
|---|---|---|---|---|---|---|---|---|
| Ataxia-telangiectasia | 23 | 30 | 83 | 83 | 83 | 0 | 26 | 26 |
| BAP1 | 7 | 43 | 43 | 43 | 43 | 0 | 57 | 57 |
| Beckwith-Wiedemann | 9 | 56 | 89 | 89 | 89 | 0 | 44 | 44 |
| Birt-Hogg-Dube | 29 | 48 | 76 | 76 | 76 | 1 | 69 | 72 |
| Bloom | 4 | 0 | 75 | 75 | 75 | 0 | 25 | 25 |
| CMMRD | 9 | 67 | 67 | 78 | 78 | 4 | 78 | 89 |
| Carney complex | 20 | 75 | 85 | 85 | 85 | 0 | 85 | 85 |
| Cowden | 35 | 74 | 86 | 89 | 89 | 0 | 89 | 89 |
| DICER1 | 23 | 87 | 91 | 91 | 91 | 0 | 48 | 48 |
| Dyskeratosis congenita | 12 | 75 | 100 | 100 | 100 | 0 | 33 | 33 |
| FAP | 40 | 35 | 50 | 55 | 55 | 1 | 75 | 75 |
| Familial melanoma | 6 | 83 | 83 | 83 | 83 | 0 | 100 | 100 |
| Fanconi anemia | 21 | 48 | 95 | 95 | 95 | 0 | 52 | 52 |
| Gorlin | 26 | 73 | 81 | 81 | 81 | 0 | 77 | 77 |
| HBOC | 43 | 47 | 47 | 47 | 47 | 0 | 74 | 74 |
| HDGC | 11 | 45 | 55 | 64 | 64 | 0 | 73 | 73 |
| HLRCC | 16 | 69 | 69 | 75 | 75 | 0 | 94 | 94 |
| Hereditary PGL/PCC | 11 | 73 | 73 | 73 | 73 | 0 | 73 | 73 |
| Heritable retinoblastoma | 8 | 62 | 75 | 75 | 75 | 0 | 88 | 88 |
| Juvenile polyposis | 13 | 85 | 92 | 92 | 92 | 0 | 85 | 85 |
| Li-Fraumeni | 28 | 50 | 61 | 71 | 71 | 0 | 89 | 89 |
| Lynch | 46 | 35 | 43 | 52 | 52 | 20 | 80 | 91 |
| MEN1 | 42 | 88 | 98 | 98 | 98 | 0 | 60 | 60 |
| MEN2 | 15 | 87 | 93 | 93 | 93 | 0 | 80 | 80 |
| Muir-Torre | 16 | 56 | 62 | 62 | 69 | 5 | 81 | 94 |
| NF1 | 51 | 86 | 96 | 98 | 98 | 1 | 65 | 65 |
| NF2 | 22 | 68 | 82 | 82 | 82 | 0 | 73 | 73 |
| Nijmegen breakage | 2 | 50 | 100 | 100 | 100 | 0 | 0 | 0 |
| Peutz-Jeghers | 36 | 92 | 94 | 94 | 94 | 0 | 89 | 89 |
| Rhabdoid predisposition | 6 | 17 | 17 | 17 | 17 | 0 | 50 | 50 |
| Rothmund-Thomson | 3 | 33 | 100 | 100 | 100 | 0 | 33 | 33 |
| Schwannomatosis | 9 | 44 | 78 | 78 | 78 | 0 | 33 | 33 |
| Tuberous sclerosis | 47 | 79 | 89 | 91 | 91 | 0 | 68 | 68 |
| VHL | 51 | 57 | 78 | 80 | 80 | 0 | 69 | 69 |
| Werner | 9 | 44 | 89 | 89 | 89 | 0 | 67 | 67 |
| Xeroderma pigmentosum | 26 | 62 | 77 | 77 | 77 | 0 | 77 | 77 |
