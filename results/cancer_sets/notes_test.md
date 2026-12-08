# Case-report notes: cancer predisposition syndromes (test half) (2026-12-08)

**Re-test:** the reader or tumour-marker table changed since the first test-half run (2026-12-06 00:09, version f7b69f6e8828; now d64762cd38d3). Report this as a re-test, not a held-out result.

Sources: multicare, pmc-patients. 804 notes whose title names one syndrome (36 syndromes), 609 tumour notes that name no syndrome or predisposition gene. Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. 'By family' ranks syndrome families (cancer_sets.ALIASES, plus pediatric adrenocortical carcinoma, choroid plexus papilloma and glioma susceptibility 1 as Li-Fraumeni) by their best entry. '+ markers' adds tumour results read from the unmasked text outside germline sentences (mismatch repair deficiency, SDHB, SMARCB1/INI1 or SMARCA4 loss, DICER1 hotspot), each weighted by the germline fraction for that tumour type in hoofbeats/tumour_markers.tsv (cited; not tuned here), and ignored for tumour types without a row. Other tumour notes were selected for naming no predisposition gene, so notes reporting e.g. 'loss of MLH1' are under-represented and marker specificity is optimistic. Intervals: bootstrap over syndromes for syndrome notes. 202 syndrome notes whose title no longer names the syndrome under cancer_sets.title_label are left out.

## all: 804 syndrome notes, 609 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 19.5 (12.7 to 26.6) | 40.9 (33.5 to 48.1) | 27.2 (20.4 to 34.0) |
| combined | 31.5 (21.6 to 41.4) | 56.1 (47.7 to 63.3) | 40.2 (31.0 to 49.0) |
| among syndromes | 41.5 (31.0 to 51.8) | 72.9 (65.8 to 79.0) | 52.2 (43.1 to 61.0) |
| ranker + gene | 26.7 (19.9 to 33.8) | 49.1 (41.4 to 56.3) | 34.8 (28.1 to 41.8) |
| combined + gene | 45.1 (36.6 to 53.5) | 74.0 (68.3 to 78.9) | 56.5 (49.7 to 62.8) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 31.5 (21.6 to 41.4) | 56.1 (47.7 to 63.3) | 40.2 (31.0 to 49.0) |
| combined + markers | 31.7 (21.9 to 41.6) | 56.3 (48.2 to 63.6) | 40.5 (31.4 to 49.2) |
| among syndromes | 41.5 (31.0 to 51.8) | 72.9 (65.8 to 79.0) | 52.2 (43.1 to 61.0) |
| among syndromes + markers | 41.8 (31.3 to 52.1) | 73.4 (66.6 to 79.2) | 52.5 (43.4 to 61.3) |
| combined, by family | 31.8 (22.2 to 41.5) | 59.2 (51.9 to 66.0) | 41.1 (32.3 to 49.6) |
| combined + markers, by family | 32.1 (22.4 to 41.9) | 59.8 (52.8 to 66.3) | 41.4 (32.8 to 49.8) |
| among syndromes, by family | 42.0 (31.5 to 52.3) | 78.1 (72.2 to 83.5) | 53.4 (44.6 to 61.9) |
| among syndromes + markers, by family | 42.3 (31.8 to 52.5) | 78.6 (73.0 to 83.6) | 53.8 (45.3 to 62.3) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 73.4 (68.3 to 77.8) |
| flag specificity (other tumour notes) | 40.7 (36.9 to 44.7) |
| flag or tumour marker, sensitivity | 74.3 (68.8 to 79.2) |
| flag or tumour marker, specificity | 40.6 (36.8 to 44.3) |
| syndrome notes with a tumour marker read | 41 |
| other tumour notes with a tumour marker read | 1 |
| causal gene family among suggested genes | 61.2 (54.4 to 67.3) |
| median findings read per note | 6 |

## multicare: 203 syndrome notes, 299 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 15.3 (8.0 to 23.9) | 36.9 (28.9 to 45.7) | 23.1 (16.5 to 31.1) |
| combined | 34.0 (18.5 to 49.4) | 57.1 (44.6 to 67.8) | 41.8 (27.6 to 55.4) |
| among syndromes | 39.9 (23.5 to 55.8) | 69.5 (59.1 to 78.1) | 51.1 (36.6 to 64.6) |
| ranker + gene | 21.2 (14.3 to 29.4) | 47.3 (38.2 to 58.4) | 30.0 (22.7 to 38.9) |
| combined + gene | 46.8 (32.8 to 59.5) | 74.9 (67.5 to 81.4) | 57.2 (47.1 to 66.9) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 34.0 (18.5 to 49.4) | 57.1 (44.6 to 67.8) | 41.8 (27.6 to 55.4) |
| combined + markers | 34.0 (18.5 to 49.4) | 57.1 (44.6 to 67.8) | 42.0 (27.9 to 55.6) |
| among syndromes | 39.9 (23.5 to 55.8) | 69.5 (59.1 to 78.1) | 51.1 (36.6 to 64.6) |
| among syndromes + markers | 40.4 (24.0 to 56.1) | 69.5 (59.1 to 78.1) | 51.5 (37.3 to 64.9) |
| combined, by family | 35.0 (19.7 to 50.2) | 59.1 (47.6 to 68.8) | 42.8 (29.0 to 56.0) |
| combined + markers, by family | 35.0 (19.7 to 50.2) | 59.1 (47.6 to 68.8) | 43.1 (29.4 to 56.1) |
| among syndromes, by family | 40.9 (24.8 to 56.5) | 74.9 (64.5 to 82.9) | 52.3 (38.1 to 65.5) |
| among syndromes + markers, by family | 41.4 (25.3 to 56.9) | 74.9 (64.5 to 82.9) | 52.8 (39.0 to 65.7) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 73.9 (67.9 to 79.8) |
| flag specificity (other tumour notes) | 43.5 (37.5 to 49.2) |
| flag or tumour marker, sensitivity | 76.4 (70.0 to 83.3) |
| flag or tumour marker, specificity | 43.5 (37.5 to 49.2) |
| syndrome notes with a tumour marker read | 10 |
| other tumour notes with a tumour marker read | 0 |
| causal gene family among suggested genes | 61.6 (50.6 to 70.9) |
| median findings read per note | 6 |

## pmc-patients: 601 syndrome notes, 310 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 21.0 (13.6 to 28.3) | 42.3 (34.7 to 49.5) | 28.5 (21.3 to 35.9) |
| combined | 30.6 (21.1 to 40.4) | 55.7 (47.5 to 63.6) | 39.7 (30.7 to 48.5) |
| among syndromes | 42.1 (30.9 to 53.1) | 74.0 (66.5 to 81.4) | 52.5 (42.6 to 62.0) |
| ranker + gene | 28.6 (21.4 to 36.1) | 49.8 (42.9 to 56.7) | 36.4 (29.6 to 43.3) |
| combined + gene | 44.6 (35.5 to 53.6) | 73.7 (67.1 to 79.6) | 56.2 (48.9 to 63.5) |

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| combined | 30.6 (21.1 to 40.4) | 55.7 (47.5 to 63.6) | 39.7 (30.7 to 48.5) |
| combined + markers | 30.9 (21.4 to 40.7) | 56.1 (47.7 to 63.9) | 40.0 (31.2 to 48.8) |
| among syndromes | 42.1 (30.9 to 53.1) | 74.0 (66.5 to 81.4) | 52.5 (42.6 to 62.0) |
| among syndromes + markers | 42.3 (31.1 to 53.3) | 74.7 (67.3 to 81.7) | 52.8 (42.9 to 62.2) |
| combined, by family | 30.8 (21.3 to 40.4) | 59.2 (51.8 to 66.2) | 40.5 (31.9 to 49.0) |
| combined + markers, by family | 31.1 (21.7 to 40.7) | 60.1 (52.6 to 66.8) | 40.9 (32.3 to 49.3) |
| among syndromes, by family | 42.4 (31.4 to 53.3) | 79.2 (72.9 to 85.0) | 53.8 (44.5 to 62.7) |
| among syndromes + markers, by family | 42.6 (31.6 to 53.5) | 79.9 (74.0 to 85.5) | 54.1 (44.9 to 62.9) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 73.2 (67.7 to 78.5) |
| flag specificity (other tumour notes) | 38.1 (32.9 to 43.5) |
| flag or tumour marker, sensitivity | 73.5 (67.9 to 79.1) |
| flag or tumour marker, specificity | 37.7 (32.6 to 42.9) |
| syndrome notes with a tumour marker read | 31 |
| other tumour notes with a tumour marker read | 1 |
| causal gene family among suggested genes | 61.1 (53.9 to 67.7) |
| median findings read per note | 7 |

## By syndrome (Top-10)

| syndrome | notes | combined | among syndromes | among syndromes, by family | + tumour markers, by family | notes with a marker | flagged | flagged or marker |
|---|---|---|---|---|---|---|---|---|
| Ataxia-telangiectasia | 25 | 20 | 76 | 80 | 80 | 0 | 28 | 28 |
| BAP1 | 4 | 50 | 75 | 75 | 75 | 0 | 100 | 100 |
| Beckwith-Wiedemann | 10 | 50 | 90 | 90 | 90 | 0 | 60 | 60 |
| Birt-Hogg-Dube | 29 | 66 | 76 | 83 | 83 | 0 | 72 | 72 |
| Bloom | 6 | 83 | 100 | 100 | 100 | 0 | 67 | 67 |
| CMMRD | 8 | 38 | 50 | 75 | 75 | 5 | 88 | 100 |
| Carney complex | 20 | 60 | 65 | 65 | 65 | 0 | 90 | 90 |
| Cowden | 36 | 58 | 75 | 75 | 75 | 0 | 64 | 64 |
| DICER1 | 19 | 58 | 68 | 74 | 74 | 1 | 58 | 58 |
| Dyskeratosis congenita | 20 | 50 | 80 | 90 | 90 | 0 | 70 | 70 |
| FAP | 40 | 50 | 55 | 60 | 60 | 0 | 75 | 75 |
| Familial melanoma | 5 | 20 | 40 | 40 | 40 | 0 | 80 | 80 |
| Fanconi anemia | 21 | 43 | 76 | 81 | 81 | 0 | 57 | 57 |
| Gorlin | 44 | 50 | 80 | 86 | 86 | 0 | 73 | 73 |
| HBOC | 27 | 37 | 44 | 44 | 44 | 1 | 81 | 81 |
| HDGC | 3 | 33 | 33 | 33 | 33 | 0 | 100 | 100 |
| HLRCC | 12 | 25 | 33 | 42 | 42 | 0 | 92 | 92 |
| Hereditary PGL/PCC | 8 | 100 | 100 | 100 | 100 | 1 | 88 | 88 |
| Heritable retinoblastoma | 6 | 83 | 83 | 100 | 100 | 0 | 100 | 100 |
| Juvenile polyposis | 13 | 38 | 92 | 92 | 92 | 0 | 46 | 46 |
| Li-Fraumeni | 32 | 22 | 34 | 66 | 66 | 0 | 91 | 91 |
| Lynch | 51 | 43 | 49 | 55 | 61 | 28 | 82 | 92 |
| MEN1 | 39 | 79 | 90 | 90 | 90 | 0 | 77 | 77 |
| MEN2 | 23 | 83 | 96 | 96 | 96 | 0 | 87 | 87 |
| Muir-Torre | 10 | 30 | 60 | 70 | 80 | 4 | 90 | 100 |
| NF1 | 66 | 77 | 83 | 86 | 86 | 0 | 67 | 67 |
| NF2 | 17 | 59 | 71 | 71 | 71 | 0 | 82 | 82 |
| Nijmegen breakage | 8 | 25 | 100 | 100 | 100 | 0 | 38 | 38 |
| Peutz-Jeghers | 39 | 79 | 90 | 90 | 90 | 0 | 85 | 85 |
| Rhabdoid predisposition | 2 | 50 | 50 | 50 | 50 | 1 | 100 | 100 |
| Rothmund-Thomson | 6 | 33 | 50 | 67 | 67 | 0 | 17 | 17 |
| Schwannomatosis | 12 | 58 | 75 | 75 | 75 | 0 | 92 | 92 |
| Tuberous sclerosis | 57 | 84 | 93 | 96 | 96 | 0 | 81 | 81 |
| VHL | 40 | 40 | 68 | 75 | 75 | 0 | 75 | 75 |
| Werner | 12 | 67 | 92 | 100 | 100 | 0 | 50 | 50 |
| Xeroderma pigmentosum | 34 | 47 | 71 | 79 | 79 | 0 | 65 | 65 |
