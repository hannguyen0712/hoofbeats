# Case-report notes: cancer predisposition syndromes (2026-12-05)

Sources: multicare, pmc-patients. 1750 notes whose title names one syndrome (36 syndromes), 1186 tumour notes that name no syndrome or predisposition gene. Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. Intervals: bootstrap over syndromes for syndrome notes.

## all: 1750 syndrome notes, 1186 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.4 (10.9 to 22.3) | 35.6 (28.1 to 43.3) | 23.1 (17.1 to 29.5) |
| combined | 25.8 (16.8 to 35.3) | 50.3 (40.9 to 59.1) | 34.3 (25.2 to 43.5) |
| among syndromes | 35.9 (25.5 to 46.7) | 66.3 (56.5 to 75.1) | 46.6 (36.6 to 56.7) |
| ranker + gene | 24.3 (18.6 to 30.4) | 45.8 (38.5 to 52.6) | 31.8 (25.7 to 38.1) |
| combined + gene | 40.8 (32.2 to 49.2) | 70.2 (63.4 to 75.7) | 51.6 (44.1 to 58.6) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 72.2 (68.0 to 75.9) |
| flag specificity (other tumour notes) | 38.5 (35.8 to 41.3) |
| causal gene family among suggested genes | 53.5 (44.4 to 61.6) |
| median findings read per note | 6 |

## multicare: 427 syndrome notes, 586 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.9 (9.8 to 25.1) | 35.4 (26.1 to 44.5) | 23.0 (15.2 to 31.4) |
| combined | 28.8 (13.6 to 43.4) | 49.6 (36.9 to 61.0) | 36.1 (21.8 to 49.4) |
| among syndromes | 35.4 (18.8 to 50.9) | 62.8 (49.5 to 73.9) | 45.6 (30.4 to 59.4) |
| ranker + gene | 24.8 (18.1 to 31.9) | 45.7 (36.4 to 54.3) | 31.8 (24.5 to 39.3) |
| combined + gene | 42.9 (28.9 to 54.9) | 68.4 (59.4 to 74.9) | 52.0 (40.4 to 61.8) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 74.9 (70.3 to 79.5) |
| flag specificity (other tumour notes) | 40.6 (36.7 to 44.7) |
| causal gene family among suggested genes | 53.2 (41.1 to 63.4) |
| median findings read per note | 5 |

## pmc-patients: 1323 syndrome notes, 600 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.3 (10.9 to 22.0) | 35.7 (28.0 to 43.6) | 23.2 (17.2 to 29.6) |
| combined | 24.8 (17.1 to 33.0) | 50.5 (41.2 to 58.9) | 33.7 (25.7 to 41.5) |
| among syndromes | 36.1 (26.6 to 45.8) | 67.4 (57.9 to 76.3) | 46.9 (37.5 to 56.0) |
| ranker + gene | 24.2 (18.2 to 30.3) | 45.8 (38.3 to 52.6) | 31.8 (25.4 to 37.9) |
| combined + gene | 40.1 (32.5 to 47.9) | 70.8 (64.3 to 76.7) | 51.5 (44.7 to 58.2) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 71.3 (66.4 to 75.3) |
| flag specificity (other tumour notes) | 36.5 (32.8 to 40.2) |
| causal gene family among suggested genes | 53.6 (44.7 to 61.8) |
| median findings read per note | 6 |

## By syndrome (combined Top-10, Top-10 among syndromes, flag)

| syndrome | notes | Top-10 | Top-10 among syndromes | flagged |
|---|---|---|---|---|
| Ataxia-telangiectasia | 48 | 25 | 79 | 27 |
| BAP1 | 20 | 30 | 40 | 65 |
| Beckwith-Wiedemann | 19 | 58 | 89 | 53 |
| Birt-Hogg-Dube | 58 | 55 | 76 | 71 |
| Bloom | 10 | 50 | 90 | 50 |
| CMMRD | 17 | 47 | 59 | 82 |
| Carney complex | 40 | 68 | 75 | 88 |
| Cowden | 71 | 63 | 79 | 77 |
| DICER1 | 64 | 17 | 33 | 75 |
| Dyskeratosis congenita | 32 | 50 | 88 | 53 |
| FAP | 80 | 28 | 36 | 75 |
| Familial melanoma | 25 | 44 | 48 | 76 |
| Fanconi anemia | 42 | 45 | 88 | 55 |
| Gorlin | 70 | 44 | 73 | 70 |
| HBOC | 76 | 39 | 42 | 78 |
| HDGC | 14 | 43 | 50 | 79 |
| HLRCC | 41 | 44 | 49 | 93 |
| Hereditary PGL/PCC | 46 | 50 | 59 | 78 |
| Heritable retinoblastoma | 14 | 71 | 79 | 93 |
| Juvenile polyposis | 26 | 62 | 92 | 65 |
| Li-Fraumeni | 60 | 35 | 47 | 90 |
| Lynch | 97 | 27 | 35 | 79 |
| MEN1 | 81 | 81 | 93 | 68 |
| MEN2 | 38 | 74 | 89 | 84 |
| Muir-Torre | 26 | 42 | 54 | 85 |
| NF1 | 118 | 78 | 86 | 64 |
| NF2 | 40 | 65 | 78 | 78 |
| Nijmegen breakage | 10 | 30 | 100 | 30 |
| Peutz-Jeghers | 75 | 85 | 92 | 87 |
| Rhabdoid predisposition | 85 | 5 | 13 | 68 |
| Rothmund-Thomson | 9 | 33 | 67 | 22 |
| Schwannomatosis | 21 | 52 | 76 | 67 |
| Tuberous sclerosis | 104 | 81 | 90 | 76 |
| VHL | 92 | 48 | 73 | 72 |
| Werner | 21 | 48 | 95 | 57 |
| Xeroderma pigmentosum | 60 | 47 | 65 | 68 |
