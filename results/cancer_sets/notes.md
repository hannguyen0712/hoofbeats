# Case-report notes: cancer predisposition syndromes (2026-12-05)

Sources: multicare. 738 notes whose title names one syndrome (36 syndromes), 600 tumour notes that name no syndrome or predisposition gene. Syndrome names and predisposition gene symbols are masked in the text; the rules reader turns the rest into findings; the note's own paper is removed from the knowledge base. A hit is any disease in the named syndrome's family. '+ gene' uses predisposition genes the note reports as mutated. Intervals: bootstrap over syndromes for syndrome notes.

## all: 738 syndrome notes, 600 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.9 (11.0 to 23.4) | 35.9 (27.4 to 44.0) | 23.5 (17.1 to 30.3) |
| combined | 27.5 (17.0 to 38.6) | 49.1 (39.0 to 58.6) | 34.8 (24.6 to 45.6) |
| among syndromes | 35.0 (22.9 to 47.6) | 63.3 (52.8 to 72.5) | 45.2 (34.1 to 56.5) |
| ranker + gene | 24.8 (18.9 to 31.2) | 45.9 (37.8 to 53.6) | 32.2 (25.9 to 38.8) |
| combined + gene | 40.9 (30.8 to 50.9) | 68.6 (61.3 to 74.5) | 50.4 (41.6 to 58.6) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 73.0 (68.9 to 76.9) |
| flag specificity (other tumour notes) | 40.5 (36.5 to 44.5) |
| causal gene family among suggested genes | 52.0 (42.4 to 60.8) |
| median findings read per note | 6 |

## multicare: 738 syndrome notes, 600 other tumour notes

| method | Top-1 | Top-10 | MRR |
|---|---|---|---|
| ranker | 16.9 (11.0 to 23.4) | 35.9 (27.4 to 44.0) | 23.5 (17.1 to 30.3) |
| combined | 27.5 (17.0 to 38.6) | 49.1 (39.0 to 58.6) | 34.8 (24.6 to 45.6) |
| among syndromes | 35.0 (22.9 to 47.6) | 63.3 (52.8 to 72.5) | 45.2 (34.1 to 56.5) |
| ranker + gene | 24.8 (18.9 to 31.2) | 45.9 (37.8 to 53.6) | 32.2 (25.9 to 38.8) |
| combined + gene | 40.9 (30.8 to 50.9) | 68.6 (61.3 to 74.5) | 50.4 (41.6 to 58.6) |

| measure | value |
|---|---|
| flag sensitivity (syndrome notes) | 73.0 (68.9 to 76.9) |
| flag specificity (other tumour notes) | 40.5 (36.5 to 44.5) |
| causal gene family among suggested genes | 52.0 (42.4 to 60.8) |
| median findings read per note | 6 |

## By syndrome (combined Top-10, Top-10 among syndromes, flag)

| syndrome | notes | Top-10 | Top-10 among syndromes | flagged |
|---|---|---|---|---|
| Ataxia-telangiectasia | 15 | 40 | 80 | 20 |
| BAP1 | 12 | 33 | 42 | 58 |
| Beckwith-Wiedemann | 16 | 50 | 69 | 62 |
| Birt-Hogg-Dube | 17 | 47 | 65 | 71 |
| Bloom | 4 | 25 | 75 | 50 |
| CMMRD | 4 | 25 | 50 | 50 |
| Carney complex | 11 | 55 | 64 | 73 |
| Cowden | 31 | 45 | 65 | 68 |
| DICER1 | 27 | 19 | 30 | 78 |
| Dyskeratosis congenita | 9 | 33 | 67 | 67 |
| FAP | 29 | 38 | 45 | 83 |
| Familial melanoma | 6 | 50 | 50 | 67 |
| Fanconi anemia | 22 | 41 | 82 | 68 |
| Gorlin | 35 | 46 | 63 | 71 |
| HBOC | 25 | 28 | 32 | 72 |
| HDGC | 2 | 50 | 50 | 100 |
| HLRCC | 21 | 43 | 48 | 90 |
| Hereditary PGL/PCC | 17 | 47 | 59 | 76 |
| Heritable retinoblastoma | 3 | 33 | 67 | 67 |
| Juvenile polyposis | 6 | 67 | 100 | 83 |
| Li-Fraumeni | 18 | 39 | 44 | 100 |
| Lynch | 55 | 25 | 31 | 82 |
| MEN1 | 39 | 85 | 92 | 77 |
| MEN2 | 13 | 69 | 77 | 85 |
| Muir-Torre | 15 | 33 | 40 | 73 |
| NF1 | 60 | 78 | 88 | 70 |
| NF2 | 16 | 69 | 81 | 81 |
| Nijmegen breakage | 5 | 40 | 100 | 20 |
| Peutz-Jeghers | 21 | 95 | 95 | 90 |
| Rhabdoid predisposition | 41 | 10 | 20 | 73 |
| Rothmund-Thomson | 3 | 33 | 33 | 33 |
| Schwannomatosis | 9 | 78 | 78 | 89 |
| Tuberous sclerosis | 60 | 77 | 87 | 78 |
| VHL | 43 | 42 | 70 | 63 |
| Werner | 10 | 30 | 80 | 70 |
| Xeroderma pigmentosum | 18 | 56 | 83 | 56 |
