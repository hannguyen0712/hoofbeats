# Case-report notes relabelled from their titles (2026-12-08)

A gene name in a tumour paper's title usually describes the tumour, so syndrome labels that rest on a gene name alone (DICER1, BAP1, SMARCB1/SMARCA4, fumarate hydratase, SDHx, CDKN2A) now also need the title to say the change is inherited (germline, syndrome, hereditary, familial, predisposition, family, carrier ...), and a title that calls the change somatic, wild-type, sporadic or negative names no syndrome. Rule: `hoofbeats/cancer_sets.py`, `title_label`. Titles from PubMed (`titles.csv`). The ranks are the saved ones; notes the rule no longer labels are left out. Top-10 is the share of notes with the named syndrome in the top ten (combined ranking; 'among syndromes, by family' as in notes.md).

## dev: 853 syndrome notes, 772 keep their label, 81 name no syndrome, 0 name another

| notes | combined Top-10 | among syndromes by family Top-10 | flagged |
|---|---|---|---|
| as saved | 53.2 (43.4 to 62.5) | 69.8 (59.6 to 79.0) | 69.9 (64.8 to 74.5) |
| relabelled | 57.1 (47.8 to 65.7) | 74.1 (65.3 to 82.0) | 69.9 (64.5 to 74.9) |

| syndrome | notes | kept | combined Top-10 | kept: combined Top-10 | among, by family | kept: among, by family |
|---|---|---|---|---|---|---|
| Rhabdoid predisposition | 46 | 6 | 7 | 17 | 17 | 17 |
| Hereditary PGL/PCC | 24 | 11 | 50 | 73 | 54 | 73 |
| DICER1 | 31 | 23 | 19 | 22 | 42 | 39 |
| Familial melanoma | 12 | 5 | 58 | 80 | 58 | 80 |
| BAP1 | 10 | 7 | 30 | 43 | 30 | 43 |
| HBOC | 45 | 42 | 44 | 48 | 44 | 48 |
| HLRCC | 19 | 16 | 53 | 62 | 68 | 75 |
| FAP | 40 | 39 | 20 | 18 | 32 | 31 |
| NF1 | 52 | 51 | 81 | 82 | 90 | 92 |
| NF2 | 23 | 22 | 70 | 68 | 83 | 82 |
| VHL | 52 | 51 | 52 | 51 | 81 | 80 |
| Ataxia-telangiectasia | 23 | 23 | 30 | 30 | 83 | 83 |
| Beckwith-Wiedemann | 9 | 9 | 56 | 56 | 89 | 89 |
| Birt-Hogg-Dube | 29 | 29 | 45 | 45 | 76 | 76 |
| Bloom | 4 | 4 | 0 | 0 | 75 | 75 |
| CMMRD | 9 | 9 | 56 | 56 | 67 | 67 |
| Carney complex | 20 | 20 | 75 | 75 | 85 | 85 |
| Cowden | 35 | 35 | 71 | 71 | 86 | 86 |
| Dyskeratosis congenita | 12 | 12 | 75 | 75 | 100 | 100 |
| Fanconi anemia | 21 | 21 | 48 | 48 | 95 | 95 |
| Gorlin | 26 | 26 | 58 | 58 | 77 | 77 |
| HDGC | 11 | 11 | 45 | 45 | 64 | 64 |
| Heritable retinoblastoma | 8 | 8 | 62 | 62 | 75 | 75 |
| Juvenile polyposis | 13 | 13 | 85 | 85 | 92 | 92 |
| Li-Fraumeni | 28 | 28 | 50 | 50 | 71 | 71 |
| Lynch | 46 | 46 | 26 | 26 | 37 | 37 |
| MEN1 | 42 | 42 | 86 | 86 | 98 | 98 |
| MEN2 | 15 | 15 | 73 | 73 | 87 | 87 |
| Muir-Torre | 16 | 16 | 50 | 50 | 56 | 56 |
| Nijmegen breakage | 2 | 2 | 50 | 50 | 100 | 100 |
| Peutz-Jeghers | 36 | 36 | 92 | 92 | 94 | 94 |
| Rothmund-Thomson | 3 | 3 | 33 | 33 | 100 | 100 |
| Schwannomatosis | 9 | 9 | 44 | 44 | 78 | 78 |
| Tuberous sclerosis | 47 | 47 | 77 | 77 | 89 | 89 |
| Werner | 9 | 9 | 44 | 44 | 89 | 89 |
| Xeroderma pigmentosum | 26 | 26 | 58 | 58 | 73 | 73 |

## test: 897 syndrome notes, 804 keep their label, 93 name no syndrome, 0 name another

| notes | combined Top-10 | among syndromes by family Top-10 | flagged |
|---|---|---|---|
| as saved | 47.9 (38.1 to 56.8) | 69.0 (59.3 to 77.4) | 74.2 (69.8 to 78.4) |
| relabelled | 51.6 (42.2 to 60.1) | 74.0 (66.0 to 80.9) | 73.4 (68.5 to 77.8) |

| syndrome | notes | kept | combined Top-10 | kept: combined Top-10 | among, by family | kept: among, by family |
|---|---|---|---|---|---|---|
| Rhabdoid predisposition | 39 | 2 | 3 | 0 | 10 | 50 |
| DICER1 | 33 | 19 | 15 | 16 | 42 | 42 |
| Hereditary PGL/PCC | 22 | 8 | 50 | 88 | 59 | 100 |
| HLRCC | 22 | 12 | 36 | 25 | 45 | 42 |
| Familial melanoma | 13 | 5 | 31 | 20 | 38 | 40 |
| BAP1 | 10 | 4 | 30 | 75 | 50 | 75 |
| HBOC | 31 | 27 | 32 | 37 | 39 | 44 |
| Ataxia-telangiectasia | 25 | 25 | 20 | 20 | 80 | 80 |
| Beckwith-Wiedemann | 10 | 10 | 50 | 50 | 90 | 90 |
| Birt-Hogg-Dube | 29 | 29 | 66 | 66 | 83 | 83 |
| Bloom | 6 | 6 | 83 | 83 | 100 | 100 |
| CMMRD | 8 | 8 | 38 | 38 | 62 | 62 |
| Carney complex | 20 | 20 | 60 | 60 | 65 | 65 |
| Cowden | 36 | 36 | 56 | 56 | 75 | 75 |
| Dyskeratosis congenita | 20 | 20 | 45 | 45 | 90 | 90 |
| FAP | 40 | 40 | 35 | 35 | 45 | 45 |
| Fanconi anemia | 21 | 21 | 43 | 43 | 86 | 86 |
| Gorlin | 44 | 44 | 39 | 39 | 80 | 80 |
| HDGC | 3 | 3 | 33 | 33 | 33 | 33 |
| Heritable retinoblastoma | 6 | 6 | 83 | 83 | 100 | 100 |
| Juvenile polyposis | 13 | 13 | 38 | 38 | 92 | 92 |
| Li-Fraumeni | 32 | 32 | 22 | 22 | 66 | 66 |
| Lynch | 51 | 51 | 27 | 27 | 37 | 37 |
| MEN1 | 39 | 39 | 77 | 77 | 87 | 87 |
| MEN2 | 23 | 23 | 74 | 74 | 91 | 91 |
| Muir-Torre | 10 | 10 | 30 | 30 | 60 | 60 |
| NF1 | 66 | 66 | 76 | 76 | 86 | 86 |
| NF2 | 17 | 17 | 59 | 59 | 71 | 71 |
| Nijmegen breakage | 8 | 8 | 25 | 25 | 100 | 100 |
| Peutz-Jeghers | 39 | 39 | 79 | 79 | 90 | 90 |
| Rothmund-Thomson | 6 | 6 | 33 | 33 | 67 | 67 |
| Schwannomatosis | 12 | 12 | 58 | 58 | 75 | 75 |
| Tuberous sclerosis | 57 | 57 | 84 | 84 | 96 | 96 |
| VHL | 40 | 40 | 42 | 42 | 70 | 70 |
| Werner | 12 | 12 | 67 | 67 | 100 | 100 |
| Xeroderma pigmentosum | 34 | 34 | 38 | 38 | 68 | 68 |
