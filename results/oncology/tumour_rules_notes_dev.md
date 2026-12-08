# Tumour testing rules on case-report notes (dev half)

Notes from data/cancer_sets (PMC-Patients, MultiCaRe), syndrome names and gene symbols masked; the rules see what the reader finds. Other tumour notes name no syndrome or predisposition gene, but some of those patients may still carry one.
`gene_in_rules`: a gene of the true syndrome is among the genes the fired rules name.

| group | cases | fires | gene_in_rules | fire rate |
|---|---|---|---|---|
| other tumour | 577 | 28 | 0 | 4.9 |
| syndrome | 775 | 198 | 170 | 25.5 |

## Most frequent rules

| group | rules | cases |
|---|---|---|
| syndrome | Breast carcinoma before 51 | 35 |
| syndrome | Colorectal cancer before 50 | 19 |
| syndrome | Hemangioblastoma at any age | 16 |
| syndrome | Pheochromocytoma at any age | 16 |
| syndrome | Pleuropulmonary blastoma at any age | 16 |
| syndrome | Endometrial carcinoma before 50 | 9 |
| other tumour | Pheochromocytoma at any age | 8 |
| syndrome | Revised Bethesda: colorectal and another Lynch cancer | 8 |
| syndrome | Rectal cancer before 50 | 8 |
| syndrome | Bilateral vestibular schwannoma at any age | 7 |
| syndrome | Subependymal giant-cell astrocytoma at any age | 6 |
| syndrome | Pheochromocytoma at any age; Hemangioblastoma at any age | 6 |
| syndrome | Pheochromocytoma at any age; Paraganglioma at any age | 6 |
| other tumour | Breast carcinoma before 51 | 5 |
| syndrome | Retinoblastoma at any age | 5 |
| syndrome | Colorectal cancer before 50; Revised Bethesda: colorectal and another Lynch cancer | 4 |
| syndrome | Medullary thyroid carcinoma at any age | 4 |
| syndrome | Paraganglioma at any age | 4 |
| syndrome | Colorectal cancer before 50; Rectal cancer before 50 | 3 |
| other tumour | Paraganglioma at any age | 3 |
| syndrome | Sebaceous gland carcinoma at any age | 3 |
| syndrome | Pheochromocytoma at any age; Medullary thyroid carcinoma at any age | 2 |
| syndrome | Sebaceous gland carcinoma at any age; Revised Bethesda: colorectal and another Lynch cancer | 2 |
| syndrome | Paraganglioma at any age; Pheochromocytoma at any age | 2 |
| other tumour | Breast carcinoma in a male | 2 |

## By syndrome

| label | notes | fires | gene_in_rules |
|---|---|---|---|
| VHL | 51 | 35 | 35 |
| NF1 | 51 | 8 | 4 |
| Tuberous sclerosis | 47 | 7 | 6 |
| Lynch | 46 | 19 | 18 |
| HBOC | 43 | 13 | 13 |
| MEN1 | 42 | 2 | 0 |
| FAP | 40 | 9 | 9 |
| Peutz-Jeghers | 36 | 3 | 0 |
| Cowden | 35 | 12 | 7 |
| Birt-Hogg-Dube | 29 | 0 | 0 |
| Li-Fraumeni | 28 | 10 | 8 |
| Xeroderma pigmentosum | 26 | 0 | 0 |
| Gorlin | 26 | 0 | 0 |
| Ataxia-telangiectasia | 23 | 1 | 1 |
| DICER1 | 23 | 17 | 17 |
| NF2 | 22 | 7 | 7 |
| Fanconi anemia | 21 | 1 | 1 |
| Carney complex | 20 | 1 | 0 |
| Muir-Torre | 16 | 11 | 11 |
| HLRCC | 16 | 1 | 1 |
| MEN2 | 15 | 11 | 11 |
| Juvenile polyposis | 13 | 4 | 0 |
| Dyskeratosis congenita | 12 | 1 | 0 |
| Hereditary PGL/PCC | 11 | 7 | 7 |
| HDGC | 11 | 1 | 1 |
| Schwannomatosis | 9 | 0 | 0 |
| Werner | 9 | 0 | 0 |
| CMMRD | 9 | 7 | 7 |
| Beckwith-Wiedemann | 9 | 1 | 0 |
| Heritable retinoblastoma | 8 | 5 | 5 |
| BAP1 | 7 | 1 | 0 |
| Rhabdoid predisposition | 6 | 1 | 1 |
| Familial melanoma | 6 | 1 | 0 |
| Bloom | 4 | 1 | 0 |
| Rothmund-Thomson | 3 | 0 | 0 |
| Nijmegen breakage | 2 | 0 | 0 |
