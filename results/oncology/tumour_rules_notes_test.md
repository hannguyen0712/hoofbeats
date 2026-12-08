# Tumour testing rules on case-report notes (test half)

Notes from data/cancer_sets (PMC-Patients, MultiCaRe), syndrome names and gene symbols masked; the rules see what the reader finds. Other tumour notes name no syndrome or predisposition gene, but some of those patients may still carry one.
`gene_in_rules`: a gene of the true syndrome is among the genes the fired rules name.

| group | cases | fires | gene_in_rules | fire rate |
|---|---|---|---|---|
| other tumour | 609 | 36 | 0 | 5.9 |
| syndrome | 804 | 184 | 152 | 22.9 |

## Most frequent rules

| group | rules | cases |
|---|---|---|
| syndrome | Breast carcinoma before 51 | 22 |
| syndrome | Colorectal cancer before 50 | 17 |
| syndrome | Pheochromocytoma at any age | 15 |
| syndrome | Hemangioblastoma at any age | 13 |
| syndrome | Revised Bethesda: colorectal and another Lynch cancer | 10 |
| syndrome | Pleuropulmonary blastoma at any age | 10 |
| syndrome | Rectal cancer before 50 | 9 |
| other tumour | Breast carcinoma before 51 | 8 |
| syndrome | Retinoblastoma at any age | 7 |
| syndrome | Pheochromocytoma at any age; Medullary thyroid carcinoma at any age | 6 |
| syndrome | Medullary thyroid carcinoma at any age | 6 |
| syndrome | Subependymal giant-cell astrocytoma at any age | 6 |
| syndrome | Pheochromocytoma at any age; Hemangioblastoma at any age | 5 |
| other tumour | Pheochromocytoma at any age | 5 |
| syndrome | Paraganglioma at any age | 5 |
| syndrome | Colorectal cancer before 50; Revised Bethesda: colorectal and another Lynch cancer | 5 |
| syndrome | Paraganglioma at any age; Pheochromocytoma at any age | 4 |
| other tumour | Ovarian carcinoma at any age | 4 |
| syndrome | Adrenocortical carcinoma at any age | 4 |
| syndrome | Pheochromocytoma at any age; Paraganglioma at any age | 3 |
| other tumour | Rhabdoid tumor at any age | 3 |
| syndrome | Bilateral vestibular schwannoma at any age | 3 |
| syndrome | Sebaceous gland carcinoma at any age | 3 |
| syndrome | Breast carcinoma in a male | 3 |
| syndrome | Colorectal cancer before 50; Rectal cancer before 50 | 3 |

## By syndrome

| label | notes | fires | gene_in_rules |
|---|---|---|---|
| NF1 | 66 | 3 | 3 |
| Tuberous sclerosis | 57 | 6 | 6 |
| Lynch | 51 | 27 | 25 |
| Gorlin | 44 | 0 | 0 |
| VHL | 40 | 28 | 28 |
| FAP | 40 | 10 | 9 |
| Peutz-Jeghers | 39 | 8 | 0 |
| MEN1 | 39 | 5 | 0 |
| Cowden | 36 | 10 | 4 |
| Xeroderma pigmentosum | 34 | 1 | 0 |
| Li-Fraumeni | 32 | 14 | 13 |
| Birt-Hogg-Dube | 29 | 0 | 0 |
| HBOC | 27 | 6 | 6 |
| Ataxia-telangiectasia | 25 | 3 | 2 |
| MEN2 | 23 | 17 | 17 |
| Fanconi anemia | 21 | 0 | 0 |
| Dyskeratosis congenita | 20 | 0 | 0 |
| Carney complex | 20 | 2 | 0 |
| DICER1 | 19 | 11 | 10 |
| NF2 | 17 | 3 | 3 |
| Juvenile polyposis | 13 | 0 | 0 |
| Schwannomatosis | 12 | 0 | 0 |
| Werner | 12 | 0 | 0 |
| HLRCC | 12 | 1 | 1 |
| Muir-Torre | 10 | 5 | 5 |
| Beckwith-Wiedemann | 10 | 0 | 0 |
| Nijmegen breakage | 8 | 0 | 0 |
| Hereditary PGL/PCC | 8 | 7 | 7 |
| CMMRD | 8 | 4 | 4 |
| Bloom | 6 | 2 | 0 |
| Heritable retinoblastoma | 6 | 6 | 6 |
| Rothmund-Thomson | 6 | 0 | 0 |
| Familial melanoma | 5 | 2 | 1 |
| BAP1 | 4 | 0 | 0 |
| HDGC | 3 | 2 | 1 |
| Rhabdoid predisposition | 2 | 1 | 1 |
