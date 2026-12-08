# Tumour testing rules on the oncology pool

Rules: hoofbeats/resources/germline_tumours.tsv and oncology.bethesda. Pool: eval_oncology.pool (up to 10 cases per disease).
`gene_in_rules`: a gene of the true syndrome is among the genes the fired rules name.

| group | cases | fires | gene_in_rules | fire rate |
|---|---|---|---|---|
| cps | 86 | 0 | 0 | 0.0 |
| cps + tumour | 90 | 13 | 12 | 14.4 |
| other + tumour | 143 | 0 | 0 | 0.0 |

## Most frequent rules

| group | rules | cases |
|---|---|---|
| cps + tumour | Atypical teratoid/rhabdoid tumor at any age | 6 |
| cps + tumour | Atypical teratoid/rhabdoid tumor at any age; Rhabdoid tumor at any age | 3 |
| cps + tumour | Breast carcinoma before 51 | 1 |
| cps + tumour | Medullary thyroid carcinoma at any age | 1 |
| cps + tumour | Pheochromocytoma at any age | 1 |
| cps + tumour | Rhabdoid tumor at any age | 1 |
