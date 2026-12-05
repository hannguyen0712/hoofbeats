# Text reading vs curated phenopackets (2026-12-05)

67 PMC-Patients notes from papers with exactly one note and one Phenopacket Store patient (54 diseases). Gold: the phenopacket's present terms. Rules reader, no LLM. 'Related' counts an ancestor or descendant of a gold term. Diagnosis names in the note are masked only for cancer predisposition syndromes, so read the ranks as an upper bound for other diseases.

| measure | value |
|---|---|
| terms per note: gold / read | 11 / 11 |
| precision, exact / related | 47.0 (40.4 to 53.1) / 57.2 (50.7 to 63.1) |
| recall, exact / related | 45.5 (39.2 to 51.3) / 57.3 (51.0 to 63.3) |
| ranker Top-10 from gold terms | 58.2 (43.4 to 71.9) |
| ranker Top-10 from the note | 31.3 (19.7 to 43.7) |
| ranker MRR from gold terms / from the note | 45.8 (32.3 to 58.6) / 18.6 (10.3 to 28.2) |
