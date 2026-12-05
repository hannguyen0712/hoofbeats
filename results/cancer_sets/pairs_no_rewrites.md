# Text reading vs curated phenopackets (2026-12-05)

67 PMC-Patients notes from papers with exactly one note and one Phenopacket Store patient (54 diseases). Gold: the phenopacket's present terms. Rules reader, no LLM, rewording rules off. 'Related' counts an ancestor or descendant of a gold term. Diagnosis names in the note are masked only for cancer predisposition syndromes, so read the ranks as an upper bound for other diseases.

| measure | value |
|---|---|
| terms per note: gold / read | 11 / 10 |
| precision, exact / related | 47.2 (40.6 to 53.2) / 58.6 (52.0 to 64.6) |
| recall, exact / related | 43.0 (36.9 to 48.5) / 55.7 (49.5 to 61.8) |
| ranker Top-10 from gold terms | 58.2 (43.4 to 71.9) |
| ranker Top-10 from the note | 28.4 (16.7 to 40.3) |
| ranker MRR from gold terms / from the note | 45.8 (32.3 to 58.6) / 17.9 (9.5 to 27.3) |
