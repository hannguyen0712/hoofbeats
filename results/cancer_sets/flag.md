# Referral flag for notes (2026-12-05)

Notes from `notes_cases.csv`, split by paper (md5 parity). The model and its thresholds were fixed on the tune half (1430 notes) and run once on the test half (1506 notes: 897 syndrome, 609 other tumour). Features: share, share_nontumour, top_cps_prob, first_cps_rank, n_tumour, n_present, child, age_known. Rule: logistic model on the features, fitted on the tune half; flag at the best sensitivity + specificity of its 5-fold cross-validated scores (grouped by paper); bands at 90% sensitivity and 90% specificity. Adopt if the flag's balanced accuracy on test beats the current 0.014 share threshold with a paper-bootstrap interval above 0. Intervals: bootstrap over papers.

| referral rule | sensitivity | specificity |
|---|---|---|
| current flag (share ≥ 1.4%) | 74.4 (71.4 to 77.5) | 40.6 (36.8 to 44.6) |
| model: possible (low band) | 90.5 (88.6 to 92.3) | 16.4 (13.5 to 19.5) |
| model: flag | 54.5 (51.0 to 58.1) | 74.5 (71.3 to 77.9) |
| model: likely (high band) | 37.1 (33.7 to 40.4) | 91.3 (89.0 to 93.5) |

AUC on test: model 0.69, syndrome share alone 0.63. Balanced accuracy, model flag − current flag: +7.1 (+3.7 to +10.1). **Adopted.**
