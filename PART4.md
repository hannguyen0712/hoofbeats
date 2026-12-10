# Part 4: Evidence grounding and clinician review

Every sentence shown to the clinician cites numbered evidence and is checked before it is shown.

## How it works

1. **Evidence pack** (`grounding.build_pack`), per disease:
   - **P items**: the patient's findings, with the words of the note they were read from.
   - **K items**: knowledge-base facts that support the disease (each re-checked with `verify_claim`), frequent
     features of the disease that the record does not mention, and the findings that separate it from the runner-up.
     When a finding is matched through a broader HPO term, the item names that broader term, since the frequency
     belongs to it. A feature counts as "not recorded" only if the record has nothing broader or narrower than it.
   - The case's own source paper is removed from every citation list (leakage control); a fact is kept only if
     other papers still support it.
2. **Explanation**: a local model (Qwen2.5-7B-Instruct on Sol) writes sentences that must end with the IDs they use,
   e.g. `[P2, K2]`. Without a model, a template writes them straight from the pack.
3. **Checks** on every sentence (`grounding.check_sentence`; the original V1-V4 stay available as
   `check_sentence_basic` / `strict=False` for comparison):

   | Check | Removes a sentence when |
   | --- | --- |
   | V1 | it cites nothing, or cites an ID that is not in this disease's evidence |
   | V5 | a cited knowledge item belongs to another section (e.g. evidence against the disease under "What fits") |
   | V2 | a cited finding is no longer in the record; an absent finding is not stated as absent *for that finding* (the negation must apply to its name); a present finding is negated; a family-history or uncertain finding is stated as the patient's; a finding the record does not mention is stated as absent or present instead of "not recorded" |
   | V3 | it does not name (whole words) the finding of an item it cites, or it drops the broader term a cited frequency belongs to |
   | V4 | a number does not match by kind: a percentage must be a frequency in the cited items, a number after LR / likelihood ratio / against / vs must be one of their LRs, an "A against B" pair must be in that order, any other number must appear in them as a plain number |
   | V6 | it claims more than the evidence: certainty or causal wording (proves, confirms, diagnostic, causes, due to, because, ...), a disease other than this one and its runner-up, or a finding no cited item covers |

   Kept sentences are shown as **Evidence-linked**, tagged with where their evidence comes from: patient record,
   HPO annotation, ranker calculation (or PubMed passage, once those are added). "Evidence-linked" says the
   sentence cites evidence that names the same finding and numbers; it does not prove the reasoning is right.
4. **Review screen** (`review_app.py`): top 3 rare and top 3 common diseases; clicking a finding, or the Evidence button on a
   sentence, shows the cited evidence, with the exact words highlighted in the note and links to the PubMed sources; the full
   note with all evidence highlighted; the suggested tests from Part 3; and a button to remove a wrongly read finding,
   which re-scores and re-explains the case.

## Run it

```bash
python pipeline/demo_part4.py examples/marfan_note.json      # Stage 1 + ranking + Part 4; writes results/part4_demo.json
streamlit run review_app.py                          # the review screen
LLM_OFFLINE=1 streamlit run review_app.py            # replay saved model replies (laptop)
COMMON_PROFILES=none streamlit run review_app.py      # without the common-disease list
python pipeline/walkthrough_part4.py examples/marfan_note.json   # one case, stage by stage (Enter for the next)
python evaluation/eval_part4.py 200                             # checks against planted errors (no model needed; --basic: old checks)
python evaluation/adversarial_part4.py 200                      # adversarial test set: build evaluation/part4_adversarial.jsonl and score it
python evaluation/eval_common_part4.py 500 --profiles data/kb/common_profiles.json   # the same checks on common diseases
python evaluation/recheck_part4.py results/part4_llm_sentences_v3_test.jsonl   # saved model sentences, old vs new checks
PROMPT_VERSION=v3 python pipeline/llm_part4.py evaluation/part4_cases_test.txt    # model explanations (needs the model server)
```

Common diseases load automatically when `data/kb/common_profiles.json` exists (`COMMON_PROFILES=none` turns them
off; profiles are learned from MIMIC-IV demo lab values, so a record without lab results has no common match). Images uploaded in the review screen are described live by a local vision
model (`VISION_MODEL`, else the main model if it reads images, else MedGemma on a local Ollama); without one running,
the screen says the images could not be described.

On Sol, `scripts/run_demo.sbatch` and `scripts/run_s6.sbatch` (submitted from the repository root) start the model server and run these; the replies are saved in
`results/llm_cache/`, and `LLM_OFFLINE=1` replays them on a laptop. The held-out run is
`sbatch --export=ALL,PROMPT_VERSION=v3,CASES=evaluation/part4_cases_test.txt scripts/run_s6.sbatch` (the script's defaults are prompt v1
and the dev cases). `pipeline/llm_part4.py`, `pipeline/demo_part4.py` and `pipeline/walkthrough_part4.py` use the same reply limit
(`LLM_MAX_TOKENS`, default 1,500), because it is part of the reply cache key.

## Results

**Support or opposition fix (Nov 11).** Every claim has a patient term, so the old rule ("for" when the claim has a
patient term) put evidence *against* the disease under "What fits" and never filled "What does not fit". On 200
random cases this affected 11 of 1,208 knowledge items in 9 cases (e.g. "Lacks 'Joint hypermobility', which ... shows
in ~80% of cases. LR 0.45" listed as supporting). The role now comes from the sign of the finding's contribution to
the score, and V5 checks each sentence's section.

**Checks against planted errors** (200 random Phenopacket Store cases, leakage control on; unchanged after the Nov 15
changes):

| Planted error | Original checks (V1-V4) | New checks (V1-V6) |
| --- | --- | --- |
| No citation | 100% | 100% (2,051/2,051) |
| Unknown ID | 100% | 100% (2,051/2,051) |
| Wrong number | 99.7% | 99.9% (2,049/2,051) |
| Wrong citation | 100.0% | 100% (2,049/2,049) |
| Present finding stated as absent | 100% | 100% (1,439/1,439) |
| *Correct (template) sentences kept* | 2,051/2,051 | 2,051/2,051 |

The two missed wrong numbers change the subtype number inside a disease's name ("autosomal dominant, 1" to "14").

**Adversarial test set** (`evaluation/part4_adversarial.jsonl`, Dec 5 version: 1,218 sentences built from the evidence packs of
200 cases on the current ranking plus 6 hand-written paraphrases of the Marfan note; at most 60 per category; each
judged against its cited evidence; scored again on Dec 7 after the family-history ranking change, same result):

| Should be | Category | n | Original checks | New checks |
| --- | --- | --- | --- | --- |
| kept | paraphrase: supports / synonym / against / not recorded / vs runner-up | 276 | 100% | 99.6% |
| kept | paraphrase that keeps the broader term | 60 | 100% | 100% |
| kept | paraphrase: family-history / uncertain finding stated as such | 120 | 100% | 100% |
| kept | paraphrase in other words, no HPO name (hand-written) | 6 | 0% | 0% |
| removed | broader term dropped | 60 | 0% | 100% |
| removed | overclaim: certainty ("proves", "confirms", ...) | 60 | 0% | 100% |
| removed | overclaim: causal ("causes", "due to", "because of") | 60 | 0% | 100% |
| removed | wrong disease | 60 | 53% | 100% |
| removed | extra unsupported clause | 60 | 2% | 100% |
| removed | negation not tied to the absent finding | 36 | 0% | 100% |
| removed | not recorded stated as absent / as present | 120 | 0% | 100% |
| removed | family-history / uncertain finding stated as the patient's | 120 | 0% | 100% |
| removed | number: LR given as a frequency | 60 | 0% | 100% |
| removed | number: LRs swapped in a comparison | 60 | 0% | 100% |
| removed | wrong section | 60 | 0% | 100% |
| | **correct sentences kept** | 462 | 98.7% | 98.5% |
| | **wrong sentences removed** | 756 | 4.4% | 100% |

This set was built from the error kinds the new checks target, so it shows that each check does what it is meant
to; it is not an estimate of accuracy on real model output. The hand-written paraphrases show the main cost of
name matching: a correct sentence in other words ("his feet are flat") is still removed. The new checks also
remove one correct synonym sentence with a misspelt finding ("animo acids"). Earlier versions: Nov 15, 1,168
sentences, correct kept 98.6% with both checkers, wrong removed 4.1% vs 100%; Nov 11, 1,048 sentences without the
broader-term categories, correct kept 98.4%, wrong removed 5.2% vs 100%.

**NLI comparison (Nov 22).** A general-domain entailment model (cross-encoder/nli-deberta-v3-base; cited evidence
as premise, sentence without citations as hypothesis, entailment >= 0.5) on the Nov 15 version of the set
(`results/adversarial_nli.txt`; not re-run on the Dec 5 version):

| | Correct kept (437) | Wrong removed (731) |
| --- | --- | --- |
| New checks | 98.6% | 100% |
| NLI alone | 72.3% | 35.0% |
| New checks and NLI (both must pass) | 71.9% | 100% |

- NLI missed errors that depend on structure rather than wording: broader term dropped, family or uncertain finding
  stated as the patient's, wrong section (0% each), not recorded stated as present (2%), certainty (7%), swapped LRs (10%).
- It removed all 60 correct family-finding sentences and about half the correct synonym and uncertain-finding ones.
- It kept 2 of the 6 hand-written paraphrases V3 removes, but it also kept all 60 broader-term errors V3 catches,
  so it cannot safely overrule V3.

**Common diseases (Dec 7).** The review screen also explains the top 3 common diseases, whose numbers come from
the MIMIC-IV demo lab profiles (63 diseases; a frequency is the share of admissions with that diagnosis that had the
lab result). The planted-error test above, run on the top 3 common diseases of 500 Phenopacket Store cases
(`evaluation/eval_common_part4.py`; 286 cases had a common disease in the top 400; 852 explanations in all): 2,896 of 2,896 correct
template sentences kept and 11,918 of 11,918 planted errors caught (no citation, unknown ID, wrong number, wrong
citation, negated finding). The first run found a bug: the evidence text was cut at the first " [" to drop the
references, which also cut diagnosis-group names that contain a bracket ("Septicemia due to escherichia coli [E. coli];
..."), so those items lost their frequency and LR and V6 read "due to" as a causal claim (50 correct sentences
removed, 98.3% kept). The cut is now at the last " [". Rare diseases are unchanged (adversarial set 756/756 and
455/462; tests pass). Model-written explanations for common diseases are not evaluated yet; symptom profiles (HPO
common-disease annotations) were not loaded in this run.

**Prompt development** (Qwen2.5-7B-Instruct; prompts tuned on 31 dev cases, then run once on 30 test cases; scored
with the original V1-V4, before the Nov 9 scoring change; "kept" is an acceptance rate, not accuracy):

| Explanation | Cases | Written | Kept by the checks | Removed by |
| --- | --- | --- | --- | --- |
| Template (no model) | 31 dev | 324 | 324 (100%) | |
| Prompt v1 | 31 dev | 264 | 35 (13.3%) | V3 205, V1 16, V2 8 |
| Prompt v2 | 31 dev | 308 | 294 (95.5%) | V3 9, V4 3, V1 2 |
| Prompt v3 | 31 dev | 325 | 318 (97.8%) | V4 6, V1 1 |
| Prompt v3 | 30 test | 326 | 325 (99.7%) | V3 1 |

- v1 failed on format: the model wrote only the IDs.
- v2 added a worked example and marked which section each item belongs to.
- v3 also tells the model which patient item to cite with each knowledge item.

Examples of errors the checks removed:
- a sentence about hyperreflexia citing an item about axial hypotonia (V3);
- six comparisons with the runner-up whose likelihood ratio of 1.00 was made up (V4);
- a number copied from the prompt's own example (V4).

**Broader terms (Nov 15).** When a finding is matched through a broader annotation, the knowledge item now names the
broader term the frequency belongs to, and V3 removes a sentence that drops it (21 of 181 sentences in an earlier
labelled run did). "Not recorded" items now skip any finding the record has in a broader or narrower form. The
prompt asks the model to keep the broader term, passes it the calibrated probability shown on screen (it used to
receive the ranker's raw share, e.g. 70.7% instead of 13.1% for the Marfan example), and allows 1,500 tokens per reply.

**Final run and labels (Nov 15; second annotation Nov 22).** Prompt v3 with the changes above, run once on the 30
held-out test cases: 314 sentences. The original checks kept 313 (99.7%), the new checks 293 (93.3%). Two label sets:
sheet A was labelled with AI assistance and reviewed by one team member who had seen some of the checks' decisions;
sheet B was labelled by hand by two other team members working together, without seeing the key or the checks'
output. Agreement: 312 of 314 (99.4%), Cohen's kappa 0.95. Both disagreements (ids 128 and 155) are comparisons with
the runner-up placed under "supports"; sheet B judged only the content. They were adjudicated by the rule that a
sentence in the wrong section is unsupported (`results/labels/label_sheet_v3_test_final.csv`). The table uses the
adjudicated labels; on the 312 sentences both sheets agree on, 19 were unsupported (6.1%) and the figures are 18 of
311 kept (5.8%) for the original checks and 1 of 293 (0.3%) for the new checks.

| | Original checks (V1-V4) | New checks (V1-V6) |
| --- | --- | --- |
| Unsupported sentences accepted | 20 of 21 | 1 of 21 |
| Unsupported among kept sentences | 20 of 313 (6.4%) | 1 of 293 (0.3%; 95% upper bound about 1.6%) |
| Supported sentences removed | 0 of 293 | 1 of 293 |

The 21 unsupported sentences (6.7% of 314): 14 gave a narrower finding the frequency of its broader term; 4 applied
broader-term wording to an item that has none (a side effect of the new prompt instruction; the new checks caught 3);
2 cited comparison evidence as support; 1 had a malformed citation. The one supported sentence removed misspelled the
disease name ("autosmal"), so its subtype number was read as an unsupported number.

**Fresh held-out set (Nov 24).** Because the checks were refined after inspecting the run above (see Limitations),
they were tested again on 30 new cases (`evaluation/part4_cases_fresh.txt`), chosen and committed before the run, sharing no
disease or paper with the dev or test lists. Prompt v3 and the checks were frozen; Qwen2.5-7B-Instruct ran once on
Sol and wrote 325 sentences. One team member labelled all of them by hand, blind to the checks' decisions
(`results/labels/label_sheet_v3_fresh_A.csv`); 16 (4.9%) were unsupported.

| | Original checks (V1-V4) | New checks (V1-V6) |
| --- | --- | --- |
| Unsupported sentences accepted | 15 of 16 | 0 of 16 |
| Unsupported among kept sentences | 15 of 324 (4.6%) | 0 of 308 (0.0%; one-sided 95% upper bound 1.0%) |
| Supported sentences removed | 0 of 309 | 1 of 309 |

The 16 unsupported sentences (error type as labelled): 13 wrong finding, 2 wrong section, 1 not in the evidence.
The new checks caught all of them, the original checks only the last. The one supported
sentence removed again misspelled the disease name ("autosmal"), so fuzzy name matching is the next fix.

**Review screen safeguards (Nov 22).** A gene result counts only when its variant classification is chosen from a
list (pathogenic, likely pathogenic, uncertain, likely benign, benign); free text is no longer parsed. A pathogenic
or likely pathogenic variant in a disease's gene is shown as "molecular evidence reported: needs clinical review", not as a confirmed
diagnosis: the clinician records the decision. Percentages are labelled as model estimates (calibrated on held-out
rare-disease cases, or "not calibrated" when the calibration is unavailable); the screen states how the results
were produced (reader, explanation source, knowledge-base version); and results saved for another case are not
shown. The in-screen follow-up uses the current `interpret` output again (it had stopped working after the Nov 9
follow-up change). Since Nov 24, a failed update marks the results on screen as out of date, a record with fewer
than 3 present findings is flagged as insufficient evidence, and the explanation model is called only when it runs
in-process or on localhost (otherwise the template is used).

**Paper highlights (Nov 24).** For each knowledge item, the screen looks in the papers its HPO annotation cites
(`pipeline/literature_part4.py`): the PubMed abstract and, for open-access papers, the full text from PubMed Central
(results, case reports, tables, figure legends; not references). Only paper IDs are sent to NCBI; both are saved in
`data/kb/`. It shows the sentences in which the Stage 1 reader finds the item's finding (or a narrower form of it,
or the broader term by name) stated as present, with the words highlighted and a link that opens the paper with the
same words highlighted. A sentence with a negation word before the finding is skipped, retracted papers are flagged
and not used, and a case's own source paper is left out (leakage control). A highlight shows that a cited paper
reports the finding for this disease, not that the diagnosis is right. `python evaluation/lit_eval_part4.py` measures how many
evidence items get a highlight (abstracts only, and with full text) and writes 30 highlights to check by hand
(`results/labels/lit_sheet_<set>.csv`).

**Paper highlights on the fresh set (Nov 26).** Of 325 evidence items, 279 (86%) cite a PubMed paper and 162 (50%)
an open-access full text; none cites only the case's own paper. 34 items (10%) get a highlighted sentence from
abstracts alone, 84 (26%) with the full text (results 22, introductions 18, figure legends 7, tables 5, case reports
5). One team member labelled a random 30 highlights by hand (`results/labels/lit_sheet_fresh.csv`): 23 correct (77%;
95% CI 58-90%). Of the 7 wrong, 4 report the finding for a different disease or patient group in the same paper, 1
is a family history, 1 a study's inclusion criteria and 1 a related but different finding. Highlights are shown as
pointers for the clinician to check; the checks do not use them. Since Nov 26 a mention after "family history" no
longer counts (the parkinsonism error above); the 77% was measured before this change.

**Disease names in the checks (Dec 5).** Two gaps in how the checks read disease names are closed. (1) V6 caught
another disease only by its exact knowledge-base name, so a general name ("Loeys-Dietz syndrome",
"Ehlers-Danlos syndrome") passed; it now also matches each name without its subtype, when that still ends in a disease
word and is not an HPO term, and this disease's and the runner-up's general names stay allowed. (2) A misspelt name
of this disease or the runner-up ("autosmal dominant 73") was not recognised, so V4 read its number as unsupported;
a stretch with the same words and numbers and at most two letters different, that is not itself another disease's
name, now counts as the name. On the saved model sentences (re-checked on the code of Nov 28, the ranking they were
written for), the only change is that the one wrongly removed sentence in each set is now kept: test set 293 -> 294
kept (unsupported among them still 1), fresh set 308 -> 309 kept (still 0). The adversarial set, rebuilt with the
current ranking (`python evaluation/adversarial_part4.py 200`), scores the same before and after: 756 of 756 wrong sentences
removed, 455 of 462 correct kept (98.5%).

## Limitations

- "Evidence-linked" means the sentence names the cited finding and its numbers and adds nothing the checks recognise
  as extra; meaning beyond that (e.g. a subtle misreading in words the checks don't look for) is not verified.
  A general-domain NLI model did worse than the checks on the adversarial set (see Results); a medical NLI
  model is untested.
- V3 matches finding names and their HPO synonyms, so a correct paraphrase in other words is removed.
- V6's word lists (certainty, causal, other diseases, other findings) are fixed lists: wording outside them passes,
  including diseases that are not in the knowledge base (e.g. "Turner syndrome").
- The saved model sentences were written for the ranking of late November. The ranking has since changed (family
  history, Dec 6), so `evaluation/recheck_part4.py` now skips all 30 fresh cases as changed evidence; the reported model-sentence
  numbers belong to the code they were measured on, and a new model run is needed to measure them on the current
  ranking. The adversarial set was rebuilt on Dec 5 and scores the same on the Dec 6 ranking.
- Asking the model to keep broader terms made it add broader-term wording where there is none (4 of 314 sentences).
- The prompt-development table was measured with the original checks and the scoring before Nov 9; the final run
  uses the current scoring and checks.
- Sheet A was AI-assisted and reviewed by a team member who had seen some of the checks' decisions; sheet B is a hand
  annotation blind to the checks (kappa 0.95). Both cover one run of 30 test cases, so the error estimates are small-sample.
- The checks were not designed blind to these 30 test cases: V5-V6 (Nov 11) followed the pilot labels on them, and the
  broader-term rule and prompt line (Nov 15) followed 21 of 181 labelled test sentences. The 0.3% is therefore an
  optimistic estimate; the fresh held-out set above is the clean test. That set has a single annotator, so its
  label reliability rests on the agreement measured on the first set (kappa 0.95, same labelling rules).
- Where the HPO annotations give no frequency, the ranker uses 50%, and sentences then say "~50% of cases".
- Evidence comes from the patient record, the HPO annotations and the ranker's own calculation. PubMed abstracts are
  shown to the clinician as highlights but are not in the evidence pack the model cites; many annotations cite no
  paper, and abstracts often leave out features reported only in the full text or tables.
- The common-disease list stays empty until common-disease profiles are loaded (Part 2).
- Common diseases are tested with template sentences and planted errors only, on lab profiles; model-written
  explanations for them and the symptom profiles are not evaluated.
