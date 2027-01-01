# No tested idea beats our model yet; the picks can wait

> **Correction, 1 January 2027, evening.** The first version of this report said that no better model can be had from this data. That was too strong. What the evidence shows is that none of the ideas tested so far passed our bar. The reviews put the remaining room at up to +0.01 to +0.02, and our own learning curve still rises: 0.635 with 458 training patients, 0.643 with 688, 0.649 with 917, or +0.014 per doubling (`research/experiments/exp28.py`). So part of the limit is the number of patients and not only the columns, and methods that learn more from each patient are worth testing. The search goes on; `research/REPORT.md` holds the newest results. The choice of the final picks can wait until shortly before 18 March 2027.

**None of the ideas tested so far gives a better model than ours.** Nine literature reviews and the team's own tests of 1 January 2027 point the same way. Every new feature, model family and contest trick that was tested moved the score by between −0.0014 and +0.0015, against a bar of +0.003 fixed in advance ([team measurement][own]). Published clinical models for this disease reach a C-index (the share of patient pairs ranked in the right order; 0.5 is a coin flip) of about 0.63 to 0.65 on outside patients, so our 0.65 is at the ceiling ([researcher's review][ceiling]). A slightly better model would not serve the goal anyway: in the team's simulation a real gain of 0.003 lifts the chance of a top-10 place from 0.00% to 0.01% ([team simulation][own]). What can still change that chance is the choice of the two final picks. The final order among honest teams is mostly luck, and luck can only lift a team whose ranking differs from the crowd's. Two picks like everyone's have a chance near zero; two picks that differ from the crowd and from each other have about 1% to 7% if each costs 0.006 of score, with a higher risk of a poor finish ([researcher's simulation][contest]). The best expected place and the best chance of a top-10 place need opposite choices. That choice is the team's, and four questions that only the host can answer stay open.

## How to read the numbers

Every number carries one of five labels. Where a team measurement and a researcher's expectation disagree, the measurement wins.

| Label | Meaning |
|---|---|
| Team measurement | Measured on the 1,146 registry training patients on 1 January 2027. The training data has no trial patients |
| Paper, read in full | Published and read, mostly through a page-reading tool. Check a figure before quoting it elsewhere |
| Abstract only | Only the abstract or a second-hand summary was read |
| Researcher's calculation or simulation | The researcher's own arithmetic, or a test on invented patients; it holds under its assumptions |
| Estimate | A researcher's judgement, with no measurement behind it |

A few terms, once. A patient is **censored** when the record ends before the cancer grows. **Cross-validation** holds out a slice of patients (a **fold**), fits the model on the rest and scores the slice; the team uses 20 folds. A **standard error (SE)** is the typical size of chance variation in a measured number. **Agreement** is the rank correlation between two models: how alike they order the patients, with 1 for the same order. **Spread (SD)** is the typical distance of a number from its average. A **hazard ratio** says how many times faster one group progresses. The **registry** records routine care; the **trial** has fixed rules and a fixed scan calendar. The **compact blend** is the team's model: four rankers on about 60 columns with equal votes, scoring 0.6491 in the folds.

This report builds on two earlier ones and does not repeat them: on why 25 families of model fixes failed ([Survival model drawbacks and fixes][r1]), and on the trial half and the leaderboard ([Trial half evidence and tuning rules][r2]).

## Every tested idea moved the score by less than 0.002

| Lever | What the reviews expected | What the team measured | Honest expectation now |
|---|---|---|---|
| New features: weight, heart rate, ECG, questionnaires, ECOG, adverse events, earlier treatment | 0 to +0.005 each; one up to +0.012 (estimates) | −0.0014 to +0.0007 each; all six together −0.0013 | Zero |
| One strong column among the masked ones | The host wrote that some requested clinical information is in the data under masked names | The strongest of 692 tests is weaker than chance alone gives | Zero |
| Different model families | 0.000 to +0.002 (estimate) | NVIDIA Kumo +0.0015; three other pretrained models −0.003 to +0.002 | Zero |
| Tricks from past survival contests | −0.003 to +0.003 (estimate) | Stopped: the trick's core model is 0.010 to 0.022 worse where it should be better | Zero |
| Robust training for the registry-to-trial shift | Probably zero; −0.010 to +0.006 (estimates) | Not measurable on trial patients; stand-in tests −0.009 to +0.002 | Zero; the value is insurance |
| Use of the unlabeled trial rows | 0 to +0.003 on the trial half (estimate) | Self-training +0.002 (SE 0.002) | Zero; the value is insurance |
| Choice of the two final picks | Top-10 chance from about 0% up to 1% to 7% (simulations) | Existing pairs differ by a spread of 0.002 to 0.011 | The one lever with a visible effect on a top-10 chance |

Sources: [team measurements][own] and the nine reviews cited in the sections below. The bar for every team test was a gain of at least 0.003 and 2 standard errors, with no loss on seven held-out patient groups. Nothing reached it. Other teams report the same ceiling on the forum: 0.65 to 0.66 in cross-validation and 0.69 to 0.71 on the public board ([team note][own]).

## Most of the limit is the data, not the methods

Published work puts the ceiling where we already are. The one clinical-only model for this drug class that was tested on patients from another source reaches 0.63 to 0.65 ([abstract only](https://doi.org/10.64898/2026.02.24.26346242)). Nine older survival models for metastatic breast cancer scored 0.50 to 0.63 on an outside registry ([paper, read in full](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0093755)). The published 0.71 to 0.74 were scored on the models' own patients, start the clock at the first day of treatment, and lean on information that is missing or masked here ([researcher's review][ceiling]).

Our clock starts at day 99. Patients who progress earlier are the easiest to rank, and they are outside our task; the host's own model on similar patients falls from 0.728 at 6 months to 0.664 at 36 months ([paper, read in an earlier review](https://www.novartis.com/sites/novartis_de/files/Merzhevich-ML-Prediction-of-OS-PFS-in-aBC-2025.pdf)). Late gains are also expensive: moving from 0.65 to 0.70 needs about twice as much explained risk, and no known clinical factor is that large ([researcher's calculation][ceiling]). The same researcher puts the room left at +0.01 to +0.02 and is about 80% sure the registry score cannot pass 0.68 with these columns. That is an estimate, and the team's tests found none of that room.

The team looked for it directly. Each of the 627 columns, and "value missing" where a column has gaps, was tested against what the compact blend leaves unexplained: 692 tests. The strongest signal was 2.63 standard errors from zero; chance alone gives 2.95 in the middle case ([team measurement][own]). No single column, masked or not, adds anything on registry patients.

A second measurement shows what kind of limit this is. Where one patient progressed and the other had not yet (57% of pairs), the blend is right 69% of the time. Where both progressed (43% of pairs), it is right 59% of the time ([team measurement][own]). The columns say fairly well who progresses at all, and almost nothing about who progresses first.

The public board shows our trial half near 0.74 and our registry half near 0.65 ([team measurement][own]). This does not mean more can be learned: a more mixed trial population, shorter follow-up and cleaner recording can lift the same model by 0.03 to 0.12 ([researcher's simulation][ceiling]). What would truly lift the score is information the data does not hold, and the host has said no data will be added ([team note][own]).

## New features point the right way and are too small

The reviews proposed six feature ideas strong enough to test. Each was added to the compact blend. ECOG is a doctor's rating of how active a patient is, from 0 (fully active) upward.

| Idea | Published evidence | Expected gain (estimate) | Measured gain (SE) | Folds won of 20 |
|---|---|---|---|---|
| Weight change, day 1 to day 85 | Weight loss at 3 months predicts death in other cancers, hazard ratio 1.55 to 2.20 ([abstract only](https://pubmed.ncbi.nlm.nih.gov/39961338/)) | 0 to +0.005 | +0.0007 (0.0005) | 10 |
| Heart rate at fixed days | Predicts death, about +10% per 5 beats a minute ([abstract only](https://pmc.ncbi.nlm.nih.gov/articles/PMC7540544)) | 0 to +0.003 | −0.0014 (0.0008) | 9 |
| Timing of earlier drug therapy | Relapse soon after earlier hormone therapy: hazard ratio 1.6 to 2.35 ([papers read in an earlier review][ceiling]) | up to +0.012 | −0.0006 (0.0006) | 9 |
| One combined questionnaire score | The best single scale scores 0.55 alone ([paper, read in full](https://pmc.ncbi.nlm.nih.gov/articles/PMC8265347)) | +0.002 to +0.005 | +0.0001 (0.0009) | 13 |
| Steadier ECOG (mean of readings) | ECOG scores 0.54 alone; raters agree only moderately ([abstract only](https://pubmed.ncbi.nlm.nih.gov/31900613/)) | 0 to +0.002 | −0.0012 (0.0003) | 5 |
| Any serious adverse event | An early hospital stay predicts death in other cancers, hazard ratio 1.25 ([news report](https://www.healio.com/news/hematology-oncology/20260420/acute-care-use-early-in-cancer-clinical-trials-a-marker-for-worse-prognosis)) | +0.002 to +0.008 | +0.0002 (0.0001) | 10 |
| All six together | | | −0.0013 (0.0013) | 10 |

Measured figures: [team measurement][own]. Expected gains: the reviews on [vitals][vitals], [the ceiling][ceiling], [questionnaires and ECOG][pro] and [adverse events][ae].

None passes. The best, weight change, reaches a quarter of the bar. Weight loss and a faster heart rate do lean the way the literature says, each about 1.8 to 1.9 standard errors from zero before the fold test ([team measurement][own]). The direction is real; the size is too small to move a ranking.

Other ideas have strong published evidence of no effect and were not worth a test. Body mass index does not predict progression: hazard ratios of 0.88 to 1.05 in a registry of 1,456 patients ([paper, read in full](https://pmc.ncbi.nlm.nih.gov/articles/PMC10787675/)). The ECG change under this drug follows the drug's blood level, and blood level has no link to progression from week 12 on: hazard ratio 0.979 per 100 ng/mL, range 0.939 to 1.022 ([paper, read in full](https://link.springer.com/article/10.1007/s40262-023-01338-z)).

Two limits apply. The earlier-therapy test used the timing of any earlier drug, because the drug-class column is a numbered code; the published definition cannot be rebuilt without giving a masked code a meaning, which the host has ruled out ([team note][own]). And every measurement is on registry patients. The researcher expects questionnaire scores to matter more on the trial half, where nearly every patient fills in the forms ([questionnaire review][pro]). That cannot be tested.

## New model families and contest tricks return the same ranking

A new model helps a blend only if it is about as good and orders patients differently. The literature offers no such model. Across 34 data sets no model beats a plain Cox model (the standard survival model, one weight per column) on the C-index ([paper, read in full](https://arxiv.org/html/2406.04098v2)), and the newest pretrained survival model only matches Cox under 1,000 rows ([paper, read in full](https://arxiv.org/html/2610.22242v1)). To agree with our blend at 0.80, a new voter must agree with each current member at about 0.77 or less, while the members agree with each other at 0.87 to 0.95 ([researcher's calculation][families]). The team's test fits this: NVIDIA's Kumo model scores 0.6481 alone, agrees with the blend at 0.95, and adds +0.0015 (SE 0.0014) at half weight, against +0.0006 for a plain control ([team measurement][own]). The researcher is about 80% sure that no untested family adds 0.005, and names one cheap screen that is left: a small neural network with a Cox loss, with about a 1-in-10 chance of +0.005 (estimate; [model families][families]).

The closest past contest, a 2025 Kaggle survival competition, was won with a two-part score: one model for "does the event happen", one for "how early, among those who have it". All six top teams used it. It was worth about +0.011 to +0.014 there by the authors' own uncontrolled figures, and three of those teams tie it to the way that contest's synthetic data was made ([forum write-ups, read in full](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566550)). The team set a stop rule first: build it only if a model trained on progressed patients beats the blend by 0.01 on pairs where both progressed. Those models scored 0.571 and 0.583 against 0.593 for the blend, so the idea stopped ([team measurement][own]).

Of 27 techniques found in past contests, 13 were already tested, 8 partly, and 6 were new; the two-part score was the strongest of the six. The researcher expects −0.002 to +0.002 from each of the others (estimate; [contest tricks][tricks]). No scoring trick exists either: our score is a plain mean of two C-indexes, so only a change of order inside a study counts.

## On the trial half nothing can be measured, so robustness is insurance

No training method has checked evidence of a higher C-index on an unseen population at our size, and several have checked evidence of a loss. Training for the worst subgroup lowered the overall score by 0.007 to 0.03 on three data sets ([paper, read in full](https://arxiv.org/abs/2409.10538)). Keeping only "causal" columns, the ones expected to hold up in a new population, never beat using all columns in 16 tasks ([paper, first part read](https://arxiv.org/abs/2402.09891)). The team's stand-in tests agree: self-training +0.002 (SE 0.002), weighting toward similar patients −0.003, rescaling each column to the held-out group −0.009 ([team measurement][own]).

The unlabeled trial rows add almost nothing for a plain reason. Our score is computed inside each study. Shifting a column's level for a whole study moves every patient alike and changes no order, and that shift is what most published methods correct. In a test on invented patients, no method moved the trial score by more than 0.001 once counts were entered on a log scale. The researcher expects 0 to +0.003 on the trial half and is about 75% sure that nothing gives more than +0.005 (reasoning, simulation and estimate; [unlabeled-rows review][unlabeled]).

The reviews do support keeping some columns out of the trial model, because they mean different things in the two studies. In routine care an early dose cut marks a frailer patient: the hazard ratio for death is 1.38 when the clock starts at week 12, while the same data without that start make dose cuts look protective at 0.53 ([paper, read in full](https://doi.org/10.1038/s44276-024-00108-z)). The registry of this drug records a stop for side effects in 1.2% of patients and a trial of the same drug in 16.3% ([registry paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/) and [trial paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/), both read in full). The team already leaves these columns out of the trial model.

Four insurance steps remain. None is expected to add score; each guards against a rare loss. A check inside the notebook can switch off a column whose spread in the trial rows is far from its registry spread; it is worth +0.003 to +0.007 only if a raw count with unrelated variation sits in the trial model ([researcher's simulation][unlabeled]). Questionnaire scores can enter only through weights fitted on patients who have them, with no "form missing" signal ([questionnaire review][pro]). Repeated measurements can be built from fixed days only, never a maximum, slope or count, which grow with the number of visits ([vitals review][vitals]). Rarely filled columns can be scaled by their observed values: −0.003 to +0.006, with zero most likely (estimate; [shift review][shift]). The researchers did not see the project's code, so the team must check which of these apply.

## A top-10 place needs picks that differ from the crowd and from each other

One score on 373 patients, the size of the final registry set, has a spread of 0.016 ([team measurement][own]). Most of that luck is shared: it comes from which patients are in the final set, and it moves all honest models up or down together without changing their order. The order is decided by each team's own part: the places where its ranking differs from the crowd's. The team measured its size. A pick that agrees with the crowd at 0.95 ends within about ±0.006 of it, at 0.80 within ±0.012, and at 0.60 within ±0.017 ([team measurement][own], assumed to hold for trial patients too).

The tenth place lies far out: 0.026 above the typical honest score in the team's assumed field, and 0.016 to 0.021 in the researcher's fields. This "line" is the most important unknown, because nobody knows how many rivals are bold or truly better. A pick's chance is the chance that its own part clears the line plus its cost ([researcher's calculation][contest]). The table shows the team's simulation; a researcher rebuilt it in separate code and got the same figures.

| Our two final picks | Top 10 | Top 100 | Top 500 |
|---|---|---|---|
| Two picks like everyone's | 0.00% | 0.4% | 8% |
| The same, with the model improved by 0.003 | 0.01% | 1.8% | 19% |
| One alike, one different (agreement 0.80, costs 0.003) | 0.7% | 5% | 21% |
| Two different (agreement 0.80, cost 0.003 each) | 1.4% | 10% | 28% |
| Two very different (agreement 0.60, cost 0.008 each) | 4% | 14% | 28% |
| Two very different that cost nothing | 12% | 30% | 50% |

Source: [team simulation][own], with an assumed field of 3,000 alike teams, 1,600 looser ones and 350 teams that fit their picks to the public board.

Theory points the same way. When fewer than half of the entrants win, more spread of one's own and less agreement with the others raise the chance of winning ([abstract only](https://doi.org/10.1287/opre.1030.0098)). In a simulated forecasting contest of 300 entrants, the winner is most often about the 100th most accurate, because the best entrants give nearly the same answers and count as one ([paper, read in full](https://arxiv.org/abs/1903.02131)).

The simulations add four conditions ([researcher's simulation][contest]). The difference must be our own: a member of a group of 100 near-copies has a chance of 0.06% to 0.12%, against 0.4% to 0.6% for an ordinary independent team. It must be a second signal, not noise: random change costs two to three times more score than its spread is worth. The two picks should be unrelated: in the friendliest field and at no cost, two unrelated bold picks reach 18.6%, and one bold plus one ordinary pick 10.2%. And the two bets must not be averaged into one pick, which drops that case to 3.4%.

The price is a worse typical finish. Two bold picks that each cost 0.006 end below the middle of the field 48% of the time, and 71% of the time at 0.012 each ([researcher's calculation][contest]). The researcher found no rule against choosing picks for their spread, but could not read Kaggle's own pages, so that finding is second-hand.

## Decisions for the team

### 1. Which aim: best expected place, or best chance of a top-10 place?

| | Aim A: best expected place | Aim B: best chance of a top-10 place |
|---|---|---|
| What the picks look like | Close to the best-tested model; blends of models; one safe pick | Each pick agrees with the crowd at 0.80 or less; the two are unrelated and not averaged |
| What it gains | A finish in the honest middle or better | Top-10 chance of about 1% to 7% if each pick costs 0.006; 3% to 19% only if they cost nothing |
| What it risks | Top-10 chance of 0.0% to 0.8% | A finish below the middle of the field in 48% of cases at that cost; the cost cannot be measured on the trial half |

Figures are [researcher's simulations][contest]. The evidence on direction is strong: theory and two separate simulations agree that the two aims need opposite spread. The evidence on size is weak to medium, because it rests on an unknown line, an assumed field, and a spread rule measured only on registry patients. For a top-10 goal the evidence says aim B is the only road with a visible chance, and that this chance stays at a few in a hundred.

### 2. Which pair of existing submissions fits each aim?

| Pair | Agreement, registry half / trial half | Spread of their difference in final score | Gain from "better of two" if both are equally good |
|---|---|---|---|
| Versions 14 and 12 (the settled picks) | 0.91 / 1.00 | 0.005 | +0.002 |
| Versions 15 and 9 or 11 | 0.91 / 0.83 | 0.010 | +0.004 |
| Versions 3 and 9 or 11 | 0.84 / 0.83 | 0.011 | +0.004 |
| Versions 3 and 15 | 0.99 / 1.00 | 0.002 | +0.001 |

Source: [team measurement][own], all on registry patients. Version 3 is the compact blend in both halves; versions 9 and 11 are our copy of a public recipe in both halves. Versions 12 and 14 share a half-and-half trial mix and differ in the registry half (recipe against three quarters compact). Version 15 has the registry half of version 14 and a compact trial half.

For aim A the settled pair fits: it covers both readings of the registry half and keeps one trial half ([Trial half evidence and tuning rules][r2]). For aim B the pairs that differ in both halves fit better, with about twice the spread. The step is small, for two reasons. First, the table shows how far the picks are from each other; nobody has measured how far each is from the crowd. Second, this report's own reading is that the shelf holds one differing bet, not two: versions 9 and 11 follow a public recipe that many teams share, the compact blend is the pick that differs from it, and versions 3 and 15 are the same bet twice. By the researcher's look-up table, one pick at agreement 0.80 has a chance of 1.6% to 9.3% if it costs nothing and 0.4% to 3.4% if it costs 0.006 ([researcher's calculation][contest]). Whether the compact blend costs or gains against the recipe is open: our folds say it is 0.016 better on registry patients, while the public board puts the recipe ahead by 0.012, about one standard error of a board score ([team measurement][own]). So the evidence points to the wider pairs for aim B, with medium confidence on direction and low confidence on size. The measurement below says which wider pair. One measurement that needs no submission would sharpen it: the agreement of each candidate with a stand-in for the crowd, on our folds.

**A later team measurement says which pair is expected to end higher** ([team simulation][own], `research/sims/pick_pairs.py`, run after the table above was written). The table above asks how far two picks are apart and treats them as equally good. This one uses what is known about each half.

- Registry halves can be tested. Our folds (1,146 patients) put the recipe 0.016 behind the compact blend; the public board (about 201 patients) puts it 0.015 ahead. Weighted by sample size, the recipe is expected to be 0.012 behind, which is about 0.006 on the whole score. The chance that it is truly better is about 4%; the chance that it wins on the 373 final patients is about 20%.
- Trial halves cannot be tested. The only evidence is the public board on about 121 patients, where the recipe is 0.009 ahead of the compact blend with a standard error of 0.023.

| Pair | What the second pick insures against | Expected final score of the better pick, against version 3 alone | The same if mixing two trial models gives no bonus | The same if the public board is right about registry patients | Spread between the two |
|---|---|---|---|---|---|
| Versions 8 and 15 (3 and 8 is the same within 0.0001) | The trial half: recipe or compact blend | +0.0049 | +0.0049 | +0.0049 | 0.011 |
| Versions 8 and 14 | The trial half: recipe or half and half | +0.0046 | +0.0033 | +0.0046 | 0.006 |
| Versions 12 and 14 (the settled picks) | The registry half: recipe or mostly compact | +0.0037 | +0.0012 | +0.0118 | 0.006 |
| Versions 9 and 12 (Kaggle's choice if nothing is ticked; version 11 may stand in for 9) | Nothing in the registry half | −0.0014 | −0.0027 | +0.0118 | 0.005 |

Version 8 is the compact blend for registry patients and the recipe for trial patients (public score 0.699). The inputs for the trial half are assumptions: true gaps between trial halves of about 0.015, and a half-and-half mix that is 0.005 above the midpoint of its parts, as it is on registry patients.

This changes the reading of the first table in one way. The wider pairs that use the recipe for registry patients (versions 9 or 11) pay for their spread with an expected loss of about 0.006 in that pick. A pair that keeps the compact-type registry half in both picks and splits the trial half has the same spread without that loss. Against the settled pair it is expected to end 0.001 to 0.004 higher, and about 0.007 lower in the less likely case that the public board is right about registry patients. These gaps are small and rest on assumptions about trial patients that cannot be checked.

### 3. Spend new submissions on picks built to differ from the field?

One option is to spend none and choose from the shelf, which leaves the top-10 chance where decision 2 puts it. The other is to build one or two new picks that pass the researcher's bar: agreement with the crowd of 0.80 or less, a cost of at most 0.006, and own parts that are unrelated to each other ([researcher's calculation][contest]). If two such picks exist, the researcher's simulations give about 1% to 7%; the team's own gives 1.4% at agreement 0.80 and a cost of 0.003 each.

The risk is that such picks may not exist. About 180 tested changes found no second signal that is as good and orders patients differently. The most different honest models the team measured are extra trees alone (agreement 0.91, 0.004 worse), the all-columns blend (0.91, 0.010 worse) and the recipe (0.84, 0.016 worse), all in registry C-index ([team measurement][own]). Difference and cost rise together. The reviews offer a different reading at a bounded but unmeasured cost only on the trial half. One example is a hand-set sign for "drug permanently stopped by day 99": −0.005 to +0.010 on the trial half, with the researcher 65% to 75% sure of the direction (estimate; [adverse events][ae]). Nobody has measured how much such a change moves the ranking. So the evidence is strong that this is the only lever for a top-10 chance, and weak that a cheap enough candidate can be found. Each new pick also uses submissions and raises the chance of a low finish.

### 4. Questions only the host can answer

| Question | Why it matters | What the notes found |
|---|---|---|
| Is rebuilding the public patients' order from leaderboard scores allowed? | If the host removes such entries, every clean team moves up; if it is allowed, rivals who use it may raise the line | No host reply by 1 January. In past contests, fitting to public rows failed on the final board ([researcher's review][contest]). The team has excluded it, and this report does not reopen that |
| May outside patient data with access terms be used? | It is the only source of new information | No host reply. The earlier report expects little from the one candidate even if allowed ([Trial half evidence and tuning rules][r2]) |
| Does a sign fitted by the data on a masked questionnaire score count as decoding? | It decides whether the questionnaire design for the trial half may be used | The researcher reads it as allowed, because no score is named; the host decides ([questionnaire review][pro]). Measured value on registry patients: +0.0001 |
| May statistics of the hidden rows be computed at run time? | The insurance check in the notebook needs it | A general ruling accepts unsupervised use of test features; a later, more exact question had no reply ([contest tricks][tricks]) |

### 5. Smaller decisions

Two smaller choices follow. One is whether to run the last cheap model screens; the team decided on 1 January to run them, although the researchers are about 80% sure that none is worth +0.005. The other is whether to add the insurance steps to the trial model; they guard against rare losses of up to 0.007, and they mean new notebook versions and new submissions. One step is not open: whatever the pair, it must be ticked by hand before 18 March 2027. If nothing is ticked, Kaggle takes the two best public scores, versions 12 and 9 or 11, which share a registry half ([project report][project]).

## Conclusion

The ceiling has a second face. Good models agree because they are good, so a ranking that is both different and cheap is as scarce as a better one. The search for bold picks is therefore a search for a second reading of the data, and the reviews point only to the trial half, where cost cannot be measured and a choice rests on reasons, not scores.

The question has changed from "how do we score higher" to "how different are we from the crowd, and what does that cost". The team's own compact blend may already be its differing bet, because much of the crowd follows a public recipe and the public board. The cheapest next step is a measurement, not a submission.

[own]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/own_measurements.md
[ceiling]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/information_ceiling.md
[vitals]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/vitals_weight_ecg_signals.md
[pro]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/pro_and_ecog_trajectories.md
[ae]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/adverse_events_and_dose_changes.md
[families]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/different_model_families.md
[tricks]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/competition_winning_tricks.md
[shift]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/invariance_and_missingness_shift.md
[unlabeled]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/unlabeled_target_rows.md
[contest]: ../research_notes/Levers%20beyond%20the%20model%20ceiling/contest_strategy_top_k.md
[r1]: Survival%20model%20drawbacks%20and%20fixes.md
[r2]: Trial%20half%20evidence%20and%20tuning%20rules.md
[project]: ../REPORT.md
