# 11. Discussion digest

All 105 threads were read on 27 December 2026 with the Kaggle command line tool. Newer threads and replies were added on 28 December, up to 10:00 UTC. Host replies were read in full. In the threads added on 27 December, replies from other participants were cut to about 200 characters. Thread links have the form `https://www.kaggle.com/competitions/novartis-breastcancer/discussion/<number>`.

## New on 28 December

The host has not replied in any thread since 23 December.

| Topic | What it says | What we do |
|---|---|---|
| 773131 | Many suspect a fault in the hidden trial files. Scores of 0.80 or more need at least 0.94 on the trial half, and six teams jumped by 0.04 to 0.07 within one to three submissions. One participant announces a public notebook above 0.76 for 29 December, calls its source a data leak, and warns against climbing the leaderboard with it. Later the same person wrote that it needs a self-trained model and works better the more that model overfits the leaderboard, which sounds more like a leaderboard trick than a data fault | We do not use it, and wait for the host |
| 773131 | Checks by participants: no dated record after day 99 in the eight hidden tables, and ranking trial patients by low side-effect and medication totals lowered a score from 0.71 to 0.65 | Two explanations less, if correct. Records without a date and the row order are still open |
| 773109, 772402, 773217 | Requests to the host: confirm the day-99 cutoff and the row order in the hidden files, and say whether scores would be recomputed | Not answered |
| 773337 | Three rule questions: totals over masked codes, AI coding tools, day-99 cutoff | Overlaps with our open questions. Not answered |
| 771706, 773131 | Clean models, cross-validation and leaderboard: 0.630 and 0.70; 0.640 and 0.70; 0.659 and 0.71; 0.661 and 0.71. One team went from 0.63 to 0.655 and stayed at 0.70 | Better registry models hardly move the leaderboard |
| 771706 | A team tried two outside groups of patients. Most of the gain there came from columns that are masked or missing here | Low hopes for outside data |
| 772003 | Participants say that Kaggle ranks by the unrounded score. Our own place moved by 488 while the printed score stayed at 0.69 | We read our place after each submission |
| 772867, 773131 | Another reading of the two halves with constant predictions: trial 0.740, registry 0.660 | In line with earlier readings |

## What the host has ruled

The host has replied in seven threads. Every ruling ends with "the final assessment is made by the Sponsor" or similar.

| Topic | Ruling, in our words |
|---|---|
| 769535 | An event is progression or death from any cause, whichever is first. The trial usually uses RECIST 1.1 at planned visits; in routine care the doctor judges. The censoring date "should be" the last follow-up, still to be confirmed |
| 769664 | Some tumour marker, lab or first-response information is in the data but masked. No further data will come |
| 769748 | Any attempt to de-anonymise is prohibited. The data may resemble published studies, from Novartis or others |
| 769844 | External data must be open to everyone at no cost and allow the sponsor's internal use. Advised against: non-commercial licences. Generally fine: published literature and digitised curves, with citation. Generally not fine: controlled-access data |
| 771221 | Unsupervised use of test features and pseudo-labels is generally acceptable if it all runs inside the notebook, with no manual labels, and is reproducible |
| 771591 | Masked columns must stay masked. Ordinary feature engineering is fine. If unsure, contact them before using an approach |
| 769636 | Government officials may take part but cannot receive a prize. The rules define the term |

## Rule questions the host has not answered

| Question | Topics | What we do meanwhile |
|---|---|---|
| May cloud AI assistants read patient-level data? Does the ban on private code sharing cover them? | 769986, 770031, 770555, 770703, 771088, 772695, 773337 | Scripts print totals only |
| Are submissions with a constant value for one study allowed, to read the other half's score? | 772098, 772605 | Do not send one until answered |
| May masked codes be combined into groups, or counted? | 770205, 771591, 771737, 773337 | No groups. We only count how many `METALOC` codes are set |
| May outside patient data be stacked with competition data? | 771698, 772050 | We use none |
| Are published hazard ratios fine as priors on documented columns? | 771591 | We no longer use them |
| May TabPFN v2 (not 2.5) be used under its attribution licence? | 770031, 770482, 772405 | Not used |
| May a final entry contain other people's Apache 2.0 notebook code? | 771932 | We use none |

## What other teams measured

These are self-reported and not checked by us.

| Finding | Topic | What we take from it |
|---|---|---|
| Picking the best 4 of 80 columns of random numbers raised cross-validation by 0.009 to 0.011. Picking again inside each fold removed the gain | 772146 | Any feature selection must happen inside the folds |
| The SD of a paired difference between two feature sets is about 0.007 | 772391 | Most reported gains are ties |
| Three teams saw cross-validation and leaderboard move in opposite directions | 770836, 771639, 771733 | Registry gains say little about the total score |
| Slopes, ECG trends, questionnaire changes and visit counts gave no gain over simple summaries | 772391 | Keep the features simple |
| Dropping vital signs helped both Cox and boosted trees in one team's tests; another team saw almost no effect | 770214 | Test our `vitals` block early |
| A Student-t survival model beat Cox by about 0.002 and boosted trees by 0.005 to 0.007 (best single model 0.6545) | 769858 | Tested on 27 December: no gain on our data |
| Boosting on top of a linear model beat boosting alone (0.6536 against 0.6494) | 769858 | Tested on 27 December: no gain on our data |
| The best single model for one team was boosted trees of depth 1, so with no interactions | 770786 | Supports shallow trees |
| 524 of 1,146 training patients have no prior medication record. Among patients who relapsed, 109 have no prior systemic therapy recorded | 771332 | An empty table may mean "not recorded", not "never treated" |
| Finer classes of hormone therapy resistance did not beat a simple split; the middle class has only 9 patients | 770959 | Do not split small groups |

## Question to post to the host

The host asks teams to check before using an unclear approach. A draft you can edit and post:

> Hello Novartis team, three yes/no questions so that we stay inside the rules:
>
> 1. May we use hazard ratios from published papers, with citation, as starting values for the weights of documented (not masked) columns, such as ECOG or grade?
> 2. May a cloud-based AI coding assistant see aggregate statistics from the competition data? May it see patient-level rows?
> 3. Is a submission with a constant prediction for one study acceptable, if the daily limit is respected?
>
> Thank you.
