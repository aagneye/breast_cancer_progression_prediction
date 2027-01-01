# Contest strategy for a top-10 finish when the final ranking is mostly noise

Written 1 Jan 2027. This note goes beyond `research/literature/09_leaderboard_noise.md`, `research/research_notes/Trial half evidence and tuning rules/leaderboard_feedback_rules.md` and the section "What a top-10 finish would take" in `research/REPORT.md`. It does not repeat them. Those texts mostly answer "how do we get the best expected score". This note answers "how do we get the best chance of a top-10 place". The two answers differ.

**How to read the labels**
- **[V]** verified: I read the source text itself (full text, or the section cited).
- **[V, abstract]**: I read the abstract on the publisher, university or RePEc page. The full text is behind a paywall.
- **[U]** unverified: a search-result summary, a second-hand description, or memory. The kind is stated.
- **[Calc]**: my own number. **[Inf]**: my reasoning. **[Assumption]**: an input I chose.
- Sources are paraphrased, not quoted.

**Terms and units**
- **Shared part and own part.** A team's final score is skill plus luck. Part of the luck is shared by all honest models: it depends on which patients landed in the final set, and it moves everyone up or down together. It does not change the order. The rest is the team's **own part**: it comes from the places where the team ranks patients differently from the field. Only the own part decides the order.
- **Agreement**: rank correlation between a pick and the field's typical honest model.
- **Own SD**: spread of the own part. From `exp39.py` (factor 0.026) and the simulation in note 09 (factor 0.027): own SD = 0.027 x sqrt(1 - agreement), in score units. That is 0.006 at agreement 0.95, 0.0085 at 0.90, 0.012 at 0.80, 0.015 at 0.70, 0.017 at 0.60. [Calc, taken from those two sources]
- **s**: own SD of an ordinary honest pick, about 0.006 (agreement 0.95). **m**: a pick's own SD as a multiple of s. **d**: a pick's true edge over the typical honest model, in units of s. **Cost**: a negative edge.
- **Line**: how far above the typical honest score the 10th place ends. **r**: correlation between the own parts of our two picks.
- **Ordinary pick**: m = 1. **Bold pick**: m of 2 or more (agreement 0.80 or lower).
- **Cluster**: teams whose picks are near-copies of one another, for example forks of one public notebook.

**Bottom line**
1. Theory is clear on the direction. When fewer than half of the entrants "win", a contestant below the winning line gains from more own spread and less correlation with the field. A contestant above the line gains from less spread. With 10 winners among about 5,300, almost every team is below the line.
2. One formula covers it: chance of top 10 for one pick is about 1 - Phi((line + cost) / own SD). One extra unit of own SD is worth as many units of expected score as the pick sits SDs below the line, which is 2.5 to 4 here. So spread is worth far more than small model gains.
3. The spread must be our own. A bet that hundreds of rivals also make is a shared shock, not own spread. A member of a 100-team cluster has a lower chance than an ordinary independent team.
4. Pure noise does not pay. A random deviation costs more expected score than its spread is worth. The deviation must be a different signal that is about as good.
5. The two picks should be two different bold bets with unrelated own parts. Unrelated is enough; opposite bets add almost nothing more. One ordinary plus one bold pick gives about half the chance of two bold ones.
6. In past "lottery" competitions the final top 10 came from far down the public board, and none of them from its top. Their models were honest and often plain. Teams that fitted the public rows fell.
7. No rule limits bold final picks. Leaderboard probing is judged by each host, and our host can disqualify what it finds unfair.
8. Realistic size: two ordinary picks have a chance of 0.0% to 0.8%. Two unrelated bold picks (agreement 0.80) have 3% to 19% if they cost nothing, and about 1% to 7% if each costs 0.006. The numbers depend most on one unknown, the line.

---

## 1. Contest theory: when only the top few of many win, how should variance and correlation with the field be chosen?

### Takeaway
More own variance and less correlation with the field raise the chance of winning for a contestant whose expected result lies below the winning line, and lower it for one above the line. This holds in operations research, economics and forecasting. The field of study that comes closest to our case, betting pools with thousands of entrants, adds one thing: what pays is not risk as such but being right where the crowd is not.

### Cited Findings
**Operations research**
- **Gaba, Tsetlin and Winkler (2004).** Contests with a fixed share of winners, decided by relative performance. Performances follow a joint normal model. One contestant can change the variability of their own performance and its correlation with the others. If the share of winners is below one half, more variability and lower correlation raise the chance of winning. Above one half the opposite holds. The chance can change by a large amount. If all contestants can make these changes, the riskier choice (few winners) or the safer choice (many winners) is the dominant best response. The school's summary says contestants should break away from the herd when winners are few. [V, abstract] — [RePEc](https://ideas.repec.org/a/inm/oropre/v52y2004i3p384-395.html), [INSEAD page](https://www.insead.edu/faculty-research/publications/journal-articles/modifying-variability-and-correlations-winner-take), [DOI](https://doi.org/10.1287/opre.1030.0098)
- **Tsetlin, Gaba and Winkler (2004).** Choice of variability against fixed and uncertain targets, in one round and several rounds, with and without handicaps. A contestant in a weak position (low mean, high handicap, poor earlier rounds) should maximise variability. One in a strong position should minimise it. In some settings only the two extremes are optimal. In others a middle level is best, when the contestant is neither very weak nor very strong. [V, abstract] — [Duke record](https://scholars.duke.edu/publication/806465), [DOI](https://doi.org/10.1023/B:RISK.0000038941.44379.82)

**Economics of tournaments**
- **More rivals, more risk.** In a model where players choose a risk level, equilibrium risk rises with the number of players: from 0.25 with 2 players to 0.39 with 10 in a lottery-type contest, and from 0.449 to 0.625 when the best result wins for sure. In the laboratory (178 subjects), groups of 8 took more risk than groups of 2 (p = 0.044), almost entirely in the "best result wins for sure" setting (51 against 38 on a 100-point scale). The same paper restates two older results: with few winners equilibrium risk is high, and in a sequential tournament leaders choose low risk and laggards high risk (Bronars 1987). [V] — [Games 2018, 9(3), 72](https://www.mdpi.com/2073-4336/9/3/72)
- **Risk can be overdone.** In Hvide's model ordinary tournament prizes push agents to take maximal risk and cut effort. Kräkel shows that in an uneven tournament the weaker player may prefer low risk and the stronger one high risk, so "underdog gambles" is not a law. [U, search summaries] — [Hvide 2002](https://www.journals.uchicago.edu/doi/10.1086/342041), [Kräkel](https://epub.ub.uni-muenchen.de/13352/1/200.pdf)
- **Dynamic version.** In a two-player race with a free choice of variance, patient players play safe when far enough ahead and take risks when far enough behind. [U, abstract seen in search] — [Anderson & Cabral, CEPR DP4249](https://cepr.org/publications/DP4249)
- **Selective contests.** With a fixed number of equal prizes, adding contestants raises the spread and the skew of chosen performance. Strategic risk-taking also makes the winner less likely to be the best candidate. [U, abstracts seen in search] — [Fang & Noe record](https://econbiz.de/Record/skewing-the-odds-strategic-risk-taking-in-contests-noe-thomas/10011426331), [Fang & Noe 2018](https://fass.nus.edu.sg/ecs/wp-content/uploads/sites/4/2020/06/18-08-15.pdf)

**Forecasting tournaments**
- **Competition makes forecasters exaggerate.** When forecasters care about beating each other and not only about their own score, they report more extreme probabilities than they believe. [V for this description, in Witkowski et al.; the paper itself U] — [Lichtendahl & Winkler 2007](https://ideas.repec.org/a/inm/ormnsc/v53y2007i11p1745-1755.html)
- **They exaggerate what only they know.** In a winner-take-all contest with one public and one private signal per forecaster, forecasters overweight the private signal. The average of such "gamed" forecasts is more accurate than the average of honest ones. [V for this description, in Witkowski et al.; abstract U] — [Lichtendahl, Grushka-Cockayne & Pfeifer 2013](https://ideas.repec.org/a/inm/oropre/v61y2013i6p1383-1398.html)
- **Worked example.** Two forecasters believe 0.8 and 0.9. Reporting honestly, the 0.8 forecaster wins only if the event does not happen, which she gives 20%. Reporting above 0.9, she wins if it happens, which she gives 80%. The paper also cites the winner of Kaggle's 2017 March Madness contest, who modelled both the games and his rivals' likely entries and searched for the entry with the highest chance of a prize (top 5). [V] — [Witkowski et al. 2023, arXiv 2101.01816](https://arxiv.org/abs/2101.01816)
- **The winner is rarely the best.** 300 forecasters, 100 questions, squared-error scoring. Head to head, a forecaster who is 5 points more accurate wins 73% to 78% of the time. But when accuracy ranges from perfect to an error of 0.3, the tournament winner is most often around the 100th most accurate, and the very best never win. The best forecasters make nearly the same forecasts and get nearly the same score, as if they were one entrant. Less accurate ones score worse on average, but some of them err in the lucky direction. The same pattern holds for the top ten finishers. The author calls it a mean-variance trade-off. [V] — [Aldous 2019, arXiv 1903.02131](https://arxiv.org/abs/1903.02131)
- **Numbers for top-k prizes.** Simulation, 100 participants, 30 questions, prizes for the top 5: forecasters who shift their forecasts slightly reach the top 5 about 15% of the time, a perfect forecaster about 10%. With 5 questions and 30 rivals, a perfect forecaster reaches the top 3 in 13.5% of runs, and in 16% to 17% after distorting one or two answers. The effect shrinks as the number of questions grows. Returns to distorting any one question fall quickly. [V] — [Alignment Problems With Current Forecasting Platforms, arXiv 2106.11248](https://arxiv.org/abs/2106.11248)
- **Platforms design against it.** Metaculus pays prize shares in proportion to the square of a total score, not by rank. [U, search summary] — [Metaculus scoring FAQ](https://www.metaculus.com/help/scoring/)

**Betting pools and fantasy sports (thousands of entrants, few prizes)**
- **Pool size decides how contrarian to be.** In a pool, a good score is worthless if most entrants also score well. The best picks are conservative in small pools and contain more upsets in large ones. With one game and a very large pool, the expected return of backing the favourite is a / p and of backing the underdog (1 - a) / (1 - p), where a is the favourite's true chance and p the share of the pool that backs it. So back whichever side the crowd underweights ("bet the edge"). In a real pool of 170,000 entrants the best picks returned 3.4 to 28 times more than random picks, and picking all favourites was among the worst choices. The authors sum up: small pools are about accurate prediction, large pools about avoiding the crowd. [V] — [Clair & Letscher 2007](https://www.stat.berkeley.edu/~aldous/157/Papers/clair.pdf)
- **Several entries, at least one must win.** For entries with jointly normal scores and a winning threshold above every entry's mean, the chance that at least one entry wins rises with each entry's mean, rises with each entry's variance, and falls with the correlation between entries. The authors built entries by maximising the mean under a floor on variance and a cap on overlap with earlier entries. With 100 to 200 entries they reached the top ten several times in contests with thousands of entrants. With a single entry the median result was a total loss. [V] — [Hunter, Vielma & Zaman, arXiv 1604.01455](https://arxiv.org/abs/1604.01455)
- **Model the opponents.** A later study models what rivals will enter and stresses that a player's own entries must not compete with each other. [U, press summary] — [Haugh & Singal 2021](https://imperial.ac.uk/business-school/ib-knowledge/strategy-leadership/how-play-fantasy-sports-strategically-and-win)

**What people actually do in sports and finance**
- Weightlifters just behind the leaders take the most risk; risk rises up to about rank six and falls again further down. [U, abstract seen in search] — [Genakos & Pagliero](https://eprints.lse.ac.uk/28599)
- NBA teams that are behind take more three-point shots. In most cases this lowered their chance to win; it helped only when far behind. [U, abstract seen in search] — [Grund, Höcker & Zimmermann](https://ideas.repec.org/p/iza/izadps/dp4812.html)
- Mutual funds that trail at mid-year raise their volatility more than funds that lead. Later studies are mixed. [U, search summary] — [Brown, Harlow & Starks 1996](https://ideas.repec.org/a/bla/jfinan/v51y1996i1p85-110.html)
- Trailing golfers in match play take more risk. [U, second-hand] — [Ozbeklik & Smith 2017](https://ideas.repec.org/a/eee/corfin/v44y2017icp506-523.html)
- Poker: when several places are paid, a fair gamble lowers a player's expected prize, so most players should be somewhat risk-averse. [U, abstract seen in search] — [Gilbert 2009, arXiv 0911.3100](https://arxiv.org/abs/0911.3100)

### Inferences
- **[Inf] One formula holds all of it.** Let the line be t and a pick's own part be normal with mean d and SD m. Then the chance of clearing the line is 1 - Phi((t - d) / m). More spread helps exactly when t is above d. This is the Gaba and Tsetlin result in one line (my derivation; I could not read their proofs).
- **[Calc] Exchange rate.** The gain from one more unit of m, divided by the gain from one more unit of d, is z = (t - d) / m: the number of own SDs the pick sits below the line. A bolder pick with spread m' and cost c beats the current pick when c is below (t - d) x (m' / m - 1). With the line at 2.6 to 4.3 s (section 3), doubling the own SD is worth giving up 2.6 to 4.3 s of expected score, which is 0.016 to 0.026. At that point the chance is only back where it started, so the cost should be far below it.
- **[Inf] When more variance or less correlation hurts.**
  1. Our true edge puts us above the line (d above t). Then cut spread.
  2. More than half of the field "wins" (a target such as "top three quarters").
  3. The spread is bought with too much expected score (the rule above).
  4. The spread is shared. A bet that many rivals also make moves them with us. It is a cluster shock, not own spread.
  5. The spread is pure noise (next point).
- **[Calc, rough] Pure noise does not pay.** If a pick agrees with the field at rho and the part that differs carries no information, the pick keeps about rho of the field's margin over a coin flip. With a field C near 0.70 the cost is about 0.20 x (1 - rho): 0.020 at agreement 0.90 and 0.040 at 0.80. The break-even costs at a line of 0.016 are 0.007 and 0.016. Noise costs two to three times more than its spread is worth. So the difference must be a different signal of similar quality. This matches Aldous, where noisy forecasters win only because forecast errors cost little in a squared-error score.
- **[Inf] The crowd rule.** From Clair and Letscher and from Lichtendahl et al.: judge a bet by a / p, its chance of being right over the share of rivals who make it. A bet with a 30% chance that 3% of the field makes is worth more for a top-10 place than a bet with a 60% chance that 80% of the field makes. Lean on what only we know or believe, and give it more weight than a score-maximising blend would.
- **[Inf] The sports evidence is a warning.** Players who are behind do take more risk, and it often does not help (NBA). The theory pays only when the extra spread is cheap.

### Gaps
- I could not read the full text of the two Winkler papers (publisher returned an error, no free copy found). The exact conditions of their theorems (equal means, equal correlations) and their worked numbers are not verified.
- Lichtendahl and Winkler 2007 and Lichtendahl et al. 2013 were read only as described in Witkowski et al.
- Most empirical sports and finance papers were seen as abstracts or search summaries.
- I found no paper on contests where the score is a ranking metric on a shared random test set.

---

## 2. Two final picks where the better one counts: how should the pair be chosen?

### Takeaway
Choose two bold picks whose own parts are unrelated. Each pick's chance then almost adds up. Picks with opposite own parts add almost nothing beyond unrelated ones. A safe pick adds almost nothing to the top-10 chance, but it protects the downside. Do not average two bets into one pick.

### Cited Findings
- For several entries with normal scores and a high threshold, good sets have high means, high variances and low pairwise correlation. The chance that at least one of k entries wins lies between kp - (kp)^2 / 2 and kp when entries are nearly independent and each wins with a small chance p. [V] — [Hunter, Vielma & Zaman](https://arxiv.org/abs/1604.01455)
- Multiple entries in betting pools are named as an open problem; k times the best single expected return is an upper bound. [V] — [Clair & Letscher 2007](https://www.stat.berkeley.edu/~aldous/157/Papers/clair.pdf)
- A player's own entries should not compete with each other. [U, press summary] — [Haugh & Singal 2021](https://imperial.ac.uk/business-school/ib-knowledge/strategy-leadership/how-play-fantasy-sports-strategically-and-win)
- In Kaggle's March Madness contest each team hands in up to two entries; the 2017 winner chose his by the chance of a top-5 place, using a model of his rivals' entries. [V, as reported in Witkowski et al.] — [arXiv 2101.01816](https://arxiv.org/abs/2101.01816)
- Kaggle practice (already in our notes): hedge the single largest open question with the second pick. — see `leaderboard_feedback_rules.md`, sections 5 and 6.

### Inferences
**My simulation** [Calc; 2,000 equal rivals, line 2.58 s; script in `contest_strategy_top_k_sims/topk_sim.js`, table T2]

| Our two picks | Chance of top 10 |
|---|---|
| Two ordinary near-copies (r = 0.99) | 0.55% |
| Two ordinary picks, r = 0.9 | 0.77% |
| One ordinary, one bold (m = 2, no cost) | 10.2% |
| Two bold, r = 0.99 | 10.9% |
| Two bold, r = 0.9 | 13.0% |
| Two bold, r = 0.5 | 16.5% |
| **Two bold, r = 0** | **18.6%** |
| Two bold, r = -0.5 | 19.5% |
| Two bold, r = -0.9 | 19.6% |
| Two bold, each costs 1 s (0.006), r = 0 | 7.2% |
| Two half-bold (m = 1.5), no cost, r = 0 | 8.3% |
| Two half-bold, each costs 0.5 s, r = 0 | 4.0% |
| One ordinary, one bold that costs 1 s | 4.1% |

- **[Calc] Correlation between the picks.** From r = 0.9 to r = 0 the chance rises from 13.0% to 18.6%. From 0 to -0.9 it rises by one more point. Aim for r of 0.5 or lower. Opposite bets are not needed.
- **[Calc] Do not average the two bets.** Two unrelated bold bets kept apart: 18.8%. Averaged into one pick (own SD falls to 1.41 s): 3.4%, or 7.1% and 13.3% if averaging adds 0.5 s or 1 s of true score. Our measured blend gains are 0.001 to 0.003 (under 0.5 s). For expected score averaging is right; for a top-10 place it is wrong.
- **[Calc] "One safe, one bold" in numbers.** It keeps the safe pick's floor, because the better pick counts. Its top-10 chance is that of the bold pick alone (10.2% against 18.6% for two bold).
- **[Calc] The downside of two bold picks is small if they are cheap** (normal shortcut, equal field):

| Our two picks | Chance of top 10% | Chance to end below the field's median |
|---|---|---|
| Two ordinary near-copies | 10% | 50% |
| One ordinary, one bold (no cost) | 34% | 25% |
| Two bold, unrelated, no cost | 45% | 25% |
| Two bold, unrelated, each costs 1 s (0.006) | 24% | 48% |
| Two bold, unrelated, each costs 2 s (0.012) | 10% | 71% |

  Two unrelated draws beat one draw almost everywhere. The risk lies in the cost, not in the spread.
- **[Inf] If we had a real edge above the line, the advice flips for spread but not for correlation.** With an edge of 3 s (0.018): near-copies 68%, two ordinary unrelated picks 88%, two bold unrelated picks 82%. Unrelated still helps; bold no longer does.
- **[Inf] Reading of our settled pair (versions 14 and 12).** By `REPORT.md` they share the trial half (agreement 1.00) and agree at 0.91 on the registry half. They were chosen to cover two readings of the registry half, which is sound for expected score. For a top-10 place they are close to one bet, and the registry half of version 12 follows a public recipe, so part of its deviation is shared with that recipe's cluster. Whether to change them is a decision for the team; the test is in section 7.

### Gaps
- I found no published analysis of "pick two, the better counts" for a machine-learning competition. The numbers are mine and rest on normal own parts.
- The simulation gives rivals one pick each. Rivals with two different picks raise the line slightly.
- r between our two picks' own parts has not been measured against the field, only between the picks themselves.

---

## 3. How does the number of competitors interact with noise, and what decides who is in the top 10?

### Takeaway
The number of teams matters little: the line grows only with the square root of the logarithm of the field size. What decides the top 10 is the own part, and above all the rivals with the largest own spread. A small group of bold rivals takes a large share of the top 10 and pushes the line up. Near-copies count as one rival, but a lucky cluster fills the whole top 10 at once.

### Cited Findings
- Finite test sets alone can cause large rank changes while all score changes are small; the meta-analysis of 120 Kaggle competitions left rank changes out for that reason. [V] — [Roelofs et al. 2019](https://papers.nips.cc/paper/9117-a-meta-analysis-of-overfitting-in-machine-learning)
- The best forecasters behave like a single entrant because their forecasts nearly coincide; the winner comes from the many slightly worse and more varied ones. [V] — [Aldous 2019](https://arxiv.org/abs/1903.02131)
- One competition with over six thousand teams: public and private ranks correlate at 0.874 over the whole field, at 0.453 inside the public top 100, and at -0.135 inside a band of 278 teams with nearly equal scores. [V, one author's blog] — [Encinas 2026](https://alanscottencinas.com/kaggle-leaderboard-shakeup/)
- Our own measurement: own SD = 0.027 x sqrt(1 - agreement). A first simulation gave 0.00% for two ordinary picks and 12% (7% to 21% over four fields) for two very different picks that cost nothing, with the line at 0.026. [V, project files] — `research/REPORT.md`, `research/sims/top_k_chance.py`

### Inferences
**A model to simulate** [Inf]
1. Final score of team i = shared part + a_i + e_i. a_i is true skill relative to the typical honest model. e_i is the own luck, normal with SD s_i.
2. For our own part x, the number of rivals above us is close to Poisson with mean L(x) = sum over groups of n_g x (1 - Phi((x - mu_g) / sd_g)). Each group g has n_g teams, mean mu_g and total SD sd_g (skill spread and own luck together).
3. Chance of top k given x = Poisson chance of at most k - 1 rivals above = sum for j from 0 to k - 1 of exp(-L) x L^j / j!.
4. Chance of top k = average of (3) over x, where x is normal (d, m) for one pick, or the larger of two such draws with correlation r.
5. Shortcut: the line t solves L(t) = k. Then chance = 1 - Phi((t - d) / m) for one pick, and 1 - (1 - p1) x (1 - p2) for two unrelated picks. In my runs the shortcut was within 0.6 percentage points of the full calculation.
6. In an equal field of N teams the line is t = s x Phi^-1(1 - k / N): 2.33 s for N = 1,000, 2.58 s for 2,000, 2.90 s for 5,300, 3.09 s for 10,000. Five times more teams raise the line by a quarter.

**One pick, equal field** [Calc; T1 of the script; columns are the own-SD multiple m]

| Edge d (in s; 1 s = 0.006) | N = 2,000: m = 1 | m = 1.5 | m = 2 | m = 3 | N = 5,300: m = 1 | m = 2 | m = 3 |
|---|---|---|---|---|---|---|---|
| -2 | 0.00% | 0.12% | 1.1% | 6.3% | 0.00% | 0.69% | 5.1% |
| -1 | 0.02% | 0.84% | 3.7% | 11.6% | 0.00% | 2.5% | 9.6% |
| 0 | 0.52% | 4.2% | 9.8% | 19.5% | 0.19% | 7.4% | 16.6% |
| +0.5 | 1.9% | 8.3% | 14.8% | 24.2% | 0.81% | 11.4% | 21.0% |
| +1 | 5.7% | 14.6% | 21.4% | 29.8% | 2.9% | 17.0% | 26.3% |
| +2 | 27.8% | 34.8% | 38.4% | 42.2% | 18.2% | 32.6% | 38.1% |
| +3 | 65.9% | 60.7% | 58.2% | 55.4% | 53.5% | 51.7% | 51.2% |

- **[Calc]** An ordinary pick needs a true edge of about 0.015 to 0.017 over the honest ceiling for an even chance. About 170 variants have not found 0.003.
- **[Calc]** At zero edge, doubling the own SD multiplies the chance by about 20 (N = 2,000) to 40 (N = 5,300). With an edge of +3 s the sign flips and spread hurts.

**Other kinds of rival** [Calc; T3; groups are my Assumptions]

| Field | Line | Expected top-10 places by group | Two ordinary picks | Two bold, no cost | Two bold, each costs 1 s |
|---|---|---|---|---|---|
| A: 2,000 equal teams | 2.58 s | all equal | 0.5% | 18.7% | 7.1% |
| B: 2,000 near the ceiling with a skill spread of 0.5 s, 3,300 weaker | 2.88 s | near-ceiling 9.9 | 0.2% | 14.1% | 5.1% |
| C: B plus 100 bold rivals (own SD 2 s, 0.5 s worse on average) | 3.06 s | near-ceiling 6.2, bold 3.8 | 0.1% | 12.0% | 4.1% |
| D: C plus 30 rivals with a true edge of 2 s | 3.24 s | near-ceiling 3.7, bold 3.1, better 3.2 | 0.06% | 10.0% | 3.3% |
| E: D with 300 bold rivals | 3.53 s | near-ceiling 1.6, bold 6.5, better 1.9 | 0.02% | 7.4% | 2.3% |

  ("Two ordinary picks" is shown for a single ordinary pick; a near-copy adds almost nothing.)
- **[Calc]** 100 bold rivals are 5% of the near-ceiling group and worse on average, yet they take about 4 of the 10 places. 300 take 6 or 7. This is Aldous's paradox in our units.
- **[Calc]** The REPORT's field has 1,600 loose rivals, and its line is 0.026 (4.3 s). With that line the shortcut gives 0.6%, 1.3%, 3.8% and 11.1% for the REPORT's rows 3 to 6, against 0.7%, 1.4%, 4% and 12% reported. Two independent codes agree. The line is the one number that moves everything.

**Look-up table: chance for two unrelated picks of the same kind** [Calc; normal shortcut; `lookup.js`]

| Agreement with the field (own SD) | Line 0.016: cost 0 | cost 0.003 | cost 0.006 | cost 0.010 | Line 0.021: cost 0 | cost 0.006 | Line 0.026: cost 0 | cost 0.006 |
|---|---|---|---|---|---|---|---|---|
| 0.95 (0.006) | 0.8% | 0.2% | 0.0% | 0.0% | 0.05% | 0.0% | 0.0% | 0.0% |
| 0.90 (0.0085) | 6.0% | 2.6% | 1.0% | 0.2% | 1.4% | 0.2% | 0.2% | 0.0% |
| 0.80 (0.012) | 17.7% | 11.2% | 6.7% | 3.1% | 8.0% | 2.5% | 3.1% | 0.8% |
| 0.70 (0.015) | 26.0% | 18.9% | 13.2% | 7.7% | 15.0% | 6.7% | 7.7% | 3.0% |
| 0.60 (0.017) | 31.8% | 24.8% | 18.8% | 12.4% | 20.7% | 11.1% | 12.4% | 6.0% |

  Halve each figure for one such pick next to an ordinary one. The square-root rule overstates the own SD at low agreement (by about 17% at 0.5, see `leaderboard_feedback_rules.md`), so the two bottom rows are somewhat optimistic.

**Clusters of near-copies** [Calc; T4; 40 clusters of 100 teams plus 1,300 independent teams]

| We are | Chance of top 10 |
|---|---|
| An ordinary independent team | 0.4% to 0.6% (0.18% if all 5,300 rivals were independent) |
| A bold independent team (m = 2) | 8.7% to 10.0% |
| A member of one cluster | 0.06% to 0.12% |

- **[Inf]** To reach the top 10 we must beat every large cluster outright and all but nine of the independent teams. Clusters make the field smaller, which helps an independent team. Inside a cluster we need the cluster to win and then a top-10 place among its 100 members.
- **[Inf]** The leaderboard readers do not set the line if they fall to 0.65 to 0.68, which is 5 to 10 s below the honest ceiling. They matter only if they tick an honest model as their second pick, or if outcomes rebuilt from the public board are used to train a trial model. The second case would be a real edge on the trial half. I have no evidence that anyone does this.

**The target decides the sign** [Calc; T5; 2,000 equal rivals, one pick]

| Target | m = 0.5 | m = 1 | m = 2 | m = 2 with a cost of 1 s |
|---|---|---|---|---|
| Top 10 | 0.00% | 0.5% | 9.9% | 3.6% |
| Top 200 (10%) | 0.6% | 10% | 26% | 13% |
| Top 1,000 (half) | 50% | 50% | 50% | 31% |
| Top 1,500 | 91% | 75% | 63% | 44% |

### Gaps
- The make-up of the field is unknown: how many rivals are bold, how many have a real edge, how large the clusters are. These set the line, and the line sets every chance above.
- Own parts are taken as normal. The chances in the far tail depend on that.
- The own-SD rule was measured on registry patients and assumed for trial patients.
- I did not model rivals' second picks or ties. By our submission log, places resolve more finely than the two printed decimals, so ties should be rare; Kaggle's tie-break rule itself was not found.

---

## 4. Evidence from Kaggle and similar platforms with small or noisy test sets

### Takeaway
Where the final ranking was a lottery, the final top 10 came from hundreds to thousands of places down the public board. They were honest models, validated by repeated cross-validation, some unusual and some very plain. Teams that fitted the public rows fell. Probing paid only where it revealed facts about the data-generating process, not about the public rows.

### Cited Findings
| Competition | What the final top 10 looked like | What happened to public leaders or probers | Source |
|---|---|---|---|
| ICR age-related conditions 2023 (617 training rows and about 6,400 to 6,700 teams; these counts are from a blog and a search summary) | Every top-10 team climbed between 455 and 3,932 places from the public board; 9 of 10 climbed more than 2,000. The smallest climb in the top 30 was 284. So no final top-30 team stood in the public top 280. | A write-up is titled with its scores: cross-validation 0.12, public 0.11, private 0.62 (log loss, lower is better). | [V, third-party mirror of the standings; I read its "Delta Rank" column as places gained] [clist](https://clist.by/standings/icr-identifying-age-related-conditions-tabular-binary-classification-health-43254357/); [U, title only] [write-up](https://www.kaggle.com/competitions/icr-identify-age-related-conditions/writeups/definitely-didn-t-use-stacking-our-solution-cv-0-1) |
| ICR 2023, methods | 1st: an unusual neural network with variable-selection layers, no feature engineering, 10-fold cross-validation repeated 10 to 30 times, and open trust in it. 2nd: three model types, and a cautious step that cost some score but was kept for robustness. 3rd: a plain gradient-boosting baseline; the author credits luck and not having worked on it much. 4th and 5th: stacked models. 8th: an ensemble, six submissions in total. | | [V, summary site of the write-ups] [solutions summary](https://kaggle-solutions-quartz.pages.dev/competitions/ICR---Identifying-Age-Related-Conditions); [V] [8th place blog](https://www.claytonkjos.com/blog/earning-data-science-gold-kaggles-icr-identifying-age-related-conditions-competition) |
| CMI internet use 2024 | Every top-10 team climbed between 629 and 2,653 places. The 2nd and 6th places made their last submission about three and two months before the deadline. | (Already in our notes: the winner mostly ignored the public score.) | [V, same mirror, same reading] [clist](https://clist.by/standings/child-mind-institute-problematic-internet-use-health-time-series-analysis-multiclass-classification-cohen-kappa-score-54116210/) |
| M5 Forecasting 2020 | Teams that relied on cross-validation and no tuned multipliers rose 1,000 to 5,000 places. | Many public top-100 teams had tuned "magic multipliers" of 1.02 to 1.05 to the public period and fell far. | [V] [Kaggle Chronicles, arXiv 2511.06304](https://arxiv.org/abs/2511.06304) |
| RSNA-MICCAI brain tumour 2021 | About 310 samples; scores were close to random and the two boards were on different scales. | | [V] same source |
| All Kaggle competitions | Average gap between public and private scores is 5% to 10% of the public score range. Optiver 2024 is the largest outlier because only the private phase used future market data. | | [V] same source |
| 120 Kaggle competitions | Little sign of overfitting overall. The largest effect in the top 10% of submissions was about 1 point of accuracy. Outliers had pathologies: splits that were not random, or small test sets (public 90; private 100 and 209). A safe minimum is about 10,000 test examples. Rank changes were left out on purpose, because noise alone causes them. | | [V] [Roelofs et al. 2019](https://papers.nips.cc/paper/9117-a-meta-analysis-of-overfitting-in-machine-learning) |
| Don't Overfit II 2019 (250 training rows, 1,975 public, 17,775 private) | The winner probed the board: one submission per variable gave each variable's public AUC, and those 300 numbers became the model's weights. Final: 0.923 public, 0.886 private. | Here probing won, because it revealed which variables matter, and that holds for the private rows too. The public set was also eight times larger than the training set. | [V, third-party copy of the winner's write-up] [copy](https://ai-insight-solutions-website.pages.dev/blog/dont-overfit-ii-my-first-place-solution) |
| Kaggle March Madness 2017 (two entries per team; about 440 teams by a search summary) | The winner chose his entry for the highest chance of a top-5 place, with a model of his rivals' entries. | | [V, as reported in] [Witkowski et al.](https://arxiv.org/abs/2101.01816); [U] [employer's write-up](https://inside.battelle.org/blog-details/the-statistician-way-to-win-your-college-hoops-bracket) |
| Daily fantasy contests (thousands of entries) | High-variance entries with little overlap reached the top ten several times, with 100 to 200 entries. | One entry alone: median result a total loss. | [V] [Hunter et al.](https://arxiv.org/abs/1604.01455) |
| A 2026 competition with over 6,000 teams | Inside a band of 278 teams with nearly equal public scores, public rank said nothing about private rank (correlation -0.135). | The author gated two months of decisions on a public score that could not order his candidates (correlation 0.117 over nine of them). | [V, one author's blog] [Encinas 2026](https://alanscottencinas.com/kaggle-leaderboard-shakeup/) |

Mercedes-Benz, LANL, OSIC and CIBMTR are covered in `leaderboard_feedback_rules.md`, section 5, and are not repeated.

### Inferences
- **[Inf] What the final top 10 had in common.** They were not public-board leaders: in the two lottery cases I could measure, every one of them came from at least 455 and at least 629 places down. They had not fitted the public rows. Several had stopped early or worked little. Beyond that they were mixed: one unusual model, one bare baseline, several ensembles. This is what "the own part decides" predicts: the top 10 is drawn from the large honest middle, and model type does not predict it.
- **[Inf] Consensus or unusual?** Both appear. The evidence cannot tell whether unusual models were over-represented, because I have no count of how many unusual models entered.
- **[Inf] When probing carries over.** It carried over in Don't Overfit II, where each probe measured a property of the variables. It failed in M5 and ICR, where the fit was to the public period or public rows. Rebuilding the order of about 320 public patients is of the second kind.
- **[Inf] The public maximum is the crowd's pick.** Kaggle takes a team's two best public scores unless the team ticks its own, and forks of public notebooks converge on the same entries. So the public maximum is both overfitted and shared.

### Gaps
- I found no study across competitions of where final top-10 teams stood on the public board. The two cases above come from one third-party mirror; the column reading is by its header, not checked against Kaggle.
- Kaggle's own pages (leaderboards, discussions, write-ups) returned only their titles to my tools.
- Public ranks of the final top 10 in Mercedes-Benz, LANL, Santander Value and Optiver were not found. Santander Value's shake-up came from a data leak, a different mechanism.
- The original Kaggle interview with the 2017 March Madness winner was not found; I rely on the quotation in a peer-reviewed paper.
- A 2026 web tutorial that models Kaggle strategy as a two-player game was read and set aside: its text and code give different answers and it uses no data.

---

## 5. Practical recipes of strong competitors for final selection under noise, and what changes for a top-10 goal

### Takeaway
The standard recipe (trust repeated cross-validation, average models, pick one safe and one different submission, avoid the public maximum) lowers spread. That is right for a medal or for a team with a real edge. For a top-10 place from the honest middle, three of its parts stay and two change: averaging across bets and the safe pick.

### Cited Findings
- Standard text: one pick by the board and one by local validation; if the board is not trusted, two strong and very different models. [V, chapter summary, via our earlier note] — [The Kaggle Book](https://alibakh62.github.io/pages/content/book_summary/the_kaggle_book/designing_good_validation.html)
- Lottery winners validated by many repeats of cross-validation and used the board little (ICR 1st, CMI 1st). [V, as in section 4 and our earlier note]
- A winner chose final entries for the chance of a prize place with a model of his rivals. [V, as reported in] — [Witkowski et al.](https://arxiv.org/abs/2101.01816)
- For many entries: raise variance inside an entry, cap the overlap between entries. [V] — [Hunter et al.](https://arxiv.org/abs/1604.01455)
- In large pools, avoid the crowd's picks; in small pools, predict accurately. [V] — [Clair & Letscher 2007](https://www.stat.berkeley.edu/~aldous/157/Papers/clair.pdf)
- If a team ticks nothing, the platform takes its best public scores, which can be its most overfitted entries. [V, one author's post; also in our REPORT] — [Encinas 2026](https://dev.to/alan_scottencinas/everyone-knows-it-scores-half-nobody-checks-which-half-953)

### Inferences
| Part of the standard recipe | Keep for a top-10 goal? | Reason |
|---|---|---|
| Trust repeated cross-validation over the public score | Keep, with a new job | It no longer picks the winner. It estimates each bold candidate's cost. |
| Avoid the public-board maximum | Keep, more strongly | It is overfitted and it is what the crowd ends up with |
| Average seeds inside one pick | Keep | Seed noise is pure noise, and pure noise does not pay (section 1) |
| Average different models into one pick | Change | It pulls the pick towards the field and halves the spread of each bet (section 2) |
| One safe pick, one different pick | Change, unless the floor matters | The safe pick adds about 0.5 points of chance; a second bold bet adds 8 (section 2) |
| Hedge the biggest open question with the two picks | Keep | Two readings of one question are two nearly unrelated bets, if the field has not split the same way |

**A recipe for the pair** [Inf]
1. Write down the goal: top 10, or a safe medal. They pull in opposite directions (section 3, last table).
2. Build a stand-in for the field: the average ranking of several rebuilt public notebooks, on our folds.
3. For each candidate pick, measure three numbers on registry folds: agreement with the stand-in, cost against our best model (shrunk as in our earlier notes), and the correlation of its own part with the other candidate's own part.
4. Keep a candidate only if its agreement is 0.80 or lower and its cost is well below the break-even (t - d) x (m' / m - 1). Practical bar from the look-up table: cost at most 0.006 at agreement 0.80, at most 0.010 at agreement 0.60.
5. Prefer bets with a reason that few rivals act on (the crowd rule). Examples of the kind, not recommendations: a trial-half ranking built on a documented column that public notebooks ignore; a model family that scores like ours but orders patients differently.
6. Choose the two candidates with the highest chance in the look-up table whose own parts correlate at 0.5 or less. Do not average them.
7. Tick both by hand.

### Gaps
- No practitioner source I found separates "best expected rank" from "best chance of a top place". The table above is my own reading of the theory.
- On the trial half none of the three numbers in step 3 can be measured on trial patients.

---

## 6. Rules and ethics: do general Kaggle rules or practice limit deliberately high-variance picks, as opposed to leaderboard probing?

### Takeaway
I found no rule or host statement against choosing final submissions for their spread or for the chance of a prize. Kaggle itself published an interview with a winner who did exactly that. Leaderboard probing is different: rulings vary by host and year, and hosts keep the last word.

### Cited Findings
- A winner's stated method was to maximise the chance of a prize place; Kaggle published the interview. [V, as reported in a peer-reviewed paper] — [Witkowski et al.](https://arxiv.org/abs/2101.01816)
- Mercedes-Benz 2017: a Kaggle staff member is reported to have said that leaderboard probing is allowed. [U, search summary; the page itself did not load] — [thread](https://www.kaggle.com/c/mercedes-benz-greener-manufacturing/discussion/35271)
- Abstraction and Reasoning Challenge: the host is reported to have called guessing the test set from scores against the spirit of the competition. [U, search summary] — [commentary](https://medium.com/swlh/a-commentary-on-the-abstraction-and-reasoning-challenge-kaggle-competition-16ba30fac0ec)
- AI Mathematical Olympiad: the host is reported to have the final say on awarding prizes; a participant notes that probing has long not been explicitly banned. [U, search summary] — [thread](https://www.kaggle.com/competitions/ai-mathematical-olympiad-prize/discussion/495133)
- Kaggle's two-stage FAQ is reported to say that a second stage exists to prevent hand labelling and leaderboard probing, and that models may be examined for prize eligibility. [U, search summary] — [FAQ](https://www.kaggle.com/two-stage-frequently-asked-questions)
- On another platform, organisers of a medical challenge are reported to have ruled probing an unfair practice that leads to disqualification. [U, search summary; the post I opened did not contain it] — [AIcrowd thread](https://discourse.aicrowd.com/t/welcome-to-the-addi-alzheimers-detection-challenge/3896)
- A score oracle can be exploited to reach a perfect public score. [U, search summary] — [Whitehill 2017, arXiv 1707.01825](https://arxiv.org/abs/1707.01825)
- This competition: the host can disqualify practices it considers unfair (Section C(8)(d)), and has ruled on masked columns. [V, project file] — `research/REPORT.md`

### Inferences
- **[Inf]** A bold final pick uses no information that an ordinary pick does not use. It changes what we optimise, not what we look at. Nothing I found treats that as a rules question.
- **[Inf]** Probing uses the public rows' outcomes as information. That is the part hosts object to. Our position of not doing it stays right on both counts: the rules risk, and section 4 (it does not carry over).
- **[Inf]** Rule compliance is also a lever for the final place. If teams above us are removed after the host's checks, everyone below moves up. Clean, documented picks keep that option open.
- **[U, memory]** Standard Kaggle rules allow one account per person and forbid sharing code or data privately outside a team. So "more than two picks through more accounts or friends" is not available.

### Gaps
- I could not read Kaggle's rule text or any Kaggle forum page directly. Every Kaggle statement above is second-hand.
- I did not read this competition's rules page; the clause is cited from our own report.

---

## 7. Closing: actions, simulation parameters, and what I could not find

### (1) Ranked actions

| # | Action | Evidence | How sure |
|---|---|---|---|
| 1 | **Re-test the final pair against the top-10 goal before ticking.** The settled pair (versions 14 and 12) shares its trial half and agrees at 0.91 on the registry half. For a top-10 place the pair should be two picks that each agree with the field at 0.80 or less, with own parts correlated at 0.5 or less. | Gaba et al. and Tsetlin et al. (abstracts), Hunter et al. (read), the REPORT's simulation and mine: two ordinary picks 0.0% to 0.8%; one ordinary and one bold about half of two bold; two unrelated bold picks 3% to 19% at no cost, depending on the line (sections 2 and 3) | Direction: high. Size: low to medium, it depends on the line and the cost |
| 2 | **Choose each bold pick by the exchange rate, not by the best cross-validation score.** Accept a cost of up to about 0.006 at agreement 0.80 and 0.010 at agreement 0.60. Never add noise; the difference must be a second signal. | Exchange-rate formula and look-up table (section 3); noise calculation (section 1); Aldous | Formula: high. Inputs (cost on the trial half): low |
| 3 | **Place the difference where few rivals go.** Rate each candidate bet by its chance of being right over the share of the field that makes it. Do not tick a near-copy of a public recipe or a blend fitted to public scores. The registry half of version 12 follows a public recipe; check how many teams it moves with. | Clair & Letscher (read); Lichtendahl et al. (second-hand); cluster simulation: cluster member 0.06% to 0.12%, independent 0.4% to 0.6% | Medium |
| 4 | **Do not average the two bets, and do not keep a "safe" pick unless the team wants the floor.** Average seeds only. | Section 2: apart 18.8%, averaged 3.4% to 13.3%; safe plus bold 10.2% | Medium to high, given the goal |
| 5 | **State the goal, and stay clean.** Top 10 and a safe medal need opposite spread. Keep out of probing, tick by hand, keep the picks documented. | Section 3, last table; sections 4 and 6 | High |

The team decides on 1 to 4; they reopen a choice that `REPORT.md` records as settled, and any new submission needs a new yes.

### (2) Parameters of a simple simulation

Script: `contest_strategy_top_k_sims/topk_sim.js` (run with `node topk_sim.js`; no packages; logs beside it). It is a separate re-implementation of the idea in `research/sims/top_k_chance.py`, and the two agree (section 3). Python could not be run in my session, so the script is in JavaScript.

| Parameter | Meaning | Default | Range to try | How to measure it |
|---|---|---|---|---|
| s | Own SD of an ordinary honest pick | 0.006 | 0.004 to 0.0075 | 0.027 x sqrt(1 - agreement) with agreement 0.98 to 0.92; re-check with `exp39.py` |
| N_near | Honest teams near the ceiling | 2,000 | 1,000 to 3,000 | Leaderboard count at 0.71 to 0.73 |
| Skill spread near the ceiling | SD of true skill in that group | 0.5 s | 0 to 1 s | Not measurable; vary |
| n_bold, their own SD and mean | Rivals with loose or bold picks | 100 at 2 s, mean -0.5 s | 0 to 1,600; 1.5 to 3 s | Not measurable; the REPORT assumed 1,600. Sets the line |
| n_better, their edge | Rivals with a real edge | 30 at +2 s | 0 to 50; +1 to +3 s | Not measurable; vary |
| Clusters | Number, size, spread inside | 40 x 100, inside SD 0.1 to 0.3 s | by fork counts of public notebooks | Count forks and teams per printed score |
| d1, d2 | Edge or cost of each of our picks | 0 | -2 s to +1 s | Cross-validation difference, shrunk; unknown on the trial half |
| m1, m2 | Own-SD multiple of each pick | 1 or 2 | 1 to 3 | Agreement with a stand-in for the field |
| r | Correlation of the two own parts | 0 | -0.5 to 0.99 | Correlate (pick minus stand-in) for the two picks on folds |
| k | Target place | 10 | 10, 100, 500 | |

Outputs: chance of top k, the line, expected top-10 places by group. Each run uses 100,000 to 200,000 draws; Monte Carlo error is below 0.1 percentage points on the figures shown. What each action changes, in field A: action 1, from 0.5% to 10% (one bold pick) or 18.6% (two); action 2, from 18.6% at no cost to 7.2% at a cost of 0.006 each and 1% to 3% at 0.010 (line 0.016 to 0.021); action 3, a factor of about 4 to 10 between cluster member and independent team; action 4, from 18.8% down to 3.4% if averaged. In a harder field (line 0.021 to 0.026) every figure is two to six times smaller.

### (3) What I could not find
- The full text of Gaba, Tsetlin and Winkler (2004) and of Tsetlin, Gaba and Winkler (2004): theorem conditions and numerical examples.
- Any published treatment of "two final picks, the better counts" in a machine-learning competition.
- A cross-competition count of where final top-10 teams stood on the public board. I have two cases from a third-party mirror.
- Kaggle's own rule text or staff statements on probing, read at the source.
- The make-up of our field: the share of bold rivals, of rivals with a real edge, and the size of clusters. This sets the line, and with it every probability in this note.
- Whether leaderboard readers hedge with an honest second pick, or train on rebuilt outcomes.
- Any way to measure a bold pick's cost on trial patients.
- Kaggle's tie-break rule and whether the final ranking uses unrounded scores (our log suggests it does).
