import sys, io
p = sys.argv[1]
s = io.open(p, encoding="utf-8").read()
R = [
("is worth +0.0015 to +0.0020 for the member and nothing for the blend;",
 "is worth +0.0015 to +0.0025 for the member and nothing for the blend;"),
("Our measured C by period (0.685, then about 0.60) is what hazard ratios of 2.04 and 1.47 per SD imply for any model, so the late \"weak spot\" is mostly weaker signal, not a ranking fault that a different target can repair.",
 "Our measured C by period (0.685, then about 0.60) is the same fact as our hazard ratios of 2.04 and 1.47 per SD seen from another side: the score is less strongly tied to late progression. Whether that is because the same features simply matter less later (nothing to repair) or because other features matter later (repairable in part) is not known; section 5 gives a check that tells the two apart."),
("to 0.006 behind; with 0.86 it was 0.008 behind.",
 "to 0.006 behind; with 0.86 it was 0.008 behind. (In this script the member starts 0.003 behind Cox; my other scripts put that starting gap at 0.000 to 0.001, so read the change, not the level.)"),
("therefore under-weights year-2 events about twofold and later events about sixfold relative to the metric",
 "therefore under-weights an event at day 365 about twofold and an event at day 730 about sixfold relative to the metric"),
("(0.012 to 0.014 below Cox; only about 11% of patients have an event by then)",
 "(0.012 to 0.014 below Cox; few patients have had an event by then)"),
("in the synthetic data 48% / 26% / 25% of events fall",
 "in the synthetic data about 47% / 27% / 25% of events fall"),
("- **[SIM]** In the ρ = 0.5 world (10 runs of the larger script): five horizons +0.0020 (SE 0.0004) with later pairs +0.0068; day 1,095 only +0.0014 (0.0005); day 365 only −0.0083 (0.0006); six survival-probability targets +0.0022 (0.0007).",
 "- **[SIM]** The larger script (10 runs per world, different random draws) agrees: five horizons +0.0013 (SE 0.0005) at ρ = 1.0 and +0.0020 (0.0004) at ρ = 0.5; day 365 only −0.0054 (0.0005) and −0.0083 (0.0006)."),
("+0.0015 to +0.0020 in all three worlds, SE 0.0003 to 0.0004.",
 "+0.0015 to +0.0023 across the three worlds, SE 0.0003 to 0.0004. Dropping day 365 from the five gives the same result (+0.0015 to +0.0025)."),
("So late pairs are not ranked worse than the fitted effect sizes allow; the effects themselves are weaker late. A better late ranking needs features that carry late risk, not a different loss.",
 "So the C by period and the hazard ratio by period are one finding, not two: the score is less strongly tied to late progression. This is a consistency check, not independent evidence, because both numbers describe the same score. It does not say whether a better late score exists; the diagnostic further down does."),
("In the simulation (b) beat the full Cox on those pairs only when ρ was 0.5 (+0.014, SE 0.003), and lost by 0.004 at ρ = 0.75 and 0.024 at ρ = 1.",
 "In the simulation (b) beat the full Cox on pairs after day 730 only when ρ was 0.5 (+0.014, SE 0.003), and lost by 0.004 at ρ = 0.75 and 0.024 at ρ = 1; year-2 pairs showed the same pattern."),
("| Member +0.0015 to +0.0020 (SE 0.0003 to 0.0004), late pairs +0.002 to +0.007; blend −0.0003 to 0.0000 |",
 "| Member +0.0015 to +0.0023 (SE 0.0003 to 0.0004), late pairs +0.002 to +0.009; blend −0.0003 to −0.0001 |"),
("| Same ranking (+0.0014 to +0.0022 against +0.0015 to +0.0020);",
 "| Same ranking (+0.0014 to +0.0024 against +0.0015 to +0.0023);"),
("- Every gain in the table comes from my simulation;",
 "- The code blocks are drafts. The functions in block A come from the script that I checked against the exact jackknife, but I shortened them for this note and did not re-run the shortened text. Blocks B, C and D restate what the simulation scripts do and were not run in exactly this form.\n- Every gain in the table comes from my simulation;"),
]
for old, new in R:
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)
a = s.index("| Horizons (days after day 99) |")
b = s.index("| 5 RMST + 6 survival-probability targets in one multi-output fit |")
b = s.index("\n", b) + 1
T = """| Horizons (days after day 99) | ρ = 1.0: all pairs | later pairs | ρ = 0.75: all pairs | later pairs | ρ = 0.5: all pairs | later pairs |
|---|---|---|---|---|---|---|
| 730 only | −0.0003 (0.0002) | +0.0001 | −0.0009 (0.0003) | −0.0012 | −0.0010 (0.0003) | −0.0007 |
| 1,095 only | +0.0008 (0.0004) | +0.0008 | +0.0010 (0.0004) | +0.0051 | +0.0018 (0.0004) | +0.0093 |
| 1,460 only | +0.0013 (0.0007) | +0.0014 | +0.0017 (0.0007) | +0.0086 | +0.0019 (0.0008) | +0.0155 |
| 1,825 only | +0.0012 (0.0009) | +0.0012 | +0.0015 (0.0009) | +0.0104 | +0.0015 (0.0012) | +0.0199 |
| 730, 1,095 | +0.0006 (0.0003) | +0.0005 | +0.0004 (0.0003) | +0.0023 | +0.0008 (0.0003) | +0.0046 |
| 730, 1,095, 1,460 | +0.0010 (0.0003) | +0.0008 | +0.0014 (0.0004) | +0.0046 | +0.0020 (0.0004) | +0.0084 |
| 1,095, 1,460, 1,825 | +0.0013 (0.0006) | +0.0012 | +0.0019 (0.0007) | +0.0084 | +0.0024 (0.0008) | +0.0149 |
| 730, 1,095, 1,460, 1,825 | +0.0015 (0.0005) | +0.0014 | +0.0019 (0.0004) | +0.0067 | +0.0025 (0.0006) | +0.0115 |
| **365, 730, 1,095, 1,460, 1,825** | **+0.0015 (0.0003)** | +0.0017 | **+0.0018 (0.0003)** | +0.0050 | **+0.0023 (0.0004)** | +0.0087 |
| 180, 365, 545, 730, 1,095, 1,460, 1,825 | +0.0008 (0.0003) | +0.0009 | +0.0010 (0.0002) | +0.0023 | +0.0011 (0.0002) | +0.0043 |
| Survival probability at 365, 730, 1,095 | +0.0005 (0.0006) | +0.0007 | +0.0013 (0.0007) | +0.0071 | +0.0018 (0.0007) | +0.0115 |
| Survival probability at 180, 365, 545, 730, 1,095, 1,460 | +0.0014 (0.0005) | +0.0015 | +0.0018 (0.0006) | +0.0069 | +0.0024 (0.0005) | +0.0114 |
| 5 RMST + 6 survival-probability targets in one multi-output fit | +0.0016 (0.0005) | +0.0014 | +0.0019 (0.0005) | +0.0059 | +0.0025 (0.0004) | +0.0100 |
"""
s = s[:a] + T + s[b:]
io.open(p, "w", encoding="utf-8", newline="\n").write(s)
print("ok", len(s))
