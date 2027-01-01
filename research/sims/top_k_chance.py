"""What decides a top-10 finish when thousands of honest models rank patients almost alike? A simulation with no
competition data. Every entry's final score is written as "the consensus honest score + its own deviation". The
shared luck of the final patients moves everyone together and cancels in the ranking, so only the deviations count.

Calibration (research/experiments/exp39.py, our own cached predictions): two rankings with rank correlation rho
differ by about 0.032 * sqrt(1 - rho) on 373 registry patients (0.0264 measured, corrected for drawing without
replacement). For 225 trial patients the same rule is assumed with sqrt(373 / 225). Half the score each:
    SD of an entry's deviation from the consensus = 0.026 * sqrt(1 - rho).
The make-up of the field is an assumption, varied below; read the pattern, not the third decimal."""
import numpy as np
from scipy.stats import norm

K = 0.5 * np.hypot(0.032, 0.032 * np.sqrt(373 / 225))
sd = lambda rho: K * np.sqrt(1 - rho)

# groups of rival teams: (how many, mean edge over the consensus, rank correlation with the consensus)
ALIKE, LOOSE, READERS = (3000, 0.0, 0.93), (1600, -0.004, 0.80), (350, -0.040, 0.30)
FIELDS = {
    "A: all honest and alike": [(5000, 0.0, 0.93)],
    "B: alike + looser models + leaderboard readers": [ALIKE, LOOSE, READERS],
    "C: as B, plus 50 teams with a real edge of 0.010": [ALIKE, LOOSE, READERS, (50, 0.010, 0.85)],
    "D: as B, leaderboard readers only lose 0.015": [ALIKE, LOOSE, (350, -0.015, 0.30)],
}
# our two final picks: (mean edge, rank correlation with the consensus); the better one counts
OURS = {
    "two picks like everyone's": [(0.0, 0.95), (0.0, 0.95)],
    "the same, model improved by 0.003": [(0.003, 0.95), (0.003, 0.95)],
    "one alike, one different (rho 0.80, costs 0.003)": [(0.0, 0.95), (-0.003, 0.80)],
    "two different ones (rho 0.80, cost 0.003 each)": [(-0.003, 0.80), (-0.003, 0.80)],
    "two very different ones (rho 0.60, cost 0.008 each)": [(-0.008, 0.60), (-0.008, 0.60)],
    "two very different ones that cost nothing": [(0.0, 0.60), (0.0, 0.60)],
}
PAIR = {"two picks like everyone's": 0.9, "the same, model improved by 0.003": 0.9}   # how alike our two deviations are


def cut(field, place, draws, rng):
    """Deviation of the team in `place`, over many simulated final rankings."""
    out = np.empty(draws)
    for i in range(draws):
        out[i] = np.partition(np.concatenate([rng.normal(m, sd(r), n) for n, m, r in field]), -place)[-place]
    return out


def chance(picks, line, together, rng, n=200):
    """Share of simulated rankings in which our better pick beats the line."""
    (m1, r1), (m2, r2) = picks; z = rng.normal(size=(2, len(line), n))
    a = m1 + sd(r1) * z[0]; b = m2 + sd(r2) * (together * z[0] + np.sqrt(1 - together ** 2) * z[1])
    return float((np.maximum(a, b) > line[:, None]).mean())


if __name__ == "__main__":
    rng = np.random.default_rng(0)
    print(f"SD of a deviation: rho 0.95 -> {sd(.95):.4f}, 0.90 -> {sd(.9):.4f}, 0.80 -> {sd(.8):.4f}, 0.60 -> {sd(.6):.4f}, 0.30 -> {sd(.3):.4f}\n")
    for name, field in FIELDS.items():
        top10, top100, top500 = (cut(field, p, 400, rng) for p in (10, 100, 500))
        print(f"{name}\n  line for place 10: consensus {top10.mean():+.4f} | place 100: {top100.mean():+.4f} | place 500: {top500.mean():+.4f}")
        for ours, picks in OURS.items():
            c = [chance(picks, line, PAIR.get(ours, 0.0), rng) for line in (top10, top100, top500)]
            print(f"    {ours:<52} top 10: {c[0]:7.2%}   top 100: {c[1]:6.1%}   top 500: {c[2]:6.1%}")
        print()
