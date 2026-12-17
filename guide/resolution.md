# Finite resolution · a map for reviewers

[Selected pages](../output/pdf/readers/resolution-map.pdf) · [Full 212-page paper](../output/pdf/resolution.pdf) · [TeX](../paper/resolution.tex) · [Formulas and worked examples](resolution-details.md) · [Other papers](README.md)

This is a technical reference for one binary signal. **You can skip it entirely when checking either of the two main papers on cycle affinity.** The selection gives seven pages of the original plus an index. It omits most proofs.

## First pass

1. **Model and claims, pp. 1–2.** The observed sign is balanced. Compare its population autocorrelation with $e^{-t}\cos(kt)$ under a simultaneous absolute tolerance $\varepsilon$. The cost is the infimum of the microscopic entropy production rate per decay time. A cap of six means at most six states in the entire chain.
2. **Which experiment?** For a fixed observation horizon go to p. 145. For a shrinking shortfall from a critical time go to p. 182. From p. 44 onward the paper keeps the six-state cap.
3. **One concrete check, pp. 201 and 211.** Two six-state models satisfy the same five error constraints with entropy rates about 52.69 and 38.25. These are feasible costs. Neither example alone certifies the minimum.
4. **Scope, p. 212.** The observation error is deterministic. Finite-trajectory sampling uncertainty needs a separate model.

## Six proof routes

Pages below are printed numbers in the individual manuscript. For the historical volume, add four. The statement numbers in the last column are theorems.

| Part | Pages | Question | Statements and starting pages |
|---|---:|---|---|
| I | 1–43 | What does the whole curve cost at each state cap? | 1–2 on p. 2 |
| II | 44–66 | How early or late can a moving observation be? | 3 on p. 44, 4 on p. 58 |
| III | 67–79 | Can five observations replace six with free timing? | 5 on p. 67, 6 on p. 70, 7 on p. 74 |
| IV | 80–145 | What can fewer readings guarantee for a fixed horizon? | 8 on p. 80, 9 on p. 103, 10 on p. 113, 11 on p. 131 |
| V | 146–182 | How close to a critical horizon is close enough? | 12 on p. 146, 13 on p. 147, 14–15 on p. 165, 16 on p. 176 |
| VI | 183–212 | How do individual offsets and clustering affect optimality? | 17 on p. 183, 18 on p. 202, 19 on p. 209 |

### I · Start with both directions of the bound

Compare the construction on pp. 15–21 with the lower bound on pp. 22–36. Page 14 gives a preliminary six-state estimate. The later proof closes it. For smaller caps read pp. 36–43. At $k=1$ and cap six, writing $E=\log(1/\varepsilon)$, the full-axis claim is $E/4+(3/4)\log E+O(1)$. The coefficient of the second term needs the joint constraints on the hidden reverse flows.

[Small-scale algebra](../checks/verify_resolution.py) · [Lower-bound calculations](../checks/verify_precision.py) · [Interval examples](../checks/resolution_certificate.py) · [Five-state fits](../checks/square_certificate.py)

### II · Count the fixed readings separately

Theorem 3 adds one moving time to **six** fixed times. Theorem 4 uses **five** fixed times and one moving time. Page 58 closes the former proof before stating the latter. Return to the reductions on pp. 6–12 and 27–35 to check when a diverging decay rate can be eliminated. Track the order of the moving time and the error simultaneously.

[Opposite fast terms](../checks/cancellation_certificate.py) · [Timing windows](../checks/verify_window.py)

### III · Separate necessity from sufficiency

Theorem 6 gives the five-reading obstruction at $k=1$ on each fixed interval $(0,b]$ with $0<b<\pi$. It uses Theorem 5 and compares against the full-axis formula on p. 2. For sufficiency, return to Theorem 4. Theorem 7 treats sufficiently short horizons. These statements allow the sample times to change with precision. They address recovery of the cost to bounded additive error. The [exact curve test](../output/pdf/clock.pdf) asks for equality at all times.

[Interpolation and constructions](../checks/verify_design.py)

### IV · Read the decision table before the proofs

Choose a row on p. 145. For five observations, pp. 80–102 first treat a specific late time. Pages 103–112 and 113–130 give the two different thresholds. For four observations use pp. 131–144. Check both the positive lower bound on the best schedule and the competitor for arbitrary schedules. In particular, pp. 67–79 give input to the upper bounds.

[Late-time test](../checks/verify_anchor.py) · [One late time](../checks/verify_horizon.py) · [Two late times](../checks/verify_contact.py) · [Four readings](../checks/verify_four.py)

### V · Recheck the order of limits

The constants in the fixed-horizon estimates may depend on the horizon. Theorem 12 changes this limit. The grid estimates in Theorem 13, the two later-time scales in Theorems 14–15 and the equality case in Theorem 16 correspond to distinct parts of p. 182. Use pp. 103 and 113 for the definitions of the thresholds. Check that bounds claimed for the best schedule also treat uneven sampling.

[Moving-horizon calculations](../checks/verify_transition.py)

### VI · Distinguish a witness from an optimality argument

Theorem 17 starts from the boundary in Theorem 16. Compare the signed displacement on pp. 183–184 with the construction on pp. 195–201. Theorem 18 changes the spacing assumptions. Theorem 19 uses both Theorem 14 and the five-reading obstruction. The example on p. 211 offers a short independent calculation using the last two saved models.

[Six rational models](../checks/certificates/offsets.json) · [Independent verification](../checks/verify_displacement.py) · [Optional model search](../checks/offset_models.py)

## What the review covers

The six parts are reading routes through one manuscript. The source contains **130 explicit references from later parts to earlier ones** under this partition. For instance, Theorem 6 needs the six-reading construction in part II. There are also forward references in the opening overview. The count describes cross-links. It cannot establish logical independence. The [navigation check](../checks/check_guide.py) counts each labeled reference occurrence and verifies the starting pages against the PDF.

The full proof has not had an independent line-by-line audit. The checks exercise algebra, interval bounds and finite examples. They cannot justify all limiting arguments. A useful first review would check the six-state law in part I, then just the count in parts II–III. The fixed- and moving-horizon optimizations can be reviewed separately once their inputs have been checked.
