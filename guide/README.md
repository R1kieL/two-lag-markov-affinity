# A reading guide by question

[Two-paper reader](../output/pdf/readers/two-lags.pdf) · [Proof checks and claim boundaries](REVIEW.md) · [Reproduction](../checks/README.md)

**Start with either of the first two papers.** The 19 other manuscripts below are optional. Pick one row according to the information available and the quantity being inferred.

The papers are unsigned working drafts. The page references below use the numbering printed in each original. The reading copies preserve that numbering. A later result may improve an estimate, answer a previously open question or change the assumptions. The [comparison table](REVIEW.md#which-results-supersede-earlier-statements) distinguishes those cases.

## Two main papers

| Read | What the result establishes | What it leaves open |
|---|---|---|
| [Sharp gap](../output/pdf/sharp_gap.pdf) · [TeX](../paper/sharp_gap.tex) | The sharp price of the gap $d=\rho(h)^2-\rho(2h)>0$ alone, including a cap on simple-cycle length. | The optimum at an arbitrary **pair** of fixed correlations. |
| [Equality](../followup/rigidity/output/pdf/rigidity.pdf) · [TeX](../followup/rigidity/rigidity.tex) | The all-cycle leading bound for fixed $0<r<1$ is approachable only at $r=1/e$. A separate theorem prices just a chosen decomposition. | The **size** of the extra leading cost for $r\ne 1/e$. |

For the equality paper, start with Theorems 1–2. The proof in pages 6–23 treats unequal decay rates. The comparison in pages 24–28 can be assessed independently. Only the additional observation about uniform separation across cycle caps on page 23 invokes the earlier fixed-cap theorem. See the [detailed review route](../followup/rigidity/README.md).

## 1. Cycle affinity

The four studies below answer more specific questions about the largest affinity over **all** simple cycles. A cap on cycle length still allows an arbitrary number of states.

| Question | Use | Relation to the main papers |
|---|---|---|
| What if the two data are kept separately? | [Fixed data, §§3–7](../output/pdf/finite_gap.pdf) · [TeX](../paper/finite_gap.tex) | Bounds for a finite gap and a counterexample to general planar optimality. |
| What are the extremizers nearly like? | [Stability](../output/pdf/stability.pdf) · [TeX](../paper/stability.tex) | Structure near the largest possible gap. |
| Can I compute a coefficient under a specific cycle cap? | [Small gaps, §§2–5 and 17–27](../output/pdf/prefactor.pdf) · [TeX](../paper/prefactor.tex) | Variational formula and fixed-cap results. Use the equality paper for unrestricted strictness. |
| Do readout levels or the ordering of cycles matter? | [Earlier obstructions, §§1–12 and 20–22](../followup/ordered.pdf) · [TeX](../followup/ordered.tex) | Retains quantitative special cases and a geometric counterexample. The unrestricted equality question on page 22 is answered by the equality paper. |

[Worked examples](affinity.md) · [Feasible pairs and equilibrium](TWO_LAGS.md) · [One-step relaxation](OPERATOR.md)

## 2. Dissipation and hidden states

The first two studies allow general real readouts. The following five use two-valued signals. A state cap now bounds the **whole network**. The long technical treatment of finite resolution has its own entry below.

| Question | Use | What to keep |
|---|---|---|
| When can two values force a positive entropy rate? | [One moment, 6 pages](../output/pdf/moment.pdf) · [TeX](../paper/moment.tex) | Add a bound on a standardized absolute moment above order two. |
| Can rare states carry the signal? | [Entropy coefficients](../output/pdf/entropy_prefactor.pdf) · [TeX](../paper/entropy_prefactor.tex) | Small-gap dissipation with and without concentration. |
| How many states do two binary correlations require? | [Binary observations](../output/pdf/binary_clock.pdf) · [TeX](../paper/binary_clock.tex) | State thresholds. For optimal replacement factors use the next row. |
| How much can one extra state save? | [Four states, Theorems 1–3](../output/pdf/curve.pdf) · [TeX](../paper/curve.tex) | Optimal uniform replacement factors for a whole curve. |
| Does a fifth state help at finite frequency? | [State hierarchy, Theorems 2–5](../output/pdf/hierarchy.pdf) · [TeX](../paper/hierarchy.tex) | Finite frequency, weak driving and finite records. For the sharper large-cost expansion use the next row. |
| How expensive is an exact damped cosine near directed motion? | [Binary clock, Theorems 1–2](../output/pdf/clock.pdf) · [TeX](../paper/clock.tex) | The five-state constant and exact curve identification from short lags. |
| Could a fixed grid miss the cost? | [Grid and offset, Theorems 1–2](../output/pdf/grid.pdf) · [TeX](../paper/grid.tex) | Distinguishes fixed sampling from a full curve. |

[Formulas, examples and checks](entropy.md)

### Technical reference · finite resolution

The 212-page study has 19 theorems on **bounded population error**. It is outside the proofs of both main papers. Start with [seven selected pages and a one-page index](../output/pdf/readers/resolution-map.pdf). For a specific claim, use the [six-part proof map](resolution.md) to find the assumptions, the full argument and relevant checks.

[Complete reference](../output/pdf/resolution.pdf) · [TeX](../paper/resolution.tex) · [Formulas and certificates](resolution-details.md)

## 3. Measurement design

For a balanced binary signal and the target $e^{-t}\cos t$, choose the experiment before comparing costs. Here $r$ often denotes a **lag ratio**.

| Experiment | Use | Choice that matters |
|---|---|---|
| Two chosen times | [Choosing two lags](../output/pdf/handful.pdf) · [TeX](../paper/handful.tex) | Begin here for the ideal schedule. |
| Timing offsets | [Time alignment](../output/pdf/timing.pdf) · [TeX](../paper/timing.tex) | Departure from an integer multiple. |
| Very different lag lengths | [Lag separation](../output/pdf/separation.pdf) · [TeX](../paper/separation.tex) | The ratio may diverge. |
| Shared calibration | [One clock](../output/pdf/shared_clock.pdf) · [TeX](../paper/shared_clock.tex) | One deformation moves both times. |
| Observations averaged over speeds | [Random clock](../output/pdf/random_clock.pdf) · [TeX](../paper/random_clock.tex) | A known law applies to both model and target. |
| Finite dial resolution | [Clock resolution](../output/pdf/clock_resolution.pdf) · [TeX](../paper/clock_resolution.tex) | Equal spacing and deterministic placement within cells. |
| Few active speeds | [Sparse clocks](../output/pdf/sparse_clock.pdf) · [TeX](../paper/sparse_clock.tex) | For the optimal support width and the four-speed result, use this paper. |

[Design formulas and examples](measurement.md)

## Historical collection and citations

The [411-page collection](../output/pdf/collection.pdf) preserves an earlier set of twelve papers. The technical study opens at page 5 and the sharp-gap paper at page 349. The equality paper and the seven measurement-design papers are separate. Cite the original papers by title using the [nineteen-paper bibliography and collection](../CITATION.bib), [earlier follow-up](../followup/CITATION.bib) or [equality paper](../followup/rigidity/CITATION.bib).
