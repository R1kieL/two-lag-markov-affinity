# Reading guide

[Overview](README.md) · [Detailed results](RESULTS.md) · [Limits and prior work](REVIEW.md) · [Rebuild](REPRODUCE.md)

## A short route

1. Read [Sharp gap](output/pdf/sharp_gap.pdf), pages 1 and 9. Solve one scalar equation and see why even exact data can have several hidden costs.
2. If you want to check the main proof, read pages 2–5 in order. The difficult step is the uniform bound on the paired poles on page 3. Pages 7–8 characterize finite equality cases.
3. Choose a single section below. The papers share examples, arguments and notation. Local symbols can change between papers.

**If your question is about the leading cost at fixed $r$, go directly to the [new paper](followup/rigidity/output/pdf/rigidity.pdf).** Pages 1–5 state the result and reduce it to a graph theorem. Pages 6–23 prove it. Pages 24–28 give an independent result about current decompositions. [Review guide and code](followup/rigidity/README.md). The [earlier follow-up](followup/README.md) is useful for specific estimates on restricted networks. These two studies are outside the nineteen-paper set below.

The [411-page collection](output/pdf/collection.pdf) is a reference volume. Its pages 2–4 give linked contents and two reading aids. The page ranges below refer to the volume. All theorem and section numbers refer to the individual paper. The seven papers on measurement design are distributed separately.

## What can a single real readout force?

Take a stationary finite jump process with constant rates and even states. Normalize the instantaneous real readout to variance one after centering it. At positive lag $h$ use $r=\rho(h)$, $s=\rho(2h)$ and $d=r^2-s$. The [classification](TWO_LAGS.md) includes negative correlations and rebounds. The [one-step estimate](OPERATOR.md) explains the initial relaxation.

| Read | Retained information and question | Volume | Source |
|---|---|---|---|
| [Sharp gap](output/pdf/sharp_gap.pdf) | Only $d>0$. What is the least possible maximum absolute affinity? | I · 349–357 | [TeX](paper/sharp_gap.tex) |
| [Stability](output/pdf/stability.pdf) | Known affinity and cycle caps. Which readouts and transitions can approach equality? | J · 358–373 | [TeX](paper/stability.tex) |
| [Fixed data](output/pdf/finite_gap.pdf) | Both $r,s$. How much do continuous time and dimension matter? See Section 6 for two certified intervals. | K · 374–384 | [TeX](paper/finite_gap.tex) |
| [Small gaps](output/pdf/prefactor.pdf) | Fixed $0<r<1$, $d\downarrow0$. Sections 1–4 give the variational coefficient. Sections 17–27 test equality under cycle caps. | L · 385–411 | [TeX](paper/prefactor.tex) |
| [One moment](output/pdf/moment.pdf) | Add a moment bound of order $q>2$. When is entropy production bounded away from zero? | H · 343–348 | [TeX](paper/moment.tex) |
| [Entropy coefficients](output/pdf/entropy_prefactor.pdf) | Which rare states matter in that small-gap limit? | G · 332–342 | [TeX](paper/entropy_prefactor.tex) |

## What changes for two-valued observations?

Check the balance assumption in each paper. A state cap in this table bounds the **whole** network. The damped cosine $e^{-t}\cos(kt)$ uses one decay time as the unit. Where a positive error is allowed it applies to population values simultaneously.

| Read | Question | Volume | Source |
|---|---|---|---|
| [Binary observations](output/pdf/binary_clock.pdf) | What can two binary correlations say about state count or a three-state fit? | F · 297–331 | [TeX](paper/binary_clock.tex) |
| [Four states](output/pdf/curve.pdf) | When can a square reproduce a whole curve more cheaply? | E · 278–296 | [TeX](paper/curve.tex) |
| [State hierarchy](output/pdf/hierarchy.pdf) | Can adding a state improve a finite-frequency fit? What if the whole finite sign law is measured? | D · 257–277 | [TeX](paper/hierarchy.tex) |
| [Binary clock](output/pdf/clock.pdf) | What is the five-state cost as $k\uparrow1$? Which short lags identify the curve? | C · 238–256 | [TeX](paper/clock.tex) |
| [Grid and offset](output/pdf/grid.pdf) | How can a six-state process hide between grid points? | B · 217–237 | [TeX](paper/grid.tex) |
| [Finite resolution](output/pdf/resolution.pdf) | How does a tolerance change this hierarchy? Use the section finder below. | A · 5–216 | [TeX](paper/resolution.tex) |

**Section finder for A.** Start with 1–2 for the model and laws. For six states use 44 and 58 for moving lags, 67–79 for how many readings suffice, 145 for the fixed horizon table, 146, 165 and 182 for shrinking windows, and 184, 202 and 209–211 for timing and certified examples. Add four to a local page to locate it in the volume.

## Where and how should we measure?

These papers use a balanced sign and the directed-limit target $e^{-t}\cos t$. Unless otherwise specified, the hidden size can grow. Here $r$ often denotes a **lag ratio**. Clock averages use the same law on model and target, independently of the dynamics.

| Read | Question | Pages | Source |
|---|---|---:|---|
| [Choosing two lags](output/pdf/handful.pdf) | Which two times maximize the guaranteed entropy rate? Start here for design. | 15 | [TeX](paper/handful.tex) |
| [Time alignment](output/pdf/timing.pdf) | How far may the later time move from an integer multiple? | 17 | [TeX](paper/timing.tex) |
| [Lag separation](output/pdf/separation.pdf) | What if the ratio can grow without bound? | 20 | [TeX](paper/separation.tex) |
| [Shared clock](output/pdf/shared_clock.pdf) | What does common calibration error cost? | 24 | [TeX](paper/shared_clock.tex) |
| [Random clock](output/pdf/random_clock.pdf) | How can averaging over durations preserve information? | 29 | [TeX](paper/random_clock.tex) |
| [Clock resolution](output/pdf/clock_resolution.pdf) | How fine must a dial be to approximate the reference law? | 22 | [TeX](paper/clock_resolution.tex) |
| [Sparse clocks](output/pdf/sparse_clock.pdf) | How many active speeds recover the entropy guarantee itself? | 27 | [TeX](paper/sparse_clock.tex) |

See [which results supersede earlier statements](REVIEW.md#which-results-supersede-earlier-statements) before treating an open question in an individual paper as current.
