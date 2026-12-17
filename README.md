# Can two autocorrelations reveal hidden driving?

A signal can look identical in reverse. Two numbers from it can still rule out equilibrium in the network behind it.

**The five-state example.** On a ring with jump rates 2 and 1, a cosine readout has correlation **0.356** at lag $h\approx0.452279$ and **0.100** at $2h$. Both are positive and falling. At ordinary detailed balance, the second value must be at least the square of the first, about **0.127**. How much driving does that shortfall require?

**[Read the graph and both papers · 38 pages](output/pdf/readers/two-lags.pdf)** · [Download the two-paper ZIP](https://github.com/R1kieL/two-lag-markov-affinity/releases/download/v0.2/two-lags-core-v0.2.zip) · [Run the checks](checks/README.md)

## Start with one question

| Question | Paper | Shortest route |
|---|---|---|
| What does the shortfall alone tell us? | [Sharp bound, 9 pages](output/pdf/sharp_gap.pdf) | See the ring on page 9 and the result on page 1. The proof starts on page 2. |
| What if we keep the first correlation fixed? | [Equality, 28 pages](followup/rigidity/output/pdf/rigidity.pdf) | Read pages 1–2 for the statement, page 5 for the reduction and page 28 for the comparison. |

Cycle affinity is the log ratio of forward and reverse rate products around a simple cycle. We minimize the largest absolute affinity. In the example its infimum is about **2.883**. If every simple cycle has at most five vertices, the minimum rises to **3.466**. Neither number gives the direction of the current.

**Why a second paper?** For each positive shortfall, there is just one first correlation that makes driving cheapest. It tends to $1/e$ as the shortfall shrinks. Now hold the first correlation $0<r<1$ fixed. Even with arbitrarily many states, the leading operator bound for that $r$ can be approached only at $r=1/e$. The [size of the extra cost](guide/affinity.md#how-the-two-results-fit-together) elsewhere remains open.

Both results concern exact population correlations of an instantaneous, centered, unit-variance real readout on a stationary, irreducible finite Markov jump process with constant rates and time-reversal-even states. Equilibrium systems with velocities can require a different test.

## Explore a different question

[Cycle affinity](guide/affinity.md) · [Dissipation and hidden states](guide/entropy.md) · [Measurement design](guide/measurement.md)

[All papers and which results to cite](guide/README.md) · [Review status](guide/REVIEW.md) · [Code and licenses](checks/README.md#citation-and-reuse)

[Reader edition v0.2](https://github.com/R1kieL/two-lag-markov-affinity/releases/tag/v0.2) · [![Reproduction checks](https://github.com/R1kieL/two-lag-markov-affinity/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/two-lag-markov-affinity/actions/workflows/reproduce.yml?query=branch%3Amain)

Unsigned working papers developed with OpenAI Codex. The proofs await independent human review.
