# What two autocorrelation lags reveal about Markov networks

[![Reproduce the papers](https://github.com/R1kieL/two-lag-markov-affinity/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/two-lag-markov-affinity/actions/workflows/reproduce.yml?query=branch%3Amain) · [Release v0.1](https://github.com/R1kieL/two-lag-markov-affinity/releases/tag/v0.1) · [Standalone study with code](https://github.com/R1kieL/two-lag-markov-affinity/releases/download/v0.1/two-lag-rigidity-v0.1.zip)

**[Start with the nine-page paper](output/pdf/sharp_gap.pdf)** for the sharp cost of a measured gap. Read pages 1 and 9 for the result and an example.

A stationary scalar autocorrelation looks the same forward and backward. Yet two values can put a price on the driving hidden behind it. Write $r=\rho(h)$, $s=\rho(2h)$ and $d=r^2-s$. Under ordinary detailed balance, $s\ge r^2$. A violation can occur even when $1>r>s>0$ and the entire observed record is time reversible.

**Can the usual operator bound be reached?** Fix $0<r<1$ and let $d$ decrease to zero from above. Even arbitrarily large Markov networks can approach the leading bound only at $r=1/e$. The [new study](followup/rigidity/README.md) proves strictness elsewhere. How much extra affinity is needed remains open. Read [pages 1–2 and 5](followup/rigidity/output/pdf/rigidity.pdf) for the statement and reduction and pages 24–28 for the effect of pricing fewer cycles.

We vary the stationary finite irreducible Markov jump process and the centered, unit-variance real readout. Rates are constant, states are even under time reversal and the readout is instantaneous. The results concern population correlations. Equilibrium dynamics with odd variables such as velocities require a different test.

## How much driving is forced?

The cost is the largest absolute log ratio of forward to backward rate products on a simple cycle. For $0<d<1$ solve

$$
e^{-\theta\cot\theta}\sin\theta=\sqrt d,\qquad 0<\theta<\pi/2.
$$

**The sharp infimum given the gap alone is $2\pi\tan\theta$.** Keeping $r$ and $s$ separately usually raises the price. A known limit on simple-cycle length also changes the answer.

For example, observe a cosine on a five-site ring with rates 2 and 1. At $h\simeq0.452279$ the two correlations are about $0.355915$ and $0.100011$. At the exact lag maximizing $d$ the least possible affinity depends on the network class.

| Networks allowed | Infimum, using the exact data |
|---|---:|
| All finite networks | $2.882687553\ldots$ |
| Every simple cycle has at most five vertices | $5\log 2\simeq3.465736$ |

The cycle restriction allows more than five states. In this example even the whole autocorrelation gives the same two answers. Neither specifies a direction of circulation. With only the two correlations and a freely varying readout distribution, the infimum of **entropy production** is zero.

## Choose one next question

| Question | First place to look |
|---|---|
| Which pairs admit equilibrium? | [Classification and the distinction between zero cost and attainment](TWO_LAGS.md) |
| Can I use both values to tighten the cost? | [Fixed data, Section 6](output/pdf/finite_gap.pdf) and [small gaps, Section 17](output/pdf/prefactor.pdf) |
| What extra observation forces dissipation? | [One moment above order two, six pages](output/pdf/moment.pdf) |
| Where should I measure a balanced binary clock? | [Choosing two lags, fifteen pages](output/pdf/handful.pdf) |

[Guide to the 19 papers in the frozen set](GUIDE.md) · [Results and examples](RESULTS.md) · [Critical review and open problems](REVIEW.md) · [Reproduce the calculations](REPRODUCE.md)

With the [Python dependencies](requirements.txt) installed, run `python -B reproduce.py` for the four core checks. The [monochrome collection](output/pdf/collection.pdf) groups twelve papers for reference.

The [new study and its independent checks](followup/rigidity/README.md) are separate from the frozen collection. Run `python -B followup/rigidity/reproduce.py` to test it. The [earlier follow-up](followup/README.md) preserves special cases, quantitative estimates and a counterexample.

## Status, citation and reuse

These unsigned working papers overlap. AI assistance covered mathematical arguments, writing, code and verification. The calculations are reproducible checks on the examples. The proofs await independent human review. [Scope and attribution](REVIEW.md)

Cite the papers by title. [Collection and 19 papers](CITATION.bib) · [Earlier follow-up](followup/CITATION.bib) · [Equality in the two-lag response bound](followup/rigidity/CITATION.bib) · [Software citation](CITATION.cff)

The papers, TeX sources, original figures and documentation use CC BY 4.0 with attribution to R1kieL. The Python code and reproduction workflow use MIT. [License terms](LICENSE) · [Research portfolio](https://github.com/R1kieL)
