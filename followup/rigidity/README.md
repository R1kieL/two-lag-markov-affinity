# When can a Markov network reach the two-lag response bound?

[Paper, 28 pages](output/pdf/rigidity.pdf) · [TeX](rigidity.tex) · [Run the checks](reproduce.py) · [Cite by title](CITATION.bib)

**At only one first correlation, $r=1/e$, if the budget applies to every simple cycle.** The proof allows arbitrarily many states, arbitrarily slow hidden dynamics and arbitrary standardized readout amplitudes. It also explains how the answer changes if a smaller set of cycles is charged.

This unsigned working paper was developed with OpenAI Codex and awaits independent review. The main arguments and both figures are in the TeX source. The two main questions can be reviewed independently.

## Two numbers and two prices

Measure the population autocorrelation of a centered, unit-variance real state function on a stationary, irreducible, finite continuous-time Markov chain. Rates are constant, microscopic states are even under time reversal and the readout is instantaneous. Write $r=\rho(h)$ and $d=r^2-\rho(2h)$. At ordinary detailed balance, $d\le 0$.

Fix $0<r<1$ and let $d$ approach zero from above. For each pair, minimize the largest cycle affinity, the absolute log ratio of the forward and reverse rate products. Read “minimum” as an infimum over networks and readouts reproducing both measurements exactly. Put

$$
 a=-\log r,\qquad M(a)=\max_{b>0}\sqrt{ab}\int_0^1 e^{-ua-(1-u)b}\,du .
$$

| Which cycles count? | Leading coefficient of $\sqrt d$ | Where to look |
|---|---|---|
| Every simple cycle | Strictly above $2\pi/M(a)$ for $r\ne 1/e$. Exactly $2\pi e$ at $r=1/e$. | Theorems 1 and 2, pages 1–23 |
| Only the cycles used in a chosen positive decomposition of the stationary current | Exactly $2\pi/M(a)$ for all $0<r<1$ | Theorem 3 and page 28 |

In the second problem the decomposition is also optimized. Alternating steps on two identical driven rings can trace a simple cycle with twice the charge of either ring. This is why a construction for the second row cannot simply be used in the first.

**What remains open.** At $r=e^{-2}$ the second coefficient is about $18.97322435$. We prove a strict increase over the unrounded value in the first row. We do not compute that increase. Neither result identifies a direction of the stationary current or an entropy production rate.

## How to review the argument

* **Start on pages 1, 2 and 5.** A sequence reaching the operator bound would require two coordinates with different decay rates that jointly saturate an area inequality. Theorem 2 rules that out. Page 8 shows why a rare active ring cannot be discarded by clipping the readout at a fixed height.
* **Try to break the rigidity proof.** On pages 6–7 all detours must stay in the original graph. On page 11 the constant and varying terms in the area must be orthogonal. Balance alone does not suffice. On page 15 the perturbation can reverse edges. Pages 16–21 bound the accumulated errors after a change of clock. On pages 22–23 the window spacing and the diameter cutoff have different limit orders.
* **For a shorter independent check, read pages 24–28.** For any finite list of distinct positive lags whose data are achievable at finite sector cost and are not all one, Theorem 3 gives the exact infimum over positive current decompositions in terms of the least operator sector constant. It includes the case of a cap on the lengths of the used cycles. Uniform approximation of one correlation curve and exact interpolation at finitely many times are separate steps.
* The final observation on page 23 combines the new strict inequality with the fixed-cap theorem of the companion paper cited there. This is the only comparison that requires that companion theorem.

## Reproduction

From this directory in a fresh Python 3.12 environment, run

~~~text
python -m pip install -r requirements.txt
python -m pip check
python -B reproduce.py
~~~

For the complete rebuild, install Tectonic separately and run

~~~text
python -B reproduce.py --full --identical
~~~

Use `--tectonic PATH` if needed. The first build may require downloading TeX packages. Use `--keep PATH` to retain the files in a new directory. The driver copies only sources and the [dependency list](requirements.txt) into an empty directory, runs both scripts, builds the PDF with a fixed timestamp and audits the outline and link targets. It reads the supplied PDF for comparison only after the build. Omit `--identical` to allow different bytes with a different build environment.

* [Rigidity tests](check_rigidity.py) use rational arithmetic for paths, the projection and the logarithmic average, symbolic identities for the clock, and interval arithmetic for the example on page 5. Negative controls include a wrong correction sign and omission of interpolation at a layer threshold. The numerical tests cover negative signed steps, large offsets, rare states and nonuniform meshes.
* [Product tests](product_cycles.py) compare a labeled chain with its count process, check the drift and covariance as the number of rings increases and match three sample times by a positive mixture. The matrices in the examples are small enough to run locally. The number of count states still grows quickly with the number of planes or polygon size.

The reference system used Windows, Python 3.12.5, the pinned dependencies and Tectonic 0.17.0+20260731. The checks use synthetic inputs. They cannot establish the limiting theorems, formal correctness or priority.

## Relation to earlier work

[Pietzonka, Barato and Seifert, Eq. (18)](https://arxiv.org/pdf/1605.07542) use cycles aligned with the stationary current. [Ohga, Ito and Kolchinsky, Eq. (8) and Supplement B.3](https://arxiv.org/pdf/2303.13116) give the decomposition-based lower bound. Theorem 3 constructs the matching infimum at prescribed lag data. The all-cycle proof uses a distance partition related to [Chepoi and Dragan](https://doi.org/10.1006/eujc.1999.0381) and a [Cayley transform](https://doi.org/10.4310/jdg/1214440849) related to [circles in Heisenberg coordinates](https://doi.org/10.1007/s00208-015-1350-5). The graph estimates, time reparametrization and summation over copies are derived in the paper. This selective comparison is not an exhaustive literature review.

## Version and reuse

[Version 0.1](https://github.com/R1kieL/two-lag-markov-affinity/tree/v0.1/followup/rigidity) · [All papers](https://github.com/R1kieL/two-lag-markov-affinity/tree/v0.1) · [Software citation](https://github.com/R1kieL/two-lag-markov-affinity/blob/v0.1/CITATION.cff)

For the unsigned paper, use the [title-first reference](CITATION.bib). The paper, TeX source, original figures and documentation use CC BY 4.0 with attribution to R1kieL. The Python code uses MIT. [License terms](LICENSE)
