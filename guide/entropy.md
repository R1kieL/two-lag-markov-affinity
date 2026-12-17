# Dissipation and hidden states

[Start](../README.md) · [Paper index](README.md) · [Review status](REVIEW.md) · [Reproduction](../checks/README.md)

Start with [the six-page moment paper](../output/pdf/moment.pdf) for a general readout. For a balanced sign, the amount of information changes with the data supplied. For nonzero error on a curve or at chosen times, use [the finite-resolution map](resolution.md).

For the two-lag problem, take a real centered unit readout and set $r=\rho(h)$, $s=\rho(2h)$ and $d=r^2-s$. Assume stationarity, continuous time, finitely many even states, time-independent rates and irreducibility. Each section defines its own variables. In particular $r$ may denote a lag ratio in the design problems and a correlation in the affinity problems.

Run the examples from the repository root.

## Which networks minimize the small-gap entropy cost?

At fixed $0<r<1$ and $q>2$, let $M=\mathbb E|f|^q$ for a centered unit probe. The [entropy-prefactor paper](../output/pdf/entropy_prefactor.pdf) reduces the leading cost to a convex variational function of $(M-1)/d$, uniformly in $M$ as $d\downarrow0$. For fixed $M>1$ it identifies the optimal leading constant multiplying $d^{q/(q-2)}/(M-1)^{2/(q-2)}$ by a separate variational formula. Numerical evaluation of the unrestricted infima remains open in general.

For a balanced sign, if sets of vanishing stationary mass carry a vanishing fraction of dissipation, the exact coefficient reduces to a one-variable maximum. A square attains it. Without this condition a six-state model is strictly cheaper at every $0<r\le e^{-4}$. At $r=e^{-4}$ the nonconcentrating optimum is about 78.7153 and the rare-state trial has coefficient 48.9350. The latter is an upper bound on the unrestricted optimum. [Comparison figure](../figures/entropy_prefactor.pdf) · [Checks](../checks/verify_entropy_prefactor.py) · [Figure source](../checks/entropy_figures.py)

## Inferring dissipation from one additional moment

The maximum cycle affinity describes the strength of driving around a cycle. The stationary entropy production rate also depends on how frequently current flows. With only two normalized autocorrelations this rate has infimum zero throughout the feasible region. The [six-page moment note](../output/pdf/moment.pdf) shows what changes if the standardized absolute moment $M=\mathbb E|f|^q$ is known or bounded above for any $q>2$.

**The calculator needs no cycle cap or mixing estimate.** Supply the two normalized correlations, then an upper bound on the absolute moment of the centered, unit-variance readout. The default order is four, with no subtraction of three. The first lag sets the time unit.

~~~text
python -B checks/moment_bound.py 0.5 0.24 2 --order 4 --lag 1
python -B checks/moment_bound.py 0.5 0.24 2 --r-error 0.001 --s-error 0.001
~~~

These commands give rate bounds of 0.000247898825 and 0.000159204273 in units of $k_B$ per unit time, rounded down. Readings are interpreted as exact decimal or rational inputs. The second command assumes simultaneous deterministic error bounds. A measured sample moment does not by itself establish a population upper bound. A zero output is inconclusive. [Calculator](../checks/moment_bound.py) · [Full-generator checks](../checks/verify_moment.py)

Let $\Delta=\max(0,-r,r^2-s,s-r)$. For a fixed finite moment the entropy-production infimum is zero exactly when $\Delta=0$ among feasible pairs. For small positive departures with $r$ bounded away from one, the optimal order of the entropy produced per lag is

$$
\Delta\left(\frac{\Delta}{M-1+\Delta}\right)^{2/(q-2)} .
$$

The multiplicative constants can depend on the order and on the chosen upper limit for $r$. For $q=4$ this is $\Delta^2/(M-1+\Delta)$. Six- and eight-state realizations show how to vary the occupied fraction of a driven square while preserving the desired correlations exactly. They have time-reversal-invariant stationary readout laws. No sharp finite-data prefactor is claimed.

## How much can a two-valued record reveal?

The [binary paper](../output/pdf/binary_clock.pdf) treats an instantaneous sign with stationary probabilities one half each. Let $u=(1-r)/2$ be the probability that consecutive sampled signs differ. The probability of seeing a change in **both** adjacent intervals is $B=(1-2r+s)/4$. For a positive gap write $c=B/u^2$ and $z=\sqrt{1-c}$. All these quantities follow from the same two correlations. A flip in the observations need not represent a single microscopic jump.

As $u$ tends to zero, the minimum entropy produced per sampling interval is asymptotic to $2u z\operatorname{artanh}z$, uniformly in $0<z<1$. The required cost can tend to zero, approach a positive value or diverge even while both correlations approach one. When the two data are given at finite lag, [the sign calculator](../checks/binary_bound.py) gives conservative lower bounds using the two strict continuous-time improvements in Section 3.

~~~text
python -B checks/binary_bound.py 0.5 0.24 --lag 1
python -B checks/binary_bound.py 0.5 0.24 --lag 1 --r-error 0.001 --s-error 0.001
~~~

These inputs give continuous-time rate floors of 0.027286870769 and 0.021804059264 in units of $k_B$ per unit time. Use the binary calculator only when the two levels are known to be equally likely. Its interval mode assumes the supplied simultaneous errors are valid. A zero result is inconclusive.

**State count is a separate resource.** Here $n$ bounds the total number of microscopic states. At each fixed $n\ge4$ and sufficiently small $u$, the smallest possible $c$ is given by a directed ring split into two contiguous sign classes as equal in size as possible. Its one-way rates have infinite entropy production. Positive reverse rates can approach the same boundary. Sections 11–17 characterize the entropy price of that approach. For example, along $c=(63/4)u^2$ the optimal costs with six and seven states have leading terms $5u\log(1/u)$ and $2u\log(1/u)$. For general caps the onset of these asymptotics has no calibrated threshold. [State diagrams](../figures/binary_clock.pdf) · [Tests](../checks/verify_binary_clock.py) · [Rational series and 110-digit calculations](../checks/verify_frontier.py)

### When a fourth state preserves every autocorrelation

For any finite-cost **three-state** model of a balanced binary signal with $d>0$ at some lag, Theorem 11 constructs a four-state model preserving the sign frequencies and the **entire** autocorrelation curve. Its largest absolute cycle affinity is less than $9/(8\sqrt{2})$ times the original, and its entropy production is less than $9/16$ times the original. The square has a reversible sign law. The triangle and square can still be distinguished by measuring the two dwell-time distributions. The [four-state paper](../output/pdf/curve.pdf) establishes optimality for the uniform guarantees and, at the four-state cap, both curve-specific minima.

Theorems 9 and 10 reduce both three-state cost minima to scalar functions at arbitrary lags, allowing unequal frequencies when the singleton sign is specified. At $r\ge0$ the two functions are strictly log convex on their common finite-cost interval and have distinct minimizers. The [triangle calculator](../checks/triangle_cost.py) encloses each minimum separately by interval arithmetic, using exact normalized correlations with $d>0$. The default singleton probability is $1/2$. With unequal probabilities and an unknown assignment, test both choices and take the better feasible result for each cost. The calculator can leave a boundary case unresolved.

~~~text
python -B checks/triangle_cost.py .5 .24
python -B checks/triangle_cost.py .05 0 --singleton 1/3
~~~

At $r=.5$, $s=.24$ for balanced signs the minima are between 3.2156455339 and 3.2156455340 for affinity and between 0.2526381829 and 0.2526381830 for entropy per lag. A single four-state square fits **these two numbers** with costs below 2.415400 and 0.119198. That example uses a separate construction from the whole-curve comparison. [Triangle checks](../checks/verify_triangle.py)

### How many states do two numbers require?

For a balanced binary signal, a singleton sign class contributes $u^2/2$ to $B$. The exact three-state feasibility boundary is given by a directed triangle at positive $r$. With at most four states and $0<u\le .01$ the exact boundary is a directed square. Solve $e^{-a}\cos a=1-2u$ for $0<a<\pi/4$. Then $s\ge e^{-2a}\cos(2a)$, with equality only at that square. Theorem 7 gives a separate five-state exclusion under its small-overlap condition. The exact five-state boundary over this finite interval remains open.

The [state calculator](../checks/state_bound.py) uses only the Python standard library. It accepts simultaneous deterministic errors with $0<u\le .04$ and $0<B<u^2$ throughout the specified rectangle. The lower certificate excludes smaller models. The upper certificate proves existence of a finite-entropy model using at most six states when a tested ring works. A missing upper certificate is inconclusive. Neither certificate determines the actual chain size.

~~~text
python -B checks/state_bound.py .98 .960012 --r-error .0000001 --s-error .0000001
python -B checks/state_bound.py .93 .860147 --r-error .000015 --s-error .000015
~~~

| First correlation | Second correlation | Absolute error allowed on each | Smallest compatible state count |
|---:|---:|---:|---:|
| 0.98 | 0.9602800 | 0.0000001 | 3 |
| 0.98 | 0.9600200 | 0.0000001 | 4 |
| 0.98 | 0.9600120 | 0.0000001 | 5 |
| 0.98 | 0.9600048 | 0.0000001 | 6 |
| 0.93 | 0.8601470 | 0.0000150 | 6 |

With $n\ge4$ and a sufficiently small **fixed** $u$, let $\epsilon=B-u^2c_n(u)$ tend to zero from above. Theorem 8 gives the additive constants as well as the logarithmic divergence of both minimum costs. Each minimum is attained by a unique bidirectional ring up to labeling near this boundary. At $n=4$, $u\le .01$, the two optimizing rings differ for sufficiently small positive slack, despite matching at leading order. The slack threshold is not estimated. [Finite-state checks](../checks/verify_state_bound.py)

## How much does a fourth state buy?

The [four-state paper](../output/pdf/curve.pdf) treats a centered sign with equal stationary probabilities. For a given autocorrelation at **all** lags, fix the smallest possible entropy production rate $\sigma$ or the smallest possible maximum absolute cycle affinity $\mathcal F$. The complete observed trajectory law can change. The paper uses different information from the two-sample optimization below.

Let $T$ range over finite-cost binary three-state models with a positive gap at some lag. Replace each with the cheapest model that preserves its sign frequencies and entire autocorrelation. Even if the replacement can have arbitrarily many states, the supremum of the optimal entropy ratio to $T$ is exactly $9/16$. For affinity it is $9/(8\sqrt2)$. Both suprema are approached on the same family of triangles. This resolves the optimality question for the factors in the earlier binary paper. A single four-state square attains the optimal uniform guarantees.

For each curve from these triangles, the square minimizes both costs separately at a cap of four states. This also holds for every $\rho(t)=e^{-at}\cos(akt)$ with $a>0$ and $0<k<1$. For every such damped cosine a six-state fit can reduce entropy further. Its optimality over all six-state fits remains open. In the family of Section 11, a less dissipative fit to the cosine reveals a time arrow in a four-time product while every three-time sign distribution remains invariant under reversal. Section 18 gives the statistic. Four-time products and four samples of the autocorrelation are different observations.

### Four measured lags

Suppose the population correlations at $h,2h,3h,4h$ are $0.5,0.24,0.11,0.0476$. With at most four states, those four numbers fix the full curve and the two minimum costs. With three of them the curve can vary. All entries below reproduce the same full curve. The additional states in the last row reduce entropy by about $0.137\%$ compared with the optimal square.

| Model | Maximum affinity | Entropy per lag in units of $k_B$ |
|---|---:|---:|
| Three-state optimum | 4.13342822 | 0.28847142 |
| Four-state optimum | 2.41539904 | 0.11919726 |
| Six-state example | 2.64232481 | 0.11903453 |

The [four-sample calculator](../checks/curve_cost.py) requires a balanced binary readout and a cap of four states. In exact mode it tests the damped cosine recurrence in Section 12. Frequencies above the first branch can alias but cannot lower the two minima. With simultaneous absolute errors, it gives one-sided certificates near a damped cosine using Sections 14–17. The effective error includes any mismatch of the last two inputs with the fitted recurrence. It does not assign statistical coverage or assume a rate cutoff.

~~~text
python -B checks/curve_cost.py .5 .24 .11 .0476
python -B checks/curve_cost.py .5 .24 .11 .0476 --error 1e-6 --mesh 3 --shift 4
~~~

The second command certifies affinity at least 2.30146 and entropy per lag at least 0.067767. The mesh and shift are optional proof parameters. They call for no extra samples. An inconclusive test gives no evidence for reversibility. [Checks](../checks/verify_curve.py) · [Proofs](../paper/curve.tex)

## Does the fifth state help at finite frequency?

Yes, for a proved interval. For every $k>\kappa$ with $.52367819<\kappa<.52367820$, there is a five-state fit strictly below the four-state optimum $2k\operatorname{artanh}k$. This is a sufficient threshold. For $k=.99$ the four-state minimum is about 5.24037 and a rational five-state fit costs about 5.02178. The six-state trial costs about 4.80453. The last two costs are upper bounds.

The [state hierarchy paper](../output/pdf/hierarchy.pdf) also treats the other end of the parameter range. For weak driving, $S_5=2k^2+(2/3)k^4+o(k^4)$, so a fifth state makes no improvement through fourth order. A sixth improves the fourth-order coefficient. Whether the fifth ever helps for arbitrarily small $k$ remains open.

The [split construction](../checks/split_clock.py) returns exact rational rates with the optional print flag. It checks the full two-dimensional generator action by fractions and certifies strict gains with interval logarithms. Its search at a chosen frequency is sufficient only. The high-precision power mode evaluates the explicit trials for $1-k=10^{-p}$.

~~~text
python -B checks/split_clock.py
python -B checks/split_clock.py --k .6 --rates
python -B checks/split_clock.py --power 120
~~~

### How fixed sampling can conceal a divergent cost

The following table reports the **limiting minimum entropy rate divided by $L$**. The two-lag row uses $h=.01$. The eight lags are $h,2h,\ldots,6h,\sqrt2 h,2\sqrt2 h$ at the same $h$. Targets are exact population data.

| Observations | At most 4 | At most 5 | At most 6 | Any finite size |
|---|---:|---:|---:|---:|
| Two lags | 1 | 0 | 0 | 0 |
| Eight lags | 1 | 3/4 | 1/2 | 0 |
| Entire curve | 1 | 3/4 | 1/2 | 1/2 |

Zeros in this table mean bounded rates divided by a diverging logarithm. Even all joint sign probabilities at any one fixed finite set of times can be realized at bounded cost as $k\uparrow1$ when state count is unrestricted. Section 17 proves exact realization with strictly positive rates and a reversible sign law for the square data. A schedule shrinking with the target gives a different result. At $h=1-k$ just two lags already recover the unrestricted leading coefficient $1/2$.

The [word certificate](../checks/finite_words.py) verifies an explicit construction for the five times $0,1,2,3,4$. All 32 probabilities from the square are reproduced by 160 states at entropy rate below 3.61 throughout $.999\le k\le1$. Fitting the entire autocorrelation costs more than 4.79 even without a state cap. The exact mixing weights are defined by a linear system. Rounded values alone do not specify an exact fit.

~~~text
python -B checks/finite_words.py
python -B checks/finite_words.py --k .99999
python -B checks/verify_hierarchy.py
~~~

[Full proof](../paper/hierarchy.tex) · [Computational checks](../checks/verify_hierarchy.py)

## How many hidden states does a binary clock need?

[Integrated paper](../output/pdf/clock.pdf) · [Standalone source](../paper/clock.tex) · [Checks](../checks/verify_clock.py)

For a balanced sign with $\rho(t)=e^{-t}\cos(kt)$, $0<k<1$, let $S_n(k)$ be the infimum of microscopic entropy production rate over fits at **all** lags with at most $n$ states. Write $L=\log(1/(1-k))$. As $k$ tends to one,

$$
\begin{aligned}
S_4(k)&=2k\operatorname{artanh}k=L+\log 2+o(1),\\
S_5(k)&=\tfrac34 L+\tfrac12\log L+\tfrac14(2+\log(27/4))+o(1),\\
S_6(k)&=\tfrac12 L+O(1),\qquad S_\infty(k)=\tfrac12 L+O(1).
\end{aligned}
$$

The double logarithm in the five-state optimum is forced by two internal flows. Any five-state fit within $o(1)$ of optimality has one stationary mass asymptotic to $1/(2L)$ and the other four tending to $1/4$. Fixing the smallest mass to $y/(2L)$ for any fixed $y>0$ adds $(y-1-\log y)/2+o(1)$ to the optimum. Six states can correlate consecutive visits and keep every internal pair bidirectional at the limit. The six-state construction has residual 2.80460643 after subtracting $L/2$ in the limit. The optimal residual is open.

### Exactly how many short lags force this curve?

Assume $.9\le k<1$ and a known state cap. For any $0<h\le.01$ the following schedules work. The sample counts are minimal among choices of distinct positive lags below $\pi/k$, with the marginal and normalization already known.

| State cap | Fewest short lags | A sufficient schedule |
|---|---:|---|
| 4 | 4 | $h,2h,3h,4h$ |
| 5 | 5 | $h,2h,3h,4h,5h$ |
| 6 | 7 | $h,2h,3h,4h,5h,6h,\sqrt 2 h$ |

With a cap of six, even an infinite grid of integer multiples of a fixed step can miss a fast damped sine. Six arbitrary short lags also fail, by a separate perturbation argument. These are exact population results for recovering the curve. They do not establish the number of samples needed to estimate a cost with noise or to recover the hidden generator. With no state cap any fixed finite list can miss a divergent cost.

For a different goal, [six readings can suffice](REVIEW.md#why-both-seven-and-six-readings-appear) at $k=1$ to recover the full-axis entropy cost within bounded additive error. The measurement times can then depend on the error tolerance. See the [proof map](resolution.md).

Run `python -B checks/verify_clock.py` with mpmath. Sections 3–5 of the paper give explicit generators, Sections 6–13 prove necessity including the mass penalty, and Sections 14–17 settle the sample counts. The script checks exact generator identities with fractions, evaluates entropy down to $1-k=10^{-1000}$ and tests a nonuniform six-lag example by matrix exponentiation.

## Can one extra lag expose divergent dissipation?

[Sampling and entropy paper](../output/pdf/grid.pdf) · [Source](../paper/grid.tex) · [Checks](../checks/verify_grid.py) · [Interval certificate](../checks/grid_certificate.py) · [Precision calculator](../checks/grid_precision.py)

Consider an equally likely binary signal, at most six hidden states and target correlations $r_k(t)=e^{-t}\cos(kt)$ with $.9\le k\le1$. Competing models need only fit the observed values and the marginal. Write $\delta=1-k$ and $L=\log(1/\delta)$. For a **fixed** $0<h\le.01$, the minimum entropy rate as an infimum has the following behavior as $k\uparrow1$.

| Exact population correlations | Minimum rate |
|---|---|
| Every positive integer multiple of $h$ | Bounded, including at $k=1$ |
| Any fixed set of at most six lags in $(0,\pi)$ | Bounded, including at $k=1$ |
| First six multiples plus $\xi h$ with positive rational $\xi$ | Bounded, including at $k=1$ |
| First six multiples plus $\xi h$ with positive irrational $\xi$ | $L/2+O(1)$, infinite at $k=1$ |

A strictly positive six-state generator can hide a damped sine between grid points even at the boundary. This resolves a question left open by the curve-identification result in the clock paper. Seven fixed short lags are also the fewest that can force diverging microscopic entropy. This number depends on the state cap.

**Finite precision changes the conclusion.** With simultaneous deterministic absolute tolerance $\epsilon>0$ on the seven correlations and $\xi=\sqrt2$, the minimum is of order $\min\{L,\log\log(1/\epsilon)\}$ as $\delta,\epsilon\to0$. The same order holds with the entire integer grid exact and tolerance only on the extra point. For any positive ratio replace the second term by $\log(2+B)$ with

$$
B=\min_{m\ge1}\left\{m+\log^+\left(\frac{|\sin(\pi m\xi)|}{\epsilon}\right)\right\},
$$

where $m$ is integral and $\log^+0=0$. This arithmetic quantity controls an asymptotic order with unspecified comparison constants. Sections 16–17 give a criterion for the double logarithm and a continued-fraction algorithm.

At $h=.01$ and $\delta=10^{-100}$ the certified grid fit costs below $68.026$. Requiring exact agreement also at $\sqrt2 h$ forces a cost above $116.57$. The first model misses that extra point by about $3.86\times10^{-638}$. The same fit agrees within $10^{-457}$ at every real time $t\ge.01$. The certificate proves existence by an interval contraction. Printed rates alone specify only an approximation.

**A fixed delay limits recovery.** With the same six-state cap and $k=1$, any fixed interval of positive length bounded away from zero gives order $\log\log(1/\epsilon)$ even if measured throughout. The whole positive axis, allowing arbitrarily small lags, gives order $\log(1/\epsilon)$. See Section 19 for the joint limit.

**When the sampling step can change**, take $h=(3\epsilon)^{1/3}$. At $k=1$, measuring $h,2h$ to tolerance $\epsilon$ forces a minimum rate of $\tfrac16\log(1/\epsilon)+O(1)$ even with unrestricted finite state count. This is a population statement with a known decay time. It assumes the same tolerance remains achievable at the smaller lags. The two-lag calculation below uses the target as the center of each error interval. For other centers use the [binary calculator](../checks/binary_bound.py).

~~~text
python -B checks/grid_certificate.py
python -B checks/grid_precision.py --digits 637
python -B checks/grid_precision.py --ratio 1.414 --digits 637
python -B checks/grid_precision.py --two-lag --digits 6
python -B checks/verify_grid.py
~~~
