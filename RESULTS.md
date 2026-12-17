# Results and worked examples

[Start here](README.md) · [Question index](GUIDE.md) · [Scope and open questions](REVIEW.md) · [Reproduction](REPRODUCE.md)

For the two-lag problem, take a real centered unit readout and set $r=\rho(h)$, $s=\rho(2h)$ and $d=r^2-s$. Assume stationarity, continuous time, finitely many even states, time-independent rates and irreducibility. Each section defines its own variables. In particular $r$ may denote a lag ratio in the design problems and a correlation in the affinity problems.

## A sharp bound from the gap alone

For $0<d<1$ solve the strictly increasing scalar equation

$$
e^{-\theta\cot\theta}\sin\theta=\sqrt d,\qquad 0<\theta<\pi/2,\qquad k=\tan\theta.
$$

The infimum of the largest cycle affinity is $2\pi k$. If every simple cycle visits at most $N$ states, the minimum is $2N\operatorname{artanh}(k\tan(\pi/N))$ when $k<\cot(\pi/N)$. Above or at this threshold there is no finite-affinity realization with that cap. The cap allows networks with more than $N$ states.

Uniform rings supply the sharp examples. They all have the same damped cosine autocorrelation. For the first cosine on a five-state ring with clockwise and reverse rates 2 and 1, the maximizing lag for $d$ is $h_*=0.452278994780\ldots$. With a cap of five, the bound recovers $5\log 2$ exactly. With no cap, the infimum is $2.882687553257\ldots$ even if the entire autocorrelation is given. The measured stationary signal can have exactly the same law under time reversal.

Theorem 4 shows that every finite minimizer with a cycle cap of $N$ can be partitioned into $N$ classes with the same rates between classes as a uniform ring. Extra microscopic states are possible. On a ring, changing only the phase of a cosine readout can turn a time-reversible signal into one that reveals every state, while preserving all its autocorrelations.

At fixed $d$ the unique minimizing first correlation is $r_d=e^{-\theta\cot\theta}\cos\theta$. Prescribing another $r$ raises the infimum strictly. The [sharp-bound paper, Sections 4–6](output/pdf/sharp_gap.pdf) controls the whole correlation near equality and shows that the excess cost is of order $\sqrt d\,(r-r_d)^2$ on compact positive first-correlation intervals for small $d$. At $r=1/e$ this yields the next term $+(\pi e^3/3)d^{3/2}$ for unrestricted networks.

## What survives near the maximum gap?

The [stability paper](output/pdf/stability.pdf) fixes a maximum simple-cycle length $N$ and a positive upper bound on absolute cycle affinities. Write $Y^2$ for the resulting maximum gap, $\delta=1-\sqrt d/Y$ and $\Sigma_*$ for the entropy produced per sampling interval by the uniform ring at that maximum.

* For fixed standardized fourth moment $M_4$, the least limiting entropy production per interval as $\delta\to0$ is $\chi_N\Sigma_*/M_4$, with $\chi_3=9/8$, $\chi_4=1$ and $\chi_N=3/2$ for $N\ge5$. The feasible limiting moment range begins at one for $N=3,4$ and at $3/2$ otherwise. No mixing assumption enters this result.
* At least $\lceil N/2\rceil$ distinct readout values are necessary to approach the ceiling. The count is attainable. Unbounded amplitudes at vanishingly rare states cannot circumvent the threshold.
* Given a bounded readout and a uniform Poincaré inequality for the symmetric part of the generator, one partition into $N$ classes reproduces the ring transition probabilities with $O(\sqrt\delta)$ error in stationary root mean square, uniformly over time. Instantaneous class rates need additional control of the exit rates. The estimates contain unspecified constants.

A path of triangles attains the exceptional limiting value with binary readings. Rapid jumps to reversible leaves explain why transition probabilities and generator entries behave differently. [Figures](figures/stability.pdf) · [Figure code](stability_figure.py) · [Checks](verify_stability.py)

## Retaining the two measurements separately

The [fixed-data paper](output/pdf/finite_gap.pdf) proves a strict separation between the one-step contraction problem and the continuous-time generator problem at every $0<r^2-s<1-r^2$. A sequence of finite semidefinite tests converges to the infimum $K_{\rm ct}$ over real contraction generators in all finite dimensions. The intermediate clock points are auxiliary variables. They require no additional observations.

| Five-state data | Certified interval for $K_{\rm ct}$ | Lower bound on affinity, no cap | Affinity interval, cycle cap of five |
|---:|---:|---:|---:|
| $h=0.100$ | $(0.303400,0.303421912)$ | 1.906318 | $(2.24111,2.24174)$ |
| $h=0.359$ | $(0.451725,0.451770027)$ | 2.838271 | $(3.40806,3.40930)$ |

Each sector interval has relative width below $0.01\%$. Its upper endpoint comes from a two-dimensional generator. The generator problem is a relaxation of the physical network problem. Only the lower endpoint transfers directly to a universal lower bound on cycle affinity. At $h=0.359$ with the cap of five, retaining both correlations improves the gap-only bound of about $3.36333$.

The last column uses separate Markov upper bounds from [joined pentagons, Sections 24–27](output/pdf/prefactor.pdf). Both correlations are fitted exactly. The network may have many more than five states. Relative to the printed lower endpoints, these intervals have widths below $0.029\%$ and $0.037\%$. They bracket infima over networks, even though a particular five-state source has affinity $5\log 2$.

Two dimensions do not suffice in general. At $r=-10^{-6}$ and $s=3r^2/4$, every planar generator has a sector cost more than 16.5 times that of an explicit three-dimensional construction. A five-state chain produces the same observations with maximum affinity below $0.08202$. The ratio of planar to unrestricted sector costs diverges along this family. Sections 8–10 give the exact leading sector cost as both correlations tend to zero in the specified directions, with matching Markov constants for caps three and four. Exact planar optimality for the two positive examples above remains open.

## The cost of a small autocorrelation gap in Markov networks

For a stationary, finite-state jump process let $0<r=\rho(h)<1$ and $d=r^2-\rho(2h)>0$. Over all hidden networks and real instantaneous probes reproducing these numbers, the least possible maximum cycle affinity obeys

$$
F_*(r,d)=C(r)\sqrt d+O_r(d^{3/2}).
$$

The [working paper](output/pdf/prefactor.pdf) gives an equilibrium variational formula for $C(r)$ and evaluates its global minimum $2\pi e$ at $r=1/e$. It evaluates the coefficient for every $0<r<1$ under a maximum simple-cycle length of three or four. For general networks the scalar bounds differ by at most a factor $\pi/(2\sqrt2)$, with narrower numerical intervals at several first correlations. The exact scalar evaluation for unrestricted networks away from $1/e$ remains open.

### When is the scalar bound sharp under a cycle cap?

Set $a=-\log r$ and $b=b_*(a)$, the maximizer of $\sqrt{ab}(e^{-a}-e^{-b})/(b-a)$ with the continuous value at $a=b$. Call its maximum $M(a)$ and let $\tau=\max(a,b)/\min(a,b)$. For a cap of $N$ on simple-cycle length the scalar lower bound on the coefficient is $2N\tan(\pi/N)/M(a)$. [Theorem 9](output/pdf/prefactor.pdf) concerns the infimum defining this coefficient.

| Cycle cap | Equality with the scalar lower bound |
|---|---|
| Three or four | Every $0<r<1$. See Theorem 8. |
| Five | Equality at $\tau=1$ and at the six pentagon ratios in Section 24. Strict for $1<\tau<(5-\sqrt5)/2$. All other cases remain open here. |
| Six | Exactly $\tau=1,2$. |
| Any fixed $N\ge7$ | Exactly $\tau=1$, equivalently $r=1/e$. |

The fixed-cap proof uses longest cycles in each block. Equality may require a sequence of finite networks. Combining its strictness for $N\ge7$ with the [unrestricted proof, page 23](followup/rigidity/output/pdf/rigidity.pdf) now gives a positive separation uniform over these caps for each fixed $r\ne1/e$. No numerical separation is specified.

### Can arbitrarily large networks reach the operator bound?

**Only at $r=1/e$.** [Equality in the two-lag response bound, pages 1–5](followup/rigidity/output/pdf/rigidity.pdf) proves $C(r)>2\pi/M(a)$ elsewhere, uniformly on compact subsets of $(0,1)$ away from that point. There is no upper bound on readout amplitudes or kinetic rates, and no assumed lower bound on the spectral gap.

Pages 6–23 use the signed gains of all simple cycles. The proof rules out two nearly extremal coordinates with distinct positive decay rates. It allows cycles to share vertices and permits arbitrary positive stationary masses. The earlier [restricted results](followup/README.md) still give quantitative tests, including the penalty for finitely many readout levels at $1/e$.

### What if only a chosen cycle decomposition is charged?

[Theorem 3 on pages 24–27](followup/rigidity/output/pdf/rigidity.pdf) fixes any finite list of distinct positive lags. Assume the data are not all one and admit a finite operator sector cost $k$ in the sense of page 24. The infimum of the sector constant over finite Markov chains is also $k$. Optimizing the largest affinity among the cycles used in a positive decomposition of the stationary current gives $2\pi k$. A length cap $n$ on these cycles alone gives $2n\operatorname{artanh}(k\tan(\pi/n))$ below the threshold $k=\cot(\pi/n)$, with no finite price at or above the threshold. Other simple cycles can have larger affinity. [Checks and proof boundaries](followup/rigidity/README.md).

## Which networks minimize the small-gap entropy cost?

At fixed $0<r<1$ and $q>2$, let $M=\mathbb E|f|^q$ for a centered unit probe. The [entropy-prefactor paper](output/pdf/entropy_prefactor.pdf) reduces the leading cost to a convex variational function of $(M-1)/d$, uniformly in $M$ as $d\downarrow0$. For fixed $M>1$ it identifies the optimal leading constant multiplying $d^{q/(q-2)}/(M-1)^{2/(q-2)}$ by a separate variational formula. Numerical evaluation of the unrestricted infima remains open in general.

For a balanced sign, if sets of vanishing stationary mass carry a vanishing fraction of dissipation, the exact coefficient reduces to a one-variable maximum. A square attains it. Without this condition a six-state model is strictly cheaper at every $0<r\le e^{-4}$. At $r=e^{-4}$ the nonconcentrating optimum is about 78.7153 and the rare-state trial has coefficient 48.9350. The latter is an upper bound on the unrestricted optimum. [Comparison figure](figures/entropy_prefactor.pdf) · [Checks](verify_entropy_prefactor.py) · [Figure source](entropy_figures.py)

## Inferring dissipation from one additional moment

The maximum cycle affinity describes the strength of driving around a cycle. The stationary entropy production rate also depends on how frequently current flows. With only two normalized autocorrelations this rate has infimum zero throughout the feasible region. The [six-page moment note](output/pdf/moment.pdf) shows what changes if the standardized absolute moment $M=\mathbb E|f|^q$ is known or bounded above for any $q>2$.

**The calculator needs no cycle cap or mixing estimate.** Supply the two normalized correlations, then an upper bound on the absolute moment of the centered, unit-variance readout. The default order is four, with no subtraction of three. The first lag sets the time unit.

~~~text
python -B moment_bound.py 0.5 0.24 2 --order 4 --lag 1
python -B moment_bound.py 0.5 0.24 2 --r-error 0.001 --s-error 0.001
~~~

These commands give rate bounds of 0.000247898825 and 0.000159204273 in units of $k_B$ per unit time, rounded down. Readings are interpreted as exact decimal or rational inputs. The second command assumes simultaneous deterministic error bounds. A measured sample moment does not by itself establish a population upper bound. A zero output is inconclusive. [Calculator](moment_bound.py) · [Full-generator checks](verify_moment.py)

Let $\Delta=\max(0,-r,r^2-s,s-r)$. For a fixed finite moment the entropy-production infimum is zero exactly when $\Delta=0$ among feasible pairs. For small positive departures with $r$ bounded away from one, the optimal order of the entropy produced per lag is

$$
\Delta\left(\frac{\Delta}{M-1+\Delta}\right)^{2/(q-2)} .
$$

The multiplicative constants can depend on the order and on the chosen upper limit for $r$. For $q=4$ this is $\Delta^2/(M-1+\Delta)$. Six- and eight-state realizations show how to vary the occupied fraction of a driven square while preserving the desired correlations exactly. They have time-reversal-invariant stationary readout laws. No sharp finite-data prefactor is claimed.

## How much can a two-valued record reveal?

The [binary paper](output/pdf/binary_clock.pdf) treats an instantaneous sign with stationary probabilities one half each. Let $u=(1-r)/2$ be the probability that consecutive sampled signs differ. The probability of seeing a change in **both** adjacent intervals is $B=(1-2r+s)/4$. For a positive gap write $c=B/u^2$ and $z=\sqrt{1-c}$. All these quantities follow from the same two correlations. A flip in the observations need not represent a single microscopic jump.

As $u$ tends to zero, the minimum entropy produced per sampling interval is asymptotic to $2u z\operatorname{artanh}z$, uniformly in $0<z<1$. The required cost can tend to zero, approach a positive value or diverge even while both correlations approach one. When the two data are given at finite lag, [the sign calculator](binary_bound.py) gives conservative lower bounds using the two strict continuous-time improvements in Section 3.

~~~text
python -B binary_bound.py 0.5 0.24 --lag 1
python -B binary_bound.py 0.5 0.24 --lag 1 --r-error 0.001 --s-error 0.001
~~~

These inputs give continuous-time rate floors of 0.027286870769 and 0.021804059264 in units of $k_B$ per unit time. Use the binary calculator only when the two levels are known to be equally likely. Its interval mode assumes the supplied simultaneous errors are valid. A zero result is inconclusive.

**State count is a separate resource.** Here $n$ bounds the total number of microscopic states. At each fixed $n\ge4$ and sufficiently small $u$, the smallest possible $c$ is given by a directed ring split into two contiguous sign classes as equal in size as possible. Its one-way rates have infinite entropy production. Positive reverse rates can approach the same boundary. Sections 11–17 characterize the entropy price of that approach. For example, along $c=(63/4)u^2$ the optimal costs with six and seven states have leading terms $5u\log(1/u)$ and $2u\log(1/u)$. For general caps the onset of these asymptotics has no calibrated threshold. [State diagrams](figures/binary_clock.pdf) · [Tests](verify_binary_clock.py) · [Rational series and 110-digit calculations](verify_frontier.py)

### When a fourth state preserves every autocorrelation

For any finite-cost **three-state** model of a balanced binary signal with $d>0$ at some lag, Theorem 11 constructs a four-state model preserving the sign frequencies and the **entire** autocorrelation curve. Its largest absolute cycle affinity is less than $9/(8\sqrt{2})$ times the original, and its entropy production is less than $9/16$ times the original. The square has a reversible sign law. The triangle and square can still be distinguished by measuring the two dwell-time distributions. The [four-state paper](output/pdf/curve.pdf) establishes optimality for the uniform guarantees and, at the four-state cap, both curve-specific minima.

Theorems 9 and 10 reduce both three-state cost minima to scalar functions at arbitrary lags, allowing unequal frequencies when the singleton sign is specified. At $r\ge0$ the two functions are strictly log convex on their common finite-cost interval and have distinct minimizers. The [triangle calculator](triangle_cost.py) encloses each minimum separately by interval arithmetic, using exact normalized correlations with $d>0$. The default singleton probability is $1/2$. With unequal probabilities and an unknown assignment, test both choices and take the better feasible result for each cost. The calculator can leave a boundary case unresolved.

~~~text
python -B triangle_cost.py .5 .24
python -B triangle_cost.py .05 0 --singleton 1/3
~~~

At $r=.5$, $s=.24$ for balanced signs the minima are between 3.2156455339 and 3.2156455340 for affinity and between 0.2526381829 and 0.2526381830 for entropy per lag. A single four-state square fits **these two numbers** with costs below 2.415400 and 0.119198. That example uses a separate construction from the whole-curve comparison. [Triangle checks](verify_triangle.py)

### How many states do two numbers require?

For a balanced binary signal, a singleton sign class contributes $u^2/2$ to $B$. The exact three-state feasibility boundary is given by a directed triangle at positive $r$. With at most four states and $0<u\le .01$ the exact boundary is a directed square. Solve $e^{-a}\cos a=1-2u$ for $0<a<\pi/4$. Then $s\ge e^{-2a}\cos(2a)$, with equality only at that square. Theorem 7 gives a separate five-state exclusion under its small-overlap condition. The exact five-state boundary over this finite interval remains open.

The [state calculator](state_bound.py) uses only the Python standard library. It accepts simultaneous deterministic errors with $0<u\le .04$ and $0<B<u^2$ throughout the specified rectangle. The lower certificate excludes smaller models. The upper certificate proves existence of a finite-entropy model using at most six states when a tested ring works. A missing upper certificate is inconclusive. Neither certificate determines the actual chain size.

~~~text
python -B state_bound.py .98 .960012 --r-error .0000001 --s-error .0000001
python -B state_bound.py .93 .860147 --r-error .000015 --s-error .000015
~~~

| First correlation | Second correlation | Absolute error allowed on each | Smallest compatible state count |
|---:|---:|---:|---:|
| 0.98 | 0.9602800 | 0.0000001 | 3 |
| 0.98 | 0.9600200 | 0.0000001 | 4 |
| 0.98 | 0.9600120 | 0.0000001 | 5 |
| 0.98 | 0.9600048 | 0.0000001 | 6 |
| 0.93 | 0.8601470 | 0.0000150 | 6 |

With $n\ge4$ and a sufficiently small **fixed** $u$, let $\epsilon=B-u^2c_n(u)$ tend to zero from above. Theorem 8 gives the additive constants as well as the logarithmic divergence of both minimum costs. Each minimum is attained by a unique bidirectional ring up to labeling near this boundary. At $n=4$, $u\le .01$, the two optimizing rings differ for sufficiently small positive slack, despite matching at leading order. The slack threshold is not estimated. [Finite-state checks](verify_state_bound.py)

## How much does a fourth state buy?

The [four-state paper](output/pdf/curve.pdf) treats a centered sign with equal stationary probabilities. For a given autocorrelation at **all** lags, fix the smallest possible entropy production rate $\sigma$ or the smallest possible maximum absolute cycle affinity $\mathcal F$. The complete observed trajectory law can change. The paper uses different information from the two-sample optimization below.

Let $T$ range over finite-cost binary three-state models with a positive gap at some lag. Replace each with the cheapest model that preserves its sign frequencies and entire autocorrelation. Even if the replacement can have arbitrarily many states, the supremum of the optimal entropy ratio to $T$ is exactly $9/16$. For affinity it is $9/(8\sqrt2)$. Both suprema are approached on the same family of triangles. This resolves the optimality question for the factors in the earlier binary paper. A single four-state square attains the optimal uniform guarantees.

For each curve from these triangles, the square minimizes both costs separately at a cap of four states. This also holds for every $\rho(t)=e^{-at}\cos(akt)$ with $a>0$ and $0<k<1$. For every such damped cosine a six-state fit can reduce entropy further. Its optimality over all six-state fits remains open. In the family of Section 11, a less dissipative fit to the cosine reveals a time arrow in a four-time product while every three-time sign distribution remains invariant under reversal. Section 18 gives the statistic. Four-time products and four samples of the autocorrelation are different observations.

### Four measured lags

Suppose the population correlations at $h,2h,3h,4h$ are $0.5,0.24,0.11,0.0476$. With at most four states, those four numbers fix the full curve and the two minimum costs. With three of them the curve can vary. All entries below reproduce the same full curve. The additional states in the last row reduce entropy by about $0.137\%$ compared with the optimal square.

| Model | Maximum affinity | Entropy per lag in units of $k_B$ |
|---|---:|---:|
| Three-state optimum | 4.13342822 | 0.28847142 |
| Four-state optimum | 2.41539904 | 0.11919726 |
| Six-state example | 2.64232481 | 0.11903453 |

The [four-sample calculator](curve_cost.py) requires a balanced binary readout and a cap of four states. In exact mode it tests the damped cosine recurrence in Section 12. Frequencies above the first branch can alias but cannot lower the two minima. With simultaneous absolute errors, it gives one-sided certificates near a damped cosine using Sections 14–17. The effective error includes any mismatch of the last two inputs with the fitted recurrence. It does not assign statistical coverage or assume a rate cutoff.

~~~text
python -B curve_cost.py .5 .24 .11 .0476
python -B curve_cost.py .5 .24 .11 .0476 --error 1e-6 --mesh 3 --shift 4
~~~

The second command certifies affinity at least 2.30146 and entropy per lag at least 0.067767. The mesh and shift are optional proof parameters. They call for no extra samples. An inconclusive test gives no evidence for reversibility. [Checks](verify_curve.py) · [Proofs](paper/curve.tex)

## Does the fifth state help at finite frequency?

Yes, for a proved interval. For every $k>\kappa$ with $.52367819<\kappa<.52367820$, there is a five-state fit strictly below the four-state optimum $2k\operatorname{artanh}k$. This is a sufficient threshold. For $k=.99$ the four-state minimum is about 5.24037 and a rational five-state fit costs about 5.02178. The six-state trial costs about 4.80453. The last two costs are upper bounds.

The [state hierarchy paper](output/pdf/hierarchy.pdf) also treats the other end of the parameter range. For weak driving, $S_5=2k^2+(2/3)k^4+o(k^4)$, so a fifth state makes no improvement through fourth order. A sixth improves the fourth-order coefficient. Whether the fifth ever helps for arbitrarily small $k$ remains open.

The [split construction](split_clock.py) returns exact rational rates with the optional print flag. It checks the full two-dimensional generator action by fractions and certifies strict gains with interval logarithms. Its search at a chosen frequency is sufficient only. The high-precision power mode evaluates the explicit trials for $1-k=10^{-p}$.

~~~text
python -B split_clock.py
python -B split_clock.py --k .6 --rates
python -B split_clock.py --power 120
~~~

### How fixed sampling can conceal a divergent cost

The following table reports the **limiting minimum entropy rate divided by $L$**. The two-lag row uses $h=.01$. The eight lags are $h,2h,\ldots,6h,\sqrt2 h,2\sqrt2 h$ at the same $h$. Targets are exact population data.

| Observations | At most 4 | At most 5 | At most 6 | Any finite size |
|---|---:|---:|---:|---:|
| Two lags | 1 | 0 | 0 | 0 |
| Eight lags | 1 | 3/4 | 1/2 | 0 |
| Entire curve | 1 | 3/4 | 1/2 | 1/2 |

Zeros in this table mean bounded rates divided by a diverging logarithm. Even all joint sign probabilities at any one fixed finite set of times can be realized at bounded cost as $k\uparrow1$ when state count is unrestricted. Section 17 proves exact realization with strictly positive rates and a reversible sign law for the square data. A schedule shrinking with the target gives a different result. At $h=1-k$ just two lags already recover the unrestricted leading coefficient $1/2$.

The [word certificate](finite_words.py) verifies an explicit construction for the five times $0,1,2,3,4$. All 32 probabilities from the square are reproduced by 160 states at entropy rate below 3.61 throughout $.999\le k\le1$. Fitting the entire autocorrelation costs more than 4.79 even without a state cap. The exact mixing weights are defined by a linear system. Rounded values alone do not specify an exact fit.

~~~text
python -B finite_words.py
python -B finite_words.py --k .99999
python -B verify_hierarchy.py
~~~

[Full proof](paper/hierarchy.tex) · [Computational checks](verify_hierarchy.py)

## How many hidden states does a binary clock need?

[Integrated paper](output/pdf/clock.pdf) · [Standalone source](paper/clock.tex) · [Checks](verify_clock.py)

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

Run `python -B verify_clock.py` with mpmath. Sections 3–5 of the paper give explicit generators, Sections 6–13 prove necessity including the mass penalty, and Sections 14–17 settle the sample counts. The script checks exact generator identities with fractions, evaluates entropy down to $1-k=10^{-1000}$ and tests a nonuniform six-lag example by matrix exponentiation.

## Can one extra lag expose divergent dissipation?

[Sampling and entropy paper](output/pdf/grid.pdf) · [Source](paper/grid.tex) · [Checks](verify_grid.py) · [Interval certificate](grid_certificate.py) · [Precision calculator](grid_precision.py)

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

**When the sampling step can change**, take $h=(3\epsilon)^{1/3}$. At $k=1$, measuring $h,2h$ to tolerance $\epsilon$ forces a minimum rate of $\tfrac16\log(1/\epsilon)+O(1)$ even with unrestricted finite state count. This is a population statement with a known decay time. It assumes the same tolerance remains achievable at the smaller lags. The two-lag calculation below uses the target as the center of each error interval. For other centers use the [binary calculator](binary_bound.py).

~~~text
python -B grid_certificate.py
python -B grid_precision.py --digits 637
python -B grid_precision.py --ratio 1.414 --digits 637
python -B grid_precision.py --two-lag --digits 6
python -B verify_grid.py
~~~

## Full time coverage at finite resolution

[Paper](output/pdf/resolution.pdf) · [Source](paper/resolution.tex) · [Solver for six and seven states](resolution_fit.py) · [Symbolic checks of the sharp bounds](verify_precision.py) · [Five-state interval checks](square_certificate.py) · [Larger examples](resolution_certificate.py)

Let a deterministic balanced sign have autocorrelation within a simultaneous absolute tolerance $\varepsilon$ of $e^{-t}\cos(kt)$ at **every** positive time. The stationary irreducible jump process has even states. The generator, rates and sign assignment can vary, with no rate cutoff. Write $S_n$ for the infimum of microscopic entropy production per decay time over at most $n$ states, in units of $k_B$. Put $E=\log(1/\varepsilon)$, $\delta=1-k$ and $L=\log(1/\delta)$, using $L=\infty$ at $k=1$.

**All entries give the minimum up to a bounded additive error** in the joint limit $\delta,\varepsilon\to0$ with $\varepsilon>0$. The last row includes the infimum over arbitrary finite sizes. Fewer than four states are infeasible in this limit.

| State cap | Endpoint $k=1$ | Joint law | Sufficient lags |
|---|---|---|---|
| Four | $E$ | $\min(L,E)$ | $h,\ldots,4h$ |
| Five | $E/2$ | $\min(3L/4+(\log L)/2,\ L/2+E/6,\ E/2)$ | $h,\ldots,5h$ |
| Six | $E/4+3(\log E)/4$ | $\min(L/2,\ E/4+3(\log E)/4)$ | $h,\ldots,5h$ and $\tau$ |
| Seven or more | $E/6$ | $\min(L/2,\ E/6)$ | $\tau,2\tau$ |

Use fixed $0<h\le10^{-4}$ and moving $\tau=\varepsilon^{1/3}$, with the same tolerance at all indicated lags. These schedules suffice for the corresponding full-curve estimates. At six states even a whole fixed grid can have bounded cost, as described in [Paper B](paper/grid.tex).

**At six states the coefficient of the double logarithm is $3/4$.** The proof first localizes the five states left after a fast state is removed. It assigns each passage to a matching sign and transports the two factors of the small spectral residue separately. Sections 33–36 show that a rare exit restricts a product of three reverse fluxes. Seven states are necessary and sufficient for the unrestricted leading coefficient at the endpoint.

**At five states both errors matter.** The middle branch wins when $2E/3-2\log L<L<2E/3$. For instance $\delta=(E\varepsilon)^{2/3}$ saves $(\log E)/3+O(1)$ over the smaller of the other two expressions. The narrow interval disappears from a comparison of fixed powers $\delta=\varepsilon^p$. Sections 37–39 give the lower bound and Sections 40–42 construct the fits.

The interval programs enclose eight examples on page 21, eight on page 43 and four on page 48. They certify feasibility and cost at the displayed tolerances. The bounds on the infima as the parameters tend to zero follow from the analytic proofs.

~~~text
python -B resolution_fit.py --states 6 --power 12 --rates
python -B resolution_fit.py --states 7 --power 12 --rates
python -B verify_resolution.py
python -B resolution_certificate.py
python -B verify_precision.py
python -B square_certificate.py
python -B verify_window.py
python -B cancellation_certificate.py
python -B verify_design.py
python -B verify_anchor.py
python -B verify_horizon.py
python -B verify_contact.py
python -B verify_four.py
python -B verify_transition.py
python -B verify_displacement.py
~~~

### How many readings recover the six-state cost?

Use the first $j$ multiples of a fixed $0<h\le10^{-4}$ and one extra lag $w=w(\varepsilon)$. At $k=1$ the ranges below are necessary and sufficient to recover the full-axis entropy cost to bounded additive error. The two inequalities in each row allow **fixed multiplicative constants** for the timing of the moving reading.

| Total readings | Fixed lags | Earliest useful scale | Latest useful scale | Proof |
|---|---|---|---|---|
| Six | $h,\ldots,5h$ | $\varepsilon^{1/3}$ | $(\varepsilon E)^{1/4}$ | A, Theorem 4, Sections 58–66 |
| Seven | $h,\ldots,6h$ | $\sqrt{\varepsilon}\,E^{3/2}$ | $(\varepsilon E)^{1/4}$ | A, Theorem 3, Sections 44–58 |

At $w=\varepsilon^{2/5}$ the seventh reading adds $E/40+O(1)$ to the inferred minimum. With seven readings $w=\varepsilon^{1/4}$ works, while $w=\sqrt\varepsilon$ loses $(3/4)\log E+O(1)$ even though it recovers the leading coefficient.

Write $V_j$ for the six-state infimum using those $j+1$ observations. Let $B_E=E/4+3(\log E)/4$ and $D=\min(E/3,\frac12\log(w/\varepsilon))$. For fixed $0<\eta<1$, $w\le\varepsilon^\eta$, and $\delta,\varepsilon\to0$, the joint costs are

- $V_5=\min(L/2,3(D+\log D)/4,\log(E/w))+O(1)$ when $\varepsilon/w\to0$.
- $V_6=\min(L/2,B_E,\log(E/w),\frac12\log(w/\varepsilon))+O(1)$ when $w\ge\varepsilon E^2$.

**The minimum is six, even with free timing.** At $k=1$ let every observation be chosen afresh at each tolerance in any fixed interval $(0,b]$, $0<b<\pi$. Five readings force at most $E/4+(\log E)/2+O_b(1)$. This leaves a loss of at least $(\log E)/4-O_b(1)$ relative to the full axis. Five fixed short lags and one moving reading at $\varepsilon^{1/3}$ attain the full cost. See A, Theorem 6 and Sections 67–73. The count concerns positive lags, with normalization at zero supplied for free.

### What is the best use of a limited number of readings?

At $k=1$ fix a horizon $0<b<\pi$ in decay times. Choose up to the stated number of positive lags in $(0,b]$, freely at each tolerance. For each choice, minimize the microscopic entropy rate over all allowed models on at most six states. The table gives the supremum of these minima up to $O_b(1)$ as $\varepsilon\downarrow0$. Here $E=\log(1/\varepsilon)$ and all errors concern simultaneous population values.

| Positive readings | $0<b<b_\dagger$ | $b_\dagger\le b<b_*$ | $b_*\le b<\pi$ |
|---|---|---|---|
| One | bounded | bounded | bounded |
| Two or three | $E/6$ | $E/6$ | $E/6$ |
| Four | $E/6$ | $E/6$ | $5E/21+(\log E)/7$ |
| Five | $E/6$ | $E/4$ | $E/4+(\log E)/2$ |
| Six or more | $E/4+3(\log E)/4$ | $E/4+3(\log E)/4$ | $E/4+3(\log E)/4$ |

**Both thresholds belong to the higher range.** A five-state reference family has a three-stage visit on one sign and a two-stage visit on the other. Varying the pair parameter allows the correlation to meet both the value and slope of the target at $0.4787224676324<b_\dagger<0.4787224676325$. When the third derivative at the origin is fixed instead, the first positive meeting occurs at $0.930474576040<b_*<0.930474576041$. These are enclosures. The definitions in A, Theorems 9–10 specify the exact thresholds. The proof at the endpoints accounts for the extra entropy needed to approach the three-stage reference. The moving-horizon results below quantify the loss when the observation window ends just before a threshold.

| Reading budget and horizon | One attaining schedule | Proof in A |
|---|---|---|
| Four readings from $b_*$ | $h,2h,3h,b_*$ with $h=\varepsilon^{5/21} E^{-1/7}$ | Theorem 11, Sections 131–141 |
| Five readings for $b_\dagger\le b<b_*$ | $h,2h,3h,b_\dagger-h,b_\dagger$ with $h=\varepsilon^{1/4}$ | Theorem 10, Sections 113–130 |
| Five readings from $b_*$ | $\varepsilon^{1/4},h,2h,3h,b_*$ with $h=\varepsilon^{11/50}$ | Theorem 9, Sections 103–112 |
| Six readings at any fixed positive horizon | $h,\ldots,5h,\varepsilon^{1/3}$ with fixed $0<h\le\min(10^{-4},b/5)$ | Theorem 4 |

For $E/6$ use $\varepsilon^{1/3},2\varepsilon^{1/3}$. In the middle interval, placing two readings near $b_\dagger$ resolves a derivative. Four readings tending to zero plus just one late reading there can guarantee only $E/6+O_b(1)$. With a single reading the best guarantee is zero up to $\pi/2$ and of order one for longer horizons. See Sections 142 and 145.

**The four-reading spacing is necessary up to constants.** Write $h_*=\varepsilon^{5/21}E^{-1/7}$. For $b\ge b_*$ all three early lags of any optimal four-reading schedule must be comparable to $h_*$, and the last has limit inferior at least $b_*$. At $b=b_*$ a grid $y,2y,3y$ with the last reading at $b_*$ loses the following amount relative to the optimum, up to bounded error, for $\varepsilon^{1/4}\le y\le\varepsilon^{2/9}$.

$$
\max\left\{\log(y/h_*),\tfrac34\log(h_*/y)\right\}.
$$

Omitting the logarithmic factor in $h_*$ loses $(\log E)/7+O(1)$. At the two critical horizons, optimal five-reading schedules must have two late times approaching $b_\dagger$ and one late time approaching $b_*$, respectively. See A, Sections 143–144.

### How much of the observation window can be lost?

Keep the same six-state model at $k=1$. For each row let the longest available time be $b_{\rm crit}-\lambda$ with $\lambda\ge0$ tending to zero. Write $M=\log(1/\lambda)$ and interpret $M=\infty$ at zero. The middle column gives the best guaranteed microscopic entropy production to uniform bounded additive error. The last column is the largest order of shortfall that preserves the critical guarantee to bounded error.

| Readings and reference horizon | Best guarantee | Allowable shortfall |
|---|---|---|
| Four near $b_*$ | $\min\{5E/21+(\log E)/7,\ E/6+2M/5+(\log M)/10\}$ | $O(\varepsilon^{5/28}E^{-3/28})$ |
| Five near $b_\dagger$ | $\min\{E/4,\ E/6+M/3\}$ | $O(\varepsilon^{1/4})$ |
| Five near $b_*$ | $E/4+\min\{(\log E)/2,\ M/4\}$ | $O(E^{-2})$ |

**Schedules that attain these guarantees.** Start with $h,2h,3h$ and include the last available time $d=b_{\rm crit}-\lambda$.

- For four readings put $q=\max\{\lambda,\varepsilon^{5/28}E^{-3/28}\}$ and $h=\varepsilon^{1/3}q^{-8/15}(\log(1/q))^{-1/5}$.
- For five near $b_\dagger$ put $Q=\max\{\lambda,\varepsilon^{1/4}\}$ and $h=(\varepsilon/Q)^{1/3}$. Include $d-h$. More generally the late gap $d-c$ is optimal for this grid exactly when $\varepsilon/(Q^{4/3}\log(1/Q))\lesssim d-c\lesssim Q$. Measuring too close to $d$ amplifies the effect of tolerance on a local slope.
- For five near $b_*$ include $c=2\max\{\lambda,E^{-2}\}$ and put $h=(\varepsilon/c)^{1/4}$. For example at $\lambda=1/E$, the choice $c=2/E$ gives $E/4+(\log E)/4$ while $c=1/E$ gives $E/8+13(\log E)/24$, both up to bounded error and with the corresponding $h$. This comparison is for these complete schedules.

See A, Theorems 12–16 and the table on page 182. The optimal costs above cover arbitrary schedules. Sections 176–181 treat the finer change in a particular grid family, including the limiting ratio $\lambda/c=\kappa_*\simeq0.889251$. Sections 183–201 complete the displacement law for this family and extend it to uneven early spacings. The [moving-horizon checks](verify_transition.py) verify the contact derivatives by intervals, the scale and signed-direction identities by exact algebra, and six physical fits as separate numerical diagnostics.

### How much can moving one reading change the guarantee?

For five times $u_1,u_2,u_3,c,d$ in the longer critical window, A, Theorem 17 determines the full dependence on the offset. Assume $E^{-2}\lesssim c\to0$, $h=(\varepsilon/c)^{1/4}$, $d=b_*-\lambda$ with $0\le\lambda=O(c)$, and $u_1,u_2-u_1,u_3-u_2$ all comparable to $h$. The exact serial reference from Section 176 defines $d_0(c)$. Do not replace it by a fixed-order Taylor approximation at this precision.

Put $t_0=h c^{1/3}$, $D=\frac12\log(1/(h^2c))$, $\zeta=d_0(c)-d-\kappa_*(u_1+u_2+u_3)$ and $\zeta_\pm=\max(0,\pm\zeta)$. The infimum of microscopic entropy over all compatible six-state or smaller models is

$$
\min\left\{D,\ \log(1/t_0)+\frac12\log\frac{t_0+\zeta_-}{t_0+\zeta_+}\right\}+O(1).
$$

At $\zeta=-K t_0$ **every fixed $K\ge0$ gives $\log(1/t_0)+O_K(1)$**. The earlier $4.016\ldots$ bound concerned the reach of one construction. The generator on page 195 adds a small bidirectional transition to one of the two copies of a state. This lets a longer fast lifetime coexist with a much smaller scaled coefficient. The argument includes unbounded $K$ via the full formula.

For an example fix $u_1=h$, $u_2=2h$ and $d=d_0(c)-6\kappa_*h$. Moving $u_3$ from $3h$ to $3h\pm h c^{1/6}$ changes the guarantee by $\pm(\log(1/c))/12+O(1)$ while the relative change in time vanishes. See Corollary 2 on page 184. The statement is asymptotic and does not give the sign of a bounded finite-tolerance difference.

**Clustered readings.** Suppose the three positive early times remain comparable to $h$, but their gaps can shrink. Write $\omega=\min\{1,(u_2-u_1)(u_3-u_2)/h^2\}$. For $\omega\gtrsim h$, Theorem 18 replaces $D$ in the minimum by $D+(\log\omega)/2$. On the symmetric triple $(3-b)h,3h,(3+b)h$ with $0<b\le1$ and $\zeta=0$, the loss relative to $b=1$ is $\max(0,\log(c^{1/6}/b))+O(1)$. The cost when $\omega=o(h)$ remains open in general.

**A test for any five times.** For a horizon $b_*-\lambda_b$ with $E^{-2}\lesssim\lambda_b\to0$, order the readings $u_1\le u_2\le u_3\le c\le d$ and set $h=(\varepsilon/c)^{1/4}$. Theorem 19 proves that the following three conditions together are necessary and sufficient for optimality to bounded error.

1. $c\asymp\lambda_b$ and $b_*-d=O(\lambda_b)$.
2. $u_1$, $u_2-u_1$ and $u_3-u_2$ are all comparable to $h$.
3. $d-d_0(c)+\kappa_*(u_1+u_2+u_3)\gtrsim h$.

**Six rational models.** The [verifier](verify_displacement.py) checks [integer masses and stationary flows](certificates/offsets.json) exactly, encloses the required roots and checks all thirty scheduled correlations by interval matrix exponentiation at tolerance $10^{-84}$. The fourth example uses unequal spacings. The last two models use exactly the same clustered schedule and have entropy rates 52.694400 and 38.245009. The verifier also certifies that the two autocorrelations differ by more than 0.00018910 at time 0.4, within the horizon. These are feasible costs. The exact finite-error infimum is unknown. The [optional generator](offset_models.py) can reconstruct the data with `python -B offset_models.py --out fresh-offsets.json` using an unused file name. Verification is independent of this search. Sections 201 and 211 report the certified costs to six decimals.

[Design checks](verify_design.py) and the [original late-reading certificate](verify_anchor.py) cover the earlier constructions and the schedule at $3/2$. The [horizon certificate](verify_horizon.py) checks the sharper polynomial comparison and the first zero at $b_*$. The [contact certificate](verify_contact.py) checks the value-and-slope criterion at $b_\dagger$ and the converse family. The [four-reading checks](verify_four.py) verify the single-lag comparisons, the adjustable generator and its cost exponents. They also solve two fits numerically and check the physical matrix exponentials. These examples are diagnostics. See the [LaTeX manuscript](paper/resolution.tex) and [monochrome guide](paper/reader.tex).

The [two-mode interval certificate](cancellation_certificate.py) checks four six-state fits with two opposite fast coefficients. Each example meets all the scheduled tolerances while a reading between the early lag and the grid can miss the target by orders of magnitude. The [window checks](verify_window.py) verify the linear systems and the constants for the five fixed lags. They also solve the five fixed readings numerically using eigendecomposition and independently evaluate the chain by matrix exponentiation.

## Where should the two readings go?

[Choosing two lags for a binary clock](output/pdf/handful.pdf) gives a self-contained answer for a balanced sign and the target $R(t)=e^{-t}\cos t$. The observations are two population autocorrelations, each within absolute error $\varepsilon$ of the target. Allow any finite number of hidden states. At given times $0<x<y$, let $S(x,y;\varepsilon)$ be the least possible microscopic entropy rate, interpreted as an infimum. In units of the decay time, set $E=\log(1/\varepsilon)$.

$$
\sup_{0<x<y\le b} S(x,y;\varepsilon)
=\frac{E}{6}+\frac12\log\frac{4\cdot 2^{1/3}}5+o(1),
\qquad x=(\varepsilon/2)^{1/3},\quad y=4x.
$$

The displayed pair attains this expansion for any fixed positive horizon $b$, including infinity. Every pair within $o(1)$ of the optimum has $x/(\varepsilon/2)^{1/3}\to1$ and $|y-4x|=O(\varepsilon E)$. The [time-alignment paper](output/pdf/timing.pdf) proves sharpness of this timing scale for bounded loss. A sufficiently small constant on the same scale even preserves the displayed expansion. The result also holds when the full sign record is required to be time reversible.

- **Integer ratios.** At fixed $m\ge2$ and $x\to0$, put $G=(m+1)(x/3+\varepsilon/(m(m-1)x^2))$ and $z=\sqrt{(1-2G)_+}$. The floor at $x,mx$ is $z\,\operatorname{artanh}z+o(1)$ even under any cap of at least six. At powers of two Section 12 gives two finite inequalities and a relative estimate that stays sharp as the cost vanishes.
- **Fixed noninteger ratios.** For $r>1$ nonintegral and $\varepsilon=o(x^2)$ the unrestricted floor at $x,rx$ is of order $x$, even with exact data. A rare fast ring hides a full rotation at the first time. It can require many hidden states. Optimizing over all ratios under a six-state cap remains a separate problem.
- **The equilibrium threshold.** At fixed $r>1$ and small $x$, the smallest tolerance allowing a reversible hidden chain solves $(R(x)-\varepsilon_*)^r=R(rx)+\varepsilon_*$. A symmetric two-state chain attains it. Section 3 gives a positive lower bound below this threshold.

For example at $x=10^{-12}$ and $\varepsilon=2\cdot10^{-36}$, the rate exceeds $13.703938$ at $y=4x$, while at $y=(2+\sqrt3)x$ a finite model costs less than $8.53\cdot10^{-9}$. The [verifier](verify_handful.py) encloses both examples, the eight rows of Section 13 and a four-state model at $\varepsilon=\varepsilon_*-10^{-40}$ for $x=10^{-8}$ and $r=4$. It also runs 640 numerical tests of the first-pair argument and the derivative estimate. These comparisons use simultaneous deterministic tolerances. They assume no particular trajectory length or sampling scheme.

## How precisely must the times be aligned?

[How precisely must two lags be aligned?](output/pdf/timing.pdf) gives the following results for the same balanced binary clock. Put $x=(\varepsilon/2)^{1/3}$, $M=\log(1/x)$ and $y=4x+\Delta$ with $\Delta=o(x)$. The scale is

$$
D=x^3 M=\frac{\varepsilon}{6}\log\frac{2}{\varepsilon}.
$$

The entropy floor stays within bounded additive error of the best possible two-lag guarantee **if and only if** $|\Delta|=O(D)$. A sufficiently small constant times $D$ preserves the optimal additive constant too. A sufficiently large constant causes a strict loss. The exact loss at each fixed multiple of $D$ is open. If $|\Delta|/D\to\infty$ the loss diverges. For every fixed $0<\nu<1$ the quantitative law in $|\Delta|\le x^{2+\nu}$ is

$$
S(x,y;\varepsilon)=\frac12\log\frac{4}{5x}-\frac12\log(1+|\Delta|/D)+O(1).
$$

- **All schedules.** For arbitrary positive times the guarantee is within $O(1)$ of optimal exactly when $x\asymp\varepsilon^{1/3}$, $y/x$ stays bounded and $y$ lies within $O(\varepsilon E)$ of an integer multiple $mx$ with $m\ge2$. The integer can vary. Section 15 uses the global comparisons from the earlier paper.
- **An uncertain second time.** Let $x$ be exact, require every possible ratio $(y+e)/x$, $|e|\le W$, to lie in a fixed compact interval inside $(1,\infty)$ with an integer in its interior. Set $t_*=\max\{\varepsilon^{1/3},(W/\log(1/W))^{1/3}\}$. Choosing $x=t_*$ and an interior integer ratio gives the best worst-case floor $\tfrac12\log(1/t_*)+O(1)$. Theorem 3 characterizes all schedules attaining this precision.
- **Finite checks.** The [timing verifier](verify_timing.py) encloses six shifted fits and the aligned lower bound by 150-digit interval arithmetic. The largest hidden ring has $2^{18}$ sites. A Poisson tail estimate avoids building its matrix. The script also solves the auxiliary evolution equations for 864 changes of speed and checks 144 marked probability comparisons numerically. Inputs are specified in the script. These results concern deterministic errors, without an assumption on sampling noise.

## What if the ratio of the two lags can grow?

[How far apart should two measurements be?](output/pdf/separation.pdf) removes the fixed ratio range in the preceding experiment. Keep the balanced binary signal, the damped cosine target and the deterministic value tolerance $\varepsilon$. The first lag $x$ is exact. The second can be any single lag $v\in[y-W,y+W]$ with $x<y-W$. The model may depend on the actual lag. The optimal worst-case entropy floor satisfies

$$
\sup_{0<x<y-W}\ \inf_{|e|\le W} S(x,y+e;\varepsilon)
=\frac12\log(1/T)+O(1).
$$

Let $W_0$ solve $W_0=\varepsilon(1+\log(\varepsilon^{1/3}/W_0))$. The first lag in the table and $y=x\lceil4T/x\rceil$ attain the guarantee to bounded additive error.

| Timing radius | Scale $T$ | First lag $x$ |
|---|---|---|
| $W\le W_0$ | $\varepsilon^{1/3}$ | $T$ |
| $W_0<W<\varepsilon^{5/11}$ | $T^9(1+\log(\varepsilon/(WT^2)))=W\varepsilon^2$ with $WT^2<\varepsilon$ | $\varepsilon/T^2$ |
| $\varepsilon^{5/11}\le W\le\varepsilon^{3/11}$ | $\varepsilon^{3/11}$ | $\varepsilon^{5/11}$ |
| $W>\varepsilon^{3/11}$ | $W$ | $W^{5/3}$ |

Theorem 2 characterizes every schedule within bounded additive loss. In the last row the nominal ratio must grow at least as fast as $W^{-2/3}$. If $\varepsilon=o(W^{11/3})$, the **supremum** is $\tfrac12\log(3/W)+o(1)$, with the sharp construction given on page 16. Under a fixed bounded ratio range the leading coefficient of $\log(1/W)$ in that limit is $1/6$. Both results permit a reversible sign record. The additive constants in the middle regimes remain open.

The [verifier](verify_separation.py) needs only mpmath and the Python standard library. It encloses three schedules over continuous intervals of second times with 270-digit interval arithmetic, checks the fine sign patterns and verifies the phase-search and scaling examples. For $W=10^{-12}$, $\varepsilon=W^8$, $x=W^{9/2}$ and $y=1.001W$, the worst guarantee of this particular schedule is between $14.364566$ and $14.367099$. The tiny first lags illustrate a population-level limit. A minimum achievable lag or an observation budget would change the design problem.

### When the first time is uncertain too

Theorem 3 on page 18 allows the first lag to vary by $U$ in either direction and imposes a minimum actual first lag $L$. Both actual times may vary independently. For a trial scale $t$ put $p=\max\{L,U,\varepsilon/t^2\}$. Choose the least $t\ge\max\{L,U,W,\varepsilon^{1/3}\}$ with

$$
p^3\Phi(W/p+tU/p^2)\le t^5,
\qquad \Phi(z)=\frac{z}{1+\log(1/z)} \quad (0<z<1),
$$

where $\Phi(0)=0$ and $\Phi(z)=1$ above the unit threshold, including equality. Use nominal times $x=2\max\{p,t^{5/3}\}$ and $y=x\lceil 8t/x\rceil$. The optimal floor is $\tfrac12\log(1/t)+O(1)$. With equal radii $U=W$, $L=0$ and $W>\varepsilon^{5/11}$ it becomes $\tfrac3{10}\log(1/W)+O(1)$. With an exact first time the minimum-lag constraint changes the original scale $T$ to $\max\{T,L,(L^3\Phi(W/L))^{1/5}\}$ when $L>0$.

## What changes when both lags come from one clock?

[Two autocorrelations on a shared clock](output/pdf/shared_clock.pdf) distinguishes two uses of calibration. A setting $t$ corresponds to a physical duration $c(t)$ measured from the same origin. The uncertainty concerns a joint pair of durations. There is no averaging over a distribution of clock errors.

**Design before observing values.** Compare the physical correlations at $c(x),c(y)$ with $R(c(x)),R(c(y))$, where $R(t)=e^{-t}\cos t$. For a shared multiplier $c(t)=\lambda t$, $a\le\lambda\le b$, put $k=b/a$ and $u_*=((k+1)\varepsilon/(4k^2))^{1/3}$. If $\varepsilon k^2\to0$, choose $x=u_*/a$, $y=4x$. The best worst-case floor is

$$
V_k=\frac12\log\frac{6(k+1)}{5u_*(k^2+k+1)}+o(1).
$$

The ratio stays optimal even when the calibration interval grows within this regime. At $k=2$ the limiting loss is about 0.057445. The same separate speed ranges can allow very different pairs. At the settings in Section 22 with $x=10^{-24}$ and $\varepsilon=(16/3)10^{-72}$, the entire common-speed interval $[1,2]$ gives a guarantee above 27.298532. Speeds $8/7$ and $1$ used separately admit a model below $2.579\cdot10^{-21}$.

**Arbitrary correlated timing errors.** Theorem 2 replaces each possible pair $0<X<Y$ by a scalar. With $\Phi$ as in the previous section and $Y/X\ge3/2$, take

$$
T=\min\left\{1,Y+\frac{\varepsilon}{XY}+\frac{X^3}{Y^4}\Phi\left(\operatorname{dist}(Y/X,\mathbb Z)\right)\right\}.
$$

Set $T=1$ for closer ratios. The physical floor is $\frac12\log(1/T)+O(1)$ with a uniform additive constant. The worst case over any joint set of times uses the supremum of $T$ over that set. For a normalized clock with $|g'(t)-1|\le Kt$ near zero and a bounded shared multiplier, the optimized floor is $E/7+(\log E)/14+O(1)$ for free ratios. Under a fixed compact ratio range inside $(1,\infty)$ containing an integer in its interior it is $(\log E)/2+O(1)$, with $E=\log(1/\varepsilon)$ and fixed $K>0$. Sections 5–7 give the other drift exponents.

**Fixed recorded values.** Keep the centers $R(x),R(y)$ while allowing the time labels to change. A constant speed interval gives exactly the original entropy floor divided by $b$. A nonlinear calibration can change the inference more radically. Section 21 gives the exact threshold for a normalized curvature budget $|g''|\le2A$, $g(0)=0$, $g'(0)=1$. For exact readings at $0.1,0.4$, the critical $A$ lies in $(0.510463528276,0.510463528277)$. A symmetric pair is feasible at the threshold. More generally, $g(t)=t-\log\cos t$ makes that pair reproduce the entire curve on a short interval whenever this calibration is allowed.

The [verifier](verify_shared_clock.py) uses 145-digit intervals for the finite data, solves the scale tests independently, and checks conditional flows and entropy costs in both time directions for 64 sign words. The latter checks are numerical diagnostics. The proof uses the three companion papers above. The additive constant in the general joint-set estimate and the effects of a fixed hidden state cap remain open.

## Can random timing protect a noninteger ratio?

[Two autocorrelations under a random clock](output/pdf/random_clock.pdf) considers a different experiment. A known nonnegative multiplier $\Lambda$, independent of the hidden process, changes a nominal time $t$ to $\Lambda t$. Keep only the two population averages at $h$ and $rh$. Both the same hidden chain and the target $R(t)=e^{-t}\cos t$ are averaged with this law. The absolute tolerance is $\varepsilon$ per average. The inference concerns microscopic entropy production and still holds with a time-reversible sign process.

With $m_j=\mathbb E\Lambda^j$ define

$$
G=\frac{r+1}{m_2}\left(\frac{m_3 h}{3}+\frac{\varepsilon}{r(r-1)h^2}\right),\qquad z=\sqrt{(1-2G)_+}.
$$

As $h\to0$, the minimum cost is $z\operatorname{artanh}z+o(1)$ for every fixed integer $r\ge2$ and any fixed bounded clock with positive mean. The formula holds for all fixed real $r>1$ for scale mixtures of uniforms starting at zero. At a fixed positive horizon these clocks favor $r=2+\sqrt3$. Over all clocks of mean one with a common speed cap the optimum through the additive constant remains deterministic timing at ratio four.

**An interval away from zero also works.** The density $4a/x^2$ on $[a,4a/3]$ with $a=1/(4\log(4/3))$ gives the same moment formula at every fixed ratio in $[3,4]$. To divide the later duration into equal earlier durations, choose three or four pieces. Under length weighting this is a rotation of a uniform log interval. At $r=2+\sqrt3$ the density is unique up to scale among equal-piece constructions of width at most $4/3$. For divergent cost at $r=2+\sqrt3$, [Sparse clocks, Theorem 1](output/pdf/sparse_clock.pdf) later gave the minimum width $(2+\sqrt3)/3$ among all fixed laws on this band.

**Rounding matters.** Round each speed to its two neighboring points on a grid of $n$ equal cells, preserving its conditional mean. For fixed $3<r<4$, $\varepsilon=k h^3$ with $k>0$, and $n=\lceil h^{-p}\rceil$ with $p\ge0$, the cost divided by $\log(1/h)$ tends to $\min(1/2,(p-1/2)_+)$. Every fixed grid gives only order $h$. These results allow the number of hidden states and the rates to grow. The continuous band cost is recovered to $o(1)$ if $nh/\sqrt{\log(1/h)}\to\infty$.

**Two speeds.** For fixed rationally independent speeds $x$ and positive weights $p$, the logarithmic order at $\varepsilon=O(h^3)$ is equivalent to a nonnegative integer matrix satisfying $Ax=rx$ and $pA=rp$. Otherwise the cost is of order $h$. At speeds $1,\sqrt2$ and $r=2\sqrt2$ the unique working first weight is $2-\sqrt2$. At $\varepsilon=k h^3$ a bounded additive loss allows deviations of order $h^2\log(1/h)$.

The [verifier](verify_random_clock.py) checks these finite bounds with 160-digit intervals at $h=10^{-24}$ and $\varepsilon=2h^3$. Each row uses its own clock-averaged target. The two small upper bounds use exact fits proved by a sign change. Numerical checks of 64 stationary chains, 580 prescribed flip patterns and 10 rounded clocks supplement the proofs in the [source](paper/random_clock.tex).

| Lag ratio | Clock | Bounds on the infimum |
|---|---|---|
| $2+\sqrt3$ | Fixed speed one | $<1.420\cdot10^{-20}$ |
| $2+\sqrt3$ | Uniform on $[0,2]$ | $(26.771664,27.418073)$ |
| $2+\sqrt3$ | Inverse square, mean one | $(26.958148,27.515305)$ |
| $2\sqrt2$ | Two speeds, first weight $2-\sqrt2$ | $(27.176921,27.493632)$ |
| $2\sqrt2$ | Same speeds, first weight $3/5$ | $<2.908\cdot10^{-15}$ |

## How many settings does a random clock need?

[How fine must a random clock be?](output/pdf/clock_resolution.pdf) sharpens the rounding result above. Keep the same balanced sign, inverse-square reference clock, two population means, fixed $3<r<4$ and $\varepsilon=k h^3$ with fixed $k>0$. Speeds are independent of the dynamics. Each law acts on the candidate and target alike.

**Equal spacing.** Divide $[a,4a/3]$ into $n$ equal cells and stochastically round each speed to its adjacent endpoints with conditional mean preserved. Let $A=hn^2$. The minimum microscopic entropy rate has order $\log(1+\min(A,1/h))$. As $A\to\infty$ it is

$$
S_{\rm grid}=\tfrac12\min(\log A,\log(1/h))+O(1).
$$

This removes the possible double logarithm in the earlier estimate. Section 4 gives bounds on the additive loss when $nh$ is fixed. For $r=2+\sqrt3$ and $k=2$, a limiting $nh$ above $0.035308$ suffices to recover the continuous cost to $o(1)$, while one below $0.00092076$ forces a positive loss. The exact transition between these ranges is open.

**Paired positions.** The construction in Section 3 places two speeds inside each cell, maintaining the cell mass and mean. A quadratic phase distributes the positions. With $m$ cells, $O(h^{-4/5})$ active speeds suffice to recover the continuous cost through the constant. At this order equal spacing retains 60% of the logarithmic term. The $m^{-5/2}$ order in the Fourier metric $d_2$ is sharp among discrete approximations. The next section studies entropy inference directly and reduces the required number of settings.

**A digital dial.** Section 19 distinguishes active settings from tick pitch. At the ratio and tolerance above, $m=\lceil h^{-4/5}\rceil$ and $T=\lceil1/(10h)\rceil$ dial cells suffice with at most $4m$ active positions. For at most $N$ active settings among $T+1$ uniform ticks, the best $d_2$ approximation error has order $\max(N^{-5/2},T^{-2})$ when $4\le N\le T+1$.

The [sampler](clock_nodes.py) needs no table. Indexing starts at zero. Decimal output approximates real speeds, whereas the tick option samples an integer index with exact arithmetic given uniform random bits. Its multiplier is $a(1+j/(3T))$ for returned index $j$. The physical dial must still be calibrated.

~~~text
python -B clock_nodes.py 12 --index 1
python -B clock_nodes.py 12 --ticks 1000
~~~

Sections 20–21 compare two ideal designs with the same $2\cdot10^{31}$ settings at $h=10^{-36}$, $r=2+\sqrt3$, $k=2$. The grid admits cost below $38.977$ and the paired rule requires more than $40.773$. The proof uses analytic enclosures without allocating either list. These extreme parameters test the mathematics. The [verifier](verify_clock_resolution.py) regenerates the [monochrome figure](figures/clock_mesh.pdf) and checks the finite bounds with 140-digit intervals. See the [source](paper/clock_resolution.tex) for the localized velocity bound, the Fourier estimate and the resolution theorems.

## How many active speeds are necessary?

[How many speeds does a random clock need?](output/pdf/sparse_clock.pdf) asks for the entropy guarantee itself. Use the previous mean-one band $[a,4a/3]$, fixed $3<r<4$, balanced signs and per-reading error $k h^3$. All clocks act on both the model and their own target. The benchmark $S_\nu$ is the cost for density $4a/x^2$. The regime is $h\to0$ with unrestricted hidden size.

| Lag ratio | Number of speeds | Guarantee |
|---|---|---|
| $2+\sqrt3$, $0\le k\le11/4$ | Exactly four are needed | A fixed four-speed law can match $S_\nu$ to $o(1)$. Three speeds fail even with retuning. |
| Any fixed rational $r$ in $(3,4)$ | $\Theta(\log(1/h))$ | This order suffices for matching and is necessary even to stay bounded away from zero. |
| Any fixed real $r$ in $(3,4)$ | $O_r(\log(1/h))$ suffices | The general existence proof uses a stationary choice of partitions and residual lengths. |
| Any $r$ in this interval outside the algebraic integers | No fixed cap suffices | For every fixed cap the cost is uniformly $\Theta(h)$. |

A known law with a balanced partition and a repeated piece has the sharp moment formula even when the lengths in a partition differ. At $r=2+\sqrt3$ the minimum width (largest speed divided by smallest) allowing divergence among fixed laws on the band is $r/3$. The four-speed family attains it. The default half mixture strictly improves the continuous constant, by approximately $0.00011949$ at $k=2$. A different mixture in $(0.27408908,0.27408910)$ matches it there.

The explicit $7/2$ construction uses eight anchors and eleven weighted branches. At $h=10^{-36}$ and $k=2$, depth 265 uses 1,064 exact positions and forces cost above $35.408$. The equally spaced clock with the same number of positions admits cost below $2.544\cdot10^{-22}$. Section 23 of the paper proves the same strict separation with both clocks required to fit the very same two continuous-band readings exactly. Section 24 shows that the logarithmic construction for general ratios can also preserve the benchmark targets exactly. Positions refer to active multipliers per reading. A digital dial needs adequate pitch in addition. See Section 25 for a sufficient condition and the [partition diagram](figures/sparse_clock.pdf) for both constructions.

~~~text
python -B sparse_clock.py
python -B sparse_clock.py --depth 265
python -B sparse_clock.py --depth 265 --exact
python -B sparse_clock.py --depth 32 --ticks 10000
~~~

The [generator](sparse_clock.py) previews decimal values. Exact branch output gives rational triples $(z,u,v)$ for speed $az$ and probability $u+v\log(4/3)$. With $T$ dial intervals the first column is an integer $j$ for speed $a(1+j/(3T))$. The [verifier](verify_sparse_clock.py) regenerates the plate, enumerates the short lists and checks the finite certificates. The [paper source](paper/sparse_clock.tex) distinguishes exact bounds from floating-point diagnostics. The sharp count for a general irrational ratio and robustness to imperfect weights remain open.
