# Cycle affinity

[Start](../README.md) · [Paper index](README.md) · [Review status](REVIEW.md) · [Reproduction](../checks/README.md)

For the sharp bound from one gap, start with [the nine-page paper](../output/pdf/sharp_gap.pdf). For fixed first correlation and a vanishing gap, go to [the equality test](../followup/rigidity/output/pdf/rigidity.pdf). These are different optimization problems.

For the two-lag problem, take a real centered unit readout and set $r=\rho(h)$, $s=\rho(2h)$ and $d=r^2-s$. Assume stationarity, continuous time, finitely many even states, time-independent rates and irreducibility. Each section defines its own variables. In particular $r$ may denote a lag ratio in the design problems and a correlation in the affinity problems.

## A sharp bound from the gap alone

For $0<d<1$ solve the strictly increasing scalar equation

$$
e^{-\theta\cot\theta}\sin\theta=\sqrt d,\qquad 0<\theta<\pi/2,\qquad k=\tan\theta.
$$

The infimum of the largest cycle affinity is $2\pi k$. If every simple cycle visits at most $N$ states, the minimum is $2N\operatorname{artanh}(k\tan(\pi/N))$ when $k<\cot(\pi/N)$. Above or at this threshold there is no finite-affinity realization with that cap. The cap allows networks with more than $N$ states.

Uniform rings supply the sharp examples. They all have the same damped cosine autocorrelation. For the first cosine on a five-state ring with clockwise and reverse rates 2 and 1, the maximizing lag for $d$ is $h_*=0.452278994780\ldots$. With a cap of five, the bound recovers $5\log 2$ exactly. With no cap, the infimum is $2.882687553257\ldots$ even if the entire autocorrelation is given. The measured stationary signal can have exactly the same law under time reversal.

Theorem 4 shows that every finite minimizer with a cycle cap of $N$ can be partitioned into $N$ classes with the same rates between classes as a uniform ring. Extra microscopic states are possible. On a ring, changing only the phase of a cosine readout can turn a time-reversible signal into one that reveals every state, while preserving all its autocorrelations.

At fixed $d$ the unique minimizing first correlation is $r_d=e^{-\theta\cot\theta}\cos\theta$. Prescribing another $r$ raises the infimum strictly. The [sharp-bound paper, Sections 4–6](../output/pdf/sharp_gap.pdf) controls the whole correlation near equality and shows that the excess cost is of order $\sqrt d\,(r-r_d)^2$ on compact positive first-correlation intervals for small $d$. At $r=1/e$ this yields the next term $+(\pi e^3/3)d^{3/2}$ for unrestricted networks.

### How the two results fit together

The first paper lets $r$ move. At a given gap $d$ its cheapest pair has first correlation $r_d$. The curve approaches $1/e$ from below, since

$
\lim_{\theta\downarrow0}e^{-\theta\cot\theta}\cos\theta=1/e,\qquad
\frac{d}{d\theta}\log\big(e^{-\theta\cot\theta}\cos\theta\big)
=\frac{\theta-\tan\theta}{\sin^2\theta}<0 .
$

Thus at **fixed** $r=1/e$ a positive gap already costs strictly more than the gap-only minimum. That difference disappears in the coefficient of $\sqrt d$. This explains how strictness at each finite gap can coexist with equality at leading order.

At another fixed $r$, the relevant operator lower bound itself increases from $2\pi e$ to $2\pi/M(-\log r)$. Showing that the cost exceeds $2\pi e$ would leave open whether it reaches this higher benchmark. The [second paper, Theorems 1–2](../followup/rigidity/output/pdf/rigidity.pdf) rules out equality even with that benchmark when every simple cycle is charged. The amount by which the coefficient exceeds it remains unknown. See the [definition of $M$](../followup/rigidity/README.md#two-numbers-and-two-prices).

## What survives near the maximum gap?

The [stability paper](../output/pdf/stability.pdf) fixes a maximum simple-cycle length $N$ and a positive upper bound on absolute cycle affinities. Write $Y^2$ for the resulting maximum gap, $\delta=1-\sqrt d/Y$ and $\Sigma_*$ for the entropy produced per sampling interval by the uniform ring at that maximum.

* For fixed standardized fourth moment $M_4$, the least limiting entropy production per interval as $\delta\to0$ is $\chi_N\Sigma_*/M_4$, with $\chi_3=9/8$, $\chi_4=1$ and $\chi_N=3/2$ for $N\ge5$. The feasible limiting moment range begins at one for $N=3,4$ and at $3/2$ otherwise. No mixing assumption enters this result.
* At least $\lceil N/2\rceil$ distinct readout values are necessary to approach the ceiling. The count is attainable. Unbounded amplitudes at vanishingly rare states cannot circumvent the threshold.
* Given a bounded readout and a uniform Poincaré inequality for the symmetric part of the generator, one partition into $N$ classes reproduces the ring transition probabilities with $O(\sqrt\delta)$ error in stationary root mean square, uniformly over time. Instantaneous class rates need additional control of the exit rates. The estimates contain unspecified constants.

A path of triangles attains the exceptional limiting value with binary readings. Rapid jumps to reversible leaves explain why transition probabilities and generator entries behave differently. [Figures](../figures/stability.pdf) · [Figure code](../checks/stability_figure.py) · [Checks](../checks/verify_stability.py)

## Retaining the two measurements separately

The [fixed-data paper](../output/pdf/finite_gap.pdf) proves a strict separation between the one-step contraction problem and the continuous-time generator problem at every $0<r^2-s<1-r^2$. A sequence of finite semidefinite tests converges to the infimum $K_{\rm ct}$ over real contraction generators in all finite dimensions. The intermediate clock points are auxiliary variables. They require no additional observations.

| Five-state data | Certified interval for $K_{\rm ct}$ | Lower bound on affinity, no cap | Affinity interval, cycle cap of five |
|---:|---:|---:|---:|
| $h=0.100$ | $(0.303400,0.303421912)$ | 1.906318 | $(2.24111,2.24174)$ |
| $h=0.359$ | $(0.451725,0.451770027)$ | 2.838271 | $(3.40806,3.40930)$ |

Each sector interval has relative width below $0.01\%$. Its upper endpoint comes from a two-dimensional generator. The generator problem is a relaxation of the physical network problem. Only the lower endpoint transfers directly to a universal lower bound on cycle affinity. At $h=0.359$ with the cap of five, retaining both correlations improves the gap-only bound of about $3.36333$.

The last column uses separate Markov upper bounds from [joined pentagons, Sections 24–27](../output/pdf/prefactor.pdf). Both correlations are fitted exactly. The network may have many more than five states. Relative to the printed lower endpoints, these intervals have widths below $0.029\%$ and $0.037\%$. They bracket infima over networks, even though a particular five-state source has affinity $5\log 2$.

Two dimensions do not suffice in general. At $r=-10^{-6}$ and $s=3r^2/4$, every planar generator has a sector cost more than 16.5 times that of an explicit three-dimensional construction. A five-state chain produces the same observations with maximum affinity below $0.08202$. The ratio of planar to unrestricted sector costs diverges along this family. Sections 8–10 give the exact leading sector cost as both correlations tend to zero in the specified directions, with matching Markov constants for caps three and four. Exact planar optimality for the two positive examples above remains open.

## The cost of a small autocorrelation gap in Markov networks

For a stationary, finite-state jump process let $0<r=\rho(h)<1$ and $d=r^2-\rho(2h)>0$. Over all hidden networks and real instantaneous probes reproducing these numbers, the least possible maximum cycle affinity obeys

$$
F_*(r,d)=C(r)\sqrt d+O_r(d^{3/2}).
$$

The [working paper](../output/pdf/prefactor.pdf) gives an equilibrium variational formula for $C(r)$ and evaluates its global minimum $2\pi e$ at $r=1/e$. It evaluates the coefficient for every $0<r<1$ under a maximum simple-cycle length of three or four. For general networks the scalar bounds differ by at most a factor $\pi/(2\sqrt2)$, with narrower numerical intervals at several first correlations. The exact scalar evaluation for unrestricted networks away from $1/e$ remains open.

### When is the scalar bound sharp under a cycle cap?

Set $a=-\log r$ and $b=b_*(a)$, the maximizer of $\sqrt{ab}(e^{-a}-e^{-b})/(b-a)$ with the continuous value at $a=b$. Call its maximum $M(a)$ and let $\tau=\max(a,b)/\min(a,b)$. For a cap of $N$ on simple-cycle length the scalar lower bound on the coefficient is $2N\tan(\pi/N)/M(a)$. [Theorem 9](../output/pdf/prefactor.pdf) concerns the infimum defining this coefficient.

| Cycle cap | Equality with the scalar lower bound |
|---|---|
| Three or four | Every $0<r<1$. See Theorem 8. |
| Five | Equality at $\tau=1$ and at the six pentagon ratios in Section 24. Strict for $1<\tau<(5-\sqrt5)/2$. All other cases remain open here. |
| Six | Exactly $\tau=1,2$. |
| Any fixed $N\ge7$ | Exactly $\tau=1$, equivalently $r=1/e$. |

The fixed-cap proof uses longest cycles in each block. Equality may require a sequence of finite networks. Combining its strictness for $N\ge7$ with the [unrestricted proof, page 23](../followup/rigidity/output/pdf/rigidity.pdf) now gives a positive separation uniform over these caps for each fixed $r\ne1/e$. No numerical separation is specified.

### Can arbitrarily large networks reach the operator bound?

**Only at $r=1/e$.** [Equality in the two-lag response bound, pages 1–5](../followup/rigidity/output/pdf/rigidity.pdf) proves $C(r)>2\pi/M(a)$ elsewhere, uniformly on compact subsets of $(0,1)$ away from that point. There is no upper bound on readout amplitudes or kinetic rates, and no assumed lower bound on the spectral gap.

Pages 6–23 use the signed gains of all simple cycles. The proof rules out two nearly extremal coordinates with distinct positive decay rates. It allows cycles to share vertices and permits arbitrary positive stationary masses. The earlier [restricted results](../followup/README.md) still give quantitative tests, including the penalty for finitely many readout levels at $1/e$.

### What if only a chosen cycle decomposition is charged?

[Theorem 3 on pages 24–27](../followup/rigidity/output/pdf/rigidity.pdf) fixes any finite list of distinct positive lags. Assume the data are not all one and admit a finite operator sector cost $k$ in the sense of page 24. The infimum of the sector constant over finite Markov chains is also $k$. Optimizing the largest affinity among the cycles used in a positive decomposition of the stationary current gives $2\pi k$. A length cap $n$ on these cycles alone gives $2n\operatorname{artanh}(k\tan(\pi/n))$ below the threshold $k=\cot(\pi/n)$, with no finite price at or above the threshold. Other simple cycles can have larger affinity. [Checks and proof boundaries](../followup/rigidity/README.md).
