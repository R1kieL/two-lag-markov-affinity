# Two autocorrelation lags distinguish cycle affinity from entropy production

[Overview](../README.md) · [Sharp bound](../output/pdf/sharp_gap.pdf) · [Fixed data](../output/pdf/finite_gap.pdf)

Research note, 12 December 2026. The statements below concern exact population correlations.

Fix a physical lag $h>0$. Consider every stationary, irreducible, finite-state continuous-time Markov chain with time-independent rates, physically even states and a nonconstant real instantaneous readout $Y$. The number of states, rates, readout and stationary distribution may vary between realizations. Set $r=\rho(h)$ and $s=\rho(2h)$ for the centered, variance-normalized autocorrelation. Let $F_*$ and $\sigma_*$ denote the separate infima of the largest absolute simple-cycle affinity and the stationary entropy production rate in units of $k_B$, over realizations of this exact pair.

For rates $q_{ij}$ and stationary probabilities $\pi_i$, use $\mathcal F_c=\sum_{(i,j)\in c}\log(q_{ij}/q_{ji})$ and $\sigma=\sum_{i\ne j}\pi_iq_{ij}\log[(\pi_iq_{ij})/(\pi_jq_{ji})]$. Terms with zero forward flux contribute zero to $\sigma$. A one-way edge gives infinite entropy production and infinite maximum affinity in an irreducible chain.

## Classification

The feasible region is $-1<r<1$ and $2r^2-1<s<1$. Within this region the following statements hold.

| Property of the data | Exact condition |
| --- | --- |
| A detailed-balance realization exists | $0<r<1$ and $r^2\le s<r$ |
| $F_*=0$ | $0\le r<1$ and $r^2\le s\le r$ |
| $\sigma_*=0$ | Every feasible pair |
| A realization with a time-reversible scalar record exists | Every feasible pair |

**Update, 14 December 2026.** The zero entropy-production infimum in this table allows the single-time distribution of the probe to change freely. With an additional finite bound on any standardized absolute moment of order greater than two, the zero set of the entropy-production infimum becomes the same as the zero set of $F_*$ among feasible data. The [moment note](../output/pdf/moment.pdf) gives the explicit bound and the small-departure scaling. A separate [stability result](../output/pdf/stability.pdf) applies when a known cycle-length cap and affinity ceiling are nearly saturated.

In particular, the line $0\le r=s<1$ excludes detailed balance while allowing arbitrarily weak driving at exactly the specified data. Outside the closed equilibrium region the affinity bound below is positive. The [follow-up working paper](../output/pdf/prefactor.pdf) studies the regime $s\uparrow r^2$ for fixed $0<r<1$. It writes $F_*(r,d)$ with the second argument $d=r^2-s$.

![Regions for exact two-lag data and a six-state family with identical normalized correlations](../figures/two_lags.png)

The solid parabola belongs to the equilibrium region for $0<r<1$. The dashed segment $s=r$ for $0<r<1$ and the origin have zero infimum without attainment. The outer dashed boundary is excluded. The right panel varies the fraction of time spent on the ring in the six-state example below.

## A positive affinity bound over the whole exterior

Define

$$
z=\max\left\{0,-r,\frac{r^2-s}{1-r^2},\frac{s-r}{1-r}\right\}.
\qquad
F_*\ \ge\ 4\pi\,\frac{\sqrt z}{1-z}. \tag{1}
$$

Use the stationary inner product and a centered unit vector $f$. Write $P=P_h$, $S=(P+P^*)/2$, $B=(P-P^*)/2$. Then

$$
r=\langle f,Sf\rangle,\qquad s=\|Sf\|^2-\|Bf\|^2.
$$

Let $K_0$ be the generator sector constant and choose $0\le k<1$ by $K_0=2\sqrt{k}/(1-k)$. The [fixed-lag determinant estimate](OPERATOR.md#proof) gives $r^2-s\le k(1-r^2)$ for every unit vector at any lag. Applying this at $h/2$ yields $\langle g,P_h g\rangle\ge(1+k)\langle g,P_{h/2}g\rangle^2-k\ge-k$ for every unit $g$. Hence $-kI\le S\le I$. The scalar inequality $\lambda^2\le(1-k)\lambda+k$ on $[-k,1]$ gives $s\le(1-k)r+k$. Thus $z\le k$, and (1) follows from $2\pi K_0\le\mathcal F_{\max}$. This argument uses the semigroup at half the observed lag without measuring that lag. [Propagation estimate, pp. 1–2](https://github.com/R1kieL/finite-lag-correlation-asymmetry/blob/v0.2/output/pdf/finite_lag.pdf) · [Microscopic bound](https://arxiv.org/abs/2303.13116)

The direct restriction $r\ge-k$ is also the real-axis bound in [Arlinskiĭ and Zagrebnov, Eq. (3.4) and Theorem 3.4](https://arxiv.org/pdf/0810.3072#page=8).

## Exact constructions

**Necessity.** Every entry of $P_h$ is positive. Any triple of states at times $0,h,2h$ occurs with positive probability. A nonconstant scalar readout therefore gives a positive definite three-by-three correlation matrix. Its determinant is $(1-s)(1+s-2r^2)$. At detailed balance the spectral representation gives $r=\mathbb E U$, $s=\mathbb E U^2$ for a variable $0<U<1$ (the centered observable has no constant mode). This implies the first two necessary conditions in the table, together with (1). [Aldous and Fill, Eq. (3.51)](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S5.html)

**A common construction.** Use disjoint homogeneous rings and one hub. On ring $j$, with $n_j\ge3$ sites and $\theta_j=2\pi/n_j$, the clockwise and counterclockwise rates $p_j,q_j$ are positive. Each site jumps to the hub at rate $\gamma>0$. The hub jumps to each site of ring $j$ at rate $\gamma\epsilon w_j/[(1-\epsilon)n_j]$, where $0<\epsilon<1$ and the positive weights sum to one. The stationary masses are $1-\epsilon$ on the hub and $\epsilon w_j/n_j$ per site on ring $j$. Each spoke balances separately.

Read out $\cos(\theta_j l)$ at site $l$ and zero at the hub. This signal has mean zero and variance $\epsilon/2$. Its normalized autocorrelation is

$$
\rho(t)=\sum_j w_j e^{-\alpha_j t}\cos(\omega_j t),\qquad
\alpha_j=\gamma+(p_j+q_j)(1-\cos\theta_j),\quad
\omega_j=(p_j-q_j)\sin\theta_j,\quad t\ge0. \tag{2}
$$

This follows by applying the generator to the sine and cosine on each ring, extended by zero elsewhere. Any finite set of $\alpha_j>0$ and finite $\omega_j$ is attainable. Choose $0<\gamma<\min_j\alpha_j$ and then $n_j$ large enough that $|\omega_j|\tan(\pi/n_j)<\alpha_j-\gamma$. Solve (2) for the rates. Reflection $l\mapsto-l$ on each ring fixes the readout and conjugates the generator to its stationary adjoint. All finite-dimensional distributions of the signal are therefore invariant under time reversal.

The hub connects the rings through a single vertex. A simple cycle that uses the hub traverses a segment of one ring, and its two spoke rate ratios cancel. The full rings maximize the absolute affinity. Summing stationary edge contributions gives

$$
\mathcal F_{\max}=\max_j n_j|\log(p_j/q_j)|,\qquad
\sigma=\epsilon\sum_j w_j(p_j-q_j)\log(p_j/q_j). \tag{3}
$$

**Every feasible pair.** Choose $\max\{s,2r^2-s\}<b^2<1$ with $b>0$, and put $c=\sqrt{(1+s/b^2)/2}$. Then $0<c<1$ and $|r|<bc$. Use two rings with common decay $\alpha=-\log b/h$, phases $\omega_\pm h=\arccos(\pm c)$, and weights $w_\pm=(1\pm r/(bc))/2$. Equation (2) gives $r$ and $b^2(2c^2-1)=s$ exactly. For a fixed choice of these parameters, (2) is independent of $\epsilon$ at **all** lags, whereas (3) tends to zero in entropy production as $\epsilon\downarrow0$. This constructs one entire normalized curve per pair with arbitrarily small dissipation. The marginal readout distribution varies with $\epsilon$. Rescaling the readout to unit variance preserves its covariance curve and makes its range grow.

**Equilibrium region.** An exponential mode with one-step value $u\in(0,1)$ is realized by a symmetric ring with $\alpha=-\log u/h$. For $s=r^2$ use $u=r$. For $r^2<s<r$ choose $0<u<(r-s)/(1-r)$ and $v=(s-ru)/(r-u)$. Then $0<u<r<v<1$. A mixture on $u,v$ with mean $r$ has second moment $s$. Both rings can be symmetric, giving detailed balance.

**Boundary with zero infimum.** Fix $0<r=s<1$. For $0<b<1$ put $u=r(1+b)/(r+b)$, so $r<u<1$. Use a symmetric triangle with one-step mode $u$ and a biased triangle with decay $-\log b/h$ and phase $\pi$ at time $h$. The latter contributes $-b,b^2$ at the two lags. Give the first mode weight $(r+b)/(u+b)$. The first moment is $r$ and the second is $(u-b)r+ub=r$. Take $\gamma$ equal to half the smaller decay rate. As $b\downarrow0$ the biased triangle's rate difference stays fixed and its rate sum diverges. Equation (3) gives $\mathcal F_{\max}\to0$. At the origin take two triangles with common decay $-\log b/h$, phases $0,2\pi/3$, and weights $1/3,2/3$. Both correlations vanish exactly and the same limit applies. All these chains are irreducible for every positive $b$. The spectral condition excludes exact detailed balance on the boundary.

## How much can the affinity bound miss near equilibrium?

For $s<r^2$ set $d=r^2-s$, $b=\sqrt{r^2+d}$ and $\phi=\arccos(r/b)$. One ring without a hub, with decay $-\log b/h$ and frequency $\phi/h$, produces the given pair. For sufficiently large $n$ its affinity is $2n\operatorname{artanh}[(\phi/(-\log b))\tan(\pi/n)]$. Letting $n\to\infty$ gives

$$
4\pi\frac{\sqrt z}{1-z}\le F_*\le 2\pi\frac{\phi}{-\log b}.
$$

For fixed $0<r<1$ and $d\downarrow0$, these initial lower and upper bounds are asymptotic to $4\pi\sqrt d/\sqrt{1-r^2}$ and $2\pi\sqrt d/[r(-\log r)]$, respectively. The square-root order is sharp in the Markov class. The [variational analysis](../paper/prefactor.tex) gives the optimal coefficient as an equilibrium optimization. The [unrestricted equality test](../followup/rigidity/README.md) proves that the leading operator lower bound $2\pi/M(-\log r)$ is strict except at $r=1/e$.

## What an additional measurement buys

Suppose the variance $V$ and the full range $L=\max Y-\min Y$ of the readout are known, or a positive lower bound on $V/L^2$ is available. A direct, generally nonoptimal estimate is

$$
h\sigma\ \ge\ \frac{V}{L^2}\max\{0,8(r^2-s),-16r,4(s-r)\}. \tag{4}
$$

For $B_t=(P_t-P_t^*)/2$, the stationary path relative entropy over duration $t$ is $t\sigma$. Restrict to the two endpoints, condition on the initial state, and apply Pinsker's inequality in each row. The change in the expectation of any observable $g$ is at most its range times the row total variation. Hence $8\|B_t g\|^2\le t\sigma\,\mathrm{range}(g)^2$. For the raw centered readout $f$, $\|B_h f\|^2\ge V(r^2-s)$ and $\|B_{h/2} f\|^2\ge -Vr$ by the symmetric/skew decomposition. For the last term use $g=(I-S)f$. Its range is at most $2L$ since $S$ is stochastic. Moreover

$$
\langle g,Sg\rangle
=\langle f,(S-S^2)f\rangle-\langle f,S^2(I-S)f\rangle
\le V(r-s).
$$

Thus $\|B_{h/2}g\|^2\ge V(s-r)$, proving (4). The same conditioning and Pinsker argument appears for a different statistic, binary persistence, in [Dobrynin and Stroujkova, Sec. S5.3](https://arxiv.org/pdf/2611.24898#page=18). For a binary readout with one-state probability $p$, $V/L^2=p(1-p)$. A finite sample's observed extrema need not bound the full physical range.

## Concrete six-state example

The [five-state ring](OPERATOR.md#five-state-ring-and-choice-of-lag) has rates $2,1$. Use a single five-site ring in (2) with rates $3/2,1/2$ and $\gamma=1-\cos(2\pi/5)$. This preserves its entire normalized cosine autocorrelation, since both the decay and frequency agree. Now $\mathcal F_{\max}=5\log 3$ and $\sigma=\epsilon\log 3$. At $h=0.36$, the earlier [one-step estimate](OPERATOR.md) gives every realization of the two normalized numbers the lower bound $\mathcal F_{\max}\ge 2.3087759\ldots$. Stronger [continuous-time bounds](affinity.md) are now available. Even this reversible scalar signal can force a positive affinity floor while admitting arbitrarily small entropy production.

## Related work and checks

The sign of $s-r^2$ already appears in [Dobrynin and Stroujkova, Fig. 2(a) and Eq. (S8.13)](https://arxiv.org/pdf/2611.24898#page=24). Their four-rate binary sensor has an equilibrium-realizability criterion and dissipation bounds using additional switching statistics. [Amann, Schmiedl and Seifert](https://arxiv.org/abs/1001.0528) treat on-off records of three-state systems. [Petkov](https://hexagonmath.org/2611.00658v1) treats equilibrium realizations of full observed laws and higher-order tests. Here the infima constrain only two scalar normalized autocorrelations, with the readout law free to vary. These comparisons leave priority open.

From the repository root, run `python -B checks/verify.py` for the fixed-lag estimates, `python -B checks/verify.py --region` for an additional heterogeneous-chain check of (1) and (4), and `python -B checks/check_region.py` for the Markov constructions and figure. The calculations use NumPy, SciPy and Matplotlib. This working note and its checks were prepared with OpenAI Codex and await independent review.
