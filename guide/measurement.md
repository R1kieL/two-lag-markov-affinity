# Choosing the observation times

[Start](../README.md) · [Paper index](README.md) · [Review status](REVIEW.md) · [Reproduction](../checks/README.md)

Begin with [two exact sampling times](../output/pdf/handful.pdf). A common clock, independent errors in the two times and an average over random clock speeds lead to different optimization problems.

Run the examples from the repository root.

## Where should the two readings go?

[Choosing two lags for a binary clock](../output/pdf/handful.pdf) gives a self-contained answer for a balanced sign and the target $R(t)=e^{-t}\cos t$. The observations are two population autocorrelations, each within absolute error $\varepsilon$ of the target. Allow any finite number of hidden states. At given times $0<x<y$, let $S(x,y;\varepsilon)$ be the least possible microscopic entropy rate, interpreted as an infimum. In units of the decay time, set $E=\log(1/\varepsilon)$.

$$
\sup_{0<x<y\le b} S(x,y;\varepsilon)
=\frac{E}{6}+\frac12\log\frac{4\cdot 2^{1/3}}5+o(1),
\qquad x=(\varepsilon/2)^{1/3},\quad y=4x.
$$

The displayed pair attains this expansion for any fixed positive horizon $b$, including infinity. Every pair within $o(1)$ of the optimum has $x/(\varepsilon/2)^{1/3}\to1$ and $|y-4x|=O(\varepsilon E)$. The [time-alignment paper](../output/pdf/timing.pdf) proves sharpness of this timing scale for bounded loss. A sufficiently small constant on the same scale even preserves the displayed expansion. The result also holds when the full sign record is required to be time reversible.

- **Integer ratios.** At fixed $m\ge2$ and $x\to0$, put $G=(m+1)(x/3+\varepsilon/(m(m-1)x^2))$ and $z=\sqrt{(1-2G)_+}$. The floor at $x,mx$ is $z\,\operatorname{artanh}z+o(1)$ even under any cap of at least six. At powers of two Section 12 gives two finite inequalities and a relative estimate that stays sharp as the cost vanishes.
- **Fixed noninteger ratios.** For $r>1$ nonintegral and $\varepsilon=o(x^2)$ the unrestricted floor at $x,rx$ is of order $x$, even with exact data. A rare fast ring hides a full rotation at the first time. It can require many hidden states. Optimizing over all ratios under a six-state cap remains a separate problem.
- **The equilibrium threshold.** At fixed $r>1$ and small $x$, the smallest tolerance allowing a reversible hidden chain solves $(R(x)-\varepsilon_*)^r=R(rx)+\varepsilon_*$. A symmetric two-state chain attains it. Section 3 gives a positive lower bound below this threshold.

For example at $x=10^{-12}$ and $\varepsilon=2\cdot10^{-36}$, the rate exceeds $13.703938$ at $y=4x$, while at $y=(2+\sqrt3)x$ a finite model costs less than $8.53\cdot10^{-9}$. The [verifier](../checks/verify_handful.py) encloses both examples, the eight rows of Section 13 and a four-state model at $\varepsilon=\varepsilon_*-10^{-40}$ for $x=10^{-8}$ and $r=4$. It also runs 640 numerical tests of the first-pair argument and the derivative estimate. These comparisons use simultaneous deterministic tolerances. They assume no particular trajectory length or sampling scheme.

## How precisely must the times be aligned?

[How precisely must two lags be aligned?](../output/pdf/timing.pdf) gives the following results for the same balanced binary clock. Put $x=(\varepsilon/2)^{1/3}$, $M=\log(1/x)$ and $y=4x+\Delta$ with $\Delta=o(x)$. The scale is

$$
D=x^3 M=\frac{\varepsilon}{6}\log\frac{2}{\varepsilon}.
$$

The entropy floor stays within bounded additive error of the best possible two-lag guarantee **if and only if** $|\Delta|=O(D)$. A sufficiently small constant times $D$ preserves the optimal additive constant too. A sufficiently large constant causes a strict loss. The exact loss at each fixed multiple of $D$ is open. If $|\Delta|/D\to\infty$ the loss diverges. For every fixed $0<\nu<1$ the quantitative law in $|\Delta|\le x^{2+\nu}$ is

$$
S(x,y;\varepsilon)=\frac12\log\frac{4}{5x}-\frac12\log(1+|\Delta|/D)+O(1).
$$

- **All schedules.** For arbitrary positive times the guarantee is within $O(1)$ of optimal exactly when $x\asymp\varepsilon^{1/3}$, $y/x$ stays bounded and $y$ lies within $O(\varepsilon E)$ of an integer multiple $mx$ with $m\ge2$. The integer can vary. Section 15 uses the global comparisons from the earlier paper.
- **An uncertain second time.** Let $x$ be exact, require every possible ratio $(y+e)/x$, $|e|\le W$, to lie in a fixed compact interval inside $(1,\infty)$ with an integer in its interior. Set $t_*=\max\{\varepsilon^{1/3},(W/\log(1/W))^{1/3}\}$. Choosing $x=t_*$ and an interior integer ratio gives the best worst-case floor $\tfrac12\log(1/t_*)+O(1)$. Theorem 3 characterizes all schedules attaining this precision.
- **Finite checks.** The [timing verifier](../checks/verify_timing.py) encloses six shifted fits and the aligned lower bound by 150-digit interval arithmetic. The largest hidden ring has $2^{18}$ sites. A Poisson tail estimate avoids building its matrix. The script also solves the auxiliary evolution equations for 864 changes of speed and checks 144 marked probability comparisons numerically. Inputs are specified in the script. These results concern deterministic errors, without an assumption on sampling noise.

## What if the ratio of the two lags can grow?

[How far apart should two measurements be?](../output/pdf/separation.pdf) removes the fixed ratio range in the preceding experiment. Keep the balanced binary signal, the damped cosine target and the deterministic value tolerance $\varepsilon$. The first lag $x$ is exact. The second can be any single lag $v\in[y-W,y+W]$ with $x<y-W$. The model may depend on the actual lag. The optimal worst-case entropy floor satisfies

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

The [verifier](../checks/verify_separation.py) needs only mpmath and the Python standard library. It encloses three schedules over continuous intervals of second times with 270-digit interval arithmetic, checks the fine sign patterns and verifies the phase-search and scaling examples. For $W=10^{-12}$, $\varepsilon=W^8$, $x=W^{9/2}$ and $y=1.001W$, the worst guarantee of this particular schedule is between $14.364566$ and $14.367099$. The tiny first lags illustrate a population-level limit. A minimum achievable lag or an observation budget would change the design problem.

### When the first time is uncertain too

Theorem 3 on page 18 allows the first lag to vary by $U$ in either direction and imposes a minimum actual first lag $L$. Both actual times may vary independently. For a trial scale $t$ put $p=\max\{L,U,\varepsilon/t^2\}$. Choose the least $t\ge\max\{L,U,W,\varepsilon^{1/3}\}$ with

$$
p^3\Phi(W/p+tU/p^2)\le t^5,
\qquad \Phi(z)=\frac{z}{1+\log(1/z)} \quad (0<z<1),
$$

where $\Phi(0)=0$ and $\Phi(z)=1$ above the unit threshold, including equality. Use nominal times $x=2\max\{p,t^{5/3}\}$ and $y=x\lceil 8t/x\rceil$. The optimal floor is $\tfrac12\log(1/t)+O(1)$. With equal radii $U=W$, $L=0$ and $W>\varepsilon^{5/11}$ it becomes $\tfrac3{10}\log(1/W)+O(1)$. With an exact first time the minimum-lag constraint changes the original scale $T$ to $\max\{T,L,(L^3\Phi(W/L))^{1/5}\}$ when $L>0$.

## What changes when both lags come from one clock?

[Two autocorrelations on a shared clock](../output/pdf/shared_clock.pdf) distinguishes two uses of calibration. A setting $t$ corresponds to a physical duration $c(t)$ measured from the same origin. The uncertainty concerns a joint pair of durations. There is no averaging over a distribution of clock errors.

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

The [verifier](../checks/verify_shared_clock.py) uses 145-digit intervals for the finite data, solves the scale tests independently, and checks conditional flows and entropy costs in both time directions for 64 sign words. The latter checks are numerical diagnostics. The proof uses the three companion papers above. The additive constant in the general joint-set estimate and the effects of a fixed hidden state cap remain open.

## Can random timing protect a noninteger ratio?

[Two autocorrelations under a random clock](../output/pdf/random_clock.pdf) considers a different experiment. A known nonnegative multiplier $\Lambda$, independent of the hidden process, changes a nominal time $t$ to $\Lambda t$. Keep only the two population averages at $h$ and $rh$. Both the same hidden chain and the target $R(t)=e^{-t}\cos t$ are averaged with this law. The absolute tolerance is $\varepsilon$ per average. The inference concerns microscopic entropy production and still holds with a time-reversible sign process.

With $m_j=\mathbb E\Lambda^j$ define

$$
G=\frac{r+1}{m_2}\left(\frac{m_3 h}{3}+\frac{\varepsilon}{r(r-1)h^2}\right),\qquad z=\sqrt{(1-2G)_+}.
$$

As $h\to0$, the minimum cost is $z\operatorname{artanh}z+o(1)$ for every fixed integer $r\ge2$ and any fixed bounded clock with positive mean. The formula holds for all fixed real $r>1$ for scale mixtures of uniforms starting at zero. At a fixed positive horizon these clocks favor $r=2+\sqrt3$. Over all clocks of mean one with a common speed cap the optimum through the additive constant remains deterministic timing at ratio four.

**An interval away from zero also works.** The density $4a/x^2$ on $[a,4a/3]$ with $a=1/(4\log(4/3))$ gives the same moment formula at every fixed ratio in $[3,4]$. To divide the later duration into equal earlier durations, choose three or four pieces. Under length weighting this is a rotation of a uniform log interval. At $r=2+\sqrt3$ the density is unique up to scale among equal-piece constructions of width at most $4/3$. For divergent cost at $r=2+\sqrt3$, [Sparse clocks, Theorem 1](../output/pdf/sparse_clock.pdf) later gave the minimum width $(2+\sqrt3)/3$ among all fixed laws on this band.

**Rounding matters.** Round each speed to its two neighboring points on a grid of $n$ equal cells, preserving its conditional mean. For fixed $3<r<4$, $\varepsilon=k h^3$ with $k>0$, and $n=\lceil h^{-p}\rceil$ with $p\ge0$, the cost divided by $\log(1/h)$ tends to $\min(1/2,(p-1/2)_+)$. Every fixed grid gives only order $h$. These results allow the number of hidden states and the rates to grow. The continuous band cost is recovered to $o(1)$ if $nh/\sqrt{\log(1/h)}\to\infty$.

**Two speeds.** For fixed rationally independent speeds $x$ and positive weights $p$, the logarithmic order at $\varepsilon=O(h^3)$ is equivalent to a nonnegative integer matrix satisfying $Ax=rx$ and $pA=rp$. Otherwise the cost is of order $h$. At speeds $1,\sqrt2$ and $r=2\sqrt2$ the unique working first weight is $2-\sqrt2$. At $\varepsilon=k h^3$ a bounded additive loss allows deviations of order $h^2\log(1/h)$.

The [verifier](../checks/verify_random_clock.py) checks these finite bounds with 160-digit intervals at $h=10^{-24}$ and $\varepsilon=2h^3$. Each row uses its own clock-averaged target. The two small upper bounds use exact fits proved by a sign change. Numerical checks of 64 stationary chains, 580 prescribed flip patterns and 10 rounded clocks supplement the proofs in the [source](../paper/random_clock.tex).

| Lag ratio | Clock | Bounds on the infimum |
|---|---|---|
| $2+\sqrt3$ | Fixed speed one | $<1.420\cdot10^{-20}$ |
| $2+\sqrt3$ | Uniform on $[0,2]$ | $(26.771664,27.418073)$ |
| $2+\sqrt3$ | Inverse square, mean one | $(26.958148,27.515305)$ |
| $2\sqrt2$ | Two speeds, first weight $2-\sqrt2$ | $(27.176921,27.493632)$ |
| $2\sqrt2$ | Same speeds, first weight $3/5$ | $<2.908\cdot10^{-15}$ |

## How many settings does a random clock need?

[How fine must a random clock be?](../output/pdf/clock_resolution.pdf) sharpens the rounding result above. Keep the same balanced sign, inverse-square reference clock, two population means, fixed $3<r<4$ and $\varepsilon=k h^3$ with fixed $k>0$. Speeds are independent of the dynamics. Each law acts on the candidate and target alike.

**Equal spacing.** Divide $[a,4a/3]$ into $n$ equal cells and stochastically round each speed to its adjacent endpoints with conditional mean preserved. Let $A=hn^2$. The minimum microscopic entropy rate has order $\log(1+\min(A,1/h))$. As $A\to\infty$ it is

$$
S_{\rm grid}=\tfrac12\min(\log A,\log(1/h))+O(1).
$$

This removes the possible double logarithm in the earlier estimate. Section 4 gives bounds on the additive loss when $nh$ is fixed. For $r=2+\sqrt3$ and $k=2$, a limiting $nh$ above $0.035308$ suffices to recover the continuous cost to $o(1)$, while one below $0.00092076$ forces a positive loss. The exact transition between these ranges is open.

**Paired positions.** The construction in Section 3 places two speeds inside each cell, maintaining the cell mass and mean. A quadratic phase distributes the positions. With $m$ cells, $O(h^{-4/5})$ active speeds suffice to recover the continuous cost through the constant. At this order equal spacing retains 60% of the logarithmic term. The $m^{-5/2}$ order in the Fourier metric $d_2$ is sharp among discrete approximations. The next section studies entropy inference directly and reduces the required number of settings.

**A digital dial.** Section 19 distinguishes active settings from tick pitch. At the ratio and tolerance above, $m=\lceil h^{-4/5}\rceil$ and $T=\lceil1/(10h)\rceil$ dial cells suffice with at most $4m$ active positions. For at most $N$ active settings among $T+1$ uniform ticks, the best $d_2$ approximation error has order $\max(N^{-5/2},T^{-2})$ when $4\le N\le T+1$.

The [sampler](../checks/clock_nodes.py) needs no table. Indexing starts at zero. Decimal output approximates real speeds, whereas the tick option samples an integer index with exact arithmetic given uniform random bits. Its multiplier is $a(1+j/(3T))$ for returned index $j$. The physical dial must still be calibrated.

~~~text
python -B checks/clock_nodes.py 12 --index 1
python -B checks/clock_nodes.py 12 --ticks 1000
~~~

Sections 20–21 compare two ideal designs with the same $2\cdot10^{31}$ settings at $h=10^{-36}$, $r=2+\sqrt3$, $k=2$. The grid admits cost below $38.977$ and the paired rule requires more than $40.773$. The proof uses analytic enclosures without allocating either list. These extreme parameters test the mathematics. The [verifier](../checks/verify_clock_resolution.py) regenerates the [monochrome figure](../figures/clock_mesh.pdf) and checks the finite bounds with 140-digit intervals. See the [source](../paper/clock_resolution.tex) for the localized velocity bound, the Fourier estimate and the resolution theorems.

## How many active speeds are necessary?

[How many speeds does a random clock need?](../output/pdf/sparse_clock.pdf) asks for the entropy guarantee itself. Use the previous mean-one band $[a,4a/3]$, fixed $3<r<4$, balanced signs and per-reading error $k h^3$. All clocks act on both the model and their own target. The benchmark $S_\nu$ is the cost for density $4a/x^2$. The regime is $h\to0$ with unrestricted hidden size.

| Lag ratio | Number of speeds | Guarantee |
|---|---|---|
| $2+\sqrt3$, $0\le k\le11/4$ | Exactly four are needed | A fixed four-speed law can match $S_\nu$ to $o(1)$. Three speeds fail even with retuning. |
| Any fixed rational $r$ in $(3,4)$ | $\Theta(\log(1/h))$ | This order suffices for matching and is necessary even to stay bounded away from zero. |
| Any fixed real $r$ in $(3,4)$ | $O_r(\log(1/h))$ suffices | The general existence proof uses a stationary choice of partitions and residual lengths. |
| Any $r$ in this interval outside the algebraic integers | No fixed cap suffices | For every fixed cap the cost is uniformly $\Theta(h)$. |

A known law with a balanced partition and a repeated piece has the sharp moment formula even when the lengths in a partition differ. At $r=2+\sqrt3$ the minimum width (largest speed divided by smallest) allowing divergence among fixed laws on the band is $r/3$. The four-speed family attains it. The default half mixture strictly improves the continuous constant, by approximately $0.00011949$ at $k=2$. A different mixture in $(0.27408908,0.27408910)$ matches it there.

The explicit $7/2$ construction uses eight anchors and eleven weighted branches. At $h=10^{-36}$ and $k=2$, depth 265 uses 1,064 exact positions and forces cost above $35.408$. The equally spaced clock with the same number of positions admits cost below $2.544\cdot10^{-22}$. Section 23 of the paper proves the same strict separation with both clocks required to fit the very same two continuous-band readings exactly. Section 24 shows that the logarithmic construction for general ratios can also preserve the benchmark targets exactly. Positions refer to active multipliers per reading. A digital dial needs adequate pitch in addition. See Section 25 for a sufficient condition and the [partition diagram](../figures/sparse_clock.pdf) for both constructions.

~~~text
python -B checks/sparse_clock.py
python -B checks/sparse_clock.py --depth 265
python -B checks/sparse_clock.py --depth 265 --exact
python -B checks/sparse_clock.py --depth 32 --ticks 10000
~~~

The [generator](../checks/sparse_clock.py) previews decimal values. Exact branch output gives rational triples $(z,u,v)$ for speed $az$ and probability $u+v\log(4/3)$. With $T$ dial intervals the first column is an integer $j$ for speed $a(1+j/(3T))$. The [verifier](../checks/verify_sparse_clock.py) regenerates the plate, enumerates the short lists and checks the finite certificates. The [paper source](../paper/sparse_clock.tex) distinguishes exact bounds from floating-point diagnostics. The sharp count for a general irrational ratio and robustness to imperfect weights remain open.
