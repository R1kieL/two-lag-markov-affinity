# Finite resolution in detail

[Start](../README.md) · [Paper index](README.md) · [Review status](REVIEW.md) · [Reproduction](../checks/README.md)

Use the [six-part audit map](resolution.md) for theorem numbers and proof routes. This page retains the detailed formulas and worked examples.

Run the examples from the repository root.

Section and theorem numbers below refer to the [full paper](../output/pdf/resolution.pdf). Its section numbers match its printed pages.

## Full time coverage at finite resolution

[Paper](../output/pdf/resolution.pdf) · [Source](../paper/resolution.tex) · [Solver for six and seven states](../checks/resolution_fit.py) · [Symbolic checks of the sharp bounds](../checks/verify_precision.py) · [Five-state interval checks](../checks/square_certificate.py) · [Larger examples](../checks/resolution_certificate.py)

Let a deterministic balanced sign have autocorrelation within a simultaneous absolute tolerance $\varepsilon$ of $e^{-t}\cos(kt)$ at **every** positive time. The stationary irreducible jump process has even states. The generator, rates and sign assignment can vary, with no rate cutoff. Write $S_n$ for the infimum of microscopic entropy production per decay time over at most $n$ states, in units of $k_B$. Put $E=\log(1/\varepsilon)$, $\delta=1-k$ and $L=\log(1/\delta)$, using $L=\infty$ at $k=1$.

**All entries give the minimum up to a bounded additive error** in the joint limit $\delta,\varepsilon\to0$ with $\varepsilon>0$. The last row includes the infimum over arbitrary finite sizes. Fewer than four states are infeasible in this limit.

| State cap | Endpoint $k=1$ | Joint law | Sufficient lags |
|---|---|---|---|
| Four | $E$ | $\min(L,E)$ | $h,\ldots,4h$ |
| Five | $E/2$ | $\min(3L/4+(\log L)/2,\ L/2+E/6,\ E/2)$ | $h,\ldots,5h$ |
| Six | $E/4+3(\log E)/4$ | $\min(L/2,\ E/4+3(\log E)/4)$ | $h,\ldots,5h$ and $\tau$ |
| Seven or more | $E/6$ | $\min(L/2,\ E/6)$ | $\tau,2\tau$ |

Use fixed $0<h\le10^{-4}$ and moving $\tau=\varepsilon^{1/3}$, with the same tolerance at all indicated lags. These schedules suffice for the corresponding full-curve estimates. At six states even a whole fixed grid can have bounded cost, as described in [the fixed-grid paper](../paper/grid.tex).

**At six states the coefficient of the double logarithm is $3/4$.** The proof first localizes the five states left after a fast state is removed. It assigns each passage to a matching sign and transports the two factors of the small spectral residue separately. Sections 33–36 show that a rare exit restricts a product of three reverse fluxes. Seven states are necessary and sufficient for the unrestricted leading coefficient at the endpoint.

**At five states both errors matter.** The middle branch wins when $2E/3-2\log L<L<2E/3$. For instance $\delta=(E\varepsilon)^{2/3}$ saves $(\log E)/3+O(1)$ over the smaller of the other two expressions. The narrow interval disappears from a comparison of fixed powers $\delta=\varepsilon^p$. Sections 37–39 give the lower bound and Sections 40–42 construct the fits.

The interval programs enclose eight examples on page 21, eight on page 43 and four on page 48. They certify feasibility and cost at the displayed tolerances. The bounds on the infima as the parameters tend to zero follow from the analytic proofs.

~~~text
python -B checks/resolution_fit.py --states 6 --power 12 --rates
python -B checks/resolution_fit.py --states 7 --power 12 --rates
python -B checks/verify_resolution.py
python -B checks/resolution_certificate.py
python -B checks/verify_precision.py
python -B checks/square_certificate.py
python -B checks/verify_window.py
python -B checks/cancellation_certificate.py
python -B checks/verify_design.py
python -B checks/verify_anchor.py
python -B checks/verify_horizon.py
python -B checks/verify_contact.py
python -B checks/verify_four.py
python -B checks/verify_transition.py
python -B checks/verify_displacement.py
~~~

### How many readings recover the six-state cost?

Use the first $j$ multiples of a fixed $0<h\le10^{-4}$ and one extra lag $w=w(\varepsilon)$. At $k=1$ the ranges below are necessary and sufficient to recover the full-axis entropy cost to bounded additive error. The two inequalities in each row allow **fixed multiplicative constants** for the timing of the moving reading.

| Total readings | Fixed lags | Earliest useful scale | Latest useful scale | Proof |
|---|---|---|---|---|
| Six | $h,\ldots,5h$ | $\varepsilon^{1/3}$ | $(\varepsilon E)^{1/4}$ | Theorem 4, Sections 58–66 |
| Seven | $h,\ldots,6h$ | $\sqrt{\varepsilon}\,E^{3/2}$ | $(\varepsilon E)^{1/4}$ | Theorem 3, Sections 44–58 |

At $w=\varepsilon^{2/5}$ the seventh reading adds $E/40+O(1)$ to the inferred minimum. With seven readings $w=\varepsilon^{1/4}$ works, while $w=\sqrt\varepsilon$ loses $(3/4)\log E+O(1)$ even though it recovers the leading coefficient.

Write $V_j$ for the six-state infimum using those $j+1$ observations. Let $B_E=E/4+3(\log E)/4$ and $D=\min(E/3,\frac12\log(w/\varepsilon))$. For fixed $0<\eta<1$, $w\le\varepsilon^\eta$, and $\delta,\varepsilon\to0$, the joint costs are

- $V_5=\min(L/2,3(D+\log D)/4,\log(E/w))+O(1)$ when $\varepsilon/w\to0$.
- $V_6=\min(L/2,B_E,\log(E/w),\frac12\log(w/\varepsilon))+O(1)$ when $w\ge\varepsilon E^2$.

**The minimum is six, even with free timing.** At $k=1$ let every observation be chosen afresh at each tolerance in any fixed interval $(0,b]$, $0<b<\pi$. Five readings force at most $E/4+(\log E)/2+O_b(1)$. This leaves a loss of at least $(\log E)/4-O_b(1)$ relative to the full axis. Five fixed short lags and one moving reading at $\varepsilon^{1/3}$ attain the full cost. See Theorem 6 and Sections 67–73. The count concerns positive lags, with normalization at zero supplied for free.

### What is the best use of a limited number of readings?

At $k=1$ fix a horizon $0<b<\pi$ in decay times. Choose up to the stated number of positive lags in $(0,b]$, freely at each tolerance. For each choice, minimize the microscopic entropy rate over all allowed models on at most six states. The table gives the supremum of these minima up to $O_b(1)$ as $\varepsilon\downarrow0$. Here $E=\log(1/\varepsilon)$ and all errors concern simultaneous population values.

| Positive readings | $0<b<b_\dagger$ | $b_\dagger\le b<b_*$ | $b_*\le b<\pi$ |
|---|---|---|---|
| One | bounded | bounded | bounded |
| Two or three | $E/6$ | $E/6$ | $E/6$ |
| Four | $E/6$ | $E/6$ | $5E/21+(\log E)/7$ |
| Five | $E/6$ | $E/4$ | $E/4+(\log E)/2$ |
| Six or more | $E/4+3(\log E)/4$ | $E/4+3(\log E)/4$ | $E/4+3(\log E)/4$ |

**Both thresholds belong to the higher range.** A five-state reference family has a three-stage visit on one sign and a two-stage visit on the other. Varying the pair parameter allows the correlation to meet both the value and slope of the target at $0.4787224676324<b_\dagger<0.4787224676325$. When the third derivative at the origin is fixed instead, the first positive meeting occurs at $0.930474576040<b_*<0.930474576041$. These are enclosures. The definitions in Theorems 9–10 specify the exact thresholds. The proof at the endpoints accounts for the extra entropy needed to approach the three-stage reference. The moving-horizon results below quantify the loss when the observation window ends just before a threshold.

| Reading budget and horizon | One attaining schedule | Proof in the full paper |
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

Omitting the logarithmic factor in $h_*$ loses $(\log E)/7+O(1)$. At the two critical horizons, optimal five-reading schedules must have two late times approaching $b_\dagger$ and one late time approaching $b_*$, respectively. See Sections 143–144.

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

See Theorems 12–16 and the table on page 182. The optimal costs above cover arbitrary schedules. Sections 176–181 treat the finer change in a particular grid family, including the limiting ratio $\lambda/c=\kappa_*\simeq0.889251$. Sections 183–201 complete the displacement law for this family and extend it to uneven early spacings. The [moving-horizon checks](../checks/verify_transition.py) verify the contact derivatives by intervals, the scale and signed-direction identities by exact algebra, and six physical fits as separate numerical diagnostics.

### How much can moving one reading change the guarantee?

For five times $u_1,u_2,u_3,c,d$ in the longer critical window, Theorem 17 determines the full dependence on the offset. Assume $E^{-2}\lesssim c\to0$, $h=(\varepsilon/c)^{1/4}$, $d=b_*-\lambda$ with $0\le\lambda=O(c)$, and $u_1,u_2-u_1,u_3-u_2$ all comparable to $h$. The exact serial reference from Section 176 defines $d_0(c)$. Do not replace it by a fixed-order Taylor approximation at this precision.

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

**Six rational models.** The [verifier](../checks/verify_displacement.py) checks [integer masses and stationary flows](../checks/certificates/offsets.json) exactly, encloses the required roots and checks all thirty scheduled correlations by interval matrix exponentiation at tolerance $10^{-84}$. The fourth example uses unequal spacings. The last two models use exactly the same clustered schedule and have entropy rates 52.694400 and 38.245009. The verifier also certifies that the two autocorrelations differ by more than 0.00018910 at time 0.4, within the horizon. These are feasible costs. The exact finite-error infimum is unknown. The [optional generator](../checks/offset_models.py) can reconstruct the data with `python -B checks/offset_models.py --out fresh-offsets.json` using an unused file name. Verification is independent of this search. Sections 201 and 211 report the certified costs to six decimals.

[Design checks](../checks/verify_design.py) and the [original late-reading certificate](../checks/verify_anchor.py) cover the earlier constructions and the schedule at $3/2$. The [horizon certificate](../checks/verify_horizon.py) checks the sharper polynomial comparison and the first zero at $b_*$. The [contact certificate](../checks/verify_contact.py) checks the value-and-slope criterion at $b_\dagger$ and the converse family. The [four-reading checks](../checks/verify_four.py) verify the single-lag comparisons, the adjustable generator and its cost exponents. They also solve two fits numerically and check the physical matrix exponentials. These examples are diagnostics. See the [LaTeX manuscript](../paper/resolution.tex) and [monochrome guide](../paper/reader.tex).

The [two-mode interval certificate](../checks/cancellation_certificate.py) checks four six-state fits with two opposite fast coefficients. Each example meets all the scheduled tolerances while a reading between the early lag and the grid can miss the target by orders of magnitude. The [window checks](../checks/verify_window.py) verify the linear systems and the constants for the five fixed lags. They also solve the five fixed readings numerically using eigendecomposition and independently evaluate the chain by matrix exponentiation.
