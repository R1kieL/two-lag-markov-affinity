# Earlier obstructions to equality in Markov networks

**Read the [unrestricted result](rigidity/README.md) first.** The [new paper](rigidity/output/pdf/rigidity.pdf) removes the assumptions on topology, fourth moments and spectral gaps. The question posed on page 22 of the earlier draft is answered in the new Theorems 1 and 2. The present files retain the earlier proof routes and their quantitative conclusions.

[Read the 22-page follow-up](ordered.pdf) · [TeX](ordered.tex) · [Checks](check_ordered.py) · [Original variational problem](../output/pdf/prefactor.pdf) · [Cite by title](CITATION.bib)

This first follow-up to the [December collection](../guide/README.md) has its own build. Its text records the state of the argument before the unrestricted proof.

## Read by question

| Question | Pages | Status in this draft |
|---|---:|---|
| Can increasingly long and irregular layers in series suffice? | 1–8 | Uniform strictness, including a tree bound depending on the number of leaves. |
| What can be said without restrictions on how cycles overlap? | 9–12 | A necessary dispersion of energy. Two overlapping cycles disprove one tempting geometric extension. |
| Do we need to know the graph if the readout has a bounded fourth moment and the symmetric dynamics have a uniform gap? | 13–18 | Strictness with both hypotheses. Section 18 transfers the result to the physical problem without assuming anything about the fourth moment of an auxiliary probe. |
| Can adding an invisible slow degree of freedom help? | 19 | A quantitative low-frequency coupling is necessary with bounded fourth moment. An independent slow factor contributes zero. |
| Can a fixed number of readout levels suffice? | 20–22 | An explicit penalty for any fixed number, even for arbitrarily rare levels. Every fixed limiting marginal with retained variance must be a mixture of centered arcsine laws. |

## Normalization

With a real instantaneous readout of mean zero and variance one, measure $r=\rho(h)$ and $d=r^2-\rho(2h)$. The chain is a stationary finite irreducible jump process with time-independent rates and time-reversal-even states. Keep $0<r<1$ fixed while $d$ decreases to zero. Set

$$
 a=-\log r,\qquad
 M(a)=\max_{x>0}\sqrt{ax}\int_0^1 e^{-(1-u)x-ua}\,du.
$$

The cost is the largest absolute simple-cycle affinity. The earlier paper gives a variational formula for the coefficient of $\sqrt d$ and the scalar lower bound $2\pi/M(a)$. At $a=1$ growing uniform rings attain that coefficient in the limit. This draft studied whether equality could persist at $a\ne1$. The subsequent proof excludes it.

In the equilibrium formulation, $\delta=1-\|\mathcal R f\|^2/M(a)^2$ measures the relative squared response deficit. The draft proves $\delta\ge c(a)/(1+L)^4$ for an index tree with at most $L$ leaves in each block. A linear stack uses $L=2$ even with arbitrarily many layers. All conductances must still satisfy the circulation and cycle budget assumptions. The links may be very strong and irregular.

For arbitrary overlaps, select the $m$ heaviest cycles **in each block** of any positive current decomposition. If $T_m$ is the remaining fraction of the two-coordinate Dirichlet energy, including zero-current edges, then $m^6\delta+m^2T_m\ge c_*(a)>0$ near saturation. Neither exponent is claimed optimal.

## Why slow modes matter

The two constraints in Section 13 are on the standardized fourth moment and the smallest positive decay rate of the symmetric part in lag units. The latter generally cannot be inferred from the two reported correlations. If the first constraint stays bounded, approaching the scalar value requires arbitrarily slow modes. Section 19 also requires a nonzero projected response for two specified sources constructed from the log-mean equilibrium network. The sources use regularized hidden coordinates.

For $a\ne1$ these former necessary conditions now describe an excluded limit. The result for a readout with at most $m$ levels also applies at $a=1$ and uses neither condition. Equation (24) increases the physical lower coefficient by a factor of at least

$$
 \left(1-c_a^{\rm lev}/(m+1)^4\right)^{-1/2}.
$$

Its constant is explicit but conservative. The stronger order $m^{-2}$ for an equilibrium eigenmode does not automatically transfer to a physically measured readout because the smoothing step may introduce more levels.

## Review priorities

* In Section 7, check the opposite choices of detours on two paths. Their endpoints must remain fixed. Section 12 exhibits shared vertices that defeat the conclusion if isolation is dropped.
* In Sections 14–15, take the limits at fixed cutoff before choosing the slowly increasing truncation on a subsequence. Small second moments alone would not justify the fourth-order estimates.
* In Sections 16–19, check the sign and factor of two in the potential correction. At the smaller two-sided perturbation in Section 19 the old deficit has to vanish faster than the perturbation. No exchange of a zero spectral cutoff with the network limit is used.
* In Sections 20–21, the test function may change with the readout values. The derivative bound is uniform over this class. Weak convergence alone would miss mass escaping to large amplitudes.

## Relation to other work

The equilibrium reduction and the short-time cycle estimate are cited in the paper. The latter is from [Ohga, Ito and Kolchinsky](https://arxiv.org/abs/2303.13116). Related work studies [eigenvalues and winding](https://arxiv.org/abs/2605.15884), [kinetic heterogeneity on Markov cycles](https://arxiv.org/abs/2608.22934) and [entropy costs for a bounded real readout using spectral or period information](https://hexagonmath.org/pdf/2612.01799v1). Here the inverse problem fixes two population autocorrelations, and its objective is maximum cycle affinity. This comparison is selective and does not establish priority.

## Reproduction

With Python 3.12 and the [parent dependencies](../requirements.txt) installed, run the following from the repository root. For an identical TeX timestamp use the environment variable `SOURCE_DATE_EPOCH=1797379200` for the Tectonic step.

~~~text
python -B followup/check_ordered.py
tectonic --outdir followup followup/ordered.tex
~~~

The rational checks cover the sign of the two-path interval and all simple cycles of seven small counterexample graphs. The remaining quadrature, graph-metric, matrix and spectral checks are numerical diagnostics. The stack examples use matched angular profiles across the layers. They do not optimize over all networks. The arguments in the draft supply the limiting claims. This unsigned draft was developed with OpenAI Codex and awaits independent review.
