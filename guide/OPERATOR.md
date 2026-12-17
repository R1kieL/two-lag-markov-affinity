# What two nonzero autocorrelation lags say about cycle affinity

[Overview](../README.md) · [Continuous-time improvement](../output/pdf/finite_gap.pdf) · [Sharp cost of the gap](../output/pdf/sharp_gap.pdf)

The [two-lag classification](TWO_LAGS.md) gives the full feasible region, the exact region where the infimum of the maximum cycle affinity vanishes, and the contrasting result for entropy production. It also specifies what a known measurement range adds. The fixed-lag operator estimate proved below is one ingredient.

Let a real instantaneous observable of a stationary, finite, irreducible continuous-time Markov jump process be centered and scaled to unit variance. The microscopic states are even under physical time reversal. Write $P=e^{hQ}$ for its propagator at lag $h>0$ and use the stationary inner product. The available measurements are

$$
r=\langle f,Pf\rangle=\rho(h),\qquad s=\langle f,P^2f\rangle=\rho(2h).
$$

For ordinary detailed balance, $s=\|Pf\|^2\ge r^2$. This sign test appears explicitly in [Dobrynin and Stroujkova, Fig. 2(a) and Eq. (S8.13)](https://arxiv.org/pdf/2611.24898#page=24) for a binary sensor. Suppose the measurements violate this inequality. Define

$$
d=r^2-s,\qquad A=1-r^2,\qquad x=\frac{d}{A}.
$$

Here $|r|<1$ and $0<x<1$. For the measured signal $Y_t=f(X_t)$, the two residuals $Y_{-h}-rY_0$ and $Y_h-rY_0$ each have variance $A$ and their covariance is $-d$. Thus $x$ is the negative of the lag-two partial autocorrelation. The largest absolute affinity of a microscopic simple cycle satisfies

$$
\boxed{\mathcal F_{\max}\ \ge\ 4\pi\,\frac{\sqrt{x}}{1-x}.}
$$

The bound uses the full-state propagator through a proven inequality. The two correlations on its right-hand side can both be measured from the same scalar signal.

## What is sharp

For a real Hilbert-space contraction $T$, suppose a finite constant $K$ satisfies, for all real $u,v$,

$$
|\langle u,(T-T^*)v\rangle|
\le K\sqrt{H_T(u)H_T(v)},\qquad
H_T(u)=\|u\|^2-\|Tu\|^2. \tag{1}
$$

Among all such contractions and unit vectors with the specified $r=\langle f,Tf\rangle$ and $s=\langle f,T^2f\rangle<r^2$, the minimum possible $K$ is exactly $2\sqrt{x}/(1-x)$. The proof below includes an extremizer for each admissible pair. Sharpness here concerns the single-lag inequality (1).

For $T=P$, the propagation estimate in the finite-lag project gives (1) with the generator sector constant $K_0$. The microscopic cycle bound gives $K_0\le\mathcal F_{\max}/(2\pi)$. These two results transfer the operator lower bound to the Markov model. The operator estimate also has a complex Hilbert-space formulation for sectorial semigroups. [Finite-lag project, pp. 1–2](https://github.com/R1kieL/finite-lag-correlation-asymmetry/blob/v0.2/output/pdf/finite_lag.pdf) · [Ohga, Ito and Kolchinsky](https://arxiv.org/abs/2303.13116) · [Arlinskiĭ and Zagrebnov, Eq. (2.2) and Theorem 2.7](https://arxiv.org/abs/0810.3072)

For a fixed finite network with $0<\mathcal F_{\max}<\infty$, the conversion to affinity is strict. Indeed, every cycle factor $\cot(\pi/n_c)\tanh(|\mathcal F_c|/(2n_c))$ is strictly below $\mathcal F_{\max}/(2\pi)$. Additional Markov and cycle constraints can therefore improve the estimate. A separate [equality test](../followup/rigidity/README.md) treats the leading small-gap cost at unrestricted size. Its Theorem 3 distinguishes sector cost from maximum affinity over all simple cycles. [Microscopic cycle bound, Eq. (3)](https://arxiv.org/abs/2303.13116)

## Proof

Set $w=(T-T^*)f/2$, $a=\|w\|$, and $S=(T+T^*)/2$. Since the inner product is real, $w$ is orthogonal to $f$. Also

$$
s=\langle T^*f,Tf\rangle=\|Sf\|^2-a^2,\qquad
\|Sf\|^2\ge \langle f,Sf\rangle^2=r^2 .
$$

Thus $a^2\ge d>0$. Compress $T$ to the plane spanned by the orthonormal pair $f,w/a$. In this basis write

$$
M=\begin{pmatrix}r&b\\c&z\end{pmatrix},\qquad c-b=2a,\qquad G=I-M^\mathsf{T}M.
$$

Projection can only decrease $\|Tu\|$, so (1) holds for $M$ on this plane with the same $K$ and the defect form $u^\mathsf{T}Gu$. In dimension two, (1) implies

$$
(c-b)^2\le K^2\det G. \tag{2}
$$

Indeed, apply (1) to $e_1$ and $e_2-t e_1$. The skew numerator is independent of $t$, and the smallest squared denominator is $\det G$, attained at $t=G_{12}/G_{11}$. If $G_{11}=0$, (1) already forces $c=b$, which is excluded here.

The first row and column of the contraction $M$ give $b^2,c^2\le A$. Completion of a square gives

$$
\det G=\frac{(A-b^2)(A-c^2)}{A}
     -A\left(z+\frac{rbc}{A}\right)^2
\ \le\ \frac{(A-a^2)^2}{A}. \tag{3}
$$

The last step uses the arithmetic–geometric mean inequality and $(b^2+c^2)/2\ge(c-b)^2/4=a^2$. Equations (2) and (3) imply $2a\sqrt A\le K(A-a^2)$, so $a^2<A$ for finite $K$. Since $a^2/A\ge x$ and $2\sqrt{x}/(1-x)$ increases with $x$, the claimed bound follows.

### Equality for every admissible pair

Given $-1<r<1$ and $0<x<1$, take $f=e_1$, $a=\sqrt{(1-r^2)x}$ and

$$
T=\begin{pmatrix}r&-a\\a&rx\end{pmatrix}.
$$

This produces $s=r^2-a^2$. Its defect has $G_{11}=A(1-x)>0$ and $\det G=A(1-x)^2>0$, so $T$ is a strict contraction. In two dimensions $G^{-1/2}(T-T^\mathsf{T})G^{-1/2}$ has operator norm $2a/\sqrt{\det G}$. This is the least admissible $K$ in (1) and equals $2\sqrt{x}/(1-x)$.

The adjoint of this extremizer also attains the same $K$. Its skew part changes sign and $\det(I-TT^\mathsf{T})=\det(I-T^\mathsf{T}T)$. Thus imposing (1) for both $T$ and $T^*$ preserves sharpness.

The remaining cases also have a direct interpretation in the abstract contraction problem. When $r^2\le s\le1$, spectral weights on $\pm\sqrt s$ can realize the given mean $r$ with a self-adjoint contraction, so $K=0$ is achievable. The case $r=s=0$ uses $T=0$. For $|r|<1$ and $s=2r^2-1$, the determinant estimate rules out finite $K$. For $|r|=1$ the unit vector is an eigenvector of $T$ and $s=1$.

## Five-state ring and choice of lag

Use clockwise and counterclockwise rates $2$ and $1$ and the observable $\cos(2\pi j/5)$. Set $\theta=2\pi/5$, $\alpha=3(1-\cos\theta)$, and $\omega=\sin\theta$. The normalized autocorrelation is $e^{-\alpha h}\cos(\omega h)$ for $h\ge0$. The true absolute cycle affinity is $5\log 2\simeq3.465736$. [Five-state ring in the original manuscript, p. 3](https://github.com/R1kieL/finite-lag-correlation-asymmetry/blob/v0.2/output/pdf/finite_lag.pdf)

The one-sided defect bound gives $4\pi\sqrt{x}$. Applying the same estimate to both $P$ and $P^*$, a refinement suggested by Claude, gives $4\pi\sqrt{x/(1-x)}$. Its squared estimate before substitution is $4a^2\le K_0^2(1-s-2a^2)$, since $(\|Pf\|^2+\|P^*f\|^2)/2=s+2a^2$. The determinant inequality keeps the off-diagonal entries of the defect form. Each successive lower bound is larger than its predecessor by the same factor $1/\sqrt{1-x}$ for $x>0$.

| Lag | $r^2-s$ | Original | Adjoint average | Determinant |
| ---: | ---: | ---: | ---: | ---: |
| 0.100000 | 0.005957 | 1.650468 | 1.664890 | 1.679438 |
| 0.360000 | 0.025339 | 2.235698 | 2.271943 | 2.308776 |
| 0.358814 | 0.025303 | 2.235705 | 2.271951 | 2.308784 |
| 0.452279 | 0.026664 | 2.195762 | 2.230070 | 2.264914 |

All three bounds increase with $x$, so their maximizing lag is the same. On this ring,

$$
\frac{x}{1-x}=\frac{\sin^2(\omega h)}{e^{2\alpha h}-1}.
$$

Later lobes have a larger denominator at the same phase. In the first half-lobe the interior critical point solves $\omega(1-e^{-2\alpha h})=\alpha\tan(\omega h)$. The difference of the two sides starts at zero with positive derivative, is strictly concave, and tends to $-\infty$ at the right endpoint. In the second half-lobe the numerator decreases. Thus the unique global maximum is at $h=0.358813907962\ldots$.

For the [sharp continuous-time bound using only the gap](affinity.md), optimize a different quantity. The raw gap $d=e^{-2\alpha h}\sin^2(\omega h)$ attains its global maximum at $h=\arctan(\omega/\alpha)/\omega=0.452278994780\ldots$. For estimated correlations, the first-order variance of $\hat d$ is $4r^2\operatorname{Var}(\hat r)+\operatorname{Var}(\hat s)-4r\operatorname{Cov}(\hat r,\hat s)$. Detection power also depends on how the trajectory is sampled.

## Reproduce the checks

Run `python -B checks/verify.py` from the repository root with NumPy and SciPy. The calculation was checked with Python 3.12.5, NumPy 2.2.6 and SciPy 1.15.3. It verifies rational equality examples by exact arithmetic, compares the ring formulas with matrix exponentials, locates both lag optima and checks the single-lag and generator inequalities on heterogeneous Markov chains. The checks use a fixed random seed.
