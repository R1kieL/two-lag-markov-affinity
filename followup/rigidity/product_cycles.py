"""Finite product construction in Sections 25-27 of rigidity.tex.

A standalone numerical test, with a count process for exchangeable rings.
Rows of Q are source states. Columns of U are centered observable functions.
The target matrix acts on a column of functions, so Q @ U tends to U @ G.T.
"""

from functools import lru_cache
from itertools import product
from math import comb, pi, tan

import numpy as np
from scipy.linalg import block_diag, eigh, expm, schur
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import gammaln, logsumexp


def close(x, y, tol=2e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def compositions(total, parts):
    """All nonnegative integer count vectors with this total."""
    if parts == 1:
        yield (total,)
        return
    for count in range(total + 1):
        for tail in compositions(total - count, parts - 1):
            yield (count,) + tail


@lru_cache(maxsize=10)
def geometry(n, N, planes):
    """Index the quotient graph. Each positive step identifies one ring."""
    if n < 3 or N < 1 or planes < 1:
        raise ValueError("Require n >= 3 and positive numbers of copies and planes")
    one = list(compositions(N, n))
    blocks = np.array(list(product(one, repeat=planes)), dtype=np.int64)
    count = blocks.reshape(len(blocks), planes * n)
    assert len(count) == comb(N + n - 1, n - 1) ** planes
    ids = {tuple(row): i for i, row in enumerate(count)}
    angles = 2 * pi * np.arange(n) / n
    units = np.kron(np.eye(planes), np.stack((np.cos(angles), np.sin(angles)), axis=1))
    log_nu = planes * (gammaln(N + 1) - N * np.log(n)) - gammaln(count + 1).sum(axis=1)
    close(logsumexp(log_nu), 0)
    # At each such edge u, remove one occupant at k and put it at k+1.
    u, k = np.nonzero(count)
    after = count[u].copy()
    following = n * (k // n) + (k + 1) % n
    after[np.arange(len(u)), k] -= 1
    after[np.arange(len(u)), following] += 1
    v = np.fromiter((ids[tuple(row)] for row in after), dtype=np.int64)
    return count, units, log_nu, u, v, k, following


def canonical(G):
    """Use orthogonal coordinates for the skew part normalized by dissipation."""
    if G.ndim != 2 or G.shape[0] == 0 or G.shape[0] != G.shape[1]:
        raise ValueError("Require a nonempty square matrix")
    if len(G) % 2:
        G = block_diag(G, -1.0)
    D = -(G + G.T) / 2
    A = (G - G.T) / 2
    values, vec = eigh(D)
    if values.min() <= 0:
        raise ValueError("Positive definite symmetric dissipation is needed")
    root = (vec * np.sqrt(values)) @ vec.T
    inverse = (vec / np.sqrt(values)) @ vec.T
    J = inverse @ A @ inverse
    # The real Schur form has 2x2 skew blocks and possibly scalar zeros.
    if len(G) == 2:
        T, O = J, np.eye(2)
    else:
        T, O = schur((J - J.T) / 2, output="real")
    pairs, singles, i = [], [], 0
    while i < len(T):
        if i + 1 < len(T) and abs(T[i + 1, i]) > 1e-13:
            pairs.extend([i, i + 1] if T[i + 1, i] > 0 else [i + 1, i])
            i += 2
        else:
            singles.append(i)
            i += 1
    O = O[:, pairs + singles]
    kappa = np.maximum(0, np.diag(O.T @ J @ O, -1)[::2])
    J0 = np.kron(np.diag(kappa), [[0., -1.], [1., 0.]])
    close(O @ J0 @ O.T, J)
    return D, values[0], root, O, kappa


def product_chain(G, n, N):
    """Realize a strictly dissipative real matrix as in Theorem 3.

    Return the row generator, stationary masses, observable columns, the
    symmetric and skew parts on the graph and a table of directed steps.
    The matrix dimension is padded internally if odd.
    """
    if n < 3 or N < 1:
        raise ValueError("Require n >= 3 and N >= 1")
    if np.iscomplexobj(G):
        raise ValueError("Only real matrices are supported")
    D, lam, root, O, kappa = canonical(np.array(G, float))
    ratio = kappa * tan(pi / n)
    if np.max(ratio) >= 1 - 1e-12:
        raise ValueError("Insufficient numerical margin for these block speeds")
    count, units, log_nu, x, y, k, following = geometry(n, N, len(kappa))
    xi = np.sqrt(2 / (lam * N)) * (units @ O.T)
    Z = count @ xi
    L = D - lam * np.eye(len(D))

    def log_g(z):
        return -0.5 * np.sum((z @ L) * z, axis=1)

    weight = log_g(Z)
    log_mu = log_nu + weight
    mu = np.exp(log_mu - logsumexp(log_mu))
    if np.min(mu) <= 0:
        raise FloatingPointError("Some state probabilities underflowed")
    alpha = lam / (2 * (1 - np.cos(2 * pi / n)))
    rest = Z[x] - xi[k]
    close(rest, Z[y] - xi[following])
    fw = alpha * count[x, k] * np.exp(log_g(rest) - weight[x])
    bw = alpha * count[y, following] * np.exp(log_g(rest) - weight[y])
    close(mu[x] * fw, mu[y] * bw)
    drive = ratio[k // n]
    src, dst = np.r_[x, y], np.r_[y, x]
    sym = coo_matrix((np.r_[fw, bw], (src, dst)), shape=(len(Z), len(Z))).tocsr()
    H = diags(np.asarray(sym.sum(axis=1)).ravel()) - sym
    B = coo_matrix((np.r_[fw * drive, -bw * drive], (src, dst)), shape=sym.shape).tocsr()
    Q = (B - H).tocsr()
    close(Q @ np.ones(len(mu)), 0)
    close(Q.T @ mu, 0)
    rotation = np.kron(np.diag(kappa), [[0., -1.], [1., 0.]])
    close(B @ Z, (H @ Z) @ (O @ rotation @ O.T).T)
    U = ((Z - mu @ Z) @ root)[:, :len(G)]
    return Q, mu, U, H, B, (x, y, k, drive)


def energy_operator(G):
    """Dimensionless sector constant for a matrix with a positive symmetric part of -G."""
    return float(np.max(canonical(np.array(G, float))[-1]))


def scalar_samples(Q, mu, U, f, times):
    v = U @ f
    close(mu @ v, 0)
    v /= np.sqrt(mu @ v ** 2)
    return np.array([(mu * v) @ expm_multiply(t * Q, v) for t in times])


def mixed_cycle():
    """Compare a labeled chain, its count projection and a mixed simple cycle."""
    for n, kappa in [(3, 0.4), (4, 0.7), (7, 1.15)]:
        D = np.diag([1., 1.6])
        G = -D + kappa * np.sqrt(1.6) * np.array([[0., -1.], [1., 0.]])
        Q, mu, U, _, _, _ = product_chain(G, n, 2)
        count = geometry(n, 2, 1)[0]
        labels = list(product(range(n), repeat=2))
        ids = {tuple(row): i for i, row in enumerate(count)}
        projection = np.eye(len(mu))[[ids[tuple(np.bincount(c, minlength=n))] for c in labels]]
        # Build independent rows without using any count transition.
        angle = 2 * pi * np.arange(n) / n
        vec = np.stack((np.cos(angle), np.sin(angle)), axis=1)
        Z = np.array([vec[a] + vec[b] for a, b in labels])
        tilt = np.exp(-0.3 * Z[:, 1] ** 2)
        prob = tilt / tilt.sum()
        P = np.zeros((len(labels), len(labels)))
        speed = kappa * tan(pi / n)
        for i, pair in enumerate(labels):
            for axis, sign in product(range(2), [-1, 1]):
                other = vec[pair[1 - axis]]
                changed = list(pair)
                changed[axis] = (changed[axis] + sign) % n
                j = labels.index(tuple(changed))
                P[i, j] = (1 + sign * speed) * np.exp(-0.3 * other[1] ** 2)
                P[i, j] /= 2 * (1 - np.cos(2 * pi / n)) * tilt[i]
        P -= np.diag(P.sum(axis=1))
        close(P @ projection, projection @ Q.toarray())
        close(prob @ projection, mu)
        close(prob @ P, 0)
        close(projection @ U, (Z - prob @ Z) @ np.sqrt(D))

        def affinity(cycle):
            assert len(set(cycle)) == len(cycle)
            path = [labels.index(c) for c in cycle]
            return sum(np.log(P[i, j] / P[j, i]) for i, j in zip(path, path[1:] + path[:1]))

        ring = affinity([(i, 0) for i in range(n)])
        mixed = affinity([p for i in range(n) for p in [(i, i), ((i + 1) % n, i)]])
        close(ring, 2 * n * np.arctanh(speed))
        close(mixed, 2 * ring)
        print(f"  {n} vertices per ring, charged {ring:.8f}, mixed {mixed:.8f}")


def convergence():
    """Exercise the drift approximation, including odd polygon sizes."""
    G = np.array([[-0.8, -0.33], [0.33, -1.6]])
    k = energy_operator(G)
    times = (0.25, 1., 2.)
    exact = np.array([expm(t * G)[0, 0] for t in times])
    for n, Ns in ((3, (2, 8, 32, 128)), (4, (1, 4, 12, 24)),
                  (5, (2, 6, 12)), (7, (1, 4, 8))):
        previous = None
        for N in Ns:
            Q, mu, U, H, B, edges = product_chain(G, n, N)
            err = np.linalg.norm(np.sqrt(mu[:, None]) * (Q @ U - U @ G.T))
            cov = np.linalg.norm((U.T * mu) @ U - np.eye(2))
            rho = scalar_samples(Q, mu, U, [1., 0.], times)
            diff = np.max(np.abs(rho - exact))
            # Example-specific regression checks, not general rate constants.
            assert err * np.sqrt(N) < 1.4 and cov * N < 0.7 and diff * N < 0.08
            if previous:
                assert err < previous[0] and cov < previous[1] and diff < previous[2]
            previous = err, cov, diff
            x, y, index, speed = edges
            flux = diags(mu) @ Q
            ratios = np.asarray(flux[x, y]).ravel() / np.asarray(flux[y, x]).ravel()
            close(np.log(ratios), 2 * np.arctanh(speed))
            if N == Ns[0]:
                # In this two-dimensional example the finite sector norm is exact.
                weight = np.sqrt(mu)
                A = Q.toarray() * weight[:, None] / weight[None, :]
                eig, vec = eigh(-(A + A.T) / 2)
                close(eig[0], 0)
                assert eig[1] > 1e-9
                inv = vec[:, 1:] / np.sqrt(eig[1:])
                close(np.linalg.norm(inv.T @ (A - A.T) @ inv / 2, ord=2), k)
        print(f"  n={n}  N={N}  states={len(mu)}  drift={err:.6g}  "
              f"covariance={cov:.6g}  sample error={diff:.6g}")


def match_lags():
    """Match three lags by a positive mixture. Retain a margin on every weight."""
    times = (0.35, 1., 2.)
    G = np.array([[-0.95, -0.23], [0.23, -1.05]])
    target = np.array([expm(t * G)[0, 0] for t in times])
    assert target[1] ** 2 > target[2] > 0
    m, n, N = 16, 3, 4
    data, costs = [], []
    for z in 1 + 0.22 * np.exp(2j * pi * (np.arange(m) + 0.25) / m):
        M = np.kron([[z.real, -z.imag], [z.imag, z.real]], G)
        costs.append(energy_operator(M))
        Q, mu, U, _, _, _ = product_chain(M, n, N)
        data.append(scalar_samples(Q, mu, U, [1., 0., 0., 0.], times))
    assert max(costs) < 0.51 < 1 / tan(pi / n)
    data = np.array(data)
    # Solve for the perturbation of equal weights by least squares.
    A = np.vstack((np.ones(m), data.T))
    rhs = np.r_[1., target]
    base = np.full(m, 1. / m)
    w = base + np.linalg.lstsq(A, rhs - A @ base, rcond=None)[0]
    assert np.min(w) > 0.01
    close(w @ data, target, 2e-13)
    close(w.sum(), 1., 2e-13)
    assert np.max(np.abs(base @ data - target)) > 1e-5
    print(f"  {len(times)} lags, {m} chains of {len(mu)} states, "
          f"minimum weight={w.min():.6g}, residual={np.max(np.abs(w @ data - target)):.3g}")


def edge_cases():
    for G in (np.diag([-1., -2., -1.]),
              np.array([[-1., 0., 0.], [0., -2., 0.1], [0., -0.1, -1.]])):
        Q, mu, U, _, _, _ = product_chain(G, 3, 2)
        assert U.shape == (len(mu), 3)
        close(mu @ U, np.zeros(3))
    try:
        product_chain(np.array([[-1., 1.], [-1., -1.]]), 3, 2)
    except ValueError as exc:
        assert "block speeds" in str(exc)
    else:
        raise AssertionError("A rotation above the triangle threshold was accepted")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the checks active")
    print("Coordinate rings and mixed simple cycles")
    mixed_cycle()
    print("Count process at increasing copy numbers")
    convergence()
    print("Finite interpolation")
    match_lags()
    edge_cases()
    print("Product tests passed")
