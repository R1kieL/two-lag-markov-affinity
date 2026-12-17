"""Adversarial checks for the fixed-data certificates and cycle-cap proof."""
from itertools import combinations, permutations
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from mpmath import iv
from sympy import Matrix, diag, eye, zeros

from verify_caps import CASES, fixed_pair
from verify_finite_gap import sector_of_log, verify_dual


def require_rejection(fn, *args):
    try:
        fn(*args)
    except (AssertionError, ValueError):
        return
    raise AssertionError(f"Negative control accepted by {fn.__name__}")


def positive(matrix):
    # All roots of det(t I + M) are real. Strictly positive coefficients
    # exclude a nonnegative root, including zero. This avoids using pivots.
    assert matrix.is_symmetric()
    assert all(c > 0 for c in (-matrix).charpoly().all_coeffs())


def dual(lag, k):
    path = Path(__file__).with_name("certificates")/f"lag_{lag}.json"
    raw = json.loads(path.read_text(encoding="ascii"))
    m, d = raw["steps"], 10**6
    n = 2*m
    rows = raw["V_lower"]
    V = Matrix(n, n, lambda i, j: rows[max(i, j)][min(i, j)])
    positive(V)
    # Restrict the Gram inequality to a rank-one column u of one parity.
    # The two shifted windows act by U and T. Conjugating odd rows by i
    # and odd columns by -i makes the skew term real.
    U, T = eye(n+1)[:n, :], eye(n+1)[1:, :]
    S = diag(*([1, -1]*m))
    contracted = k*(U.T*V*U-T.T*V*T) + d*(U.T*S*V*T-T.T*S*V*U)
    target = zeros(n+1)
    target[0, 0], target[0, m], target[0, n] = raw["A"], raw["B"], raw["scale"]
    slack = d*target-contracted
    for parity in (0, 1):
        sub = slack[parity::2, parity::2]
        positive(sub+sub.T)
    verify_dual(path, lag, k)
    with TemporaryDirectory() as folder:
        tmp = Path(folder)/path.name
        for field in ("V_lower", "B"):
            edited = json.loads(path.read_text(encoding="ascii"))
            if field == "V_lower":
                edited[field][0][0] *= -1
            else:
                edited[field] *= -1
            tmp.write_text(json.dumps(edited), encoding="ascii")
            require_rejection(verify_dual, tmp, lag, k)
    print(f"{lag}: three positive forms checked by characteristic polynomials, two mutations rejected.")


def adjacency(n, edges, mask):
    row = [0]*n
    for b, (i, j) in enumerate(edges):
        if (mask >> b) & 1:
            row[i] |= 1 << j
            row[j] |= 1 << i
    return row


def biconnected(row):
    if min(a.bit_count() for a in row) < 2:
        return False
    all_vertices = (1 << len(row))-1
    for v in range(len(row)):
        rest = all_vertices ^ (1 << v)
        seen = todo = rest & -rest
        while todo:
            bit = todo & -todo
            new = row[bit.bit_length()-1] & (rest ^ seen)
            todo = (todo ^ bit) | new
            seen |= new
        if seen != rest:
            return False
    return True


def cycle_pairs(n):
    edges = list(combinations(range(n), 2))
    bits = {edge: 1 << k for k, edge in enumerate(edges)}
    cycles = []
    for length in range(n, 2, -1):
        group = []
        for subset in combinations(range(n), length):
            for order in permutations(subset[1:]):
                if order[0] > order[-1]:
                    continue
                seq = (subset[0],)+order
                mask = sum(bits[tuple(sorted((x, y)))] for x, y in zip(seq, seq[1:]+seq[:1]))
                group.append((mask, seq, frozenset(seq)))
        cycles.append(group)
    graphs = pairs = 0
    for mask in range(1 << len(edges)):
        if not biconnected(adjacency(n, edges, mask)):
            continue
        graphs += 1
        for group in cycles:
            longest = [(c, s) for need, c, s in group if need & mask == need]
            if longest:
                break
        assert longest
        for (c, s), (b, t) in combinations(longest, 2):
            common = s & t
            pairs += 1
            assert len(common) >= 2
            if len(common) == 2:
                u, v = common
                for q in (c, b):
                    assert abs(q.index(u)-q.index(v))*2 == len(q)
    return graphs, pairs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    iv.dps = 95
    for case, k in zip(CASES, (303400, 451725), strict=True):
        lag, pair, lo, hi, price = case
        dual(lag, k)
        fixed_pair(*case, sector_of_log)
        require_rejection(fixed_pair, lag, pair, hi, lo, price, sector_of_log)
        require_rejection(fixed_pair, lag, pair, lo, hi, "1", sector_of_log)
    print("Two reversed face tests and two impossible prices rejected.")
    counts = [cycle_pairs(n) for n in range(3, 7)]
    print("Biconnected graphs and pairs of longest cycles through six vertices:", counts)
    # A cut vertex invalidates the intersection conclusion, even at a small cap.
    # Two pentagons glued at 0 have nine vertices and no longer cycle.
    polygons = [(0, 1, 2, 3, 4), (0, 5, 6, 7, 8)]
    edges = [(x, y) for c in polygons for x, y in zip(c, c[1:]+c[:1])]
    assert not biconnected(adjacency(9, edges, (1 << len(edges))-1))
    assert set(polygons[0]) & set(polygons[1]) == {0}
