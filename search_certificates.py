"""Optional search for integer Gram witnesses. Verification needs no SDP package."""

import argparse
import json
from math import cos, exp, pi, sin
from pathlib import Path

import cvxpy as cp
import numpy as np


def find_witness(m, k, r):
    """Maximize -A-r B subject to the two dual PSD constraints."""
    n = 2 * m
    a, b = cp.Variable(), cp.Variable()
    v = cp.Variable((n, n), symmetric=True)
    left, right = np.eye(n + 1)[:-1], np.eye(n + 1)[1:]
    indices = np.arange(n + 1)
    signed = cp.multiply(v, (-1.0)**indices[:-1, None])
    p = a * np.outer(left[0], left[0]) + b * np.outer(left[0], left[m]) + np.outer(left[0], right[-1])
    p = p - k * (left.T @ v @ left - right.T @ v @ right)
    p = p - left.T @ signed @ right + right.T @ signed @ left
    same_parity = (indices[:, None] - indices) % 2 == 0
    p = cp.multiply((p + p.T) / 2, same_parity.astype(float))
    problem = cp.Problem(cp.Maximize(-a - r * b), [v >> 0, p >> 0])
    problem.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_feas=1e-10,
                  tol_gap_rel=1e-10, max_iter=250)
    if v.value is None:
        raise RuntimeError(f"Dual search failed with status {problem.status}")
    return float(a.value), float(b.value), v.value


def round_witness(m, numerator, a, b, matrix):
    scale = 10**13
    k = numerator / 10**6
    # A declining diagonal adds a small positive multiple of the identity
    # to the slack after compensating for the first diagonal entry.
    eta = 1e-9
    corrected = matrix + np.diag(np.arange(2 * m, 0, -1) * eta)
    return {
        "steps": m, "scale": scale, "k_millionths": numerator,
        "A": round((a + (2 * m + 1) * k * eta) * scale),
        "B": round(b * scale),
        "V_lower": [np.rint(row[:i+1] * scale).astype(np.int64).tolist()
                    for i, row in enumerate(corrected)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New directory for trial witnesses")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    theta = 2 * pi / 5
    for lag, numerator in ((100, 303400), (359, 451725)):
        h = lag / 1000
        r = exp(-3 * h * (1 - cos(theta))) * cos(h * sin(theta))
        a, b, matrix = find_witness(40, numerator / 10**6, r)
        candidate = round_witness(40, numerator, a, b, matrix)
        with (args.out / f"lag_{lag}.json").open("w", encoding="ascii", newline="\n") as out:
            json.dump(candidate, out, indent=1)
            out.write("\n")
        print(f"Wrote candidate for {h}. Run verify_finite_gap.py on this directory.")
