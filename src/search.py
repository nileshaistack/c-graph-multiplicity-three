#!/usr/bin/env python3
"""Generate finite certificates for the C-graph multiplicity-three family.

All decisions use exact integer / Fraction arithmetic.  This is the generator;
the verifier (src/verify.py) is a separate program and does not import it.
"""

from __future__ import annotations

import csv
import json
from collections import deque
from fractions import Fraction as F
from pathlib import Path

# j is the even Pell exponent.  The CSV is kept to a readable prefix; the
# quotient/tridiagonal verifier is run further (up to MAX_J_CHECKED).
MAX_J_CSV = 20
MAX_J_CHECKED = 100


# ---------------------------------------------------------------------------
# family parameters
# ---------------------------------------------------------------------------
def family_parameters(j: int):
    """Return (U, M, t, [(branch, q, a6, theta, alpha), ...]) for even j.

    The two-step recurrence is (U,M) -> (2177U+8976M, 528U+2177M), which is
    the square of the one-step matrix; it enumerates exactly the even j.
    """
    if j < 0 or j % 2:
        raise ValueError("j must be a non-negative even integer")
    U, M = 32, 8
    for _ in range(j // 2):
        U, M = 2177 * U + 8976 * M, 528 * U + 2177 * M
    if (U + 19) % 17:
        raise ValueError(f"t is not integral at j={j}")
    t = (U + 19) // 17
    out = []
    for branch, q in (
        ("minus", (5 * t - 3 - M) // 2),
        ("plus", (5 * t - 3 + M) // 2),
    ):
        if (5 * t - 3 - M) % 2 or (5 * t - 3 + M) % 2:
            raise ValueError(f"q is not integral at j={j}")
        if q <= 0:
            raise ValueError(f"q is not positive at j={j}")
        if (q + 2 * t + 4) % 4:
            raise ValueError(f"a6 is not integral at j={j}")
        if (3 * q + 14 * t + 8) % 2:
            raise ValueError(f"theta is not integral at j={j}")
        a6 = (q + 2 * t + 4) // 4
        theta = (3 * q + 14 * t + 8) // 2
        alpha = (1, 1, t, q, t, t + 1, a6, t + 1)
        if any(x <= 0 for x in alpha):
            raise ValueError(f"non-positive block at j={j}")
        out.append((branch, q, a6, theta, alpha))
    return U, M, t, out


# ---------------------------------------------------------------------------
# C-graph quotient and tridiagonal data
# ---------------------------------------------------------------------------
def block_data(alpha):
    """Return Tr, Q, delta, f for an eight-block creation sequence."""
    m = 8
    delta = [1 if i % 2 == 0 else 2 for i in range(m)]
    f = [None] + [1 if i % 2 == 1 else 2 for i in range(1, m)]
    Tr = []
    for j in range(m):
        value = (alpha[j] - 1) * delta[j]
        for i in range(m):
            if i != j:
                value += alpha[i] * f[max(i, j)]
        Tr.append(value)
    Q = [[0] * m for _ in range(m)]
    for i in range(m):
        Q[i][i] = Tr[i] + (alpha[i] - 1) * delta[i]
        for j in range(m):
            if i != j:
                Q[i][j] = alpha[j] * f[max(i, j)]
    return Tr, Q, delta, f


def tridiagonal(alpha, Tr, theta):
    """Return T, d, h, c for the congruence T = B(Q-theta I) D^-1 B^T."""
    m = 8
    delta = [1 if i % 2 == 0 else 2 for i in range(m)]
    f = [None] + [1 if i % 2 == 1 else 2 for i in range(1, m)]
    c = [None] + [
        Tr[j] + (alpha[j] - 1) * delta[j] - alpha[j] * f[j] for j in range(1, m)
    ]
    h = [None] + [F(theta - c[j], alpha[j]) for j in range(1, m)]
    d = [None] * m
    d[0] = F(Tr[0] + (alpha[0] - 1) * delta[0] - theta, alpha[0]) - f[1] - h[1]
    for i in range(1, m - 1):
        d[i] = f[i] - f[i + 1] - h[i] - h[i + 1]
    d[m - 1] = f[m - 1] - h[m - 1]
    T = [[F(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        T[i][i] = d[i]
    for i in range(1, m):
        T[i - 1][i] = T[i][i - 1] = h[i]
    return T, d, h, c


def rank_fraction(matrix):
    A = [[F(x) for x in row] for row in matrix]
    rows = len(A)
    cols = len(A[0]) if rows else 0
    r = 0
    for col in range(cols):
        pivot = None
        for i in range(r, rows):
            if A[i][col] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        A[r], A[pivot] = A[pivot], A[r]
        pv = A[r][col]
        for j in range(col, cols):
            A[r][j] /= pv
        for i in range(rows):
            if i != r and A[i][col] != 0:
                factor = A[i][col]
                for j in range(col, cols):
                    A[i][j] -= factor * A[r][j]
        r += 1
        if r == rows:
            break
    return r


def nullity(matrix):
    return len(matrix) - rank_fraction(matrix)


def determinant(matrix):
    A = [[F(x) for x in row] for row in matrix]
    n = len(A)
    det = F(1)
    for i in range(n):
        pivot = None
        for r in range(i, n):
            if A[r][i] != 0:
                pivot = r
                break
        if pivot is None:
            return F(0)
        if pivot != i:
            A[i], A[pivot] = A[pivot], A[i]
            det = -det
        det *= A[i][i]
        pv = A[i][i]
        for r in range(i + 1, n):
            factor = A[r][i] / pv
            for c in range(i, n):
                A[r][c] -= factor * A[i][c]
    return det


def block_determinants(T):
    return [
        T[0][0],
        determinant([row[1:5] for row in T[1:5]]),
        determinant([row[5:8] for row in T[5:8]]),
    ]


def certificate_from_alpha(alpha, theta):
    """Exact quotient/tridiagonal certificate, independent of any graph builder."""
    Tr, Q, delta, f = block_data(alpha)
    T, d, h, c = tridiagonal(alpha, Tr, theta)
    tq = {
        Tr[i] - (1 if i % 2 == 0 else 2)
        for i in range(8)
        if alpha[i] >= 2
    }
    cuts = [i for i in range(1, 8) if h[i] == 0]
    dets = block_determinants(T)
    qn = nullity(
        [[Q[i][j] - (theta if i == j else 0) for j in range(8)] for i in range(8)]
    )
    tn = nullity(T)
    profile = []
    start = 0
    for cut in cuts + [8]:
        profile.append(cut - start)
        start = cut
    nabla = 1 + sum(1 for i in range(2, 8) if alpha[i] >= 2)
    return {
        "n": sum(alpha),
        "theta": theta,
        "Tr": Tr,
        "TQ": sorted(tq),
        "theta_in_TQ": theta in tq,
        "cuts": cuts,
        "profile": profile,
        "dets": [str(x) for x in dets],
        "nullity_Q": qn,
        "nullity_T": tn,
        "nabla": nabla,
        "h": [None] + [str(x) for x in h[1:]],
        "alpha": list(alpha),
    }


# ---------------------------------------------------------------------------
# literal graph, distances, D^Q, nullspace
# ---------------------------------------------------------------------------
def build_graph(alpha):
    """Literal recurrence C(alpha_1)=complement(K), C=complement(C union K)."""
    n = alpha[0]
    A = [[0] * n for _ in range(n)]
    for a in alpha[1:]:
        old = n
        new = old + a
        union = [[0] * new for _ in range(new)]
        for i in range(old):
            for j in range(old):
                union[i][j] = A[i][j]
        for i in range(old, new):
            for j in range(old, new):
                if i != j:
                    union[i][j] = 1
        A = [
            [0 if i == j else 1 - union[i][j] for j in range(new)]
            for i in range(new)
        ]
        n = new
    return A


def distance_matrix(A):
    n = len(A)
    D = [[0] * n for _ in range(n)]
    for source in range(n):
        dist = [-1] * n
        dist[source] = 0
        queue = deque([source])
        while queue:
            u = queue.popleft()
            for v in range(n):
                if A[u][v] and dist[v] < 0:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        D[source] = dist
    return D


def distance_signless(D):
    n = len(D)
    Tr = [sum(row) for row in D]
    return [[(Tr[i] if i == j else 0) + D[i][j] for j in range(n)] for i in range(n)]


def nullspace(matrix):
    """Exact rational nullspace basis (list of Fraction vectors)."""
    A = [[F(x) for x in row] for row in matrix]
    rows = len(A)
    cols = len(A[0])
    pivots = []
    r = 0
    for col in range(cols):
        pivot = None
        for i in range(r, rows):
            if A[i][col] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        A[r], A[pivot] = A[pivot], A[r]
        pv = A[r][col]
        for j in range(col, cols):
            A[r][j] /= pv
        for i in range(rows):
            if i != r and A[i][col] != 0:
                factor = A[i][col]
                for j in range(col, cols):
                    A[i][j] -= factor * A[r][j]
        pivots.append(col)
        r += 1
        if r == rows:
            break
    free = [c for c in range(cols) if c not in pivots]
    basis = []
    for free_col in free:
        v = [F(0)] * cols
        v[free_col] = F(1)
        for row_index, pivot_col in enumerate(pivots):
            v[pivot_col] = -A[row_index][free_col]
        basis.append(v)
    return basis


def literal_certificate(alpha, theta):
    A = build_graph(alpha)
    D = distance_matrix(A)
    Tr = [sum(row) for row in D]
    starts = []
    pos = 0
    for a in alpha:
        starts.append((pos, pos + a))
        pos += a
    block_tr = [Tr[l] for l, _ in starts]
    tq = {
        block_tr[i] - (1 if i % 2 == 0 else 2)
        for i in range(8)
        if alpha[i] >= 2
    }
    Dq = distance_signless(D)
    n = len(Dq)
    M = [[Dq[i][j] - (theta if i == j else 0) for j in range(n)] for i in range(n)]
    basis = nullspace(M)
    # Verify the null vectors entry by entry.
    for v in basis:
        assert all(sum(M[i][j] * v[j] for j in range(n)) == 0 for i in range(n))
    quotient = certificate_from_alpha(alpha, theta)
    return {
        "alpha": list(alpha),
        "n": n,
        "theta": theta,
        "transmissions": Tr,
        "block_transmissions": block_tr,
        "TQ": sorted(tq),
        "theta_in_TQ": theta in tq,
        "nullity_literal": len(basis),
        "nullity_quotient": quotient["nullity_Q"],
        "nullity_tridiagonal": quotient["nullity_T"],
        "cuts": quotient["cuts"],
        "profile": quotient["profile"],
        "block_determinants": quotient["dets"],
        "nabla": quotient["nabla"],
        "null_vectors": [[str(x) for x in v] for v in basis],
        "quotient_matches_literal": sorted(tq) == quotient["TQ"],
    }


# ---------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------
def family_row(j, branch, q, a6, theta, alpha, cert):
    return {
        "j": j,
        "branch": branch,
        "n": cert["n"],
        "t": alpha[2],
        "q": q,
        "a6": a6,
        "theta": theta,
        "alpha": ";".join(map(str, alpha)),
        "TQ": ";".join(map(str, cert["TQ"])),
        "theta_in_TQ": str(cert["theta_in_TQ"]).lower(),
        "cuts": ";".join(map(str, cert["cuts"])),
        "profile": ";".join(map(str, cert["profile"])),
        "det_first": cert["dets"][0],
        "det_internal": cert["dets"][1],
        "det_last": cert["dets"][2],
        "nullity_Q": cert["nullity_Q"],
        "nullity_T": cert["nullity_T"],
        "nabla": cert["nabla"],
    }


def main():
    root = Path(__file__).resolve().parents[1]
    data = root / "data"
    data.mkdir(exist_ok=True)

    rows = []
    largest = None
    for j in range(0, MAX_J_CHECKED + 1, 2):
        U, M, t, branches = family_parameters(j)
        assert U * U - 17 * M * M == -64
        for branch, q, a6, theta, alpha in branches:
            cert = certificate_from_alpha(alpha, theta)
            assert all(x > 0 for x in alpha)
            assert cert["n"] == sum(alpha)
            assert cert["theta_in_TQ"] is False
            assert cert["cuts"] == [1, 5]
            assert cert["profile"] == [1, 4, 3]
            assert cert["nullity_Q"] == 3
            assert cert["nullity_T"] == 3
            assert cert["dets"] == ["0", "0", "0"]
            assert cert["nabla"] == 7
            if j <= MAX_J_CSV:
                rows.append(family_row(j, branch, q, a6, theta, alpha, cert))
            if largest is None or cert["n"] > largest["n"]:
                largest = {
                    "j": j,
                    "branch": branch,
                    "n": cert["n"],
                    "theta": theta,
                    "alpha": list(alpha),
                }

    fields = [
        "j", "branch", "n", "t", "q", "a6", "theta", "alpha", "TQ",
        "theta_in_TQ", "cuts", "profile", "det_first", "det_internal",
        "det_last", "nullity_Q", "nullity_T", "nabla",
    ]
    with (data / "family.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    # The two requested literal examples.
    for name, j, branch in (
        ("seed", 0, "minus"),
        ("n31", 0, "plus"),
    ):
        _, _, _, branches = family_parameters(j)
        chosen = next(item for item in branches if item[0] == branch)
        _, q, a6, theta, alpha = chosen
        cert = literal_certificate(alpha, theta)
        with (data / f"{name}.json").open("w", encoding="utf-8") as fh:
            json.dump(cert, fh, indent=2, sort_keys=True)
            fh.write("\n")

    summary = {
        "schema": 1,
        "max_even_j_checked": MAX_J_CHECKED,
        "max_even_j_in_csv": MAX_J_CSV,
        "rows_in_csv": len(rows),
        "largest_quotient_instance": largest,
        "largest_literal_instance": {
            "j": 0,
            "branch": "plus",
            "n": 31,
            "theta": 40,
            "note": "j=0, both roots; j=2 has n=42021 and is not literal-rank feasible here",
        },
        "family_properties_checked": {
            "theta_not_in_TQ": True,
            "cuts": [1, 5],
            "profile": [1, 4, 3],
            "nullity_Q": 3,
            "nullity_T": 3,
            "block_determinants_zero": True,
            "nabla": 7,
        },
    }
    with (data / "summary.json").open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")

    print("family rows written:", len(rows))
    print("max even j checked:", MAX_J_CHECKED)
    print("largest quotient instance n:", largest["n"])
    print("largest literal instance n:", 31)
    print("wrote:", data / "family.csv", data / "summary.json",
          data / "seed.json", data / "n31.json")


if __name__ == "__main__":
    main()
