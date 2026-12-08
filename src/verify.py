#!/usr/bin/env python3
"""Standalone verifier for the C-graph multiplicity-three certificates.

This program does not import the generator.  It reads the stored certificates,
rebuilds the graph from the paper's creation recurrence for the two literal
examples, rebuilds the quotient and tridiagonal matrices for every tested
family member, and checks exact nullities and block determinants.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from collections import deque
from fractions import Fraction as F
from pathlib import Path

MAX_J_CHECKED = 100
EXPECTED_CSV_ROWS = 2 * (20 // 2 + 1)  # j = 0,2,...,20, two branches
FIELDS = [
    "j", "branch", "n", "t", "q", "a6", "theta", "alpha", "TQ",
    "theta_in_TQ", "cuts", "profile", "det_first", "det_internal",
    "det_last", "nullity_Q", "nullity_T", "nabla",
]


class VerificationError(Exception):
    pass


def fail(message: str) -> None:
    raise VerificationError(message)


# ---------------------------------------------------------------------------
# independent family arithmetic
# ---------------------------------------------------------------------------
def family_parameters(j: int):
    if j < 0 or j % 2:
        fail(f"j={j} is not a non-negative even integer")
    U, M = 32, 8
    for _ in range(j // 2):
        U, M = 2177 * U + 8976 * M, 528 * U + 2177 * M
    if U * U - 17 * M * M != -64:
        fail(f"Pell norm failed at j={j}")
    if (U + 19) % 17:
        fail(f"t is not integral at j={j}")
    t = (U + 19) // 17
    out = []
    for branch, q in (
        ("minus", (5 * t - 3 - M) // 2),
        ("plus", (5 * t - 3 + M) // 2),
    ):
        if (5 * t - 3 - M) % 2 or (5 * t - 3 + M) % 2:
            fail(f"q is not integral at j={j}")
        if q <= 0:
            fail(f"q is not positive at j={j}")
        if (q + 2 * t + 4) % 4:
            fail(f"a6 is not integral at j={j}")
        if (3 * q + 14 * t + 8) % 2:
            fail(f"theta is not integral at j={j}")
        a6 = (q + 2 * t + 4) // 4
        theta = (3 * q + 14 * t + 8) // 2
        alpha = (1, 1, t, q, t, t + 1, a6, t + 1)
        if any(x <= 0 for x in alpha):
            fail(f"non-positive block at j={j}")
        out.append((branch, q, a6, theta, alpha))
    return U, M, t, out


def block_data(alpha):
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


def congruence_T(alpha, Q, theta):
    """T = B (Q - theta I) D^-1 B^T with B unit upper bidiagonal."""
    m = 8
    B = [[F(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        B[i][i] = F(1)
        if i + 1 < m:
            B[i][i + 1] = F(-1)
    M = [[F(Q[i][j] - (theta if i == j else 0)) for j in range(m)] for i in range(m)]
    Dinv = [[F(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        Dinv[i][i] = F(1, alpha[i])
    # B * M
    BM = [[sum(B[i][k] * M[k][j] for k in range(m)) for j in range(m)] for i in range(m)]
    # (BM) * Dinv
    BMD = [[BM[i][j] * Dinv[j][j] for j in range(m)] for i in range(m)]
    # (BMD) * B^T
    T = [[sum(BMD[i][k] * B[j][k] for k in range(m)) for j in range(m)] for i in range(m)]
    return T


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


def block_dets(T):
    return [
        T[0][0],
        determinant([row[1:5] for row in T[1:5]]),
        determinant([row[5:8] for row in T[5:8]]),
    ]


def check_profile(alpha, theta):
    Tr, Q, _, _ = block_data(alpha)
    T, d, h, c = tridiagonal(alpha, Tr, theta)
    C = congruence_T(alpha, Q, theta)
    if T != C:
        fail("tridiagonal formula does not equal the quotient congruence")
    tq = {Tr[i] - (1 if i % 2 == 0 else 2) for i in range(8) if alpha[i] >= 2}
    cuts = [i for i in range(1, 8) if h[i] == 0]
    dets = block_dets(T)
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
        "Tr": Tr, "Q": Q, "T": T, "TQ": sorted(tq),
        "theta_in_TQ": theta in tq, "cuts": cuts, "profile": profile,
        "dets": [str(x) for x in dets], "nullity_Q": qn, "nullity_T": tn,
        "nabla": nabla,
    }


# ---------------------------------------------------------------------------
# literal graph path
# ---------------------------------------------------------------------------
def build_graph(alpha):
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


def check_literal_file(path: Path, expected_name: str):
    data = json.loads(path.read_text(encoding="utf-8"))
    alpha = tuple(data["alpha"])
    theta = data["theta"]
    if len(alpha) != 8 or any(x <= 0 for x in alpha):
        fail(f"{expected_name}: bad creation sequence")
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
    for v in basis:
        if any(sum(M[i][j] * v[j] for j in range(n)) != 0 for i in range(n)):
            fail(f"{expected_name}: stored null vector is not in the kernel")
    qdata = check_profile(alpha, theta)
    checks = {
        "n": n == data["n"],
        "TQ": sorted(tq) == sorted(data["TQ"]),
        "theta_in_TQ": (theta in tq) == data["theta_in_TQ"],
        "nullity_literal": len(basis) == data["nullity_literal"] == 3,
        "nullity_quotient": qdata["nullity_Q"] == data["nullity_quotient"] == 3,
        "nullity_tridiagonal": qdata["nullity_T"] == data["nullity_tridiagonal"] == 3,
        "cuts": qdata["cuts"] == data["cuts"] == [1, 5],
        "profile": qdata["profile"] == data["profile"] == [1, 4, 3],
        "dets": qdata["dets"] == data["block_determinants"] == ["0", "0", "0"],
        "nabla": qdata["nabla"] == data["nabla"] == 7,
        "theta_not_in_TQ": theta not in tq,
        "transmissions": Tr == data["transmissions"],
        "block_transmissions": block_tr == data["block_transmissions"],
    }
    for key, ok in checks.items():
        if not ok:
            fail(f"{expected_name}: check {key} failed")
    if len(data["null_vectors"]) != 3:
        fail(f"{expected_name}: expected three recorded null vectors")
    recorded = [[F(x) for x in v] for v in data["null_vectors"]]
    for v in recorded:
        if any(sum(M[i][j] * v[j] for j in range(n)) != 0 for i in range(n)):
            fail(f"{expected_name}: a recorded null vector does not lie in the kernel")
    if rank_fraction(recorded) != 3:
        fail(f"{expected_name}: recorded null vectors are not independent")
    return {
        "name": expected_name,
        "n": n,
        "theta": theta,
        "TQ": sorted(tq),
        "nullity": len(basis),
        "nullity_Q": qdata["nullity_Q"],
        "nullity_T": qdata["nullity_T"],
    }


# ---------------------------------------------------------------------------
# main verification
# ---------------------------------------------------------------------------
def verify(root: Path):
    family_path = root / "data" / "family.csv"
    seed_path = root / "data" / "seed.json"
    n31_path = root / "data" / "n31.json"
    for path in (family_path, seed_path, n31_path):
        if not path.exists():
            fail(f"missing certificate: {path}")

    with family_path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames != FIELDS:
            fail(f"unexpected family.csv header: {reader.fieldnames!r}")
        rows = list(reader)
    if len(rows) != EXPECTED_CSV_ROWS:
        fail(f"family.csv has {len(rows)} rows, expected {EXPECTED_CSV_ROWS}")

    seen = set()
    for row in rows:
        try:
            j = int(row["j"])
            branch = row["branch"]
            n = int(row["n"])
            t = int(row["t"])
            q = int(row["q"])
            a6 = int(row["a6"])
            theta = int(row["theta"])
            alpha = tuple(int(x) for x in row["alpha"].split(";"))
            tq_csv = {int(x) for x in row["TQ"].split(";")}
            cuts_csv = [int(x) for x in row["cuts"].split(";")]
            profile_csv = [int(x) for x in row["profile"].split(";")]
        except ValueError as exc:
            fail(f"non-integer family row: {exc}")
        if (j, branch) in seen:
            fail(f"duplicate family row {(j, branch)}")
        seen.add((j, branch))
        U, M, t2, branches = family_parameters(j)
        chosen = next((x for x in branches if x[0] == branch), None)
        if chosen is None:
            fail(f"bad branch {branch!r} at j={j}")
        _, q2, a62, theta2, alpha2 = chosen
        if (t, q, a6, theta, alpha) != (t2, q2, a62, theta2, alpha2):
            fail(f"j={j}/{branch}: stored parameters do not match the recurrence")
        if n != sum(alpha):
            fail(f"j={j}/{branch}: n != sum(alpha)")
        cert = check_profile(alpha, theta)
        checks = {
            "TQ": sorted(tq_csv) == cert["TQ"],
            "theta_in_TQ": row["theta_in_TQ"] == str(cert["theta_in_TQ"]).lower(),
            "cuts": cuts_csv == cert["cuts"] == [1, 5],
            "profile": profile_csv == cert["profile"] == [1, 4, 3],
            "det_first": row["det_first"] == cert["dets"][0] == "0",
            "det_internal": row["det_internal"] == cert["dets"][1] == "0",
            "det_last": row["det_last"] == cert["dets"][2] == "0",
            "nullity_Q": int(row["nullity_Q"]) == cert["nullity_Q"] == 3,
            "nullity_T": int(row["nullity_T"]) == cert["nullity_T"] == 3,
            "nabla": int(row["nabla"]) == cert["nabla"] == 7,
            "theta_not_in_TQ": theta not in cert["TQ"],
        }
        for key, ok in checks.items():
            if not ok:
                fail(f"j={j}/{branch}: check {key} failed")

    # Further feasible recurrence terms: quotient + tridiagonal only.
    previous_n = -1
    previous_theta = -1
    largest = None
    tested = 0
    for j in range(0, MAX_J_CHECKED + 1, 2):
        U, M, t, branches = family_parameters(j)
        for branch, q, a6, theta, alpha in branches:
            cert = check_profile(alpha, theta)
            if cert["theta_in_TQ"]:
                fail(f"j={j}/{branch}: theta is local")
            if cert["cuts"] != [1, 5] or cert["profile"] != [1, 4, 3]:
                fail(f"j={j}/{branch}: profile is not (1,4,3)")
            if cert["dets"] != ["0", "0", "0"]:
                fail(f"j={j}/{branch}: a block determinant is nonzero")
            if cert["nullity_Q"] != 3 or cert["nullity_T"] != 3:
                fail(f"j={j}/{branch}: nullity is not three")
            if cert["nabla"] != 7:
                fail(f"j={j}/{branch}: nabla is not seven")
            n = sum(alpha)
            if n <= previous_n:
                fail(f"j={j}/{branch}: vertex counts are not strictly increasing")
            if theta <= previous_theta:
                fail(f"j={j}/{branch}: theta is not strictly increasing")
            previous_n = n
            previous_theta = theta
            tested += 1
            if largest is None or n > largest["n"]:
                largest = {"j": j, "branch": branch, "n": n, "theta": theta}

    seed = check_literal_file(seed_path, "seed")
    n31 = check_literal_file(n31_path, "n31")

    return {
        "family_csv_rows": len(rows),
        "family_cases_checked": tested,
        "largest_quotient": largest,
        "largest_literal": max(seed["n"], n31["n"]),
        "seed": seed,
        "n31": n31,
    }


def main(argv: list[str]) -> int:
    root = Path(argv[1]) if len(argv) > 1 else Path(__file__).resolve().parents[1]
    try:
        result = verify(root)
    except VerificationError as exc:
        print(f"FAIL: {exc}")
        return 1
    print("family.csv rows:", result["family_csv_rows"])
    print("family cases checked (j=0..100, both roots):",
          result["family_cases_checked"])
    print("largest literal instance: n =", result["largest_literal"])
    print("largest quotient/tridiagonal instance:",
          f"j={result['largest_quotient']['j']}",
          result["largest_quotient"]["branch"],
          "n =", result["largest_quotient"]["n"])
    for item in (result["seed"], result["n31"]):
        print(f"{item['name']}: n={item['n']} theta={item['theta']} "
              f"TQ={item['TQ']} nullity={item['nullity']}")
    print("all certificates: theta not in TQ, cuts (1,5), profile (1,4,3), "
          "three singular blocks, nullity 3")
    print("PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
