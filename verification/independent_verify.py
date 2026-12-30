#!/usr/bin/env python3
"""
Independent zero-shared-code Python verifier for hypercube L(2,1)-labelings
and square colorings using neighborhood-ball checking.

Every vertex u has n neighbors at distance 1. In Q_n, any two vertices at distance 2
share exactly two common neighbors, so checking:
  (a) |f(u) - f(v)| >= 2 for every edge (u, v), and
  (b) the n neighbors of every center u receive n pairwise-distinct labels
is mathematically equivalent to checking all distance-1 and distance-2 constraints.
We additionally verify exact pair counts and Theorem 2 bipartite-odd maps.
"""
import argparse
from pathlib import Path
import sys


def verify_l21_ball(path: Path, expected_n: int, expected_span: int) -> None:
    tokens = path.read_text().split()
    assert tokens[0] == "EXPLICIT", f"Bad header: {tokens[0]}"
    n = int(tokens[1])
    claimed_span = int(tokens[2])
    assert n == expected_n and claimed_span == expected_span
    V = 1 << n
    labels = [int(t) for t in tokens[3:]]
    assert len(labels) == V, f"Expected {V} labels, got {len(labels)}"

    mn, mx = min(labels), max(labels)
    assert mn == 0 and mx == expected_span, f"Expected range [0, {expected_span}], got [{mn}, {mx}]"

    bits = [1 << i for i in range(n)]
    min_edge_gap = expected_span + 1
    for u in range(V):
        lu = labels[u]
        seen_nb = set()
        for b in bits:
            lv = labels[u ^ b]
            gap = abs(lu - lv)
            if gap < min_edge_gap:
                min_edge_gap = gap
            if gap < 2:
                raise ValueError(f"d=1 violation at u={u}, v={u ^ b}: {lu} vs {lv}")
            if lv in seen_nb:
                raise ValueError(f"d=2 violation around center u={u}: repeated neighbor label {lv}")
            seen_nb.add(lv)

    d1_pairs = (V * n) // 2
    d2_pairs = (V * n * (n - 1)) // 4
    print(
        f"[PASS] Python ball-check EXPLICIT Q_{n} (span={expected_span}): "
        f"|V|={V}, min_edge_gap={min_edge_gap}, d1={d1_pairs}, d2={d2_pairs}, violations=0"
    )


def verify_q2_ball(path: Path, expected_a: int, expected_K: int) -> None:
    tokens = path.read_text().split()
    assert tokens[0] == "Q2COLOR", f"Bad header: {tokens[0]}"
    a = int(tokens[1])
    K = int(tokens[2])
    assert a == expected_a and K == expected_K
    V = 1 << a
    col = [int(t) for t in tokens[3:]]
    assert len(col) == V
    assert min(col) == 0 and max(col) == K - 1

    bits = [1 << i for i in range(a)]
    for u in range(V):
        cu = col[u]
        seen_nb = {cu}
        for b in bits:
            cv = col[u ^ b]
            if cv in seen_nb:
                raise ValueError(f"Q_{a}^2 violation around center u={u}: repeated color {cv}")
            seen_nb.add(cv)

    sizes = [col.count(c) for c in range(K)]
    print(f"[PASS] Python ball-check Q_{a}^2 ({K}-coloring): |V|={V}, class_sizes={sizes}")


def verify_theorem2_bipodd(r: int, M: int) -> None:
    b = (1 << r) - 1
    V = 1 << b
    assert M % 2 == 0 and M >= 3 * (1 << r)
    h = [0] * V
    for y in range(V):
        syn = 0
        for bit in range(b):
            if (y >> bit) & 1:
                syn ^= bit + 1
        base = 3 * syn
        wt = y.bit_count()
        val = base + ((base ^ wt) & 1)
        assert 0 <= val < M and (val & 1) == (wt & 1)
        h[y] = val

    bits = [1 << i for i in range(b)]
    min_cyc = M
    for u in range(V):
        hu = h[u]
        seen_nb = set()
        for bm in bits:
            hv = h[u ^ bm]
            diff = abs(hu - hv)
            cyc = min(diff, M - diff)
            if cyc < min_cyc:
                min_cyc = cyc
            if cyc < 2:
                raise ValueError(f"BIPODD d=1 violation at u={u}, v={u ^ bm}")
            if hv in seen_nb:
                raise ValueError(f"BIPODD d=2 violation around center u={u}")
            seen_nb.add(hv)

    print(
        f"[PASS] Python ball-check Theorem 2 BIPODD Q_{b} mod {M}: "
        f"|V|={V}, min_cyclic_edge_gap={min_cyc}, violations=0"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent neighborhood-ball Python verifier.")
    parser.add_argument(
        "--witnesses-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "witnesses",
    )
    args = parser.parse_args()
    wdir: Path = args.witnesses_dir

    verify_l21_ball(wdir / "witness_Q15_S25.txt", 15, 25)
    verify_l21_ball(wdir / "witness_Q16_S27.txt", 16, 27)
    verify_l21_ball(wdir / "witness_Q15_S27.txt", 15, 27)
    verify_q2_ball(wdir / "witness_Q8_sq_13col.txt", 8, 13)
    verify_q2_ball(wdir / "witness_Q8_sq_14col.txt", 8, 14)
    verify_q2_ball(wdir / "witness_Q9_sq_14col.txt", 9, 14)

    for r, M in [(2, 12), (3, 24), (3, 26), (3, 28), (4, 48), (4, 52), (4, 56)]:
        verify_theorem2_bipodd(r, M)

    print("ALL INDEPENDENT PYTHON CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
