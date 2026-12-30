#!/usr/bin/env python3
"""
Deterministic constructor for hypercube L(2,1)-labeling witnesses and infinite-family bounds.

Implements:
1. Kokkala & Ostergard's explicit 13-coloring of Q_8^2 reconstructed from the
   automorphism-group orbit seed C_1 and generators g_1, g_2 published in
   Kokkala & Ostergard (arXiv:1607.01605, p. 11; Math. Comp. 87:2551-2561, 2018;
   also printed explicitly in arXiv:1509.06913, Table 1).
2. Theorem 2 closed-form Hamming bipartite-odd map h_r: V(Q_{2^r - 1}) -> Z_M.
3. Theorem 1 Modular Parity Product f(x, y) = (2 * c(x) + h(y)) mod (2 * K)
   producing:
   - witnesses/witness_Q15_S25.txt (lambda(Q_15) <= 25, from Q_8^2 13-col x Q_7 mod 26)
   - witnesses/witness_Q16_S27.txt (lambda(Q_16) <= 27, from Q_9^2 14-col [Lauri 2016] x Q_7 mod 28)
   - witnesses/witness_Q15_S27.txt (superseded intermediate witness, Q_8^2 14-col x Q_7 mod 28)
4. Programmatic verification of the (2m+1)-doubled infinite-family bounds
   (Hahn, Kratochvil, Siran, & Sotteau 2002; Ostergard 2004 Theorem 1) against
   Whittlesey, Georges, & Mauro (1995) for j = 0..16 (k = 4..20).
"""
import argparse
from pathlib import Path
import sys


# Orbit seed C_1 (20 even-weight length-9 words) and two generators g_1, g_2
# from Kokkala & Ostergard, arXiv:1607.01605, p. 11 (Math. Comp. 87, 2018).
KO_SEED_C1 = frozenset(
    """
    000000011 100001101 100011010 100110100 000111001 101000110
    001010101 101101000 001101111 101110011 010010000 110010111
    010100101 110101011 010111110 111000001 011001100 011011011
    011100010 111111101
    """.split()
)

KO_GENERATORS = [
    (["23", "47", "68"], "100100101"),
    (["1857", "29", "46"], "000011011"),
]


def build_ko_q8_13coloring() -> list[int]:
    """Deterministically reconstruct Kokkala & Ostergard's 13-coloring of Q_8^2."""
    orbit = [KO_SEED_C1]
    for code in orbit:
        for cycles, translation in KO_GENERATORS:
            # Map destination index j-1 <- source index i-1 for each cycle (..., i, j, ...)
            source = list(range(9))
            for cyc in cycles:
                for src_ch, dst_ch in zip(cyc, cyc[1:] + cyc[:1]):
                    source[int(dst_ch) - 1] = int(src_ch) - 1
            transformed = frozenset(
                "".join(str(int(w[src_idx] != bit)) for src_idx, bit in zip(source, translation))
                for w in code
            )
            if transformed not in orbit:
                orbit.append(transformed)
            assert len(orbit) <= 12, f"Unexpected orbit size > 12: {len(orbit)}"
    assert len(orbit) == 12, f"Expected 12 orbit codes, got {len(orbit)}"

    # Puncturing the last (parity) coordinate of E_9 gives a partition of {0,1}^8
    # into 12 (8, 20, 3) codes (colors 1..12) and one (8, 16, 4) code (color 0).
    colors = [0] * 256
    for color_idx, code in enumerate(orbit, start=1):
        assert len(code) == 20
        for w in code:
            assert w.count("1") % 2 == 0
            v = int(w[:-1], 2)
            assert colors[v] == 0, f"Overlap at vertex {v}"
            colors[v] = color_idx
    assert colors.count(0) == 16
    return colors


def build_hamming_bipodd(r: int, M: int) -> list[int]:
    """Theorem 2 closed-form Hamming bipartite-odd map h: V(Q_{2^r - 1}) -> Z_M."""
    b = (1 << r) - 1
    assert M % 2 == 0 and M >= 3 * (1 << r), f"Need even M >= {3 * (1 << r)}, got {M}"
    V = 1 << b
    h = [0] * V
    for y in range(V):
        syn = 0
        wt = y.bit_count()
        for bit in range(b):
            if (y >> bit) & 1:
                syn ^= bit + 1
        base = 3 * syn
        # Select even member if wt is even, odd member if wt is odd
        h[y] = base + ((base ^ wt) & 1)
    return h


def modular_parity_product(c: list[int], h: list[int], M: int) -> list[int]:
    """Theorem 1 product: f(x, y) = (2 * c(x) + h(y)) mod M, x in low bits, y in high bits."""
    out = []
    for hy in h:
        for cx in c:
            out.append((2 * cx + hy) % M)
    return out


def read_q2_coloring(path: Path) -> tuple[int, int, list[int]]:
    tokens = path.read_text().split()
    assert tokens[0] == "Q2COLOR", f"Unexpected header in {path}: {tokens[0]}"
    a = int(tokens[1])
    K = int(tokens[2])
    vals = [int(t) for t in tokens[3:]]
    assert len(vals) == (1 << a), f"Expected {1 << a} entries in {path}, got {len(vals)}"
    return a, K, vals


def read_explicit_l21(path: Path) -> tuple[int, int, list[int]]:
    tokens = path.read_text().split()
    assert tokens[0] == "EXPLICIT", f"Unexpected header in {path}: {tokens[0]}"
    n = int(tokens[1])
    span = int(tokens[2])
    vals = [int(t) for t in tokens[3:]]
    assert len(vals) == (1 << n), f"Expected {1 << n} entries in {path}, got {len(vals)}"
    return n, span, vals


def write_witness(path: Path, header: str, values: list[int]) -> None:
    path.write_text(header + "\n" + " ".join(str(v) for v in values) + "\n")


def wgm_upper_bound(n: int) -> int:
    """Best upper bound on lambda(Q_n) from Whittlesey, Georges, & Mauro (1995) Theorem 3."""
    if n <= 0:
        raise ValueError("n must be positive")
    # Theorem 3: lambda(Q_{2^k - q}) <= 2^k + 2^{k - q + 1} - 2 for 1 <= q <= k + 1.
    # Monotonicity lambda(Q_n) <= lambda(Q_m) for n <= m gives the envelope:
    best = 2 * n
    k = 1
    while (1 << k) - (k + 1) <= max(n, 4):
        for q in range(1, k + 2):
            m = (1 << k) - q
            if m >= n:
                bound = (1 << k) + (1 << (k - q + 1)) - 2
                if bound < best:
                    best = bound
        k += 1
        if (1 << (k - 1)) - k > n + 2:
            break
    # Also check one further k for monotonicity from the next power-of-two block
    for extra in range(2):
        kk = k + extra
        for q in range(1, kk + 2):
            m = (1 << kk) - q
            if m >= n:
                bound = (1 << kk) + (1 << (kk - q + 1)) - 2
                if bound < best:
                    best = bound
    return best


def verify_infinite_family_table(max_j: int = 16) -> None:
    """Programmatically verify every derived infinite-family bound via (2m+1)-doubling."""
    m8, k8 = 8, 13
    m9, k9 = 9, 14
    print("Infinite-family verification (2m+1 doubling + Theorem 1 + Theorem 2):")
    for j in range(max_j + 1):
        r = j + 3
        b = (1 << r) - 1
        min_M = 3 * (1 << r)

        # Check closed-form recurrences
        assert m8 == 9 * (1 << j) - 1 and k8 == 13 * (1 << j)
        assert m9 == 10 * (1 << j) - 1 and k9 == 14 * (1 << j)
        assert 2 * k8 >= min_M, f"Modulus condition failed for Q_8 seed at j={j}"
        assert 2 * k9 >= min_M, f"Modulus condition failed for Q_9 seed at j={j}"

        n_a = m8 + b  # 17 * 2^j - 2
        s_a = 2 * k8 - 1  # 26 * 2^j - 1
        n_b = m9 + b  # 18 * 2^j - 2
        s_b = 2 * k9 - 1  # 28 * 2^j - 1

        assert n_a == 17 * (1 << j) - 2 and s_a == 26 * (1 << j) - 1
        assert n_b == 18 * (1 << j) - 2 and s_b == 28 * (1 << j) - 1

        # Verify strict improvement over WGM across [2^{j+4} - 1, n_a] and [n_a + 1, n_b]
        start_n = (1 << (j + 4)) - 1
        for n in range(start_n, n_a + 1):
            wgm = wgm_upper_bound(n)
            assert s_a < wgm, f"Expected strict improvement at n={n}: {s_a} vs WGM {wgm}"
        for n in range(n_a + 1, n_b + 1):
            wgm = wgm_upper_bound(n)
            assert s_b < wgm, f"Expected strict improvement at n={n}: {s_b} vs WGM {wgm}"

        if j <= 4:
            print(
                f"  j={j} (k={j+4}): n in [{start_n}, {n_a}] -> span <= {s_a} "
                f"(WGM at {start_n}: {wgm_upper_bound(start_n)}, at {n_a}: {wgm_upper_bound(n_a)}); "
                f"n in [{n_a+1}, {n_b}] -> span <= {s_b} "
                f"(WGM at {n_b}: {wgm_upper_bound(n_b)})"
            )

        # Apply (2m+1)-doubling step: chi(Q_{2m+1}^2) <= 2 chi(Q_m^2)
        m8, k8 = 2 * m8 + 1, 2 * k8
        m9, k9 = 2 * m9 + 1, 2 * k9
    print(f"[PASS] All infinite-family bounds verified for j=0..{max_j} (k=4..{max_j+4}).")


def main() -> int:
    parser = argparse.ArgumentParser(description="Construct and check hypercube L(2,1) witnesses.")
    parser.add_argument(
        "--witnesses-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "witnesses",
        help="Path to the witnesses directory.",
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="Write witness_Q8_sq_13col.txt and witness_Q15_S25.txt to --witnesses-dir.",
    )
    args = parser.parse_args()
    wdir: Path = args.witnesses_dir

    # 1. Reconstruct Kokkala & Ostergard 13-coloring of Q_8^2 and build Q_15 span-25 witness
    c8_13 = build_ko_q8_13coloring()
    h7_26 = build_hamming_bipodd(3, 26)
    f15_25 = modular_parity_product(c8_13, h7_26, 26)
    assert min(f15_25) == 0 and max(f15_25) == 25 and len(f15_25) == 32768

    ko_path = wdir / "witness_Q8_sq_13col.txt"
    q15_25_path = wdir / "witness_Q15_S25.txt"

    if args.write:
        write_witness(ko_path, "Q2COLOR 8 13", c8_13)
        write_witness(q15_25_path, "EXPLICIT 15 25", f15_25)
        print(f"[WRITE] {ko_path} (256 vertices, 13 colors)")
        print(f"[WRITE] {q15_25_path} (32768 vertices, span 25)")
    else:
        _, _, disk_ko = read_q2_coloring(ko_path)
        assert disk_ko == c8_13, "Mismatch between constructed and committed witness_Q8_sq_13col.txt"
        _, _, disk_q15_25 = read_explicit_l21(q15_25_path)
        assert disk_q15_25 == f15_25, "Mismatch between constructed and committed witness_Q15_S25.txt"
        print("[PASS] Deterministic reconstruction matches committed witness_Q8_sq_13col.txt and witness_Q15_S25.txt")

    # 2. Check exact product reproduction of Q_16 (span 27) and Q_15 (span 27, superseded)
    h7_28 = build_hamming_bipodd(3, 28)

    _, _, c9_14 = read_q2_coloring(wdir / "witness_Q9_sq_14col.txt")
    f16_27 = modular_parity_product(c9_14, h7_28, 28)
    _, _, disk_q16_27 = read_explicit_l21(wdir / "witness_Q16_S27.txt")
    assert disk_q16_27 == f16_27, "Mismatch between constructed and committed witness_Q16_S27.txt"
    print("[PASS] Deterministic Theorem 1 + Theorem 2 product matches committed witness_Q16_S27.txt")

    _, _, c8_14 = read_q2_coloring(wdir / "witness_Q8_sq_14col.txt")
    f15_27 = modular_parity_product(c8_14, h7_28, 28)
    _, _, disk_q15_27 = read_explicit_l21(wdir / "witness_Q15_S27.txt")
    assert disk_q15_27 == f15_27, "Mismatch between constructed and committed witness_Q15_S27.txt"
    print("[PASS] Deterministic Theorem 1 + Theorem 2 product matches committed witness_Q15_S27.txt (superseded)")

    # 3. Verify infinite-family recurrences and WGM bounds
    verify_infinite_family_table(16)
    return 0


if __name__ == "__main__":
    sys.exit(main())
