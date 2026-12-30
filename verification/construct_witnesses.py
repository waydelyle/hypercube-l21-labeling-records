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
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import ModuleType
from typing import Any


def _load_independent_verify() -> ModuleType:
    """Load sibling independent_verify.py for shared strict I/O, JSON, CSV, and witness guards."""
    mod_path = Path(__file__).resolve().parent / "independent_verify.py"
    spec = importlib.util.spec_from_file_location("_shared_independent_verify", mod_path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Unable to load shared validator module at {mod_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


iv = _load_independent_verify()
_require = iv._require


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
            _require(len(orbit) <= 12, f"Unexpected orbit size > 12: {len(orbit)}")
    _require(len(orbit) == 12, f"Expected 12 orbit codes, got {len(orbit)}")

    # Puncturing the last (parity) coordinate of E_9 gives a partition of {0,1}^8
    # into 12 (8, 20, 3) codes (colors 1..12) and one (8, 16, 4) code (color 0).
    colors = [0] * 256
    for color_idx, code in enumerate(orbit, start=1):
        _require(len(code) == 20, f"Expected 20 codewords in orbit code {color_idx}, got {len(code)}")
        for w in code:
            _require(w.count("1") % 2 == 0, f"Odd-weight codeword {w!r} in orbit code {color_idx}")
            v = int(w[:-1], 2)
            _require(colors[v] == 0, f"Overlap at vertex {v}")
            colors[v] = color_idx
    _require(colors.count(0) == 16, f"Expected 16 vertices in color 0, got {colors.count(0)}")
    return colors


def build_hamming_bipodd(r: int, M: int) -> list[int]:
    """Theorem 2 closed-form Hamming bipartite-odd map h: V(Q_{2^r - 1}) -> Z_M."""
    _require(type(r) is int and r >= 1, f"r must be a positive int, got {r!r}")
    b = (1 << r) - 1
    _require(
        type(M) is int and M % 2 == 0 and M >= 3 * (1 << r),
        f"Need even M >= {3 * (1 << r)}, got {M!r}",
    )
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
    _require(type(M) is int and M > 0 and M % 2 == 0, f"Modulus M must be positive even int, got {M!r}")
    _require(len(c) > 0 and len(h) > 0, "Factor maps must be non-empty")
    out: list[int] = []
    for hy in h:
        for cx in c:
            out.append((2 * cx + hy) % M)
    return out


def read_q2_coloring(path: Path) -> tuple[int, int, list[int]]:
    return iv.read_q2_coloring_strict(path)


def read_explicit_l21(path: Path) -> tuple[int, int, list[int]]:
    return iv.read_explicit_l21_strict(path)


def write_witness(path: Path, header: str, values: list[int]) -> None:
    for idx, v in enumerate(values):
        _require(type(v) is int and v >= 0, f"{path}: invalid witness entry[{idx}]={v!r}")
    iv.write_utf8_lf_text(path, header + "\n" + " ".join(str(v) for v in values) + "\n")


def wgm_upper_bound(n: int) -> int:
    """Best upper bound on lambda(Q_n) from Whittlesey, Georges, & Mauro (1995) Theorem 3."""
    _require(type(n) is int and n > 0, "n must be a positive int")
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


def verify_infinite_family_table(max_j: int = 16, *, verbose: bool = True) -> None:
    """Programmatically verify every derived infinite-family bound via (2m+1)-doubling."""
    _require(type(max_j) is int and max_j >= 0, f"max_j must be non-negative int, got {max_j!r}")
    m8, k8 = 8, 13
    m9, k9 = 9, 14
    if verbose:
        print("Infinite-family verification (2m+1 doubling + Theorem 1 + Theorem 2):")
    for j in range(max_j + 1):
        r = j + 3
        b = (1 << r) - 1
        min_M = 3 * (1 << r)

        # Check closed-form recurrences
        _require(
            m8 == 9 * (1 << j) - 1 and k8 == 13 * (1 << j),
            f"Recurrence mismatch for Q_8 seed at j={j}: ({m8}, {k8})",
        )
        _require(
            m9 == 10 * (1 << j) - 1 and k9 == 14 * (1 << j),
            f"Recurrence mismatch for Q_9 seed at j={j}: ({m9}, {k9})",
        )
        _require(2 * k8 >= min_M, f"Modulus condition failed for Q_8 seed at j={j}")
        _require(2 * k9 >= min_M, f"Modulus condition failed for Q_9 seed at j={j}")

        n_a = m8 + b  # 17 * 2^j - 2
        s_a = 2 * k8 - 1  # 26 * 2^j - 1
        n_b = m9 + b  # 18 * 2^j - 2
        s_b = 2 * k9 - 1  # 28 * 2^j - 1

        _require(
            n_a == 17 * (1 << j) - 2 and s_a == 26 * (1 << j) - 1,
            f"Closed-form mismatch for family A at j={j}: ({n_a}, {s_a})",
        )
        _require(
            n_b == 18 * (1 << j) - 2 and s_b == 28 * (1 << j) - 1,
            f"Closed-form mismatch for family B at j={j}: ({n_b}, {s_b})",
        )

        # Verify strict improvement over WGM across [2^{j+4} - 1, n_a] and [n_a + 1, n_b]
        start_n = (1 << (j + 4)) - 1
        for n in range(start_n, n_a + 1):
            wgm = wgm_upper_bound(n)
            _require(s_a < wgm, f"Expected strict improvement at n={n}: {s_a} vs WGM {wgm}")
        for n in range(n_a + 1, n_b + 1):
            wgm = wgm_upper_bound(n)
            _require(s_b < wgm, f"Expected strict improvement at n={n}: {s_b} vs WGM {wgm}")

        if verbose and j <= 4:
            print(
                f"  j={j} (k={j+4}): n in [{start_n}, {n_a}] -> span <= {s_a} "
                f"(WGM at {start_n}: {wgm_upper_bound(start_n)}, at {n_a}: {wgm_upper_bound(n_a)}); "
                f"n in [{n_a+1}, {n_b}] -> span <= {s_b} "
                f"(WGM at {n_b}: {wgm_upper_bound(n_b)})"
            )

        # Apply (2m+1)-doubling step: chi(Q_{2m+1}^2) <= 2 chi(Q_m^2)
        m8, k8 = 2 * m8 + 1, 2 * k8
        m9, k9 = 2 * m9 + 1, 2 * k9
    if verbose:
        print(f"[PASS] All infinite-family bounds verified for j=0..{max_j} (k=4..{max_j+4}).")


def run_construction_and_checks(
    repo_root: Path,
    wdir: Path,
    *,
    write: bool = False,
    verbose: bool = True,
) -> dict[str, Any]:
    """Reconstruct witnesses, validate all disk witnesses/metadata/CSVs, and check recurrences."""
    # 1. Reconstruct Kokkala & Ostergard 13-coloring of Q_8^2 and build Q_15 span-25 witness
    c8_13 = build_ko_q8_13coloring()
    q8_13_info = iv.verify_q2_colors(8, 13, c8_13, "reconstructed Q8^2 13-coloring")

    h7_26 = build_hamming_bipodd(3, 26)
    f15_25 = modular_parity_product(c8_13, h7_26, 26)
    _require(
        min(f15_25) == 0 and max(f15_25) == 25 and len(f15_25) == 32768,
        "Constructed Q_15 span-25 witness failed basic range/length check",
    )
    q15_25_info = iv.verify_l21_labels(15, 25, f15_25, "reconstructed Q15 S25")

    ko_path = wdir / "witness_Q8_sq_13col.txt"
    q15_25_path = wdir / "witness_Q15_S25.txt"

    if write:
        write_witness(ko_path, "Q2COLOR 8 13", c8_13)
        write_witness(q15_25_path, "EXPLICIT 15 25", f15_25)
        if verbose:
            print(f"[WRITE] {ko_path} (256 vertices, 13 colors)")
            print(f"[WRITE] {q15_25_path} (32768 vertices, span 25)")
    else:
        a_ko, K_ko, disk_ko = read_q2_coloring(ko_path)
        _require(a_ko == 8 and K_ko == 13, f"Bad header in {ko_path}: Q2COLOR {a_ko} {K_ko}")
        _require(disk_ko == c8_13, "Mismatch between constructed and committed witness_Q8_sq_13col.txt")

        n_15, s_15, disk_q15_25 = read_explicit_l21(q15_25_path)
        _require(n_15 == 15 and s_15 == 25, f"Bad header in {q15_25_path}: EXPLICIT {n_15} {s_15}")
        _require(
            disk_q15_25 == f15_25,
            "Mismatch between constructed and committed witness_Q15_S25.txt",
        )
        if verbose:
            print(
                "[PASS] Deterministic reconstruction matches committed "
                "witness_Q8_sq_13col.txt and witness_Q15_S25.txt"
            )

    # 2. Check exact product reproduction AND mathematical validity of Q_16 (span 27) and Q_15 (span 27)
    h7_28 = build_hamming_bipodd(3, 28)

    q9_path = wdir / "witness_Q9_sq_14col.txt"
    a9, k9, c9_14 = read_q2_coloring(q9_path)
    _require(a9 == 9 and k9 == 14, f"Bad header in {q9_path}: Q2COLOR {a9} {k9}")
    q9_14_info = iv.verify_q2_colors(9, 14, c9_14, str(q9_path))

    f16_27 = modular_parity_product(c9_14, h7_28, 28)
    q16_27_info = iv.verify_l21_labels(16, 27, f16_27, "constructed Q16 S27")
    q16_path = wdir / "witness_Q16_S27.txt"
    n16, s16, disk_q16_27 = read_explicit_l21(q16_path)
    _require(n16 == 16 and s16 == 27, f"Bad header in {q16_path}: EXPLICIT {n16} {s16}")
    _require(disk_q16_27 == f16_27, "Mismatch between constructed and committed witness_Q16_S27.txt")
    if verbose:
        print("[PASS] Deterministic Theorem 1 + Theorem 2 product matches committed witness_Q16_S27.txt")

    q8_14_path = wdir / "witness_Q8_sq_14col.txt"
    a8, k8, c8_14 = read_q2_coloring(q8_14_path)
    _require(a8 == 8 and k8 == 14, f"Bad header in {q8_14_path}: Q2COLOR {a8} {k8}")
    q8_14_info = iv.verify_q2_colors(8, 14, c8_14, str(q8_14_path))

    f15_27 = modular_parity_product(c8_14, h7_28, 28)
    q15_27_info = iv.verify_l21_labels(15, 27, f15_27, "constructed Q15 S27")
    q15_27_path = wdir / "witness_Q15_S27.txt"
    n15_sup, s15_sup, disk_q15_27 = read_explicit_l21(q15_27_path)
    _require(
        n15_sup == 15 and s15_sup == 27,
        f"Bad header in {q15_27_path}: EXPLICIT {n15_sup} {s15_sup}",
    )
    _require(disk_q15_27 == f15_27, "Mismatch between constructed and committed witness_Q15_S27.txt")
    if verbose:
        print(
            "[PASS] Deterministic Theorem 1 + Theorem 2 product matches committed "
            "witness_Q15_S27.txt (superseded)"
        )

    verified = {
        "Q15_S25": q15_25_info,
        "Q16_S27": q16_27_info,
        "Q15_S27": q15_27_info,
        "Q8_sq_13col": q8_13_info,
        "Q8_sq_14col": q8_14_info,
        "Q9_sq_14col": q9_14_info,
    }

    # 3. Validate release metadata and CSV tables using shared strict validators
    zenodo = iv.validate_zenodo_json(repo_root / ".zenodo.json")
    records = iv.validate_records_csv(repo_root / "data" / "records.csv", verified_witnesses=verified)
    ledger = iv.validate_dead_end_ledger_csv(
        repo_root / "data" / "dead_end_ledger.csv", verified_witnesses=verified
    )
    if verbose:
        print(
            f"[PASS] Shared strict metadata & CSV checks: .zenodo.json ({zenodo['version']}), "
            f"records.csv ({len(records)} rows), dead_end_ledger.csv ({len(ledger)} rows)"
        )

    # 4. Verify infinite-family recurrences and WGM bounds
    verify_infinite_family_table(16, verbose=verbose)
    return verified


def _expect_raises(label: str, fn: Any) -> None:
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"Selftest failed: {label} unexpectedly succeeded")


def run_selftest(repo_root: Path, wdir: Path) -> None:
    """Pre-validate shipped baseline cleanly, then run temp-copy write and mutation tests."""
    print("[SELFTEST] Pre-validating clean shipped baseline...")
    run_construction_and_checks(repo_root, wdir, write=False, verbose=True)

    with tempfile.TemporaryDirectory(prefix="l21_cw_selftest_") as tmp_str:
        tmp_repo = Path(tmp_str) / "repo"
        tmp_wdir = tmp_repo / "witnesses"
        tmp_data = tmp_repo / "data"
        tmp_wdir.mkdir(parents=True)
        tmp_data.mkdir(parents=True)

        shutil.copy2(repo_root / ".zenodo.json", tmp_repo / ".zenodo.json")
        shutil.copy2(repo_root / "data" / "records.csv", tmp_data / "records.csv")
        shutil.copy2(repo_root / "data" / "dead_end_ledger.csv", tmp_data / "dead_end_ledger.csv")
        for fname in (
            "witness_Q8_sq_13col.txt",
            "witness_Q8_sq_14col.txt",
            "witness_Q9_sq_14col.txt",
            "witness_Q15_S25.txt",
            "witness_Q15_S27.txt",
            "witness_Q16_S27.txt",
        ):
            shutil.copy2(wdir / fname, tmp_wdir / fname)

        # 1. Verify --write reproduces byte-identical committed witnesses
        orig_ko = (wdir / "witness_Q8_sq_13col.txt").read_bytes()
        orig_q15 = (wdir / "witness_Q15_S25.txt").read_bytes()
        run_construction_and_checks(tmp_repo, tmp_wdir, write=True, verbose=False)
        _require(
            (tmp_wdir / "witness_Q8_sq_13col.txt").read_bytes() == orig_ko,
            "Written witness_Q8_sq_13col.txt is not byte-identical to committed file",
        )
        _require(
            (tmp_wdir / "witness_Q15_S25.txt").read_bytes() == orig_q15,
            "Written witness_Q15_S25.txt is not byte-identical to committed file",
        )

        # 2. Corrupted Q8^2 13-col witness fails
        bad_ko = orig_ko.decode("utf-8").replace(" 1 ", " 2 ", 1)
        (tmp_wdir / "witness_Q8_sq_13col.txt").write_bytes(bad_ko.encode("utf-8"))
        _expect_raises(
            "Corrupted witness_Q8_sq_13col.txt",
            lambda: run_construction_and_checks(tmp_repo, tmp_wdir, write=False, verbose=False),
        )
        (tmp_wdir / "witness_Q8_sq_13col.txt").write_bytes(orig_ko)

        # 3. Synchronized corruption of Q9^2 14-col AND Q16 S27 fails mathematical check
        orig_q9 = (tmp_wdir / "witness_Q9_sq_14col.txt").read_bytes()
        orig_q16 = (tmp_wdir / "witness_Q16_S27.txt").read_bytes()
        _, _, c9_bad = read_q2_coloring(tmp_wdir / "witness_Q9_sq_14col.txt")
        c9_bad[1] = c9_bad[0]
        write_witness(tmp_wdir / "witness_Q9_sq_14col.txt", "Q2COLOR 9 14", c9_bad)
        f16_bad = modular_parity_product(c9_bad, build_hamming_bipodd(3, 28), 28)
        write_witness(tmp_wdir / "witness_Q16_S27.txt", "EXPLICIT 16 27", f16_bad)
        _expect_raises(
            "Synchronized invalid Q9^2 + Q16 witnesses",
            lambda: run_construction_and_checks(tmp_repo, tmp_wdir, write=False, verbose=False),
        )
        (tmp_wdir / "witness_Q9_sq_14col.txt").write_bytes(orig_q9)
        (tmp_wdir / "witness_Q16_S27.txt").write_bytes(orig_q16)

        # 4. Corrupted .zenodo.json fails
        orig_zenodo = (tmp_repo / ".zenodo.json").read_bytes()
        (tmp_repo / ".zenodo.json").write_bytes(
            orig_zenodo.decode("utf-8").replace('"v1.0.1"', '"v1.0.0"').encode("utf-8")
        )
        _expect_raises(
            "Corrupted .zenodo.json version",
            lambda: run_construction_and_checks(tmp_repo, tmp_wdir, write=False, verbose=False),
        )
        (tmp_repo / ".zenodo.json").write_bytes(orig_zenodo)

        # 5. Subprocess CLI check propagating -B and -O/-OO flags
        cmd = [
            sys.executable,
            *iv.python_flag_args(),
            str(Path(__file__).resolve()),
            "--repo-root",
            str(tmp_repo),
        ]
        ok = subprocess.run(cmd, capture_output=True, text=True, check=False)
        _require(ok.returncode == 0, f"Clean subprocess check failed: {ok.stderr}")

        (tmp_data / "records.csv").write_bytes(
            (tmp_data / "records.csv").read_bytes().replace(b"\n", b"\r\n")
        )
        bad_proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        _require(bad_proc.returncode != 0, "Subprocess unexpectedly succeeded on CRLF records.csv")

    print("[PASS] ALL CONSTRUCTOR SELFTESTS PASSED.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Construct and check hypercube L(2,1) witnesses.")
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=None,
        help="Path to repository root (defaults to parent of verification/).",
    )
    parser.add_argument(
        "--witnesses-dir",
        type=Path,
        default=None,
        help="Path to the witnesses directory (defaults to <repo-root>/witnesses).",
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="Write witness_Q8_sq_13col.txt and witness_Q15_S25.txt to --witnesses-dir.",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Pre-validate all shipped artifacts, then run temp-copy write and mutation tests.",
    )
    args = parser.parse_args(argv)
    repo_root, wdir = iv.resolve_repo_paths(Path(__file__), args.repo_root, args.witnesses_dir)

    if args.selftest:
        _require(not args.write, "--selftest cannot be combined with --write")
        run_selftest(repo_root, wdir)
        return 0

    run_construction_and_checks(repo_root, wdir, write=args.write, verbose=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
