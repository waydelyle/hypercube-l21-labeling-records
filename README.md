# Improved $L(2, 1)$-Labeling Spans of Hypercubes: Explicit Witnesses for $\lambda(Q_{15}) \le 25$ and $\lambda(Q_{16}) \le 27$ and Infinite Families

This repository provides explicit, exhaustively verified $L(2, 1)$-labeling (radio 2-coloring) witnesses for hypercubes $Q_{15}$ and $Q_{16}$, together with complete proofs, deterministic constructors, independent C++20 and Python verifiers, hostile negative controls, and improved infinite-family upper bounds.

## Headline Results

Compared against the accessible published bounds of Whittlesey, Georges, and Mauro (1995) and Table 1 of Subercaseaux and Heule (LPAR 2023):

| Hypercube | Published UB (WGM 1995 / SH 2023) | New Upper Bound | Improvement | Witness / Construction | Verification |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **$Q_{15}$** | 30 | **25** | **-5** | `witnesses/witness_Q15_S25.txt` (Thm 1+2 + Kokkala & Ostergard 2015/2018 $Q_8^2$ 13-coloring) | Exhaustive $O(\|V\|^2)$ C++20 & Python (32,768 vertices; 245,760 $d=1$; 1,720,320 $d=2$; 0 violations) |
| **$Q_{16}$** | 31 | **27** | **-4** | `witnesses/witness_Q16_S27.txt` (Thm 1+2 + $Q_9^2$ 14-coloring [prior bound Lauri 2016]) | Exhaustive $O(\|V\|^2)$ C++20 & Python (65,536 vertices; 524,288 $d=1$; 3,932,160 $d=2$; 0 violations) |
| **$Q_{31}, Q_{32}$** | 62, 63 | **51** | **-11, -12** | Thm 1+2 + $(2m+1)$-doubling (Hahn et al. 2002; Ostergard 2004): $Q_{17}^2$ 26-col $\times$ $Q_{15}$ mod 52 | All $j=1$ components exhaustively verified ($Q_{17}^2$ 131,072 vertices + $Q_{15}$ mod 52) |
| **$Q_{33}, Q_{34}$** | 63, 63 | **55** | **-8, -8** | Thm 1+2 + $(2m+1)$-doubling (Hahn et al. 2002; Ostergard 2004): $Q_{19}^2$ 28-col $\times$ $Q_{15}$ mod 56 | All $j=1$ components exhaustively verified ($Q_{19}^2$ 524,288 vertices + $Q_{15}$ mod 56) |
| **$Q_{17 \cdot 2^j - 2}$** ($j \ge 0$) | $32 \cdot 2^j - 1$ (or $-2$ at $2^{j+4}-1$) | **$26 \cdot 2^j - 1$** | Strict for all $j \ge 0$ | Iterated $(2m+1)$-doubling from $\chi(Q_8^2) = 13$ (Kokkala & Ostergard 2018) + Thm 1 & 2 | Algebraic proof + programmatic check ($j = 0 \dots 16$) |
| **$Q_{18 \cdot 2^j - 2}$** ($j \ge 0$) | $32 \cdot 2^j - 1$ | **$28 \cdot 2^j - 1$** | Strict for all $j \ge 0$ | Iterated $(2m+1)$-doubling from $\chi(Q_9^2) \le 14$ (Lauri 2016) + Thm 1 & 2 | Algebraic proof + programmatic check ($j = 0 \dots 16$) |

*Notes:*
- All reported values for $n \ge 7$ are **upper bounds**, not claimed tight optima.
- An earlier intermediate $Q_{15}$ witness of span 27 (`witnesses/witness_Q15_S27.txt`, derived from a 14-coloring of $Q_8^2$ matching the prior bound of Hougardy 1991 and Royle 1993) is retained for completeness and explicitly marked as **superseded by `witnesses/witness_Q15_S25.txt`**.
- **Asymptotic context:** Whittlesey, Georges, and Mauro (1995) already proved $\liminf_{n \to \infty} \lambda(Q_n)/n = 1$. The improvements here tighten the upper envelope near $n = 2^k - 1$. Combining a generalized form of Theorem 2 with Ostergard's (2004) theorem $\chi(Q_n^2) \sim n$ points toward $\limsup_{n \to \infty} \lambda(Q_n)/n \le 6/5 < 2$ (addressing the open question noted by Subercaseaux and Heule, LPAR 2023), discussed as open follow-up work in `paper/MANUSCRIPT.md`.

![Updated lambda(Q_n) bounds landscape](figures/lambda_qn_bounds_landscape.png)

## Scope and Honest Literature Disclosure

All comparisons in this repository are made against live accessible published tables and open-access texts (principally Table 1 of Subercaseaux and Heule, LPAR 2023; the Whittlesey-Georges-Mauro 1995 formula reproduced in three independent secondary sources; Kokkala and Ostergard 2015/2018; Lauri 2016; Calamoneri's survey; and open preprint/code indexes). Paywalled full texts of Whittlesey, Georges, and Mauro (1995), Ostergard (2004), Hahn, Kratochvil, Siran, and Sotteau (2002), and Wu and Fu (*Discrete Math.* 350, DOI `10.1016/j.disc.2026.115469`), as well as the CAPTCHA-gated master's thesis of Rix (2008), were **not inspected in full** (see `data/sources.md`).

## Quick Reproduction and Verification

Run the full end-to-end verification suite (compiles the C++20 verifiers into an ephemeral temporary directory so zero binaries remain in the repository, exhaustively checks every explicit witness in $O(|V|^2)$ time, verifies all 16 hostile negative controls, verifies the $j = 1$ doubled square colorings and Theorem 2 maps, checks deterministic witness reconstruction, runs the zero-shared-code Python ball-checker, and checks `SHA256SUMS`):

```bash
bash verification/run_all_verifications.sh
```

Requirements: a C++20 compiler (`clang++` or `g++`), `python3` (standard library only for all construction and verification scripts), and `shasum`. To regenerate figures (`figures/generate_figures.py`), `matplotlib` and `numpy` are required.

## Repository Structure

```text
.
├── README.md                              # Overview, headline bounds, and quickstart
├── LICENSE                                # MIT License
├── .zenodo.json                           # Zenodo archive metadata (ORCID 0009-0002-3379-4540)
├── SHA256SUMS                             # SHA-256 checksums for all tracked files
├── paper/
│   └── MANUSCRIPT.md                      # Formal definitions, complete proofs (Thms 1-3), and references
├── data/
│   ├── records.csv                        # Bounds table for Q_1..Q_34 plus extended j=2,3 entries
│   ├── dead_end_ledger.csv                # Full search log including dead ends and reconstructed witnesses
│   └── sources.md                         # Bibliography, attribution, and paywall disclosure
├── witnesses/
│   ├── witness_Q15_S25.txt                # Headline explicit Q_15 witness (32,768 vertices, span 25)
│   ├── witness_Q16_S27.txt                # Headline explicit Q_16 witness (65,536 vertices, span 27)
│   ├── witness_Q15_S27.txt                # Intermediate Q_15 witness (span 27, SUPERSEDED by span 25)
│   ├── witness_Q8_sq_13col.txt            # Q_8^2 13-coloring (reconstructed from Kokkala & Ostergard 2015/2018)
│   ├── witness_Q8_sq_14col.txt            # Q_8^2 14-coloring (realizing Hougardy 1991 / Royle 1993 bound)
│   └── witness_Q9_sq_14col.txt            # Q_9^2 14-coloring (realizing Lauri 2016 bound)
├── verification/
│   ├── construct_witnesses.py             # Deterministic KO orbit + Thm 1 & 2 constructor & recurrence check
│   ├── verify_l21_exhaustive.cpp          # Standalone C++20 exhaustive O(|V|^2) verifier + 16 negative controls
│   ├── verify_doubled_squares.cpp         # Standalone C++20 verifier for Q_17^2, Q_18^2, Q_19^2 & Q_15 BIPODD
│   ├── independent_verify.py              # Independent zero-shared-code Python neighborhood-ball verifier
│   └── run_all_verifications.sh           # One-command build, verify, and manifest check script
└── figures/
    ├── generate_figures.py                # Reproducible matplotlib figure generator
    ├── lambda_qn_bounds_landscape.png     # Updated lambda(Q_n) bounds landscape (n = 5..34)
    └── parity_product_structure.png       # Label occupancy and edge-gap structure of Q_15 (S=25) & Q_16 (S=27)
```

## Citation

If you use these witnesses, verifiers, or bounds, please cite this repository together with the foundational prior works whose ingredients are combined here (Whittlesey, Georges, & Mauro 1995; Hahn, Kratochvil, Siran, & Sotteau 2002; Ostergard 2004; Kokkala & Ostergard 2015, 2018; Lauri 2016; Subercaseaux & Heule 2023).
