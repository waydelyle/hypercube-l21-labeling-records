# Improved $L(2, 1)$-Labeling Spans of Hypercubes: Explicit Witnesses for $\lambda(Q_{15}) \le 25$ and $\lambda(Q_{16}) \le 27$ and Infinite Families

**Author:** Wayde Lyle (ORCID: `0009-0002-3379-4540`, Independent, Isle of Man)

---

## Abstract

We establish explicit, exhaustively verified upper bounds on the $L(2, 1)$-labeling number (equivalently, radio 2-coloring span) $\lambda(Q_n)$ of hypercubes, improving the accessible published bounds of Whittlesey, Georges, and Mauro (1995) as cataloged in Table 1 of Subercaseaux and Heule (LPAR 2023):

1. **$\lambda(Q_{15}) \le 25$** (improving the published upper bound $30$ by $5$), certified by an explicit $32{,}768$-vertex labeling in `witnesses/witness_Q15_S25.txt` constructed via our Modular Parity Product Theorem (Theorem 1), our closed-form Hamming bipartite-odd bound (Theorem 2), and the explicit 13-coloring of $Q_8^2$ published by Kokkala and Ostergard (`arXiv:1509.06913`, Table 1; *Math. Comp.* 87, 2018).
2. **$\lambda(Q_{16}) \le 27$** (improving the published upper bound $31$ by $4$), certified by an explicit $65{,}536$-vertex labeling in `witnesses/witness_Q16_S27.txt` constructed from a 14-coloring of $Q_9^2$ (first established by Lauri, `arXiv:1605.07613`, 2016) paired with Theorem 2 on $Q_7$.
3. **Improved infinite families for all $j \ge 0$:** Combining Theorems 1 and 2 with the $(2m+1)$-doubling inequality $\chi(Q_{2m+1}^2) \le 2 \chi(Q_m^2)$ (building on the doubling framework of Hahn, Kratochvil, Siran, and Sotteau, *Discrete Math.* 256, 2002, and Ostergard, *J. Combin. Theory Ser. A* 108, 2004, Theorem 1) yields:
   - $\lambda(Q_n) \le 26 \cdot 2^j - 1$ for all $n \le 17 \cdot 2^j - 2$ (strictly improving WGM on $[2^{j+4} - 1,\; 17 \cdot 2^j - 2]$, including $\lambda(Q_{31}) \le 51$ vs. $62$ and $\lambda(Q_{32}) \le 51$ vs. $63$), and
   - $\lambda(Q_n) \le 28 \cdot 2^j - 1$ for all $n \le 18 \cdot 2^j - 2$ (strictly improving WGM on $[17 \cdot 2^j - 1,\; 18 \cdot 2^j - 2]$, including $\lambda(Q_{33}) \le 55$ and $\lambda(Q_{34}) \le 55$ vs. $63$).

All explicit witnesses and concrete $j = 1$ doubling components ($Q_{17}^2$ 26-coloring, $Q_{18}^2$ 28-coloring, $Q_{19}^2$ 28-coloring, and $Q_{15}$ bipartite-odd maps mod $48, 52, 56$) are exhaustively verified by independent C++20 and Python verifiers together with 16 hostile negative controls. All bounds for $n \ge 7$ are upper bounds; optimality remains open.

---

## 1. Formal Definitions and Conventions

Let $Q_n$ denote the $n$-dimensional hypercube graph with vertex set $V(Q_n) = \{0, 1\}^n$ and edge set $E(Q_n) = \{\{u, v\} : d_H(u, v) = 1\}$, where $d_H(u, v) = \mathrm{wt}(u \oplus v)$ is the Hamming distance and $\mathrm{wt}(u) = \sum_{i=1}^n u_i$ is the Hamming weight. The **square** $Q_n^2$ has vertex set $V(Q_n)$ with an edge between $u$ and $v$ whenever $1 \le d_H(u, v) \le 2$; its chromatic number $\chi(Q_n^2)$ equals the minimum number of binary codes of minimum distance at least $3$ that partition $\{0, 1\}^n$.

### Definition 1 ($L(2, 1)$-Labeling and Span)
An **$L(2, 1)$-labeling** (also called a **radio 2-coloring**) of a graph $G = (V, E)$ is a function $f: V(G) \to \mathbb{Z}_{\ge 0}$ satisfying:
1. $|f(u) - f(v)| \ge 2$ whenever $d_G(u, v) = 1$, and
2. $|f(u) - f(v)| \ge 1$ (equivalently, $f(u) \neq f(v)$) whenever $d_G(u, v) = 2$.

The **span** of $f$ is
$$\mathrm{span}(f) = \max_{v \in V(G)} f(v) - \min_{v \in V(G)} f(v).$$
Shifting $f$ by $-\min_v f(v)$ preserves both distance conditions, so without loss of generality $f: V(G) \to \{0, 1, \dots, S\}$ with $\mathrm{span}(f) \le S$. The **$L(2, 1)$-labeling number** $\lambda(G)$ is the minimum span over all valid $L(2, 1)$-labelings of $G$.

This convention matches Griggs and Yeh (1992), Whittlesey, Georges, and Mauro (1995), Calamoneri's survey (2011), and Subercaseaux and Heule (LPAR 2023, Definitions 1 and 2 and Table 1), under which $\lambda(Q_1) = 2$, $\lambda(Q_2) = 4$, $\lambda(Q_3) = 6$, $\lambda(Q_4) = 7$, $\lambda(Q_5) = 8$, and $\lambda(Q_6) = 10$. Note that a tight span-$S$ labeling uses endpoints $0$ and $S$ (palette size $S + 1$), while intermediate labels need not all appear (for example, $Q_1$ uses $\{0, 2\}$ with span $2$). Both headline witnesses in this repository use every integer in $\{0, \dots, 25\}$ and $\{0, \dots, 27\}$, respectively.

### Definition 2 (Bipartite-Odd Modular Parameter $\lambda_{\mathrm{odd}}$)
For a hypercube $Q_b$ ($b \ge 1$) and an even positive integer modulus $M = 2K$, a **parity-compatible cyclic $L(2, 1)$-map modulo $M$** is a function $h: V(Q_b) \to \{0, 1, \dots, M - 1\}$ satisfying:
1. **Weight-parity compatibility:** $h(y) \equiv \mathrm{wt}(y) \pmod 2$ for every $y \in \{0, 1\}^b$;
2. **Cyclic distance-1 separation:** $(h(y) - h(y')) \bmod M \notin \{0, 1, M - 1\}$ whenever $d_H(y, y') = 1$ (equivalently, $\min(|h(y) - h(y')|,\; M - |h(y) - h(y')|) \ge 2$);
3. **Distance-2 injectivity:** $h(y) \neq h(y')$ whenever $d_H(y, y') = 2$.

We define **$\lambda_{\mathrm{odd}}(Q_b)$** as the least even positive integer modulus $M$ for which such a map $h: V(Q_b) \to \mathbb{Z}_M$ exists. Note carefully that $\lambda_{\mathrm{odd}}(Q_b)$ is an **even modulus** (not a linear span): if $h$ exists modulo $M_0$ with all values lying in $\{0, \dots, M_0 - 2\}$ and cyclic edge separation at least $3$ (as in Theorem 2 below), the same map also satisfies conditions (1)-(3) for every even modulus $M \ge M_0$.

---

## 2. Prior Art, Attribution, and Scope of Comparisons

Comparisons in this paper are against the live accessible published tables and open-access literature:
- **Whittlesey, Georges, and Mauro (1995)**, *SIAM J. Discrete Math.* 8(4):499-506 (via publisher abstract and exact reproduction in Subercaseaux & Heule 2023 Theorem 3, `arXiv:2006.09690` Eq. 2, and Zhou, Shiu, & Lam 2014): established $\lambda(Q_{2^k - q}) \le 2^k + 2^{k-q+1} - 2$ for $1 \le q \le k + 1$ and proved $\liminf_{n \to \infty} \lambda(Q_n) / n = 1$. By monotonicity ($\lambda(Q_n) \le \lambda(Q_m)$ for $n \le m$), this gives $\lambda(Q_{15}) \le 30$, $\lambda(Q_{16}) \dots \lambda(Q_{26}) \le 31$, $\lambda(Q_{31}) \le 62$, and $\lambda(Q_{32}) \dots \lambda(Q_{57}) \le 63$.
- **Subercaseaux and Heule (2023)**, *LPAR 2023* (EPiC Series in Computing, Vol. 94, pp. 386-404): improved $Q_7$ to $12 \le \lambda(Q_7) \le 13$ and $Q_8$ to $12 \le \lambda(Q_8) \le 14$, cataloged the best known bounds for $n = 1 \dots 16$ in Table 1 ($\lambda(Q_{15}) \le 30$, $\lambda(Q_{16}) \le 31$), and noted that it was not known whether $\limsup_{n \to \infty} \lambda(Q_n) / n < 2$.
- **Prior square-coloring bounds used as ingredients:**
  - $\chi(Q_8^2) \le 14$: first obtained by **Hougardy (1991)** and **Royle (1993)** (see Ziegler 2001, Section 9.7; Kokkala & Ostergard 2015, p. 2). Our file `witnesses/witness_Q8_sq_14col.txt` is an independent realization of this previously known bound.
  - $\chi(Q_8^2) = 13$: proved with an explicit 13-coloring by **Kokkala and Ostergard** (`arXiv:1509.06913`, Table 1, 2015; full classification and orbit generators on p. 11 of `arXiv:1607.01605`, *Math. Comp.* 87:2551-2561, 2018).
  - $\chi(Q_9^2) \le 14$: first proved and explicitly constructed by **Lauri** (`arXiv:1605.07613`, 2016). Our file `witnesses/witness_Q9_sq_14col.txt` is an explicit 14-coloring realizing Lauri's published upper bound (not a new bound on $\chi(Q_9^2)$).
  - Doubling inequalities: **Hahn, Kratochvil, Siran, and Sotteau** (*Discrete Math.* 256:179-192, 2002; quoted as Lemmas 7.1 and 7.4 of `arXiv:2606.04856`) established $\chi(Q_{2m}^2) \le 2 \chi(Q_m^2)$; **Ostergard** (*J. Combin. Theory Ser. A* 108:199-204, 2004, Theorem 1, as cited in Kokkala & Ostergard 2018 Theorem 4.1) established the sharper $(2m+1)$-doubling $\chi(Q_{2m+1}^2) \le 2 \chi(Q_m^2)$ and proved the asymptotic theorem $\chi(Q_n^2) \sim n$.
  - Hamming syndrome coloring of $Q_{2^r - 1}^2$ with $2^r$ colors: classical result of **Wan (1997)** (and earlier coding-theoretic partitions; see also Ngo, Du, & Graham 2002; Fu, Ling, & Xing 2013).

### Transparency Disclosure on Inaccessible Sources
Our literature search covered arXiv, HAL, Zenodo, OEIS, Calamoneri's survey, public GitHub repositories, and open-access conference proceedings. However, the paywalled full texts of **Whittlesey, Georges, and Mauro (1995)**, **Ostergard (2004)**, **Hahn, Kratochvil, Siran, and Sotteau (2002)**, and **Wu and Fu** (*Discrete Math.* 350, DOI `10.1016/j.disc.2026.115469`), together with the CAPTCHA-gated master's thesis of **Rix (2008)**, were **not inspected in full** (details in `data/sources.md`). Accordingly, all improvement claims are stated strictly relative to the accessible published tables and open-access literature listed above.

---

## 3. Main Constructions and Complete Proofs

### Theorem 1 (Modular Parity Product)
Let $a, b \ge 1$ and let $M = 2K$ be an even positive integer. Suppose:
1. $c: V(Q_a) \to \{0, 1, \dots, K - 1\}$ is a proper $K$-coloring of $Q_a^2$ ($d_H(x, x') \in \{1, 2\} \implies c(x) \neq c(x')$);
2. $h: V(Q_b) \to \{0, 1, \dots, 2K - 1\}$ is a parity-compatible cyclic $L(2, 1)$-map modulo $2K$ (Definition 2).

Define $f: V(Q_{a+b}) = V(Q_a) \times V(Q_b) \to \{0, 1, \dots, 2K - 1\}$ by
$$f(x, y) = \big(2 c(x) + h(y)\big) \bmod 2K,$$
taking the standard integer representative in $\{0, 1, \dots, 2K - 1\}$. Then $f$ is a valid $L(2, 1)$-labeling of $Q_{a+b}$ with $\mathrm{span}(f) \le 2K - 1$.

**Proof.** Note first that for any two integers $u, v \in \{0, 1, \dots, M - 1\}$, having $|u - v| \le 1$ implies $(u - v) \bmod M \in \{0, 1, M - 1\}$. Conversely, excluding $\{0, 1, M - 1\}$ modulo $M$ guarantees linear separation $|u - v| \ge 2$ (and also excludes the wrap-around pair $\{0, M - 1\}$, so modular shifts cannot wrap an edge into consecutive labels).

Let $(x, y)$ and $(x', y')$ be vertices of $Q_{a+b}$ at Hamming distance $d = d_H(x, x') + d_H(y, y') \in \{1, 2\}$. Write $D = c(x) - c(x')$ and $H = h(y) - h(y')$, so that $f(x, y) - f(x', y') \equiv 2D + H \pmod{2K}$. Whenever $c(x) \neq c(x')$, we have $0 < |D| \le K - 1$, so $K \nmid D$ and therefore $2D \not\equiv 0 \pmod{2K}$.

- **Case $(d_H(x, x'), d_H(y, y')) = (1, 0)$:** Then $H = 0$ and $c(x) \neq c(x')$. Thus $2D \bmod 2K$ is a nonzero even residue in $\mathbb{Z}_{2K}$. Since both $1$ and $2K - 1$ are odd, $2D \bmod 2K \notin \{0, 1, 2K - 1\}$, giving $|f(x, y) - f(x', y)| \ge 2$.
- **Case $(0, 1)$:** Then $D = 0$, so $f(x, y) - f(x, y') \equiv H \pmod{2K}$. By hypothesis (2), $H \bmod 2K \notin \{0, 1, 2K - 1\}$, giving $|f(x, y) - f(x, y')| \ge 2$.
- **Case $(2, 0)$:** Then $H = 0$ and $c(x) \neq c(x')$, so $2D \not\equiv 0 \pmod{2K}$ and $f(x, y) \neq f(x', y)$.
- **Case $(0, 2)$:** Then $D = 0$ and $h(y) \neq h(y')$, so $H \not\equiv 0 \pmod{2K}$ and $f(x, y) \neq f(x, y')$.
- **Case $(1, 1)$:** Because $d_H(y, y') = 1$, $\mathrm{wt}(y)$ and $\mathrm{wt}(y')$ have opposite parity, so $H = h(y) - h(y')$ is odd. Meanwhile $2D$ is even, so $2D + H$ is odd. Since $M = 2K$ is even, an odd integer cannot be congruent to $0 \pmod{2K}$. Hence $f(x, y) \neq f(x', y')$.

These five cases exhaust all pairs at distance $1$ or $2$ in $Q_{a+b}$. Since $f$ takes values in $\{0, \dots, 2K - 1\}$, its span is at most $2K - 1$. Q.E.D.

---

### Theorem 2 (Closed-Form Hamming Bipartite-Odd Bound)
For every integer $r \ge 2$, let $b = 2^r - 1$, $N = 2^r$, and let $M = 2K \ge 3N$ be any even integer. For $y = (y_0, \dots, y_{b-1}) \in \{0, 1\}^b$, define its $r$-bit Hamming syndrome (cf. Wan 1997)
$$s(y) = \bigoplus_{i=0}^{b-1} y_i (i + 1) \in \{0, 1, \dots, N - 1\}$$
and parity $p(y) = \mathrm{wt}(y) \bmod 2$. Assign $h(y) \in \{3 s(y),\; 3 s(y) + 1\}$ to be the unique element of that two-element block matching $p(y)$ modulo $2$:
$$h(y) = 3 s(y) + \big((3 s(y) + \mathrm{wt}(y)) \bmod 2\big).$$
Then $h$ is a parity-compatible cyclic $L(2, 1)$-map of $Q_b$ modulo $M$, proving $\lambda_{\mathrm{odd}}(Q_{2^r - 1}) \le 3 \cdot 2^r$ and admitting every even modulus $M \ge 3 \cdot 2^r$.

**Proof.** Every block $B_s = \{3s, 3s + 1\}$ ($0 \le s \le N - 1$) contains one even and one odd integer, all lying in $[0, 3N - 2] \subset [0, M - 2]$. By construction, $h(y) \equiv \mathrm{wt}(y) \pmod 2$.

If $d_H(y, y') = 1$ (differing at coordinate $i$), then $s(y) \oplus s(y') = i + 1 \neq 0$, so $s(y) \neq s(y')$. If $d_H(y, y') = 2$ (differing at coordinates $i \neq j$), then $s(y) \oplus s(y') = (i + 1) \oplus (j + 1) \neq 0$, so again $s(y) \neq s(y')$. Since distinct blocks $B_s, B_t$ ($s \neq t$) are disjoint, $d_H(y, y') = 2 \implies h(y) \neq h(y')$.

Now let $d_H(y, y') = 1$, so $s(y) \neq s(y')$ and $h(y), h(y')$ have opposite parity. Let $d = |h(y) - h(y')|$. Because the two values lie in distinct blocks separated by at least the gap residue $3j + 2$, we have $2 \le d \le 3N - 2$. Because $h(y)$ and $h(y')$ have opposite parity, $d$ is odd; since $N = 2^r$ is even, $3N - 2$ is even, sharpening the linear range to $3 \le d \le 3N - 3$. Consequently, for every even $M \ge 3N$,
$$M - d \ge 3N - (3N - 3) = 3,$$
so $\min(d, M - d) \ge 3 \ge 2$. In particular $(h(y) - h(y')) \bmod M \notin \{0, 1, M - 1\}$. Q.E.D.

---

### Theorem 3 (Doubling Inequalities of Hahn et al. 2002 and Ostergard 2004, Self-Contained Proof)
Let $m \ge 1$ and suppose $c: \{0, 1\}^m \to \{0, 1, \dots, K - 1\}$ is a proper $K$-coloring of $Q_m^2$.
1. **(Hahn, Kratochvil, Siran, & Sotteau, *Discrete Math.* 256, 2002; quoted as Lemmas 7.1 and 7.4 of `arXiv:2606.04856`):** The map $C_0: \{0, 1\}^{2m} \to \{0, \dots, 2K - 1\}$ defined by
   $$C_0(x, y) = (\mathrm{wt}(x) \bmod 2) \cdot K + c(x \oplus y)$$
   is a proper $2K$-coloring of $Q_{2m}^2$, proving $\chi(Q_{2m}^2) \le 2 \chi(Q_m^2)$.
2. **(Ostergard, *J. Combin. Theory Ser. A* 108, 2004, Theorem 1; cf. Kokkala & Ostergard 2018, Theorem 4.1):** The map $C_1: \{0, 1\}^{2m+1} \to \{0, \dots, 2K - 1\}$ defined for $(x, y, e) \in \{0, 1\}^m \times \{0, 1\}^m \times \{0, 1\}$ by
   $$C_1(x, y, e) = \big((\mathrm{wt}(x) + e) \bmod 2\big) \cdot K + c(x \oplus y)$$
   is a proper $2K$-coloring of $Q_{2m+1}^2$, proving $\chi(Q_{2m+1}^2) \le 2 \chi(Q_m^2)$.

**Self-Contained Proof.** Setting $e = 0$ restricts $C_1$ to $C_0$, so proving part (2) establishes both statements at once. View $C_1(x, y, e)$ as the ordered pair $(\pi(x, e),\; c(z))$, where $\pi(x, e) = (\mathrm{wt}(x) + e) \bmod 2 \in \{0, 1\}$ selects disjoint blocks of $K$ colors and $z = x \oplus y \in \{0, 1\}^m$. Let $(x, y, e)$ and $(x', y', e')$ be two vertices at Hamming distance $d = d_H(x, x') + d_H(y, y') + d_H(e, e') \in \{1, 2\}$. The eight possible distance triples are separated as follows:

| $(d_H(x, x'),\; d_H(y, y'),\; d_H(e, e'))$ | Separating component | Reason |
| :---: | :--- | :--- |
| $(1, 0, 0)$ | $\pi(x, e)$ | $\mathrm{wt}(x)$ changes by $\pm 1$, flipping $\pi$. |
| $(0, 1, 0)$ | $c(z)$ | $z = x \oplus y$ changes in exactly $1$ bit; $c$ separates $d_H = 1$. |
| $(0, 0, 1)$ | $\pi(x, e)$ | $e$ flips, flipping $\pi$. |
| $(2, 0, 0)$ | $c(z)$ | $z$ changes in $2$ distinct bits; $c$ separates $d_H = 2$. |
| $(0, 2, 0)$ | $c(z)$ | $z$ changes in $2$ distinct bits; $c$ separates $d_H = 2$. |
| $(1, 1, 0)$ | $\pi(x, e)$ | $\mathrm{wt}(x)$ changes by $\pm 1$, flipping $\pi$ even if the flipped indices cancel in $x \oplus y$. |
| $(1, 0, 1)$ | $c(z)$ | $z$ changes in exactly $1$ bit (the bit flipped in $x$); $c$ separates $d_H = 1$. |
| $(0, 1, 1)$ | Both $\pi(x, e)$ and $c(z)$ | $e$ flips $\pi$ and $z$ changes in $1$ bit. |

Every pair at distance $1$ or $2$ receives distinct colors. Restricting to $e = 0$ retains the five cases with $d_H(e, e') = 0$, proving part (1) as well. Q.E.D.

---

## 4. Explicit Witnesses and Improved Infinite Families

### Corollary 1 (Explicit Witnesses for $Q_{15}$ and $Q_{16}$)
1. **$\lambda(Q_{15}) \le 25$** (vs. published upper bound $30$, improvement $-5$): Apply Theorem 1 with $a = 8$, $b = 7$, $K = 13$, $M = 26$, using Kokkala and Ostergard's explicit 13-coloring of $Q_8^2$ (`arXiv:1509.06913`, Table 1; orbit reconstruction from `arXiv:1607.01605`, p. 11; *Math. Comp.* 2018) and Theorem 2 on $Q_7$ ($r = 3$, $M = 26 \ge 24$). This yields the explicit $32{,}768$-vertex labeling saved in `witnesses/witness_Q15_S25.txt`. (An earlier intermediate span-27 witness `witnesses/witness_Q15_S27.txt`, built from a 14-coloring of $Q_8^2$ matching Hougardy 1991 / Royle 1993, is retained for provenance and explicitly marked as superseded by span $25$.)
2. **$\lambda(Q_{16}) \le 27$** (vs. published upper bound $31$, improvement $-4$): Apply Theorem 1 with $a = 9$, $b = 7$, $K = 14$, $M = 28$, using the 14-coloring of $Q_9^2$ in `witnesses/witness_Q9_sq_14col.txt` (realizing Lauri's bound $\chi(Q_9^2) \le 14$, `arXiv:1605.07613`, 2016) and Theorem 2 on $Q_7$ ($M = 28 \ge 24$). This yields the explicit $65{,}536$-vertex labeling saved in `witnesses/witness_Q16_S27.txt`.

### Corollary 2 (Improved Infinite Families via $(2m+1)$-Doubling)
Iterating Theorem 3(2) $j$ times ($j \ge 0$) from a base coloring of $Q_{m_0}^2$ with $K_0$ colors yields a proper coloring of $Q_{(m_0 + 1) 2^j - 1}^2$ with $K_0 \cdot 2^j$ colors:
- From Kokkala and Ostergard's $\chi(Q_8^2) = 13$: $\chi(Q_{9 \cdot 2^j - 1}^2) \le 13 \cdot 2^j$ (Kokkala & Ostergard 2018, Theorem 4.1).
- From Lauri's $\chi(Q_9^2) \le 14$: $\chi(Q_{10 \cdot 2^j - 1}^2) \le 14 \cdot 2^j$.

Pairing each doubled square coloring with Theorem 2 on $Q_{b_j}$ where $r = j + 3$, $b_j = 2^{j+3} - 1 = 8 \cdot 2^j - 1$ (which requires even modulus $M_j \ge 3 \cdot 2^{j+3} = 24 \cdot 2^j$, satisfied by both $26 \cdot 2^j$ and $28 \cdot 2^j$), and applying coordinate restriction ($\lambda(Q_n) \le \lambda(Q_m)$ for $n \le m$) gives for every integer $j \ge 0$ (writing $k = j + 4 \ge 4$):

$$\lambda(Q_n) \le 26 \cdot 2^j - 1 \quad \text{for all } n \le 17 \cdot 2^j - 2,$$
$$\lambda(Q_n) \le 28 \cdot 2^j - 1 \quad \text{for all } n \le 18 \cdot 2^j - 2.$$

Because the Whittlesey-Georges-Mauro (1995) bound is $2^{j+5} - 2 = 32 \cdot 2^j - 2$ at $n = 2^{j+4} - 1$ and $32 \cdot 2^j - 1$ on $[2^{j+4},\; 2^{j+5} - (j + 6)]$, both families strictly improve the WGM formula for every $j \ge 0$:

| $j$ ($k = j+4$) | Dimension range ($Q_8^2$ seed) | New UB | WGM (1995) UB | Improvement | Dimension range ($Q_9^2$ seed) | New UB | WGM (1995) UB | Improvement |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ ($k=4$) | $n = 15$ | **25** (explicit) | 30 | $-5$ | $n = 16$ | **27** (explicit) | 31 | $-4$ |
| $1$ ($k=5$) | $n \in \{31, 32\}$ | **51** | 62, 63 | $-11, -12$ | $n \in \{33, 34\}$ | **55** | 63, 63 | $-8, -8$ |
| $2$ ($k=6$) | $n \in [63, 66]$ | **103** | 126, 127 | $-23, -24$ | $n \in [67, 70]$ | **111** | 127 | $-16$ |
| $3$ ($k=7$) | $n \in [127, 134]$ | **207** | 254, 255 | $-47, -48$ | $n \in [135, 142]$ | **223** | 255 | $-32$ |
| $4$ ($k=8$) | $n \in [255, 270]$ | **415** | 510, 511 | $-95, -96$ | $n \in [271, 286]$ | **447** | 511 | $-64$ |

*(Note: For $n \in [17, 30]$, the WGM 1995 formula already gives $31$ for $17 \le n \le 26$ and $32, 34, 38, 46$ for $n = 27, 28, 29, 30$, which remain tighter than $51$. All values reported for $n \ge 7$ are upper bounds, not claimed tight optima.)*

![Updated lambda(Q_n) bounds landscape](../figures/lambda_qn_bounds_landscape.png)

---

## 5. Asymptotic Perspective and Open Follow-Up

Care is required when discussing the asymptotic ratio $\lambda(Q_n) / n$:
1. **Whittlesey, Georges, and Mauro (1995)** already proved $\liminf_{n \to \infty} \lambda(Q_n) / n = 1$ (attained along $n = 2^k - k - 1$, where $\lambda(Q_n) \le 2^k$). The factor-of-$2$ behavior in the WGM formula occurs strictly near the upper envelope around $n = 2^k - 1$ (where WGM gives $2^{k+1} - 2 \approx 2n$).
2. Our doubled families in Corollary 2 improve that upper envelope along the specific intervals $[2^k - 1,\; 17 \cdot 2^{k-4} - 2]$ and $[17 \cdot 2^{k-4} - 1,\; 18 \cdot 2^{k-4} - 2]$, reducing the ratio from $2$ to $26 / 17 \approx 1.529$ (and $13 / 8 = 1.625$ at $n = 2^k - 1$) and $28 / 18 \approx 1.556$ (and $7 / 4 = 1.750$ at $n = 2^k - 1$), respectively.
3. **Connection to Ostergard (2004) and the Subercaseaux-Heule (2023) $\limsup$ question (open follow-up):** Subercaseaux and Heule (LPAR 2023, Section 1) remark that it is not known whether $\limsup_{n \to \infty} \lambda(Q_n) / n < 2$. Observe that Theorem 2's proof uses only the fact that the Hamming syndrome $s: V(Q_b) \to \{0, \dots, 2^r - 1\}$ is a proper coloring of $Q_b^2$: replacing $s$ by any proper $K'$-coloring of $Q_b^2$ yields a parity-compatible cyclic $L(2, 1)$-map of $Q_b$ modulo every even $M = 2K \ge 3K'$, giving
   $$\lambda(Q_{a+b}) \le 2K - 1 \quad \text{whenever } \chi(Q_a^2) \le K \text{ and } 3 \chi(Q_b^2) \le 2K.$$
   Combining this generalized product with **Ostergard's (2004)** theorem $\chi(Q_n^2) \sim n$ by choosing $a \approx \frac{3}{5} n$ and $b \approx \frac{2}{5} n$ points directly toward $\limsup_{n \to \infty} \lambda(Q_n) / n \le 6 / 5 < 2$, which would asymptotically supersede the fixed-seed doubling families of Corollary 2. Because Ostergard (2004) was not inspected in full behind its paywall, developing and refereeing that full asymptotic proof is noted transparently as open follow-up work rather than claimed as a primary verified witness result of this release.

---

## 6. Exhaustive Verification and Negative Controls

Every explicit witness and $j = 1$ doubling component in this repository is checked by two independent, zero-shared-code implementations (`verification/verify_l21_exhaustive.cpp`, `verification/verify_doubled_squares.cpp`, and `verification/independent_verify.py`), plus deterministic byte-for-byte reproduction from `verification/construct_witnesses.py`:

| Artifact / Component | Vertices | Range / Colors | $d = 1$ pairs checked | $d = 2$ pairs checked | Result |
| :--- | ---: | :--- | ---: | ---: | :--- |
| `witnesses/witness_Q15_S25.txt` (headline $Q_{15}$) | 32,768 | $[0, 25]$ (span 25, min gap 2) | 245,760 | 1,720,320 | **PASS** (0 violations, $O(|V|^2)$) |
| `witnesses/witness_Q16_S27.txt` (headline $Q_{16}$) | 65,536 | $[0, 27]$ (span 27, min gap 2) | 524,288 | 3,932,160 | **PASS** (0 violations, $O(|V|^2)$) |
| `witnesses/witness_Q15_S27.txt` (superseded $Q_{15}$) | 32,768 | $[0, 27]$ (span 27, min gap 2) | 245,760 | 1,720,320 | **PASS** (0 violations, $O(|V|^2)$) |
| `witnesses/witness_Q8_sq_13col.txt` (KO 2015/2018) | 256 | 13 colors ($12 \times 20 + 1 \times 16$) | 1,024 | 3,584 | **PASS** (0 violations) |
| `witnesses/witness_Q8_sq_14col.txt` (Hougardy/Royle UB) | 256 | 14 colors | 1,024 | 3,584 | **PASS** (0 violations) |
| `witnesses/witness_Q9_sq_14col.txt` (Lauri 2016 UB) | 512 | 14 colors | 2,304 | 9,216 | **PASS** (0 violations) |
| Doubled $Q_{17}^2$ (26 colors, proves $Q_{31}, Q_{32} \le 51$) | 131,072 | 26 colors | 1,114,112 | 8,912,896 | **PASS** (0 violations) |
| Doubled $Q_{18}^2$ (28 colors, $2m$-doubling check) | 262,144 | 28 colors | 2,359,296 | 20,054,016 | **PASS** (0 violations) |
| Doubled $Q_{19}^2$ (28 colors, proves $Q_{33}, Q_{34} \le 55$) | 524,288 | 28 colors | 4,980,736 | 44,826,624 | **PASS** (0 violations) |
| Theorem 2 BIPODD $Q_{15}$ mod $48, 52, 56$ | 32,768 | 32 residues (min cyclic gap 3) | 245,760 | 1,720,320 | **PASS** (0 violations) |

In addition, `verify_l21_exhaustive --negative-controls` applies **16 hostile mutations** (distance-1 gap-1 violations, pure distance-2 ties, out-of-range labels, negative labels, truncated files, duplicate trailing tokens, and malformed `.0` decimal tokens) across `witness_Q15_S25.txt`, `witness_Q16_S27.txt`, `witness_Q15_S27.txt`, `witness_Q8_sq_13col.txt`, and `witness_Q9_sq_14col.txt`, confirming **16/16 strictly rejected**.

![Structural analysis of explicit Q15 and Q16 witnesses](../figures/parity_product_structure.png)

---

## 7. References

1. T. Calamoneri, *The $L(h,k)$-Labelling Problem: An Updated Survey and Annotated Bibliography*, The Computer Journal 54(8) (2011), 1344-1371 (updated author survey PDF).
2. F.-W. Fu, S. Ling, and C. Xing, *New results on the coloring of the square of hypercubes*, `arXiv:1001.2209` (2013).
3. J. R. Griggs and R. K. Yeh, *Labelling graphs with a condition at distance 2*, SIAM J. Discrete Math. 5(4) (1992), 586-595.
4. G. Hahn, J. Kratochvil, J. Siran, and D. Sotteau, *On the injective chromatic number of graphs*, Discrete Math. 256(1-2) (2002), 179-192 (quoted as Lemmas 7.1 and 7.4 in `arXiv:2606.04856`).
5. S. Hougardy (1991) and G. Royle (1993), 14-colorings of $Q_8^2$, as cited in G. M. Ziegler, *Coloring Hamming graphs, optimal binary codes, and the 0/1-Borsuk problem in low dimensions*, Springer (2001), Section 9.7, and Kokkala & Ostergard (`arXiv:1509.06913`).
6. J. I. Kokkala and P. R. J. Ostergard, *A coloring of the square of the 8-cube with 13 colors*, `arXiv:1509.06913` (2015), Table 1.
7. J. I. Kokkala and P. R. J. Ostergard, *The chromatic number of the square of the 8-cube*, Mathematics of Computation 87(313) (2018), 2551-2561 (`arXiv:1607.01605`, p. 11 and Theorem 4.1).
8. J. Lauri, *The square of the 9-hypercube is 14-colorable*, `arXiv:1605.07613` (2016).
9. H. Q. Ngo, D.-Z. Du, and R. L. Graham, *New bounds on a hypercube coloring problem*, Inform. Process. Lett. 84(5) (2002), 265-269.
10. P. R. J. Ostergard, *On a hypercube coloring problem*, J. Combin. Theory Ser. A 108(2) (2004), 199-204.
11. J. G. Rix, *Hypercube coloring and the structure of binary codes*, Master's thesis, University of British Columbia (2008) *(CAPTCHA-gated; not inspected in full)*.
12. B. Subercaseaux and M. J. H. Heule, *Toward Optimal Radio Colorings of Hypercubes via SAT-solving*, LPAR 2023, EPiC Series in Computing 94 (2023), 386-404.
13. P.-J. Wan, *Near-optimal conflict-free channel set assignments for an optical cluster-based hypercube network*, J. Comb. Optim. 1 (1997), 179-186.
14. M. A. Whittlesey, J. P. Georges, and D. W. Mauro, *On the $\lambda$-number of $Q_n$ and related graphs*, SIAM J. Discrete Math. 8(4) (1995), 499-506 *(paywalled full text not inspected; formula verified via secondary sources)*.
15. Y. Wu and F.-W. Fu, *New results on hypercube coloring problem from linear codes over $\mathbb{Z}_{2^k}$*, Discrete Math. 350 (2027, online 2026), DOI `10.1016/j.disc.2026.115469` *(paywalled metadata only; not inspected in full)*.
16. S. Zhou, *Labelling Cayley graphs on abelian groups*, SIAM J. Discrete Math. 19(4) (2006), 985-1003.
