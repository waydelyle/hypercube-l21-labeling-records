# Literature Sources, Attribution, and Scope Disclosure

## 1. Primary References Inspected (Open Access / Preprints / Public Tables)

| Citation | Key Result Used or Compared Against | Access Status | Link / Identifier |
| :--- | :--- | :--- | :--- |
| **Griggs, J. R., & Yeh, R. K. (1992).** *Labelling graphs with a condition at distance 2.* SIAM J. Discrete Math. 5(4):586-595. | Definition of $L(2,1)$-labeling; exact values for small hypercubes; foundational lower bounds. | Secondary verification via Calamoneri survey and Subercaseaux-Heule (2023) | DOI `10.1137/0405048` |
| **Subercaseaux, B., & Heule, M. J. H. (2023).** *Toward Optimal Radio Colorings of Hypercubes via SAT-solving.* LPAR 2023, EPiC Series in Computing, Vol. 94, pp. 386-404. | Table 1 best-known bounds for $n = 1 \dots 16$ ($\lambda(Q_{15}) \le 30$, $\lambda(Q_{16}) \le 31$); Theorem 4 ($12 \le \lambda(Q_7) \le 13$, $12 \le \lambda(Q_8) \le 14$); reproduction of WGM (1995) Theorem 3; open question whether $\limsup \lambda(Q_n)/n < 2$. | Inspected in full | DOI `10.29007/qrmp`; https://par.nsf.gov/servlets/purl/10489327 |
| **Kokkala, J. I., & Ostergard, P. R. J. (2015).** *A coloring of the square of the 8-cube with 13 colors.* arXiv:1509.06913. | Table 1 explicit 13-coloring of $Q_8^2$ ($12 \times 20 + 1 \times 16$ partition), proving $\chi(Q_8^2) = 13$. Credits Hougardy (1991) and Royle (1993) for $\chi(Q_8^2) \le 14$. | Inspected in full | https://arxiv.org/abs/1509.06913 |
| **Kokkala, J. I., & Ostergard, P. R. J. (2018).** *The chromatic number of the square of the 8-cube.* Mathematics of Computation 87(313):2551-2561 (arXiv:1607.01605). | Full classification; orbit seed $C_1$ and automorphism generators $g_1, g_2$ (p. 11) used in our deterministic constructor; Theorem 4.1 ($\chi(Q_{9 \cdot 2^i - 1}^2) \le 13 \cdot 2^i$ via Ostergard 2004 Theorem 1). | Inspected in full (arXiv preprint) | DOI `10.1090/mcom/3291`; https://arxiv.org/abs/1607.01605 |
| **Lauri, J. (2016).** *The square of the 9-hypercube is 14-colorable.* arXiv:1605.07613. | First proof and explicit construction of $\chi(Q_9^2) \le 14$. | Inspected in full | https://arxiv.org/abs/1605.07613 |
| **Calamoneri, T. (2011, updated survey).** *The $L(h,k)$-Labelling Problem: An Updated Survey and Annotated Bibliography.* The Computer Journal 54(8):1344-1371. | Survey of $L(2,1)$-labeling literature, including hypercube and Cayley graph bounds (Zhou 2006). | Inspected in full (author PDF) | http://wwwusers.di.uniroma1.it/~calamo/PDF-FILES/survey.pdf |
| **Ngo, H. Q., Du, D.-Z., & Graham, R. L. (2002).** *New bounds on a hypercube coloring problem.* Inform. Process. Lett. 84(5):265-269. | Bounds on $\chi(Q_n^2)$ and code partitions of the hypercube. | Inspected in full | DOI `10.1016/S0020-0190(02)00301-0` |
| **Fu, F.-W., Ling, S., & Xing, C. (2013).** *New results on the coloring of the square of hypercubes.* arXiv:1001.2209. | Upper bounds on $\chi(Q_n^2)$ from coding theory. | Inspected in full | https://arxiv.org/abs/1001.2209 |
| **Distance-constrained labellings of Cartesian products (2020).** arXiv:2006.09690. | Cross-check of WGM (1995) Theorem 3 formula (Equation 2) and Cartesian product $L(2,1)$ bounds. | Inspected in full | https://arxiv.org/abs/2006.09690 |
| **Code covering and injective coloring of hypercubes (2026).** arXiv:2606.04856. | Quotes Hahn, Kratochvil, Siran, & Sotteau (2002) as Lemmas 7.1 ($\gamma(Q_n) = \chi_i(Q_{n+1})$) and 7.4 ($\chi_i(Q_{2n+1}) \le 2 \chi_i(Q_{n+1})$). | Inspected in full | https://arxiv.org/abs/2606.04856 |
| **Wan, P.-J. (1997).** *Near-optimal conflict-free channel set assignments for an optical cluster-based hypercube network.* J. Comb. Optim. 1:179-186. | Classical Hamming-syndrome coloring of $Q_{2^r - 1}^2$ with $2^r$ colors. | Cited via Kokkala-Ostergard (2018) | DOI `10.1023/A:1009759916586` |
| **Hougardy, S. (1991) & Royle, G. (1993).** Prior explicit 14-colorings of $Q_8^2$. | First constructions proving $\chi(Q_8^2) \le 14$. | Cited via Kokkala-Ostergard (2015, p. 2) and Ziegler (2001, Section 9.7) | See Kokkala-Ostergard (2015) refs [3, 7] |

## 2. Paywalled or Restricted Sources Not Inspected in Full

In keeping with transparent scholarly reporting, our comparisons are strictly against the live accessible published tables and open-access texts listed above (principally Whittlesey, Georges, & Mauro 1995 as reproduced in secondary sources, Subercaseaux & Heule LPAR 2023 Table 1, Calamoneri's survey, arXiv, HAL, Zenodo, OEIS, and public GitHub repositories). The following relevant works were **not inspected in full** due to publisher paywalls or automated access gates:

1. **Whittlesey, M. A., Georges, J. P., & Mauro, D. W. (1995).** *On the $\lambda$-number of $Q_n$ and related graphs.* SIAM J. Discrete Math. 8(4):499-506. DOI `10.1137/S0895480192242821`.
   - *What was verified:* Publisher abstract; exact statement of $\lambda(Q_{2^k - q}) \le 2^k + 2^{k-q+1} - 2$ ($1 \le q \le k+1$) and $\liminf_{n \to \infty} \lambda(Q_n)/n = 1$ cross-checked across three independent secondary sources (Subercaseaux & Heule 2023 Theorem 3; arXiv:2006.09690 Eq. 2; Zhou, Shiu, & Lam 2014 abstract, DOI `10.1007/s10878-012-9568-6`).
   - *Limitation:* Full text behind SIAM paywall was not read; therefore we cannot exclude with certainty whether an intermediate product lemma akin to Theorem 1 appeared in the original paper, though its numerical bounds for $Q_{15}$ and $Q_{16}$ remained 30 and 31 in Subercaseaux & Heule (2023).
2. **Ostergard, P. R. J. (2004).** *On a hypercube coloring problem.* J. Combin. Theory Ser. A 108(2):199-204. DOI `10.1016/j.jcta.2004.06.010`.
   - *What was verified:* Main asymptotic theorem $\chi(Q_n^2) \sim n$ (via public review metadata) and Theorem 1 ($\chi(Q_{2m+1}^2) \le 2 \chi(Q_m^2)$, cited in Kokkala & Ostergard 2018 Theorem 4.1).
   - *Limitation:* Full text behind ScienceDirect paywall was not inspected.
3. **Hahn, G., Kratochvil, J., Siran, J., & Sotteau, D. (2002).** *On the injective chromatic number of graphs.* Discrete Math. 256(1-2):179-192. DOI `10.1016/S0012-365X(01)00466-6`.
   - *What was verified:* Doubling inequalities quoted explicitly as Lemmas 7.1 and 7.4 of arXiv:2606.04856.
   - *Limitation:* Full text behind ScienceDirect paywall was not inspected.
4. **Wu, Y., & Fu, F.-W. (2027, online 2026).** *New results on hypercube coloring problem from linear codes over $\mathbb{Z}_{2^k}$.* Discrete Math. 350, DOI `10.1016/j.disc.2026.115469`.
   - *Limitation:* Publisher metadata only; full text behind paywall was not inspected for any newer $\chi(Q_n^2)$ bounds.
5. **Rix, J. G. (2008).** *Hypercube coloring and the structure of binary codes.* Master's thesis, University of British Columbia.
   - *Limitation:* Repository download was CAPTCHA-gated and therefore not accessed.

## 3. Scope of Priority Statements

All improvements reported in this repository are stated relative to the accessible published tables and literature enumerated in Section 1 (in particular Table 1 of Subercaseaux & Heule, LPAR 2023, and the Whittlesey-Georges-Mauro 1995 formula). No claim is made that these upper bounds are tight optima for $n \ge 7$, nor that inaccessible or unindexed private manuscripts cannot contain unpublished improvements.
