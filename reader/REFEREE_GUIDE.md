# Reading and testing the manuscript

[Paper](multiplicities.pdf) · [Source](multiplicities.tex) · [Reproduction instructions](README.md)

The central question concerns an entire fibre. If five curves have the same data, one must still look for a sixth. The paper addresses this question for the full BSD tuple, then for its real period alone. The answers differ at five. The second half studies pairs inside an eight-vertex class, where even the local comparisons and six Selmer orders can leave the equality of two BSD tuples undecided.

## Where each conclusion comes from

| Claim | Read | Question to check in the proof |
|---|---|---|
| A. Exact multiplicities \(1,2,3,4,6\) and the odd-rank bound | §§1–6, pp. 2–7 | Why does equality propagate across prime directions? Which period coincidences survive the rational group and regulator tests? |
| B. Every permitted multiplicity in rank two | §§7–10 and appendix, pp. 8–11, 27 | Do the lower and upper rank bounds agree? On the 3-isogenies, which part of the Tate–Shafarevich group is identified? |
| C. Exact multiplicities of the full real period | §§3–4, 11, pp. 4–5, 12 | Does the period calculation include both real components when present? Why does varying the twist give distinct periods? |
| D–F. Degree-16 comparisons | §§12–19, pp. 13–20 | Track the directions of the six arrows and the free indices. Check the rank-zero branch separately from rank one. |
| G. Local obstruction for the split systems | §§20–21, pp. 21–22 | Does the rational factorization select an allowed label? Do the local tests at 2, 3 and 5 give the same criterion as the cut equations? |
| H. Criterion at the rank bound | §§22–23, pp. 23–24 | Check where equality in the rank bound is used. Compare the dual rational cokernel order with \(8b\) on each right leaf. |
| Full partitions and rational lifts | §§24–25, pp. 25–26 | Does the period and \(c_5\) table account for every vertex? Why does restriction preserve the allowed indices while identifying two torsion classes? |

The final two corollaries depend on earlier results. No proof of Theorems A–H needs either corollary. References and the precise external results used appear on p. 28.

## A rank-two check by hand

The family in §7 has six curves for each \(t\). A block lists subscripts of all curves with one tuple.

| \(t\) | Blocks | Sizes |
|---:|---|---|
| −22 | 1, 2, 3, 4, 5, 6 separately | 1, 1, 1, 1, 1, 1 |
| 170 | 135 and 246 | 3, 3 |
| 182 | 123456 | 6 |
| 32522 | 1256 and 34 | 4, 2 |

For the last row take the two displayed points on \(E_3\) and \(T=(0,0)\). The three reduction rows in §8 are \(001,111,011\). Adding the last row to the middle row gives \(100\), and adding the first to the last gives \(010\). Together with \(001\) this proves independence modulo two. The two lists of possible isogeny Selmer classes each contain four elements. The exact sequence removes one dimension, leaving at most three for the 2-Selmer group. Rational 2-torsion accounts for one. Thus the rank is exactly two.

For the second part of this row, follow §9 from the middle vertex of the 3-isogeny path. Its indices towards both endpoints are one and the reverse indices are nine. At rank two the endpoint regulator is nine times the middle regulator. Both endpoints receive the quotient by the same subgroup killed by three. The proof identifies that subgroup with \((\mathbf Z/3)^2\). It does not require knowing the full 3-primary group. The product argument in §1 now gives the two blocks.

The first norm relation on p. 27 gives \(21^2-97566=-97125=-3\cdot5^3\cdot7\cdot37\). The primes 3 and 7 ramify and the exponent of 5 vanishes modulo three. This removes the generator over 37. Follow the two columns in order. The [arithmetic checker](verify.py) verifies the relations and the [driver](check_all.py) compares all 37 printed norms and the five smaller-field relations with its inputs.

## Short checks in the second half

1. **One rank-one example.** For \(D=985089\), substitute \(X=1,Z=16\) into (8). The factors \(1281,769\) multiply to \(D\). The [worked example](EXAMPLES.md) explains the triangle on the three primes and why the point certifies the rank. In the union of the two finite searches, 13 of 320 twists have \(N=D/3\) prime. Infinitude allows ranks zero and one together.
2. **Four rank-three outcomes.** In the first four rows of [the input table](rank3.csv), \(a=2,b=4\). The threshold for each right leaf is 32. The ordered cokernel sizes are \((16,16),(32,16),(16,32),(32,32)\). The [rank-three guide](RANK_THREE.md) explains how finite reductions and rational preimages check those decisions independently of the squareclass products.
3. **Order versus structure.** In §24 at \(D=14889\), the right middle leaf has a 2-primary group of order 16. The subgroup killed by two has order four, and multiplication by four kills the entire group. These last two facts distinguish \((\mathbf Z/4)^2\) from other groups of order 16. The [full-class guide](FULL_CLASSES.md) also treats \(D=2289\).
4. **A signed addition.** Substitute the two rows on p. 26 at \(D=200001\). The free index on \(M\to R\) is two. The [signed translation](FULL_CLASSES.md) explains how the two rational indices are related. The inequality in §25 requires a rational point on (8). The case \(D=2289\) shows why.

## What a successful run establishes

Extract the complete reader folder and run the following from that folder with Python 3.10 or later.

~~~text
python -I -B check_all.py
~~~

The driver runs ten commands, checks the displayed inputs against the source, and compares the arithmetic with the archived outputs indicated in the [instructions](README.md). It includes tests that deliberately change witnesses. The checks use rational and integer arithmetic. The optional SageMath scripts recompute additional data. The general arguments, the use of cited theorems and the assessment of priority require mathematical review.
