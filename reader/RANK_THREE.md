# Checking the rank-three result

Read Sections 22–23 of [the paper](multiplicities.pdf), pages 23–24. The first pair is \(L_s,R_m\) and the second is \(L_m,R_l\). They already agree in full real period, prime-labelled Tamagawa numbers and rational group within each pair. The question is what happens to the regulator and Tate–Shafarevich group.

## The four examples

| \(D\) | \(p,q_1,q_2\) | \(c_{R_m}\) | \(c_{R_l}\) | Full matches |
|---:|---|---:|---:|---|
| 67,682,001 | 163, 61, 2269 | 16 | 16 | Neither |
| 79,955,121 | 643, 181, 229 | 32 | 16 | First only |
| 52,152,249 | 43, 109, 3709 | 16 | 32 | Second only |
| 185,972,961 | 643, 229, 421 | 32 | 32 | Both |

All four graphs consist of three isolated vertices, labelled 3, 5, 5 modulo 8, in that order. Thus \(a=|\mathcal H_0|=2\), \(b=|\mathcal H|=4\), and \(r\le3\). For every row, the six forward orders in (7) are \(4,8,2,2,4,4\). The reverse orders are \(8,16,16,16,32,32\). These orders alone leave the four outcomes open.

## Work through the first row

1. Take \(D=67682001\) and \(R:y^2=x(x-4D)(x-64D)\). Use \(P_1=(0,0)\), \(P_2=(4D,0)\). Their image pairs in the two squareclass groups are \((-D,-D)\) and \((-15,-15D)\).
2. The first entry in [rank3.csv](rank3.csv) supplies three more points. Each pair of integers \(u,v\) means \(x=u/v^2\). Set \(s=u-4Dv^2\), \(t=u-64Dv^2\). A single integer square test on \(ust\) gives the point with positive ordinate \(\sqrt{ust}/v^3\). Strip square factors from \(s\) and \(t\). This gives \((183,163),(149145,2445),(-305,-5)\).
3. In the first column indices \(2,3,5\) multiply to \(915^2\). In the second column indices \(1,2,3,4\) multiply to a square. The remaining thirty nonempty subsets in each column give nonsquares. These two dependencies differ, so the simultaneous image has 32 elements. This forces \(2^{r+2}\ge32\), hence \(r=3\). Each projection has order 16.
4. Formula (11) has threshold \(8b=32\). Each right leaf has one quarter of the corresponding left regulator, and its 2-primary Tate–Shafarevich group has order four. Each left group is trivial. In row IV both projections have order 32, so the regulators agree and all four groups are trivial. The two equalities in row IV are disjoint pairs. Their full real periods differ by a factor of two across the two pairs.

## Three ways to check

[rank3.py](rank3.py) checks that all coordinates are valid and tests squareclass products over all subsets. [sage_rank3.py](sage_rank3.py) adds points on the curve, solves the rational preimage equations for both dual maps and compares the kernel subsets. A dependency mask is the sum of \(2^{i-1}\) over included indices \(i\). The first row gives masks 22 and 15. Zero denotes the empty set. The Sage file includes it and the standard-library display omits it.

[finite_fibres.py](finite_fibres.py) independently adds points modulo good primes. For all 31 nonempty subsets in each row, it finds a prime where the sum is outside the doubles. It then tests membership in each of the three images into \(R\). A single obstruction at a good prime proves exclusion. An explicit rational preimage proves inclusion. Across six rows the program certifies 528 exclusions and 30 inclusions. Its [log](finite_fibres.jsonl) writes bits in point order from left to right. For instance, 01110 denotes indices 2, 3 and 4, or mask 14. The largest prime needed is 61. These checks establish the lower rank bound. The upper bound still uses Section 22.

The last two [records](rank3.csv) are additional checks. At \(D=70861809\) both pairs match with labels \(7,5,1\). At \(D=200001\) only the first outer pair matches, with \(a=b=2\) and threshold 16. The latter example shows why the threshold depends on \(b\). The middle pair also matches in this example. See the [full partitions](FULL_CLASSES.md).

## What the quartic says

Each of the first four examples has \(\mathcal H_0\ne\mathcal H\). By Theorem G the quartic (8) is locally soluble everywhere and has no rational point in all four cases. This is compatible with rank three and even with two matching pairs. The rank-one equivalence in Section 18 applies under the more restrictive condition \(\mathcal H=\{1\}\).
