# From two outer pairs to all eight curves

Sections 24 and 25 of [the paper](multiplicities.pdf) appear on pages 25 and 26. Here \(H\) is the curve attached to the middle root of \(M\). The calligraphic \(\mathcal H\) is a group of cuts on the prime graph. Set \(a=|\mathcal H_0|\) and \(b=|\mathcal H|\).

## The full partition

Section 4 gives the shape of the isogeny class. The full real period together with the single local number \(c_5\) leaves five groups to consider.

| Vertices | Period divided by the period of \(M\) | \(c_5\) |
|---|---:|---:|
| \(M\) | 1 | 4 |
| \(H\) | 1/2 | 8 |
| \(L,R\) | 1 | 2 |
| \(L_s,R_m\) | 1 | 1 |
| \(L_m,R_l\) | 1/2 | 1 |

Only the last three rows can contain an equal pair. On \(H\) the coefficients of \(x^2,x\) are \(-14D,625D^2\). For the local computation at 5, take \(D=129\). There are three smooth residues at the initial step and 8, 8, 8, 4 on the successive singular branches. This gives \(c_5=32/4=8\). Section 16 ensures that every permitted \(D\) differs from 129 by a square over the 5-adic numbers. One can also see split multiplicative reduction directly. At 5 the invariant \(c_4\) is a unit and \(v_5(\Delta)=8\). The two tangent slopes satisfy \(m^2=-14D\) modulo 5. The right side is a nonzero square, so the type is split \(I_8\).

A block of size two in the following table is a complete fibre of the BSD tuple. Other curves in the class are singletons. The rank-three examples are in [rank3.csv](rank3.csv).

| Examples | Matching pairs | Number of distinct BSD tuples |
|---|---|---:|
| 320 rank-one examples, \(a=b=1\) | \(L,R\) and \(L_s,R_m\) | 6 |
| \(D=2289,14889\), \(a=1,b=2\) | None | 8 |
| Rank-three row I | None | 8 |
| Rank-three row II | \(L_s,R_m\) | 7 |
| Rank-three row III | \(L_m,R_l\) | 7 |
| Rank-three rows IV and V | \(L_s,R_m\) and \(L_m,R_l\) | 6 |
| Rank-three row VI | \(L,R\) and \(L_s,R_m\) | 6 |

The two partitions when \(a=1\) hold for the entire families, including a possible rank-zero branch. The examples with rank three use the equality case of the rank bound. No classification is asserted here for all other ranks.

## An element of order four

At \(D=14889=3\cdot7\cdot709\), take \(P=(8578900/9,442359280/27)\) on \(R\). Its \(x\)-class is 709, outside the torsion image. The rank bound is one. Also \(x-4D=2836^2/9\). Thus \(P\) adds no new class to the two independent torsion classes of the map at \(4D\). The image order is four.

Consequently the primary group on \(R_m\) has order sixteen. Its subgroup killed by two has order four and it is killed by four, so it is \((\mathbf Z/4)^2\). At \(D=2289\) the same computation gives \((\mathbf Z/2)^2\). These conclusions concern the **2-primary part** of the Tate–Shafarevich group.

The [check](profiles.py) also uses [finite reductions](finite_fibres.py) on the seven nonempty sums of the points \((0,0),(4D,0),P\). For each of the three isogenies into \(R\), it supplies either an exclusion modulo a good prime or a rational preimage. In the order \(M\to R,\widehat{R\to R_m},\widehat{R\to R_l}\), the rational cokernel orders are \(4,8,8\) for \(2289\) and \(4,4,8\) for \(14889\). The sign of the quotient leaves its image subgroup unchanged.

## Moving between rational lifts

For \(D=200001=3\cdot163\cdot409\) the locally soluble indices for (9) are 1 and 409. Check both rational solutions by substituting the integers below in \(X^2+16XZ+4Z^2=eU^2\) and \(X^2-16XZ+4Z^2=(D/e)V^2\).

| \(e\) | \(X\) | \(Z\) | \(U\) | \(V\) |
|---:|---:|---:|---:|---:|
| 1 | −728 | 23 | 514 | 2 |
| 409 | −36061 | 170416 | 6841 | 21007 |

The rational count is the index of the image of \(M\to R\) on free rational points. The two rows already force rank at least two by Section 25. The sixth rank-three certificate gives equality in the upper bound of three.

The signs in the [translation check](profiles.py) matter. Take \(Q_e=(DX^2/Z^2,D^2XUV/Z^3)\) from each printed row. **Both ordinates are negative.** In the notation of Section 23, take the positive ordinates for \(P_3,P_4\) in row VI, put \(P_1=(0,0)\) and form \(T=P_4-P_3+P_1\) on \(R\). The torsion summand selects the displayed representative. Put \(u=x(T)-64D\). With the map of Section 15 one gets

\[
h(T)=\big(u+124D+3840D^2/u,\ y(T)(1-3840D^2/u^2)\big),
\qquad -Q_1+h(T)=Q_{409}.
\]

Start at the point with **positive** ordinate above \(x(Q_1)\). If software returns the quotient with the opposite ordinate, subtract that image. Adding it gives a different abscissa. The test checks the exact point, the inverse translation and the wrong sign. It also compares both lifts and both choices of \(t\) in the identity of Section 25 using rational coefficients in the basis \(1,\sqrt D\).

The hypothesis that (8) has a rational point is essential. At \(D=2289\) and \(14889\), the reduced Laplacian is zero and the right side of (10) is one. Neither index is locally soluble for (9). Here \(r=1\) meets the rank bound, so \(m_u=b=2>2^{r-1}\) by Section 22. These cases would contradict the inequality if its hypothesis were dropped.

The [optional PARI check](sage_profiles.py) uses the union of the 491 quartic records and 15 path records, counting their three common twists once, plus the six rank-three twists and five additional tests. Across 514 twists and 4,112 models it checks which pairs survive the preliminary local and torsion comparisons. The proof of BSD equality uses the group and regulator arguments in the paper.
