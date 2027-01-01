# Checking the 320 rank-one examples

Every example uses the central curve \(M_D\) with roots \(0,16D,25D\). For these twists the middle pair \(L,R\) matches in full by Section 24. Among the two outer pairs, \(L_s,R_m\) matches in full. The pair \(L_m,R_l\) passes the period, torsion and Tamagawa tests, but the left regulator is four times the right regulator. Its two 2-primary Tate–Shafarevich groups have orders one and four.

## One example by hand

Take \(D=3\cdot7\cdot61\cdot769=985089\). The prime 7 is distinguished. The other primes satisfy the conditions of Section 16. The residues \(61\bmod7,\ 769\bmod7,\ 769\bmod61\) are \(5,6,37\), all nonsquares. The graph is a triangle. In a nontrivial cut two vertices have just one neighbor on the opposite side. Thus the only even cut is trivial. Theorems D and E give rank at most one and determine the two BSD comparisons.

To prove positive rank take \(X=1,Z=16\) in (8). The factors are 1281 and 769. Their product equals \(D\), so \(W=1\) works. Equivalently \(Q=(D/256,D^2/4096)\) lies on \(R_l\). Its abscissa represents the nontrivial class \(D\). The Kummer test in Section 18 proves rank one.

On the centre one may instead use \(P=(33497640,-72595476360)\). The good orders at 11 and 17 are 16 and 20, so rational torsion on the centre has order four. Its four points killed by two account for all of it.

## Reconstruct a quartic record

[quartics.csv](quartics.csv) contains the complete list from the bounded test \(4\le t\le10000\). The following steps recover a record without numerical heights or analytic ranks.

1. Multiply \(4t^2-16t+1\) by \(4t^2+16t+1\). The two positive factors are coprime. Strip even powers of primes to obtain \(D\) and record the removed square as \(w^2\).
2. Require \(D=3N\) and the prime conditions in Section 16. The column p is the distinguished prime. The other vertices and the edges are space-separated lists. An edge written as 7-61 means that 61 is a quadratic nonresidue modulo 7.
3. Enumerate the subsets of the remaining vertices. Reject the twist if any nonempty subset has even crossing degree at every vertex. Equivalently the graph Laplacian with row and column p deleted has trivial kernel over the field of two elements. The coordinate at each vertex of the Laplacian times an indicator vector is exactly the parity of its crossing degree.
4. Check the point \((D/t^2,D^2 w/t^3)\) on \(R_l\). Its class in the rational cokernel is \(D\). Equation (6) and the six Selmer groups prove rank one.

The counts for graphs with one through five vertices are 1, 119, 149, 36 and 3. These are counts in the specified search. There is no assertion that larger graphs cannot work.

## Reconstruct a path record

Each row of [points.json](points.json) gives \(D\), a point \(P\) on \(M_D\), a point \(Q\) on \(R_l\), and four good primes in order \(L_s,L_m,R_m,R_l\). All coordinates are before the scalings in Section 13. Translate the chosen root to zero at every step before using the quotient formula in Section 15. For the shortest rank check in each of the 15 rows, verify the equation on \(R_l\), the square condition \(x(Q)/D\in\mathbf Q^{\times2}\), and \(\mathcal H=\{1\}\). This is the same argument as for a quartic point above. The [driver](check_all.py) tests all three conditions on both lists.

The first three images of \(P\) and the point \(Q\) each pass a test modulo a good prime. The verifier checks both the point and its sum with \((0,0)\) against all possible doubles. This proves primitivity modulo torsion. The fourth image equals \(2Q\). In particular \(P\) cannot be divisible by two modulo torsion, since the first image is primitive. For rank one, the free index of an isogeny of 2-power degree is a power of two. The four indices from the centre are therefore \(1,1,1,2\). Duality for the degree-four paths gives cross indices 4 and 8. The code calculates these indices after checking the points and uses the rank bound from the paper.

The 15 records include the two new prime tests \(D=3369,4881\) and the triangle above. The first twelve came from Fable522's original search. The three twists shared with the quartic list are

| \(D\) | \(t\) | \(w\) |
|---:|---:|---:|
| 129 | 4 | 1 |
| 1281 | 41 | 187 |
| 985089 | 16 | 1 |

Thus \(308+15-3=320\) distinct twists occur. Across the union the counts for 1, 2, 3, 4 and 5 primes in \(N=D/3\) are **13, 119, 149, 36 and 3**. The 12 extra twists from the path records all have \(N\) prime. In particular 307 examples have \(N\) composite. The set of bad primes recovers the prime support of \(N\), distinguishing the isogeny classes. The [optional Sage log](sage_family.jsonl) has one row per class with \(D\), its quartic parameters or null, the six forward orders and the six reverse orders.

## The other 183 admissible twists

The [larger table](lifts.csv) contains every \(t\) with \(4\le t\le10000\) whose \(D\) satisfies Section 16. In the notation of (9) take \(Z=t\). The column X is 1 or −1, chosen so that 3 and \(p\) occur in the squarefree part of \(F_-\). Verify \(F_+=eU^2\) and \(F_-=(D/e)V^2\). Then \(w=UV\). The last column lists **all** multipliers \(e\) giving locally soluble systems by (10). The displayed \(e\) is the one for which this row supplies a rational point. Section 25 gives the number of rationally soluble indices in terms of a free index. The table alone does not evaluate this index in general.

| Number of locally soluble systems | Twists | Conclusion from these tests |
|---:|---:|---|
| 1 | 308 | Rank one and exactly one matching cross pair |
| 2 | 166 | Positive rank, at most three |
| 4 | 17 | Positive rank, at most five |

These counts are explained by Theorem G. A rational solution forces \(\mathcal H=\mathcal H_0\), and the number in the first column is \(|\mathcal H|\). The bound comes from Theorem H. Positive rank follows because the point on \(R_l\) represents the nonsquare class \(D\), whereas its rational torsion has trivial image. Odd torsion maps to zero and the 2-primary torsion is generated by \((0,0)\) of square class 1. The two larger rows do not certify exact ranks or BSD comparisons.

At \(t=325\) the factors for \(X=1\) are \(427701,417301\). The record uses \(X=-1\), \(e=417301\), \(U=V=1\). Only 61 and 417301 are locally admissible indices. This gives a nontrivial example of the linear system in (10). See also the [rank-three examples](RANK_THREE.md).
