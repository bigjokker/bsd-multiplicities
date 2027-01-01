# Which multiplicities occur for BSD data over the rationals?

[Research draft](multiplicities.pdf) · [Guide for referees](REFEREE_GUIDE.md) · [LaTeX](multiplicities.tex) · [Rank-three walkthrough](RANK_THREE.md) · [Rank-one examples](EXAMPLES.md) · [Full classes and rational lifts](FULL_CLASSES.md)

The question is how many rational isomorphism classes of elliptic curves have the same complete BSD data. Sections 1–11 study multiplicity and the full real period. Section 4 introduces the isogeny tree used in the second half. Sections 12–15 compare two pairs joined by cyclic 16-isogenies. Sections 16–21 use a different graph, on prime factors, to calculate Selmer groups and detect an obstruction to rational points. Sections 22–23 give four explicit rank-three examples. Their labelled prime graphs and six forward Selmer orders agree. Each of the four possible decisions for the two pairs occurs. Section 24 completes the comparison among all eight curves. Section 25 counts the rationally soluble systems once the quartic has a rational point.

This is a research draft. No priority claim is made. The infinite families in Theorems D–F allow ranks zero and one. The finite rank-one list contains 13 examples with \(N=D/3\) prime and 307 with \(N\) composite. The rank-three table concerns individual examples. The paper does not assume the BSD conjecture or finiteness of the full Tate–Shafarevich groups.

## Reproduce the finite tests

Use Python 3.10 or later with assertions enabled. Extract the whole archive, open a terminal in this folder and run the following command. It needs only the standard library.

~~~text
python -I -B check_all.py
~~~

The [driver](check_all.py) runs the ten commands below. It checks the printed tables in Sections 7–8, 18 and 23–25, the 42 norm relations in Section 10 and the appendix, the union of the two rank-one lists and the archived Sage rank-three output. It ends with a PASS line. It never launches Sage or writes over any input file. The commands can also be run separately.

~~~text
python -I -B rank3.py
python -I -B verify.py
python -I -B degree16.py
python -I -B degree16.py --all
python -I -B residues.py
python -I -B residues.py --csv
python -I -B lifts.py
python -I -B lifts.py --csv
python -I -B profiles.py
python -I -B finite_fibres.py
~~~

| Sections | What the code tests | Saved results |
|---|---|---|
| 6–10 | [Maps, local counts, norm relations and mutations](verify.py) | [Output](expected.txt) |
| 12–15 | [Descent and primitivity](degree16.py) for 15 [point records](points.json) | [Extended output](degree16_expected.txt) |
| 16–18 | [Congruences, graph computations and the quartic search](residues.py) | [Output](residues_expected.txt) · [308 records](quartics.csv) |
| 19–21 | [Point at 2289, simultaneous local equations, rational lifts](lifts.py) | [Output](lifts_expected.txt) · [491 records](lifts.csv) |
| 22–23 | [Exact squareclasses, dependencies and two mutations](rank3.py) on six [certificates](rank3.csv) | [Output](rank3_expected.txt) |
| 22–23 | [Reduction and rational preimages](finite_fibres.py), an independent calculation | [Witness primes and preimages](finite_fibres.jsonl) |
| 24–25 | [Eighth vertex, primary groups, rank-one reductions and signed translations](profiles.py) | [Output](profiles_expected.txt) |

The two CSV commands print records to standard output. The finite-field program prints six long JSON records. The input coordinates and squareclass products are checked with exact arithmetic. If opening a CSV in a spreadsheet, import the integer fields as text to preserve all digits. The proofs of the general implications are in the paper.

The release archive includes a SHA256SUMS.txt in the directory above this folder. Each path is relative to the directory containing the manifest. The optional Sage scripts below are separate from the standard-library suite.

## Optional checks with SageMath

The following checks were run one at a time with SageMath 10.9 and PARI 2.17.3.

~~~text
sage -python -I -B sage_rank3.py
sage -python -I -B sage_check.py
sage -python -I -B trees_check.py
sage -python -I -B periods.py
sage -python -I -B sage_family.py
sage -python -I -B sage_profiles.py
~~~

1. [Rank-three run](sage_rank3.py) and [results](sage_rank3.jsonl) use the actual dual isogenies. For every subset of the five points, the program solves the fibre equations over the rationals. It also recomputes the six forward and six reverse Selmer orders.
2. Earlier checks cover the [small examples](sage_check.jsonl), [trees](trees_check.jsonl) and [periods](periods.jsonl). Their scripts are [sage_check.py](sage_check.py), [trees_check.py](trees_check.py) and [periods.py](periods.py).
3. The [rank-one run](sage_family.py) and [results](sage_family.jsonl) use matrix rank, check exact points, local constants and both Selmer orders on every edge in the 320 examples.
4. The [eight-vertex run](sage_profiles.py) and [results](sage_profiles.jsonl) check period ratios via minimal scales, rational torsion and component groups over 514 twists. The run also checks the two examples in Section 24 by direct dual preimages.

The family checks explicitly select the kernel and use the dual model where the coefficient of \(x\) is positive. This avoids a sign discrepancy on large negative inputs in the tested SageMath 10.9 routine. None of the standard-library computations relies on its descent results.

To typeset the paper with Tectonic and its bundle available, run the following command.

~~~text
tectonic multiplicities.tex
~~~
