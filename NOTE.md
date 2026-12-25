# Fifteen points in a disk: the optimum in Heilbronn's triangle problem

BIOSxDELIRIUM lab (with Claude Opus 5.6), 24 December 2026. Files: https://github.com/BIOSxDELIRIUM/heilbronn-disk-15

**Theorem.** Among 15 points in a closed disk of area one, the smallest of the 455 triangles has area at most

    A15 = delta / (2 pi) = 0.022294272317060829022267797253324108690886...

where delta = 0.140079044256817196158986103628127763811138375... is the least determinant of the arrangement below in the disk of radius one. Equality holds only for that arrangement, up to rotation, reflection and relabelling.

The arrangement was found by David Cantrell (2006–2007). What is new here is the upper bound and the uniqueness.

## 1. The arrangement

It has one mirror line. Seven mirror pairs and one point on the line give 15 unknown coordinates. 25 triangles have the least area (13 up to the mirror), and six points lie on the circle (three pairs). The unknowns are the 15 coordinates, 16 multipliers (13 + 3) and delta, 32 in all. The 13 + 3 equations, the 15 stationarity equations and the normalisation of the multipliers form a square system of 32 polynomial equations. A Krawczyk test in integer interval arithmetic (`last/local_exact.py`) shows that it has exactly one solution in a cube of half-width 1e-45 around the centre that the program computes to high precision. All multipliers are positive, those of the six points on the circle included. Every other triangle is larger by a factor above 1.0488, the other nine points are strictly inside the disk, and 11 points are on the hull. Coordinates to 60 decimals: `data/circle-n15/coordinates.txt`.

The function whose stationarity is solved for does not change under the mirror, so its gradient at a mirror-symmetric arrangement is symmetric as well. Stationarity along the 15 symmetric directions is therefore stationarity in all 30 coordinates.

## 2. What a competitor must satisfy

Measure determinants in units of delta. A competitor has 15 points in the unit disk and every determinant at least 1 in absolute value.

* (a) Among h-gons in the disk the inscribed regular one has the largest area, so twice the hull area is at most P(h) = h sin(2 pi/h)/delta. A single determinant is at most P(3) = 3 sqrt(3)/(2 delta) < 18.548.
* (b) For probability weights w on the points, the sum of w_i w_j w_k D_ijk^2 over i < j < k is the determinant of the weighted covariance matrix. The trace of that matrix is at most 1, so the sum is at most 1/4, that is at most 1/(4 delta^2) < 12.740712 in our units.
* (c) Deleting a hull vertex that exposes e new hull vertices lowers the doubled hull area by at least e + 1, because the part cut off consists of e + 1 triangles.
* (d) A triangle with k of the points inside has determinant at least 7.4, 8, 14, 17.4, 20.5, 22.5 for k = 2,...,7. Eleven points in convex position need a doubled hull area above 34.5, twelve need more than 43.6.

The value 8 in (d) for k = 3 is the theorem of Yang, Zhang and Zeng on six points in a triangle (Chinese Ann. Math. Ser. A 13, 1992, 503–515). We do not quote it: `check/constants.sh` proves all eight bounds of (d) with the same search and the same checker. These runs use neither (a) nor (b), and the run for k uses only the entries for smaller k.

| bound in (d) | k = 2 | 3 | 4 | 5 | 6 | 7 | 11 convex | 12 convex |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| nodes | 5 | 11 | 159 | 1,165 | 7,865 | 32,159 | 1 | 1 |
| certificates | 3 | 6 | 80 | 583 | 3,933 | 16,080 | 1 | 1 |

(a), (b) and (d) hold for every subset of a competitor, because it lies in the same disk and its determinants are at least 1. The caps on the hull area used for 14, 13, 12 and 11 points are stronger, and they hold only for *peeled* subsets, those obtained from the competitor by deleting hull vertices one after another. They follow from (a), (c) and (d), going down from 15 points to 11; `check/caps.py` derives them in fractions. A hull with three vertices is impossible: at least eight points would lie inside, and 22.5 > 18.548. So is a hull with twelve or more: any twelve of its vertices would need more than 43.6, and P(12) < 42.834.

## 3. The search

The method is Rhys Chappell's (*Optimal Heilbronn configurations*, Zenodo 25134829, December 2026, MIT licence). List the sign tables that a peeled subset of 11 points can have. Glue tables of n-1 points into tables of n points, for n = 12 to 15, keeping a table only if all its hull deletions are in the previous list. Exclude a table by an integer combination of weighted AM–GM inequalities in the logarithms of the determinants. We use his program with new caps for this problem and with (a) and (b) switched on at every level.

| points | tables after gluing | excluded | left |
|---:|---:|---:|---:|
| 11 | direct enumeration, 46,064,249 nodes | | 250,952 |
| 12 | 704,795 | 373,887 | 330,908 |
| 13 | 209,128 | 128,955 | 80,173 |
| 14 | 4,119 | 3,373 | 746 |
| 15 | 5 | 2 | 3 |

One table is that of the arrangement in section 1. The best realisations of the other two reach 0.99607 delta and 0.98992 delta.

## 4. The last three tables

Each table is closed by nonnegative combinations of necessary inequalities in the 455 logarithms and in 91 signed determinants (tangents of AM–GM, linearised three-term relations with explicit error, the covariance bound). Two tables end in a contradiction. For the third the bounds confine a competitor to a ball around the arrangement, and the lemma below shows that the arrangement is alone in that ball.

**Notation.** Fix one point o (number 10, counting from 0, in the table). For the 91 pairs i < j of the other points put u_ij = D(o,i,j)/delta. Every determinant is linear in u, D(i,j,k)/delta = u_ij + u_jk - u_ik. Let u* belong to the arrangement and u to a competitor with the same table, and let d = u - u*. For a triple t let l_t(u) be its determinant with the sign of the table, so l_t(u) >= 1 for all t, and l_t(u*) = 1 for the 25 least triangles.

* Let a_t > 0 (sum 1) and m_r > 0 be the multipliers of section 1: the sum of a_t grad |D_t| equals the sum of 2 m_r p_r over the six points p_r on the circle. Moving all points by p -> p + c and by p -> p + e M p gives: the sum of m_r p_r is 0, and the sum of m_r p_r p_r^T is (delta/2) I. So w_r = m_r/delta are positive weights with sum 1, mean 0 and covariance I/2. (The same moment identity for the square is in D. Trela, arXiv:2609.25035.)
* K0 is the sum of w_i w_j w_k l_ijk l_ijk^T over i < j < k among the six points. By (b), u^T K0 u <= 1/(4 delta^2), with equality at u*.
* A is the 25 x 91 matrix with rows l_t for the least triangles, and lambda_t = a_t/(2 delta^2).
* g(u) is the vector of the 1001 forms u_ab u_ce - u_ac u_be + u_ae u_bc, a < b < c < e. They vanish at u and at u*. P is the matrix of their gradients at u*.
* gamma = P (2 K0 u* - A^T lambda)/|u*|^2, and K = K0 minus the sum of gamma_abce G_abce, where x^T G_abce x = g_abce(x).

**Lemma** (Chappell, *Rigid cores and free points in the Heilbronn problem for a disk*, Lemma 1; here for all 15 points). Let rho, s, eps > 0, and let M = K + rho P^T P + (1/s) A^T diag(lambda) A - eps I be positive definite. If l_t(u) <= 1 + s for the 25 least triangles and |d|^2 < 4 eps/rho, then d = 0.

*Proof.*

1. By stationarity the linear functions 2 K0 u* and A^T lambda agree on every velocity of u that comes from moving the points. Read as a 14 x 14 skew matrix, u has rank 2, and these velocities span the tangent space of the rank-2 skew matrices at u*. So the difference is normal to that set. On the normal space P^T P is multiplication by |u*|^2, hence 2 K0 u* = A^T lambda + P^T gamma exactly.
2. g is quadratic and vanishes at u* and at u* + d, so P d = -g(d).
3. From (b), 0 >= u^T K0 u - u*^T K0 u* = 2 u*^T K0 d + d^T K0 d = lambda^T A d + d^T K d.
4. 0 <= (A d)_t <= s, so (A d)_t >= (A d)_t^2/s.
5. d is the difference of two skew matrices of rank 2, so its rank is at most 4. In suitable orthonormal coordinates d = s1 e1^e2 + s2 e3^e4 with |d|^2 = s1^2 + s2^2, and g(d) has the single entry s1 s2. Hence |P d|^2 = |g(d)|^2 = s1^2 s2^2 <= |d|^4/4. (Without the bound on the rank this would be false.)

Together, 0 >= d^T M d + eps |d|^2 - rho |d|^4/4, and the right side is positive unless d = 0.

`last/local_exact.py` proves that M is positive definite for rho = 1/800, s = 1/2, eps = 1/370, by an interval LDL^T factorisation of the 91 x 91 matrix. This allows any |d|^2 below 320/37 = 8.648... The certificate of the third table gives |d|^2 <= 6.3401 and least triangles at most 1.2200.

**From determinants to the disk.** d = 0 means that all determinants agree, so the competitor is q_i = L p_i + c with |det L| = 1. With the weights above, 1 >= sum of w_r |q_r|^2 = |L|^2/2 + |c|^2 (sum of the squares of the entries of L), while |L|^2 >= 2 |det L| = 2, with equality only for orthogonal L. So L is a rotation or a reflection, and c = 0.

**No rounded centre is used.** `local_exact.py` carries the Krawczyk cube as intervals through every determinant, every multiplier and the whole factorisation (class `I`, ends in units of 2^-240). It writes the 455 determinants to `last/reference15.json` as intervals, and `last/final15.py` measures |d|^2 from the farther end of each. `last/check.py` does not use the arrangement at all: it knows only the table and the rational caps of section 2, which are derived from the lower end of the enclosure of delta.

## 5. Independent checking

No statement above rests on trusting the search program or the generator of the last certificates. What has to be trusted is the list of checking programs in the README (the gluing program is one of them), the compiler and the machine.

* The search writes a proof stream: every split and, for every excluded branch, the combination used. `check/verify_stream.cpp` reads it. It shares no code with the search, generates the starting cases itself and checks that they cover everything, propagates signs itself, verifies every identity and recomputes every combination with 2^-40 logarithms rounded outwards. Sums are kept in 128 bits, the 64-bit coefficients are tested for overflow at every addition. It accepted all 3,025 parts for 11 points (46,064,249 nodes, 22,059,575 certificates, 12,985,185,434 rows) and every certificate for 12 to 15 points. A separate run of the search without the proof stream gave the same lists for 11, 14 and 15 points and the same counts of nodes and exclusions for 11 points. For 12 and 13 points the checked run keeps 13 and 4 more tables, all with five or six hull vertices; the separate run had dropped those by quoting a theorem about convex bodies, which is not used here.
* The gluing is done by our own program (`check/glue_again.cpp`). Why it misses nothing: let A, B, Q be consecutive hull vertices of a table X. The tables X-A and X-B are in the previous list and share C = X-A-B. Q is a hull vertex of C, so the rays from Q put the points of C in one definite order, which labels C in the same way in both tables. For every table of the list, every hull vertex A, every other hull vertex Q and both orientations the program looks up all tables that contain the same labelled C, not just one. The pair determines X, because all triples that contain A and B have the same sign. A candidate is dropped only if a three-term relation is violated or one of its *hull* deletions is not in the list; whole tables are compared, and deletions of inner points are not looked at.
* On the same input the search program's gluing gives the same lists for 12, 14 and 15 points. For 13 points it gives 54 more tables, because it looks tables up by fingerprints and may keep extra candidates; each of the 54 has a hull deletion that is not in the list for 12 points.
* The certificates of section 4 were found with floating point and verified by `last/check.py` in integer arithmetic with 192-bit logarithms; no common code.
* Damaged proofs are refused: 608 of 608 spoiled proof streams of the enumeration, 216 of 216 at the level of whole tables, 211 of 211 spoiled certificates of section 4 (`tests/logs`). This tests the checkers against damage, it does not replace reading them.
* The arrangement itself and all 566 of its peeled subsets down to 11 points pass every cut.

All programs in `check/` and `last/` come from us, so a misreading of the problem shared by all of them would go unnoticed; that is what an outside reader should look for first. The computation is the proof together with these programs. It has not been formalised in a proof assistant and has had no human referee.

## 6. Credits

Arrangement: David Cantrell. Method and search program: Rhys Chappell (who acknowledges Astra 6.3 and OpenAI Codex), building on work of Ethan Hendren. This case: the disk caps at every level, the proof stream and its checker, the gluing program, the exact treatment of the last three tables. The work was done with Claude Opus 5.6. A language model of another family reviewed a draft of this note; sections 2, 4 and 5 were completed after that review.
