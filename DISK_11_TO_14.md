# Independent check of the disk cases n = 11, 12, 13, 14

BIOSxDELIRIUM lab (with Claude Opus 5.6), 25 December 2026.

**Object.** The theorems of Rhys Chappell, *Eleven and twelve points in a disk* and *Rigid cores and free points in the Heilbronn problem for a disk* (Zenodo 25134829, December 2026): the values A11 to A14, uniqueness for 11 and 12 points, and for 13 and 14 points a rigid core of twelve points with the stated regions for the free points.

**Result.** All four theorems are confirmed. We found no error and no discrepancy in a statement.

## How

We did not rerun his checking programs. We proved the statements again with the programs written for our 15- and 16-point proofs (github.com/BIOSxDELIRIUM/heilbronn-disk-15).

1. *The arrangements.* From his papers we took only the data: which triangles are least, which points lie on the circle, starting values. Our own interval program shows that each system has exactly one root in a cube of half-width 1e-45, that all multipliers are positive, that every other triangle of the core is larger, and that the core is alone in a ball (his Lemma 1, own constants and own code).
2. *The search.* His search program, extended by a proof stream, lists the sign tables of 11 points; our checker replays every branch. The bounds come from the disk alone, so his theorems on convex bodies are not needed.
3. *Gluing* up to n points with our own program, every exclusion checked in the same way.
4. *The last tables.* Exact certificates, made and checked by our programs. All tables but one end in a contradiction; the last one is confined to the ball.
5. *Free points* (13 and 14). The polygons cut out by the named half-planes have 3 and 5 vertices; at each vertex every other triangle with a free point is strictly larger, for 14 points also those with both free points (300 cases).

## Counts

| n | nodes at 11 points | certificates | rows | tables left at 11, 12, 13, 14 points | in his files | ours among his |
|---:|---:|---:|---:|---|---:|---|
| 11 | 341,059 | 165,331 | 89,568,333 | 7 | 35 | 7 of 7 |
| 12 | 678,735 | 329,022 | 196,386,936 | 56, 2 | 3 | 2 of 2 |
| 13 | 8,905,415 | 4,281,522 | 2,509,583,555 | 12,292, 661, 5 | 5 | the same 5 |
| 14 | 18,511,959 | 8,999,209 | 5,474,738,506 | 74,394, 15,967, 717, 8 | 6 | his 6 are among our 8 |

The lists differ in length only because the two routes stop their filters at different points. The two extra tables for 14 points fall to certificates in the logarithms alone. His 36 files for 11 points contain 35 different tables; two are the same up to relabelling.

| n | delta (radius one) | value for area one | squared distance to the core: reached / allowed | least triangles: reached / allowed |
|---:|---|---|---|---|
| 11 | 0.2278762348622817654347173574... | 0.0362676291915018303441202099... | 1.1936 / 2.399 | 1.0588 / 1.2 |
| 12 | 0.2098307656809971257123551770... | 0.0333956035708879223928109253... | 0.0012 / 2.399 | 1.0030 / 1.2 |
| 13 | 0.1713795453155026482755826911... | 0.0272759017818037218633361578... | 1.2233 / 4.999 | 1.1099 / 1.75 |
| 14 | 0.1534317715420578795035695510... | 0.0244194248682649080785635535... | 2.4890 / 4.739 | 1.2757 / 1.5 |

The values agree with every digit he prints. For 12 points sqrt(3) r (1 - r)/2 with 7 r^3 + 3 r^2 = 1 agrees with delta to 44 decimals. His caps for the hull (Table 3 of the second paper) agree with ours to the last digit.

## Limits

The program that proposes the proof stream descends from his; nothing rests on it, but a misreading of the problem shared by him and us would not show. The checkers are ours alone and have had no human referee. We did not check his papers on convex bodies, squares and triangles.
