# Erdős Problem #940 — exact density of sums of at most r r-full numbers up to 10^10 (r = 3) and 10^9 (r = 4)

**Problem (erdosproblems.com/940; Formal Conjectures `ErdosProblems/940.lean`).** Let r ≥ 3. Is the set of integers
that are sums of at most r r-full (r-powerful) numbers of density 0? (Erdős also asked whether infinitely many integers
are *not* such sums.) Here n is r-full if p | n implies p^r | n; 1 is
r-full, and "at most r" means 0 may be used as a summand (exactly as in the Lean statement, `Multiset`, card ≤ r,
`Nat.Full r`). Known (both checked 24/12/2026): for r = 3 (B. Beyer de Ryke, "A density deficit for sums of three
cube-full numbers", arXiv:2609.35772) and r = 4 (github.com/plasma-ai/erdos-940, Lean 4, which also formalises r = 3)
the complement has positive lower density, so the infinitude question is settled for r = 3, 4. The density-zero
question stays open for every r ≥ 3, and infinitude for r ≥ 5.

## Results

S_r(X) = #{1 ≤ n ≤ X : n is a sum of at most r r-full numbers}.

| X | S_3(X) | S_3(X)/X | 1 − S_3(X)/X | S_4(X) | S_4(X)/X |
|---|---|---|---|---|---|
| 10^3 | 632 | 0.632 | 0.368 | 400 | 0.400 |
| 10^4 | 7,011 | 0.7011 | 0.2989 | 5,627 | 0.5627 |
| 10^5 | 78,481 | 0.78481 | 0.21519 | 72,194 | 0.72194 |
| 10^6 | 847,375 | 0.847375 | 0.152625 | 859,314 | 0.859314 |
| 10^7 | 8,881,821 | 0.888182 | 0.111818 | 9,503,105 | 0.950311 |
| 10^8 | 91,629,415 | 0.916294 | 0.083706 | 98,712,504 | 0.987125 |
| 10^9 | 935,293,507 | 0.935294 | 0.064706 | 997,405,621 | 0.997406 |
| 10^10 | 9,482,321,948 | 0.948232 | 0.051768 | | |

Also r = 5: S_5(10^6) = 857,993, S_5(10^7) = 9,726,575, S_5(10^8) = 99,647,566 (0.99648).

**Reading (not a proof).** In the computed range the represented proportion *increases* with X for r = 3, 4 and 5;
nothing in the data points towards density 0. For r = 3 the missing proportion falls by factors 0.73, 0.75, 0.77,
0.80 per decade (from 10^6→10^7 to 10^9→10^10), so the decay slows. This fits the proven positive lower density of
the complement, but slowly rising ratios cannot tell a positive limit from a slow decay to 0 (such as C/log X); the
data are evidence only. (The number of cube-full numbers up to X is asymptotically about 4.66·X^{1/3}; at 10^10 the
lower-order terms are still large: 8,348 actual against about 10,040 from the leading term.)

## Method

- `s940.cpp` (main, r = 3 to 10^10; valid for r = 3, 4 only and refuses other r): A = {0} ∪ {r-full ≤ X} by depth-first generation over prime factorisations;
  A2 = sorted distinct {a + b}; for r = 3 the set S = A2 + A is marked in a segmented bitmap (2^27 bits per segment)
  by scanning A2 in each window. r = 3, X = 10^10: 8,348 cube-full numbers (incl. 1), 3 min 34 s on 4 cores.
- `bm940.c` (second program): r-full numbers by a different generator (candidates p^r·m for each prime p, exact
  trial-division test) and the sumset by r − 1 rounds of word-level shift-OR of a full bitmap.
- `np940.py` (third check): numpy boolean-array shifts (same generator as s940).
- The r = 4 and r = 5 values in the table come from bm940.
- `b940.py`: brute force with sympy factorint (X ≤ 10^5).

## Checks

- s940 and bm940 agree at every power of 10 up to 10^9 for r = 3 (`second_programs.txt`); bm940 and np940 agree up to
  10^8 for r = 3 and r = 4; the sympy brute force agrees at 10^5 for r = 3 and r = 4.
- Blind review: a separate Claude agent read s940.cpp and bm940.c and wrote its own program from scratch (generator
  via the unique decomposition n = a^r·∏ b_j^{r+j}, b_j squarefree and pairwise coprime, checked against a factor sieve
  to 10^6; sumset by a segmented triple enumeration for r = 3 and by shift-OR rounds for all r). It reproduced every
  value in the table: r = 3 to 10^10 (9,482,321,948), r = 4 to 10^9 (997,405,621), r = 5 to 10^8 (99,647,566), and the
  8,348 cube-full numbers ≤ 10^10 three ways. So every claimed value has at least two independent computations.
  The reviewer's program is in `review/rv940_blind_reviewer.c` (usage: `rv r X [sum|shift|list|count]`).

Earlier numerics: mocca95/erdos-940-cube-full-gaps enumerates to 10^6.

New, to our knowledge (erdosproblems.com, GitHub and the two works above list no such counts; OEIS not searched): the
exact counts above (r = 3 to 10^10, r = 4 to 10^9, r = 5 to 10^8) and the observation that the proportion
rises in this range.

Claude Opus (Anthropic) wrote the programs and the text; review by a separate Claude agent (see FORM.txt).

## Second session (independent recheck, 24 Dec 2026)

A separate session, on another machine and without the authors' conversation, wrote its own short program from the definition (r-full test by a smallest-prime-factor sieve, then r rounds of adding A ∪ {0} to a byte array). It got S_3(10^5) = 78,481, S_4(10^5) = 72,194, S_3(10^6) = 847,375 and S_4(10^6) = 859,314, the same as the table. It did not rerun the larger values.
