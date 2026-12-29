# Erdős #404: computations

**Mateo Cebrián Fraile** · 28 December 2026 · Computer evidence. Exact values are proved by exhaustive search. Lower bounds are proved by explicit sets. Nothing here proves an infinite value.

Notation as in [REDUCTION.md](REDUCTION.md). All programs are in this folder and run with Python 3 standard tools plus NumPy.

## 1. Explicit certificates

Each file in [certificates/](certificates/) lists a set $S$ with $\min S=a$. [verify_cert.py](verify_cert.py) recomputes $\sum_{n\in S}n!$ as an exact integer and its $p$-adic valuation by repeated division. The sets were found by [dfs404.py](dfs404.py), which works modulo $p^K$, so the check is independent. Output: [logs/verify_certificates.log](logs/verify_certificates.log).

| $p$ | $a$ | $\lvert S\rvert$ | $\max S$ | $v_p(\sum_S n!)$ |
|---|---|---|---|---|
| 3 | 1 | 2,946 | 6,008 | 3,000 |
| 5 | 1 | 1,970 | 4,003 | 1,001 |
| 7 | 1 | 3,033 | 6,011 | 1,000 |
| 2 | 14 | 512 | 1,007 | 1,001 |

Hence $M(1,3)\ge3000$, $M(1,5)\ge1001$ and $M(1,7)\ge1000$. For $p=2$ the start $a=14$ later turned out to be finite, with $M(14,2)=1533$ (§2). As far as we could find, the only values published before were for $p=2$ (Lin, and the forum list $f(1..5,2)$) and Bado's finite values for $a$ just below a multiple of $p^{\kappa+1}$.

The search barely backtracks for odd $p$. Reaching $v_3\ge3000$ from $a=1$ took 8,861 nodes for about 2,000 layers. This includes the gates at $729$, $1458$, $2187$, $4374$ and the other multiples of $3^6$ and $3^7$ below $6008$.

## 2. Classification of small starting points

[classify.py](classify.py) first runs an exhaustive breadth-first search over distinct partial sums ([exactM.py](exactM.py)). If the set of survivors dies out, the last successful precision is the exact value. If the set grows too large, a depth-first search tries to reach precision $300$ (or $1000$ for $p=2$) and, when it succeeds, records the set as a lower-bound certificate. Tables: [table_p2.tsv](table_p2.tsv), [table_p3.tsv](table_p3.tsv), [table_p5.tsv](table_p5.tsv), [table_p7.tsv](table_p7.tsv).

**$p=3$, $1\le a\le60$.** $M(a,3)\ge300$ for
1, 4, 7, 9, 10, 12, 13, 16, 18, 19, 25, 27, 28, 31, 34, 36, 37, 40, 43, 45, 46, 52, 54, 55, 58.
Exact finite values (a:M):
2:0 3:3 5:1 6:3 8:2 11:4 14:5 15:7 17:6 20:8 21:12 22:12 23:9 24:11 26:10 29:13 30:16 32:14 33:16 35:15 38:17 39:25 41:18 42:20 44:19 47:21 48:25 49:25 50:22 51:24 53:23 56:26 57:29 59:27 60:29.

**$p=5$, $1\le a\le60$.** $M(a,5)\ge300$ for 34 values of $a$. Exact finite values:
2:0 4:0 7:1 9:1 12:2 14:2 17:3 19:3 21:5 22:4 24:4 27:6 29:6 32:7 34:7 37:8 39:8 42:9 44:9 46:11 47:10 49:10 52:12 54:12 57:13 59:13.

**$p=7$, $1\le a\le40$.** $M(a,7)\ge300$ for 29 values of $a$. Exact finite values: 4:0 6:0 11:1 13:1 18:2 20:2 25:3 27:3 32:4 34:4 39:5. These are $a\equiv-1\pmod 7$ and $a\equiv4\pmod7$. In the second case $4!$ plus any subset of $\{5!,6!\}$ is never divisible by $7$, and the same happens in every block.

The split is sharp. Every value is either small, at most a few units above $v(a!)$, or reaches the search limit with almost no backtracking. No intermediate values occur. The finite cases include all $a\equiv-1\pmod p$, where $M(a,p)=v(a!)$ is forced, and the families covered by Bado's Theorem 6.1.

**$p=2$, $1\le a\le40$.** Exact values (a:M):
1:0 2:254 3:1 4:6 5:3 6:133 7:4 8:13 9:7 10:14 11:8 12:13 13:10 14:1533 15:11 16:548 17:15 18:61 19:16 20:21 21:18 22:30 23:19 24:61 25:22 26:29 27:23 28:28 29:25 30:126 31:26 32:37 33:31 35:32 36:37 37:34 38:828 39:35 40:45.
~~Open: $M(34,2)\ge2000$.~~ *Resolved 29 December 2026:* $M(34,2)=18\,444$ exactly, with a witness set of 9216 factorials checked in exact arithmetic. All $a\le20000$ are in [P2.md](P2.md).

The values $f(1..5,2)=0,254,1,6,3$ agree with Lin and the forum. $M(14,2)=1533$, $M(16,2)=548$ and $M(38,2)=828$ were each confirmed by two independent exhaustive searches ([exact_dfs.py](exact_dfs.py) and the breadth-first search). For $p=2$ the values scatter over a wide range, as expected in the critical case of the branching heuristic.

## 3. Plateaus of the set of reachable residues

[wfull.py](wfull.py) computes $F_{N,D}$, the set of subset sums of $n!/p^{v(N!)}$ for $N\le n<D$ modulo $p^{v(D!)-v(N!)}$, and the proportion of residues it covers ([logs/coverage_p3.log](logs/coverage_p3.log)).

| $N$ | proportions at successive block boundaries, $p=3$, up to modulus $3^{17}$ |
|---|---|
| 81 | 1, 1, 79/81 at $D=90$, then exactly 79/81 at every boundary up to $D=117$ |
| 90 | 1 up to $D=105$, then 0.997155 constant from $D=108$ |
| 108 | 1 up to $D=132$, then 0.999997 constant |
| 1 | 0.950617 from $D=15$, 0.949962 from $D=27$, then constant |

The proportion only drops at the first one or two deep gates after $N$. It then stays exactly constant through later gates of depth 2 and 3. This is the plateau of Conjecture A in [OBSTRUCTION.md](OBSTRUCTION.md).

## 4. How much runway a deep gate needs

[crossfrac.py](crossfrac.py) computes the proportion of incoming states that can pass a gate at $D$ using only the last $w$ layers below it ([logs/crossfrac_p3.log](logs/crossfrac_p3.log)). For $p=3$:

| $D$ | $v(D)$ | $w=1$ | $w=3$ | $w=6$ | $w=9$ |
|---|---|---|---|---|---|
| 81 | 4 | 0.0741 | 0.4280 | 0.9565 | 0.9999 |
| 243 | 5 | 0.0247 | 0.1738 | 0.7032 | 0.9948 |
| 729 | 6 | 0.0082 | 0.0555 | 0.2960 | 0.8593 |

A single layer passes a gate of depth $s$ with probability at most $2^p/p^s$. Within about $1.5s$ to $2s$ layers almost every state passes, consistent with a runway linear in $s$. The proportion drops again when the runway starts just above another deep gate, because that gate is then crossed with no runway.

## 5. Exact runway coverage for $p=13$ (28 December 2026)

The runway of Section 4 can be checked exactly for $p=13$. One block suffices at depth 2 (and at depth 1), two blocks at depths 3 and 4, and three blocks at depths 5, 6 and 7. In each case the last blocks reach every residue modulo $13^{w-1+g}$ for every configuration, so the gate is passed from every incoming state. The shorter runways fail just barely: 2163 of 2197 classes at depth 3 with one block, and all but 32 to 184 of $13^6$ classes at depth 5 with two blocks. The statement, the proof and the consequences are in [RUNWAY.md](RUNWAY.md).
