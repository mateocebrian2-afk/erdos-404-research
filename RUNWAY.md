# Erdős #404 for p = 13: every gate of depth at most 7 is transparent

*28 December 2026.* **Credit:** this is T. Tao's block-lemma programme (forum, 29 Sep 2025). N. Durfee carried it out first, with $\mathrm{Cov}$ certified for depths $\le7$ at $p=13$ in October 2026 and larger bounds since; see [PRIOR_WORK.md](PRIOR_WORK.md). Throughout, $p=13$ and $v=v_{13}$. The statements below are proved. The proof is a finite computation, done in exact arithmetic and checked by independent programs. It does **not** solve the problem. It moves every possible obstruction for $p=13$ to the multiples of $13^8$, and it gives $f(1,13)\ge67\,977\,559$.

## 1. Setting

Let $S$ be a finite set of positive integers and $N$ a multiple of 13 with $S\subset[1,N)$. Write $T=\sum_{n\in S}n!$. Call $S$ **on track at $N$** if $v(T)\ge v(N!)$.

**Fact 0 (necessity).** If $S$ is not on track at $N$, then every finite $S''\subset[N,\infty)$ gives $v\big(T+\sum_{n\in S''}n!\big)=v(T)<v(N!)$. This holds because every $n\ge N$ has $v(n!)\ge v(N!)$. So a set with least element $a$ and $v(\sum n!)\ge K$ is on track at every multiple $N>a$ of 13 with $v(N!)\le K$.

Passing from $N-13$ to $N$ raises $v(N!)$ by $v(N)$. We call $N$ a **gate of depth $v(N)$**. Depth 1 is an ordinary layer. Depth $\ge2$ is a deep gate, at a multiple of $13^2$.

## 2. The theorem

**Theorem 2 (transparency of gates of depth ≤ 7).** Let $D$ be a positive multiple of 13 with $g=v(D)\le7$. Put $w=1$ if $g\le2$, $w=2$ if $g\in\{3,4\}$, and $w=3$ if $g\in\{5,6,7\}$. If $S\subset[1,D-13w)$ is on track at $D-13w$, then some $S''\subset[D-13w,D)$ makes $S\cup S''$ on track at $D$.

More precisely, for every 13-adic integer $u$ there is an $S''\subset[D-13w,D)$ with
$$\sum_{n\in S''}\frac{n!}{(D-13w)!}\equiv u \pmod{13^{\,w-1+g}},$$
and $w-1+g=v(D!)-v((D-13w)!)$.

*Proof.* Put $L=D-13w$. For $n\in[L,D)$ the ratio $n!/L!=\prod_{m=L+1}^{n}m$ is an integer.

* Modulo $13^{M}$, with $M=w-1+g$, the ratio depends only on $L \bmod 13^M$.
* That residue depends only on $c \bmod 13^{w-1}$, where $D=c\cdot13^g$. So there are just 1, 13 or 169 configurations.
* For each configuration, an exact bitset dynamic programme over all $2^{13w}$ subsets shows that the subset sums of the $13w$ ratios cover $\mathbb Z/13^M$ (Section 4).

Now let $S$ be on track at $L$. Then $u=-T/L!$ is a 13-adic integer, and we choose $S''$ for this $u$. This gives $T+\sum_{S''}n!\equiv0\pmod{13^{v(L!)+M}}$, and $v(L!)+M=v(D!)$. $\square$

The runway blocks end at $D-13(w-1),\dots,D-13$. These are ordinary gates, because $D/13-k\not\equiv0\pmod{13}$ for $1\le k<13$. Deep gates are at least $13^2$ apart, and a runway has only $13w\le39$ numbers, so runways of different deep gates never overlap.

The runs also cover the configurations with $13\mid c$, where $v(D)>g$. For $g=7$ and $w=3$ this gives more. If $v(D)\ge8$, the last three blocks below $D$ still reach every residue modulo $13^{9}$ relative to $(D-39)!$. Hence they give $v\ge v(D!)-v(D)+7$, short of the gate by only $v(D)-7$ digits.

## 3. Consequences

**Corollary 3 (only multiples of $13^8$ can stop a partial sum).** Let $N_0$ be a multiple of 13 such that neither $N_0+13$ nor $N_0+26$ is a multiple of $13^3$. Let $S$ be on track at $N_0$, and let $D^*$ be the least multiple of $13^8$ greater than $N_0$. Then $S$ extends, by numbers in $[N_0,D^*)$, to a set that is on track at every multiple of 13 in $[N_0,D^*-13]$ and satisfies
$$v\Big(\sum n!\Big)\ \ge\ v(D^*!)-v(D^*)+7 .$$

*Proof.* Cross the gates one at a time, in increasing order.

* Ordinary gates are crossed by Theorem 2 with $g=1$; this is Bado's lemma for $p=13$.
* For a deep gate $D<D^*$, the runway $[D-13w,D)$ starts at or after the last position reached. This follows from the hypothesis on $N_0$ and the spacing of deep gates. So Theorem 2 applies.
* At $D^*$, use the configurations of the $g=7$ run with $13\mid c$.

A set with this valuation is on track at $D^*-26$ and $D^*-13$, since $7\ge2$. $\square$

**Corollary 4 (the values $M(a,13)$ outside a sparse set).** Let $E=\bigcup_{v(D)\ge3}[D-39,D)$, a set of density $39/13^3<1.8\%$. Let $a=13j+r$ with $0\le r\le12$ and $a\notin E$, and let $D^*$ be the least multiple of $13^8$ above $a$.

* **Ordinary first gate** ($13\nmid j+1$): $M(a,13)=v(a!)$ when $r\in\{9,10,12\}$. For every other $r$, $M(a,13)\ge v(D^*!)-v(D^*)+7$.
* **First gate of depth 2** ($13\,\|\,j+1$): $M(a,13)=v(a!)$ when $r\in\{9,10,12\}$, and $M(a,13)=v(a!)+1$ when $r\in\{7,8\}$. For every other $r$, the same lower bound holds.

*Proof.* Below $N_0=13(j+1)$ the sum is the forced term $(13j)!\,P_r(j)$ plus any subset of the terms $(13j)!\,P_s(j)$ with $r<s\le12$, where $P_s(j)=\prod_{t\le s}(13j+t)$. Modulo $13^{v(N_0)}$ only $13j \bmod 13^{v(N_0)}$ matters. This gives the 13×2 table in [logs/firstgate_p13.log](logs/firstgate_p13.log) ([runway/firstgate.py](runway/firstgate.py)).

* If the first gate is passed, Corollary 3 applies. The condition $a\notin E$ gives the hypothesis on $N_0$, and also $N_0\le D^*-39$.
* If it is not passed, Fact 0 shows that $M(a,13)$ equals the best valuation reachable below $N_0$. That is $v(a!)$ plus the gain in the table. $\square$

**Corollary 5 (all starting points outside the multiples of $13^8$).** *(29 December 2026.)* Let $Z_8=\bigcup_{v(D)\ge8}[D-39,D)$, a set of density $39/13^8<5\cdot10^{-8}$. For every $a\notin Z_8$, exactly one of the following holds, and finite tables decide which:

* $f(a,13)=v(a!)+\gamma$ with an explicit $\gamma\in\{0,1,\dots,8\}$;
* $f(a,13)\ge v(D^*!)-v(D^*)+7>6.7\cdot10^7$, where $D^*$ is the least multiple of $13^8$ above $a$.

The first case has density $0.2455$ and the second $0.7545$. No value lies between $v(a!)+8$ and $6.7\cdot10^7$.

*Proof.* If $a$ is not in a runway, that is $a<D-13w(v(D))$ for the first deep gate $D$ above $a$, this is Corollary 4. Note that the deep gates of depth $\le2$ have $w=1$, so the depth-2 column there is the case $g=2$ below.

Otherwise $a=L+t_0$ lies in the runway $[L,D)$, $L=D-13w$, of a gate of depth $g\in\{2,\dots,7\}$.

* Every admissible set contains $a$, and any other element below $D$ lies in $(a,D)$.
* By Fact 0, $f(a,13)\ge v(D!)$ if and only if $E_{t_0}+\sum_{t\in X}E_t\equiv0\pmod{13^M}$ for some $X\subset(t_0,13w)$, where $E_t=(L+t)!/L!$.
* If it fails, $f(a,13)=v(L!)+k$, where $k<M$ is the largest exponent for which the congruence modulo $13^k$ is solvable.

[runway/inrunway.c](runway/inrunway.c) decides this exhaustively, by meet in the middle over all subsets $X$. It covers every position $t_0$ and every configuration $c \bmod 13^{w-1}$ with $13\nmid c$. If the congruence holds, $S$ is on track at the deep gate $D$, and Corollary 3 applies from $N_0=D$. If it fails, $\gamma=k-i_0$, where $i_0$ is the block of $a$, since $v(a!)=v(L!)+i_0$.

| depth of the gate | starting points tested | pass | fail | gains $\gamma$ on failure |
|---|---|---|---|---|
| 2 | 13 | 8 | 5 | 0 to 1 |
| 3 | 312 | 144 | 168 | 0 to 2 |
| 4 | 312 | 102 | 210 | 0 to 4 |
| 5 | 6084 | 2340 | 3744 | 0 to 5 |
| 6 | 6084 | 1665 | 4419 | 0 to 7 |
| 7 | 6084 | 1055 | 5029 | 0 to 8 |

Logs: [logs/inrunway_p13_g3.log](logs/inrunway_p13_g3.log) to [g7](logs/inrunway_p13_g7.log). The density comes from weighting each kind of block by its frequency among 169 consecutive blocks. $\square$

*Check against the exhaustive solver.* At $D=13^3$ the predictions for $a=2171+t_0$ agree with [exactM.py](exactM.py). The passing positions $t_0=0,5,13$ give $f\ge184$. The failing positions give exactly $179,182,181,180,180$ for $t_0=9,17,20,22,25$.

**For $a=1$.** Here $D^*=13^8$ and $v(13^8!)=(13^8-1)/12=67\,977\,560$, so
$$f(1,13)=M(1,13)\ \ge\ 67\,977\,559 .$$

**What this says about the problem for $p=13$.**

* **Part 1.** Take any $a$ outside the sparse set $E$. Either $M(a,13)$ has the small explicit value $v(a!)$ or $v(a!)+1$, or $M(a,13)>6.7\cdot10^7$. Which case occurs depends only on $a \bmod 169$.
* **Part 2.** A finite value can only arise at a gate at a multiple of $13^8$. From any state, every such gate is missed by at most $v(D)-7$ digits.

This sharpens the picture in Bado (2026), who locates the obstructions at multiples of $p^2$. For $p=13$ there are none at multiples of $13^2,\dots,13^7$ that are not also multiples of $13^8$.

## 4. Verification

The two programs below build the normalised runway in closed form, $13^i\prod_{i'<i}[P_{12}(j_0+i')(j_0+i'+1)]\,P_r(j_0+i)$. They then compute all subset sums modulo $13^M$ in an exact bitset.

* [runway/runway_cover.c](runway/runway_cover.c) uses one cyclic shift-OR per element.
* [runway/runway_cover2.c](runway/runway_cover2.c) is a faster version of the same computation. It enumerates the first 23 elements explicitly and swaps buffers instead of copying.

Logs: [runway_p13.log](logs/runway_p13.log), [runway_p13_small.log](logs/runway_p13_small.log), [runway_p13_g6.log](logs/runway_p13_g6.log) and [runway_p13_g7.log](logs/runway_p13_g7.log).

| depth $g$ | blocks $w$ | modulus | configurations | result | $2^{13w}/13^M$ |
|---|---|---|---|---|---|
| 1 | 1 | $13$ | 1 | full | 630 |
| 2 | 1 | $13^2$ | 1 | full | 48 |
| 3 | 1 | $13^3$ | 1 | **not full**: 2163 of 2197 | 3.7 |
| 3 | 2 | $13^4$ | 13 | full | 2350 |
| 4 | 2 | $13^5$ | 13 | full | 181 |
| 5 | 2 | $13^6$ | 13 | **not full**: 32 to 184 classes missing | 14 |
| 5 | 3 | $13^7$ | 169 | full | 8761 |
| 6 | 3 | $13^8$ | 169 | full (8.2·10⁸ bits each) | 674 |
| 7 | 3 | $13^9$ | 169 | full (1.06·10¹⁰ bits each) | 52 |

**Independent checks.**

* [runway/crosscheck.py](runway/crosscheck.py) works from exact factorials at actual points $D$, with Python sets. It agrees with the C program for $p=5$ ($g=2,3$, including the non-full counts 387, 438, 385 and 493 of 625) and for $p=13$, $g=3$, $w=1$.
* [runway/crosscheck2.py](runway/crosscheck2.py) multiplies the integers $\prod m$ modulo $13^8$ without the closed form and covers with numpy. It confirms full coverage for $g=6$ at $D=13^6$, $14\cdot13^6$ and $182\cdot13^6$.
* For $g=7$, the 39 closed-form elements equal the direct products modulo $13^9$ at $c=0,1,13,57,168$ ([runway/elements_g7.c](runway/elements_g7.c) against [runway/elements_direct.py](runway/elements_direct.py); [log](logs/runway_p13_g7_elements_check.log)).
* runway_cover2.c gives output identical to runway_cover.c, for several values of its enumeration parameter. This was checked on $p=5$ ($g=3,w=2$), $p=7$ ($g=3,w=2$ and $g=4,w=3$) and $p=13$ ($g=3,w=1$ and $g=5,w=2$), including every non-full count. The $g=7$ configurations $c=0,\dots,9$ and $85,\dots,94$ were run with the first program and the rest with the second.
* The first-gate predictions agree with the exhaustive solver [exactM.py](exactM.py) for $a\in\{7,\dots,12,22,23,25,162,\dots,168\}$. Examples: $M(9,13)=0$, $M(22,13)=1$, $M(163,13)=13$, $M(165,13)=12$ ([logs/firstgate_check_p13.log](logs/firstgate_check_p13.log)).

## 5. Why the method stops here

Covering $\mathbb Z/13^{w-1+g}$ needs $2^{13w}\ge13^{w-1+g}$, roughly $w\ge0.4(g-1)$, and the bitset has $13^{w-1+g}$ bits. For depth 8, three blocks leave a margin of only 4, and four blocks need $13^{11}$ bits, about 225 GB. So exhaustive verification ends at depth 7.

As $v(D)\to\infty$, the normalised runway converges 13-adically to the signed falling products $(L-1)(L-2)\cdots(L-t)$ with $L=13w$. After dividing by $(L-1)!$, crossing a very deep gate amounts to approximating a target by signed sums $\sum\pm1/s!$, $s<L$, to precision $13^{g}$. That is a question of the same kind as the original one: the reflection of [OBSTRUCTION.md](OBSTRUCTION.md) §5. This is why the finite checks do not feed an induction on depth.

## 6. Other primes (29 December 2026)

The same exact check works for every prime. [runway/scan_primes.py](runway/scan_primes.py) looks, for $g=1,2,\dots$, for the shortest runway of $w\le p$ blocks that covers $\mathbb Z/p^{w-1+g}$ for every configuration $c \bmod p^{w-1}$. Runways of at most $p$ blocks contain no other deep gate.

The scan stops when no admissible $w$ fits in about $10^{10}$ bits. Logs: [logs/scan_primes_a.log](logs/scan_primes_a.log), [logs/scan_primes_b.log](logs/scan_primes_b.log) and [logs/scan_p19_g7.log](logs/scan_p19_g7.log).

| $p$ | runway $w$ for depth $g=1,2,\dots$ | gates transparent up to depth | why it stops | consequence |
|---|---|---|---|---|
| 3 | 1 | **1** | depth 2 fails for every $w\le3$ | — |
| 5 | 1, 2, 4, 5 | **4** | depth 5 fails for every $w\le5$ | $f(1,5)\ge780$ (the certificate $1001$ is better) |
| 7 | 1, 1, 3, 4, 4, 5 | **6** | depth 7 fails with $w=5$; $w=6$ needs $16\,807$ configurations | $f(1,7)\ge137\,256$ |
| 11 | 1, 1, 2, 2, 3, 3 | **6** | depth 7 fails with $w=3$; $w=4$ needs $11^{10}$ bits | $f(1,11)\ge1\,948\,716$ |
| 13 | 1, 1, 2, 2, 3, 3, 3 | **7** | see Section 5 | $f(1,13)\ge67\,977\,559$ |
| 17 | 1, 1, 1, 2, 2, 2 | **6** | depth 7 fails with $w=2$; $w=3$ needs $17^9$ bits | $f(1,17)\ge25\,646\,166$ |
| 19 | 1, 1, 1, 2, 2, 2 | **6** | depth 7 fails with $w=2$ (92 100 of $1.7\cdot10^{10}$ classes missing) | $f(1,19)\ge49\,659\,540$ |
| 23 | 1, 1, 1, 1, 2, 2 | **6** | depth 7 with $w=2$ needs $23^8$ bits | $f(1,23)\ge154\,764\,792$ |

**Where the bounds come from.** For $a=1$ the first gate is always passed, since $1+(p-1)!\equiv0\pmod p$ by Wilson's theorem. Every gate below $p^{G+1}$ is then crossed, where $G$ is the depth in the table.

At $D=p^{G+1}$ the runway for depth $G$ is applied in the configuration $c\equiv0\pmod p$. That configuration was checked as well, and it reaches every residue. The partial sum therefore falls short of the gate by only one digit, which gives $f(1,p)\ge v(p^{G+1}!)-1=(p^{G+1}-1)/(p-1)-1$.

The same reasoning as in Section 3 shows two things for these primes. Only gates at multiples of $p^{G+1}$ can stop a partial sum that is on track. And every starting point that does not lie inside the runway of a deep gate has either an explicit small value, decided at its first gate, or a value of at least $v(p^{G+1}!)-1$. The first-gate tables for $p\ne13$ are not written out here.

**The primes 3 and 5 are genuinely different.** For them the method fails for a mathematical reason, not for lack of memory. A runway short enough to contain no other deep gate cannot reach every residue: $p=3$ fails already at depth 2, and $p=5$ at depth 5. This matches the plateaus for $p=3$ in [EVIDENCE.md](EVIDENCE.md), where reachable classes are lost at the first deep gates but never all of them. For $p\ge7$ the scan always stopped for lack of memory or time, never because every admissible runway had been shown to fail.
