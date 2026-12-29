# Route 1: the first-order (harmonic) structure of deep-gate windows

*29 December 2026.* Background: [PRIOR_WORK.md](PRIOR_WORK.md) §3–4. That note covers Durfee's Missing Lemma (ML) and his target T3, which proposes renormalising through the term $N\sum_u(-1)^uH_u/u!$.

What is done here:

* A short lemma shows that, in the range where windows are used, the window sums depend on the gate's position only through one linear term built from harmonic numbers.
* Two position-free shortcuts that this suggests are tested exactly and both turn out false.
* What survives is one new conjecture.

## 1. The window is exactly affine in the position

**Lemma 1.** Let $D=p^tK'$, let $H\ge1$ and $c=v_p((H-1)!)$, and suppose $t\ge c$. For $0\le i<H$,
$$\frac{(D-H+i)!}{(D-H)!}\equiv\sigma_i+D\,\tau_i\pmod{p^{t+c}},\qquad
\sigma_i=(-1)^i\frac{(H-1)!}{(H-1-i)!},\qquad \tau_i=-\sigma_i\sum_{m=H-i}^{H-1}\frac1m .$$
Both $\sigma_i$ and $\tau_i$ are integers.

*Proof.* The left side is $\prod_{s=1}^{i}(D-(H-s))\in\mathbb Z[D]$.

* Its constant term is $\sigma_i$.
* Its linear coefficient is $\sigma_i\sum_s1/(s-H)=\tau_i$.
* Every coefficient of $D^k$ with $k\ge2$ is an integer, and $v(D^k)\ge2t\ge t+c$. $\square$

For $H=pw$ with $w<p$ we have $c=w-1$. So the condition $t\ge c$ holds throughout the range in which runways are used: at $p=13$, about $0.4t$ blocks.

[via1/first_order_check.py](via1/first_order_check.py) checks two things:

* the harmonic form of $\tau_i$, exactly over $\mathbb Q$, for $H=13,26,39,52,65$;
* the truncation, for 20 random $K'$ each at $p=13$ and $(t,H)=(3,26),\dots,(12,65)$, with no mismatch.

This sharpens the expansion $y_i=\sigma_i+X\tau_i+X^2(\cdots)$ in Durfee's note: in this range the $X^2$ terms are exactly zero.

**Consequence.** Write $u=H-1-i$. A window sum is then
$$(-1)^{H-1}(H-1)!\Big[(1-DH_{H-1})\sum_{u}\frac{(-1)^u}{u!}+D\sum_u\frac{(-1)^uH_u}{u!}\Big]\pmod{p^{t+c}}.$$
So crossing a depth-$t$ gate at position $K'$ is the statement that the sums $\sigma_S+p^tK'\tau_S$ cover $\mathbb Z/p^{t+c}$. The position enters only through the twist $p^tK'\tau_S$, and that twist touches only the top $c$ digits.

The deepest position ($K'\equiv0 \bmod p^c$) is the universal statement $U(t)$:

> **$U(t)$.** The subset sums of the integers $(H-1)!/(H-1-i)!$, with signs $(-1)^i$, cover $\mathbb Z/p^{t+c}$.

Equivalently, the signed sums $\sum_{u\in S}(-1)^u/u!$ with $u<H$ meet every class of $p^{-c}\mathbb Z_p$ modulo $p^t$. This is the reflected problem.

## 2. Two position-free shortcuts, both false

**(a) Two-dimensional coverage.** Suppose the vector sums $(\sigma_S \bmod p^{t+c},\ \tau_S \bmod p^c)$ covered all of $\mathbb Z/p^{t+c}\times\mathbb Z/p^c$. Then every position would be crossed at once.

[via1/twod_cover.c](via1/twod_cover.c) decides this by an exact bitset dynamic programme. It agrees with brute force on 7 small cases, for several values of its enumeration parameter. The shortest $w$ is in [via1/via1_2d_scan.tsv](via1/via1_2d_scan.tsv):

| $p$ | depth $t$ | shortest $w$ with 2D coverage |
|---|---|---|
| 13 | 2, 3, 4, 5 | 1, 2, 3, 3 (depth 6 needs more than $1.1\cdot10^{10}$ bits) |
| 11 | 2, 3 | 1, 2 |
| 11 | 4 | none for $w\le3$: 286 classes missing at $w=3$; $w=4$ is too big |
| 7 | 2 | 1 |
| 7 | 3 | none for $w\le5$: 100 600, 545 622 and 1 233 550 classes missing at $w=3,4,5$ |

For $p=7$, $t=3$, $w=3$ the missing classes are spread evenly over $\tau \bmod 7$ (13 982 to 14 556 in each class) and over all 343 low classes. So this is a counting effect, not an arithmetic obstruction. But the statement is false where it would be needed.

**(b) "The deepest position is the hardest."** If coverage at the deepest position $U(t)$ implied coverage at every exact-depth position, ML would reduce to the single statement $U(t)$. We tested this with [runway/runway_cover2.c](runway/runway_cover2.c): every configuration, for 34 combinations of $p\in\{5,7,11,13\}$, depth 2–6 and window length; results in [via1/via1_position_scan.tsv](via1/via1_position_scan.tsv). It is false:

* $p=5$, depth 3, $w=3$: the deepest position is covered, but 8 of the 20 exact-depth positions fail, missing up to 26 classes.
* $p=7$, depth 4, $w=3$: the deepest position is covered, but 7 of the 42 exact-depth positions fail, missing up to 120 classes.

The failing positions follow no pattern modulo $p$ or $p^2$. Where both fail, the exact-depth positions are usually worse. For example:

* $p=13$, depth 5, $w=2$: 92 classes missing at the deepest position, up to 184 at exact depth;
* $p=7$, depth 5, $w=3$: 109 930 against 153 314.

So the harmonic twist is not a perturbation that a proof could neglect. It can break coverage.

## 3. What survives

The scan covers 20 pairs (prime, depth), and in 17 of them both lengths are defined. In every one of those 17, the shortest window that covers **every** position is at most one block longer than the shortest window that covers the deepest position. The two lengths are equal in 15 of the 17; they differ by one block at $(p,t)=(5,3)$ and $(7,4)$.

> **Conjecture V1.** If $U(t)$ holds with $w$ blocks, then every gate of depth $t$ is crossed, from every state, with $w+1$ blocks.

If Conjecture V1 holds, the Missing Lemma reduces, at the cost of one block, to the universal statement $U(t)$ for each depth.

**What this does not give.** $U(t)$ itself is the reflected problem with a gate of depth $t$ of its own ([OBSTRUCTION.md](OBSTRUCTION.md) §5). So route 1 does not reduce the depth, and both $U(t)$ and Conjecture V1 remain unproved. The harmonic term enters only the top $c\approx t/3$ digits (at $p=13$). The main difficulty, covering the low $t$ digits by the universal falling factorials, does not depend on the position at all.

## 4. Attempt at Conjecture V1

*29 December 2026, later.* This section records an attempt, not a proof.

**Lemma 2 (the extra block) [proved].** Let $H=pw$ with $p\nmid w$ and $t\ge2$, and let $W_H(K')$ be the multiset of window sums below $D=p^tK'$. Then
$$W_{H+p}(K')=B(K')+Q(K')\cdot W_H(K'),\qquad Q=\prod_{k=H}^{H+p-1}(D-k),\qquad v_p(Q)=1,$$
where $B$ is the set of subset sums of the $p$ new bottom elements $\prod_{s=1}^{j}(D-(H+p-s))$, $j<p$. All of these elements are units.

*Proof.* For $i\ge p$, the element $\prod_{s=1}^{i}(D-(H+p-s))$ splits as $Q\cdot\prod_{s=1}^{i-p}(D-(H-s))$. Among $D-H,\dots,D-H-p+1$, only $D-H=p(p^{t-1}K'-w)$ is divisible by $p$, and exactly once. $\square$

**Lemma 3 (absorption by counting fibres) [proved].** Fix a position $K'$. Suppose the classes of $\mathbb Z/p^{t+c}$ that $W_H(K')$ misses lie in fewer distinct classes mod $p^t$ than
$$m=\min_r\#\{b\in B(K') \bmod p^{t+1}:\ b\equiv r\ (\mathrm{mod}\ p)\}.$$
Then $W_{H+p}(K')$ covers $\mathbb Z/p^{t+c+1}$.

*Proof.* Take a target $z$ and put $r=z \bmod p$.

* By Lemma 2, $z$ is reached as soon as $(z-b)/Q$ lies in $W_H(K')$ for some $b\equiv r$.
* The values $(z-b)/Q$ for distinct $b \bmod p^{t+1}$ lie in distinct classes mod $p^t$.
* If all $m$ of them were missed, at least $m$ classes mod $p^t$ would contain a miss, contrary to the hypothesis. $\square$

**What the data say.** [via1/absorption_check.py](via1/absorption_check.py) checks Lemma 2 exactly and tests Lemma 3 at the two cases where position matters:

| case | positions with misses | explained by Lemma 3 | covered one block later anyway |
|---|---|---|---|
| $p=5$, depth 3, $H=15$ ($m=5$) | 8 | 2 (2 and 4 holed classes) | 8 |
| $p=7$, depth 4, $H=21$ ($m=16$) | 7 | 4 | 7, including $K'=1$ with 120 misses in 120 classes |

So counting alone does not explain the absorption. The misses do not line up along the $m$-point patterns $(z-B_r)/Q$, although nothing forces them not to.

**Window-length version.** [via1/cov_general.c](via1/cov_general.c) handles windows of any length $H$, at every position. [via1/via1_window_scan.tsv](via1/via1_window_scan.tsv) has 76 windows. The shortest $H$ that covers every position is at most $p$ more than the shortest $H$ that covers the deepest one:

| $p$ | depth | deepest position | every position | gap |
|---|---|---|---|---|
| 5 | 2, 3, 4 | 10, 15, 24 | 10, 20, 25 | 0, **5**, 1 |
| 7 | 2, 3, 4 | 7, 19, 21 | 7, 19, 26 | 0, 0, 5 |
| 11 | 2, 3, 4 | 10, 18, 22 | 10, 18, 22 | 0, 0, 0 |

The gap reaches $p$ once, at $p=5$, depth 3. For $p=3$ no window shorter than the gate spacing covers depth 2. Beyond depth 4 the number of positions, about $p^{c}$, makes an exhaustive test too long.

**Where this leaves Conjecture V1.**

* A proof has to show that the misses produced by the harmonic twist never fill a whole pattern $(z-B_r)/Q$. This is a non-alignment statement between the twist $p^tK'\tau$ and the subset sums of one block of units.
* We found no tool for it. Counting (Lemma 3) is too weak, and the misses are too few to have the structure that additive-combinatorics results need.
* The conjecture stands on 17 block-level cases and 9 window-length cases, with no exception.
