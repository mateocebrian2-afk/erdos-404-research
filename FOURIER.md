# Erdős #404: a Fourier criterion and an explicit exponential-sum target

**Mateo Cebrián Fraile** · 28 December 2026 · The criterion is proved. Its hypothesis is verified numerically for small $k$ only. The problem remains open.

Notation as in [REDUCTION.md](REDUCTION.md). For a prime $p$, an integer $a\ge0$ and $k\ge1$ put
$$E_k(a)=\{n>a: v_p(n!)<k\},\qquad S_k(a,p)=\sum_{\substack{w\bmod p^k\\ p\nmid w}}\ \prod_{n\in E_k(a)}\Big|\cos\frac{\pi\,w\,n!}{p^k}\Big|.$$

## 1. The criterion

**Theorem 1.** If $\sum_{k\ge1}S_k(a,p)<1$, then every $p$-adic integer is equal to $\sum_{n\in S}n!$ for some set $S$ of integers greater than $a$. In particular $M(a,p)=\infty$. Moreover, if $a\ge1$ there is an infinite set $S\ni a$ with $\sum_{n\in S}n!=0$ in $\mathbb Z_p$, so part 2 of the problem holds for this prime.

*Proof.* Fix $H\ge1$ and $t\in\mathbb Z$, and let $E=E_H(a)$. The elements $n>a$ outside $E$ satisfy $n!\equiv0\pmod{p^H}$. Let $N(t)$ be the number of $X\subset E$ with $\sum_{n\in X}n!\equiv t\pmod{p^H}$. Then
$$N(t)=p^{-H}\sum_{h\bmod p^H}e\Big(-\frac{ht}{p^H}\Big)\prod_{n\in E}\Big(1+e\Big(\frac{h\,n!}{p^H}\Big)\Big).$$
The term $h=0$ equals $2^{|E|}p^{-H}$. Write any other $h$ as $p^{H-k}w$ with $1\le k\le H$ and $p\nmid w$. Every $n$ with $v_p(n!)\ge k$ contributes a factor $2$, and the others contribute $|1+e(\theta)|=2|\cos\pi\theta|$. So the terms of level $k$ have total absolute value at most $2^{|E|}S_k(a,p)$, and
$$N(t)\ \ge\ 2^{|E|}p^{-H}\Big(1-\sum_{k=1}^{H}S_k(a,p)\Big)>0.$$
Hence every residue modulo every $p^H$ is a sum of distinct $n!$ with $n>a$. By compactness, as in Lemma 1 of [REDUCTION.md](REDUCTION.md), every $p$-adic integer is such a sum. Taking the target $-a!$ gives $M(a,p)=\infty$. The resulting set together with $a$ has sum $0$, and it is infinite because finite sums are positive. ∎

The same computation with characters of level below $k_0$ treated exactly gives a weaker sufficient condition. It is enough that $\sum_{k\ge k_0}S_k(a,p)$ is smaller than $p^{k_0-1}$ times the proportion of subsets of $E_{k_0-1}(a)$ whose sum is $\equiv -a!\pmod{p^{k_0-1}}$.

## 2. The numbers

$S_k(1,p)$, computed in double precision by [fourier/sk.c](fourier/sk.c) and [fourier/sk_omp.c](fourier/sk_omp.c). The parallel version drops products below $10^{-30}$, which changes the sums by less than $p^k\cdot10^{-30}$. Logs: [logs/sk_more.log](logs/sk_more.log).

| $k$ | $p=3$ | $p=5$ | $p=7$ | $p=11$ | $p=13$ | $p=17$ | $p=19$ |
|---|---|---|---|---|---|---|---|
| 1 | 1 | 0.559 | 0.313 | 0.104 | 0.0145 | 2.05e-3 | 1.14e-3 |
| 2 | 0.470 | 0.406 | 0.143 | 9.30e-3 | 5.82e-4 | 4.55e-5 | 1.83e-5 |
| 3 | 0.179 | 0.166 | 0.0511 | 7.60e-4 | 2.77e-4 | 1.22e-7 | 1.68e-8 |
| 4 | 2.20 | 0.0820 | 0.0295 | 4.22e-5 | 3.28e-7 | 8.41e-9 | 3.10e-11 |
| 5 | 0.630 | 0.0427 | 1.35e-3 | 3.19e-6 | 1.07e-8 | 1.86e-11 | 6.36e-13 |
| 6 | 0.676 | 0.430 | 1.60e-3 | 1.84e-6 | 7.76e-10 | 4.05e-14 | |
| 7 | 0.210 | 0.144 | 5.81e-4 | 2.53e-8 | 1.24e-10 | | |
| 8 | 3.00 | 0.230 | 3.61e-3 | 6.20e-9 | | | |
| 9 | 1.22 | 0.0259 | 1.01e-3 | | | | |
| 10 | 1.27 | 0.0124 | | | | | |

Partial sums of the computed terms: $0.1141$ for $p=11$ ($k\le8$), $0.0154$ for $p=13$ ($k\le7$), $0.0021$ for $p=17$ ($k\le6$), $0.0012$ for $p=19$ ($k\le5$).

The theorem needs the whole series. For $p\ge11$ the computed terms fall by roughly a factor of ten or more per step. They jump up only when $k$ passes a level that no factorial attains, as at $k=6$ for $p=5$ and $k=8$ for $p=7$. For $p=3$ the terms grow, so this criterion cannot work there. For $p=5,7$ the behaviour is borderline.

## 3. Why this is the right size, and what must be proved

The phases $\varphi_n=\{w\,n!/p^k\}$ satisfy $\varphi_{n+1}\equiv(n+1)\varphi_n\pmod1$. Equivalently, they are the tails of the factorial-base (Cantor) expansion of $x=\{w(a+1)!/p^k\}$ with bases $a+2,a+3,\dots$. For a uniformly random real $x$ these digits are independent and uniform. The average of the product is then at most $\prod(2/\pi+O(1/n))$, so a heuristic value is
$$S_k(a,p)\approx p^k\Big(\frac2\pi\Big)^{|E_k(a)|}\approx\Big(p\big(\tfrac2\pi\big)^{p-1}\Big)^{k}.$$
This tends to $0$ exactly when $(p-1)\log(\pi/2)>\log p$, that is for $p\ge5$. The observed values for $p\ge11$ are of this size or smaller.

The difficulty is that $x$ runs over the $p^k$-torsion points, a subgroup of index $N!/p^k$ in $\frac1{N!}\mathbb Z/\mathbb Z$, and not over all reals. Within a block of $p$ consecutive $n$, the multiplications by $n+1$ prime to $p$ are bijections of the torsion group, so they bring no fresh randomness. Only the multiples of $p$ do. A gate is dangerous when the $p$ phases of one block are all close to integers for the same character. Bounding $S_k$ for every $k$ amounts to showing that no character is aligned in this way on a positive proportion of blocks. [OBSTRUCTION.md](OBSTRUCTION.md) explains why robust arguments cannot exclude this, and why arithmetic input is needed.

Poisson summation gives another form. With a majorant $|\cos\pi t|\le\frac34+\frac14\cos2\pi t$, $S_k$ is bounded by a weighted count of signed relations $\sum_n\varepsilon_n n!\equiv0\pmod{p^k}$ with $\varepsilon_n\in\{0,\pm1\}$. The main term $p^k(3/4)^{|E_k|}$ decays for $p\ge11$. What remains is the deviation of these collision counts from their expected density $p^{-k}$.

**Target.** Prove $S_k(1,p)\le C\theta^k$ with $\theta<1$ and $C\theta/(1-\theta)$ small enough, for all $k$, for a single prime $p\ge11$. By Theorem 1 this answers part 2 in the affirmative, and it gives much more: every $p$-adic integer is a sum of distinct factorials.

## 4. Possible tools

* Garaev, Luca and Shparlinski studied exponential and character sums with $n!$ modulo a prime $p$, with $p$ growing ([arXiv:math/0403422](https://arxiv.org/abs/math/0403422), [arXiv:math/0403424](https://arxiv.org/abs/math/0403424)). Here $p$ is fixed and the modulus is $p^k$, so their methods do not apply directly.
* The products $(n!)_p$ of the integers up to $n$ prime to $p$ are computed modulo $p^s$ by a finite automaton reading the base-$p$ digits of $n$ (Granville's formula). Barat and Grabner use this to prove equidistribution of binomial coefficients modulo prime powers ([Unif. Distrib. Theory 11 (2016)](https://pcwww.liv.ac.uk/~karpenk/JournalUDT/vol11/no2/06BaGr.pdf)). Since $n!=p^{v_p(n!)}\prod_{i\ge0}(\lfloor n/p^i\rfloor!)_p$, the unit parts entering $S_k$ have this automatic structure at every fixed precision. A transfer-operator bound for $S_k$ uniform in $k$ is the most promising route we see.
