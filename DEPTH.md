# Erdős #404: do the $p$-adic depths act independently in the Fourier sums?

**Mateo Cebrián Fraile** · 29 December 2026 · Numerical experiment, plus one rigorous bound. It sharpens the missing step of [FOURIER.md](FOURIER.md) into a decoupling statement. The problem remains open.

## Setup

Take $S_k(a,p)=\sum_{w}\prod_{n\in E_k(a)}|\cos(\pi w\,n!/p^k)|$ from [FOURIER.md](FOURIER.md), with $w$ running over the units mod $p^k$.

Group the factors by the level $v=v_p(n!)$, and write $n!=p^vu_n$. The phase of $n$ is $w\,u_n/p^{k-v}$, so the block product
$$\beta_v(w)=\prod_{v_p(n!)=v}\Big|\cos\frac{\pi\,w\,u_n}{p^{k-v}}\Big|$$
depends only on $w \bmod p^{j}$, where $j=k-v$ is the precision of level $v$.

* Put $m(v)$ for the mean of $\beta_v$ over the units.
* The **independent-depth model** is $I_k=\varphi(p^k)\prod_vm(v)$. The exact value is $S_k=\varphi(p^k)\,\mathbb E\big[\prod_v\beta_v\big]$.
* A level with no factorial, a gate, has $\beta_v\equiv1$.

Programs: [fourier/depthmodel.c](fourier/depthmodel.c) and [fourier/depthlevels.c](fourier/depthlevels.c). Logs: [logs/depth_independence.log](logs/depth_independence.log) and [logs/depth_levels.log](logs/depth_levels.log). Table: [fourier/depth_independence.tsv](fourier/depth_independence.tsv). Here $a=1$ throughout.

## 1. The model reproduces the exact sums

There are 40 pairs: $p=3$ ($k\le12$), $p=5$ ($k\le10$), $p=7$ ($k\le9$), $p=11$ ($k\le7$) and $p=13$ ($k\le7$). Sixteen of them include gate levels. The ratio $R_k=S_k/I_k$ stays between $0.31$ and $5.79$, and between $0.45$ and $1.96$ for $p\le11$.

For $p=3$, where the criterion fails because $S_k$ does not decrease, $R_k$ stays between $0.88$ and $1.30$. So the failure at $p=3$ comes from the block means themselves, not from correlations.

Pairs of adjacent levels show the same thing. The ratio $\mathbb E[\beta_v\beta_{v'}]/(m(v)m(v'))$ lies in $[0.89,1.20]$ whenever the coarser level has precision at least $p^4$. For $p\ge11$ that range narrows to $[0.969,1.047]$ (12 pairs). Ratios up to $3.0$ occur only when the coarser level has precision $p$ or $p^2$, and across gates they lie in $[0.97,1.27]$.

## 2. Within one block, the phases behave as independent uniforms

From precision $p^5$ on, the full-block means agree with $(2/\pi)^p$ to within 0.6%. At precision $p^4$ the deviation reaches 19% (for $p=11$), and at $p^2$ or $p^3$ it reaches 24% (for $p=13$).

| $p$ | observed $m(v)$, precision $\ge p^5$ | $(2/\pi)^p$ |
|---|---|---|
| 5 | 0.1044–0.1046 | 0.10457 |
| 7 | 0.04235–0.0424 | 0.04238 |
| 11 | 0.006962–0.006968 | 0.0069612 |
| 13 | 0.002805–0.002825 | 0.0028213 |

This is a statement about a single block, and it looks provable. As $j\to\infty$ the mean tends to $\int_0^1\prod_{r<p}|\cos(\pi xP_r)|\,dx$, where $P_r=\prod_{s\le r}(n_0+s)$. The $P_r$ form a lacunary sequence, with ratios at least $p+1$, and the integral equals $(2/\pi)^p$ up to $O(1/n_0)$. What remains is to control the aliasing at finite $j$.

## 3. A rigorous bound, and why it cannot suffice

Sum over the highest digit of $w$ first. It enters only the level of highest precision. Repeating level by level gives
$$S_k\le\prod_v\lambda_v,\qquad \lambda_v=\max_{w'}\sum_{d=0}^{p-1}\beta_v\big(w'+d\,p^{j-1}\big),$$
where the maximum runs over unit prefixes $w' \bmod p^{j-1}$. A gate contributes $\lambda=p$.

For $p=13$ the product is $1.07\cdot10^{-5}$, $1.06\cdot10^{-5}$ and $9.75\cdot10^{-6}$ at $k=6,7,8$, up to floating-point rounding. In particular $S_8(1,13)\le9.8\cdot10^{-6}$ is now proved, against a model value of $1.4\cdot10^{-12}$. The proved partial sum is therefore $\sum_{k\le8}S_k(1,13)<0.0155$.

But $\lambda_v$ rises with the precision. The worst fibre is a near-aligned one, with $w\,u_{n_0}$ close to $0$ mod $p^j$, and $\lambda_v$ tends to
$$\lambda_\infty=1+\kappa_p,\qquad \kappa_p=\sum_{i=1}^{p-1}\prod_{r=0}^{p-1}\Big|\cos\frac{\pi\,i\,r!}{p}\Big|.$$
The values are $\kappa_{13}=0.0078$, $\kappa_{11}=0.060$, $\kappa_7=0.20$ and $\kappa_5=0.28$. The level-0 block of $p=13$ already has $\lambda=0.9665$ at precision $13^8$. Together with the factor $p$ at each gate, the bound grows like $(1.0078\cdot13^{1/13})^k$. This is the alignment obstruction of [OBSTRUCTION.md](OBSTRUCTION.md), now with its exact limiting constant.

## 4. The sharpened missing step

The gap between §1 and §3 is the gap between means and suprema. Near-aligned fibres exist at every deep level, but they are rare, and the data say that they do not line up across levels.

**Conjecture D($C$) (decoupling across depths).** For all $k$,
$$\mathbb E\Big[\prod_v\beta_v\Big]\le\prod_v C\,m(v).$$

For $p=13$ the block means are now bounded rigorously (§5). With those bounds, D($C$) for $C\le10.9$ already implies $\sum_kS_k(1,13)<1$, and therefore part 2 for $p=13$. The observed total excess is $R_k\le5.8$ over all levels together, so the conjecture asks for far less than the data show.

D($C$) is a statement about joint near-alignment. It would follow from upper bounds of the expected order for the number of $w$ with $\|w\,u_{n_v}/p^{k-v}\|$ small at several levels at once. Such a count is a lattice-point problem in a Bohr set. The relevant lattices are generated by ratios of factorial unit parts modulo $p^j$, and the needed input is that they have no exceptionally short vectors.

For two levels this is visible directly. When the alignment window at the lower level covers a full period of the upper one, independence holds exactly by periodicity. When it does not, the two phases are related by multiplication by an integer $R$ without wrap-around, and the correlation is negative. Only the intermediate range depends on the residue of $R$.

## 5. The one-block lemma for $p=13$ (proved)

**Lemma B.** Let $p=13$. Take any block of 13 consecutive integers $n_0,\dots,n_0+12$ with $13\mid n_0$, and put $P_r=\prod_{s=1}^{r}(n_0+s)$. Its mean at precision $13^j$ is
$$m_j(n_0)=\frac1{\varphi(13^j)}\sum_{y\ \mathrm{unit}}\ \prod_{r=0}^{12}\Big|\cos\frac{\pi\,yP_r}{13^j}\Big|.$$
It satisfies $m_j(n_0)\le A_j\,(2/\pi)^{13}$, with

| $j$ | 1 | 2 | 3 | 4 | 5 | $\ge6$ |
|---|---|---|---|---|---|---|
| $A_j$ | 0.2303 | 1.7497 | 1.3983 | 1.3090 | 1.3168 | 1.5956 |

The first block $n=2,\dots,12$ has mean at most $0.00735$ for $j\le8$ (exact values) and at most $0.007409$ for $j\ge9$.

These are, up to floating-point rounding, exactly the block means that enter $S_k(1,13)$. For $p=13$ each level is one such block, with the first block as the only partial one.

*Proof.* $m_j(n_0)$ depends only on $n_0 \bmod 13^j$. For $j\le5$ the constants are the exact maxima over all $13^{j-1}$ classes, from [fourier/blockmeans.c](fourier/blockmeans.c) and [logs/block_means_p13.log](logs/block_means_p13.log).

For larger $j$, expand $|\cos\pi x|=\frac2\pi\sum_mc'_me(mx)$, where $c'_0=1$ and $|c'_m|=a_m=1/(4m^2-1)$. Averaging $e(yh/13^j)$ over the units $y$ gives a Ramanujan sum: $1$ if $13^j\mid h$, $-1/12$ if $v_{13}(h)=j-1$, and $0$ otherwise. Therefore
$$\frac{m_j(n_0)}{(2/\pi)^{13}}\le R_j(n_0):=\sum_{m\in\mathbb Z^{13}:\ 13^{j-1}\mid\sum_rm_rP_r}\ \prod_ra_{m_r}=\frac1{13^{j-1}}\sum_{t\bmod 13^{j-1}}\ \prod_rG\Big(\frac{tP_r}{13^{j-1}}\Big),$$
where $G(x)=\sum_ma_me(mx)=2-\frac\pi2|\sin\pi x|$. This uses $\sum_{m\ge1}\cos(2\pi mx)/(4m^2-1)=\frac12-\frac\pi4|\sin\pi x|$.

The relation sets are nested and every weight is positive, so $R_{j+1}(n_0)\le R_j(n_0)$. Also $R_j$ depends only on $n_0 \bmod 13^{j-1}$. An exhaustive computation over the $13^4$ classes gives $\max_{n_0}R_6=1.5956$ ([fourier/rbound.c](fourier/rbound.c), [logs/block_rbound_p13.log](logs/block_rbound_p13.log)). That bounds every block at every precision $j\ge6$. For the first block, $R_9=1.0643$ gives the bound $0.007409$. ∎

**Theorem (conditional on decoupling alone).** If D($C$) holds for every $k\ge8$ with $C\le10.9$, then $\sum_kS_k(1,13)<1$. So every 13-adic integer is a sum of distinct factorials $n!$ with $n\ge2$, and part 2 holds for $p=13$.

*Proof.* Take the computed $S_k$ for $k\le7$, whose sum is $0.0154$ ([FOURIER.md](FOURIER.md)). For $k\ge8$, bound each level by $p\,C$ times its bound from Lemma B, and each gate by $p\,C$. Sum over $k$ ([logs/decoupling_threshold.log](logs/decoupling_threshold.log)); with $C=8$ the total is at most $0.0221$. Then apply Theorem 1 of [FOURIER.md](FOURIER.md). ∎

So the whole difficulty for $p=13$ is now concentrated in Conjecture D: one decoupling inequality between the 13-adic levels, with a constant of up to $10.9$ per level allowed. The data show a total excess of at most $5.8$ over all levels together.

## 6. An unweighted form of the missing step (29 December 2026, afternoon)

**Truncation inequality (proved).** Every block value satisfies $0\le\beta_v\le1$. So, for any $\tau\in(0,1)$, we have pointwise $\beta_v\le\tau+\mathbf 1_{A_v}$, with $A_v=\{\beta_v>\tau\}$. Hence
$$S_k\le B_k(\tau):=\varphi(p^k)\,\mathbb E\Big[\prod_v(\tau+\mathbf 1_{A_v})\Big]=\sum_{T}\tau^{L-|T|}\,N_T,$$
where $L$ is the number of levels and $N_T$ is the number of units $w$ with $\beta_v(w)>\tau$ for every level $v\in T$. Gates count as levels with $\beta_v\equiv1$.

The right-hand side contains no weights: only the numbers of characters lying in intersections of superlevel sets. If those superlevel events were independent, with $\mu_v=\mathbb P(A_v)$, the bound would be $\varphi(p^k)\prod_v(\tau+\mu_v)$. It decays as soon as $\tau+\mu_v<1/p$ on average. Write $\mu(\tau)=\mathbb P(\beta_v>\tau)$ for a single full block with independent uniform phases, estimated by Monte Carlo with $4\cdot10^6$ samples. Then:

| $p$ | 11 | 13 | 17 | 19 | 23 | 29 | 31 |
|---|---|---|---|---|---|---|---|
| $p\cdot\min_\tau(\tau+\mu(\tau))$ | 0.886 | 0.639 | 0.311 | 0.214 | 0.097 | 0.029 | 0.019 |

For $p=13$ the optimum is $\tau=0.0277$, with $\mu=0.0215$. The tolerated excess of the joint counts over independence is a factor $K\approx2.3$ per level for $p=13$, about $10$ for $p=19$ and about $80$ for $p=29$.

**Exact check for $p=13$.** See [fourier/trunc.c](fourier/trunc.c) and [logs/truncation_test_p13.log](logs/truncation_test_p13.log). With $\tau=0.0277$:

| $k$ | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| $B_k(\tau)$ | 0.397 | 0.474 | 0.140 | 0.092 | 0.064 |
| $B_k$ / independent-events value | 1.00 | 1.57 | 0.89 | 0.88 | 0.89 |

So the bound decreases by a factor of about $0.69$ per level from $k=4$ on. The joint superlevel events are slightly sub-independent overall. The largest excess for a single pair of levels is $2.6$.

**Conjecture D′ (counting form).** $B_k(0.0277)\le c\,\theta^k$ for $p=13$, with $c\theta^8/(1-\theta)$ small enough. With the gates, this gives $\sum_kS_k(1,13)<1$, and so part 2. It would follow from sub-independence of the superlevel events with constant $K\lesssim2$ per level. For larger primes the tolerance grows fast.

D′ trades the weighted decoupling of D for a pure counting problem about characters lying in intersections of superlevel sets of block products. Two things remain open:

1. A rigorous single-level bound for $\mu_v$ at high precision. Lemma B's monotone trick needs positive Fourier coefficients, which indicators lack, and even-moment Chernoff bounds are too weak here.
2. The joint counts themselves.

**Why the elementary routes stop.**

* Every bound obtained by chaining digit by digit uses a supremum over prefixes. Each such supremum contains one near-aligned lift, so it is at least about $1$ per level ($\lambda_\infty=1+\kappa$ in §3; a fibre count of at least $1$ for indicators). Rarity of alignment is a statement about averages and cannot be seen by suprema.
* Far-apart levels do decouple rigorously, by a Riemann-sum argument over $p^g$ lifts. But that needs a separation of $g\gtrsim(p-1)\log_p(p\,v)$ levels, and keeping only one level in every $g$ throws away more decay than it saves.
* Absolute-value Fourier bounds pay the factor $2^{p}$ per level that [OBSTRUCTION.md](OBSTRUCTION.md) describes.

So any proof of D or D′ needs genuine arithmetic input on how often characters align at several levels at once.

## 7. Larger primes: $p=17$ and $p=19$ (29 December 2026, afternoon)

Part 2 needs only one prime. So we repeated §§1, 5 and 6 for $p=17$ and $p=19$. Logs: [logs/block_bounds_p17_p19.log](logs/block_bounds_p17_p19.log) and [logs/depth_independence_p17_p19.log](logs/depth_independence_p17_p19.log).

**Lemma B for $p=17,19$ (proved, same method as §5).** Every full block satisfies $m_j(n_0)\le A_j(2/\pi)^p$, with:

| $p$ | $A_1$ | $A_2$ | $A_3$ | $A_4$ | $A_{\ge5}$ (monotone bound $R_5$) | first block, $j\ge7$ |
|---|---|---|---|---|---|---|
| 17 | 0.2008 | 1.8156 | 1.6777 | 1.3352 | 3.1702 | $\le0.001223$ |
| 19 | 0.1801 | 2.4958 | 1.6743 | 1.5654 | 5.7010 | $\le0.000497$ |

The bound for $j\ge5$ is loose. At $j=5$ the term $t=0$ alone contributes $2^p/p^4$, which is $1.6$ for $p=17$ and $4.0$ for $p=19$. The next monotone bound, $R_6$, would cost about $p^{10}$ operations, which is too much here.

**Exact sums, and the depth model.** The exact sums are $\sum_{k\le6}S_k(1,17)=0.002097$ and $\sum_{k\le6}S_k(1,19)=0.001159$. The ratio of exact $S_k$ to the independent-depth model lies in $[0.22,3.10]$ for $p=17$ and in $[0.25,1.82]$ for $p=19$ ($k\le6$). Pair correlations at precision $p^4$ and above are $0.96$–$1.02$.

**Decoupling thresholds.** Take the exact $S_k$ for $k\le6$ and Lemma B, and assume D($C$) for every $k\ge7$. Then part 2 follows whenever $C$ is below:

| $p$ | 13 | 17 | 19 |
|---|---|---|---|
| proved-constant threshold $C^{**}$ | 10.9 | 27.3 | 34.4 |
| ideal threshold $\approx1/(p(2/\pi)^p)$ | 27 | 127 | 280 |
| tolerance $K$ for D′ (independent model) | 2.3 | 6.3 | 10 |
| limiting worst-fibre excess $\kappa_p$ | 0.0078 | 0.0015 | 0.00061 |

For $p=19$ the proved threshold is held down by the loose $A_{\ge5}$. With the true block means it would approach the ideal value.

**Assessment.** Larger primes weaken the missing statement a great deal. A crude decoupling, with a factor of 30 or more per level, would already settle part 2, while the data show a total excess of less than about 3 over all levels. But the obstruction itself is unchanged. Near-aligned lifts exist at every deep level for every $p$, so all bounds that take a supremum are stuck at about $1$ per level (§6). Moreover the exhaustive part of Lemma B costs about $p^{2j}$, so a larger $p$ makes the single-block bounds harder to prove, not easier. The gain is quantitative: the arithmetic input that a proof needs may now be very weak, a bound on near-alignment that is off by a large constant per level.


**Update: tightened bounds for $p=19$.** A branch-and-bound refinement uses the fact that the monotone bound decreases separately for each block start. It gives, for every block and every precision:

| $j$ | 1 | 2 | 3 | 4 | 5 | 6 | $\ge7$ |
|---|---|---|---|---|---|---|---|
| $A_j$ for $p=19$ | 0.1801 | 2.4958 | 1.6743 | 1.5654 | 1.5323 | 1.5365 | 1.7400 |

How these were obtained:

* $A_5$ is the exact maximum of the block mean over all $130\,321$ block starts mod $19^5$.
* $R_6$ was computed for all of them: the maximum is $1.9342$, and only 8 starts exceed $1.5$.
* For the 152 children of those 8 starts, $R_7$ and the exact precision-$19^6$ means give $A_6$ and $A_{\ge7}$.

Details: [logs/block_refinement_p19.log](logs/block_refinement_p19.log); programs: [fourier/refine2.c](fourier/refine2.c), [fourier/refine_list.c](fourier/refine_list.c).

**The threshold for $p=19$ rises from $34.4$ to $C^{**}=102.7$.** If every deep block mean were exactly $(2/\pi)^{19}$, the ceiling of this method would be $153$; with every $A_j=1$ it would be $164$. The value of about 280 in the table above, $1/(p(2/\pi)^p)$, is only the threshold for decay level by level. It ignores the requirement $\sum_kS_k<1$, the gates and the first block. So Part 2 for $p=19$ now follows from decoupling with a constant of up to 102.7 per level.
